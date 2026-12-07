#!/usr/bin/env python3
"""W2 review regression for the MAGPARSER RPC server (rpc_server.f90).

Acts as the cluster worker: listens on 127.0.0.1, starts `MAGPARSER.exe --rpc-serve`, and
checks that
  1. a layer longer than MAGPARSER_RPC_MAX_BYTES gets status 4 (the bytes are drained and the
     session goes on; the old server died with `error stop`),
  2. a malformed CLW1 layer (hostile header: n = 2**60) gets status 2 and the server survives,
  3. SIZE on one layer works (it used to pass layer A as both intent(inout) operands),
  4. a request cut short (peer closes mid-request) makes the server exit cleanly (no crash,
     no half-received request executed).
usage: rpc_check.py MAGPARSER.exe        exit 0 = pass
"""
import os
import socket
import struct
import subprocess
import sys

exe = os.path.abspath(sys.argv[1])
fails = []


def recv_n(c, n):
    b = b""
    while len(b) < n:
        k = c.recv(n - len(b))
        if not k:
            raise EOFError("peer closed")
        b += k
    return b


def request(op, params, layers):
    p = list(params) + [0] * (8 - len(params))
    b = b"MPRQ" + struct.pack("<i", 1) + op.encode().ljust(32, b"\0")
    b += struct.pack("<i", len(params)) + struct.pack("<8q", *p) + struct.pack("<i", len(layers))
    for lay in layers:
        b += struct.pack("<q", len(lay)) + lay
    return b


def response(c):
    assert recv_n(c, 4) == b"MPRS"
    status, = struct.unpack("<i", recv_n(c, 4))
    _el, n_out = struct.unpack("<qq", recv_n(c, 16))
    ml, = struct.unpack("<i", recv_n(c, 4))
    msg = recv_n(c, ml).decode(errors="replace")
    ln, = struct.unpack("<q", recv_n(c, 8))
    body = recv_n(c, ln)
    return status, n_out, msg, body


def raw_layer(boxes):
    """CLW1 raw form (form 2): 96-byte header + int32 x1 y1 x2 y2 per box."""
    n = len(boxes)
    h = b"CLW1" + struct.pack("<iii", 1, 2, 0) + struct.pack("<5q", n, n, 0, 0, 1)
    h += struct.pack("<ii", 0, 0) + struct.pack("<4q", 0, 0, 0, 0)
    assert len(h) == 96
    return h + b"".join(struct.pack("<4i", *bx) for bx in boxes)


srv = socket.socket()
srv.bind(("127.0.0.1", 0))
srv.listen(1)
port = srv.getsockname()[1]
env = dict(os.environ, MAGPARSER_RPC_MAX_BYTES="4096", OMP_TARGET_OFFLOAD="DISABLED", OMP_NUM_THREADS="2")
proc = subprocess.Popen([exe, "--rpc-serve", f"127.0.0.1:{port}"], env=env,
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
srv.settimeout(60)
c, _ = srv.accept()
c.settimeout(60)
assert recv_n(c, 4) == b"MPHI"
_ver, toklen = struct.unpack("<ii", recv_n(c, 8))
recv_n(c, toklen)

small = raw_layer([(0, 0, 100, 100), (50, 50, 200, 120)])
big = raw_layer([(i * 10, 0, i * 10 + 5, 5) for i in range(400)])      # 6496 bytes > 4096

try:
    c.sendall(request("COPY", [], [big]))
    st, _, msg, _ = response(c)
    if st != 4:
        fails.append(f"oversized layer: status {st} ({msg}), expected 4")
    c.sendall(request("PING", [], []))
    st, _, msg, _ = response(c)
    if st != 0 or "MAGPARSER-RPC" not in msg:
        fails.append("server not usable after an oversized request")

    hostile = bytearray(small)
    hostile[8:12] = struct.pack("<i", 0)                # hot form
    hostile[16:24] = struct.pack("<q", 1 << 60)        # n = 2**60
    c.sendall(request("COPY", [], [bytes(hostile)]))
    st, _, msg, _ = response(c)
    if st != 2:
        fails.append(f"hostile CLW1 header: status {st} ({msg}), expected 2")

    c.sendall(request("SIZE", [10], [small]))
    st, n_out, msg, _ = response(c)
    if st != 0 or n_out <= 0:
        fails.append(f"SIZE: status {st} n_out {n_out} ({msg})")

    # cut a request short: header and the length of one layer, then close
    part = request("COPY", [], [small])
    c.sendall(part[: len(part) - 10])
except (EOFError, AssertionError, OSError) as e:
    fails.append(f"protocol error: {e!r}")
c.close()
try:
    out, _ = proc.communicate(timeout=60)
except subprocess.TimeoutExpired:
    proc.kill()
    out, _ = proc.communicate()
    fails.append("server did not exit after the peer closed")
if proc.returncode is not None and proc.returncode < 0:
    fails.append(f"server crashed (signal {-proc.returncode})")
text = out.decode(errors="replace")
if "short read" not in text and "peer gone" not in text and not fails:
    fails.append("server did not report the short read")

for f in fails:
    print("FAIL rpc_check:", f)
if fails:
    print(text[-2000:])
    sys.exit(1)
print("PASS rpc_check")
