"""magpic.py: ctypes wrapper of libmagpic.so (src/db/pic_api.h) for tests and scripts.

Rings are lists of (x, y) int tuples (dbu).  A polygon set is a list of rings read with the
nonzero rule (CCW outer, CW holes).  Region results come back as a list of polygons, each a
list of rings: [outer_ccw, hole_cw, ...].
"""
import ctypes as C
import os

_lib = None
I64 = C.c_int64
P64 = C.POINTER(C.c_int64)
PD = C.POINTER(C.c_double)


def lib(path=None):
    global _lib
    if _lib is None:
        path = path or os.environ.get("MAGPIC_LIB") or os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "..", "..", "libmagpic.so")
        _lib = C.CDLL(os.path.normpath(path))
        L = _lib
        L.mpr_from_rings.restype = C.c_void_p
        L.mpr_from_rings.argtypes = [I64, P64, P64, P64, P64]
        L.mpr_bool.restype = C.c_void_p
        L.mpr_bool.argtypes = [C.c_int32, C.c_void_p, C.c_void_p, P64]
        L.mpr_size.restype = C.c_void_p
        L.mpr_size.argtypes = [C.c_void_p, I64, C.c_int32, C.c_int32, P64]
        L.mpr_grow4.restype = C.c_void_p
        L.mpr_grow4.argtypes = [C.c_void_p, I64, I64, I64, I64, P64]
        L.mpr_count.restype = I64
        L.mpr_count.argtypes = [C.c_void_p, P64, P64]
        L.mpr_get.argtypes = [C.c_void_p, P64, P64, P64, P64]
        L.mpr_area2.restype = I64
        L.mpr_area2.argtypes = [C.c_void_p]
        L.mpr_ntraps.restype = I64
        L.mpr_ntraps.argtypes = [C.c_void_p]
        L.mpr_digest.restype = I64
        L.mpr_digest.argtypes = [C.c_void_p]
        L.mpr_free.argtypes = [C.c_void_p]
        L.pic_check.restype = I64
        L.pic_check.argtypes = [C.c_int32, I64, P64, P64, P64, I64, P64, P64, P64, C.c_double, I64, PD, PD, PD]
        L.pic_xsect.restype = I64
        L.pic_xsect.argtypes = [I64, P64, P64, P64, C.c_double, C.c_double, C.c_double, C.c_double, I64, PD, PD]
    return _lib


def _arr(t, v):
    return (t * max(1, len(v)))(*v)


def flatten(rings):
    off, xs, ys = [0], [], []
    for r in rings:
        for x, y in r:
            xs.append(int(x)); ys.append(int(y))
        off.append(len(xs))
    return len(rings), _arr(I64, off), _arr(I64, xs), _arr(I64, ys)


class Region:
    OR, AND, NOT, XOR = 1, 2, 3, 4

    def __init__(self, handle):
        self.h = handle

    @staticmethod
    def from_rings(rings):
        n, off, xs, ys = flatten(rings)
        st = I64(0)
        h = lib().mpr_from_rings(n, off, xs, ys, C.byref(st))
        if st.value:
            raise RuntimeError("mpr_from_rings status %d" % st.value)
        return Region(h)

    def __del__(self):
        if getattr(self, "h", None) and _lib is not None:
            _lib.mpr_free(self.h)
            self.h = None

    def _bool(self, op, other):
        st = I64(0)
        h = lib().mpr_bool(op, self.h, other.h, C.byref(st))
        if st.value:
            raise RuntimeError("mpr_bool status %d" % st.value)
        return Region(h)

    def __or__(self, o): return self._bool(1, o)
    def __and__(self, o): return self._bool(2, o)
    def __sub__(self, o): return self._bool(3, o)
    def __xor__(self, o): return self._bool(4, o)

    def sized(self, d, mode=2, nseg=64):
        st = I64(0)
        h = lib().mpr_size(self.h, int(d), mode, nseg, C.byref(st))
        if st.value:
            raise RuntimeError("mpr_size status %d" % st.value)
        return Region(h)

    def area2(self): return lib().mpr_area2(self.h)
    def ntraps(self): return lib().mpr_ntraps(self.h)
    def digest(self): return lib().mpr_digest(self.h)

    def polygons(self):
        nr, nv = I64(0), I64(0)
        np_ = lib().mpr_count(self.h, C.byref(nr), C.byref(nv))
        po = (I64 * (np_ + 1))(); ro = (I64 * (nr.value + 1))()
        xs = (I64 * max(1, nv.value))(); ys = (I64 * max(1, nv.value))()
        lib().mpr_get(self.h, po, ro, xs, ys)
        out = []
        for p in range(np_):
            rings = []
            for r in range(po[p], po[p + 1]):
                rings.append([(xs[i], ys[i]) for i in range(ro[r], ro[r + 1])])
            out.append(rings)
        return out

    def rings(self):
        return [r for p in self.polygons() for r in p]


def check(kind, rings_a, limit, rings_b=None, cap=100000):
    na, oa, xa, ya = flatten(rings_a)
    nb, ob, xb, yb = flatten(rings_b or [])
    pairs = (C.c_double * (8 * cap))(); dist = (C.c_double * cap)(); dmin = C.c_double(0)
    n = lib().pic_check(kind, na, oa, xa, ya, nb, ob, xb, yb, float(limit), cap, pairs, dist, C.byref(dmin))
    return n, dmin.value, [tuple(pairs[8 * k:8 * k + 8]) for k in range(min(n, cap))]


def xsect(rings, p0, p1, cap=4096):
    n, off, xs, ys = flatten(rings)
    s0 = (C.c_double * cap)(); s1 = (C.c_double * cap)()
    k = lib().pic_xsect(n, off, xs, ys, p0[0], p0[1], p1[0], p1[1], cap, s0, s1)
    return [(s0[i], s1[i]) for i in range(min(k, cap))]
