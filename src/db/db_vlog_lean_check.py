#!/usr/bin/env python3
"""Emit a Lean 4 certificate that two gate-level verilog netlists are equivalent (canonicalized) and check it."""
import re, sys, os, subprocess, json, argparse, hashlib
from collections import defaultdict

def parse_gate_verilog(path):
    txt = open(path).read()
    txt = re.sub(r'//.*', '', txt)
    m = re.search(r'\bmodule\s+(\S+)\s*\((.*?)\)\s*;(.*?)\bendmodule\b', txt, re.S|re.DOTALL)
    if not m: raise SystemExit(f'cannot parse module in {path}')
    mod=m.group(1); body=m.group(3)
    ports=[p.strip() for p in m.group(2).split(',') if p.strip()]
    port_dirs={}
    for d in ('input','output','inout'):
        for mm in re.finditer(r'\b'+d+r'\b\s+([^;]+);', body):
            for n in mm.group(1).split(','):
                n=n.strip();
                if n: port_dirs[n]=d
    insts=[]
    for mm in re.finditer(r'\b(\S+)\s+(\S+)\s*\(([^;]*?)\)\s*;', body):
        ctype,iname,conns=mm.group(1),mm.group(2),mm.group(3)
        if ctype in ('input','output','inout','wire','assign','module','endmodule'): continue
        pins={}
        for cm in re.finditer(r'\.([A-Za-z_][A-Za-z0-9_$]*)\s*\(\s*([^\)]*?)\s*\)', conns):
            pins[cm.group(1)]=cm.group(2).strip()
        insts.append({'type':ctype,'name':iname,'pins':pins})
    assigns=[(mm.group(1),mm.group(2)) for mm in re.finditer(r'\bassign\s+(\S+)\s*=\s*(\S+)\s*;', body)]
    return {'module':mod,'ports':ports,'port_dirs':port_dirs,'insts':insts,'assigns':assigns}

def canonicalize(nl):
    # normalize net names: ports keep identity by (dir,name), internal nets by sorted signature
    port_to_net={p:p for p in nl['ports']}
    for lhs,rhs in nl['assigns']:
        if lhs in port_to_net: port_to_net[lhs]=rhs
        elif rhs in port_to_net: port_to_net[rhs]=lhs
    # collect net signatures
    net_sig=defaultdict(list)
    for p in nl['ports']:
        net = port_to_net.get(p,p)
        net_sig[net].append(('PORT', nl['port_dirs'].get(p,'inout'), p))
    for inst in nl['insts']:
        for pin,net in inst['pins'].items():
            if net=='': continue
            net_sig[net].append(('PIN', inst['type'], pin))
    # assign canonical net ids: port nets first by port name, then others by signature
    canon={}
    for p in sorted(nl['ports']):
        n=port_to_net.get(p,p); canon.setdefault(n, len(canon))
    for net,sig in sorted(net_sig.items(), key=lambda kv:(sorted(kv[1]), kv[0])):
        canon.setdefault(net,len(canon))
    # canonical instance list: (type, sorted [(pin, netId)])
    insts=[]
    for inst in nl['insts']:
        pins=sorted([(pin, canon.get(net, 10**9)) for pin,net in inst['pins'].items() if net!=''])
        insts.append((inst['type'], pins))
    insts.sort()
    ports=sorted([(nl['port_dirs'].get(p,'inout'), p, canon.get(port_to_net.get(p,p),10**9)) for p in nl['ports']])
    return {'ports':ports,'insts':insts}

def emit_lean(gold, rev, name='netlist'):
    def fmt_port(p): d,n,i=p; return f'("{d}", "{n}", {i})'
    def fmt_inst(it):
        t,pins=it
        ps=", ".join([f'("{pn}", {ni})' for pn,ni in pins])
        return f'("{t}", [{ps}])'
    def fmt_nl(nl):
        ports=",\n    ".join(fmt_port(p) for p in nl['ports'])
        insts=",\n    ".join(fmt_inst(it) for it in nl['insts'])
        return f'([\n    {ports}\n  ], [\n    {insts}\n  ])'
    g=fmt_nl(gold); r=fmt_nl(rev)
    return f'''-- LEAN 4 netlist equivalence certificate (canonicalized gate-level LVS)
abbrev Port := String × String × Nat
abbrev Inst := String × List (String × Nat)
abbrev Netlist := List Port × List Inst

def gold_{name} : Netlist := {g}

def rev_{name} : Netlist := {r}

theorem {name}_equiv : gold_{name} = rev_{name} := by native_decide

#check {name}_equiv
'''

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('gold'); ap.add_argument('rev')
    ap.add_argument('--out', default='/tmp/netlist_equiv.lean')
    ap.add_argument('--run', action='store_true')
    ap.add_argument('--name', default='netlist')
    args=ap.parse_args()
    g=canonicalize(parse_gate_verilog(args.gold))
    r=canonicalize(parse_gate_verilog(args.rev))
    lean=emit_lean(g,r,args.name)
    open(args.out,'w').write(lean)
    print(f'LEAN_CERT={args.out}')
    print(f'CANON_EQ={g==r}')
    if not (g==r):
        print('MISMATCH'); sys.exit(1)
    if args.run:
        env=os.environ.copy(); env['PATH']=os.path.expanduser('~/.elan/bin')+':'+env.get('PATH','')
        # try lean --run / lean check
        cmd=['lean', args.out]
        res=subprocess.run(cmd, capture_output=True, text=True, env=env)
        print(res.stdout)
        print(res.stderr)
        print(f'LEAN_RC={res.returncode}')
        sys.exit(res.returncode)
    sys.exit(0)
if __name__=='__main__': main()
