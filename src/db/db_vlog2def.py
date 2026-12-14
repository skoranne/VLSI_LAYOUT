#!/usr/bin/env python3
"""Minimal gate-level Verilog -> DEF for LVS/connectivity loop.
Places components at origin (connectivity-preserving; not a timing placement).
Usage: db_vlog2def.py in.v out.def --lef lib.lef [--design NAME]
"""
import re, sys, argparse, os

def parse_lef_macros(lef_paths):
    macros={}
    for p in lef_paths:
        txt=open(p).read()
        for m in re.finditer(r'\bMACRO\s+(\S+)(.*?)\bEND\s+\1\b', txt, re.S):
            name=m.group(1); body=m.group(2)
            pins=re.findall(r'\bPIN\s+(\S+)', body)
            macros[name]={'pins':pins,'size':(0,0)}
    return macros

def parse_v(path):
    txt=open(path).read(); txt=re.sub(r'//.*','',txt)
    m=re.search(r'\bmodule\s+(\S+)\s*\((.*?)\)\s*;(.*?)\bendmodule\b', txt, re.S)
    if not m: raise SystemExit('bad verilog')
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

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('v'); ap.add_argument('out_def')
    ap.add_argument('--lef', action='append', default=[])
    ap.add_argument('--design')
    ap.add_argument('--dbu', type=int, default=1000)
    args=ap.parse_args()
    nl=parse_v(args.v)
    macros=parse_lef_macros(args.lef)
    design=args.design or nl['module']
    # build nets from instance connections + ports
    net_to_conns=defaultdict(list)
    for inst in nl['insts']:
        for pin,net in inst['pins'].items():
            if net: net_to_conns[net].append((inst['name'],pin))
    # port nets
    port_to_net={p:p for p in nl['ports']}
    for lhs,rhs in nl['assigns']:
        if lhs in port_to_net: port_to_net[lhs]=rhs
        elif rhs in port_to_net: port_to_net[rhs]=lhs
    for p,net in port_to_net.items():
        net_to_conns[net].append(('PIN',p))
    # ensure all ports exist
    for p in nl['ports']:
        net_to_conns.setdefault(port_to_net.get(p,p),[])

    with open(args.out_def,'w') as f:
        f.write(f'VERSION 5.8 ;\nDIVIDERCHAR "/" ;\nBUSBITCHARS "[]" ;\n')
        f.write(f'DESIGN {design} ;\nUNITS DISTANCE MICRONS {args.dbu} ;\n')
        f.write(f'DIEAREA ( 0 0 ) ( 100000 100000 ) ;\n')
        f.write(f'COMPONENTS {len(nl["insts"])} ;\n')
        for inst in nl['insts']:
            f.write(f'   - {inst["name"]} {inst["type"]} + PLACED ( 0 0 ) N ;\n')
        f.write('END COMPONENTS\n')
        f.write(f'PINS {len(nl["ports"])} ;\n')
        for p in nl['ports']:
            d=nl['port_dirs'].get(p,'INOUT').upper()
            f.write(f'   - {p} + NET {port_to_net.get(p,p)} + DIRECTION {d} + USE SIGNAL ;\n')
        f.write('END PINS\n')
        nets = [(n,cs) for n,cs in net_to_conns.items() if cs]
        f.write(f'NETS {len(nets)} ;\n')
        for n,cs in nets:
            f.write(f'   - {n} ')
            for comp,pin in cs:
                f.write(f'( {comp} {pin} ) ')
            f.write(';\n')
        f.write('END NETS\nEND DESIGN\n')
    print(f'db_vlog2def: {args.v} -> {args.out_def} comps={len(nl["insts"])} ports={len(nl["ports"])} nets={len(nets)}')

from collections import defaultdict
if __name__=='__main__': main()
