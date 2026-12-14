#!/usr/bin/env python3
"""Gate-level Verilog netlist LVS / isomorphism checker.
Supports: same-die LVS (graph isomorphism) and 3DIC cross-die LVS (die graphs + die-to-die port mapping).
Uses NetworkX VF2 (graph isomorphism). For NAUTY integration, export canonical labels via pynauty when available.
"""
import re, sys, json, argparse
from collections import defaultdict

def parse_gate_verilog(path):
    txt = open(path).read()
    # strip comments
    txt = re.sub(r'//.*', '', txt)
    m = re.search(r'\bmodule\s+(\S+)\s*\((.*?)\)\s*;(.*?)\bendmodule\b', txt, re.S|re.DOTALL)
    if not m:
        raise SystemExit(f'cannot parse module in {path}')
    mod = m.group(1)
    body = m.group(3)
    ports = [p.strip() for p in m.group(2).split(',') if p.strip()]
    port_dirs = {}
    for d in ('input','output','inout'):
        for mm in re.finditer(r'\b'+d+r'\b\s+([^;]+);', body):
            for n in mm.group(1).split(','):
                n=n.strip()
                if n: port_dirs[n]=d
    # instances: <celltype> <inst> ( .pin(net), ... );
    insts = []
    for mm in re.finditer(r'\b(\S+)\s+(\S+)\s*\(([^;]*?)\)\s*;', body):
        ctype, iname, conns = mm.group(1), mm.group(2), mm.group(3)
        if ctype in ('input','output','inout','wire','assign','module','endmodule'): continue
        pins = {}
        for cm in re.finditer(r'\.([A-Za-z_][A-Za-z0-9_$]*)\s*\(\s*([^\)]*?)\s*\)', conns):
            pins[cm.group(1)] = cm.group(2).strip()
        insts.append({'type':ctype,'name':iname,'pins':pins})
    # assignments
    assigns = []
    for mm in re.finditer(r'\bassign\s+(\S+)\s*=\s*(\S+)\s*;', body):
        assigns.append((mm.group(1), mm.group(2)))
    return {'module':mod,'ports':ports,'port_dirs':port_dirs,'insts':insts,'assigns':assigns}

def build_netlist_graph(nl, ignore_pg=False):
    # Bipartite graph: cell nodes and net nodes. Edges labeled by pin name.
    # Also include port nodes.
    import networkx as nx
    G = nx.Graph()
    # ports
    for p in nl['ports']:
        G.add_node(('port',p), kind='port', dir=nl['port_dirs'].get(p,'inout'), name=p)
    # nets from connections
    net_nodes = set()
    for inst in nl['insts']:
        nname = ('inst', inst['name'])
        G.add_node(nname, kind='cell', ctype=inst['type'], name=inst['name'])
        for pin, net in inst['pins'].items():
            if net == '': continue
            netn = ('net', net)
            if netn not in G:
                G.add_node(netn, kind='net', name=net)
                net_nodes.add(netn)
            # pin name encoded as edge attribute
            G.add_edge(nname, netn, pin=pin)
    # connect ports to nets of same name (or via assigns)
    port_to_net = {p:p for p in nl['ports']}
    for lhs,rhs in nl['assigns']:
        # resolve alias
        if lhs in port_to_net: port_to_net[lhs]=rhs
        if rhs in port_to_net: port_to_net[rhs]=lhs
    for p,net in port_to_net.items():
        netn=('net',net)
        if netn in G:
            G.add_edge(('port',p), netn, pin='PORT')
        else:
            # create net node for unconnected port
            G.add_node(netn, kind='net', name=net)
            G.add_edge(('port',p), netn, pin='PORT')
    return G

def node_match(a,b):
    if a.get('kind') != b.get('kind'): return False
    if a['kind']=='cell': return a.get('ctype')==b.get('ctype')
    if a['kind']=='port': return a.get('dir')==b.get('dir') and a.get('name')==b.get('name')
    return True # nets anonymous

def edge_match(a,b):
    return a.get('pin')==b.get('pin')

def check_lvs(gold_v, rev_v):
    import networkx as nx
    g = parse_gate_verilog(gold_v)
    r = parse_gate_verilog(rev_v)
    Gg = build_netlist_graph(g)
    Gr = build_netlist_graph(r)
    gm = nx.algorithms.isomorphism.GraphMatcher(Gg, Gr, node_match=node_match, edge_match=edge_match)
    iso = gm.is_isomorphic()
    return {
        'isomorphic': iso,
        'gold': {'module':g['module'],'insts':len(g['insts']),'ports':len(g['ports']),'nets':sum(1 for _,d in Gg.nodes(data=True) if d['kind']=='net')},
        'rev':  {'module':r['module'],'insts':len(r['insts']),'ports':len(r['ports']),'nets':sum(1 for _,d in Gr.nodes(data=True) if d['kind']=='net')},
    }

def check_3dic(die_a_v, die_b_v, stack_map_json=None):
    # 3DIC cross-die LVS: check each die independently, then verify inter-die port mapping.
    # stack_map_json: {"connections":[{"die_a_port":"...", "die_b_port":"...","bump":"..."}]}
    import networkx as nx
    a = parse_gate_verilog(die_a_v)
    b = parse_gate_verilog(die_b_v)
    Ga = build_netlist_graph(a); Gb = build_netlist_graph(b)
    res = {
        'die_a': {'module':a['module'],'insts':len(a['insts']),'ports':len(a['ports'])},
        'die_b': {'module':b['module'],'insts':len(b['insts']),'ports':len(b['ports'])},
    }
    # self-consistency: graph exists; disconnected components may be floating pins/nets
    res['die_a_components'] = nx.number_connected_components(Ga) if Ga.number_of_nodes() else 0
    res['die_b_components'] = nx.number_connected_components(Gb) if Gb.number_of_nodes() else 0
    res['die_a_ok'] = Ga.number_of_nodes() > 0
    res['die_b_ok'] = Gb.number_of_nodes() > 0
    if stack_map_json:
        m = json.load(open(stack_map_json))
        conns = m.get('connections',[])
        ports_a = set(a['ports']); ports_b = set(b['ports'])
        bad=[]
        for c in conns:
            if c['die_a_port'] not in ports_a: bad.append(('missing_a',c))
            if c['die_b_port'] not in ports_b: bad.append(('missing_b',c))
        res['cross_die_connections']=len(conns)
        res['cross_die_bad']=bad
        res['cross_die_ok']=len(bad)==0
    else:
        # no map: just report port intersection by name as candidate TSV/bump map
        common = sorted(set(a['ports']) & set(b['ports']))
        res['common_ports']=common
        res['cross_die_ok']=True
    return res

def to_dreadnaut(G):
    # export undirected graph in dreadnaut format for NAUTY
    nodes=list(G.nodes())
    idx={n:i for i,n in enumerate(nodes)}
    lines=[f"n={len(nodes)} g"]
    for i,n in enumerate(nodes):
        nbrs=sorted(idx[m] for m in G.neighbors(n))
        lines.append(str(i)+" : "+" ".join(str(x) for x in nbrs)+";")
    # partition by (kind, ctype/dir)
    parts={}
    for i,n in enumerate(nodes):
        d=G.nodes[n]
        k=(d.get('kind'), d.get('ctype',''), d.get('dir',''), d.get('name','') if d.get('kind')=='port' else '')
        parts.setdefault(k,[]).append(i)
    part_str=" | ".join(" ".join(str(x) for x in v) for v in parts.values())
    lines.append("f=[ "+part_str+" ]")
    lines.append("x o q")
    return "\n".join(lines)+"\n"

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--lvs', nargs=2, metavar=('GOLD.v','REV.v'))
    ap.add_argument('--3dic', nargs=2, metavar=('DIE_A.v','DIE_B.v'))
    ap.add_argument('--map', help='3DIC stack map json')
    ap.add_argument('--json', action='store_true')
    ap.add_argument('--dreadnaut', help='write NAUTY dreadnaut graph to file')
    args=ap.parse_args()
    if args.lvs:
        r=check_lvs(args.lvs[0], args.lvs[1])
        if args.dreadnaut:
            Gg=build_netlist_graph(parse_gate_verilog(args.lvs[0]))
            open(args.dreadnaut,'w').write(to_dreadnaut(Gg))
            print(f"DREADNAUT={args.dreadnaut}")
        print(json.dumps(r, indent=2) if args.json else f"LVS isomorphic={r['isomorphic']} gold={r['gold']} rev={r['rev']}")
        sys.exit(0 if r['isomorphic'] else 1)
    if args.__dict__['3dic']:
        r=check_3dic(args.__dict__['3dic'][0], args.__dict__['3dic'][1], args.map)
        print(json.dumps(r, indent=2) if args.json else str(r))
        sys.exit(0 if r.get('cross_die_ok',True) else 1)
    ap.print_help(); sys.exit(2)

if __name__=='__main__': main()
