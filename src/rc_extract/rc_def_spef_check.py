#!/usr/bin/env python3
# DEF-driven BEOL RC extraction (SKY130) + OpenROAD SPEF cross-check.
# Usage: python3 rc_def_spef_check.py stack.json design.def design.spef [net ...]
import re, json, sys
def load_stack(path):
    d=json.load(open(path)); layers={}
    for l in d['layers']:
        if 'name' not in l: continue
        n=l['name']
        if n not in layers or len(l)>len(layers[n]): layers[n]=l
    return layers
def parse_spef_net(spefp,want):
    cap=0.0; res=0.0; in_net=False; sec=''
    for line in open(spefp):
        if line.startswith('*D_NET '):
            parts=line.split(); name=parts[1]
            if in_net: break
            in_net=(name==want); sec=''; continue
        if not in_net: continue
        if line.startswith('*CAP'): sec='CAP'; continue
        if line.startswith('*RES'): sec='RES'; continue
        if line.startswith('*END') or line.startswith('*D_NET '): break
        parts=line.split()
        if sec=='CAP' and len(parts)>=3:
            try: cap+=float(parts[-1])
            except: pass
        if sec=='RES' and len(parts)>=4:
            try: res+=float(parts[-1])
            except: pass
    return cap,res # FF, OHM per SPEF header
def parse_def_net(defp,want):
    routes=[]; in_nets=False; in_net=False; cur_layer=None; cur_x=None; cur_y=None; cur_w=None
    with open(defp) as f:
        for line in f:
            s=line.strip()
            if s.startswith('NETS '): in_nets=True; continue
            if in_nets and s.startswith('END NETS'): break
            if not in_nets: continue
            if s.startswith('- '):
                name=s.split()[1]; in_net=(name==want); cur_layer=None; cur_x=None; cur_y=None; cur_w=None
                if not in_net: continue
            if not in_net: continue
            t=s.replace('(',' ( ').replace(')',' ) '); toks=t.split(); i=0; mode=None
            while i < len(toks):
                tk=toks[i]
                if tk in ('ROUTED','NEW'): mode='ROUTED'; i+=1; continue
                if mode=='ROUTED' and re.match(r'^(met[1-5]|li1)$', tk):
                    cur_layer=tk; cur_w=None; i+=1
                    if i < len(toks) and re.match(r'^\d+$', toks[i]) and (i+1>=len(toks) or toks[i+1]=='('):
                        cur_w=int(toks[i]); i+=1
                    continue
                if mode=='ROUTED' and tk=='(':
                    i+=1; sx=toks[i]; i+=1; sy=toks[i]; i+=1
                    if i<len(toks) and toks[i]==')': i+=1
                    nx = cur_x if sx=='*' else int(sx); ny = cur_y if sy=='*' else int(sy)
                    if cur_x is not None and cur_y is not None and cur_layer is not None and (nx!=cur_x or ny!=cur_y):
                        routes.append((cur_layer,cur_x,cur_y,nx,ny,cur_w))
                    cur_x,cur_y = nx,ny; continue
                if tk==';': in_net=False; break
                i+=1
            if s.endswith(';'): in_net=False
    return routes
def rc_from_routes(routes,layers,dbu_per_um=1000.0):
    cap=0.0; res=0.0
    for (layer,x1,y1,x2,y2,wdbu) in routes:
        L=(abs(x2-x1)+abs(y2-y1))/dbu_per_um
        if L<=0: continue
        info=layers.get(layer,{})
        w = (wdbu/dbu_per_um) if wdbu else info.get('width_um', info.get('minwidth_um',0.14))
        rpersq=info.get('rpersq_ohm'); cpersq=info.get('cpersqdist_pf_um2'); edge=info.get('edgecap_pf_um',0.0)
        if rpersq: res += rpersq * L / max(w,1e-6)
        if cpersq: cap += cpersq * L * w + 2.0*edge*L
    return cap*1000.0, res # FF, ohm
if __name__=='__main__':
    if len(sys.argv)<4:
        print('usage: rc_def_spef_check.py stack.json design.def design.spef [net ...]'); sys.exit(2)
    layers=load_stack(sys.argv[1]); defp=sys.argv[2]; spefp=sys.argv[3]
    nets=sys.argv[4:] or ['bimc_isync_hfns_L1_1']
    print('net,routes,est_C_FF,est_R_ohm,spef_C_FF,spef_R_ohm,C_ratio,R_ratio')
    for net in nets:
        routes=parse_def_net(defp,net); estC,estR=rc_from_routes(routes,layers); sC,sR=parse_spef_net(spefp,net)
        print(f'{net},{len(routes)},{estC:.3f},{estR:.3f},{sC:.3f},{sR:.3f},{(estC/sC if sC else float("nan")):.3f},{(estR/sR if sR else float("nan")):.3f}')
