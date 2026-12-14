#!/usr/bin/env python3
# OASIS-driven BEOL RC extraction (SKY130) using layoutdb stream + LEF stack.
# Usage: python3 rc_oasis_beol.py stack.json design.oas layer_name|layer:datatype
import ctypes, json, os, sys, re
# load stack
def load_stack(path):
    d=json.load(open(path)); layers={}
    for l in d['layers']:
        if 'name' not in l: continue
        n=l['name']
        if n not in layers or len(l)>len(layers[n]): layers[n]=l
    return layers

lib = ctypes.CDLL(os.path.join(os.path.dirname(__file__), '..','db','liblayoutdb.so'))
CB = ctypes.CFUNCTYPE(None, ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                      ctypes.c_int64, ctypes.c_int64, ctypes.c_int64, ctypes.c_int64)
lib.ldb_stream_boxes.argtypes = [ctypes.c_char_p, CB, ctypes.c_void_p, ctypes.c_char_p, ctypes.c_size_t]
lib.ldb_stream_boxes.restype = ctypes.c_int
lib.ldb_open.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t]
lib.ldb_open.restype = ctypes.c_void_p
lib.ldb_iterate_boxes_flat.argtypes = [ctypes.c_void_p, CB, ctypes.c_void_p]
lib.ldb_iterate_boxes_flat.restype = ctypes.c_int
lib.ldb_close.argtypes = [ctypes.c_void_p]
lib.ldb_close.restype = None

class Acc:
    def __init__(self, target_layer, target_dt):
        self.tl=target_layer; self.td=target_dt
        self.n=0; self.area_dbu2=0; self.perim_dbu=0

def make_cb(acc):
    def cb(ud, cell, layer, datatype, kind, x1,y1,x2,y2):
        if acc.tl is not None and layer!=acc.tl: return
        if acc.td is not None and datatype!=acc.td: return
        dx=abs(x2-x1); dy=abs(y2-y1)
        acc.n+=1; acc.area_dbu2 += dx*dy; acc.perim_dbu += 2*(dx+dy)
    return CB(cb)

if __name__=='__main__':
    if len(sys.argv)<4:
        print('usage: rc_oasis_beol.py stack.json design.oas layer[:datatype] [dbu_um]'); sys.exit(2)
    layers=load_stack(sys.argv[1]); oas=sys.argv[2]; spec=sys.argv[3]
    dbu_um=float(sys.argv[4]) if len(sys.argv)>4 else 0.001
    if ':' in spec:
        a,b=spec.split(':',1); tl,td=int(a),int(b)
    else:
        tl,td=int(spec),None
    # map GDS layer to stack name (SKY130 common)
    gds_to_name={68:'met1',69:'met2',70:'met3',71:'met4',72:'met5',66:'licon',67:'li1'}
    lname=gds_to_name.get(tl, str(tl))
    info=layers.get(lname,{})
    acc=Acc(tl,td); cb=make_cb(acc)
    err=ctypes.create_string_buffer(512)
    rc=lib.ldb_stream_boxes(oas.encode(), cb, None, err, ctypes.sizeof(err))
    if rc!=0:
        f=lib.ldb_open(oas.encode(), err, ctypes.sizeof(err))
        if not f:
            print(f'error rc={rc} err={err.value.decode()} open_failed={err.value.decode()}'); sys.exit(2)
        rc2=lib.ldb_iterate_boxes_flat(f, cb, None)
        lib.ldb_close(f)
        if rc2!=0:
            print(f'error stream_rc={rc} iterate_rc={rc2}'); sys.exit(2)
    area_um2 = acc.area_dbu2 * (dbu_um**2)
    perim_um = acc.perim_dbu * dbu_um
    rpersq=info.get('rpersq_ohm'); cpersq=info.get('cpersqdist_pf_um2'); edge=info.get('edgecap_pf_um',0.0)
    # rough plate+fringe estimate from total area/perimeter (not per-net)
    C_ff = (cpersq*area_um2 + edge*perim_um)*1000.0 if cpersq else 0.0
    # R estimate needs geometry; give sheet stats
    print(f'oas={oas}')
    print(f'layer={tl} datatype={td} name={lname}')
    print(f'shapes={acc.n} area_um2={area_um2:.6f} perim_um={perim_um:.3f}')
    print(f'stack: rpersq={rpersq} cpersqdist_pf_um2={cpersq} edgecap_pf_um={edge}')
    print(f'est_plate_plus_fringe_C_FF={C_ff:.3f} (area+perimeter estimate, not per-net)')
