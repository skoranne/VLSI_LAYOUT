#!/usr/bin/env python3
# File   : compare_tracers.py
# Purpose: How accurate are the real programs on a Persian design (measurement, not a test)?
#            Ghostscript  the segments its arc operator makes, read back with pathforall
#            potrace      the tracer in Inkscape's Trace Bitmap, on the layers drawn as bitmaps
#          Deviation is from the exact circle, or from the design's 1 dbu flattening (NAME.loops.json).
#          C2CURVE.exe -compare measures the same for our curves and for the methods as Fortran code.
#   compare_tracers.py DIR/NAME      needs gs, potrace, numpy, scipy
import json
import os
import re
import subprocess
import sys
import tempfile
import time

import numpy as np
from scipy.spatial import cKDTree

R0 = 32045
J = json.load(open(sys.argv[1] + '.loops.json'))['layers']
os.chdir(tempfile.mkdtemp(prefix='tracers_'))


def ev(P,t):
    s=1-t; return (s**3)[:,None]*P[0]+(3*s*s*t)[:,None]*P[1]+(3*s*t*t)[:,None]*P[2]+(t**3)[:,None]*P[3]


def raster(loops,x0,y0,px,n):
    im=np.zeros((n,n+1),np.int8); yc=y0+(np.arange(n)+.5)*px
    for L in loops:
        P=np.array(L,float); Q=np.roll(P,-1,0)
        for (ax,ay),(bx,by) in zip(P,Q):
            if ay==by: continue
            lo,hi=min(ay,by),max(ay,by)
            i0=max(0,int(np.ceil((lo-y0)/px-.5))); i1=min(n,int(np.ceil((hi-y0)/px-.5)))
            if i1<=i0: continue
            r=np.arange(i0,i1); x=ax+(yc[r]-ay)*(bx-ax)/(by-ay); c=np.clip(np.ceil((x-x0)/px-.5).astype(int),0,n); im[r,c]^=1
    return np.cumsum(im,1)[:,:n]%2


for r in (3*R0,26*R0):
    S=100.0  # dbu per point, so that the page coordinates stay small
    ps=f"/w {{ 20 string cvs print ( ) print }} def 7200 7200 translate newpath 0 0 {r/S} 0 360 arc {{w w (m\n) print}}{{w w (l\n) print}}{{w w w w w w (c\n) print}}{{}} pathforall quit"
    o=subprocess.run(['gs','-q','-dNODISPLAY','-dBATCH','-dNOSAFER','-c',ps],capture_output=True,text=True).stdout
    cur=None;e=0;n=0
    for l in o.split('\n'):
        f=l.split()
        if not f: continue
        v=[float(x) for x in f[:-1]]; pts=np.array(v).reshape(-1,2)[::-1]*S if f[-1]!='m' else np.array(v)[None,::-1]*S
        pts=np.array([[v[i+1],v[i]] for i in range(0,len(v),2)][::-1])*S
        if f[-1]=='c':
            n+=1; p=ev(np.vstack([cur[None],pts]),np.linspace(0,1,201)); e=max(e,np.abs(np.hypot(*p.T)-r).max())
        cur=pts[-1]
    print(f'Ghostscript {r/1000:.0f} um circle: {n} segments, max deviation {e:.1f} dbu')

for name in ('SHAMSEH','ISLIMI','GIRIH_A'):
    loops=J[name]['loops']; A=np.vstack([np.array(L,float) for L in loops]); w=np.ptp(A,0).max()*1.02; c=(A.max(0)+A.min(0))/2
    dense=[]
    for L in loops:
        P=np.array(L,float);Q=np.roll(P,-1,0);m=np.maximum(1,np.ceil(np.hypot(*(Q-P).T)/20)).astype(int)
        for p,q,k in zip(P,Q,m): dense.append(p+(q-p)*(np.arange(k)/k)[:,None])
    T=cKDTree(np.vstack(dense))
    for n in (2000,8000):
        px=w/n; x0,y0=c-w/2; im=raster(loops,x0,y0,px,n)
        open('i.pbm','wb').write(b'P4\n%d %d\n'%(n,n)+np.packbits(im[::-1].astype(np.uint8),axis=1).tobytes())
        t=time.time(); subprocess.run(['potrace','-b','svg','--flat','-u','100','-o','i.svg','i.pbm'],check=True); t=time.time()-t
        s=open('i.svg').read(); g=re.search(r'translate\(([-\d.]+),([-\d.]+)\) scale\(([-\d.]+),([-\d.]+)\)',s); tx,ty,sx,sy=map(float,g.groups())
        d=' '.join(re.findall(r'<path d="([^"]*)"',s)); tok=re.findall(r'[a-zA-Z]|-?[\d.]+',d); i=0;cur=start=np.zeros(2);cmd='';E=[];kink=[];seg=0;prev=None
        H=float(re.search(r'height="([\d.]+)pt"',s)[1])
        W=lambda p: np.stack([x0+(tx+sx*p[...,0])*px,y0+(H-(ty+sy*p[...,1]))*px],-1)
        while i<len(tok):
            if tok[i].isalpha(): cmd=tok[i]; i+=1
            if cmd in 'zZ': cur=start; prev=None; continue
            k={'m':1,'l':1,'c':3}[cmd.lower()]; v=np.array(tok[i:i+2*k],float).reshape(-1,2); i+=2*k
            v=v+cur if cmd.islower() else v
            if cmd in 'mM': cur=start=v[0]; cmd='l' if cmd=='m' else 'L'; prev=None; continue
            P=np.vstack([cur,cur+(v[0]-cur)/3,cur+(v[0]-cur)*2/3,v[0]]) if k==1 else np.vstack([cur,v])
            tt=np.linspace(0,1,33); s1=1-tt; X=(s1**3)[:,None]*P[0]+(3*s1*s1*tt)[:,None]*P[1]+(3*s1*tt*tt)[:,None]*P[2]+(tt**3)[:,None]*P[3]
            E.append(T.query(W(X))[0]); seg+=1
            a=P[1]-P[0];
            if prev is not None and np.hypot(*a)>0 and np.hypot(*prev)>0 and k==3: kink.append(abs(np.arctan2(prev[0]*a[1]-prev[1]*a[0],prev@a)))
            prev=P[3]-P[2]; cur=v[-1]
        E=np.concatenate(E); K=np.array(kink);
        print(f'potrace {name:8s} {n:5d}^2 pixel {px:6.0f} dbu: {seg:5d} segments, max {E.max():7.1f} rms {np.sqrt((E**2).mean()):6.1f} dbu ({E.max()/px:.2f} pixel), smooth joints kink median {np.median(K[K<.5]):.1e} max {K[K<.5].max():.2f} rad, {t:.2f} s')
