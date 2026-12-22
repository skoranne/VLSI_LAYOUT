# Independent Zhang-Suen (CACM 27(3) 1984), numpy, row-major image, P2 = row above, clockwise.
# Reference for fixtures/zs_reference.txt (checked against CircleFrac.zhang_suen in test_circlefrac.jl).
# usage: python3 zs_reference.py DIR   (DIR/NAME.in: bitmap rows = y index 1..ny, '0'/'1' per x;
#        DIR/NAME.jl.out: the Julia skeleton to compare; writes DIR/NAME.ref.out)
# Note: skimage.morphology.skeletonize(method='zhang') is not this algorithm (it uses the G1-G3
# conditions of Lam, Lee and Suen 1992) and gives different skeletons.
import numpy as np, glob, sys
def zs(A):
    I = np.pad(A.astype(np.uint8), 1)
    while True:
        changed = False
        for step in (0, 1):
            c = I[1:-1, 1:-1]
            P = [I[:-2,1:-1], I[:-2,2:], I[1:-1,2:], I[2:,2:], I[2:,1:-1], I[2:,:-2], I[1:-1,:-2], I[:-2,:-2]]  # P2..P9
            B = sum(p.astype(int) for p in P)
            T = sum(((P[k] == 0) & (P[(k+1) % 8] == 1)).astype(int) for k in range(8))
            P2, P3, P4, P5, P6, P7, P8, P9 = P
            if step == 0: cond = (P2*P4*P6 == 0) & (P4*P6*P8 == 0)
            else:         cond = (P2*P4*P8 == 0) & (P2*P6*P8 == 0)
            d = (c == 1) & (B >= 2) & (B <= 6) & (T == 1) & cond
            if d.any():
                c[d] = 0; changed = True
        if not changed: return I[1:-1, 1:-1].astype(bool)
for f in sorted(glob.glob(sys.argv[1] + '/*.in')):
    k = f[:-3]
    A = np.array([[ch == '1' for ch in l.strip()] for l in open(f)])      # row = j-1 (y up)
    ours = np.array([[ch == '1' for ch in l.strip()] for l in open(k + '.jl.out')])
    ref = zs(A[::-1])[::-1]                                               # flip: row-down image
    print(k.split('/')[-1], 'ref', ref.sum(), 'ours', ours.sum(), 'identical', bool((ref == ours).all()))
    np.savetxt(k + '.ref.out', ref.astype(int), fmt='%d', delimiter='')
