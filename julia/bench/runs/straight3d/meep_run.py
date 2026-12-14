import time, sys, numpy as np
t0 = time.time()
import meep as mp
mp.verbosity(0)
def P(xs, ys, e):
    return mp.Prism([mp.Vector3(x, y) for x, y in zip(xs, ys)], height=mp.inf, material=mp.Medium(epsilon=e))
def P3(xs, ys, e, zc, h):
    return mp.Prism([mp.Vector3(x, y, zc - h/2) for x, y in zip(xs, ys)], height=h, material=mp.Medium(epsilon=e))
fcen, df, nf = 0.6451612903225806, 0.1, 11
geometry = [mp.Block(center=mp.Vector3(0,0,-25.11),size=mp.Vector3(mp.inf,mp.inf,50.0),material=mp.Medium(epsilon=2.085136)),
    mp.Block(center=mp.Vector3(0,0,-0.0650000000000001),size=mp.Vector3(mp.inf,mp.inf,0.09),material=mp.Medium(epsilon=2.085136)),
    P3([-10.0,10.0,10.0,-10.0],[-0.25,-0.25,0.25,0.25],12.09439729,-0.0650000000000001,0.09),
    mp.Block(center=mp.Vector3(0,0,0.009999999999999898),size=mp.Vector3(mp.inf,mp.inf,0.06),material=mp.Medium(epsilon=2.085136)),
    P3([-10.0,10.0,10.0,-10.0],[-0.25,-0.25,0.25,0.25],12.09439729,0.009999999999999898,0.06),
    mp.Block(center=mp.Vector3(0,0,0.0749999999999999),size=mp.Vector3(mp.inf,mp.inf,0.07),material=mp.Medium(epsilon=2.085136)),
    P3([-10.0,10.0,10.0,-10.0],[-0.25,-0.25,0.25,0.25],12.09439729,0.0749999999999999,0.07),
    mp.Block(center=mp.Vector3(0,0,25.0),size=mp.Vector3(mp.inf,mp.inf,49.78),material=mp.Medium(epsilon=2.085136))]
cell = mp.Vector3(9.0, 3.6, 3.02)
src = [mp.EigenModeSource(src=mp.GaussianSource(fcen, fwidth=df), center=mp.Vector3(-3.3,0.0,0.0),
       size=mp.Vector3(0,2.0,1.42), eig_band=1, eig_parity=mp.NO_PARITY, eig_match_freq=True,
       direction=mp.NO_DIRECTION, eig_kpoint=mp.Vector3(1))]
sim = mp.Simulation(cell_size=cell, boundary_layers=[mp.PML(0.8)], geometry=geometry, sources=src,
                    resolution=30.0, default_material=mp.Medium(epsilon=1.0),
                    Courant=0.5, dimensions=3)
mons = [sim.add_mode_monitor(fcen, df, nf, mp.ModeRegion(center=mp.Vector3(-1.5,0.0,0.0), size=mp.Vector3(0,2.0,1.42))), sim.add_mode_monitor(fcen, df, nf, mp.ModeRegion(center=mp.Vector3(3.3,0.0,0.0), size=mp.Vector3(0,2.0,1.42)))]
lines = []
lflux = []
harm = None
sim.init_sim()
t1 = time.time()
if harm is None:
    sim.run(until=170.0)
else:
    sim.run(mp.after_sources(harm), until=170.0)
t2 = time.time()
out = open("/scratch1/skoranne/PNR_EXPERIMENT/pic_curvilinear/VLSI_LAYOUT/julia/bench/runs/straight3d/meep_result.txt", "w")
def w(name, arr):
    arr = np.asarray(arr).ravel()
    if np.iscomplexobj(arr):
        out.write(name + "_re " + " ".join(repr(float(v)) for v in arr.real) + "\n")
        out.write(name + "_im " + " ".join(repr(float(v)) for v in arr.imag) + "\n")
    else:
        out.write(name + " " + " ".join(repr(float(v)) for v in arr) + "\n")
w("freqs", mp.get_flux_freqs(mons[0]) if mons else np.linspace(fcen-df/2, fcen+df/2, nf))
for i, m in enumerate(mons):
    r = sim.get_eigenmode_coefficients(m, [1], eig_parity=mp.NO_PARITY)
    w("ap%d" % i, r.alpha[0, :, 0]); w("am%d" % i, r.alpha[0, :, 1])
    w("flux%d" % i, mp.get_fluxes(m))
    if i == 0:
        fm = mp.get_flux_freqs(m); kc = nf // 2
        w("neff", [r.kdom[kc].x / fm[kc]])
for i, l in enumerate(lines):
    ez = np.array([sim.get_dft_array(l, mp.Ez, k) for k in range(nf)])   # [f, x]
    hx = np.array([sim.get_dft_array(l, mp.Hx, k) for k in range(nf)])
    (xs, ys, zs, ws) = sim.get_array_metadata(dft_cell=l)
    w("lx%d" % i, np.asarray(xs) + 0.0)
    w("lez%d" % i, ez); w("lhx%d" % i, hx)   # [f, x] row-major -> x fastest
    w("lflux%d" % i, mp.get_fluxes(lflux[i]))
if harm is not None:
    w("hf", [m.freq for m in harm.modes]); w("hq", [m.Q for m in harm.modes]); w("ha", [abs(m.amp) for m in harm.modes])
w("cells", [np.prod([max(1, round(v * 30.0)) for v in (9.0, 3.6, 3.02)])])
w("steps", [sim.timestep()])
w("t_setup", [t1 - t0]); w("t_run", [t2 - t1])
out.close()
