# PIC router (`db_picroute`, `pic_router_*`)

`src/db/pic_route.cpp` routes photonic waveguides and electrical wires between ports at any
angle. Use it through the C ABI in `src/db/pic_api.h`, which `liblayoutdb.{a,so}` and
`libmagpic.so` both export, or through the `db_picroute` command-line tool.

## Model

- **Port**: `x, y` and `width` in dbu, plus `angle` in degrees. The angle is the direction the
  route leaves the device.
- **Route**: a centre-line polyline from port a to port b. Each interior corner is filleted with
  a bend:
  - `arc`: a circular arc with tangent length R·tan(φ/2);
  - `euler`: clothoid, then circular arc, then clothoid. `euler_p` is the fraction of the turn
    angle spent in the two clothoids. The curve is memoised per (angle, step), shared between
    threads (`PIC_ROUTE_NOCACHE=1` turns this off; the output is identical either way);
  - `sharp`: no fillet (electrical).
- The centre line is sampled with a chord sagitta of at most `tol` (default 0.25 dbu) and swept
  into lattice polygons with a width profile.
- **Width profiles**:
  - the port width;
  - tapered: straights widened to `taper_width` with linear tapers of `taper_len` at each end.
    A straight shorter than `2*taper_len + min_wide_len` stays narrow;
  - electrical: one width per straight segment (`widths N w...`). Each segment becomes a
    rectangle extended by half the neighbouring width at the corners (square join).
- **Route modes**:
  - `manhattan`: the classic Z, S, U, L and loop-around patterns. Waypoints are generated in
    the frame of port a, so the pattern is rotated with that port and is "Manhattan" relative
    to it, at any absolute angle;
  - `direct`: a straight of `min_straight` out of each port, then one straight between them at
    an arbitrary angle;
  - `waypoints`: the user's points at any angle.
- **Bundles**: n routes a[k] → b[k]. The ports are paired after sorting along the port line, so
  the routes do not cross. The turn positions are staggered by `pitch`, giving nested L/U and
  stepped Z bundles. The routes need not be Manhattan: for example, a bundle can be rotated
  30 degrees as a whole.
  - There is no fan-out (the `fanout` option is reserved): routes keep the port spacing, so the
    port pitch must already satisfy the spacing rule.
  - Electrical bundles (`bend sharp`, per-segment widths) work the same way.

## Command line

```
db_picroute SPEC [-o OUT.oas] [-threads N] [-cells] [-bench] [-repeat K] [-digest]
```

The SPEC is free-form text, in dbu and degrees, with `#` comments:

```
opts layer 1 dt 0 bend euler radius 10000 euler_p 0.3 min_straight 1000 tol 0.25 pitch 3000
route manhattan 0 0 0 500   100000 40000 180 500
route direct    0 0 30 500   80000 50000 225 500
route waypoints 0 0 0 500    90000 0 0 500   wp 2 30000 10000 60000 -12000
route manhattan 0 0 0 1000   50000 30000 180 1000  widths 3 1000 2000 1000   # electrical
bundle 3
0 0 0 500  80000 40000 180 500
0 3000 0 500  80000 43000 180 500
0 6000 0 500  80000 46000 180 500
```

- `-cells`: each route goes in its own cell `R<i>`, placed in `TOP`.
- `-digest`: prints an order-independent digest (polygon count, vertex count, hash sum/xor),
  used to check that optimisations and different thread counts give identical output.
- `-bench`: prints the best time of `-repeat K` runs.

## Benchmarks

All runs: GB10 (aarch64); 8192 routes = 64 bundles × 128 wires (`gen_specs.py` `bench_large`).

| case | 1 thread | 8 threads |
|---|---|---|
| arc bends | 41.6 ms | 7.7 ms |
| Euler bends, before the curve memo | 7.10 s | 0.93 s |
| Euler bends, with the memo | 57 ms | 12.9 ms |

- Writing the 8192 per-route cells to OASIS takes 0.17 s, with 103 MB RSS and a 2.98 MB file.
- The Euler-bend digests are identical with and without the memo, and at 1 and 8 threads:
  `n=8192 v=3620864 hsum=c6b939dae0c4daf4`.

## Validation

`src/regress/pic/run_pic_regression.sh` checks each OASIS output in KLayout
(`kl_route_check.py`):

- each route is one merged polygon with no self-overlap;
- routes do not overlap: the sum of the per-route areas equals the merged area;
- no space violation below the given space;
- no width violation below width−2 dbu.

The width check ignores corners of 80 degrees or more, because rotated end caps round to
slightly acute corners.

The cases are:

- `route_cases`: 37 routes, Z/S/U/L/loop, direct at 30, 45 and 17.3 degrees, arbitrary
  waypoints, and Z/L/U plus 30-degree-rotated bundles;
- the same cases with Euler bends;
- tapered routes;
- electrical routes with per-segment widths;
- `bench_small`: 1024 routes.

`bench_large` and `bench_euler` (8192 routes each) are checked by digest only (identical
output at 1 and 8 threads and with/without the memo). A KLayout check of all 8192 route
cells did not finish within 900 s.
