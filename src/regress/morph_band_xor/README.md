# Morphology / Render-Band / XOR Identity Regression

Verifies the universal Minkowski boundary identity:

$$\big(\text{GROW}(X, a) \setminus \text{SHRINK}(X, a)\big) \;\oplus_{\text{XOR}}\; \text{RENDER\_BAND}(\partial X, a) = \emptyset$$

where $\text{RENDER\_BAND}(\partial X, a)$ is constructed independently by sweeping a pen of halfwidth $a$ around every closed boundary loop of $X$ (both outer contours and inner holes).

## Test cases

1. **Rectilinear L-shape + narrow-tooth comb** (`L1`, $a = 1.0\,\mu\text{m}$, square pen, `grow_mode 2`): comb teeth are narrower than $2a$ so `SHRINK` completely annihilates them while `GROW` bridges the gaps; `ASSERT_ZERO` verifies exact zero XOR area.
2. **30°-rotated square** (`L2`, $a = 1.5\,\mu\text{m}$, round pen, `grow_mode 6 64`).
3. **5-petal Persian rose** (`L3`, $r(\theta) = 50 + 18\cos(5\theta)\,\mu\text{m}$, $a = 3.0\,\mu\text{m}$, round pen).
4. **8-petal deep Persian rose** (`L4`, $r(\theta) = 50 + 25\cos(8\theta)\,\mu\text{m}$, $a = 6.0\,\mu\text{m}$, round pen): concave valleys narrower than $2a$ are bridged by `GROW` while petal necks are pinched by `SHRINK`.
5. **6-petal Persian rose with concentric inner hole** (`L5`, $a = 2.5\,\mu\text{m}$, round pen on both outer and inner boundaries).

## DAG / TRS optimizer disabled

`morph_band_xor.ctr` explicitly sets `var trs_enable 0`, `var trs_rules none`, and `var dag_gc 0` so the compile-time CTR optimizer cannot fold or elide the `GROW`/`SHRINK`/`NOT`/`XOR` chain.

## Running

```bash
# End-to-end MAGPARSER CTR regression (from src/):
bash regress/morph_band_xor/run_morph_band_xor.sh ./MAGPARSER.exe

# Stand-alone Fortran unit test (also covers native C2 NURBS / NurbsBoolModule):
make -f Makefile.<mac|ifx|nvf|gfortran> test_morph_band_xor.exe && ./test_morph_band_xor.exe
```
