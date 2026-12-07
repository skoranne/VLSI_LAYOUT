# Review resolution, workstream w1 (CTR interpreter)

Scope: `src/controlparser.f90`, `src/magparser.f90`, `src/design.f90` (Layer field + one helper),
`src/trs_optimizer.f90`, `src/fascl.f90`. Review: `docs/REVIEW_2026-12.md` (Top 12 and
"Stability (more)").

Tests: `bash src/regress/review/w1/run.sh [MAGPARSER.exe]` (exit status = number of failures,
one PASS/FAIL line per test). On master 334dac5 it reports 28 failures out of 29 tests (only
`neg/n16_unknown_op`, an error that already existed, passes); on this branch 0.

| ID | Problem | Resolution | Test | Status |
|---|---|---|---|---|
| Top-1 | `X = X op Y` (LHS is also an operand) is unsafe: segfault in INTERACT, wrong GROW, `intent(out)` aliasing on the GPU AND | `ParseControlFile`: after the operands are resolved, if the LHS is associated with RHS1 or with a real RHS2 (not a `nothing` reference) the op writes into a scratch Layer; `LayerMoveInto` (new, `design.f90`) then moves the result into the LHS in O(1) (boxes, compact parts, trapezoids, properties, state). One guard in front of both dispatchers, so it covers banded, expanded `Calculate*`, selectors, morphology and the any-angle paths. ASSERT_ZERO/ASSERT_THIN/WORMHOLE do not write their LHS, so the scratch is dropped for them. | `t01_alias_interact`, `t13_alias_banded` (compact operands, banded AND/OR/GROW/INTERACT in place), `t02_alias_grow_and` (GROW/SHRINK/SIZE/AND/NOT/OR in place, `x = x + x`, `x * x`, `x ^ x`, `x @ x`, `y = x + x`) | FIXED |
| Top-2 | "n_used == 0 means restore from disk": an empty operand fails with `'OLD' specified ...`; with `temporary_layers 2` a stale spill file of an earlier run is read; `temp_folder /tmp/x` gives `/tmp/xt1_MTL_e` | New `Layer%on_disk` (`design.f90`), set only by `writeSingleLayer` after it really wrote the layer, or for an output-db layer whose file exists when the output `.mag` is declared; cleared by `ClearLayer` and on every assignment (`ForgetSpill`). All 13 `if (n_used == 0) RestoreSnapToLayer` sites are replaced by one `RestoreIfSpilled` per operand (also in `exec measure/count/area/bbox`). Spill names are built with `path_join` and carry `.p<pid>_<run>`, so two runs (or a rerun) in one folder never share a file. A reassigned layer's spill file is deleted; every spill file of the run is deleted at exit (`TempFilesCleanup`, also via `atexit` on `error stop`). A flushed `.oas` layer used again is now a clear error instead of reading OASIS as a snap file. | `t03_empty_operand`, `t04_spill_rerun` (rev_B r1/r2 scenario plus planted stale files), `t05_temp_folder_join` | FIXED |
| Top-3 | Parser drops input silently: `a + b + c`, `1e+2`, `GROW nothing 1 2`, missing SIZE value reuses the previous one, `Exec`/TAB lines skipped with exit 0, `decl d  =  f`, `!=` | `NormalizeRunLine`: one blank/TAB tokenizer (`ctr_tokenize`); the operator is the token after RHS1 (no scan of the tail); a one-character Boolean takes exactly one operand; multi-word operators are joined (`NOT INSIDE EDGE`); argument counts per operator (GROW/SHRINK 1 or 4, SIZE/OVERUNDER/UNDEROVER/ASSERT_THIN 1, GRID 0-2, predicates up to 4 checked by `AnyAngleParsePredArgs`, others 0); every number is checked (`parse_real_tok`); errors stop with the line number. The interpreter reads the canonical form, so the 8 list-directed `read(rest,*) buf1, buf2, rvar...` are gone. Keywords and `exec` sub-commands are case-insensitive (as in TRS), TABs outside strings are blanks (`detab_line`), `START/END CONNECT ZONE` (TRS markers) are accepted, an unknown keyword is an error. `decl` splits on `=` with any spacing, checks the kind, one name, one file for design/output/memory. Invalid predicate arguments are now an error (was: message, result cleared, exit 0). | `t06_parser_ok` (positives) and `neg/n01..n16` (each must fail with its message) | FIXED |
| Top-4 | DAG GC keyed on the spelled name frees a tech-aliased layer (`met1` vs `L68_20`) still used under its other name | `dag_build_eff`: after a design is loaded and tech-aliased, the last use of every layer index is the maximum over all names resolving to it; `dag_gc_layer` takes the max of that and the name-based last use. | `t08_tech_alias_gc` (rev_D t4) | FIXED |
| Top-5 | 32-entry design-db table without bounds check; duplicate `decl` accepted (flushed twice) | Table size 1024 with a checked limit (clear error); a duplicate db name in any `decl` (and `exec modedesign`) is an error (after `delete d` the name may be reused). | `t07_many_dbs` (41 dbs), `neg/n09_dup_decl` | FIXED |
| Top-12 (interp) | m4 temp file leaks on every `error stop`; CTR path spliced into `sh -c` (injectable); long CTR lines and 256-char `oasout` block lines truncated silently; `exec measure/count/area/bbox` print line+1 | Temp-file registry in `magparser.f90` (`TempFileRegister/Unlink/Cleanup`) with an `atexit` handler: the m4 file, its name helper and the TRS file are removed on every exit, including `error stop`. The m4 command passes both paths as POSIX single-quoted arguments (`shell_quote`, backslash via `achar(92)` because nvfortran treats `\` as an escape); `rm -f` shell calls replaced by `unlink`. Lines are read by `read_ctr_line` (non-advancing, detects overflow): a line over 4096 characters, or an `oasout` mapping line over 1024 (was 256), is an error with its line number; the liveness scan uses the same reader. m4/CTR open failures now `error stop` (they used `stop`, exit 0). Line numbers of the four metric commands fixed. | `neg/n13_long_line`, `t11_m4_cleanup`, `t12_ctr_path_injection`, line numbers checked in `t01`, `t02`, `t06` | FIXED |
| TRS | `parse_ctr` treated `exec run PROPERTY:...` (FASCL) as a layer op and scanned the lambda for operator characters | `split_exec_run` rejects a `PROPERTY:` LHS (the line is only scanned for uses); the operator is the first token after the operand, as in the interpreter (no scan for `+ @ * ...`, so `!=`/`1e+2` are not operators), and a Boolean with extra tokens is opaque. CTR lines longer than the TRS buffer (1024) skip the optimization with a warning instead of being truncated in the rewritten file. | `t10_trs_property` (`Ops before: 2`, was 3) | FIXED |
| FASCL | INT `+ - *` (and unary `-`) wrap on int64 overflow | `binop`: `add_overflows/sub_overflows/mul_overflows` checks; overflow is a FASCL runtime error (`INT overflow in *`), which stops the statement like the other runtime errors. | `t09_fascl_overflow` | FIXED |
| SAVE state | Module state persists across runs in one process (RPC jobs): `current_tech`, `abort_on_*` | `ResetInterpreterState`, called first in `ParseControlFile`: `current_tech`, `abort_on_xor`, `abort_on_assert_zero`, `debug_verbosity`, `temporary_layers`, `netxcheck_mode`, the DAG use tables. plus `BandResetState()` (W2, `band_exec.f90`: `band_override` and the heal-once cache). `anyangle_on` (anyangle_ops.f90) is outside this workstream's files and keeps its value. | (covered by every test starting from defaults; no RPC harness) | PARTIAL (`anyangle_on`) |
| W2-12d | PNUM table not installed when a spilled layer is restored | `diskdesign_impl.f90` `RestoreSnapToLayer`: `keep_pnum=.true.`, the stream's table (`pnum_len`) is moved into `pnumtable%arr`; `SaveLayerToSnap` points at the table only when it is allocated. Needs W2's spill format (cherry-picked 8e1a017). | W2 `test_spill_format`; `t04_spill_rerun` (restore path) | FIXED |
| W2-I/O-3 | `.bin` (KLBIN) detected by substring | `RestoreSnapToLayer`: suffix test on the trimmed name | code review (spill names no longer contain `.bin`) | FIXED |

## Branch contents from W2

At the coordinator's request this branch cherry-picks W2's `8e1a017` (spill/KLBIN format v2,
`keep_pnum`) and `faed685` (`band_exec.f90`, `BandResetState`), so it builds and tests with
the integration patch. The merge with W2's branch sees identical changes for those files.
W2's `band_vs_unbanded.ctr` passes here both as committed and with its
`var temporary_layers 2` line removed (the empty-operand workaround is no longer needed).

## Behaviour changes to be aware of

- CTRs that were silently wrong now stop with an error: unknown keywords, extra tokens, wrong
  argument counts, duplicate `decl`, lines over 4096 characters. A scan of all 179 checked-in
  CTR/m4 files finds only one affected line (`src/oasis_ctrs/MW_4x4_SELFTEST_OASIS.ctr:142`,
  a parenthesised expression that already failed with "RHS2 DB INDEX not located").
- `temporary_layers 2` spill files are now `<temp_folder>/<db>_MTL_<layer>.p<pid>_<n>` and are
  removed when the run ends; nothing outside the run read them (`exec init` printed
  "Reusing FILE" but no CTR relied on reusing one across runs).
- A spill/output layer flushed to `.oas` and then used as an operand is an error (it used to
  feed the OASIS file to the snap reader).
- In `X = X ASSERT_ZERO nothing` the operand is now checked before the LHS is touched (the
  compact path used to drop the operand's compact form first and pass vacuously).

## Results

- `src/regress/review/w1/run.sh`: master 28 FAIL / 29; this branch 29 PASS.
- `src/db/regressions/fascl/run_fascl_regression.sh` (KLayout 0.28 from /usr/bin): PASSED before and after.
- `regress.py run --tier quick --modes cpu` (final binary): 30 PASS / 5 FAIL; master baseline
  29 PASS / 6 FAIL. `regress.py compare`: 0 cases differ. Remaining failures are the known
  `ovlp_sq_gds`, `hier_ovlp`, `hier_fft16` and two cases whose helpers are not built in this
  worktree (`TRAPFIG.exe`, `RICTCMP.exe`). `db_xor_quick` failed in the baseline run and
  passes now (db code is unchanged, so likely environmental). Wall times vary 2-10x between
  runs on this shared host (load average 40-60); a back-to-back A/B of `topo_batch_00*` shows
  no systematic difference.
- W2 `band_vs_unbanded.ctr`: passes, with and without `var temporary_layers 2`.
