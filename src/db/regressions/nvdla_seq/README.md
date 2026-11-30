# NV_NVDLA_top sequential-load / array self-tests

Self-checking MAGPARSER CTR regressions for
`/scratch1/skoranne/LARGE_DESIGNS/NV_NVDLA_top_out/NV_NVDLA_top.oas` (external, not checked in).

## Layout

- `NV_NVDLA_1x1.oas .. NV_NVDLA_16x16.oas`: tiny OASIS wrapper files. Each contains an empty
  `NV_NVDLA_top` cell stub placed in an NxN grid with deterministic pseudo-random rotations.
- `NV_NVDLA_*_SELFTEST.ctr`: self-checking CTRs. They use sequential multi-file hierdesign load:
  `decl hierdesign d = ${NV_NVDLA_BASE_OASIS:-...} <WRAPPER.oas>` so wrapper placements resolve cells from BASE.
- `gen_nvdla_ctrs.py`: regenerates CTRs.

## Environment variables

MAGPARSER expands `$VAR` and `${VAR}` and `${VAR:-default}` in CTR file path arguments
(decl design/hierdesign/output, exec oasout/propdump, etc.). Set `NV_NVDLA_BASE_OASIS`
to override the default NV_NVDLA_top OASIS location, e.g.:

```sh
export NV_NVDLA_BASE_OASIS=/Users/skoranne/LARGE_DESIGNS/NV_NVDLA_top_out/NV_NVDLA_top.oas
```

## Run

```sh
cd src
./MAGPARSER.exe db/regressions/nvdla_seq/NV_NVDLA_BASE_SELFTEST.ctr 64
./MAGPARSER.exe db/regressions/nvdla_seq/NV_NVDLA_2x2_SELFTEST.ctr 64
# 4x4/8x8/16x16 are heavier (16, 64, 256 instances)
```

## Verified

- Sequential multi-file hierdesign load: small smoke test + NV_NVDLA BASE and 2x2 PASS (all ASSERT_ZERO).
- 4x4/8x8/16x16 CTRs/wrappers generated; run as capacity allows.
