#!/usr/bin/env python3
"""RELATIONS.md stress regressions: the acceptance gate for algorithmic changes.

  stress_suite.py list
  stress_suite.py run  --tier quick|full|rot400|large [--out DIR] [--exe src/MAGPARSER.exe]
                       [--only NAME[,NAME]] [--keep-going]

Each case binds RELATIONS.md atoms to layers of a design (plain, rotated, or a CTR
`decl arraydesign ... ROT` replica), generates self-checking CTR with trs/relations_stress.py and
runs it under memwatch.py (shared-memory guard).  Rules:
  * 0 / 90k degrees: every identity is exact (ASSERT_ZERO);
  * other angles: depth-1 identities exact, chained ones ASSERT_THIN k (k = snap depth, dbu);
  * selector (9E-DIM) identities only on box (Manhattan, non-anyangle) designs;
  * every suite carries negative controls that must fail.
A script case that lacks its input or tool exits with 77 and is reported as SKIP.
Exit 0 only when every case passes or is skipped; results in <out>/summary.json.
"""
import argparse, glob, json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
GEN = os.path.join(ROOT, 'trs', 'relations_stress.py')
MEMWATCH = os.path.join(HERE, 'memwatch.py')
D = os.environ.get('STRESS_DESIGNS', '/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS')
SDT = f'{D}/SMALL_SDT/SMALL_SDT_C.oas'
SDT16S = f'{D}/ROTATION/SDT16S_R%03d.oas'
MW1 = f'{D}/ROTATION_1DEG/MW_R%03d.oas'
MW4X4 = os.environ.get('STRESS_MW4X4', '/home/skoranne/MW4x4.oas')
K_SKIP = 77                                       # exit status of a script case that could not run
L4 = 'A=L65_D20,B=L66_D20,C=L67_D20,D=L68_D20'
L2 = 'A=L65_D20,B=L66_D20'
L3 = 'A=L65_D20,B=L66_D20,C=L68_D16'


def case(name, tier, layers, rtier, design=None, array=None, anyangle=False, thin='0', per_ctr=400, shard=None,
         script=None):
    return dict(name=name, tier=tier, layers=layers, rtier=rtier, design=design, array=array,
                anyangle=anyangle, thin=thin, per_ctr=per_ctr, shard=shard, script=script)


def cases():
    C = [
        # ---- quick (minutes): run before every acceptance test
        case('q_cgal_gold_clips', 'quick', '', '', script=[os.path.join(HERE, 'cgal_gold', 'run_cgal_gold.sh'),
                                                             '--xcheck', '12']),
        case('q_bandinv', 'quick', '', '', script=[os.path.join(HERE, 'bandinv', 'run_bandinv.sh')]),
        case('q_sdt_r000_box4', 'quick', L4, 'quick', design=SDT),
        case('q_sdt16s_r090_aa', 'quick', L2, 'quick', design=SDT16S % 90, anyangle=True),
        case('q_sdt16s_r015_aa', 'quick', L2, 'quick', design=SDT16S % 15, anyangle=True, thin='auto'),
        case('q_sdt16s_r030_aa', 'quick', L2, 'quick', design=SDT16S % 30, anyangle=True, thin='auto'),
        case('q_arr1x2_r015_aa', 'quick', L2, 'quick', array=(SDT16S % 0, 'COLS 2 ROWS 1 GAP 1000 ROT 15'),
             anyangle=True, thin='auto'),
        case('q_arr2x2_r000_box', 'quick', L4, 'quick', array=(SDT, 'COLS 2 ROWS 2 GAP 0 ROT 0')),
        # ---- full (hours / overnight): every identity of RELATIONS.md
        case('f_census_sdt2x2', 'full', '', '', script=[os.path.join(HERE, 'census', 'run_census.sh'),
                                                         os.path.join(ROOT, 'src', 'TRAPCENSUS.exe')]),
        case('f_sdt_r000_box_all', 'full', L4, 'full', design=SDT, per_ctr=1000),
        case('f_arr2x2_r090_box_all', 'full', L4, 'full', array=(SDT, 'COLS 2 ROWS 2 GAP 3000 ROT 90'), per_ctr=1000),
        case('f_sdt16s_r015_bool3', 'full', L3, 'bool', design=SDT16S % 15, anyangle=True, thin='auto'),
        case('f_sdt16s_r030_bool3', 'full', L3, 'bool', design=SDT16S % 30, anyangle=True, thin='auto'),
        case('f_sdt16s_r045_bool2', 'full', L2, 'bool', design=SDT16S % 45, anyangle=True, thin='auto'),
    ]
    # ---- rot400: the existing rotated designs; each design runs a 1/20 shard of the quick set
    # (every quick relation runs on >= 18 (design, angle) pairs), multiples of 90 exact
    for k, f in enumerate(sorted(glob.glob(f'{D}/ROTATION_1DEG/MW_R*.oas')) +
                          sorted(glob.glob(f'{D}/ROTATION/SDT16S_R*.oas'))):
        base = os.path.basename(f)[:-4]
        ang = int(base.split('_R')[-1])
        C.append(case(f'r_{base}', 'rot400', L2, 'quick', design=f, anyangle=True,
                      thin='0' if ang % 90 == 0 else 'auto', shard=f'{k % 20}/20'))
    # ---- large: MW4x4 replicas (4x4, 16x16) at 0/15/30 degrees; range/extent gate now, the
    # banded out-of-core census at 1e11 trapezoids attaches here (plan phases 4-5)
    for n in (4, 16):
        for ang in (0, 15, 30):
            C.append(case(f'l_mw4x4_a{n}x{n}_r{ang:03d}_dry', 'large', L2, 'quick',
                          array=(MW4X4, f'COLS {n} ROWS {n} GAP 20000 ROT {ang} DRYRUN'),
                          anyangle=ang % 90 != 0, thin='auto' if ang % 90 else '0'))
    return C


def run_case(c, out, exe, mw):
    d = os.path.join(out, c['name'])
    os.makedirs(d, exist_ok=True)
    if c['script']:
        t0 = time.time()
        p = subprocess.run(c['script'], capture_output=True, text=True)
        open(os.path.join(d, 'run.out'), 'w').write(p.stdout + p.stderr)
        info = [l for l in p.stdout.splitlines() if l.startswith(('==', '[SKIP]')) or 'FAIL' in l][:12]
        return dict(name=c['name'], status={0: 'PASS', K_SKIP: 'SKIP'}.get(p.returncode, 'FAIL'), rc=p.returncode,
                    seconds=round(time.time() - t0, 1), info=info)
    g = [sys.executable, GEN, 'gen', '--out', d, '--layers', c['layers'], '--tier', c['rtier'],
         '--per-ctr', str(c['per_ctr']), '--thin', c['thin']]
    g += ['--array', c['array'][0], c['array'][1]] if c['array'] else ['--design', c['design']]
    if c['anyangle']:
        g.append('--anyangle')
    if c['shard']:
        g += ['--shard', c['shard']]
    subprocess.run(g, check=True, stdout=subprocess.DEVNULL)
    t0 = time.time()
    if c['array'] and 'DRYRUN' in c['array'][1]:
        ctr = sorted(glob.glob(os.path.join(d, 'rel_*.ctr')))[0]
        p = subprocess.run([exe, ctr, '64'], cwd=d, capture_output=True, text=True)
        txt = p.stdout + p.stderr
        ok = p.returncode == 0 and 'arraydesign DRYRUN' in txt and 'ERROR' not in txt
        info = [l for l in txt.splitlines() if 'INFO: arraydesign' in l or 'ERROR' in l]
        return dict(name=c['name'], status='PASS' if ok else 'FAIL', seconds=round(time.time() - t0, 1), info=info)
    p = subprocess.run([sys.executable, MEMWATCH, '--rss-gb', str(mw), '--', sys.executable, GEN, 'run', d,
                        '--exe', exe], capture_output=True, text=True)
    open(os.path.join(d, 'run.out'), 'w').write(p.stdout + p.stderr)
    status = {0: 'PASS', 1: 'FAIL'}.get(p.returncode, 'ERROR')
    summ = [l for l in p.stdout.splitlines() if l.startswith('== SUMMARY') or 'FAIL ' in l][:12]
    return dict(name=c['name'], status=status, rc=p.returncode, seconds=round(time.time() - t0, 1), info=summ)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cmd', choices=['list', 'run'])
    ap.add_argument('--tier', default='quick')
    ap.add_argument('--out', default=os.path.join(os.environ.get('TMPDIR', '/tmp'), 'stress_runs'))
    ap.add_argument('--exe', default=os.path.join(ROOT, 'src', 'MAGPARSER.exe'))
    ap.add_argument('--only', default=None)
    ap.add_argument('--rss-gb', type=float, default=48.0)
    ap.add_argument('--keep-going', action='store_true')
    a = ap.parse_args()
    sel = [c for c in cases() if c['tier'] == a.tier]
    if a.only:
        want = set(a.only.split(','))
        sel = [c for c in cases() if c['name'] in want]
        unknown = want - {c['name'] for c in sel}
        if unknown:
            sys.exit('stress_suite: no such case: ' + ', '.join(sorted(unknown)) + ' (see list)')
    if a.cmd == 'list':
        for c in sel:
            src = ' '.join(c['script']) if c['script'] else (c['array'][0] + ' [' + c['array'][1] + ']' if c['array'] else c['design'])
            print(f"{c['name']:34s} {c['rtier']:5s} thin={c['thin']:4s} {c['layers']:40s} {src}")
        print(f'{len(sel)} case(s) in tier {a.tier}')
        return
    out = os.path.join(a.out, a.tier)
    os.makedirs(out, exist_ok=True)
    res = []
    for c in sel:
        r = run_case(c, out, os.path.abspath(a.exe), a.rss_gb)
        res.append(r)
        print(f"[{r['status']}] {r['name']} ({r['seconds']} s)", flush=True)
        for l in r['info']:
            print('    ' + l)
        json.dump(res, open(os.path.join(out, 'summary.json'), 'w'), indent=1)
        if r['status'] not in ('PASS', 'SKIP') and not a.keep_going:
            break
    skip = [r['name'] for r in res if r['status'] == 'SKIP']
    bad = [r for r in res if r['status'] not in ('PASS', 'SKIP')]
    print(f"== stress tier {a.tier}: {len(res) - len(bad) - len(skip)}/{len(sel)} cases pass" +
          (f", {len(skip)} skipped: {', '.join(skip)}" if skip else '') + ' ==')
    sys.exit(0 if not bad and len(res) == len(sel) else 1)


if __name__ == '__main__':
    main()
