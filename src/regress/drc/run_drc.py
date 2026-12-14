#!/usr/bin/env python3
"""MAGPARSER `exec drc` (sky130 periphery BEOL) regression against KLayout's sky130A_mr.drc.

  run_drc.py [--exe MAGPARSER.exe] [--tmp DIR] [--seeds 1,2,3] [--no-klayout] [--update-expected]

1. gen_drc_unit.py: one violation per rule (missed by one 5 nm step) and its clean twin, each in
   its own slot; gen_drc_fuzz.py: random near-threshold layouts (polygons, duplicated cuts,
   off-grid vertices) for the given seeds.
2. MAGPARSER runs `exec drc d1 source=file csv=...` on each layout (and source=layers on the unit
   layout, reported only).
3. KLayout 0.30 (docker image hpretl/iic-osic-tools, or $KLAYOUT_DRC = a command taking
   <in.gds> <out.lyrdb>) runs sky130A_mr.drc (BEOL + OFFGRID, flat input). Every rule must have
   the same count and the same markers (edge pairs to the dbu, compare_drc.py --tol 0).
   Without KLayout (--no-klayout or no docker) the per-rule counts are compared with
   expected_klayout_counts.json (written by --update-expected from a KLayout run).
4. Unit slots: every "bad" slot carries a marker of its rule and no "ok" slot does (KLayout and
   MAGPARSER).
Exit status: number of failed checks."""
import argparse, json, os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import compare_drc as C

DOCKER_IMAGE = 'hpretl/iic-osic-tools:latest'
DECK = '/foss/pdks/sky130A/libs.tech/klayout/drc/sky130A_mr.drc'
FAILS = []


def check(cond, what):
    print('  %-4s %s' % ('ok' if cond else 'FAIL', what))
    if not cond:
        FAILS.append(what)


def run_klayout(gds, lyrdb):
    cmd = os.environ.get('KLAYOUT_DRC')
    if cmd:
        p = subprocess.run(cmd.split() + [gds, lyrdb], capture_output=True, text=True)
        return p.returncode == 0 and os.path.exists(lyrdb)
    if not shutil.which('docker'):
        return False
    d = os.path.dirname(os.path.abspath(lyrdb))
    gdir = os.path.dirname(os.path.abspath(gds))
    args = ['docker', 'run', '--rm', '--user', '%d:%d' % (os.getuid(), os.getgid()), '-v', '%s:%s' % (d, d)]
    if gdir != d:
        args += ['-v', '%s:%s' % (gdir, gdir)]
    args += ['-w', d, '--entrypoint', '/foss/tools/klayout/klayout', DOCKER_IMAGE, '-b', '-zz', '-r', DECK,
             '-rd', 'input=' + os.path.abspath(gds), '-rd', 'topcell=TOP', '-rd', 'report=' + os.path.abspath(lyrdb),
             '-rd', 'feol=false', '-rd', 'beol=true', '-rd', 'floating_metal=false', '-rd', 'offgrid=true',
             '-rd', 'seal=false', '-rd', 'thr=4']
    p = subprocess.run(args, capture_output=True, text=True)
    return p.returncode == 0 and os.path.exists(lyrdb)


def kinds_for(K):
    kinds = {r: v[0][0] for r, v in K.items() if v}
    for r in ('ct.1_b', 'via.1a_b', 'via2.1a_b', 'via3.1_b', 'via4.1_b', 'via.4a_a'):
        kinds.setdefault(r, 'e')
    for r in ('li.5', 'li.6', 'ct.1', 'ct.4', 'm1.4', 'm1.5', 'm1.6', 'm1.7', 'via.1a', 'via.5a', 'm2.4_a', 'm2.5', 'm2.6',
              'm2.7', 'via2.1a', 'via2.4_a', 'via2.5', 'm3.4_a', 'm3.6', 'm3.7', 'via3.1', 'via3.4_a', 'via3.5', 'm4.3_a',
              'm4.4a', 'm4.7', 'via4.1', 'via4.4_a', 'm5.3_a', 'm5.4', 'm5.7'):
        kinds.setdefault(r, 'p')
    return kinds


def magparser(exe, tmp, gds, csv, source='file'):
    ctr = os.path.join(tmp, os.path.basename(csv) + '.ctr')
    open(ctr, 'w').write('program DRC_REGRESSION\nvar temp_folder %s/\nvar temporary_layers 2\n'
                         'decl design d1 = %s\ndecl memory t1 = nothing\nexec init t1:nothing\n'
                         'exec drc d1 source=%s csv=%s quiet=1\nend\n' % (tmp, gds, source, csv))
    p = subprocess.run([exe, ctr, '64'], cwd=SRC, capture_output=True, text=True)
    open(csv + '.log', 'w').write(p.stdout + p.stderr)
    tot = None
    for l in p.stdout.splitlines():
        if l.startswith('DRC total='):
            tot = int(l.split('=')[1].split()[0])
    return p.returncode, tot


def counts_of(M):
    return {r: len(v) for r, v in M.items() if v}


def slot_check(name, cases, markers):
    """markers: rule -> list of canonical markers (dbu); each bad slot hit, no ok slot hit"""
    def points(x, out):
        if isinstance(x, tuple) and len(x) == 2 and all(isinstance(v, int) for v in x):
            out.append(x)
        elif isinstance(x, (tuple, list)):
            for y in x:
                points(y, out)
        return out

    def inside(m, box):
        pts = points(m[1:], [])
        return all(box[0] * 1000 <= x <= box[2] * 1000 and box[1] * 1000 <= y <= box[3] * 1000 for x, y in pts)
    miss, extra = [], []
    for c in cases:
        hit = any(inside(m, c['box']) for m in markers.get(c['rule'], []))
        if c['kind'] == 'bad' and not hit:
            miss.append(c['rule'])
        if c['kind'] == 'ok' and hit:
            extra.append(c['rule'])
    nb = sum(1 for c in cases if c['kind'] == 'bad')
    check(not miss, '%s: all %d bad slots flagged by their rule%s' % (name, nb, (' (missing: %s)' % ','.join(miss)) if miss else ''))
    check(not extra, '%s: no ok slot flagged by its rule%s' % (name, (' (flagged: %s)' % ','.join(extra)) if extra else ''))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--exe', default=os.path.join(SRC, 'MAGPARSER.exe'))
    ap.add_argument('--tmp')
    ap.add_argument('--seeds', default='1,2,3')
    ap.add_argument('--no-klayout', action='store_true')
    ap.add_argument('--update-expected', action='store_true')
    a = ap.parse_args()
    tmp = a.tmp or tempfile.mkdtemp(prefix='drc_regress_')
    os.makedirs(tmp, exist_ok=True)
    tmp = os.path.abspath(tmp)
    expected_path = os.path.join(HERE, 'expected_klayout_counts.json')
    expected = json.load(open(expected_path)) if os.path.exists(expected_path) else {}
    new_expected = {}
    layouts = [('unit', ['gen_drc_unit.py', '--cases', os.path.join(tmp, 'unit.json')])]
    for s in [x for x in a.seeds.split(',') if x]:
        layouts.append(('fuzz%s' % s, ['gen_drc_fuzz.py', '--seed', s, '--n', '600', '--polys', '0.6', '--dups', '0.15']))
    for name, gen in layouts:
        print('== %s' % name)
        gds = os.path.join(tmp, name + '.gds')
        subprocess.run([sys.executable, os.path.join(HERE, gen[0]), gds] + gen[1:], check=True, capture_output=True)
        csv = os.path.join(tmp, name + '.csv')
        rc, tot = magparser(a.exe, tmp, gds, csv)
        check(rc == 0 and tot is not None, '%s: MAGPARSER exec drc ran (rc=%d, total=%s)' % (name, rc, tot))
        if tot is None:
            continue
        lyrdb = os.path.join(tmp, name + '.lyrdb')
        have_kl = not a.no_klayout and run_klayout(gds, lyrdb)
        if have_kl:
            K = C.load_lyrdb(lyrdb, 0.001)
            M = C.load_csv(csv, 0.001, kinds_for(K))
            rules = sorted(set(K) | set(M))
            diff = []
            for r in rules:
                ua, ub = C.match(K.get(r, []), M.get(r, []), 0)
                if ua or ub:
                    diff.append('%s(kl=%d mp=%d)' % (r, len(K.get(r, [])), len(M.get(r, []))))
            tk = sum(len(v) for v in K.values())
            check(not diff, '%s: %d rules, KLayout %d markers == MAGPARSER %d markers, edge pairs identical%s'
                  % (name, len(rules), tk, tot, (' DIFF: ' + ' '.join(diff)) if diff else ''))
            new_expected[name] = counts_of(K)
        else:
            K = None
            M = C.load_csv(csv, 0.001, kinds_for({}))
            exp = expected.get(name)
            if exp is None:
                check(False, '%s: no KLayout and no expected counts' % name)
            else:
                got = counts_of(M)
                bad = sorted(r for r in set(exp) | set(got) if exp.get(r, 0) != got.get(r, 0))
                check(not bad, '%s: per-rule counts == stored KLayout counts (%d markers)%s'
                      % (name, sum(exp.values()), (' DIFF: ' + ','.join(bad)) if bad else ''))
        if name == 'unit':
            cases = json.load(open(os.path.join(tmp, 'unit.json')))
            slot_check('unit MAGPARSER', cases, M)
            if K is not None:
                slot_check('unit KLayout', cases, K)
            rules_hit = {c['rule'] for c in cases}
            print('  unit: %d rules exercised, %d slots' % (len(rules_hit), len(cases)))
            csvl = os.path.join(tmp, 'unit_layers.csv')
            rc2, tot2 = magparser(a.exe, tmp, gds, csvl, 'layers')
            print('  info: source=layers (MAGPARSER boxes instead of raw polygons): total=%s (source=file %d)' % (tot2, tot))
    if a.update_expected and new_expected:
        json.dump(new_expected, open(expected_path, 'w'), indent=1, sort_keys=True)
        print('wrote', expected_path)
    print('\n%d check(s) failed' % len(FAILS) if FAILS else '\nall checks passed')
    sys.exit(len(FAILS))


if __name__ == '__main__':
    main()
