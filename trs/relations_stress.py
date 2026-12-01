#!/usr/bin/env python3
"""RELATIONS.md -> MAGPARSER stress regressions (self-checking CTR suites).

Every bullet of RELATIONS.md is an identity `E == 0` or `E == X` (22,442 in total: 9E-DIM selector
relations for healed Manhattan box layers, and Boolean relations over 2..4 layers).  This tool
binds the atoms A..D to layers of a real design and emits CTR files that assert each identity
(memoised sub-terms, TRS optimiser disabled so identities are not rewritten away), plus negative
controls that MUST fail, and runs them.

  gen:  relations_stress.py gen --out DIR --layers A=L65_D20,B=L66_D20[,C=..,D=..]
            (--design FILE [--libs LIB ...] | --array LIB "COLS 2 ROWS 2 ROT 15")
            [--tier quick|bool|sel|full] [--per-ctr 300] [--shard I/N] [--anyangle]
            [--thin auto|0|K] [--maxl 64]
  run:  relations_stress.py run DIR [--exe src/MAGPARSER.exe] [--timeout 7200]
  list: relations_stress.py list [--tier ...]          (counts per class)

Assertions: exact ASSERT_ZERO by default.  On rotated (any-angle) data every Boolean result is
snap-rounded again, so a chained identity of depth k may leave slivers of width <= k dbu; with
--thin auto such identities use `ASSERT_THIN nothing k` (passes iff E SHRINK k is empty) and
depth-1 identities stay exact.  Never use --thin at 0 or 90k degrees.

Exit codes (run): 0 all pass, 1 relation failures, 2 engine crash / negative control did not fail.
"""
import argparse, hashlib, json, os, re, subprocess, sys, time

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
REL = os.path.join(ROOT, 'RELATIONS.md')
SELECTORS = {'INTERACT', 'INSIDE', 'OUTSIDE', 'TOUCH', 'CUT', 'DISJOINT', 'MEET', 'EQUAL', 'CONTAINS',
             'COVERS', 'COVEREDBY', 'OVERLAPS'}
SELECTORS |= {'NOT_' + s for s in list(SELECTORS)}

NEG_BOOL = [('(A NOT B)', '0', 'A and B interact: A NOT B is not empty'),
            ('(A + B)', 'A', 'B adds area outside A'),
            ('(A ^ B)', '0', 'A and B differ')]
NEG_SEL = [('((A INSIDE B) ^ (A * B))', '0', 'INSIDE keeps whole boxes; A*B also has partial overlaps'),
           ('((A OUTSIDE B) ^ (A NOT B))', '0', 'OUTSIDE drops boxes that only partly leave B')]


def tokens(s):
    return re.findall(r'\(|\)|[^\s()]+', s)


def parse(s):
    t = tokens(s); pos = [0]

    def p():
        x = t[pos[0]]; pos[0] += 1
        if x == '(':
            l = p(); op = t[pos[0]]; pos[0] += 1; r = p(); pos[0] += 1
            return (op, l, r)
        return x
    return p()


def depth(t):
    return 0 if isinstance(t, str) else 1 + max(depth(t[1]), depth(t[2]))


def atoms(t, acc=None):
    acc = set() if acc is None else acc
    if isinstance(t, str):
        if t != '0':
            acc.add(t)
    else:
        atoms(t[1], acc); atoms(t[2], acc)
    return acc


def ops(t, acc=None):
    acc = set() if acc is None else acc
    if not isinstance(t, str):
        acc.add(t[0]); ops(t[1], acc); ops(t[2], acc)
    return acc


def load_relations(path=REL):
    rels, sec, seen = [], None, set()
    for line in open(path):
        if line.startswith('## '):
            sec = 'sel' if '9E-DIM' in line else ('bool' if 'Boolean' in line else None)
            continue
        m = re.match(r'- `(.*) == (.*)`\s*$', line)
        if not m or sec is None:
            continue
        lhs, rhs = m.group(1).strip(), m.group(2).strip()
        key = f'{lhs} == {rhs}'
        if key in seen:              # the 2/3/4-layer lists are cumulative-disjoint, but be safe
            continue
        seen.add(key)
        rid = hashlib.sha1(key.encode()).hexdigest()[:10]
        lt = parse(lhs)
        rt = parse(rhs) if rhs.startswith('(') else rhs
        at = atoms(lt) | (atoms(rt) if not isinstance(rt, str) or rt != '0' else set())
        rels.append(dict(id=rid, cls=sec, lhs=lhs, rhs=rhs, depth=depth(lt) + (0 if rhs == '0' else 1),
                         atoms=sorted(at), ops=sorted(ops(lt) | (ops(rt) if not isinstance(rt, str) else set())),
                         zero=(rhs == '0')))
    return rels


def select(rels, tier, bound):
    rels = [r for r in rels if set(r['atoms']) <= set(bound)]
    if tier == 'bool':
        return [r for r in rels if r['cls'] == 'bool']
    if tier == 'sel':
        return [r for r in rels if r['cls'] == 'sel']
    if tier == 'full':
        return rels
    if tier == 'quick':
        # stratified, deterministic: bucket by (class, depth, top operator, ==0/==X, #atoms)
        buckets = {}
        for r in sorted(rels, key=lambda r: r['id']):
            top = parse(r['lhs'])[0]
            k = (r['cls'], r['depth'], top, r['zero'], len(r['atoms']))
            buckets.setdefault(k, []).append(r)
        out = []
        for k in sorted(buckets):
            out += buckets[k][:4]
        return out
    raise SystemExit(f'unknown tier {tier}')


def header(a, name):
    L = [f'program {name}', f'var temp_folder {a.work}/', 'var temporary_layers 2', 'var dag_gc 1',
         'var abort_on_assert_zero 1', 'var trs_rules none', 'var trs_enable 0']
    if a.anyangle:
        L.append('var anyangle 1')
    if a.array:
        lib, spec = a.array
        L.append(f'decl arraydesign d = {lib} {spec}')
    elif a.libs:
        L.append('decl hierdesign d = ' + ' '.join(a.libs + [a.design]))
    elif a.design.lower().endswith(('.oas', '.gds', '.oasis', '.gdsii')):
        L.append(f'decl hierdesign d = {a.design}')
    else:
        L.append(f'decl design d = {a.design}')
    L.append('decl memory m = nothing')
    return L


def build_ctr(a, name, rels, bind, negatives):
    lines = header(a, name)
    env = {k: 'd:' + v for k, v in bind.items()}
    memo, cnt, checks = {}, [0], {}

    def emit(t):
        if isinstance(t, str):
            return env[t]
        key = repr(t)
        if key in memo:
            return memo[key]
        op, l, r = t
        x, y = emit(l), emit(r)
        cnt[0] += 1; nm = f'm:t{cnt[0]}'
        lines.append(f'exec run {nm} = {x} {op} {y}')
        memo[key] = nm
        return nm

    def check(tag, lhs, rhs, dep, sel, force_k=0):
        x = emit(parse(lhs))
        if rhs != '0':
            y = emit(parse(rhs) if rhs.startswith('(') else rhs)
            cnt[0] += 1; d = f'm:t{cnt[0]}'
            lines.append(f'exec run {d} = {x} ^ {y}')
            x = d
        cnt[0] += 1
        k = force_k
        if k > 0:
            pass
        elif a.thin == 'auto' and not sel and dep >= 2:
            k = dep
        elif a.thin not in ('auto', '0'):
            k = int(a.thin)
        if k > 0:
            lines.append(f'exec run m:az{cnt[0]} = {x} ASSERT_THIN nothing {k}')
        else:
            lines.append(f'exec run m:az{cnt[0]} = {x} ASSERT_ZERO nothing')
        checks[len(lines)] = tag
    for r in rels:
        check(r['id'], r['lhs'], r['rhs'], r['depth'], r['cls'] == 'sel')
    for i, (l, rr, _) in enumerate(negatives):
        check(f'NEGATIVE_{i}', l, rr, 1, False)
    if a.thin != '0' and negatives:
        # ASSERT_THIN must have teeth too: A NOT B is not a sliver set
        check('NEGATIVE_THIN', NEG_BOOL[0][0], '0', 1, False, force_k=4)
    lines.append('end')
    return '\n'.join(lines) + '\n', checks


def cmd_gen(a):
    bind = dict(kv.split('=', 1) for kv in a.layers.split(','))
    rels = select(load_relations(), a.tier, bind.keys())
    if a.anyangle and not a.sel_anyangle:
        # 9E-DIM selector identities are proven for healed Manhattan box layers only; on any-angle
        # layers run just the polygon-valid set, opt-in with --sel-anyangle
        rels = [r for r in rels if r['cls'] != 'sel']
    if a.shard:
        i, n = map(int, a.shard.split('/'))
        rels = [r for k, r in enumerate(rels) if k % n == i]
    os.makedirs(a.out, exist_ok=True)
    a.work = os.path.abspath(os.path.join(a.out, 'tmp'))
    os.makedirs(a.work, exist_ok=True)
    has_sel = any(r['cls'] == 'sel' for r in rels)
    negs = list(NEG_BOOL) + (list(NEG_SEL) if has_sel and not a.anyangle else [])
    suites = []
    for s in range(0, max(len(rels), 1), a.per_ctr):
        chunk = rels[s:s + a.per_ctr]
        name = f'rel_{a.tier}_{s // a.per_ctr:03d}'
        ctr, checks = build_ctr(a, name, chunk, bind, negs if s == 0 else NEG_BOOL[:1])
        open(os.path.join(a.out, name + '.ctr'), 'w').write(ctr)
        suites.append(dict(ctr=name + '.ctr', checks={str(k): v for k, v in checks.items()}))
    meta = dict(tier=a.tier, bind=bind, anyangle=a.anyangle, thin=a.thin, array=a.array, design=a.design,
                libs=a.libs, maxl=a.maxl, n_relations=len(rels), suites=suites,
                relations={r['id']: r for r in rels},
                negatives=dict({f'NEGATIVE_{i}': n for i, n in enumerate(negs)},
                               **({'NEGATIVE_THIN': NEG_BOOL[0]} if a.thin != '0' else {})))
    json.dump(meta, open(os.path.join(a.out, 'suite.json'), 'w'), indent=1)
    print(f'{len(rels)} relations ({sum(r["cls"] == "sel" for r in rels)} selector, '
          f'{sum(r["cls"] == "bool" for r in rels)} Boolean) in {len(suites)} CTR file(s) under {a.out}')


FAIL_RE = re.compile(r'ASSERT_(?:ZERO|THIN) fail on layer\. Line:\s*(\d+)')
CRASH = ('Segmentation fault', 'illegal memory access', 'FATAL ERROR', 'Error termination', 'STALE DEVICE')


def cmd_run(a):
    meta = json.load(open(os.path.join(a.dir, 'suite.json')))
    res = dict(suites=[], failures=[], crashes=[], neg_missing=[])
    neg_seen = set()
    suites = meta['suites'][:a.only] if a.only else meta['suites']
    for su in suites:
        cpath = os.path.join(a.dir, su['ctr'])
        log = cpath[:-4] + '.log'
        t0 = time.time()
        with open(log, 'w') as f:
            p = subprocess.run([os.path.abspath(a.exe), os.path.abspath(cpath), str(meta.get('maxl', 64))],
                               cwd=a.dir, stdout=f, stderr=subprocess.STDOUT, timeout=a.timeout)
        out = open(log, errors='replace').read()
        dt = time.time() - t0
        checks = {int(k): v for k, v in su['checks'].items()}
        failed = []
        for m in FAIL_RE.finditer(out):
            ln = int(m.group(1))
            failed.append(checks.get(ln) or checks.get(ln + 1) or f'line{ln}')
        neg = {t for t in failed if t.startswith('NEGATIVE')}
        neg_seen |= neg
        bad = [t for t in failed if not t.startswith('NEGATIVE')]
        crashed = (p.returncode != 0 and not failed) or any(c in out for c in CRASH)
        if crashed:
            res['crashes'].append(dict(ctr=su['ctr'], rc=p.returncode, tail=out[-1500:]))
        for t in bad:
            r = meta['relations'].get(t, {})
            res['failures'].append(dict(ctr=su['ctr'], id=t, lhs=r.get('lhs'), rhs=r.get('rhs'), depth=r.get('depth')))
        res['suites'].append(dict(ctr=su['ctr'], rc=p.returncode, seconds=round(dt, 1), checks=len(checks),
                                  failed=len(bad), negatives_failed=len(neg)))
        print(f"[{'CRASH' if crashed else ('FAIL' if bad else 'PASS')}] {su['ctr']}: {len(checks)} checks, "
              f"{len(bad)} relation failures, negatives failing {len(neg)}  ({dt:.0f} s)", flush=True)
    missing = sorted(set(meta['negatives']) - neg_seen) if suites and suites[0] is meta['suites'][0] else []
    # selector negatives depend on the data (a layer pair without partial box overlaps satisfies
    # them): warn only; the Boolean and THIN negatives are mandatory
    soft = {k for k, v in meta['negatives'].items() if tuple(v) in {tuple(n) for n in NEG_SEL}}
    res['neg_soft_missing'] = [k for k in missing if k in soft]
    res['neg_missing'] = [k for k in missing if k not in soft]
    if res['neg_soft_missing']:
        print('   note: data-dependent selector negative controls held on this design:',
              ', '.join(res['neg_soft_missing']))
    json.dump(res, open(os.path.join(a.dir, 'results.json'), 'w'), indent=1)
    for f in res['failures'][:30]:
        print(f"   FAIL {f['id']} depth={f['depth']}: {f['lhs']} == {f['rhs']}")
    if res['neg_missing']:
        print('   NEGATIVE CONTROLS THAT DID NOT FAIL:', ', '.join(res['neg_missing']))
    n = sum(s['checks'] for s in res['suites'])
    print(f"== SUMMARY: {n} checks, {len(res['failures'])} relation failures, {len(res['crashes'])} crashes, "
          f"{len(res['neg_missing'])} negative controls not failing ==")
    if res['crashes'] or res['neg_missing']:
        sys.exit(2)
    sys.exit(1 if res['failures'] else 0)


def cmd_list(a):
    rels = load_relations()
    bound = 'ABCD'[:a.nlayers]
    for tier in ('quick', 'bool', 'sel', 'full'):
        s = select(rels, tier, bound)
        print(f'{tier:6s}: {len(s):6d} relations  (max depth {max((r["depth"] for r in s), default=0)})')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest='cmd', required=True)
    g = sp.add_parser('gen')
    g.add_argument('--out', required=True)
    g.add_argument('--layers', required=True, help='A=L65_D20,B=L66_D20[,C=..,D=..]')
    g.add_argument('--design', default=None)
    g.add_argument('--libs', nargs='*', default=[])
    g.add_argument('--array', nargs=2, metavar=('LIB', 'SPEC'), default=None)
    g.add_argument('--tier', default='quick')
    g.add_argument('--per-ctr', type=int, default=300)
    g.add_argument('--shard', default=None)
    g.add_argument('--anyangle', action='store_true')
    g.add_argument('--sel-anyangle', action='store_true', help='keep selector relations on any-angle data')
    g.add_argument('--thin', default='0')
    g.add_argument('--maxl', type=int, default=64)
    r = sp.add_parser('run')
    r.add_argument('dir')
    r.add_argument('--exe', default=os.path.join(ROOT, 'src', 'MAGPARSER.exe'))
    r.add_argument('--timeout', type=int, default=7200)
    r.add_argument('--only', type=int, default=0, help='run only the first N CTR files')
    li = sp.add_parser('list')
    li.add_argument('--nlayers', type=int, default=4)
    a = ap.parse_args()
    if a.cmd == 'gen' and not (a.design or a.array):
        ap.error('gen needs --design or --array')
    {'gen': cmd_gen, 'run': cmd_run, 'list': cmd_list}[a.cmd](a)


if __name__ == '__main__':
    main()
