#!/usr/bin/env python3
"""Compare MAGPARSER/db_drc DRC markers (CSV) with a KLayout sky130A_mr.drc report (.lyrdb).

  compare_drc.py report.lyrdb markers.csv [--dbu 0.001] [--tol 1] [--show 5] [--json out.json]

Per rule: KLayout count, MAGPARSER count, and a one-to-one geometric match of the markers.
Edge pairs are compared as an unordered pair of unordered edges, edges as unordered end points,
polygons by their bounding box; coordinates must agree within --tol dbu (rounding of the
irrational near-part ends of Euclidean checks). Exit status: number of rules that differ."""
import argparse, collections, json, re, sys
import xml.etree.ElementTree as ET

NUM = r'-?\d+(?:\.\d+)?(?:e-?\d+)?'


def pts(s, dbu):
    return [(int(round(float(x) / dbu)), int(round(float(y) / dbu))) for x, y in re.findall(r'(%s),(%s)' % (NUM, NUM), s)]


def key_edge(p):
    a, b = p
    return tuple(sorted([a, b]))


def norm(kind, p):
    """canonical marker: ('ep', e1, e2) / ('e', e) / ('p', bbox)"""
    if kind == 'ep':
        e1, e2 = key_edge(p[0:2]), key_edge(p[2:4])
        return ('ep',) + tuple(sorted([e1, e2]))
    if kind == 'e':
        return ('e', key_edge(p[0:2]))
    xs = [q[0] for q in p]; ys = [q[1] for q in p]
    return ('p', ((min(xs), min(ys)), (max(xs), max(ys))))


def flat(m):
    out = []
    for part in m[1:]:
        for q in part:
            out.extend(q)
    return out


def load_lyrdb(path, dbu):
    root = ET.parse(path).getroot()
    res = collections.defaultdict(list)
    for it in root.find('items'):
        cat = it.find('category').text.strip("'")
        for v in it.find('values'):
            t = v.text or ''
            if t.startswith('edge-pair:'):
                p = pts(t, dbu)
                res[cat].append(norm('ep', p))
            elif t.startswith('edge:'):
                res[cat].append(norm('e', pts(t, dbu)))
            elif t.startswith('polygon:') or t.startswith('box:'):
                res[cat].append(norm('p', pts(t, dbu)))
    return res


def load_csv(path, dbu, kinds):
    res = collections.defaultdict(list)
    with open(path) as f:
        next(f)
        for ln in f:
            w = ln.strip().split(',')
            rule = w[0]
            v = [int(round(float(x) / dbu)) for x in w[1:5]]
            e = [int(round(float(x) / dbu)) for x in w[6:14]]
            p = [(e[0], e[1]), (e[2], e[3]), (e[4], e[5]), (e[6], e[7])]
            kind = kinds.get(rule, 'ep')
            if kind == 'ep':
                res[rule].append(norm('ep', p))
            elif kind == 'e':
                res[rule].append(norm('e', p[:2]))
            else:
                res[rule].append(norm('p', [(v[0], v[1]), (v[2], v[3])]))
    return res


def match(A, B, tol):
    """greedy one-to-one match within tol; returns (unmatched A, unmatched B)"""
    B = list(B)
    used = [False] * len(B)
    index = collections.defaultdict(list)
    for j, b in enumerate(B):
        index[(b[0], len(flat(b)))].append(j)
    ua = []
    for a in A:
        fa = flat(a)
        best = None
        for j in index[(a[0], len(fa))]:
            if used[j]:
                continue
            fb = flat(B[j])
            if all(abs(x - y) <= tol for x, y in zip(fa, fb)):
                best = j; break
        if best is None:
            ua.append(a)
        else:
            used[best] = True
    ub = [B[j] for j in range(len(B)) if not used[j]]
    return ua, ub


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('lyrdb'); ap.add_argument('csv')
    ap.add_argument('--dbu', type=float, default=0.001)
    ap.add_argument('--tol', type=int, default=1)
    ap.add_argument('--show', type=int, default=4)
    ap.add_argument('--json')
    ap.add_argument('--quiet', action='store_true')
    a = ap.parse_args()
    K = load_lyrdb(a.lyrdb, a.dbu)
    kinds = {r: v[0][0] for r, v in K.items() if v}
    # edge outputs and polygon outputs by rule (for rules KLayout did not report, guess from the name)
    for r in ('ct.1_b', 'via.1a_b', 'via2.1a_b', 'via3.1_b', 'via4.1_b', 'via.4a_a'):
        kinds.setdefault(r, 'e')
    for r in ('li.5', 'li.6', 'ct.1', 'ct.4', 'm1.4', 'm1.5', 'm1.6', 'm1.7', 'via.1a', 'via.5a', 'm2.4_a', 'm2.5', 'm2.6',
              'm2.7', 'via2.1a', 'via2.4_a', 'via2.5', 'm3.4_a', 'm3.6', 'm3.7', 'via3.1', 'via3.4_a', 'via3.5', 'm4.3_a',
              'm4.4a', 'm4.7', 'via4.1', 'via4.4_a', 'm5.3_a', 'm5.4', 'm5.7'):
        kinds.setdefault(r, 'p')
    M = load_csv(a.csv, a.dbu, kinds)
    rules = sorted(set(K) | set(M))
    bad = 0
    out = {}
    print('%-14s %8s %8s %8s %8s  %s' % ('rule', 'klayout', 'magpars', 'only_kl', 'only_mp', 'status'))
    for r in rules:
        ua, ub = match(K.get(r, []), M.get(r, []), a.tol)
        ok = not ua and not ub
        bad += 0 if ok else 1
        out[r] = dict(klayout=len(K.get(r, [])), magparser=len(M.get(r, [])), only_klayout=len(ua), only_magparser=len(ub))
        if not a.quiet or not ok:
            print('%-14s %8d %8d %8d %8d  %s' % (r, len(K.get(r, [])), len(M.get(r, [])), len(ua), len(ub), 'ok' if ok else 'DIFF'))
        if not ok:
            for x in ua[:a.show]: print('     only KLayout  :', x)
            for x in ub[:a.show]: print('     only MAGPARSER:', x)
    tk = sum(len(v) for v in K.values()); tm = sum(len(v) for v in M.values())
    print('TOTAL klayout=%d magparser=%d rules_differing=%d' % (tk, tm, bad))
    if a.json:
        json.dump(dict(rules=out, klayout_total=tk, magparser_total=tm, rules_differing=bad), open(a.json, 'w'), indent=1)
    sys.exit(min(bad, 125))


if __name__ == '__main__':
    main()
