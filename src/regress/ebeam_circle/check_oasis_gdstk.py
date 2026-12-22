# Independent read-back of the circle OASIS files (gdstk turns CIRCLE records into polygons):
# for every DIR/<target>/cpp_<method>.oas the number of shapes must equal the shots in its
# .circles.csv, all on layer 9000.  usage: python3 check_oasis_gdstk.py DIR   (exit 0 = pass)
import csv, glob, sys, gdstk
bad = 0; n = 0
for f in sorted(glob.glob(sys.argv[1] + '/*/cpp_*.oas')):
    rows = list(csv.DictReader(open(f + '.circles.csv')))
    polys = [p for c in gdstk.read_oas(f).cells for p in c.polygons]
    ok = len(polys) == len(rows) and all(p.layer == 9000 for p in polys)
    n += 1; bad += not ok
    print(('ok   ' if ok else 'BAD  ') + f.split('/')[-2] + '/' + f.split('/')[-1], len(rows), 'shots', len(polys), 'shapes')
print(f'gdstk OASIS read-back: {n - bad}/{n} files ok')
sys.exit(1 if bad or n == 0 else 0)
