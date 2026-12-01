# klayout -b -r kl_merge_files.py -rd o=OUT.oas -rd files="a.oas b.oas ...": add the shapes of
# the files (same top cell name) to OUT.oas in place; missing files (empty results) are skipped.
import os
import pya
ly = pya.Layout(); ly.read(o)
for f in files.split():
    if os.path.exists(f):
        ly.read(f)
ly.write(o)
