"""Build crates/ns-surf/data/ensemble.tsv from the ROW lines of the bin `posterior`.

Usage: python3 -I ensemble.py OUT FILE[=WEIGHT]...

WEIGHT is the total weight of the family in FILE (default 1; 0 keeps a rejected family in the
table for comparison renders). Members of one family share its weight equally: they are draws from
its posterior. Weights are normalised to 1 over the table.
"""
import sys

HEADER = "# label weight M/Msun R/km d/pc B_pole/G T_pole/K map p1 p2 inclination obliquity surface eta_rho y N_H A_V chi2 chi2_hst"

out, rows = sys.argv[1], []
for arg in sys.argv[2:]:
    path, _, w = arg.partition("=")
    w = float(w) if w else 1.0
    fam = [l.rstrip("\n").split("\t")[1:] for l in open(path) if l.startswith("ROW\t")]
    if not fam:
        sys.exit(f"{path}: no ROW lines")
    for f in fam:
        if len(f) != 20:
            sys.exit(f"{path}: {len(f)} columns in {f[0]}")
        label = f[0] if w > 0 else "rejected:" + f[0]
        rows.append((label, w / len(fam), f[3:]))
total = sum(r[1] for r in rows)
labels = [r[0] for r in rows]
if len(set(labels)) != len(labels):
    sys.exit("labels are not unique")
with open(out, "w") as o:
    o.write(HEADER.replace(" ", "\t").replace("#\t", "# ") + "\n")
    for label, w, f in rows:
        o.write("\t".join([label, f"{w / total:.6f}", *f]) + "\n")
print(f"{out}: {len(rows)} members, {sum(1 for r in rows if r[1] > 0)} with weight")
