#!/usr/bin/env python3
"""Two-factor interaction contrasts of the 2^3 factorial design (M, F, H).

Reads the eight archived factorial equilibria (data/factorial_vertices.csv) and
evaluates, for each output Q, the normalized
interactions
    I_MF = (1/4) sum_H [Q(1,1,H) - Q(1,0,H) - Q(0,1,H) + Q(0,0,H)],
    I_FH = (1/4) sum_M [Q(M,1,1) - Q(M,1,0) - Q(M,0,1) + Q(M,0,0)],
    I_MH = (1/4) sum_F [Q(1,F,1) - Q(1,F,0) - Q(0,F,1) + Q(0,F,0)],
together with the unnormalized contrasts at each level of the third control.
No model is solved here; this is arithmetic on archived equilibria.

Usage: python code/factorial_interactions.py [path/to/factorial_vertices.csv]
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
path = sys.argv[1] if len(sys.argv) > 1 else ROOT / "data" / "factorial_vertices.csv"
rows = list(csv.DictReader(open(path)))
outs = ["SAM_uM", "Putrescine_uM", "Spermidine_uM", "Spermine_uM", "spectral_abscissa_per_h"]
Q = {}
for r in rows:
    key = (int(float(r["rho_MAT"])), int(float(r["rho_SAM_feedback"])), int(float(r["rho_H2O2"])))
    Q[key] = {o: float(r[o]) for o in outs}

def contrast(o, pair, third_level):
    """Difference of differences in the two controls of `pair` at a level of the third."""
    def q(a, b):
        k = [None, None, None]
        k[pair[0]], k[pair[1]] = a, b
        k[3 - pair[0] - pair[1]] = third_level
        return Q[tuple(k)][o]
    return q(1, 1) - q(1, 0) - q(0, 1) + q(0, 0)

names = {(0, 1): "I_MF", (1, 2): "I_FH", (0, 2): "I_MH"}
third = {(0, 1): "H", (1, 2): "M", (0, 2): "F"}
for pair in [(0, 1), (1, 2), (0, 2)]:
    print(f"\n{names[pair]}  (contrasts at {third[pair]}=0 and {third[pair]}=1, then normalized interaction)")
    for o in outs:
        c0, c1 = contrast(o, pair, 0), contrast(o, pair, 1)
        print(f"  {o:26s} c0={c0:+.6g}  c1={c1:+.6g}  I={(c0 + c1) / 4:+.6g}")

print("\nMain effects")
for i, n in enumerate("MFH"):
    for o in outs:
        d = sum(Q[k][o] * (1 if k[i] == 1 else -1) for k in Q) / 4
        print(f"  Delta_{n} {o:26s} {d:+.6g}")
print("\nSAM at the vertices (M,F,H):", {k: round(v["SAM_uM"], 4) for k, v in sorted(Q.items())})
