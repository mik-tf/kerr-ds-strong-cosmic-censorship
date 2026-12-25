"""Exact check that the segment runs join into one spin interval and one mode branch.

Usage: python3 link_check.py OUTDIR
For two runs that share an end point x, the mode of run A lies within tau_A of its centre. If
|centre A - centre B| + tau_A < r_B it lies in the ball where run B proved uniqueness, so both runs
follow the same mode. All arithmetic here is in Fractions of the printed hexadecimal numbers.
"""
import re, sys, pathlib
from fractions import Fraction as Q

def h(s): return Q(*float.fromhex(s).as_integer_ratio())
def end(line):
    d = dict(re.findall(r"(\w+)=(\S+)", line))
    return dict(x=h(d["x"]), c=[h(t) for k in ("w", "lam") for t in d[k].split(",")], tau=h(d["tau"]), r=h(d["r"]))
def dist(a, b):  # upper bound for the larger of |dw|, |dlam|
    d = [abs(p - q) for p, q in zip(a["c"], b["c"])]
    return max(d[0] + d[1], d[2] + d[3])

runs = {}
for f in sorted(pathlib.Path(sys.argv[1]).glob("[0-9][0-9].txt")):
    t = f.read_text().splitlines()
    if any(l.startswith("STOP") for l in t): sys.exit(f"{f.name}: STOP, segment incomplete")
    get = lambda k: next(l for l in t if l.startswith(k))
    m = re.search(r"\[(\S+), (\S+)\]: (\S+) < beta\(a\) < (\S+), \|W\(a\)\| > (\S+); (\d+) linked", get("CERT"))
    # patches inside a run: consecutive end points must agree as printed
    runs[int(f.stem)] = dict(s=end(get("START")), e=end(get("END")), v=[Q(m[i]) for i in range(1, 6)], n=int(m[6]))
want = [tuple(Q(t) for t in l.split()[:2]) for l in (pathlib.Path(__file__).parent / "segments.txt").read_text().splitlines()]
if sorted(runs) != list(range(1, len(want) + 1)): sys.exit("missing segments")
up = [i for i, w in enumerate(want, 1) if w[1] < w[0]]; dn = [i for i, w in enumerate(want, 1) if w[1] > w[0]]
pairs = [(runs[i]["e"], runs[j]["s"], f"{i}-{j}") for ch in (up, dn) for i, j in zip(ch, ch[1:])]
pairs.append((runs[up[0]]["s"], runs[dn[0]]["s"], f"{up[0]}-{dn[0]}"))
worst = 0
for a, b, name in pairs:
    if a["x"] != b["x"]: sys.exit(f"{name}: end points differ")
    q = (dist(a, b) + a["tau"]) / b["r"]; worst = max(worst, q)
    if not q < 1: sys.exit(f"{name}: not linked, ratio {float(q):.3g}")
for i, w in enumerate(want, 1):
    if (runs[i]["s"]["x"], runs[i]["e"]["x"]) != w: sys.exit(f"segment {i}: wrong range")
def floor_sig(q, sig=3):
    e = 0
    while q >= 10: q /= 10; e += 1
    while q < 1: q *= 10; e -= 1
    s = str(q.numerator * 10**(sig - 1) // q.denominator)
    return f"{s[0]}.{s[1:]}e{e:+03d}" if sig > 1 else f"{s}e{e:+03d}"

alo = max(r["v"][0] for r in runs.values() if r is runs[dn[-1]]); ahi = runs[up[-1]]["v"][1]
print(f"{len(runs)} segments, {sum(r['n'] for r in runs.values())} patches, {len(pairs)} joins, worst ratio {float(worst):.3g}")
print(f"one mode branch for every real a in [{float(alo):.10g}, {float(ahi):.10g}]: "
      f"{float(min(r['v'][2] for r in runs.values())):.7g} < beta < {float(max(r['v'][3] for r in runs.values())):.8g}, "
      f"|W| > {floor_sig(min(r['v'][4] for r in runs.values()), 3)}")
