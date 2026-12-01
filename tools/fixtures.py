#!/usr/bin/env python3
"""Records solver answers for the web page and its tests.

    fixtures.py BUILD [--check]

Writes web/test/fixtures.json (random integer programs in two and three variables with the exact
answers of the C++ solver) and web/public/proofs (certificates of the examples). With --check the
answers are recomputed and compared instead; certificates must still verify.
"""
import json
import os
import random
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUILD = os.path.abspath(sys.argv[1])
CHECK = "--check" in sys.argv
PROOFS = [
    ("parity.lp", "A parity puzzle", "Four integers, three rows, and no way to satisfy them."),
    ("covering.lp", "Covering", "Eight sets, nine things to cover, least cost."),
    ("timetable.fgm", "Crew roster", "Seven people, a week of shifts, pairs of rules."),
    ("lotsizing.fgm", "Lot sizing", "Two products, ten periods, setups; proved with rounding cuts."),
    ("tsp.fgm", "Round trip", "Sixteen cities; only the subtours that were needed are excluded."),
]


def solve(path, *args):
    out = subprocess.run([os.path.join(BUILD, "facetgrind"), "solve", path, "--json", *args], capture_output=True, text=True, timeout=120)
    if out.returncode:
        raise SystemExit(f"{path}: {out.stderr}")
    return json.loads(out.stdout)


def instance(r, tmp):
    n = r.choice([2, 2, 3])
    names = ["x", "y", "z"][:n]
    c = [r.randint(-3, 9) for _ in range(n)]
    rows = []
    for _ in range(r.randint(1, 5)):
        a = [r.randint(-4, 9) for _ in range(n)]
        if not any(a):
            a[0] = 1
        rows.append((a, r.randint(-2, 40)))
    rows += [([int(i == j) for i in range(n)], 9) for j in range(n)]
    path = os.path.join(tmp, "p.lp")

    def expr(v):
        return " ".join(("- " if k < 0 else "+ ") + f"{abs(k)} {s}" for k, s in zip(v, names))

    with open(path, "w") as f:
        f.write("Maximize\n o: " + expr(c) + "\nSubject To\n" + "".join(f" r{i}: {expr(a)} <= {b}\n" for i, (a, b) in enumerate(rows)))
        f.write("General\n" + " ".join(names) + "\nEnd\n")
    lp = solve(path, "--relax", "--exact")
    ip = solve(path)
    return {"c": c, "rows": rows, "lp": lp.get("exactObjective", lp["status"]), "ip": ip.get("exactObjective", ip["status"])}


def main():
    r = random.Random(2024)
    with tempfile.TemporaryDirectory() as tmp:
        cases = json.loads(json.dumps([instance(r, tmp) for _ in range(300)]))
        path = os.path.join(ROOT, "web/test/fixtures.json")
        if CHECK:
            if json.load(open(path)) != cases:
                raise SystemExit("fixtures.json differs from the solver")
        else:
            with open(path, "w") as f:
                f.write("[\n" + ",\n".join(json.dumps(c) for c in cases) + "\n]\n")
        listing = []
        for name, title, note in PROOFS:
            model = os.path.join(ROOT, "examples", name)
            target = os.path.join(ROOT, "web/public/proofs", name.split(".")[0] + ".vipr")
            out = os.path.join(tmp, "c.vipr")
            answer = solve(model, "--proof", out)
            for f in [out] + ([target] if CHECK else []):
                v = subprocess.run([os.path.join(BUILD, "facetgrind-check"), f, "--model", model], capture_output=True, text=True)
                if v.returncode:
                    raise SystemExit(f"{f}: {v.stdout}")
            if not CHECK:
                with open(out) as a, open(target, "w") as b:
                    b.write(a.read())
            listing.append({"file": os.path.basename(target), "title": title, "note": note, "answer": answer.get("exactObjective", answer["status"])})
        path = os.path.join(ROOT, "web/public/proofs/index.json")
        if CHECK:
            if json.load(open(path)) != listing:
                raise SystemExit("proofs/index.json differs from the solver")
        else:
            with open(path, "w") as f:
                json.dump(listing, f, indent=1)
                f.write("\n")
    print(f"{len(cases)} cases and {len(listing)} certificates", "agree" if CHECK else "written")


main()
