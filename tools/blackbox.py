#!/usr/bin/env python3
"""Drives the command line from outside: blackbox.py BUILD"""
import json
import os
import subprocess
import sys
import tempfile

BUILD = os.path.abspath(sys.argv[1])
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EX = os.path.join(ROOT, "examples")
TMP = tempfile.mkdtemp()
fails = checks = 0


def check(ok, what):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("failed:", what)


def fg(*a, tool="facetgrind"):
    r = subprocess.run([os.path.join(BUILD, tool), *a], capture_output=True, text=True, timeout=200)
    return r.returncode, r.stdout, r.stderr


def solve(f, *a):
    code, out, err = fg("solve", f, "--json", *a)
    check(code == 0, f"{f} {a}: exit {code} {err}")
    return json.loads(out) if out else {}


def tmp(name, text=None):
    p = os.path.join(TMP, name)
    if text is not None:
        with open(p, "w") as f:
            f.write(text)
    return p


# Known answers of the examples.
known = {"blending": 208.7298224878969, "facility": 879, "lotsizing": 3396, "binpacking": 5, "tsp": 360, "cuttingstock": 52,
         "timetable": 20, "sudoku": 0, "portfolio": 0.007593055773000603}
for name, want in known.items():
    d = solve(os.path.join(EX, name + ".fgm"))
    check(d.get("status") == "optimal" and abs(d["objective"] - want) < 1e-9 * (1 + want), f"{name}: {d.get('status')} {d.get('objective')}")

# The sudoku solution is a sudoku.
d = solve(os.path.join(EX, "sudoku.fgm"))
grid = {}
for k, v in d["variables"].items():
    if v > 0.5:
        r, c, n = map(int, k[2:-1].split(","))
        grid[r, c] = n
check(len(grid) == 81, "sudoku is full")
for k in range(1, 10):
    check({grid[k, j] for j in range(1, 10)} == {grid[j, k] for j in range(1, 10)} == set(range(1, 10)), "sudoku lines")
    a, b = divmod(k - 1, 3)
    check({grid[3 * a + i, 3 * b + j] for i in (1, 2, 3) for j in (1, 2, 3)} == set(range(1, 10)), "sudoku boxes")
# The tour is one cycle.
d = solve(os.path.join(EX, "tsp.fgm"))
adj = {}
for k, v in d["variables"].items():
    if v > 0.5:
        i, j = k[3:-1].split(",")
        adj.setdefault(i, []).append(j)
        adj.setdefault(j, []).append(i)
seen, at, prev = ["1"], adj["1"][0], "1"
while at != "1":
    seen.append(at)
    at, prev = next(n for n in adj[at] if n != prev), at
check(len(seen) == 16 and len(adj) == 16, "tour visits every city once")

# All methods, formats and exact arithmetic agree.
lp = os.path.join(EX, "blending.fgm")
ref = solve(lp, "--exact")
check(ref["exactlyVerified"] and "/" in ref["exactObjective"], "exact objective is a fraction")
for a in (["--method", "primal"], ["--method", "barrier"], ["--no-presolve"], ["--bland", "--method", "primal", "--no-scale"], ["--no-crossover", "--method", "barrier"]):
    check(abs(solve(lp, *a)["objective"] - ref["objective"]) < 1e-6, str(a))
for ext in (".mps", ".lp"):
    out = tmp("b" + ext)
    check(fg("convert", lp, out)[0] == 0, "convert")
    check(abs(solve(out)["objective"] - ref["objective"]) < 1e-9, "converted " + ext)
bas, sol = tmp("b.bas"), tmp("b.sol")
solve(lp, "--basis-out", bas, "--sol", sol)
check(solve(lp, "--basis", bas, "--no-perturb")["iterations"] <= 1, "warm start")
check("# status optimal" in open(sol).read(), "solution file")
r = solve(lp, "--ranging")
check(all(lo is None or lo <= 0.35 + 1e-9 for lo, hi in [r["costRanges"]["use[soy]"]]), "ranging contains the coefficient")

# Certificates: accepted, bound to the model, and rejected after any tampering with the claim.
for name in ("covering.lp", "parity.lp", "timetable.fgm", "tsp.fgm", "lotsizing.fgm", "facility.fgm", "binpacking.fgm"):
    cert, model = tmp("c.vipr"), os.path.join(EX, name)
    solve(model, "--proof", cert)
    code, out, _ = fg(cert, "--model", model, tool="facetgrind-check")
    check(code == 0 and out.startswith("verified"), f"{name}: {out}")
    text = open(cert).read()
    if "RTP range" in text:
        v = text.split("RTP range ")[1].split()[0]
        bad = text.replace(f"RTP range {v} {v}", f"RTP range {int(v) + 1} {int(v) + 1}")
        check(fg(tmp("t.vipr", bad), tool="facetgrind-check")[0] == 1, name + " wrong value accepted")
    i = text.index("CON ")
    j = text.index("\n", i) + 1
    k = text.index("\n", j)
    w = text[j:k].split()
    w[2] = str(int(w[2].split("/")[0]) + 1)
    code, out, _ = fg(tmp("t.vipr", text[:j] + " ".join(w) + text[k:]), "--model", model, tool="facetgrind-check")
    check(code == 1, name + " foreign constraint accepted")
# Coefficients so wide that floating point tolerances hide a violated row; answers by enumeration.
w = [370049716843, 783054414391, 192758233555, 154173599159, 549588826924, 745991756568, 186195547227, 135171874002]
c = [39, 49, 12, 6, 5, 2, 23, 40]
wide = tmp("wide.lp", "Maximize\n o: " + " + ".join(f"{v} x{j}" for j, v in enumerate(c)) + "\nSubject To\n k: " + " + ".join(f"{v} x{j}" for j, v in enumerate(w)) +
           " <= 1298592324549\nBinary\n " + " ".join(f"x{j}" for j in range(8)) + "\nEnd\n")
best = max(sum(c[j] for j in range(8) if s >> j & 1) for s in range(256) if sum(w[j] for j in range(8) if s >> j & 1) <= 1298592324549)
check(solve(wide)["objective"] == best, "wide knapsack")
# A certificate that leaves out a constraint of the model, so that a forbidden point looks optimal.
small = tmp("m.lp", "Minimize\n o: x\nSubject To\n a: x >= 5\nGeneral\n x\nEnd\n")
forged = tmp("f.vipr", "VER 1.0 VAR 1 x INT 1 0 OBJ min 1 0 1 CON 1 0 b G 0 1 0 1 RTP range 0 0 SOL 1 s 1 0 0 DER 0\n")
code, out, _ = fg(forged, "--model", small, tool="facetgrind-check")
check(code == 1 and "a solution violates the model" in out, f"omitted constraint accepted: {out}")
# Two triangles satisfy every degree row of a six city tour, but they are not a tour.
six = "set C := 1..6;\nvar go {i in C, j in C: i < j} binary;\nminimize len: sum{i in C, j in C: i < j} (if (i <= 3 and j <= 3) or i >= 4 then 1 else 9) * go[i, j];\n"
six += "subject to deg {k in C}: sum{i in C, j in C: i < j and (i = k or j = k)} go[i, j] = 2;\n"
tour, plain = tmp("tour.fgm", six + "lazy tour go over C;\n"), tmp("plain.fgm", six)
solve(plain, "--proof", tmp("two.vipr"))
check(fg(tmp("two.vipr"), "--model", plain, tool="facetgrind-check")[0] == 0, "two triangles")
code, out, _ = fg(tmp("two.vipr"), "--model", tour, tool="facetgrind-check")
check(code == 1 and "not a tour" in out, f"two triangles accepted as a tour: {out}")
solve(tour, "--proof", tmp("one.vipr"))
check(fg(tmp("one.vipr"), "--model", tour, tool="facetgrind-check")[0] == 0, "tour")
check(fg(tmp("c.vipr"), "--model", os.path.join(EX, "covering.lp"), tool="facetgrind-check")[0] == 1, "certificate of another model")

# Determinism over threads, including the certificate text.
texts = set()
for t in "1234":
    out = tmp("d" + t + ".vipr")
    solve(os.path.join(EX, "lotsizing.fgm"), "--threads", t, "--proof", out)
    texts.add(open(out).read())
check(len(texts) == 1, "certificates differ between thread counts")

# Infeasible, unbounded, limits, certificates in JSON.
inf = tmp("i.lp", "Minimize\n x\nSubject To\n a: x + y >= 3\n b: x + y <= 2\nEnd\n")
d = solve(inf)
check(d["status"] == "infeasible" and d["farkas"]["a"] * d["farkas"]["b"] < 0, "farkas")
d = solve(tmp("u.lp", "Maximize\n x + y\nSubject To\n a: x - y <= 2\nEnd\n"), "--exact")
check(d["status"] == "unbounded" and d["ray"]["x"] >= 0 and d["ray"]["x"] + d["ray"]["y"] > 0, "ray")
code, out, _ = fg("iis", os.path.join(EX, "conflict.lp"))
check(code == 0 and "wheel_hours" in out and "finish" in out and "rush" in out and "3 members" in out, "iis")
check(fg("iis", lp)[0] == 2, "iis of a feasible problem")
check(fg("solve", os.path.join(EX, "lotsizing.fgm"), "--node-limit", "1", "--cuts", "none", "--no-heuristics")[0] == 2, "node limit")
code, out, _ = fg("flow", os.path.join(EX, "network.min"))
check(code == 0 and "objective 263" in out, "flow")
check(solve(tmp("n.lp", "Minimize\n o: [ x * y ] / 2\nSubject To\n a: x + y >= 1\nEnd\n"))["status"] == "nonconvex", "nonconvex")

# Errors: one line on standard error, status 1.
for args, text in (
    (["solve", tmp("missing.lp")], "cannot open"),
    (["solve", tmp("e.lp", "Minimize\n x +\n")], "e.lp:3:1: expected a term"),
    (["solve", tmp("e.fgm", "var x;\nminimize o: y;\n")], "e.fgm:2:13: unknown name 'y'"),
    (["solve", tmp("e.mps", "NAME\nROWS\n X R\n")], "e.mps:3:2: row type"),
    (["solve", lp, "--bogus"], "unknown option"),
    (["solve", lp, "--threads", "9"], "out of range"),
    (["solve", lp, "--method", "magic"], "--method must be"),
    (["solve", os.path.join(EX, "facility.fgm"), "--cuts", "deep"], "unknown family"),
    (["frobnicate", lp], "unknown command"),
    (["flow", tmp("e.min", "p min 2 1\na 1 9 0 1 1\n")], "e.min:2:1: bad arc line"),
):
    code, out, err = fg(*args)
    check(code == 1 and text in err and err.count("\n") == 1 and out == "", f"{args}: {code} {err!r}")
print(f"blackbox: {checks} checks, {fails} failures")
sys.exit(1 if fails else 0)
