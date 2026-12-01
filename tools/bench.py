#!/usr/bin/env python3
"""Timings on generated instances. Usage: bench.py BUILD [--quick]

Every instance is solved by several methods; the answers must agree. Prints a Markdown table.
"""
import json
import os
import random
import subprocess
import sys
import tempfile

BUILD = sys.argv[1]
QUICK = "--quick" in sys.argv
TMP = tempfile.mkdtemp()


def lp(name, sense, obj, rows, bounds=(), ints=()):
    path = os.path.join(TMP, name + ".lp")
    with open(path, "w") as f:
        f.write(sense + "\n o: " + expr(obj) + "\nSubject To\n")
        for i, (t, rel, b) in enumerate(rows):
            f.write(f" r{i}: {expr(t)} {rel} {b}\n")
        f.write("Bounds\n" + "".join(f" {b}\n" for b in bounds))
        if ints:
            f.write("General\n" + "".join(f" {v}\n" for v in ints))
        f.write("End\n")
    return path


def expr(t):
    return " ".join(("- " if c < 0 else "+ ") + f"{abs(c)} {v}" for v, c in t) or "0 x0"


def sparse(m, n, per, seed):
    r = random.Random(seed)
    x = [r.randint(0, 3) for _ in range(n)]
    rows = []
    for i in range(m):
        t = [(j, r.choice([-3, -2, -1, 1, 2, 3, 4])) for j in sorted(r.sample(range(n), per))]
        b = sum(v * x[j] for j, v in t)
        rel = r.choice([">=", ">=", "="])
        rows.append(([(f"x{j}", v) for j, v in t], rel, b - (r.randint(0, 3) if rel == ">=" else 0)))
    return lp(f"sparse-{m}x{n}", "Minimize", [(f"x{j}", r.randint(5, 30)) for j in range(n)], rows)


def transport(s, d, seed):
    r = random.Random(seed)
    need = [r.randint(5, 30) for _ in range(d)]
    total = sum(need)
    cap = [total // s + r.randint(1, 20) for _ in range(s)]
    rows = [([(f"x{i}_{j}", 1) for j in range(d)], "<=", cap[i]) for i in range(s)]
    rows += [([(f"x{i}_{j}", 1) for i in range(s)], ">=", need[j]) for j in range(d)]
    return lp(f"transport-{s}x{d}", "Minimize", [(f"x{i}_{j}", r.randint(1, 50)) for i in range(s) for j in range(d)], rows)


def multiperiod(T, K, seed):
    r = random.Random(seed)
    obj, rows, bounds = [], [], []
    for t in range(T):
        for k in range(K):
            obj += [(f"m{t}_{k}", r.randint(3, 9)), (f"s{t}_{k}", r.randint(1, 3))]
            prev = [(f"s{t-1}_{k}", 1)] if t else []
            rows.append((prev + [(f"m{t}_{k}", 1), (f"s{t}_{k}", -1)], "=", r.randint(5, 40)))
        rows.append(([(f"m{t}_{k}", r.randint(1, 4)) for k in range(K)], "<=", K * 60))
    return lp(f"production-{T}x{K}", "Minimize", obj, rows, bounds)


def knapsack(n, m, seed):
    r = random.Random(seed)
    w = [[r.randint(5, 60) for _ in range(n)] for _ in range(m)]
    rows = [([(f"x{j}", w[i][j]) for j in range(n)], "<=", sum(w[i]) // 2) for i in range(m)]
    return lp(f"knapsack-{m}x{n}", "Maximize", [(f"x{j}", r.randint(10, 60)) for j in range(n)], rows,
              [f"x{j} <= 1" for j in range(n)], [f"x{j}" for j in range(n)])


def setcover(m, n, seed):
    r = random.Random(seed)
    rows = [([(f"x{j}", 1) for j in sorted(r.sample(range(n), 6))], ">=", 1) for _ in range(m)]
    return lp(f"setcover-{m}x{n}", "Minimize", [(f"x{j}", r.randint(1, 9)) for j in range(n)], rows,
              [f"x{j} <= 1" for j in range(n)], [f"x{j}" for j in range(n)])


def fixedcharge(s, d, seed):
    r = random.Random(seed)
    need = [r.randint(5, 20) for _ in range(d)]
    rows = [([(f"y{i}_{j}", 1) for i in range(s)], "=", need[j]) for j in range(d)]
    rows += [([(f"y{i}_{j}", 1) for j in range(d)], "<=", sum(need) // 3) for i in range(s)]
    rows += [([(f"y{i}_{j}", 1), (f"b{i}_{j}", -2 * need[j])], "<=", 0) for i in range(s) for j in range(d)]
    obj = [(f"y{i}_{j}", r.randint(1, 5)) for i in range(s) for j in range(d)] + [(f"b{i}_{j}", r.randint(10, 40)) for i in range(s) for j in range(d)]
    ints = [f"b{i}_{j}" for i in range(s) for j in range(d)]
    return lp(f"fixedcharge-{s}x{d}", "Minimize", obj, rows, [f"{b} <= 1" for b in ints], ints)


def run(path, *args):
    out = subprocess.run([os.path.join(BUILD, "facetgrind"), "solve", path, "--json", os.path.join(TMP, "o.json"), *args],
                         capture_output=True, text=True, timeout=300)
    if out.returncode not in (0, 2):
        raise SystemExit(f"{path} {args}: {out.stderr}")
    d = json.load(open(os.path.join(TMP, "o.json")))
    d["seconds"] = float(out.stdout.split("seconds:")[1].split()[0])
    return d


def main():
    lps = [sparse(300, 500, 5, 1), sparse(1000, 1500, 5, 2), transport(40, 60, 3), multiperiod(40, 20, 4)]
    if not QUICK:
        lps += [sparse(3000, 5000, 5, 5), transport(80, 120, 6), multiperiod(120, 40, 7)]
    print("| LP | rows x columns | dual s | primal s | barrier + crossover s | exact check s | objective |")
    print("|---|---|---|---|---|---|---|")
    for p in lps:
        res = [run(p, "--method", m) for m in ("dual", "primal", "barrier")]
        ex = run(p, "--exact") if os.path.getsize(p) < 400000 else None
        objs = [r.get("objective") for r in res]
        assert all(r["status"] == "optimal" for r in res), (p, [r["status"] for r in res])
        assert max(objs) - min(objs) <= 1e-6 * (1 + abs(objs[0])), (p, objs)
        size = [r for r in open(p)]
        name = os.path.basename(p)[:-3]
        print(f"| {name} | {len(res[0]['duals'])} x {len(res[0]['variables'])} | " + " | ".join(f"{r['seconds']:.2f}" for r in res) +
              f" | {'' if ex is None else format(ex['seconds'], '.2f')} | {objs[0]:.10g} |", flush=True)
    mips = [knapsack(30, 5, 1), setcover(60, 80, 2), fixedcharge(4, 8, 3)]
    if not QUICK:
        mips += [knapsack(40, 8, 4), setcover(120, 150, 5), fixedcharge(5, 12, 6)]
    print("\n| MILP | nodes | seconds | 4 threads s | no cuts: nodes | objective |")
    print("|---|---|---|---|---|---|")
    for p in mips:
        a = run(p, "--time-limit", "60")
        b = run(p, "--time-limit", "60", "--threads", "4")
        c = run(p, "--time-limit", "60", "--cuts", "none")
        assert a["status"] != "optimal" or b["status"] != "optimal" or (a["exactObjective"] == b["exactObjective"] and a["nodes"] == b["nodes"])
        assert a["status"] != "optimal" or c["status"] != "optimal" or a["exactObjective"] == c["exactObjective"]
        print(f"| {os.path.basename(p)[:-3]} | {a['nodes']} | {a['seconds']:.2f}{'' if a['status'] == 'optimal' else ' (' + a['status'] + ')'} | "
              f"{b['seconds']:.2f} | {c['nodes']}{'' if c['status'] == 'optimal' else ' (' + c['status'] + ')'} | {a['objective']} |", flush=True)


main()
