#!/usr/bin/env python3
"""Compares facetgrind with an independent exact solver on random problems.

The oracle is a rational tableau simplex with Bland's rule (fractions, standard library only) for
linear programs and plain enumeration for integer programs. Usage:

    oracle.py BUILD lp  COUNT [SEED]
    oracle.py BUILD mip COUNT [SEED] [--proofs]
"""
import itertools
import os
import random
import subprocess
import sys
import tempfile
from fractions import Fraction as F


# ---------------------------------------------------------------- the oracle
def tableau(a, b, c):
    """min c x, a x = b, x >= 0. Returns (status, value)."""
    m, n = len(a), len(c)
    rows = []
    for i in range(m):
        s = -1 if b[i] < 0 else 1
        rows.append([s * v for v in a[i]] + [F(int(i == k)) for k in range(m)] + [s * b[i]])
    basis = [n + i for i in range(m)]

    def run(cost, allowed):
        z = list(cost) + [F(0)]
        for i, j in enumerate(basis):
            if z[j]:
                f = z[j]
                z = [u - f * v for u, v in zip(z, rows[i])]
        while True:
            q = next((j for j in range(allowed) if z[j] < 0), None)
            if q is None:
                return True, -z[-1]
            r = None
            for i in range(m):
                if rows[i][q] > 0:
                    t = rows[i][-1] / rows[i][q]
                    if r is None or t < best or (t == best and basis[i] < basis[r]):
                        r, best = i, t
            if r is None:
                return False, None
            p = rows[r][q]
            rows[r] = [v / p for v in rows[r]]
            for i in range(m):
                if i != r and rows[i][q]:
                    f = rows[i][q]
                    rows[i] = [u - f * v for u, v in zip(rows[i], rows[r])]
            f = z[q]
            z = [u - f * v for u, v in zip(z, rows[r])]
            basis[r] = q

    _, v = run([F(0)] * n + [F(1)] * m, n)
    if v > 0:
        return "infeasible", None
    for i in range(m):  # drive artificials out
        if basis[i] >= n:
            q = next((j for j in range(n) if rows[i][j]), None)
            if q is None:
                continue
            p = rows[i][q]
            rows[i] = [v / p for v in rows[i]]
            for k in range(m):
                if k != i and rows[k][q]:
                    f = rows[k][q]
                    rows[k] = [u - f * v for u, v in zip(rows[k], rows[i])]
            basis[i] = q
    ok, v = run(list(c) + [F(0)] * m, n)
    return ("optimal", v) if ok else ("unbounded", None)


def solve_lp(p):
    """Problem dict -> (status, value), by conversion to standard form."""
    cols, cost, off = [], [], F(0)
    n, m = len(p["cols"]), len(p["rows"])
    sg = -1 if p["max"] else 1
    maps, extra = [], []
    for c, lo, hi, _ in p["cols"]:
        if lo is not None and hi is not None and lo > hi:
            return "infeasible", None
        if lo is not None:
            maps.append((lo, [(len(cost), 1)]))
            cost.append(sg * c)
            if hi is not None:
                extra.append((len(cost) - 1, hi - lo))
        elif hi is not None:
            maps.append((hi, [(len(cost), -1)]))
            cost.append(-sg * c)
        else:
            maps.append((F(0), [(len(cost), 1), (len(cost) + 1, -1)]))
            cost += [sg * c, -sg * c]
        off += sg * c * maps[-1][0]
    a, b = [], []

    def add(terms, rhs, slack):
        row = {}
        for j, v in terms:
            base, parts = maps[j]
            rhs -= v * base
            for k, s in parts:
                row[k] = row.get(k, F(0)) + s * v
        if slack:
            row[len(cost)] = F(slack)
            cost.append(F(0))
        a.append(row)
        b.append(rhs)

    for lo, hi, terms in p["rows"]:
        if lo is not None and hi is not None and lo > hi:
            return "infeasible", None
        if lo is not None and lo == hi:
            add(terms, lo, 0)
        else:
            if lo is not None:
                add(terms, lo, -1)
            if hi is not None:
                add(terms, hi, 1)
    for k, u in extra:
        a.append({k: F(1), len(cost): F(1)})
        cost.append(F(0))
        b.append(u)
    dense = [[r.get(j, F(0)) for j in range(len(cost))] for r in a]
    st, v = tableau(dense, b, cost)
    return (st, sg * (v + off)) if st == "optimal" else (st, None)


def solve_mip(p):
    """Enumerates the integer variables; the continuous rest is an LP."""
    ints = [j for j, c in enumerate(p["cols"]) if c[3]]
    cont = [j for j, c in enumerate(p["cols"]) if not c[3]]
    sg = -1 if p["max"] else 1
    best = None
    for pick in itertools.product(*[range(int(p["cols"][j][1]), int(p["cols"][j][2]) + 1) for j in ints]):
        x = dict(zip(ints, pick))
        base = sum((p["cols"][j][0] * v for j, v in x.items()), F(0))
        if not cont and best is not None and sg * base >= sg * best:
            continue
        rows, ok = [], True
        for lo, hi, t in p["rows"]:
            s = sum((v * x[j] for j, v in t if j in x), F(0))
            rest = [(cont.index(j), v) for j, v in t if j not in x]
            if rest:
                rows.append((None if lo is None else lo - s, None if hi is None else hi - s, rest))
            elif (lo is not None and s < lo) or (hi is not None and s > hi):
                ok = False
                break
        if not ok:
            continue
        if cont:
            st, v = solve_lp({"max": p["max"], "cols": [p["cols"][j] for j in cont], "rows": rows})
            if st == "infeasible":
                continue
            if st == "unbounded":
                return "unbounded", None
            base += v
        if best is None or sg * base < sg * best:
            best = base
    return ("optimal", best) if best is not None else ("infeasible", None)


# ---------------------------------------------------------------- generators
def value(r, kind):
    if kind == 0:
        return F(r.randint(-5, 5))
    if kind == 1:
        return F(r.randint(-40, 40), r.choice([1, 2, 3, 4, 5, 7, 10]))
    return F(r.choice([-1, 0, 1]))


def random_lp(r):
    n, m = r.randint(1, 8), r.randint(0, 8)
    kind = r.choice([0, 0, 1, 2])
    cols = []
    for _ in range(n):
        s = r.random()
        lo, hi = F(0), None
        if s < 0.25:
            lo, hi = F(r.randint(-4, 2)), F(r.randint(2, 8))
        elif s < 0.33:
            lo = None
        elif s < 0.40:
            lo, hi = None, F(r.randint(-3, 5))
        elif s < 0.44:
            lo = hi = F(r.randint(-3, 3))
        cols.append((value(r, kind), lo, hi, 0))
    dense = r.choice([0.3, 0.6, 1.0])
    rows = []
    for _ in range(m):
        t = [(j, v) for j in range(n) if r.random() < dense and (v := value(r, kind))]
        if rows and r.random() < 0.15:  # repeat or scale an earlier row: degeneracy
            k = F(r.choice([1, -1, 2]))
            t = [(j, k * v) for j, v in rows[-1][2]]
        b = value(r, kind) + (0 if r.random() < 0.4 else r.randint(0, 10))
        s = r.random()
        if s < 0.45:
            rows.append((None, b, t))
        elif s < 0.7:
            rows.append((b, None, t))
        elif s < 0.9:
            rows.append((b, b, t))
        else:
            rows.append((b, b + r.randint(0, 5), t))
    return {"max": r.random() < 0.5, "cols": cols, "rows": rows}


def random_mip(r):
    style = r.random()
    n = r.randint(2, 7)
    cols = []
    for _ in range(n):
        if style < 0.35 or not cols or r.random() < 0.7:
            hi = 1 if style < 0.6 else r.randint(1, 4)
            lo = 0 if r.random() < 0.8 else -1
            cols.append((value(r, r.choice([0, 1])), F(lo), F(hi), 1))
        else:
            cols.append((value(r, 0), F(0), F(r.randint(1, 6)), 0))
    rows = []
    for _ in range(r.randint(1, 5)):
        t = [(j, F(r.randint(-9, 9)) if style < 0.7 else value(r, 1)) for j in range(n) if r.random() < 0.8]
        t = [(j, v) for j, v in t if v]
        mid = sum((v * (cols[j][1] + cols[j][2]) / 2 for j, v in t), F(0))
        b = F(int(mid)) + r.randint(-4, 4)
        s = r.random()
        if s < 0.6:
            rows.append((None, b, t))
        elif s < 0.85:
            rows.append((b, None, t))
        else:
            rows.append((b, b, t))
    return {"max": r.random() < 0.5, "cols": cols, "rows": rows}


CYCLING = [  # Beale, Kuhn, Marshall-Suurballe
    {"max": False, "cols": [(F(-3, 4), F(0), None, 0), (F(150), F(0), None, 0), (F(-1, 50), F(0), None, 0), (F(6), F(0), None, 0)],
     "rows": [(None, F(0), [(0, F(1, 4)), (1, F(-60)), (2, F(-1, 25)), (3, F(9))]),
              (None, F(0), [(0, F(1, 2)), (1, F(-90)), (2, F(-1, 50)), (3, F(3))]), (None, F(1), [(2, F(1))])]},
    {"max": False, "cols": [(F(-2), F(0), None, 0), (F(-3), F(0), None, 0), (F(1), F(0), None, 0), (F(12), F(0), None, 0)],
     "rows": [(None, F(0), [(0, F(-2)), (1, F(-9)), (2, F(1)), (3, F(9))]),
              (None, F(0), [(0, F(1, 3)), (1, F(1)), (2, F(-1, 3)), (3, F(-2))]),
              (None, F(2), [(0, F(2)), (1, F(3)), (2, F(-1)), (3, F(-12))])]},
    {"max": True, "cols": [(F(10), F(0), None, 0), (F(-57), F(0), None, 0), (F(-9), F(0), None, 0), (F(-24), F(0), None, 0)],
     "rows": [(None, F(0), [(0, F(1, 2)), (1, F(-11, 2)), (2, F(-5, 2)), (3, F(9))]),
              (None, F(0), [(0, F(1, 2)), (1, F(-3, 2)), (2, F(-1, 2)), (3, F(1))]), (None, F(1), [(0, F(1))])]},
]


def write(p):
    def b(v):
        return "-" if v is None else str(v)

    o = [f"problem {len(p['cols'])} {len(p['rows'])} {'max' if p['max'] else 'min'}"]
    o += [f"{c} {b(lo)} {b(hi)} {k}" for c, lo, hi, k in p["cols"]]
    o += [f"{b(lo)} {b(hi)} {len(t)} " + " ".join(f"{j} {v}" for j, v in t) for lo, hi, t in p["rows"]]
    return "\n".join(o) + "\n"


def read(path):
    """Problems in the batch format; kept here because they once went wrong."""
    with open(path) as f:
        w = f.read().split()
    i, out = 0, []

    def take():
        nonlocal i
        i += 1
        return w[i - 1]

    def b():
        t = take()
        return None if t == "-" else F(t)

    while i < len(w):
        take()
        n, m, sense = int(take()), int(take()), take()
        cols = [(F(take()), b(), b(), int(take())) for _ in range(n)]
        rows = [(b(), b(), [(int(take()), F(take())) for _ in range(int(take()))]) for _ in range(m)]
        out.append({"max": sense == "max", "cols": cols, "rows": rows})
    return out


def main():
    build, what, count = sys.argv[1], sys.argv[2], int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4].isdigit() else 1
    proofs = "--proofs" in sys.argv
    r = random.Random(seed)
    data = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tests/data/certify.txt")
    probs = ([dict(p) for p in CYCLING] if what == "lp" else read(data)) + [random_lp(r) if what == "lp" else random_mip(r) for _ in range(count)]
    tally, bad, worst = {}, 0, 0.0
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "batch.txt")
        with open(path, "w") as f:
            f.writelines(write(p) for p in probs)
        cmd = [os.path.join(build, "test_batch"), path] + ([tmp] if proofs else [])
        run = subprocess.run(cmd, capture_output=True, text=True, timeout=540)
        if run.returncode:
            print("solver crashed", run.returncode, run.stderr[-2000:], run.stdout[-300:])
            return 1
        answers = run.stdout.split("problem ")[1:]
        assert len(answers) == len(probs), (len(answers), len(probs))
        for k, (p, text) in enumerate(zip(probs, answers)):
            st, v = solve_lp(p) if what == "lp" else solve_mip(p)
            tally[st] = tally.get(st, 0) + 1
            errors = []
            for line in text.split("\n")[1:]:
                w = line.split()
                if not w:
                    continue
                if w[0] == "iis":
                    if st != "infeasible":
                        errors.append(line)
                    continue
                if w[1] != st:
                    errors.append(line)
                elif w[0] in ("mip", "proof", "exact"):
                    if v is not None and F(w[2]) != v:
                        errors.append(line)
                    if w[0] == "exact" and w[-1] != "ok":
                        errors.append(line)
                elif v is not None:
                    err = abs(float(w[2]) - float(v)) / (1 + abs(float(v)))
                    worst = max(worst, err, float(w[4]))
                    if err > 1e-6 or float(w[4]) > 1e-5:
                        errors.append(line)
                elif float(w[3]) <= 0:
                    errors.append(line)
            if proofs and not errors:
                cert = os.path.join(tmp, f"{k}.vipr")
                c = subprocess.run([os.path.join(build, "facetgrind-check"), cert], capture_output=True, text=True)
                want = "verified infeasible" if st == "infeasible" else f"verified optimal"
                if st != "unbounded" and (c.returncode or not c.stdout.startswith(want)):
                    errors.append("certificate: " + c.stdout + c.stderr)
            if errors:
                bad += 1
                if bad <= 5:
                    print(f"problem {k}: oracle {st} {v}", *errors, sep="\n  ")
                    print(write(p))
    print(f"{len(probs)} {what} problems, {tally}, {bad} disagreements" + (f", worst residual {worst:.1e}" if what == "lp" else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
