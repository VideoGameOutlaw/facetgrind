#!/usr/bin/env python3
"""Plants bugs one at a time and checks that the tests notice: mutants.py WORKDIR"""
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.abspath(sys.argv[1])
ONLY = sys.argv[2] if len(sys.argv) > 2 else ""  # run only the mutants of files matching this
MUTANTS = [
    ("src/num/bigint.cpp", "if (t < 0) {\n      --qh;", "if (false) {\n      --qh;", "num"),
    ("src/num/rational.cpp", "if (!r.isZero()) q = q.shiftLeft(1)", "if (false) q = q.shiftLeft(1)", "num"),
    ("src/lp/lu.cpp", "for (auto& e : eta.e) nd += e.v * dense[e.i];", "", "lu"),
    ("src/lp/lu.cpp", "y.a[e.i] += e.v * v;\n    }\n  }\n  if (y.sparse", "y.a[e.i] -= e.v * v;\n    }\n  }\n  if (y.sparse", "lu"),
    ("src/lp/dual.cpp", "at_[j] = at_[j] == At::Lower ? At::Upper : At::Lower;\n        x_[j] = at_[j] == At::Lower ? lo_[j] : hi_[j];\n        double delta", "x_[j] = at_[j] == At::Lower ? hi_[j] : lo_[j];\n        double delta", "lp"),
    ("src/lp/presolve.cpp", "bool fromCol = (dk > 0 && op.tightLo) || (dk < 0 && op.tightHi);", "bool fromCol = false;", "lp"),
    ("src/lp/presolve.cpp", "if (std::fabs(need) > std::fabs(best)) best = need;", "best = need;", "lp"),
    ("src/lp/presolve.cpp", "for (auto [j, v] : fix) fixCol(j, v);\n    rowGone_[i] = 1;", "removeRow(i);\n    for (auto [j, v] : fix) fixCol(j, v);", "lp"),
    ("src/lp/ipm.cpp", "dtau = (eta * rg + dot(st.c, u)", "dtau = (eta * rg - dot(st.c, u)", "lp"),
    ("src/lp/lp_solve.cpp", "bool hurtsUp = at[k] == At::Free || (at[k] == At::Lower ? a > 0 : a < 0);", "bool hurtsUp = a > 0;", "lp"),
    ("src/exact/exact_lp.cpp", "v += y[i] * *b;\n    for", "v += y[i] * *b;\n    if (false) for", "lp"),
    ("src/lp/iis.cpp", "if (c[j].sign() < 0) out.push_back({IisMember::ColLo, static_cast<int>(j)});", "", "lp"),
    ("src/io/mps.cpp", "r.lo = *r.hi - v.abs();", "r.lo = *r.hi + v.abs();", "io"),
    ("src/io/aml_eval.cpp", "Rational(e.kind == K::Add ? 1 : -1)", "Rational(1)", "io"),
    ("src/net/network.cpp", "if (room <= delta && room < kUnlimited) {", "if (room > delta && room < kUnlimited) {", "net"),
    ("src/qp/active_set.cpp", "z[n + t].sign() < 0) drop = t;", "z[n + t].sign() > 0) drop = t;", "qp"),
    ("src/mip/search.cpp", "{j, true, lo[j] + steps, -2, false}", "{j, true, lo[j], -2, false}", "mip"),
    ("src/mip/search.cpp", "side == 0 ? r.split : r.split + 1, -1, false", "side == 0 ? r.split : r.split + 2, -1, false", "mip"),
    ("src/mip/propagate.cpp", "double nb = std::floor(limitValue + 1e-6);", "double nb = std::floor(limitValue + 1e-6) - 1;", "mip"),
    ("src/mip/symmetry.cpp", "[&](int v) { return g[v] != v; })) continue;", "[&](int) { return false; })) continue;", "mip"),
    ("src/mip/mip.cpp", "objGrid_.toDouble() * (1 - 1e-6)", "objGrid_.toDouble() * 3", "mip"),
    ("src/mip/certify.cpp", "hi[j] = le;\n  int a = certifyNode", "hi[j] = ge;\n  int a = certifyNode", "proof"),
    ("src/mip/certify.cpp", "if (!cost || !target) return -1;", "if (!target) return -1;", "proof"),
    ("src/mip/proof.cpp", "d.rhs = s == Sense::Ge ? d.rhs.ceil() : d.rhs.floor();", "d.rhs = d.rhs.ceil() + Rational(1);", "proof"),
    ("src/mip/cuts_mir.cpp", "Rational fl = rhs.floor();", "Rational fl = rhs.ceil();", "cuts"),
    ("src/mip/proof.cpp", "o += \" { uns \" + std::to_string(number[d.a])", "o += \" { uns \" + std::to_string(number[d.b])", "proof"),
    ("check/main.cpp", "if (t != l1) k.assumptions.insert(t);", "(void)t;", "checker"),
    ("check/main.cpp", "if ((p.sense == sense) != (m.sign() > 0)) throw", "if (false) throw", "checker"),
]
CHECKER = {
    "split": "VER 1.0\nVAR 1\nx\nINT 1\n0\nOBJ min\n0\nCON 2 2\na G 0 1 0 1\nb L 1 1 0 1\nRTP infeas\nSOL 0\nDER 7\n"
             "l L 3 1 0 1 { asm } -1\ng G 4 1 0 1 { asm } -1\nm L 1 1 0 1 { asm } -1\nn G 2 1 0 1 { asm } -1\n"
             "e G 1 0 { lin 2 3 1 4 -1 } -1\nh G 1 0 { lin 2 5 1 1 -1 } -1\nf G 1 0 { uns 6 4 7 5 } -1\n",
    "sign": "VER 1.0\nVAR 1\nx\nINT 0\nOBJ min\n0\nCON 2 2\na G 0 1 0 1\nb G -1 1 0 1\nRTP infeas\nSOL 0\nDER 1\n"
            "e G 1 0 { lin 2 0 1 1 -1 } -1\n",
}


def run(*cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, timeout=500, **kw)


def build(src, out):
    env = dict(os.environ, OUT=out, CXXFLAGS="-O1")
    return run("./build.sh", cwd=src, env=env)


def caught(src, out, suite):
    env = dict(os.environ, FACETGRIND_TEST_SCALE="0.6" if suite == "lp" else "0.1")
    py = sys.executable
    if suite == "checker":
        for name, text in CHECKER.items():
            p = os.path.join(out, name + ".vipr")
            with open(p, "w") as f:
                f.write(text)
            if run(os.path.join(out, "facetgrind-check"), p).returncode == 0:
                return "accepted the unsound certificate " + name
        return None
    if suite == "proof":
        r = run(py, os.path.join(src, "tools/oracle.py"), out, "mip", "40", "3", "--proofs")
        return "oracle with certificates" if r.returncode else None
    if suite == "cuts":  # the two derivations no longer meet, so the cuts are refused
        r = run(os.path.join(out, "test_mip"), env=env)
        return "test_mip" if r.returncode else None
    try:
        r = run(os.path.join(out, "test_" + suite), env=env)
    except subprocess.TimeoutExpired:
        return "test_" + suite + " (timeout)"
    if r.returncode:
        return "test_" + suite
    if suite in ("lp", "mip"):
        r = run(py, os.path.join(src, "tools/oracle.py"), out, suite, "400" if suite == "lp" else "120", "9")
        if r.returncode:
            return "oracle " + suite
    return None


def main():
    src, out = os.path.join(WORK, "src"), os.path.join(WORK, "out")
    shutil.rmtree(WORK, ignore_errors=True)
    shutil.copytree(ROOT, src, ignore=shutil.ignore_patterns("node_modules", "dist", ".git", "build"))
    b = build(src, out)
    if b.returncode:
        raise SystemExit(b.stderr)
    for suite in sorted({m[3] for m in MUTANTS if ONLY in m[0]}):
        why = caught(src, out, suite)
        if why:
            raise SystemExit(f"the unchanged program fails: {suite}: {why}")
    missed = 0
    chosen = [m for m in MUTANTS if ONLY in m[0]]
    for path, old, new, suite in chosen:
        f = os.path.join(src, path)
        text = open(f).read()
        if text.count(old) < 1:
            raise SystemExit(f"{path}: the text to change is gone: {old!r}")
        with open(f, "w") as g:
            g.write(text.replace(old, new, 1))
        b = build(src, out)
        why = "does not compile" if b.returncode else caught(src, out, suite)
        with open(f, "w") as g:
            g.write(text)
        missed += why is None or b.returncode != 0
        print(("MISSED " if why is None else "caught ") + path + ": " + new.strip().split("\n")[0][:60] + ("" if why is None else f"  [{why}]"), flush=True)
    print(f"{len(chosen) - missed} of {len(chosen)} planted bugs caught")
    return 1 if missed else 0


sys.exit(main())
