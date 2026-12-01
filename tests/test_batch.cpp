// Solves every problem of a batch file with every method and prints one line per answer, for
// comparison with the Python oracle (tools/oracle.py).
//
//   problem N M SENSE         then N lines "cost lo hi int", M lines "lo hi nnz j v j v ..."
// Numbers are rationals; - stands for an absent bound.
#include <cstdio>
#include <fstream>
#include <iostream>

#include "exact/exact_lp.hpp"
#include "lp/iis.hpp"
#include "lp/lp_solve.hpp"
#include "mip/mip.hpp"

using namespace fg;

namespace {
Bound bound(const std::string& s) { return s == "-" ? Bound() : Bound(Rational::parse(s)); }

void lpLine(const char* name, const Problem& p, const LpOptions& o, bool exact) {
  LpData d = LpData::from(p);
  LpResult r = solveLp(d, o);
  double sign = p.maximize ? -1 : 1;
  std::printf("%s %s", name, statusName(r.status));
  if (r.status == Status::Optimal) std::printf(" %.17g kkt %.3g", sign * r.obj, kkt(d, r).worst());
  if (r.status == Status::Infeasible) std::printf(" margin %.3g", farkasMargin(d, r.farkas));
  if (r.status == Status::Unbounded) std::printf(" margin %.3g", rayMargin(d, r.ray));
  std::printf("\n");
  if (!exact) return;
  ExactLp e = ExactLp::from(p);
  ExactResult x = solveExact(e, r.basis);
  std::string check;
  if (x.status == Status::Optimal) check = checkOptimal(e, x.x, x.y);
  if (x.status == Status::Infeasible) check = checkFarkas(e, x.farkas);
  if (x.status == Status::Unbounded) check = checkRay(e, x.ray);
  std::printf("exact %s", statusName(x.status));
  if (x.status == Status::Optimal) std::printf(" %s", (p.maximize ? -x.obj : x.obj).str().c_str());
  std::printf(" start %d check %s\n", x.startWasOptimal ? 1 : 0, check.empty() ? "ok" : "BAD");
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return 0;  // nothing to do under a plain test run
  std::ifstream in(argv[1]);
  std::string proofDir = argc > 2 ? argv[2] : "";
  std::string word;
  long index = 0;
  while (in >> word) {
    size_t n, m;
    std::string sense;
    in >> n >> m >> sense;
    Problem p;
    p.maximize = sense == "max";
    bool ints = false;
    for (size_t j = 0; j < n; ++j) {
      std::string c, l, h;
      int k;
      in >> c >> l >> h >> k;
      ints = ints || k;
      p.addCol("x" + std::to_string(j), Rational::parse(c), bound(l), bound(h), k != 0);
    }
    for (size_t i = 0; i < m; ++i) {
      std::string l, h;
      size_t nz;
      in >> l >> h >> nz;
      std::vector<Term> t;
      for (size_t k = 0; k < nz; ++k) {
        int j;
        std::string v;
        in >> j >> v;
        t.push_back({j, Rational::parse(v)});
      }
      p.addRow("r" + std::to_string(i), bound(l), bound(h), std::move(t));
    }
    std::printf("problem %ld\n", index);
    if (ints) {
      MipOptions o;
      MipResult r = solveMip(p, o);
      auto name = [](MipResult::Status s) {
        return s == MipResult::Status::Optimal ? "optimal" : s == MipResult::Status::Infeasible ? "infeasible"
               : s == MipResult::Status::Unbounded ? "unbounded" : "limit";
      };
      std::printf("mip %s %s\n", name(r.status), r.hasSolution ? r.obj.str().c_str() : "-");
      if (!proofDir.empty()) {
        o.proof = true;
        MipResult q = solveMip(p, o);
        std::printf("proof %s %s\n", name(q.status), q.hasSolution ? q.obj.str().c_str() : "-");
        std::ofstream(proofDir + "/" + std::to_string(index) + ".vipr") << q.proof;
      }
    } else {
      LpOptions o;
      lpLine("dual", p, o, true);
      o.presolve = false;
      lpLine("dual-raw", p, o, false);
      o.method = Method::Primal;
      lpLine("primal", p, o, false);
      o.simplex.bland = true;
      o.scale = false;
      lpLine("bland", p, o, false);
      o = {};
      o.method = Method::Barrier;
      lpLine("barrier", p, o, false);
      o.presolve = false;
      lpLine("barrier-raw", p, o, false);
      if (index % 4 == 0) {
        Iis q = findIis(p);
        if (q.found) std::printf("iis %zu\n", q.members.size());
      }
    }
    ++index;
  }
}
