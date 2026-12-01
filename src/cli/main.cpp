// facetgrind: command line front end.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <optional>

#include "cli/report.hpp"
#include "exact/exact_lp.hpp"
#include "io/aml.hpp"
#include "mip/extras.hpp"
#include "net/network.hpp"
#include "qp/qp.hpp"

namespace fg {
namespace {

const char* kUsage = R"(usage: facetgrind COMMAND FILE [options]

commands
  solve FILE          solve an LP, MILP or convex QP
  iis FILE            irreducible infeasible subsystem of an infeasible LP
  flow FILE           minimum cost flow, DIMACS .min file, network simplex
  convert FILE OUT    translate between .mps, .lp and .fgm (output: .mps or .lp)

files: .mps (free; --fixed-mps for the fixed layout), .lp, .fgm (modelling language)

solve options
  --method M          dual (default), primal or barrier, for the LP
  --relax             ignore integrality
  --exact             verify or repair the final LP basis in rational arithmetic
  --ranging           objective and right-hand side ranges
  --no-presolve  --no-scale  --no-perturb  --no-crossover  --bland
  --basis FILE        start from a basis file        --basis-out FILE  write one
  --proof FILE        MILP: write a VIPR-style certificate
  --threads N         1 to 4; the answer does not depend on it
  --node-limit N      --time-limit SECONDS
  --branch B          reliability (default), pseudocost or fractional
  --select S          hybrid (default), bound or depth
  --cuts LIST         comma separated: gomory,mir,cover,flowcover,clique,zerohalf, or all or none
  --no-heuristics  --no-probing  --no-conflicts  --no-symmetry
  --json [FILE]       result as JSON (standard output without FILE or with -)
  --sol FILE          solution file
  --quiet             print only the status and objective

exit status: 0 solved to a final answer, 1 bad input or usage, 2 stopped early or failed
)";

struct Usage : std::runtime_error {
  using std::runtime_error::runtime_error;
};

struct Args {
  std::string command, file, out;
  std::map<std::string, std::string> opt;
  bool has(const char* k) const { return opt.count(k) > 0; }
  std::string get(const char* k, const char* dflt = "") const {
    auto it = opt.find(k);
    return it == opt.end() ? dflt : it->second;
  }
  double number(const char* k, double dflt, double lo, double hi) const {
    if (!has(k)) return dflt;
    char* end = nullptr;
    const std::string s = get(k);
    double v = std::strtod(s.c_str(), &end);
    if (s.empty() || *end || !(v >= lo && v <= hi)) throw Usage("--" + std::string(k) + ": '" + s + "' is out of range");
    return v;
  }
};

Args parseArgs(int argc, char** argv) {
  static const std::vector<std::string> valued = {"method", "basis", "basis-out", "proof", "threads", "node-limit",
                                                  "time-limit", "branch", "select", "cuts", "sol"};
  static const std::vector<std::string> flags = {"relax", "exact", "ranging", "no-presolve", "no-scale", "no-perturb",
                                                 "no-crossover", "bland", "no-heuristics", "no-probing", "no-conflicts",
                                                 "no-symmetry", "quiet", "fixed-mps"};
  Args a;
  std::vector<std::string> pos;
  for (int i = 1; i < argc; ++i) {
    std::string s = argv[i];
    if (s.rfind("--", 0) != 0) {
      pos.push_back(s);
      continue;
    }
    s = s.substr(2);
    if (s == "json") {
      bool value = i + 1 < argc && (std::strncmp(argv[i + 1], "--", 2) != 0) && !pos.empty() && pos.size() >= 2;
      a.opt[s] = value ? argv[++i] : "-";
    } else if (std::find(valued.begin(), valued.end(), s) != valued.end()) {
      if (i + 1 >= argc) throw Usage("--" + s + " needs a value");
      a.opt[s] = argv[++i];
    } else if (std::find(flags.begin(), flags.end(), s) != flags.end()) {
      a.opt[s] = "1";
    } else {
      throw Usage("unknown option --" + s);
    }
  }
  if (pos.empty()) throw Usage("no command given");
  a.command = pos[0];
  size_t want = a.command == "convert" ? 3 : 2;
  if (a.command != "solve" && a.command != "iis" && a.command != "flow" && a.command != "convert")
    throw Usage("unknown command '" + a.command + "'");
  if (pos.size() != want) throw Usage(a.command + " needs " + std::to_string(want - 1) + (want == 2 ? " file" : " files"));
  a.file = pos[1];
  if (want == 3) a.out = pos[2];
  return a;
}

bool ends(const std::string& s, const char* suffix) {
  size_t n = std::strlen(suffix);
  return s.size() >= n && s.compare(s.size() - n, n, suffix) == 0;
}

Model load(const std::string& path, bool fixedMps) {
  std::string text = readFile(path);
  try {
    Model m;
    if (ends(path, ".mps")) m.problem = readMps(text, fixedMps ? MpsFlavour::Fixed : MpsFlavour::Free);
    else if (ends(path, ".lp")) m.problem = readLp(text);
    else if (ends(path, ".fgm")) return readModel(text);
    else throw Usage(path + ": the file name must end in .mps, .lp or .fgm");
    return m;
  } catch (const ParseError& e) {
    throw std::runtime_error(path + ":" + e.what());
  }
}

double seconds() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

void solveLinear(const Problem& p, const Args& a, Answer& ans) {
  ans.kind = "lp";
  LpData d = LpData::from(p);
  LpOptions o;
  std::string m = a.get("method", "dual");
  if (m == "primal") o.method = Method::Primal;
  else if (m == "barrier") o.method = Method::Barrier;
  else if (m != "dual") throw Usage("--method must be dual, primal or barrier");
  o.presolve = !a.has("no-presolve");
  o.scale = !a.has("no-scale");
  o.simplex.perturb = !a.has("no-perturb");
  o.simplex.bland = a.has("bland");
  o.crossover = !a.has("no-crossover");
  Basis start;
  if (a.has("basis")) {
    try {
      start = readBasis(readFile(a.get("basis")), p);
    } catch (const ParseError& e) {
      throw std::runtime_error(a.get("basis") + ":" + e.what());
    }
    o.start = &start;
  }
  LpStats st;
  LpResult r = solveLp(d, o, &st);
  ans.status = statusName(r.status);
  double sign = d.negated ? -1 : 1;
  ans.info.push_back({"iterations", std::to_string(r.iterations)});
  ans.info.push_back({"presolve", "{\"rows\": " + std::to_string(st.removedRows) + ", \"columns\": " + std::to_string(st.removedCols) + "}"});
  if (m == "barrier") ans.info.push_back({"barrierIterations", std::to_string(st.ipm.iterations)});
  if (r.status == Status::Optimal) {
    ans.hasObjective = true;
    ans.objective = sign * r.obj;
    ans.x = r.x;
    ans.activity = r.activity;
    ans.duals = r.y;
    ans.reduced = r.d;
    for (double& v : ans.duals) v *= sign;
    for (double& v : ans.reduced) v *= sign;
    Residuals q = kkt(d, r);
    ans.info.push_back({"residuals", "{\"primal\": " + number(q.primal) + ", \"dual\": " + number(q.dual) +
                                         ", \"complementarity\": " + number(q.complementarity) + ", \"gap\": " + number(q.gap) + "}"});
  }
  ans.farkas = r.farkas;
  ans.ray = r.ray;
  if (a.has("exact")) {
    ExactLp e = ExactLp::from(p);
    ExactResult x = solveExact(e, r.basis);
    ans.status = statusName(x.status);
    ans.info.push_back({"exactPivots", std::to_string(x.pivots)});
    ans.info.push_back({"floatingBasisWasOptimal", x.startWasOptimal ? "true" : "false"});
    std::string bad;
    if (x.status == Status::Optimal) {
      bad = checkOptimal(e, x.x, x.y);
      ans.hasObjective = true;
      Rational obj = d.negated ? -x.obj : x.obj;
      ans.objective = obj.toDouble();
      ans.exactObjective = obj.str();
      ans.xExact = x.x;
      ans.x.clear();
      ans.activity.clear();
      ans.duals.clear();
      ans.reduced.clear();
      for (auto& v : x.x) ans.x.push_back(v.toDouble());
      for (auto& v : x.activity) ans.activity.push_back(v.toDouble());
      for (auto& v : x.y) ans.duals.push_back(sign * v.toDouble());
      for (auto& v : x.d) ans.reduced.push_back(sign * v.toDouble());
      r.basis = x.basis;
    } else if (x.status == Status::Infeasible) {
      bad = checkFarkas(e, x.farkas);
      ans.farkas.clear();
      for (auto& v : x.farkas) ans.farkas.push_back(v.toDouble());
      ans.hasObjective = false;
    } else if (x.status == Status::Unbounded) {
      bad = checkRay(e, x.ray);
      ans.ray.clear();
      for (auto& v : x.ray) ans.ray.push_back(v.toDouble());
      ans.hasObjective = false;
    }
    if (!bad.empty()) throw std::logic_error("exact check failed: " + bad);
    ans.certificateExact = x.status != Status::IterLimit && x.status != Status::Failed;
    ans.info.push_back({"exactlyVerified", ans.certificateExact ? "true" : "false"});
    ans.info.push_back({"largestNumberBits", std::to_string(x.maxBits)});
  }
  if (a.has("ranging") && ans.status == "optimal") {
    Ranging q = rangeAnalysis(d, r);
    ans.costRange = q.cost;
    ans.rhsRange = q.rhs;
  }
  if (a.has("basis-out") && !r.basis.empty()) writeFile(a.get("basis-out"), writeBasis(p, r.basis));
}

MipOptions mipOptions(const Args& a) {
  MipOptions o;
  o.threads = static_cast<int>(a.number("threads", 1, 1, 4));
  o.nodeLimit = static_cast<long>(a.number("node-limit", 1e6, 0, 1e12));
  o.timeLimit = a.number("time-limit", 1e18, 0, 1e18);
  o.proof = a.has("proof");
  o.heuristics = !a.has("no-heuristics");
  o.probing = !a.has("no-probing");
  o.conflicts = !a.has("no-conflicts");
  o.symmetry = !a.has("no-symmetry");
  std::string b = a.get("branch", "reliability");
  if (b == "pseudocost") o.branch = MipOptions::Branch::PseudoCost;
  else if (b == "fractional") o.branch = MipOptions::Branch::MostFractional;
  else if (b != "reliability") throw Usage("--branch must be reliability, pseudocost or fractional");
  std::string s = a.get("select", "hybrid");
  if (s == "bound") o.select = MipOptions::Select::BestBound;
  else if (s == "depth") o.select = MipOptions::Select::DepthFirst;
  else if (s != "hybrid") throw Usage("--select must be hybrid, bound or depth");
  std::string c = a.get("cuts", "all");
  if (c != "all") {
    o.cutMask = 0;
    size_t at = 0;
    while (c != "none" && at <= c.size()) {
      size_t e = std::min(c.find(',', at), c.size());
      std::string w = c.substr(at, e - at);
      unsigned k = 0;
      while (k < kCutKinds && w != cutName(k)) ++k;
      if (k == kCutKinds) throw Usage("--cuts: unknown family '" + w + "'");
      o.cutMask |= 1U << k;
      at = e + 1;
    }
  }
  return o;
}

void solveInteger(const Model& m, const Args& a, Answer& ans) {
  ans.kind = "mip";
  MipOptions o = mipOptions(a);
  if (!m.tours.empty()) o.lazy = tourCallback(m.tours);
  MipResult r = solveMip(m.problem, o);
  using S = MipResult::Status;
  ans.status = r.status == S::Optimal ? "optimal" : r.status == S::Infeasible ? "infeasible" : r.status == S::Unbounded ? "unbounded" : "limit";
  if (r.hasSolution && r.status != S::Unbounded) {
    ans.hasObjective = true;
    ans.objective = r.obj.toDouble();
    // Without a proof, optimality holds to a tolerance; the objective of the point is exact anyway.
    ans.exactObjective = r.obj.str();
    ans.xExact = r.x;
    for (auto& v : r.x) ans.x.push_back(v.toDouble());
  }
  auto& s = r.stats;
  auto add = [&](const char* k, const std::string& v) { ans.info.push_back({k, v}); };
  if (r.status == S::Limit) add("bound", std::fabs(r.bound) >= kInf ? "null" : number(r.bound));
  add("nodes", std::to_string(s.nodes));
  add("lpIterations", std::to_string(s.lpIterations));
  add("strongBranches", std::to_string(s.strongBranches));
  std::string cuts = "{";
  for (unsigned k = 0; k < kCutKinds; ++k) cuts += (k ? ", " : "") + jsonString(cutName(k)) + ": " + std::to_string(s.cutsFound[k]);
  add("cutsFound", cuts + "}");
  add("cutsKept", std::to_string(s.cutsKept));
  add("rootBound", number(m.problem.maximize ? -s.rootBound : s.rootBound));
  add("rootBoundWithCuts", number(m.problem.maximize ? -s.rootBoundWithCuts : s.rootBoundWithCuts));
  add("conflictRows", std::to_string(s.conflictRows));
  add("propagations", std::to_string(s.propagations));
  add("boundsTightened", std::to_string(s.boundsTightened));
  add("symmetryGenerators", std::to_string(s.generators));
  add("orbitalFixings", std::to_string(s.orbitalFixings));
  add("lazyRows", std::to_string(s.lazyRows));
  add("subMips", std::to_string(s.subMips));
  if (!s.heuristicsWon.empty()) add("solutionFrom", jsonString(s.heuristicsWon));
  if (o.proof) {
    add("proofLines", std::to_string(s.proofLines));
    add("proofBytes", std::to_string(s.proofBytes));
    add("proofExactLeaves", std::to_string(s.exactFallbacks));
    if (r.status == S::Optimal || r.status == S::Infeasible) writeFile(a.get("proof"), r.proof);
  }
}

void solveQuadratic(const Problem& p, Answer& ans) {
  ans.kind = "qp";
  QpResult r = solveQp(p);
  using S = QpResult::Status;
  ans.status = r.status == S::Optimal ? "optimal" : r.status == S::Infeasible ? "infeasible" : r.status == S::Unbounded ? "unbounded"
               : r.status == S::NotConvex ? "nonconvex" : "failed";
  if (r.status == S::Optimal) {
    ans.hasObjective = true;
    ans.objective = r.exact ? r.objExact.toDouble() : r.obj;
    ans.x = r.x;
    ans.duals = r.y;
    ans.reduced = r.d;
    if (p.maximize)
      for (auto* v : {&ans.duals, &ans.reduced})
        for (double& e : *v) e = -e;
    if (r.exact) {
      ans.exactObjective = r.objExact.str();
      ans.xExact = r.xExact;
      ans.x.clear();
      for (auto& v : r.xExact) ans.x.push_back(v.toDouble());
    }
    ans.info.push_back({"exactlyVerified", r.exact ? "true" : "false"});
    ans.info.push_back({"kktResidual", number(r.kktResidual)});
  }
  ans.farkas = r.farkas;
  ans.ray = r.ray;
  ans.info.push_back({"iterations", std::to_string(r.iterations)});
}

int finish(const Problem& p, const Answer& ans, const Args& a, double elapsed) {
  if (a.has("sol") && !ans.x.empty()) writeFile(a.get("sol"), answerText(p, ans));
  if (a.has("json")) {
    std::string j = answerJson(p, ans);
    if (a.get("json") == "-") std::cout << j;
    else writeFile(a.get("json"), j);
  }
  if (a.get("json") != "-") {
    std::cout << ans.status;
    if (ans.hasObjective) std::cout << "  objective " << number(ans.objective);
    if (!ans.exactObjective.empty() && ans.exactObjective.size() < 120 && ans.exactObjective.find('/') != std::string::npos)
      std::cout << "  exactly " << ans.exactObjective;
    std::cout << "\n";
    if (!a.has("quiet")) {
      std::cout << p.cols.size() << " variables, " << p.rows.size() << " rows, " << p.nonzeros() << " nonzeros\n";
      for (auto& [k, v] : ans.info) std::cout << "  " << k << ": " << v << "\n";
      char buf[40];
      std::snprintf(buf, sizeof buf, "%.3f", elapsed);
      std::cout << "  seconds: " << buf << "\n";
      size_t shown = 0, nonzero = 0;
      for (size_t j = 0; j < ans.x.size(); ++j) {
        if (std::fabs(ans.x[j]) < 1e-12) continue;
        if (++nonzero > 60) continue;
        ++shown;
        std::cout << "  " << p.cols[j].name << " = "
                  << (!ans.xExact.empty() && ans.xExact[j].bits() < 80 ? ans.xExact[j].str() : number(ans.x[j])) << "\n";
      }
      if (nonzero > shown) std::cout << "  ... and " << nonzero - shown << " more nonzero variables\n";
    }
  }
  return ans.status == "limit" || ans.status == "failed" || ans.status == "cutoff" ? 2 : 0;
}

int commandSolve(const Args& a) {
  mipOptions(a);  // bad values are reported whatever the kind of problem
  Model m = load(a.file, a.has("fixed-mps"));
  if (a.has("relax"))
    for (auto& c : m.problem.cols) c.integer = false;
  if (a.has("proof") && (!m.problem.quad.empty())) throw Usage("--proof is for linear integer problems");
  double t0 = seconds();
  Answer ans;
  if (!m.generators.empty()) {
    ColumnGenerationResult g = generateColumns(m);
    if (!g.converged) throw std::runtime_error("column generation did not converge");
    Model rm;
    rm.problem = g.master;
    if (a.has("relax"))
      for (auto& c : rm.problem.cols) c.integer = false;
    bool ints = !g.infeasible && rm.problem.hasIntegers();
    bool complete = false;
    if (ints) {
      solveInteger(rm, a, ans);
      // The columns at hand are complete for the LP only. When its bound does not settle the
      // matter, every column that a better solution could use is added.
      if (ans.status == "optimal") {
        Rational obj = Rational::parse(ans.exactObjective);
        bool unit = true;
        for (auto& c : rm.problem.cols) unit = unit && c.integer && c.cost.isInteger();
        Rational diff = (obj - g.lpBound).abs() - Rational(unit ? 1 : 0);
        if (diff.sign() < 0 || obj == g.lpBound) {
          complete = true;
        } else if (enumerateColumns(m, g, diff)) {
          rm.problem = g.master;
          ans = Answer{};
          solveInteger(rm, a, ans);
          complete = ans.status == "optimal";
        }
        if (!complete) ans.status = "limit";
      }
    } else {
      solveLinear(rm.problem, a, ans);
    }
    ans.info.push_back({"generatedColumns", std::to_string(g.columns)});
    ans.info.push_back({"pricingRounds", std::to_string(g.rounds)});
    if (!g.infeasible) ans.info.push_back({"columnLpBound", jsonString(g.lpBound.str())});
    if (ints) ans.info.push_back({"columnSetComplete", complete ? "true" : "false"});
    return finish(rm.problem, ans, a, seconds() - t0);
  }
  if (!m.problem.quad.empty()) {
    if (m.problem.hasIntegers()) throw std::runtime_error(a.file + ": quadratic objectives with integer variables are not supported");
    solveQuadratic(m.problem, ans);
  } else if (m.problem.hasIntegers() || !m.tours.empty()) {
    solveInteger(m, a, ans);
  } else {
    if (a.has("proof")) throw Usage("--proof needs integer variables; use --exact for an LP");
    solveLinear(m.problem, a, ans);
  }
  return finish(m.problem, ans, a, seconds() - t0);
}

int commandIis(const Args& a) {
  Model m = load(a.file, a.has("fixed-mps"));
  Iis r = findIis(m.problem);
  if (!r.found) {
    std::cout << "the linear relaxation is feasible\n";
    return 2;
  }
  if (a.has("json")) {
    std::string o = "{\n  \"members\": [";
    for (size_t k = 0; k < r.members.size(); ++k) o += (k ? ", " : "") + jsonString(memberText(m.problem, r.members[k]));
    o += "]\n}\n";
    if (a.get("json") == "-") std::cout << o;
    else writeFile(a.get("json"), o);
    return 0;
  }
  std::cout << "irreducible infeasible subsystem with " << r.members.size() << " members\n";
  for (auto& k : r.members) std::cout << "  " << memberText(m.problem, k) << "\n";
  return 0;
}

int commandFlow(const Args& a) {
  FlowNetwork g;
  try {
    g = readDimacs(readFile(a.file));
  } catch (const ParseError& e) {
    throw std::runtime_error(a.file + ":" + e.what());
  }
  double t0 = seconds();
  FlowResult r = solveFlow(g);
  double t = seconds() - t0;
  std::string bad = checkFlow(g, r);
  if (!bad.empty()) throw std::logic_error("flow check failed: " + bad);
  const char* s = r.status == FlowResult::Status::Optimal ? "optimal" : r.status == FlowResult::Status::Infeasible ? "infeasible" : "unbounded";
  if (a.has("json")) {
    std::string o = std::string("{\n  \"status\": \"") + s + "\",\n  \"kind\": \"flow\"";
    if (r.status == FlowResult::Status::Optimal) {
      o += ",\n  \"objective\": " + int128Text(r.cost) + ",\n  \"flow\": [";
      for (size_t e = 0; e < r.flow.size(); ++e) o += (e ? ", " : "") + std::to_string(r.flow[e]);
      o += "]";
    }
    o += ",\n  \"pivots\": " + std::to_string(r.pivots) + "\n}\n";
    if (a.get("json") == "-") std::cout << o;
    else writeFile(a.get("json"), o);
    if (a.get("json") == "-") return 0;
  }
  std::cout << s;
  if (r.status == FlowResult::Status::Optimal) std::cout << "  objective " << int128Text(r.cost);
  std::cout << "\n";
  if (!a.has("quiet")) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.3f", t);
    std::cout << g.supply.size() << " nodes, " << g.arcs.size() << " arcs\n  pivots: " << r.pivots << "\n  seconds: " << buf << "\n";
  }
  return 0;
}

int commandConvert(const Args& a) {
  Problem p;
  if (ends(a.file, ".min")) p = flowAsProblem(readDimacs(readFile(a.file)));
  else p = load(a.file, a.has("fixed-mps")).problem;
  if (ends(a.out, ".mps")) writeFile(a.out, writeMps(p));
  else if (ends(a.out, ".lp")) writeFile(a.out, writeLp(p));
  else throw Usage("the output name must end in .mps or .lp");
  return 0;
}

}  // namespace
}  // namespace fg

int main(int argc, char** argv) {
  using namespace fg;
  if (argc > 1 && (std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0)) {
    std::cout << kUsage;
    return 0;
  }
  try {
    Args a = parseArgs(argc, argv);
    if (a.command == "solve") return commandSolve(a);
    if (a.command == "iis") return commandIis(a);
    if (a.command == "flow") return commandFlow(a);
    return commandConvert(a);
  } catch (const Usage& e) {
    std::cerr << "facetgrind: " << e.what() << "\n";
    if (argc < 2) std::cerr << kUsage;
    return 1;
  } catch (const std::exception& e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
