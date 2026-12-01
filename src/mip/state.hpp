// Data shared by the parts of branch and cut.
#pragma once
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "mip/mip.hpp"
#include "mip/proof.hpp"

namespace fg {

// A globally valid row: model row, cut, lazy row, or conflict row (propagation only).
struct GlobalRow {
  Row exact;
  std::vector<std::pair<int, double>> terms;
  double lo = -kInf, hi = kInf;
  int idLo = -1, idHi = -1;  // proof items
  int lpIndex = -1;          // position in the LP, -1 when only used for propagation
  bool cut = false;
  bool lazy = false;
  int age = 0;
};

struct BoundChange {
  int col;
  bool upper;
  double value;
  int row = -1;       // reason row, -1 for a branching decision
  bool rowHi = false; // which side of the reason row
};

struct Node {
  int tree = 0;  // index in the search tree
  int depth = 0;
  double bound = -kInf;
  std::vector<BoundChange> branches;  // decisions from the root
  std::shared_ptr<const Basis> basis;
  int lastCol = -1;                   // for pseudo-costs
  bool lastUp = false;
  double lastFrac = 0;
};

// Record of the whole tree, for the proof.
struct TreeNode {
  int parent = -1;
  int col = -1;             // branching variable; -1 in leaves
  double split = 0;         // children: x <= split, x >= split + 1
  int down = -1, up = -1;
  std::vector<double> y;    // leaf certificate by global row
  bool infeasible = false;
  bool byPropagation = false;
  std::vector<BoundChange> local;  // propagated bounds in force at the leaf
  int conflictRow = -1;            // row found violated during propagation
  bool conflictHi = false;
  std::shared_ptr<const Basis> basis;
};

struct Pseudo {
  double sum[2] = {0, 0};
  int count[2] = {0, 0};
};

struct Edge {
  int a, b;  // literals: 2*col (x = 1) or 2*col + 1 (x = 0); both cannot hold
};

class Mip {
 public:
  Mip(const Problem& p, const MipOptions& o);
  MipResult run();

 private:
  friend struct NodeWorker;
  // ---- rows and LP
  int addRow(const Row& r, int idLo, int idHi, bool cut, bool lazy);
  void rebuildLp();
  std::vector<double> rowDuals(const std::vector<double>& lpY) const;  // by global row
  bool integral(const std::vector<double>& x, double tol = 1e-6) const;
  double cutoff() const;  // LP bounds above this can be pruned

  // ---- root (propagate.cpp)
  bool rootPropagate();     // false: infeasible, absurd_ is set
  bool probe();
  // Proof item for the bound that one side of a row implies for a column (col = -1: for the
  // contradiction it implies), given bound items of the other columns. -1 when not derivable.
  int itemBound(int row, bool hi, int col, const std::vector<int>& lo, const std::vector<int>& hiIds);
  bool replay(const std::vector<BoundChange>& changes, std::vector<int>& lo, std::vector<int>& hi);
  bool applyGlobal(int col, bool upper, int id);  // false when the bounds now cross
  // Domain propagation in floating point over the global rows; integer columns only.
  bool propagate(std::vector<double>& lo, std::vector<double>& hi, std::vector<int> seeds,
                 std::vector<BoundChange>& changes, int& badRow, bool& badHi) const;

  // ---- cuts
  struct CutCand {
    int id;       // proof item, sense Ge
    double score;
    unsigned kind;
  };
  struct SlackRow {
    int row;
    Rational mult;
    bool hi;
  };
  int mirCut(const std::vector<SlackRow>& agg, const std::vector<double>& x, const Rational& scale,
             const std::vector<char>* atUpper);
  int tidy(int id, const std::vector<double>& x);
  void separate(Simplex& sx, const std::vector<double>& x, std::vector<CutCand>& out);
  void separateGomory(Simplex& sx, const std::vector<double>& x, std::vector<CutCand>& out);
  void separateMir(const std::vector<double>& x, std::vector<CutCand>& out, bool flow);
  void separateCover(const std::vector<double>& x, std::vector<CutCand>& out);
  void separateClique(const std::vector<double>& x, std::vector<CutCand>& out);
  void separateZeroHalf(const std::vector<double>& x, std::vector<CutCand>& out);
  double violation(int id, const std::vector<double>& x, double* norm = nullptr) const;
  void offer(int id, const std::vector<double>& x, unsigned kind, std::vector<CutCand>& out);
  // Rounds the knapsack behind one side of a row to sum c_k y_k <= r over literals; assumed is a
  // literal set to 1 by the given assumption item, or -1.
  int knapsackItem(int row, bool hi, const std::vector<std::pair<int, Rational>>& lits, const Rational& lambda,
                   int assumed, int assumedItem);
  int edgeItem(int a, int b, int edge);
  struct Knapsack {
    std::vector<std::pair<int, Rational>> gains;  // literal, positive weight
    Rational room;
  };
  bool knapsack(int row, bool hi, Knapsack& k) const;
  void buildEdges();
  bool cutLoop(Simplex& sx, std::vector<double>& x);

  // ---- incumbents
  bool tryPoint(const std::vector<double>& x, const char* who);
  bool tryExact(const std::vector<Rational>& x, const char* who);
  std::vector<Row> askLazy(const std::vector<double>& x, bool integral);
  bool addLazy(const std::vector<Row>& rows);
  void rootHeuristics(Simplex& sx, const std::vector<double>& x);
  void dive(const Simplex& root, int rule, const char* who);
  void feasibilityPump(const Simplex& root, const std::vector<double>& x);
  void subMip(const std::vector<double>& x, bool localBranching);

  // ---- symmetry
  void findSymmetry();

  // ---- search
  void search();
  void finishTree();
  bool addConflict(const std::vector<double>& y);

  // ---- proof
  int certify(const Rational* target);
  int certifyNode(int t, std::vector<int>& lo, std::vector<int>& hi, const Rational* target, int depthLeft);
  int leafItem(const TreeNode& t, std::vector<int> lo, std::vector<int> hi, const Rational* target);
  int exactLeaf(const TreeNode& t, std::vector<int>& lo, std::vector<int>& hi, const Rational* target, int depthLeft);
  int dualItem(const std::vector<Rational>& y, const std::vector<int>& lo, const std::vector<int>& hi, bool withCost);

  const Problem& p_;
  MipOptions o_;
  MipStats st_;
  int n_;
  std::vector<double> cost_, lo_, hi_;
  std::vector<char> isInt_;
  double offset_ = 0;
  Rational objGrid_;  // objective values of feasible points are multiples of this (zero: unknown)
  ProofLog log_;
  std::vector<GlobalRow> rows_;
  std::vector<std::vector<std::pair<int, double>>> colRows_;  // global rows by column
  LpData lp_;
  std::vector<int> lpRows_;  // LP row -> global row
  std::vector<TreeNode> tree_;
  std::vector<Pseudo> pseudo_;
  std::vector<Edge> edges_;
  std::vector<int> edgeRow_;
  std::vector<char> edgeHi_;
  std::vector<std::vector<std::pair<int, int>>> adj_;  // literal -> (literal, edge)
  std::vector<std::vector<int>> generators_;  // permutations of the columns
  bool hasInc_ = false;
  std::vector<Rational> inc_;
  std::vector<double> incD_;
  Rational incObj_;  // minimisation form, with offset
  double incVal_ = kInf;
  int absurd_ = -1;
  bool improvedDuringProof_ = false;
  std::vector<Row> lazyRows_;
  size_t conflictCount_ = 0;
  double startTime_ = 0;
  double openBound_ = kInf;  // smallest bound among open nodes when a limit stops the search

 public:
  double seconds() const;
};

}  // namespace fg
