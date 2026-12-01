#include <algorithm>
#include <cctype>
#include <unordered_map>
#include <unordered_set>

#include "io/formats.hpp"

namespace fg {

namespace {

struct Field {
  std::string_view text;
  int column;
};

std::vector<Field> splitFree(std::string_view line) {
  std::vector<Field> f;
  size_t i = 0;
  while (i < line.size()) {
    while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
    size_t s = i;
    while (i < line.size() && !std::isspace(static_cast<unsigned char>(line[i]))) ++i;
    if (i > s) f.push_back({line.substr(s, i - s), static_cast<int>(s) + 1});
  }
  return f;
}

// Fields start at columns 2, 5, 15, 25, 40 and 50.
std::vector<Field> splitFixed(std::string_view line) {
  static constexpr int starts[] = {1, 4, 14, 24, 39, 49}, ends[] = {3, 12, 22, 36, 47, 61};
  std::vector<Field> f;
  for (int k = 0; k < 6; ++k) {
    size_t s = static_cast<size_t>(starts[k]), e = std::min(line.size(), static_cast<size_t>(ends[k]));
    if (s >= line.size()) break;
    std::string_view t = line.substr(s, e > s ? e - s : 0);
    size_t lead = 0;
    while (lead < t.size() && t[lead] == ' ') ++lead;
    t.remove_prefix(lead);
    while (!t.empty() && std::isspace(static_cast<unsigned char>(t.back()))) t.remove_suffix(1);
    f.push_back({t, static_cast<int>(s + lead) + 1});
  }
  while (!f.empty() && f.back().text.empty()) f.pop_back();
  return f;
}

std::string upper(std::string_view s) {
  std::string r(s);
  for (char& c : r) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return r;
}

class MpsReader {
 public:
  explicit MpsReader(MpsFlavour f) : fixed_(f == MpsFlavour::Fixed) {}

  Problem read(std::string_view text) {
    size_t at = 0;
    bool ended = false;
    if (text.empty()) fail(1, "the file is empty");
    while (at < text.size() && !ended) {
      size_t nl = text.find('\n', at);
      if (nl == std::string_view::npos) nl = text.size();
      std::string_view line = text.substr(at, nl - at);
      at = nl + 1;
      ++line_;
      if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
      if (line.empty() || line[0] == '*' || splitFree(line).empty()) continue;
      if (line[0] != ' ' && line[0] != '\t') ended = header(line);
      else data(line);
    }
    if (!ended) fail(1, "missing ENDATA");
    if (objName_.empty()) fail(1, "no objective row (type N) in ROWS");
    return finish();
  }

 private:
  [[noreturn]] void fail(int col, const std::string& msg) { throw ParseError(std::max(line_, 1), col, msg); }

  bool header(std::string_view line) {
    auto f = splitFree(line);
    std::string h = upper(f[0].text);
    if (h == "NAME") {
      if (f.size() > 1) p_.name = std::string(f[1].text);
      return false;
    }
    if (h == "ENDATA") return true;
    if (h == "OBJSENSE" || h == "OBJSENSEMAX") {
      section_ = "OBJSENSE";
      if (f.size() > 1) sense(f[1]);
      return false;
    }
    for (const char* s : {"ROWS", "COLUMNS", "RHS", "RANGES", "BOUNDS", "QUADOBJ", "QMATRIX", "OBJNAME", "OBJECT"})
      if (h == s) {
        section_ = h;
        return false;
      }
    fail(f[0].column, "unknown section '" + std::string(f[0].text) + "'");
  }

  void sense(const Field& f) {
    std::string s = upper(f.text);
    if (s == "MAX" || s == "MAXIMIZE" || s == "MAXIMISE") p_.maximize = true;
    else if (s == "MIN" || s == "MINIMIZE" || s == "MINIMISE") p_.maximize = false;
    else fail(f.column, "objective sense must be MIN or MAX, found '" + std::string(f.text) + "'");
  }

  Rational num(const Field& f) {
    try {
      return Rational::parse(f.text);
    } catch (const std::invalid_argument&) {
      fail(f.column, "'" + std::string(f.text) + "' is not a number");
    }
  }

  int colIndex(const Field& f) {
    auto it = colOf_.find(std::string(f.text));
    if (it == colOf_.end()) fail(f.column, "unknown column '" + std::string(f.text) + "'");
    return it->second;
  }

  void data(std::string_view line) {
    // Fixed format keeps field numbers; free format is shifted so that names line up.
    std::vector<Field> f;
    if (fixed_ && section_ != "OBJSENSE") {
      f = splitFixed(line);
    } else {
      f = splitFree(line);
      if (section_ != "ROWS" && section_ != "BOUNDS" && section_ != "OBJSENSE") f.insert(f.begin(), Field{"", 1});
    }
    if (section_ == "OBJSENSE") sense(f[0]);
    else if (section_ == "ROWS") rowLine(f);
    else if (section_ == "COLUMNS") columnLine(f);
    else if (section_ == "RHS" || section_ == "RANGES") rhsLine(f);
    else if (section_ == "BOUNDS") boundLine(f);
    else if (section_ == "QUADOBJ" || section_ == "QMATRIX") quadLine(f);
    else if (section_.empty()) fail(1, "data before the first section");
  }

  void rowLine(const std::vector<Field>& f) {
    if (f.size() < 2 || f[0].text.empty()) fail(1, "ROWS line needs a type and a name");
    char t = static_cast<char>(std::toupper(static_cast<unsigned char>(f[0].text[0])));
    std::string name(f[1].text);
    if (f[0].text.size() != 1 || (t != 'N' && t != 'E' && t != 'L' && t != 'G'))
      fail(f[0].column, "row type must be N, E, L or G, found '" + std::string(f[0].text) + "'");
    if (rowOf_.count(name) || name == objName_ || ignored_.count(name)) fail(f[1].column, "duplicate row '" + name + "'");
    if (t == 'N') {
      if (objName_.empty()) objName_ = name;
      else ignored_.insert(name);
      return;
    }
    rowOf_[name] = static_cast<int>(p_.rows.size());
    Row r;
    r.name = name;
    if (t == 'E') r.lo = r.hi = Rational();
    if (t == 'L') r.hi = Rational();
    if (t == 'G') r.lo = Rational();
    p_.rows.push_back(std::move(r));
    type_.push_back(t);
  }

  void columnLine(const std::vector<Field>& f) {
    if (f.size() >= 3 && f[2].text == "'MARKER'") {
      std::string_view what = f.size() > 3 && !f[3].text.empty() ? f[3].text : f.size() > 4 ? f[4].text : "";
      if (f.size() > 5 && what.empty()) what = f[5].text;
      if (what == "'INTORG'") integer_ = true;
      else if (what == "'INTEND'") integer_ = false;
      else fail(f[2].column, "marker must be 'INTORG' or 'INTEND'");
      return;
    }
    if (f.size() < 4) fail(f.size() > 1 ? f[1].column : 1, "COLUMNS line needs a column, a row and a value");
    std::string name(f[1].text);
    auto it = colOf_.find(name);
    int j;
    if (it == colOf_.end()) {
      j = p_.addCol(name, Rational(), Rational(0), std::nullopt, integer_);
      colOf_[name] = j;
      seen_.clear();
    } else {
      j = it->second;
      if (j + 1 != static_cast<int>(p_.cols.size())) fail(f[1].column, "column '" + name + "' is not contiguous");
    }
    for (size_t k = 2; k < f.size(); k += 2) {
      if (k + 1 >= f.size()) fail(f[k].column, "row '" + std::string(f[k].text) + "' has no value");
      std::string row(f[k].text);
      Rational v = num(f[k + 1]);
      if (!seen_.insert(row).second) fail(f[k].column, "column '" + name + "' lists row '" + row + "' twice");
      if (row == objName_) {
        p_.cols[j].cost = std::move(v);
      } else if (!ignored_.count(row)) {
        auto r = rowOf_.find(row);
        if (r == rowOf_.end()) fail(f[k].column, "unknown row '" + row + "'");
        if (!v.isZero()) p_.rows[r->second].terms.push_back({j, std::move(v)});
      }
    }
  }

  void rhsLine(const std::vector<Field>& in) {
    std::vector<Field> f = in;
    // The set name may be left out in free format.
    if (!fixed_ && (f.size() - 1) % 2 == 0) f.insert(f.begin() + 1, Field{"", 1});
    for (size_t k = 2; k < f.size(); k += 2) {
      if (k + 1 >= f.size()) fail(f[k].column, "row '" + std::string(f[k].text) + "' has no value");
      std::string row(f[k].text);
      Rational v = num(f[k + 1]);
      if (row == objName_ && section_ == "RHS") {
        p_.offset = -v;
        continue;
      }
      if (ignored_.count(row) || row == objName_) continue;
      auto it = rowOf_.find(row);
      if (it == rowOf_.end()) fail(f[k].column, "unknown row '" + row + "'");
      Row& r = p_.rows[it->second];
      char t = type_[it->second];
      if (section_ == "RHS") {
        if (r.lo) r.lo = v;
        if (r.hi) r.hi = v;
      } else if (t == 'L') {
        r.lo = *r.hi - v.abs();
      } else if (t == 'G') {
        r.hi = *r.lo + v.abs();
      } else if (v.sign() >= 0) {
        r.hi = *r.lo + v;
      } else {
        r.lo = *r.hi + v;
      }
    }
  }

  void boundLine(const std::vector<Field>& in) {
    std::vector<Field> f = in;
    if (f.empty()) return;
    std::string t = upper(f[0].text);
    bool needs = t == "LO" || t == "UP" || t == "FX" || t == "LI" || t == "UI";
    bool known = needs || t == "FR" || t == "MI" || t == "PL" || t == "BV";
    if (!known) fail(f[0].column, "unknown bound type '" + std::string(f[0].text) + "'");
    if (!fixed_ && f.size() == (needs ? 3U : 2U)) f.insert(f.begin() + 1, Field{"", 1});
    if (f.size() < (needs ? 4U : 3U)) fail(f[0].column, "bound line is too short");
    int j = colIndex(f[2]);
    Column& c = p_.cols[j];
    Rational v = needs ? num(f[3]) : Rational();
    if (t == "LO" || t == "LI") c.lo = v;
    if (t == "UP" || t == "UI") {
      if (v.sign() < 0 && c.lo && c.lo->isZero()) c.lo.reset();
      c.hi = v;
    }
    if (t == "FX") c.lo = c.hi = v;
    if (t == "FR") {
      c.lo.reset();
      c.hi.reset();
    }
    if (t == "MI") c.lo.reset();
    if (t == "PL") c.hi.reset();
    if (t == "BV") {
      c.lo = Rational(0);
      c.hi = Rational(1);
    }
    if (t == "BV" || t == "LI" || t == "UI") c.integer = true;
  }

  // Objective 1/2 x'Qx. QUADOBJ lists one triangle, QMATRIX the full symmetric matrix.
  void quadLine(const std::vector<Field>& f) {
    if (f.size() < 4) fail(1, "quadratic line needs two columns and a value");
    int i = colIndex(f[1]), j = colIndex(f[2]);
    Rational v = num(f[3]);
    Rational half = Rational::ratio(1, 2);
    if (section_ == "QUADOBJ") {
      if (i == j) v *= half;
    } else {
      v *= half;
    }
    p_.quad.push_back({std::min(i, j), std::max(i, j), v});
  }

  Problem finish() {
    p_.objName = objName_;
    for (auto& r : p_.rows) Problem::normalise(r.terms);
    return std::move(p_);
  }

  bool fixed_;
  int line_ = 0;
  Problem p_;
  std::string section_, objName_;
  std::unordered_map<std::string, int> rowOf_, colOf_;
  std::unordered_set<std::string> ignored_, seen_;
  std::vector<char> type_;
  bool integer_ = false;
};

// MPS numbers: decimals when exact, otherwise 17 digits.
std::string mpsNumber(const Rational& r) {
  if (r.isInteger()) return r.str();
  BigInt den = r.den();
  unsigned digits = 0;
  BigInt scale(1);
  while (digits < 60 && !(scale % den).isZero()) {
    scale = scale * BigInt(10);
    ++digits;
  }
  if (!(scale % den).isZero()) return number(r.toDouble());
  std::string s = (r.num().abs() * (scale / den)).str();
  if (s.size() <= digits) s.insert(0, digits + 1 - s.size(), '0');
  s.insert(s.size() - digits, ".");
  return (r.sign() < 0 ? "-" : "") + s;
}

}  // namespace

Problem readMps(std::string_view text, MpsFlavour flavour) { return MpsReader(flavour).read(text); }

std::string writeMps(const Problem& original) {
  Problem p = withSafeNames(original, false);
  std::string o = "NAME " + p.name + "\n";
  if (p.maximize) o += "OBJSENSE\n    MAX\n";
  o += "ROWS\n N " + p.objName + "\n";
  for (auto& r : p.rows) {
    const char* t = r.lo && r.hi ? (*r.lo == *r.hi ? "E" : "G") : r.lo ? "G" : r.hi ? "L" : "N";
    o += std::string(" ") + t + " " + r.name + "\n";
  }
  std::vector<std::vector<std::pair<int, const Rational*>>> cols(p.cols.size());
  for (size_t i = 0; i < p.rows.size(); ++i)
    for (auto& t : p.rows[i].terms) cols[t.col].push_back({static_cast<int>(i), &t.v});
  o += "COLUMNS\n";
  bool in = false;
  int marker = 0;
  auto mark = [&](bool on) {
    o += "    M" + std::to_string(marker++) + " 'MARKER' " + (on ? "'INTORG'" : "'INTEND'") + "\n";
    in = on;
  };
  for (size_t j = 0; j < p.cols.size(); ++j) {
    auto& c = p.cols[j];
    if (c.integer != in) mark(c.integer);
    if (!c.cost.isZero() || cols[j].empty())
      o += "    " + c.name + " " + p.objName + " " + mpsNumber(c.cost) + "\n";
    for (auto [i, v] : cols[j]) o += "    " + c.name + " " + p.rows[i].name + " " + mpsNumber(*v) + "\n";
  }
  if (in) mark(false);
  o += "RHS\n";
  if (!p.offset.isZero()) o += "    RHS " + p.objName + " " + mpsNumber(-p.offset) + "\n";
  std::string ranges;
  for (auto& r : p.rows) {
    if (!r.lo && !r.hi) continue;
    const Rational& v = r.lo ? *r.lo : *r.hi;
    if (!v.isZero()) o += "    RHS " + r.name + " " + mpsNumber(v) + "\n";
    if (r.lo && r.hi && *r.lo != *r.hi) ranges += "    RNG " + r.name + " " + mpsNumber(*r.hi - *r.lo) + "\n";
  }
  if (!ranges.empty()) o += "RANGES\n" + ranges;
  std::string b;
  for (auto& c : p.cols) {
    if (c.lo && c.hi && *c.lo == *c.hi) {
      b += " FX BND " + c.name + " " + mpsNumber(*c.lo) + "\n";
    } else if (!c.lo && !c.hi) {
      b += " FR BND " + c.name + "\n";
    } else {
      if (!c.lo) b += " MI BND " + c.name + "\n";
      else if (!c.lo->isZero()) b += " LO BND " + c.name + " " + mpsNumber(*c.lo) + "\n";
      if (c.hi) b += " UP BND " + c.name + " " + mpsNumber(*c.hi) + "\n";
    }
  }
  if (!b.empty()) o += "BOUNDS\n" + b;
  if (!p.quad.empty()) {
    o += "QUADOBJ\n";
    for (auto& q : p.quad)
      o += "    " + p.cols[q.i].name + " " + p.cols[q.j].name + " " +
           mpsNumber(q.i == q.j ? q.v * Rational(2) : q.v) + "\n";
  }
  return o + "ENDATA\n";
}

}  // namespace fg
