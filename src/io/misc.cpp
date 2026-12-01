#include <cctype>
#include <cstdlib>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <unordered_map>

#include "io/formats.hpp"

namespace fg {

std::string number(double v) {
  if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
  if (v == 0) return "0";
  // Floating point std::to_chars needs macOS 13.3; printf with growing precision is portable.
  char buf[40];
  if (v == std::floor(v) && std::fabs(v) < 1e15) {
    std::snprintf(buf, sizeof buf, "%.0f", v);
    return buf;
  }
  for (int p = 1; p <= 17; ++p) {
    std::snprintf(buf, sizeof buf, "%.*g", p, v);
    if (std::strtod(buf, nullptr) == v) break;
  }
  return buf;
}

std::string jsonString(std::string_view s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\') {
      o += '\\';
      o += c;
    } else if (static_cast<unsigned char>(c) < 0x20) {
      char buf[8];
      std::snprintf(buf, sizeof buf, "\\u%04x", c);
      o += buf;
    } else {
      o += c;
    }
  }
  return o + "\"";
}

std::string readFile(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::ostringstream s;
  s << in.rdbuf();
  return s.str();
}

void writeFile(const std::string& path, const std::string& text) {
  std::ofstream out(path, std::ios::binary);
  if (!out || !(out << text)) throw std::runtime_error("cannot write " + path);
}

Problem withSafeNames(const Problem& p, bool lp) {
  Problem q = p;
  std::unordered_map<std::string, int> seen;
  auto clean = [&](std::string n, const char* fallback) {
    for (char& c : n) {
      auto u = static_cast<unsigned char>(c);
      if (u <= ' ' || u >= 127) c = '_';
      if (!lp) continue;
      if (c == '[') c = '(';
      else if (c == ']') c = ')';
      else if (!std::isalnum(u) && std::string_view("!\"#$%&(),;?@_'`{}~.").find(c) == std::string_view::npos) c = '_';
    }
    std::string low;
    for (char c : n) low += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    static constexpr std::string_view words[] = {"st", "s.t.", "st.", "subject", "such", "bounds", "bound", "generals", "general", "gen",
                                                 "integers", "integer", "int", "binaries", "binary", "bin", "end", "free", "inf", "infinity"};
    bool bad = n.empty() || (lp && (std::isdigit(static_cast<unsigned char>(n[0])) || n[0] == '.'));
    if (lp)
      for (auto w : words) bad = bad || w == low;
    if (!lp && (n[0] == '*' || n == "'MARKER'")) bad = true;
    if (bad) n = fallback + n;
    while (seen[n]++) n += "_" + std::to_string(seen[n]);
    return n;
  };
  q.objName = clean(q.objName, "o_");
  q.name = clean(q.name, "p_");
  for (auto& r : q.rows) r.name = clean(r.name, "r_");
  seen.clear();
  for (auto& c : q.cols) c.name = clean(c.name, "x_");
  return q;
}

// MPS basis format: XU/XL pair a basic column with a nonbasic row; UL/LL set nonbasic columns.
std::string writeBasis(const Problem& p, const Basis& b) {
  size_t n = p.cols.size(), m = p.rows.size();
  std::string o = "NAME " + p.name + "\n";
  size_t r = 0;
  for (size_t j = 0; j < n; ++j) {
    At a = b.at[j];
    if (a == At::Basic) {
      while (r < m && b.at[n + r] == At::Basic) ++r;
      if (r < m) {
        o += std::string(b.at[n + r] == At::Upper ? " XU " : " XL ") + p.cols[j].name + " " + p.rows[r].name + "\n";
        ++r;
      }
    } else if (a == At::Upper) {
      o += " UL " + p.cols[j].name + "\n";
    }
  }
  return o + "ENDATA\n";
}

Basis readBasis(std::string_view text, const Problem& p) {
  size_t n = p.cols.size(), m = p.rows.size();
  std::unordered_map<std::string, size_t> names;
  for (size_t j = 0; j < n; ++j) names[p.cols[j].name] = j;
  std::unordered_map<std::string, size_t> rows;
  for (size_t i = 0; i < m; ++i) rows[p.rows[i].name] = i;
  Basis b;
  b.at.assign(n, At::Lower);
  b.at.insert(b.at.end(), m, At::Basic);
  std::istringstream in{std::string(text)};
  std::string line;
  int no = 0;
  bool ended = false;
  while (!ended && std::getline(in, line)) {
    ++no;
    std::istringstream ls(line);
    std::string k, c, r;
    if (!(ls >> k) || k[0] == '*' || k == "NAME") continue;
    if (k == "ENDATA") {
      ended = true;
      continue;
    }
    if (k != "XU" && k != "XL" && k != "UL" && k != "LL") throw ParseError(no, 1, "unknown basis status '" + k + "'");
    if (!(ls >> c) || !names.count(c)) throw ParseError(no, 1, "unknown column '" + c + "'");
    size_t j = names[c];
    if (k[0] == 'X') {
      if (!(ls >> r) || !rows.count(r)) throw ParseError(no, 1, "unknown row '" + r + "'");
      b.at[j] = At::Basic;
      b.at[n + rows[r]] = k == "XU" ? At::Upper : At::Lower;
    } else {
      b.at[j] = k == "UL" ? At::Upper : At::Lower;
    }
  }
  if (!ended) throw ParseError(no, 1, "missing ENDATA");
  return b;
}

}  // namespace fg
