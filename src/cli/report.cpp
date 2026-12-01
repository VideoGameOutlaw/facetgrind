#include "cli/report.hpp"

#include <cmath>

#include "io/formats.hpp"

namespace fg {

namespace {
std::string jsonNumber(double v) { return std::isfinite(v) && std::fabs(v) < kInf ? number(v) : "null"; }
}  // namespace

std::string answerJson(const Problem& p, const Answer& a) {
  std::string o = "{\n  \"status\": " + jsonString(a.status) + ",\n  \"kind\": " + jsonString(a.kind);
  if (a.hasObjective) o += ",\n  \"objective\": " + jsonNumber(a.objective);
  if (!a.exactObjective.empty()) o += ",\n  \"exactObjective\": " + jsonString(a.exactObjective);
  auto table = [&](const char* key, auto count, auto name, auto value) {
    o += std::string(",\n  \"") + key + "\": {";
    for (size_t i = 0; i < count; ++i) o += (i ? ", " : "") + jsonString(name(i)) + ": " + value(i);
    o += "}";
  };
  auto col = [&](size_t j) { return p.cols[j].name; };
  auto row = [&](size_t i) { return p.rows[i].name; };
  if (!a.x.empty()) table("variables", a.x.size(), col, [&](size_t j) { return jsonNumber(a.x[j]); });
  if (!a.xExact.empty()) table("exactVariables", a.xExact.size(), col, [&](size_t j) { return jsonString(a.xExact[j].str()); });
  if (!a.activity.empty()) table("activities", a.activity.size(), row, [&](size_t i) { return jsonNumber(a.activity[i]); });
  if (!a.duals.empty()) table("duals", a.duals.size(), row, [&](size_t i) { return jsonNumber(a.duals[i]); });
  if (!a.reduced.empty()) table("reducedCosts", a.reduced.size(), col, [&](size_t j) { return jsonNumber(a.reduced[j]); });
  if (!a.farkas.empty()) table("farkas", a.farkas.size(), row, [&](size_t i) { return jsonNumber(a.farkas[i]); });
  if (!a.ray.empty()) table("ray", a.ray.size(), col, [&](size_t j) { return jsonNumber(a.ray[j]); });
  auto range = [](const Range& r) { return "[" + jsonNumber(r.lo) + ", " + jsonNumber(r.hi) + "]"; };
  if (!a.costRange.empty()) table("costRanges", a.costRange.size(), col, [&](size_t j) { return range(a.costRange[j]); });
  if (!a.rhsRange.empty()) table("rhsRanges", a.rhsRange.size(), row, [&](size_t i) { return range(a.rhsRange[i]); });
  for (auto& [k, v] : a.info) o += ",\n  " + jsonString(k) + ": " + v;
  return o + "\n}\n";
}

std::string answerText(const Problem& p, const Answer& a) {
  std::string o = "# problem " + p.name + "\n# status " + a.status + "\n";
  if (a.hasObjective) o += "# objective " + number(a.objective) + "\n";
  if (!a.exactObjective.empty()) o += "# exact " + a.exactObjective + "\n";
  for (size_t j = 0; j < a.x.size(); ++j)
    o += p.cols[j].name + " " + (a.xExact.empty() ? number(a.x[j]) : a.xExact[j].str()) + "\n";
  return o;
}

std::string memberText(const Problem& p, const IisMember& m) {
  switch (m.kind) {
    case IisMember::RowLo: return "row " + p.rows[m.index].name + " >= " + p.rows[m.index].lo->str();
    case IisMember::RowHi: return "row " + p.rows[m.index].name + " <= " + p.rows[m.index].hi->str();
    case IisMember::ColLo: return "bound " + p.cols[m.index].name + " >= " + p.cols[m.index].lo->str();
    case IisMember::ColHi: return "bound " + p.cols[m.index].name + " <= " + p.cols[m.index].hi->str();
  }
  return {};
}

}  // namespace fg
