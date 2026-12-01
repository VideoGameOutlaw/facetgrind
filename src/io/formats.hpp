// Readers and writers for the standard file formats.
#pragma once
#include <stdexcept>
#include <string>
#include <string_view>

#include "exact/exact_lp.hpp"
#include "lp/simplex.hpp"
#include "model/problem.hpp"

namespace fg {

// what() reads "line:column: message"; callers prefix the file name.
struct ParseError : std::runtime_error {
  int line, column;
  ParseError(int l, int c, const std::string& msg)
      : std::runtime_error(std::to_string(l) + ":" + std::to_string(c) + ": " + msg), line(l), column(c) {}
};

enum class MpsFlavour { Free, Fixed };
Problem readMps(std::string_view text, MpsFlavour flavour);
std::string writeMps(const Problem& p);
Problem readLp(std::string_view text);
std::string writeLp(const Problem& p);

Basis readBasis(std::string_view text, const Problem& p);
std::string writeBasis(const Problem& p, const Basis& b);

// Copy whose names fit a file format: characters the format cannot hold are replaced, and clashes
// are numbered. LP names also cannot look like numbers or keywords.
Problem withSafeNames(const Problem& p, bool lpFormat);

std::string jsonString(std::string_view s);
std::string number(double v);  // shortest text that reads back to the same double
std::string readFile(const std::string& path);
void writeFile(const std::string& path, const std::string& text);

}  // namespace fg
