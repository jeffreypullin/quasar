/*
  Copyright (C) 2024-26 Jeffrey Pullin

  This program is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2 or 3 of the License
  (at your option).

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is available at
   http://www.r-project.org/Licenses/
*/

#ifndef UTILS_HPP
#define UTILS_HPP

#include <vector>
#include <string>

std::vector<std::string> string_split(std::string const& s, const char* delims);
std::string trim_string(const std::string& s);
std::vector<std::string> parse_comma_separated_names(const std::string& s);
void remove_carriage_return(std::string& str);
std::vector<std::string> intersection(std::vector<std::vector<std::string>> &vecs);
std::string format_with_commas(size_t number);

// Walk delimited fields in-place without allocating per-token strings.
bool next_field(const char*& p, const char* end, const char* delims,
                const char*& field_begin, const char*& field_end);
double parse_double_field(const char* begin, const char* end);

// Single-delimiter overload for hot paths (TSV/CSV count matrices).
inline bool next_field(const char*& p, const char* end, char delim,
                       const char*& field_begin, const char*& field_end) {
  if (p >= end) {
    return false;
  }
  field_begin = p;
  while (p < end && *p != delim) {
    ++p;
  }
  field_end = p;
  if (p < end) {
    ++p;
  }
  return true;
}

// Fast path for single-cell count matrices: integer digit loop, else strtod.
inline double parse_count_field(const char* begin, const char* end) {
  if (begin == end || *begin < '0' || *begin > '9') {
    return parse_double_field(begin, end);
  }
  const char* p = begin;
  double value = 0.0;
  while (p < end && *p >= '0' && *p <= '9') {
    value = value * 10.0 + (*p - '0');
    ++p;
  }
  if (p == end) {
    return value;
  }
  return parse_double_field(begin, end);
}

// Scan and convert one count field. Fast-path single digits and digit+".0";
// otherwise leave the cursor at the token start and use the general scanners.
inline bool next_count(const char*& p, const char* end, char delim, double& value) {
  if (p >= end) {
    return false;
  }
  const char* start = p;
  if (*p >= '0' && *p <= '9') {
    const char digit = *p;
    const char* q = p + 1;
    if (q == end || *q == delim) {
      value = static_cast<double>(digit - '0');
      p = q;
      if (p < end) {
        ++p;
      }
      return true;
    }
    if (end - start >= 3 && q[0] == '.' && q[1] == '0') {
      const char* r = q + 2;
      if (r == end || *r == delim) {
        value = static_cast<double>(digit - '0');
        p = r;
        if (p < end) {
          ++p;
        }
        return true;
      }
    }
  }

  p = start;
  const char* field_begin = nullptr;
  const char* field_end = nullptr;
  if (!next_field(p, end, delim, field_begin, field_end)) {
    return false;
  }
  value = parse_count_field(field_begin, field_end);
  return true;
}

#endif
