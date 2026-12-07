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

#endif
