#pragma once

#include <utility>
#include <vector>

// Half-open range [first, last) of the indices of the variants on chromosome
// `chr` with lo <= pos <= hi. Variants must be sorted by position within each
// chromosome, and each chromosome's variants must be contiguous (as in a
// sorted .bim file). Returns {0, 0} when no variant qualifies.
inline std::pair<int, int> find_cis_window(
    const std::vector<int>& g_chr,
    const std::vector<int>& g_pos,
    int chr,
    long lo,
    long hi
) {
    const int n = static_cast<int>(g_chr.size());
    int first = -1;
    int last = -1;
    bool seen_chr = false;
    for (int j = 0; j < n; ++j) {
        if (g_chr[j] != chr) {
            if (seen_chr) {
                break; // past the end of this chromosome's variants
            }
            continue;
        }
        seen_chr = true;
        if (g_pos[j] > hi) {
            break;
        }
        if (g_pos[j] >= lo) {
            if (first < 0) {
                first = j;
            }
            last = j + 1;
        }
    }
    if (first < 0) {
        return {0, 0};
    }
    return {first, last};
}
