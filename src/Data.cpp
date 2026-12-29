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

#include "Data.hpp"
#include "Utils.hpp"
#include "QTLMappingUtils.hpp"

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <unordered_set>
#include <unordered_map>
#include <numeric>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <set>
#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

void PhenoData::read_pheno_data(const std::string& mode) {

    std::ifstream file(pheno_file);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open phenotype file " << pheno_file << std::endl;
        exit(1);
    }
    std::string line;
    std::vector<std::string> tokens;

    size_t n_info_cols = 4;
    size_t id_col = 3;

    if (std::getline(file, line)) {
        remove_carriage_return(line);
        tokens = string_split(line, ",\t ");

        const bool header_has_coords =
            tokens.size() >= 4 &&
            tokens[0] == "#chr" && tokens[1] == "start" &&
            tokens[2] == "end" && tokens[3] == "phenotype_id";
        const bool header_id_only =
            tokens.size() >= 1 && tokens[0] == "phenotype_id";

        if (mode == "gwas") {
            if (header_has_coords) {
                has_genomic_coords = true;
            } else if (header_id_only) {
                has_genomic_coords = false;
                n_info_cols = 1;
                id_col = 0;
            } else {
                std::cerr << "Error: Invalid header in phenotype file. In mode 'gwas', expected either "
                          << "'#chr', 'start', 'end', 'phenotype_id' or 'phenotype_id' as the leading column names."
                          << std::endl;
                exit(1);
            }
        } else {
            has_genomic_coords = true;
            if (!header_has_coords) {
                std::cerr << "Error: Invalid header in phenotype file. Expected '#chr', 'start', 'end' and 'phenotype_id' as the first column names." << std::endl;
                exit(1);
            }
        }

        sample_ids = std::vector<std::string>(tokens.begin() + n_info_cols, tokens.end());
        n_samples = sample_ids.size();
    }

    n_pheno = 0;
    while (std::getline(file, line)) {
        if (!line.empty()) {
          n_pheno++;
        }
    }

    file.clear();
    file.seekg(0);
    // Skip header.
    std::getline(file, line);
    
    data = Eigen::MatrixXd(n_pheno, n_samples);
    pheno_ids.reserve(n_pheno);
    if (has_genomic_coords) {
        chrom.reserve(n_pheno);
        start.reserve(n_pheno);
        end.reserve(n_pheno);
    }

    size_t row = 0;
    while (std::getline(file, line) && row < n_pheno) {
        remove_carriage_return(line);
        tokens = string_split(line, ",\t ");
        if (tokens.size() != n_samples + n_info_cols) {
            std::cerr << "Error: Inconsistent number of columns in phenotype file." << std::endl;
            exit(1);
        }
        if (has_genomic_coords) {
            try {
                chrom.push_back(std::stoi(tokens[0]));
                start.push_back(std::stoi(tokens[1]));
                end.push_back(std::stoi(tokens[2]));
            } catch (const std::exception& e) {
                std::cerr << "Error: Failed to parse coordinates at row " << row + 1 
                          << " (chrom='" << tokens[0] << "', start='" << tokens[1] 
                          << "', end='" << tokens[2] << "')" << std::endl;
                exit(1);
            }
        }
        pheno_ids.push_back(tokens[id_col]);
        for (size_t col = 0; col < n_samples; ++col) {
            data(row, col) = std::stod(tokens[col + n_info_cols]);
        }
        row++;
    }

    data.transposeInPlace();

    file.close();

    std::cout << "Read " << format_with_commas(n_pheno) << " features for " 
              << format_with_commas(n_samples) << " samples from phenotype file.";
    if (mode == "gwas") {
        std::cout << " (genomic coordinates " << (has_genomic_coords ? "present" : "not provided") << ")";
    }
    std::cout << std::endl;
}

void PhenoData::prepare_sc_pheno_data() {

    std::ifstream file(pheno_file);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open phenotype file " << pheno_file << std::endl;
        exit(1);
    }
    std::string line;
    std::vector<std::string> tokens;

    std::getline(file, line);
    remove_carriage_return(line);
    const char delim = (line.find('\t') != std::string::npos) ? '\t' : ',';
    const char delim_str[2] = {delim, '\0'};
    tokens = string_split(line, delim_str);
    if (!(tokens[0] == "sample_id" && tokens[1] == "cell_id")) {
        std::cerr << "Error: Invalid header in phenotype file. Expected 'sample_id' and 'cell_id' as the first column names." << std::endl;
        exit(1);
    }

    pheno_ids = std::vector<std::string>(tokens.begin() + 2, tokens.end());
    n_pheno = pheno_ids.size();

    sample_ids.clear();
    cell_counts.clear();
    cell_ids.clear();

    file.clear();
    file.seekg(0);
    // Skip header.
    std::getline(file, line);

    std::string prev_sample;
    bool has_prev = false;
    std::unordered_set<std::string> seen_samples;
    size_t current_count = 0;
    n_cells = 0;

    while (std::getline(file, line)) {
        remove_carriage_return(line);
        if (line.empty()) {
            continue;
        }

        const char* p = line.data();
        const char* end = line.data() + line.size();
        const char* field_begin = nullptr;
        const char* field_end = nullptr;

        if (!next_field(p, end, delim, field_begin, field_end)) {
            std::cerr << "Error: Missing sample_id at line " << n_cells + 2
                      << " in phenotype file." << std::endl;
            exit(1);
        }
        std::string sample_id(field_begin, field_end);

        if (!next_field(p, end, delim, field_begin, field_end)) {
            std::cerr << "Error: Missing cell_id at line " << n_cells + 2
                      << " in phenotype file." << std::endl;
            exit(1);
        }
        std::string cell_id(field_begin, field_end);

        if (has_prev && sample_id != prev_sample && seen_samples.count(sample_id) > 0) {
            std::cerr << "Error: Sample IDs are not contiguous in phenotype file." << std::endl;
            exit(1);
        }

        if (!has_prev) {
            prev_sample = sample_id;
            has_prev = true;
            current_count = 0;
            seen_samples.insert(sample_id);
        } else if (sample_id != prev_sample) {
            sample_ids.push_back(prev_sample);
            cell_counts.push_back(static_cast<int>(current_count));
            prev_sample = sample_id;
            current_count = 0;
            seen_samples.insert(sample_id);
        }

        current_count++;
        n_cells++;
        cell_ids.push_back(std::move(cell_id));
    }

    if (has_prev) {
        sample_ids.push_back(prev_sample);
        cell_counts.push_back(static_cast<int>(current_count));
    }

    n_samples = sample_ids.size();
    sc_row_map.clear();
    n_cells_before_align = 0;

    file.close();

    std::cout << "Detected valid single-cell data with " 
              << format_with_commas(n_pheno) << " phenotypes for "
              << format_with_commas(n_samples) << " samples and "
              << format_with_commas(n_cells) << " cells." << std::endl;
}

void PhenoData::read_anno_data(std::string anno_file) {

    std::ifstream file(anno_file);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open annotation file " << anno_file << std::endl;
        exit(1);
    }
    std::string line;
    std::vector<std::string> tokens;

    if (std::getline(file, line)) {
        remove_carriage_return(line);
        tokens = string_split(line, ",\t ");
        if (tokens.size() < 4 || tokens[0] != "#chr" || tokens[1] != "start" || tokens[2] != "end" || tokens[3] != "phenotype_id") {
            std::cerr << "Error: Invalid header in annotation file. Expected '#chr', 'start', 'end' and 'phenotype_id' as the first column names." << std::endl;
            exit(1);
        }
    }

    size_t n_pheno_file = 0;
    while (std::getline(file, line)) {
        if (!line.empty()) {
            n_pheno_file++;
        }
    }

    std::vector<int> anno_chrom;
    std::vector<int> anno_start;
    std::vector<int> anno_end;
    std::vector<std::string> anno_pheno_ids;
    
    anno_chrom.reserve(n_pheno_file);
    anno_start.reserve(n_pheno_file);
    anno_end.reserve(n_pheno_file);
    anno_pheno_ids.reserve(n_pheno_file);

    file.clear();
    file.seekg(0);
    // Skip header.
    std::getline(file, line);

    size_t row = 0;
    while (std::getline(file, line)) {
        remove_carriage_return(line);
        tokens = string_split(line, ",\t ");
        try {
            anno_chrom.push_back(std::stoi(tokens[0]));
            anno_start.push_back(std::stoi(tokens[1]));
            anno_end.push_back(std::stoi(tokens[2]));
        } catch (const std::exception& e) {
            std::cerr << "Error: Failed to parse coordinates at row " << row + 1
                      << " (chrom='" << tokens[0] << "', start='" << tokens[1]
                      << "', end='" << tokens[2] << "')" << std::endl;
            exit(1);
        }
        anno_pheno_ids.push_back(tokens[3]);
        row++;
    }

    for (const auto& id : pheno_ids) {
        if (std::find(anno_pheno_ids.begin(), anno_pheno_ids.end(), id) == anno_pheno_ids.end()) {
            std::cerr << "Error: phenotype_id '" << id << "' not found in annotation file." << std::endl;
        }
    }
    // Filter chrom, start, end to only the entries in pheno_ids, using anno_pheno_ids as guide
    std::unordered_map<std::string, size_t> anno_idx_map;
    for (size_t i = 0; i < anno_pheno_ids.size(); ++i) {
        anno_idx_map[anno_pheno_ids[i]] = i;
    }

    chrom.resize(pheno_ids.size());
    start.resize(pheno_ids.size());
    end.resize(pheno_ids.size());

    for (size_t i = 0; i < pheno_ids.size(); ++i) {
        const auto& pid = pheno_ids[i];
        auto it = anno_idx_map.find(pid);
        size_t idx = it->second;
        chrom[i] = anno_chrom[idx];
        start[i] = anno_start[idx];
        end[i] = anno_end[idx];
    }

    file.close();

    std::cout << "Read " << format_with_commas(n_pheno_file) << " features from annotation file, " << 
        "retaining information for " << format_with_commas(n_pheno) << " features." << std::endl;
}

void PhenoData::filter_pheno_ids(int filt_chrom) {
    std::vector<std::string> new_pheno_ids;
    std::vector<int> new_chrom;
    std::vector<int> new_start;
    std::vector<int> new_end;

    for (size_t i = 0; i < n_pheno; ++i) {
        if (chrom[i] == filt_chrom) {
            new_pheno_ids.push_back(pheno_ids[i]);
            new_chrom.push_back(chrom[i]);
            new_start.push_back(start[i]);
            new_end.push_back(end[i]);
            pheno_inds.push_back(i);
        }
    }

    if (new_pheno_ids.empty()) {
        std::cerr << "Error: no phenotypes found on chromosome " << filt_chrom << "." << std::endl;
        exit(1);
    }

    pheno_ids = new_pheno_ids;
    chrom = new_chrom;
    start = new_start;
    end = new_end;
    n_pheno = pheno_ids.size();

    std::cout << "Filtered to " << format_with_commas(n_pheno) << " phenotypes on chromosome " << filt_chrom << "." << std::endl;
}

void PhenoData::filter_pheno_ids(const std::vector<std::string>& ids) {

    std::unordered_set<std::string> wanted(ids.begin(), ids.end());
    std::vector<size_t> keep;
    for (size_t i = 0; i < n_pheno; ++i) {
        if (wanted.count(pheno_ids[i])) {
            keep.push_back(i);
        }
    }
    if (keep.size() != wanted.size()) {
        for (const auto& id : ids) {
            if (std::find(pheno_ids.begin(), pheno_ids.end(), id) == pheno_ids.end()) {
                std::cerr << "Error: feature " << id << " from --pheno-ids not found in the phenotype data." << std::endl;
            }
        }
        exit(1);
    }

    // Indices refer to columns of the phenotype file; compose with any earlier filter.
    std::vector<size_t> new_inds;
    std::vector<std::string> new_pheno_ids;
    std::vector<int> new_chrom, new_start, new_end;
    const bool has_coords = !chrom.empty();
    for (size_t k : keep) {
        new_inds.push_back(pheno_inds.empty() ? k : pheno_inds[k]);
        new_pheno_ids.push_back(pheno_ids[k]);
        if (has_coords) {
            new_chrom.push_back(chrom[k]);
            new_start.push_back(start[k]);
            new_end.push_back(end[k]);
        }
    }

    pheno_inds = new_inds;
    pheno_ids = new_pheno_ids;
    if (has_coords) {
        chrom = new_chrom;
        start = new_start;
        end = new_end;
    }
    n_pheno = pheno_ids.size();

    std::cout << "Filtered to " << format_with_commas(n_pheno) << " requested phenotypes." << std::endl;
}

void PhenoData::plan_sc_rows(const std::vector<std::string>& keep_samples,
                            const CovData* sc_cov) {

    std::unordered_map<std::string, size_t> sample_index;
    sample_index.reserve(sample_ids.size());
    for (size_t i = 0; i < sample_ids.size(); ++i) {
        sample_index[sample_ids[i]] = i;
    }

    std::vector<size_t> block_starts(sample_ids.size());
    size_t running = 0;
    for (size_t i = 0; i < cell_counts.size(); ++i) {
        block_starts[i] = running;
        running += static_cast<size_t>(cell_counts[i]);
    }

    std::unordered_map<std::string, size_t> cov_sample_index;
    std::vector<size_t> cov_block_starts;
    if (sc_cov != nullptr) {
        for (size_t i = 0; i < sc_cov->sample_ids.size(); ++i) {
            cov_sample_index[sc_cov->sample_ids[i]] = i;
        }
        cov_block_starts.resize(sc_cov->cell_counts.size());
        size_t cov_running = 0;
        for (size_t i = 0; i < sc_cov->cell_counts.size(); ++i) {
            cov_block_starts[i] = cov_running;
            cov_running += static_cast<size_t>(sc_cov->cell_counts[i]);
        }
    }

    sc_row_map.assign(n_cells, -1);
    std::vector<int> new_cell_counts;
    std::vector<std::string> new_cell_ids;
    size_t dest = 0;
    n_cells_before_align = 0;

    for (const auto& sample_id : keep_samples) {
        auto it = sample_index.find(sample_id);
        if (it == sample_index.end()) {
            std::cerr << "Error: Sample ID " << sample_id << " not found in phenotype data." << std::endl;
            exit(1);
        }
        const size_t idx = it->second;
        const size_t start = block_starts[idx];
        const int count = cell_counts[idx];
        n_cells_before_align += static_cast<size_t>(count);

        std::unordered_set<std::string> cov_ids;
        if (sc_cov != nullptr) {
            const size_t c_idx = cov_sample_index[sample_id];
            const size_t c_start = cov_block_starts[c_idx];
            for (int j = 0; j < sc_cov->cell_counts[c_idx]; ++j) {
                const std::string& cid = sc_cov->cell_ids[c_start + static_cast<size_t>(j)];
                if (!cov_ids.insert(cid).second) {
                    std::cerr << "Error: Duplicate cell_id '" << cid
                              << "' within sample '" << sc_cov->sample_ids[c_idx]
                              << "' in covariate data." << std::endl;
                    exit(1);
                }
            }
        }

        int kept = 0;
        for (int j = 0; j < count; ++j) {
            const size_t file_row = start + static_cast<size_t>(j);
            if (sc_cov != nullptr && cov_ids.find(cell_ids[file_row]) == cov_ids.end()) {
                continue;
            }
            sc_row_map[file_row] = static_cast<int>(dest++);
            new_cell_ids.push_back(cell_ids[file_row]);
            ++kept;
        }
        new_cell_counts.push_back(kept);
    }

    if (sc_cov != nullptr && dest == 0) {
        std::cerr << "Error: No overlapping cell_ids between phenotype and covariate data after alignment." << std::endl;
        exit(1);
    }

    sample_ids = keep_samples;
    cell_counts = std::move(new_cell_counts);
    cell_ids = std::move(new_cell_ids);
    n_samples = sample_ids.size();
    n_cells = dest;
}

void PhenoData::read_sc_pheno_data(bool compute_offset) {

    std::ifstream file(pheno_file);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open phenotype file " << pheno_file << std::endl;
        exit(1);
    }
    std::string line;

    std::getline(file, line);
    remove_carriage_return(line);
    // Prefer tab if present so gene names with commas still split correctly.
    const char delim = (line.find('\t') != std::string::npos) ? '\t' : ',';
    const char delim_str[2] = {delim, '\0'};
    std::vector<std::string> tokens = string_split(line, delim_str);
    size_t total_pheno_cols = tokens.size() - 2;

    if (sc_row_map.empty()) {
        sc_row_map.resize(n_cells);
        for (size_t i = 0; i < n_cells; ++i) {
            sc_row_map[i] = static_cast<int>(i);
        }
    }

    sc_data = Eigen::MatrixXd(n_cells, n_pheno);
    if (compute_offset) {
        offset.resize(n_cells);
    }

    std::vector<int> out_col(total_pheno_cols, -1);
    if (pheno_inds.empty()) {
        if (n_pheno > total_pheno_cols) {
            std::cerr << "Error: Number of phenotypes exceeds columns in phenotype file." << std::endl;
            exit(1);
        }
        for (size_t j = 0; j < n_pheno; ++j) {
            out_col[j] = static_cast<int>(j);
        }
    } else {
        for (size_t j = 0; j < pheno_inds.size(); ++j) {
            size_t pheno_idx = pheno_inds[j];
            if (pheno_idx >= total_pheno_cols) {
                std::cerr << "Error: Invalid phenotype index " << pheno_idx
                          << " while reading single-cell phenotype data." << std::endl;
                exit(1);
            }
            out_col[pheno_idx] = static_cast<int>(j);
        }
    }

    // When offset is not needed, stop after the last selected column.
    size_t last_needed_col = total_pheno_cols;
    if (!compute_offset) {
        last_needed_col = 0;
        for (size_t j = 0; j < total_pheno_cols; ++j) {
            if (out_col[j] >= 0) {
                last_needed_col = j + 1;
            }
        }
    }

    size_t row = 0;
    while (std::getline(file, line)) {
        remove_carriage_return(line);
        if (line.empty()) {
            continue;
        }

        const char* p = line.data();
        const char* end = line.data() + line.size();
        const char* field_begin = nullptr;
        const char* field_end = nullptr;

        // Skip sample_id and cell_id.
        if (!next_field(p, end, delim, field_begin, field_end) ||
            !next_field(p, end, delim, field_begin, field_end)) {
            std::cerr << "Error: Inconsistent number of columns in phenotype file at line "
                      << row + 2 << std::endl;
            exit(1);
        }

        const int dest_row = sc_row_map[row];
        double sum = 0.0;
        size_t pheno_col = 0;
        while (pheno_col < last_needed_col) {
            const int dest = out_col[pheno_col];
            if (dest_row >= 0 && (compute_offset || dest >= 0)) {
                double value = 0.0;
                if (!next_count(p, end, delim, value)) {
                    break;
                }
                if (compute_offset) {
                    sum += value;
                }
                if (dest >= 0) {
                    sc_data(static_cast<Eigen::Index>(dest_row), static_cast<Eigen::Index>(dest)) = value;
                }
            } else if (!next_field(p, end, delim, field_begin, field_end)) {
                break;
            }
            ++pheno_col;
        }
        if (pheno_col != last_needed_col) {
            std::cerr << "Error: Inconsistent number of columns in phenotype file at line "
                      << row + 2 << std::endl;
            exit(1);
        }

        if (compute_offset && dest_row >= 0) {
            if (sum <= 0.0) {
                offset(static_cast<Eigen::Index>(dest_row)) = 0.0;
            } else {
                offset(static_cast<Eigen::Index>(dest_row)) = std::log(sum);
            }
        }
        row++;
    }

    file.close();

    std::cout << "Read " << format_with_commas(n_pheno) << " phenotypes for "
        << format_with_commas(sc_row_map.size()) << " cells in phenotype file." << std::endl;
}

void PhenoData::write_pheno_data(std::string out_file) {
    std::ofstream file(out_file);

    if (has_genomic_coords) {
        file << "#chr\tstart\tend\tphenotype_id";
    } else {
        file << "phenotype_id";
    }
    for (const auto& sample_id : sample_ids) {
        file << "\t" << sample_id;
    }
    file << "\n";

    Eigen::MatrixXd transposed_data = data.transpose();

    for (size_t i = 0; i < n_pheno; ++i) {
        if (has_genomic_coords) {
            file << chrom[i] << "\t" << start[i] << "\t" << end[i] << "\t" << pheno_ids[i];
        } else {
            file << pheno_ids[i];
        }
        for (size_t j = 0; j < n_samples; ++j) {
            file << "\t" << transposed_data(i, j);
        }
        file << "\n";
    }

    file.close();
}

void PhenoData::slice_samples(std::vector<std::string>& sample_ids) {
    Eigen::VectorXi rows;
    rows.resize(sample_ids.size());
    for (size_t i = 0; i < sample_ids.size(); ++i) {
        auto it = std::find(this->sample_ids.begin(), this->sample_ids.end(), sample_ids[i]);
        if (it != this->sample_ids.end()) {
            rows(i) = std::distance(this->sample_ids.begin(), it);
        } else {
            std::cerr << "Error: Sample ID " << sample_ids[i] << " not found in phenotype data." << std::endl;
            exit(1);
        }
    }
    Eigen::MatrixXd temp = this->data;
    this->data = temp(rows, Eigen::all);
    this->sample_ids = sample_ids;
    n_samples = sample_ids.size();
}

void PhenoData::slice_sc_samples(std::vector<std::string>& sample_ids) {

    if (this->sample_ids.size() != this->cell_counts.size()) {
        std::cerr << "Error: sample_ids and cell_counts have inconsistent sizes in phenotype data." << std::endl;
        exit(1);
    }

    std::unordered_map<std::string, size_t> sample_index;
    sample_index.reserve(this->sample_ids.size());
    for (size_t i = 0; i < this->sample_ids.size(); ++i) {
        sample_index[this->sample_ids[i]] = i;
    }

    std::vector<size_t> block_starts(this->sample_ids.size());
    size_t running = 0;
    for (size_t i = 0; i < this->cell_counts.size(); ++i) {
        block_starts[i] = running;
        running += static_cast<size_t>(this->cell_counts[i]);
    }

    std::vector<int> new_cell_counts;
    new_cell_counts.reserve(sample_ids.size());
    size_t new_n_cells = 0;
    for (const auto& sample_id : sample_ids) {
        auto it = sample_index.find(sample_id);
        if (it == sample_index.end()) {
            std::cerr << "Error: Sample ID " << sample_id << " not found in phenotype data." << std::endl;
            exit(1);
        }
        int count = this->cell_counts[it->second];
        new_cell_counts.push_back(count);
        new_n_cells += static_cast<size_t>(count);
    }

    if (sample_ids.size() == this->sample_ids.size() && sample_ids == this->sample_ids) {
        return;
    }

    Eigen::MatrixXd new_sc_data(new_n_cells, n_pheno);
    const bool has_offset = offset.size() > 0;
    Eigen::VectorXd new_offset;
    if (has_offset) {
        new_offset.resize(static_cast<Eigen::Index>(new_n_cells));
    }
    std::vector<std::string> new_cell_ids;
    new_cell_ids.reserve(new_n_cells);

    size_t out_row = 0;
    for (size_t i = 0; i < sample_ids.size(); ++i) {
        size_t idx = sample_index[sample_ids[i]];
        size_t start = block_starts[idx];
        int count = this->cell_counts[idx];
        if (count > 0) {
            new_sc_data.block(out_row, 0, count, n_pheno) = sc_data.block(start, 0, count, n_pheno);
            if (has_offset) {
                new_offset.segment(out_row, count) = offset.segment(start, count);
            }
            if (!cell_ids.empty()) {
                new_cell_ids.insert(new_cell_ids.end(),
                                    cell_ids.begin() + start,
                                    cell_ids.begin() + start + static_cast<size_t>(count));
            }
            out_row += static_cast<size_t>(count);
        }
    }

    this->sc_data = std::move(new_sc_data);
    this->offset = std::move(new_offset);
    this->sample_ids = sample_ids;
    this->cell_counts = std::move(new_cell_counts);
    if (!cell_ids.empty()) {
        this->cell_ids = std::move(new_cell_ids);
    } else {
        this->cell_ids.clear();
    }
    n_samples = sample_ids.size();
    n_cells = new_n_cells;
}

void PhenoData::slice_chromosome(int chrom_id) {

    if (chrom.size() == 0) {
        std::cout << "Error: chromosome not initialised." << std::endl;
        exit(1);
    }
    // Assume window parameters are not initialised.
    std::vector<int> new_chrom;
    std::vector<int> new_start;
    std::vector<int> new_end;
    std::vector<std::string> new_pheno_ids;
    std::vector<int> col_inds;
    for (size_t i = 0; i < n_pheno; ++i) {
        if (chrom[i] == chrom_id) {
            new_chrom.push_back(chrom[i]);
            new_start.push_back(start[i]);
            new_end.push_back(end[i]);
            new_pheno_ids.push_back(pheno_ids[i]); 
            col_inds.push_back(i); 
        }
    }

    if (data_type != "single-cell") {
        Eigen::VectorXi cols;
        cols.resize(col_inds.size());
        for (size_t i = 0; i < col_inds.size(); ++i) {
            cols(i) = col_inds[i];
        }
        Eigen::MatrixXd new_data(data.rows(), col_inds.size());
        for (size_t i = 0; i < col_inds.size(); ++i) {
            if (col_inds[i] >= data.cols()) {
                std::cerr << "Error: Invalid column index " << col_inds[i] << std::endl;
                exit(1);
            }
            new_data.col(i) = data.col(col_inds[i]);
        }
        this->data = new_data;
    }

    this->chrom = new_chrom;
    this->start = new_start;
    this->end = new_end;
    this->pheno_ids = new_pheno_ids;
    this->n_pheno = new_chrom.size();
}

void PhenoData::slice_ids(const std::vector<std::string>& ids) {

    std::unordered_set<std::string> wanted(ids.begin(), ids.end());
    std::vector<size_t> keep;
    for (size_t i = 0; i < n_pheno; ++i) {
        if (wanted.count(pheno_ids[i])) {
            keep.push_back(i);
        }
    }
    if (keep.size() != wanted.size()) {
        for (const auto& id : ids) {
            if (std::find(pheno_ids.begin(), pheno_ids.end(), id) == pheno_ids.end()) {
                std::cerr << "Error: feature " << id << " from --pheno-ids not found in the phenotype data." << std::endl;
            }
        }
        exit(1);
    }

    // Phenotype data are samples x features.
    Eigen::MatrixXd new_data(data.rows(), keep.size());
    std::vector<std::string> new_pheno_ids;
    std::vector<int> new_chrom, new_start, new_end;
    for (size_t k = 0; k < keep.size(); ++k) {
        new_data.col(k) = data.col(keep[k]);
        new_pheno_ids.push_back(pheno_ids[keep[k]]);
        if (has_genomic_coords) {
            new_chrom.push_back(chrom[keep[k]]);
            new_start.push_back(start[keep[k]]);
            new_end.push_back(end[keep[k]]);
        }
    }
    this->data = new_data;
    this->pheno_ids = new_pheno_ids;
    if (has_genomic_coords) {
        this->chrom = new_chrom;
        this->start = new_start;
        this->end = new_end;
    }
    this->n_pheno = keep.size();
}

void PhenoData::construct_windows(GenoData& geno_data, int window_size, bool verbose) {

    for (size_t i = 0; i < n_pheno; ++i) {

        int window_start = 0;
        int window_end = 0; 
        int window_n = 0;
        
        int chr_f = chrom[i];
        int start_pos_f = start[i];
        int end_pos_f = end[i];

        std::vector<int> g_chr_vec = geno_data.chrom;
        std::vector<int> g_pos_vec = geno_data.pos;
        for (size_t j = 0; j < geno_data.n_snps - 1; ++j) {
            if (g_chr_vec[j] == chr_f) {

                if (window_start == 0 && g_pos_vec[j] >= start_pos_f - window_size) {
                    window_start = j;
                }
                if (g_pos_vec[j] > end_pos_f + window_size) {
                    window_end = j;
                    break;
                }
            }
        }

        if (window_start == 0 && window_end == 0) {
            if (verbose && g_chr_vec[0] == chr_f) {
                std::cout << "Warning: No variants found in window for feature " << pheno_ids[i] << std::endl;
            }
        } else if (window_end == 0) {
            int index_last_on_chr = -1;
            for (size_t k = 0; k < geno_data.n_snps - 1; ++k) {
                if (g_chr_vec[k] == chr_f) {
                    index_last_on_chr = k;
                }
            }
            window_end = index_last_on_chr;
        }

        window_n = window_end - window_start;

        this->window_start.push_back(window_start);
        this->window_end.push_back(window_end);
        this->window_n.push_back(window_n);
    }
}

void CovData::read_cov_data() {
    std::ifstream file(cov_file);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open covariate file: " << cov_file << std::endl;
        exit(1);
    }

    std::string line;
    std::vector<std::string> tokens;

    if (std::getline(file, line)) {
        tokens = string_split(line, ",\t ");
        if (tokens.size() < 2 || tokens[0] != "sample_id") {
            std::cerr << "Error: Invalid header in covariate file. Expected 'sample_id' as the first column." << std::endl;
            exit(1);
        }
        cov_ids = std::vector<std::string>(tokens.begin() + 1, tokens.end());
        n_cov = cov_ids.size();
    }

    n_samples = 0;
    while (std::getline(file, line)) {
        if (!line.empty()) {
            n_samples++;
        }
    }

    file.clear();
    file.seekg(0);
    // Skip header.
    std::getline(file, line);

    data = Eigen::MatrixXd(n_samples, n_cov);
    sample_ids.reserve(n_samples);

    size_t row = 0;
    while (std::getline(file, line) && row < n_samples) {
        tokens = string_split(line, ",\t ");
        if (tokens.size() != n_cov + 1) {
            std::cerr << "Error: Inconsistent number of columns in covariate file at line " << row + 2 << std::endl;
            exit(1);
        }
        sample_ids.push_back(tokens[0]);
        for (size_t col = 0; col < n_cov; ++col) {
            data(row, col) = std::stod(tokens[col + 1]);
        }
        row++;
    }

    file.close();

    // Add intercept column if not already present in the data.
    bool has_intercept = false;
    for (size_t j = 0; j < n_cov; j++) {
        bool is_intercept = true;
        double first_val = data(0, j);
        for (size_t i = 1; i < n_samples; i++) {
            if (data(i, j) != first_val) {
                is_intercept = false;
                break;
            }
        }
        if (is_intercept && first_val == 1.0) {
            has_intercept = true;
            break;
        }
    }

    if (!has_intercept) {
        Eigen::MatrixXd new_data(n_samples, n_cov + 1);
        new_data << Eigen::VectorXd::Ones(n_samples), data;
        data = new_data;
        cov_ids.insert(cov_ids.begin(), "intercept");
        n_cov++;
    }

    std::cout << "Read " << n_cov << " covariates for "<< format_with_commas(n_samples) << " samples from covariate file." << std::endl;
}

void CovData::check_cov_data_type() {
    std::ifstream file(cov_file);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open covariate file: " << cov_file << std::endl;
        exit(1);
    }

    std::string line;
    if (std::getline(file, line)) {
        std::vector<std::string> tokens = string_split(line, ",\t ");
        if (tokens.size() > 1 && tokens[0] == "sample_id" && tokens[1] == "cell_id") {
            cov_data_type = "single-cell";
        } else if (tokens.size() > 0 && tokens[0] == "sample_id") {
            cov_data_type = "bulk";
        } else {
            std::cerr << "Error: Covariate file header must start with 'sample_id' or with 'sample_id, cell_id'" << std::endl;
            exit(1);
        }
    }
    file.close();

}

bool CovData::is_covariate_categorical(int ind) {
    static const size_t max_unique_values = 10;

    const Eigen::MatrixXd* active_cov_data = &data;
    if (cov_data_type == "single-cell" && sc_data.size() > 0) {
        active_cov_data = &sc_data;
    }

    std::set<double> unique_values;
    for (Eigen::Index i = 0; i < active_cov_data->rows(); ++i) {
        double x = (*active_cov_data)(i, ind);
        unique_values.insert(x);
        if (unique_values.size() > max_unique_values) {
            return false;
        }
    }
    return true;
}

void CovData::add_squared_covariate(int ind, const std::string& id) {
    std::string sq_covariate_id = id + "_sq";

    if (cov_data_type == "single-cell" && sc_data.size() > 0) {
        Eigen::MatrixXd updated_sc_data(sc_data.rows(), sc_data.cols() + 1);
        updated_sc_data.leftCols(sc_data.cols()) = sc_data;
        updated_sc_data.col(sc_data.cols()) = sc_data.col(ind).array().square().matrix();
        sc_data = updated_sc_data;
    } else {
        Eigen::MatrixXd updated_data(data.rows(), data.cols() + 1);
        updated_data.leftCols(data.cols()) = data;
        updated_data.col(data.cols()) = data.col(ind).array().square().matrix();
        data = updated_data;
    }

    cov_ids.push_back(sq_covariate_id);
    n_cov++;
}

void CovData::add_bw_covariates() {
    const int n_cells_total = sc_data.rows();
    const int K = static_cast<int>(interaction_inds.size());
    const int old_ncols = static_cast<int>(sc_data.cols());

    Eigen::MatrixXd b_cols = Eigen::MatrixXd::Zero(n_cells_total, K);
    Eigen::MatrixXd w_cols = Eigen::MatrixXd::Zero(n_cells_total, K);
    for (int k = 0; k < K; ++k) {
        Eigen::VectorXd int_col = sc_data.col(interaction_inds[k]);
        int row = 0;
        for (size_t i = 0; i < cell_counts.size(); ++i) {
            int nc = cell_counts[i];
            double mean_i = int_col.segment(row, nc).mean();
            b_cols.col(k).segment(row, nc).setConstant(mean_i);
            row += nc;
        }
        w_cols.col(k) = int_col - b_cols.col(k);
    }

    std::vector<char> drop(old_ncols, 0);
    for (int ind : interaction_inds) {
        drop[ind] = 1;
    }

    Eigen::MatrixXd updated(n_cells_total, old_ncols + K);
    std::vector<std::string> new_ids;
    new_ids.reserve(old_ncols + K);
    int dest = 0;
    for (int j = 0; j < old_ncols; ++j) {
        if (drop[j]) continue;
        updated.col(dest++) = sc_data.col(j);
        new_ids.push_back(cov_ids[j]);
    }
    for (int k = 0; k < K; ++k) {
        updated.col(dest++) = b_cols.col(k);
        new_ids.push_back(interaction_ids[k] + "_b");
    }
    const int w_start = dest;
    for (int k = 0; k < K; ++k) {
        updated.col(dest++) = w_cols.col(k);
        new_ids.push_back(interaction_ids[k] + "_w");
    }
    sc_data = updated;
    cov_ids = std::move(new_ids);
    n_cov = cov_ids.size();

    for (int k = 0; k < K; ++k) {
        interaction_ids[k] = interaction_ids[k] + "_w";
        interaction_inds[k] = w_start + k;
    }
}

void CovData::standardisze_data() {
    Eigen::MatrixXd* matrix = &data;
    if (cov_data_type == "single-cell") {
        matrix = (sc_data.size() > 0) ? &sc_data : &data;
    } else if (sc_data.size() > 0) {
        matrix = &sc_data;
    }

    if (matrix->size() == 0) {
        return;
    }

    for (Eigen::Index col = 0; col < matrix->cols(); ++col) {
        double mean = matrix->col(col).mean();
        Eigen::ArrayXd centered = matrix->col(col).array() - mean;
        double var = centered.square().mean();
        if (var <= 1e-8) {
            continue;
        }
        matrix->col(col).array() = centered / std::sqrt(var);
    }
}

void CovData::read_sc_cov_data() {
    std::ifstream file(cov_file);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open covariate file: " << cov_file << std::endl;
        exit(1);
    }

    std::string line;
    std::vector<std::string> tokens;
    const char* delims = ",\t ";

    if (std::getline(file, line)) {
        tokens = string_split(line, delims);
        if (tokens.size() < 3 || tokens[0] != "sample_id" || tokens[1] != "cell_id") {
            std::cerr << "Error: Invalid header in covariate file. Expected 'sample_id' and 'cell_id' as the first columns." << std::endl;
            exit(1);
        }
        cov_ids = std::vector<std::string>(tokens.begin() + 2, tokens.end());
        n_cov = cov_ids.size();
    }

    n_cells = 0;
    while (std::getline(file, line)) {
        if (!line.empty()) {
            n_cells++;
        }
    }

    file.clear();
    file.seekg(0);
    // Skip header.
    std::getline(file, line);

    data = Eigen::MatrixXd(n_cells, n_cov);
    sample_ids.clear();
    cell_ids.clear();
    cell_counts.clear();
    sample_ids.reserve(n_cells);
    cell_ids.reserve(n_cells);

    std::string prev_sample;
    bool has_prev = false;
    std::unordered_set<std::string> seen_samples;
    size_t current_count = 0;

    size_t row = 0;
    while (std::getline(file, line) && row < n_cells) {
        remove_carriage_return(line);
        if (line.empty()) {
            continue;
        }

        const char* p = line.data();
        const char* end = line.data() + line.size();
        const char* field_begin = nullptr;
        const char* field_end = nullptr;

        if (!next_field(p, end, delims, field_begin, field_end)) {
            std::cerr << "Error: Inconsistent number of columns in covariate file at line "
                      << row + 2 << std::endl;
            exit(1);
        }
        std::string sample_id(field_begin, field_end);

        if (!next_field(p, end, delims, field_begin, field_end)) {
            std::cerr << "Error: Inconsistent number of columns in covariate file at line "
                      << row + 2 << std::endl;
            exit(1);
        }
        std::string cell_id(field_begin, field_end);

        if (has_prev && sample_id != prev_sample && seen_samples.count(sample_id) > 0) {
            std::cerr << "Error: Sample IDs are not contiguous in covariate file." << std::endl;
            exit(1);
        }
        if (!has_prev) {
            prev_sample = sample_id;
            has_prev = true;
            seen_samples.insert(sample_id);
            current_count = 0;
        } else if (sample_id != prev_sample) {
            // Finalize previous sample block.
            sample_ids.push_back(prev_sample);
            cell_counts.push_back(static_cast<int>(current_count));
            prev_sample = sample_id;
            seen_samples.insert(sample_id);
            current_count = 0;

        }

        cell_ids.push_back(std::move(cell_id));
        current_count++;
        for (size_t col = 0; col < n_cov; ++col) {
            if (!next_field(p, end, delims, field_begin, field_end)) {
                std::cerr << "Error: Inconsistent number of columns in covariate file at line "
                          << row + 2 << std::endl;
                exit(1);
            }
            data(row, col) = parse_double_field(field_begin, field_end);
        }
        if (next_field(p, end, delims, field_begin, field_end)) {
            std::cerr << "Error: Inconsistent number of columns in covariate file at line "
                      << row + 2 << std::endl;
            exit(1);
        }
        row++;
    }

    if (has_prev) {
        sample_ids.push_back(prev_sample);
        cell_counts.push_back(static_cast<int>(current_count));
    }

    n_samples = sample_ids.size();

    file.close();

    // Add intercept column if not already present in the data.
    bool has_intercept = false;
    for (size_t j = 0; j < n_cov; j++) {
        bool is_intercept = true;
        double first_val = data(0, j);
        for (size_t i = 1; i < n_cells; i++) {
            if (data(i, j) != first_val) {
                is_intercept = false;
                break;
            }
        }
        if (is_intercept && first_val == 1.0) {
            has_intercept = true;
            break;
        }
    }

    if (!has_intercept) {
        Eigen::MatrixXd new_data(n_cells, n_cov + 1);
        new_data << Eigen::VectorXd::Ones(n_cells), data;
        sc_data = new_data;
        cov_ids.insert(cov_ids.begin(), "intercept");
        n_cov++;
    }

    std::cout << "Read " << n_cov << " covariates for "
              << format_with_commas(n_cells) << " cells ("
              << format_with_commas(n_samples) << " samples) from covariate file." << std::endl;
}

void CovData::expand_cov_data(std::vector<int> cell_counts) {
    
    n_cells = std::accumulate(cell_counts.begin(), cell_counts.end(), 0);

    Eigen::MatrixXd expanded_data;
    expanded_data.resize(n_cells, n_cov);

    int row_idx = 0;
    for (size_t i = 0; i < cell_counts.size(); ++i) {
        for (int j = 0; j < cell_counts[i]; ++j) {
            expanded_data.row(row_idx) = data.row(i);
            row_idx++;
        }
    }

    sc_data = expanded_data;
}

void CovData::slice_samples(std::vector<std::string>& sample_ids) {
    
    Eigen::VectorXi rows;
    rows.resize(sample_ids.size());
    for (size_t i = 0; i < sample_ids.size(); ++i) {
        auto it = std::find(this->sample_ids.begin(), this->sample_ids.end(), sample_ids[i]);
        if (it != this->sample_ids.end()) {
            rows(i) = std::distance(this->sample_ids.begin(), it);
        } else {
            std::cerr << "Error: Sample ID " << sample_ids[i] << " not found in covariate data." << std::endl;
            exit(1);
        }
    }
    Eigen::MatrixXd temp = this->data;
    this->data = temp(rows, Eigen::all);
    this->sample_ids = sample_ids;
    n_samples = sample_ids.size();
}

void CovData::slice_sc_samples(std::vector<std::string>& sample_ids) {

    std::unordered_map<std::string, size_t> sample_index;
    sample_index.reserve(this->sample_ids.size());
    for (size_t i = 0; i < this->sample_ids.size(); ++i) {
        sample_index[this->sample_ids[i]] = i;
    }

    // Compute block starts from cell_counts (prefix sums).
    std::vector<size_t> block_starts(this->cell_counts.size());
    size_t running = 0;
    for (size_t i = 0; i < this->cell_counts.size(); ++i) {
        block_starts[i] = running;
        running += static_cast<size_t>(this->cell_counts[i]);
    }

    std::vector<int> new_cell_counts;
    new_cell_counts.reserve(sample_ids.size());
    size_t new_n_cells = 0;
    for (const auto& sid : sample_ids) {
        auto it = sample_index.find(sid);
        if (it == sample_index.end()) {
            std::cerr << "Error: Sample ID " << sid << " not found in covariate data." << std::endl;
            exit(1);
        }
        int count = this->cell_counts[it->second];
        new_cell_counts.push_back(count);
        new_n_cells += static_cast<size_t>(count);
    }

    if (sample_ids.size() == this->sample_ids.size() && sample_ids == this->sample_ids) {
        return;
    }

    Eigen::MatrixXd new_sc_data(new_n_cells, n_cov);
    std::vector<std::string> new_cell_ids;
    new_cell_ids.reserve(new_n_cells);

    size_t out_row = 0;
    for (size_t i = 0; i < sample_ids.size(); ++i) {
        size_t idx = sample_index[sample_ids[i]];
        size_t bstart = block_starts[idx];
        int count = this->cell_counts[idx];
        if (count > 0) {
            new_sc_data.block(out_row, 0, count, n_cov) = sc_data.block(bstart, 0, count, n_cov);
            new_cell_ids.insert(new_cell_ids.end(),
                                cell_ids.begin() + bstart,
                                cell_ids.begin() + bstart + static_cast<size_t>(count));
            out_row += static_cast<size_t>(count);
        }
    }

    this->sc_data = std::move(new_sc_data);
    this->sample_ids = sample_ids;
    this->cell_counts = std::move(new_cell_counts);
    this->cell_ids = std::move(new_cell_ids);

    n_samples = sample_ids.size();
    n_cells = new_n_cells;
}

size_t align_sc_cell_ids(PhenoData& pheno_data, CovData& cov_data) {

    const size_t pheno_before = (pheno_data.n_cells_before_align > 0)
        ? pheno_data.n_cells_before_align
        : pheno_data.n_cells;

    if (pheno_data.cell_ids.size() != pheno_data.n_cells || cov_data.cell_ids.size() != cov_data.n_cells) {
        std::cerr << "Error: cell_ids length does not match n_cells; cannot align cell_ids." << std::endl;
        exit(1);
    }

    // Compute block starts (prefix sums).
    std::vector<size_t> pheno_starts(pheno_data.cell_counts.size());
    std::vector<size_t> cov_starts(cov_data.cell_counts.size());
    size_t run_p = 0, run_c = 0;
    for (size_t i = 0; i < pheno_data.cell_counts.size(); ++i) {
        pheno_starts[i] = run_p;
        cov_starts[i] = run_c;
        run_p += static_cast<size_t>(pheno_data.cell_counts[i]);
        run_c += static_cast<size_t>(cov_data.cell_counts[i]);
    }

    std::vector<int> new_cell_counts;
    new_cell_counts.reserve(pheno_data.sample_ids.size());
    size_t kept_total = 0;

    for (size_t i = 0; i < pheno_data.sample_ids.size(); ++i) {
        const size_t p_start = pheno_starts[i];
        const int p_count = pheno_data.cell_counts[i];
        const size_t c_start = cov_starts[i];
        const int c_count = cov_data.cell_counts[i];

        std::unordered_map<std::string, int> cov_pos;
        // Factor of 2 to keep the hash tables load factor low.
        cov_pos.reserve(static_cast<size_t>(c_count) * 2 + 1);

        for (int j = 0; j < c_count; ++j) {
            const std::string& cid = cov_data.cell_ids[c_start + static_cast<size_t>(j)];
            auto ins = cov_pos.emplace(cid, j);
            if (!ins.second) {
                std::cerr << "Error: Duplicate cell_id '" << cid
                          << "' within sample '" << cov_data.sample_ids[i]
                          << "' in covariate data." << std::endl;
                exit(1);
            }
        }

        int kept = 0;
        for (int j = 0; j < p_count; ++j) {
            const std::string& cid = pheno_data.cell_ids[p_start + static_cast<size_t>(j)];
            if (cov_pos.find(cid) != cov_pos.end()) {
                kept++;
            }
        }
        new_cell_counts.push_back(kept);
        kept_total += static_cast<size_t>(kept);
    }

    if (kept_total == 0) {
        std::cerr << "Error: No overlapping cell_ids between phenotype and covariate data after alignment." << std::endl;
        exit(1);
    }

    for (size_t i = 0; i < new_cell_counts.size(); ++i) {
        if (new_cell_counts[i] == 0) {
            std::cerr << "Error: No overlapping cell_ids between phenotype and covariate data for sample '"
                      << pheno_data.sample_ids[i] << "' after alignment." << std::endl;
            exit(1);
        }
    }

    if (pheno_data.cell_ids == cov_data.cell_ids) {
        double percent_retained = (pheno_before == 0) ? 0.0 : (static_cast<double>(kept_total) / pheno_before) * 100.0;
        std::cout << "Aligned cell IDs between phenotype and covariate data.\n"
                  << "Retained " << std::fixed << std::setprecision(0) << percent_retained << "%"
                  << " of phenotype cells." << std::endl;
        std::cout << std::defaultfloat << std::setprecision(6);
        return kept_total;
    }

    // Second pass: construct aligned/filtered matrices in phenotype order.
    const bool keep_pheno = (kept_total == pheno_data.n_cells);
    Eigen::MatrixXd new_pheno_sc;
    const bool has_offset = pheno_data.offset.size() > 0;
    Eigen::VectorXd new_offset;
    if (!keep_pheno) {
        new_pheno_sc.resize(static_cast<Eigen::Index>(kept_total), static_cast<Eigen::Index>(pheno_data.n_pheno));
        if (has_offset) {
            new_offset.resize(static_cast<Eigen::Index>(kept_total));
        }
    }
    Eigen::MatrixXd new_cov(kept_total, cov_data.n_cov);
    std::vector<std::string> new_cell_ids;
    new_cell_ids.reserve(kept_total);

    size_t out = 0;
    for (size_t i = 0; i < pheno_data.sample_ids.size(); ++i) {
        const size_t p_start = pheno_starts[i];
        const int p_count = pheno_data.cell_counts[i];
        const size_t c_start = cov_starts[i];
        const int c_count = cov_data.cell_counts[i];

        std::unordered_map<std::string, int> cov_pos;
        cov_pos.reserve(static_cast<size_t>(c_count) * 2 + 1);
        for (int j = 0; j < c_count; ++j) {
            cov_pos.emplace(cov_data.cell_ids[c_start + static_cast<size_t>(j)], j);
        }

        for (int j = 0; j < p_count; ++j) {
            const size_t p_row = p_start + static_cast<size_t>(j);
            const std::string& cid = pheno_data.cell_ids[p_row];
            auto it = cov_pos.find(cid);
            if (it == cov_pos.end()) {
                continue;
            }
            const size_t c_row = c_start + static_cast<size_t>(it->second);

            if (!keep_pheno) {
                new_pheno_sc.row(out) = pheno_data.sc_data.row(static_cast<Eigen::Index>(p_row));
                if (has_offset) {
                    new_offset(static_cast<Eigen::Index>(out)) = pheno_data.offset(static_cast<Eigen::Index>(p_row));
                }
            }
            new_cov.row(out) = cov_data.sc_data.row(static_cast<Eigen::Index>(c_row));
            new_cell_ids.push_back(cid);
            out++;
        }
    }

    if (out != kept_total) {
        std::cerr << "Error: Internal alignment error (kept_total mismatch)." << std::endl;
        exit(1);
    }

    if (!keep_pheno) {
        pheno_data.sc_data = std::move(new_pheno_sc);
        pheno_data.offset = std::move(new_offset);
        pheno_data.cell_ids = new_cell_ids;
        pheno_data.cell_counts = new_cell_counts;
        pheno_data.n_cells = kept_total;
    }

    cov_data.sc_data = std::move(new_cov);
    cov_data.cell_ids = std::move(new_cell_ids);
    cov_data.cell_counts = std::move(new_cell_counts);
    cov_data.n_cells = kept_total;

    double percent_retained = (pheno_before == 0) ? 0.0 : (static_cast<double>(kept_total) / pheno_before) * 100.0;
    std::cout << "Aligned cell IDs between phenotype and covariate data.\n"
              << "Retained " << std::fixed << std::setprecision(0) << percent_retained << "%"
              << " of phenotype cells." << std::endl;
    std::cout << std::defaultfloat << std::setprecision(6);

    return kept_total;
}

void CellGroups::read_cell_groups() {

    std::ifstream f(file);
    if (!f.is_open()) {
        std::cerr << "Error: Unable to open cell groups file: " << file << std::endl;
        exit(1);
    }

    std::string line;
    std::vector<std::string> tokens;

    if (!std::getline(f, line)) {
        std::cerr << "Error: cell groups file is empty: " << file << std::endl;
        exit(1);
    }
    remove_carriage_return(line);
    tokens = string_split(line, ",\t ");
    if (tokens.size() < 2 || tokens[0] != "group" || tokens[1] != "cell_id") {
        std::cerr << "Error: Invalid header in cell groups file. Expected 'group' and 'cell_id' as the first two columns." << std::endl;
        exit(1);
    }
    has_values = (tokens.size() >= 3 && tokens[2] == "value");

    std::unordered_map<std::string, int> group_id_to_idx;
    cell_id_to_group_idx_.clear();
    cell_id_to_value_.clear();
    group_ids.clear();

    size_t row = 1;
    while (std::getline(f, line)) {
        row++;
        remove_carriage_return(line);
        if (line.empty()) {
            continue;
        }
        tokens = string_split(line, ",\t ");
        if (tokens.size() < 2) {
            std::cerr << "Error: Cell groups file at line " << row << " has fewer than 2 columns." << std::endl;
            exit(1);
        }
        const std::string& group = tokens[0];
        const std::string& cell_id = tokens[1];

        auto inserted = cell_id_to_group_idx_.emplace(cell_id, -1);
        if (!inserted.second) {
            std::cerr << "Error: Duplicate cell_id '" << cell_id
                      << "' in cell groups file at line " << row << "." << std::endl;
            exit(1);
        }

        if (has_values) {
            if (tokens.size() < 3) {
                std::cerr << "Error: Cell groups file at line " << row << " is missing the 'value' column." << std::endl;
                exit(1);
            }
            try {
                cell_id_to_value_[cell_id] = std::stod(tokens[2]);
            } catch (...) {
                std::cerr << "Error: Cell groups file at line " << row << " has a non-numeric value '" << tokens[2] << "'." << std::endl;
                exit(1);
            }
        }

        auto git = group_id_to_idx.find(group);
        int gi;
        if (git == group_id_to_idx.end()) {
            gi = static_cast<int>(group_ids.size());
            group_id_to_idx.emplace(group, gi);
            group_ids.push_back(group);
        } else {
            gi = git->second;
        }
        inserted.first->second = gi;
    }

    n_groups = group_ids.size();
    f.close();

    if (n_groups == 0) {
        std::cerr << "Error: No groups found in cell groups file." << std::endl;
        exit(1);
    }

    std::cout << "Read " << format_with_commas(cell_id_to_group_idx_.size())
              << " cell-to-group assignments across " << n_groups
              << " groups from cell groups file." << std::endl;
}

void CellGroups::align_to_cells(const std::vector<std::string>& cell_ids) {

    if (n_groups == 0) {
        std::cerr << "Error: align_to_cells called before read_cell_groups." << std::endl;
        exit(1);
    }

    cell_to_group.assign(cell_ids.size(), -1);
    cells_per_group.assign(n_groups, std::vector<size_t>());

    size_t n_assigned = 0;
    for (size_t i = 0; i < cell_ids.size(); ++i) {
        auto it = cell_id_to_group_idx_.find(cell_ids[i]);
        if (it == cell_id_to_group_idx_.end()) {
            std::cerr << "Error: cell_id '" << cell_ids[i]
                      << "' is present in phenotype data but missing from cell groups file." << std::endl;
            exit(1);
        }
        int gi = it->second;
        cell_to_group[i] = gi;
        cells_per_group[gi].push_back(i);
        n_assigned++;
    }

    if (n_assigned != cell_id_to_group_idx_.size()) {
        std::cerr << "Warning: " << (cell_id_to_group_idx_.size() - n_assigned)
                  << " cell_id(s) in cell groups file are not present in phenotype data; ignoring."
                  << std::endl;
    }

    for (size_t gi = 0; gi < n_groups; ++gi) {
        if (cells_per_group[gi].empty()) {
            std::cerr << "Error: cell group '" << group_ids[gi]
                      << "' has no cells in the aligned phenotype data." << std::endl;
            exit(1);
        }
    }

    if (has_values) {
        group_values.resize(n_groups);
        for (size_t gi = 0; gi < n_groups; ++gi) {
            std::vector<double> vals;
            vals.reserve(cells_per_group[gi].size());
            for (size_t cell_idx : cells_per_group[gi]) {
                const std::string& cid = cell_ids[cell_idx];
                auto vit = cell_id_to_value_.find(cid);
                if (vit != cell_id_to_value_.end()) {
                    vals.push_back(vit->second);
                }
            }
            if (vals.empty()) {
                group_values[gi] = std::numeric_limits<double>::quiet_NaN();
            } else {
                std::sort(vals.begin(), vals.end());
                size_t mid = vals.size() / 2;
                group_values[gi] = (vals.size() % 2 == 0)
                    ? (vals[mid - 1] + vals[mid]) / 2.0
                    : vals[mid];
            }
        }
        cell_id_to_value_.clear();
    }
}

void GRM::read_grm() {
    std::ifstream file(grm_file);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open GRM file: " << grm_file << std::endl;
        exit(1);
    }

    std::string line;
    std::vector<std::string> tokens;

    if (std::getline(file, line)) {
        tokens = string_split(line, ",\t ");
        if (tokens.size() < 2 || tokens[0] != "sample_id") {
            std::cerr << "Error: Invalid header in GRM file. Expected 'sample_id' as the first column." << std::endl;
            exit(1);
        }
        n_samples = tokens.size() - 1;
        sample_ids = std::vector<std::string>(tokens.begin() + 1, tokens.end());
    }

    mat = Eigen::MatrixXd::Zero(n_samples, n_samples);

    size_t row = 0;
    while (std::getline(file, line)) {
        tokens = string_split(line, ",\t ");
        if (tokens.size() != n_samples + 1) {
            std::cerr << "Error: Inconsistent number of columns in GRM file at line " << row + 2 << std::endl;
            exit(1);
        }

        for (size_t col = 0; col < n_samples; ++col) {
            mat(row, col) = std::stod(tokens[col + 1]);
        }

        row++;
    }

    if (row != n_samples) {
        std::cerr << "Error: Number of rows does not match number of samples in GRM file." << std::endl;
        exit(1);
    }

    file.close();

    std::cout << "Read GRM with " << format_with_commas(n_samples) << " samples." << std::endl;
}

void GRM::slice_samples(std::vector<std::string>& sample_ids) {

    Eigen::VectorXi ind;
    ind.resize(sample_ids.size());
    for (size_t i = 0; i < sample_ids.size(); ++i) {
        auto it = std::find(this->sample_ids.begin(), this->sample_ids.end(), sample_ids[i]);
        if (it != this->sample_ids.end()) {
            ind(i) = std::distance(this->sample_ids.begin(), it);
        } else {
            std::cerr << "Error: Sample ID " << sample_ids[i] << " not found in GRM file." << std::endl;
            exit(1); 
            return;
        }
    }
    Eigen::MatrixXd sliced_mat(ind.size(), ind.size());
    for (int i = 0; i < ind.size(); ++i) {
        for (int j = 0; j < ind.size(); ++j) {
            sliced_mat(i, j) = mat(ind(i), ind(j));
        }
    }
    this->mat = sliced_mat;

    this->sample_ids = sample_ids;
    n_samples = sample_ids.size();
}

void OffsetData::read_offset_data(const std::string& data_type) {

    std::ifstream f(file);
    if (!f.is_open()) {
        std::cerr << "Error: Unable to open offset file: " << file << std::endl;
        exit(1);
    }

    offset_data_type = data_type;
    key_to_offset_.clear();

    std::string line;
    if (!std::getline(f, line)) {
        std::cerr << "Error: offset file is empty: " << file << std::endl;
        exit(1);
    }
    remove_carriage_return(line);
    std::vector<std::string> tokens = string_split(line, ",\t ");

    const bool is_sc = (data_type == "single-cell");
    if (is_sc) {
        if (tokens.size() < 3 || tokens[0] != "sample_id" || tokens[1] != "cell_id" || tokens[2] != "offset") {
            std::cerr << "Error: Invalid header in offset file for single-cell data. "
                      << "Expected 'sample_id', 'cell_id', 'offset'." << std::endl;
            exit(1);
        }
    } else {
        if (tokens.size() < 2 || tokens[0] != "sample_id" || tokens[1] != "offset") {
            std::cerr << "Error: Invalid header in offset file for bulk data. "
                      << "Expected 'sample_id', 'offset'." << std::endl;
            exit(1);
        }
    }

    size_t row = 1;
    while (std::getline(f, line)) {
        row++;
        remove_carriage_return(line);
        if (line.empty()) {
            continue;
        }
        tokens = string_split(line, ",\t ");

        std::string key;
        std::string offset_str;
        if (is_sc) {
            if (tokens.size() < 3) {
                std::cerr << "Error: Offset file at line " << row
                          << " has fewer than 3 columns." << std::endl;
                exit(1);
            }
            key = tokens[1];
            offset_str = tokens[2];
        } else {
            if (tokens.size() < 2) {
                std::cerr << "Error: Offset file at line " << row
                          << " has fewer than 2 columns." << std::endl;
                exit(1);
            }
            key = tokens[0];
            offset_str = tokens[1];
        }

        double value;
        try {
            value = std::stod(offset_str);
        } catch (...) {
            std::cerr << "Error: Offset file at line " << row
                      << " has a non-numeric offset '" << offset_str << "'." << std::endl;
            exit(1);
        }

        auto inserted = key_to_offset_.emplace(key, value);
        if (!inserted.second) {
            if (is_sc) {
                std::cerr << "Error: Duplicate cell_id '" << key
                          << "' in offset file at line " << row << "." << std::endl;
            } else {
                std::cerr << "Error: Duplicate sample_id '" << key
                          << "' in offset file at line " << row << "." << std::endl;
            }
            exit(1);
        }
    }

    f.close();

    if (key_to_offset_.empty()) {
        std::cerr << "Error: No offsets found in offset file." << std::endl;
        exit(1);
    }

    std::cout << "Read " << format_with_commas(key_to_offset_.size())
              << " offsets from offset file." << std::endl;
}

Eigen::VectorXd OffsetData::align_to_samples(const std::vector<std::string>& sample_ids) {

    Eigen::VectorXd out(static_cast<Eigen::Index>(sample_ids.size()));
    size_t n_assigned = 0;
    for (size_t i = 0; i < sample_ids.size(); ++i) {
        auto it = key_to_offset_.find(sample_ids[i]);
        if (it == key_to_offset_.end()) {
            std::cerr << "Error: sample_id '" << sample_ids[i]
                      << "' is present in phenotype data but missing from offset file." << std::endl;
            exit(1);
        }
        out(static_cast<Eigen::Index>(i)) = it->second;
        n_assigned++;
    }

    if (n_assigned != key_to_offset_.size()) {
        std::cerr << "Warning: " << (key_to_offset_.size() - n_assigned)
                  << " sample_id(s) in offset file are not present in phenotype data; ignoring."
                  << std::endl;
    }

    return out;
}

Eigen::VectorXd OffsetData::align_to_cells(const std::vector<std::string>& cell_ids) {

    Eigen::VectorXd out(static_cast<Eigen::Index>(cell_ids.size()));
    size_t n_assigned = 0;
    for (size_t i = 0; i < cell_ids.size(); ++i) {
        auto it = key_to_offset_.find(cell_ids[i]);
        if (it == key_to_offset_.end()) {
            std::cerr << "Error: cell_id '" << cell_ids[i]
                      << "' is present in phenotype data but missing from offset file." << std::endl;
            exit(1);
        }
        out(static_cast<Eigen::Index>(i)) = it->second;
        n_assigned++;
    }

    if (n_assigned != key_to_offset_.size()) {
        std::cerr << "Warning: " << (key_to_offset_.size() - n_assigned)
                  << " cell_id(s) in offset file are not present in phenotype data; ignoring."
                  << std::endl;
    }

    return out;
}

void NCellsData::read_n_cells_data() {

    std::ifstream f(file);
    if (!f.is_open()) {
        std::cerr << "Error: Unable to open n-cells file: " << file << std::endl;
        exit(1);
    }

    key_to_n_cells_.clear();

    std::string line;
    if (!std::getline(f, line)) {
        std::cerr << "Error: n-cells file is empty: " << file << std::endl;
        exit(1);
    }
    remove_carriage_return(line);
    std::vector<std::string> tokens = string_split(line, ",\t ");

    if (tokens.size() < 2 || tokens[0] != "sample_id" || tokens[1] != "n_cells") {
        std::cerr << "Error: Invalid header in n-cells file. "
                  << "Expected 'sample_id', 'n_cells'." << std::endl;
        exit(1);
    }

    size_t row = 1;
    while (std::getline(f, line)) {
        row++;
        remove_carriage_return(line);
        if (line.empty()) {
            continue;
        }
        tokens = string_split(line, ",\t ");

        if (tokens.size() < 2) {
            std::cerr << "Error: n-cells file at line " << row
                      << " has fewer than 2 columns." << std::endl;
            exit(1);
        }

        double value;
        try {
            value = std::stod(tokens[1]);
        } catch (...) {
            std::cerr << "Error: n-cells file at line " << row
                      << " has a non-numeric n_cells '" << tokens[1] << "'." << std::endl;
            exit(1);
        }

        if (value <= 0.0) {
            std::cerr << "Error: n-cells file at line " << row
                      << " has a non-positive n_cells '" << tokens[1] << "'." << std::endl;
            exit(1);
        }

        auto inserted = key_to_n_cells_.emplace(tokens[0], value);
        if (!inserted.second) {
            std::cerr << "Error: Duplicate sample_id '" << tokens[0]
                      << "' in n-cells file at line " << row << "." << std::endl;
            exit(1);
        }
    }

    f.close();

    if (key_to_n_cells_.empty()) {
        std::cerr << "Error: No n_cells values found in n-cells file." << std::endl;
        exit(1);
    }

    std::cout << "Read " << format_with_commas(key_to_n_cells_.size())
              << " n_cells values from n-cells file." << std::endl;
}

Eigen::VectorXd NCellsData::align_to_samples(const std::vector<std::string>& sample_ids) {

    Eigen::VectorXd out(static_cast<Eigen::Index>(sample_ids.size()));
    size_t n_assigned = 0;
    for (size_t i = 0; i < sample_ids.size(); ++i) {
        auto it = key_to_n_cells_.find(sample_ids[i]);
        if (it == key_to_n_cells_.end()) {
            std::cerr << "Error: sample_id '" << sample_ids[i]
                      << "' is present in phenotype data but missing from n-cells file." << std::endl;
            exit(1);
        }
        out(static_cast<Eigen::Index>(i)) = it->second;
        n_assigned++;
    }

    if (n_assigned != key_to_n_cells_.size()) {
        std::cerr << "Warning: " << (key_to_n_cells_.size() - n_assigned)
                  << " sample_id(s) in n-cells file are not present in phenotype data; ignoring."
                  << std::endl;
    }

    return out;
}

Eigen::VectorXd donor_cum_ns(const Eigen::VectorXd& ns) {
    Eigen::VectorXd cum = Eigen::VectorXd::Zero(ns.size());
    for (Eigen::Index i = 1; i < ns.size(); ++i) {
        cum(i) = cum(i - 1) + ns(i - 1);
    }
    return cum;
}

bool covariates_constant_within_donor(
    const Eigen::MatrixXd& X,
    const Eigen::VectorXd& ns,
    const Eigen::VectorXd& cum
) {
    for (Eigen::Index i = 0; i < ns.size(); ++i) {
        const Eigen::Index start = static_cast<Eigen::Index>(cum(i));
        const Eigen::Index n_i = static_cast<Eigen::Index>(ns(i));
        if (n_i <= 1) {
            continue;
        }
        const auto x0 = X.row(start);
        for (Eigen::Index j = 1; j < n_i; ++j) {
            if ((X.row(start + j) - x0).cwiseAbs().maxCoeff() > 1e-12) {
                return false;
            }
        }
    }
    return true;
}

Eigen::MatrixXd donor_covariates(
    const Eigen::MatrixXd& X,
    const Eigen::VectorXd& ns,
    const Eigen::VectorXd& cum
) {
    Eigen::MatrixXd X_d(ns.size(), X.cols());
    for (Eigen::Index i = 0; i < ns.size(); ++i) {
        X_d.row(i) = X.row(static_cast<Eigen::Index>(cum(i)));
    }
    return X_d;
}

Eigen::VectorXd donor_offsets(
    const Eigen::VectorXd& offset,
    const Eigen::VectorXd& ns,
    const Eigen::VectorXd& cum
) {
    Eigen::VectorXd out(ns.size());
    for (Eigen::Index i = 0; i < ns.size(); ++i) {
        const Eigen::Index start = static_cast<Eigen::Index>(cum(i));
        const Eigen::Index n_i = static_cast<Eigen::Index>(ns(i));
        const auto off_i = offset.segment(start, n_i);
        const double m = off_i.maxCoeff();
        out(i) = m + std::log((off_i.array() - m).exp().sum());
    }
    return out;
}

Eigen::VectorXd donor_totals(
    const Eigen::VectorXd& y,
    const Eigen::VectorXd& ns,
    const Eigen::VectorXd& cum
) {
    Eigen::VectorXd out(ns.size());
    for (Eigen::Index i = 0; i < ns.size(); ++i) {
        const Eigen::Index start = static_cast<Eigen::Index>(cum(i));
        const Eigen::Index n_i = static_cast<Eigen::Index>(ns(i));
        out(i) = y.segment(start, n_i).sum();
    }
    return out;
}

void discretise_sc_by_interaction(
    PhenoData& pheno_data,
    CovData& cov_data,
    int interaction_ind,
    int cells_per_bin
) {
    if (pheno_data.cell_counts.size() != cov_data.cell_counts.size() ||
        pheno_data.sample_ids.size() != cov_data.sample_ids.size() ||
        pheno_data.n_cells != cov_data.n_cells ||
        pheno_data.sc_data.rows() != cov_data.sc_data.rows()) {
        std::cerr << "Error: phenotype and covariate single-cell layouts do not match for discretisation."
                  << std::endl;
        exit(1);
    }
    if (pheno_data.offset.size() != static_cast<Eigen::Index>(pheno_data.n_cells)) {
        std::cerr << "Error: --discretise-cells requires cell-level offsets." << std::endl;
        exit(1);
    }
    if (cells_per_bin < 1) {
        std::cerr << "Error: --discretise-cells must be >= 1 when enabled." << std::endl;
        exit(1);
    }
    if (interaction_ind < 0 ||
        interaction_ind >= static_cast<int>(cov_data.sc_data.cols())) {
        std::cerr << "Error: interaction covariate index out of range for discretisation." << std::endl;
        exit(1);
    }

    constexpr int k_g_min = 2;
    constexpr int k_g_max = 50;

    const size_t n_donors = pheno_data.cell_counts.size();
    const Eigen::Index n_pheno = pheno_data.sc_data.cols();
    const Eigen::Index n_cov = cov_data.sc_data.cols();

    std::vector<Eigen::RowVectorXd> new_pheno_rows;
    std::vector<Eigen::RowVectorXd> new_cov_rows;
    std::vector<double> new_offsets;
    std::vector<std::string> new_cell_ids;
    std::vector<int> new_cell_counts(n_donors, 0);
    new_pheno_rows.reserve(pheno_data.n_cells);
    new_cov_rows.reserve(static_cast<size_t>(pheno_data.n_cells));
    new_offsets.reserve(pheno_data.n_cells);
    new_cell_ids.reserve(pheno_data.n_cells);

    Eigen::Index cell_row = 0;
    for (size_t d = 0; d < n_donors; ++d) {
        const int n_i = pheno_data.cell_counts[d];
        if (n_i != cov_data.cell_counts[d]) {
            std::cerr << "Error: donor cell counts differ between phenotype and covariate data "
                      << "during discretisation." << std::endl;
            exit(1);
        }
        if (n_i <= 0) {
            continue;
        }

        // Target ~cells_per_bin cells per quantile bin; clip bin count to [2, 50]
        // and never above the donor's cell count.
        int n_groups = n_i / cells_per_bin;
        if (n_groups < k_g_min) {
            n_groups = k_g_min;
        }
        if (n_groups > k_g_max) {
            n_groups = k_g_max;
        }
        if (n_groups > n_i) {
            n_groups = n_i;
        }

        Eigen::VectorXd x_d = cov_data.sc_data.col(interaction_ind).segment(cell_row, n_i);
        Eigen::VectorXi bins = assign_quantile_groups(x_d, n_groups);

        std::map<int, std::vector<Eigen::Index>> cells_by_bin;
        for (Eigen::Index j = 0; j < n_i; ++j) {
            cells_by_bin[bins(j)].push_back(j);
        }

        for (const auto& entry : cells_by_bin) {
            const int bin = entry.first;
            const std::vector<Eigen::Index>& members = entry.second;
            const Eigen::Index n_bin = static_cast<Eigen::Index>(members.size());

            Eigen::RowVectorXd y_sum = Eigen::RowVectorXd::Zero(n_pheno);
            Eigen::RowVectorXd x_wsum = Eigen::RowVectorXd::Zero(n_cov);
            double off_max = -std::numeric_limits<double>::infinity();
            for (Eigen::Index m = 0; m < n_bin; ++m) {
                const Eigen::Index src = cell_row + members[static_cast<size_t>(m)];
                y_sum += pheno_data.sc_data.row(src);
                off_max = std::max(off_max, pheno_data.offset(src));
            }

            // Offset-weighted covariate means approximate the continuous-cell
            // design under varying depth; counts stay summed, offset is log-sum-exp.
            double w_sum = 0.0;
            for (Eigen::Index m = 0; m < n_bin; ++m) {
                const Eigen::Index src = cell_row + members[static_cast<size_t>(m)];
                const double w = std::exp(pheno_data.offset(src) - off_max);
                w_sum += w;
                x_wsum += w * cov_data.sc_data.row(src);
            }

            new_pheno_rows.push_back(y_sum);
            new_cov_rows.push_back(x_wsum / w_sum);
            new_offsets.push_back(off_max + std::log(w_sum));
            new_cell_ids.push_back(
                "quantile_group_" + pheno_data.sample_ids[d] + "_q" + std::to_string(bin + 1)
            );
            new_cell_counts[d] += 1;
        }

        cell_row += n_i;
    }

    const size_t n_meta = new_pheno_rows.size();
    if (n_meta < 2) {
        std::cerr << "Error: discretisation produced fewer than 2 quantile groups." << std::endl;
        exit(1);
    }

    Eigen::MatrixXd new_pheno(static_cast<Eigen::Index>(n_meta), n_pheno);
    Eigen::MatrixXd new_cov(static_cast<Eigen::Index>(n_meta), n_cov);
    Eigen::VectorXd new_offset(static_cast<Eigen::Index>(n_meta));
    for (size_t i = 0; i < n_meta; ++i) {
        new_pheno.row(static_cast<Eigen::Index>(i)) = new_pheno_rows[i];
        new_cov.row(static_cast<Eigen::Index>(i)) = new_cov_rows[i];
        new_offset(static_cast<Eigen::Index>(i)) = new_offsets[i];
    }

    pheno_data.sc_data = new_pheno;
    pheno_data.offset = new_offset;
    pheno_data.cell_ids = new_cell_ids;
    pheno_data.cell_counts = new_cell_counts;
    pheno_data.n_cells = n_meta;

    cov_data.sc_data = new_cov;
    cov_data.cell_ids = new_cell_ids;
    cov_data.cell_counts = new_cell_counts;
    cov_data.n_cells = n_meta;
}

Eigen::VectorXd library_size_offset(const Eigen::MatrixXd& Y) {
    Eigen::VectorXd offset(Y.rows());
    for (Eigen::Index i = 0; i < Y.rows(); ++i) {
        const double sum = Y.row(i).sum();
        offset(i) = (sum <= 0.0) ? 0.0 : std::log(sum);
    }
    return offset;
}
