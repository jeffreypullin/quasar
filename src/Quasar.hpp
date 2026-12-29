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

#ifndef QUASAR_H
#define QUASAR_H

#include <stdexcept>
#include <algorithm>
#include <vector>
#include <string>

#include "Geno.hpp"
#include "Data.hpp"

#include "Eigen/Dense"
#include "Eigen/Sparse"
#include "Eigen/StdVector"
#include "cxxopts.hpp"

struct Params {

    std::string plink_prefix;
    std::string grm_file;
    std::string cov_file;
    std::string bed_file;
    std::string sc_pheno_file;
    std::string anno_file;
    std::string resid_file;
    std::string fit_file;
    std::string cell_groups_file;
    std::string offset_file;
    std::string n_cells_file;

    std::string interaction_cov;
    std::vector<std::string> interaction_covs;
    bool do_interaction = false;

    std::string mode; 
    std::string model;
    std::string data_type;
    int window_size = 1000000;
    int min_mac = 1;
    double min_maf = 0.05;
    double spa_cutoff = 2.0;
    bool use_apl = false;
    bool use_quant_res = false;
    int pheno_chr;
    std::string pheno_ids_file;
    std::string pheno_ids;
    std::vector<std::string> pheno_id_list;

    std::string region;
    bool use_region = false;
    int region_chr = 0;
    int region_start = 0;
    int region_end = 0;

    std::string out;
    bool verbose = false;
    bool ablate_donor_acceleration = false;
    bool ablate_donor_totals = false;
    bool ablate_interaction_sq = false;
    int discretise_cells = 0;
    bool use_max_pvalue = false;
    double max_pvalue = 1.0;

    bool permutation = false;
    int n_perm = 10;
    unsigned long long seed = 1;
    std::string perm_suffix;
};

#endif