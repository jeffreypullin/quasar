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

#include "ScoreTest.hpp"
#include "Saddlepoint.hpp"

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <numeric>
#include <algorithm>
#include <limits>
#include <cmath>
#include <Eigen/Eigenvalues>

void score_test(Params& params, ModelFit& model_fit, GenoData& geno_data, PhenoData& pheno_data, CovData& cov_data, CellGroups& cell_groups) {

    std::string model = params.model;
    std::string mode = params.mode;
    const size_t n_int = params.interaction_covs.size();
    const size_t m_int = n_int + 1;

    Eigen::MatrixXd& G = geno_data.genotype_matrix;
    // This X is only used in the case of bulk data.
    Eigen::MatrixXd& X = cov_data.data;
    Eigen::MatrixXd& Y = pheno_data.data;

    int n_samples = X.rows();
    int n_cov = X.cols();
    size_t n_snps = geno_data.n_snps;

    bool use_cell_groups = cell_groups.n_groups > 0;
    std::vector<double> group_linear_scores;
    if (use_cell_groups && cell_groups.has_values) {
        group_linear_scores = make_group_linear_scores_values(cell_groups.group_values);
    }

    std::ofstream variant_file(params.out + "-quasar-" + mode + "-variant" + params.perm_suffix + ".txt");
    std::string variant_header_line = make_variant_header_line(params, use_cell_groups ? cell_groups.group_ids : std::vector<std::string>{}, use_cell_groups && cell_groups.has_values);
    variant_file << variant_header_line;
    size_t n_variants = 0;

    std::ofstream region_file;
    if (mode == "cis") {
        region_file.open(params.out + "-quasar-cis-region" + params.perm_suffix + ".txt");
        region_file << make_region_header_line(params, use_cell_groups ? cell_groups.group_ids : std::vector<std::string>{}, use_cell_groups && cell_groups.has_values);
    }

    Eigen::MatrixXd X_d;
    std::vector<Eigen::MatrixXd> group_X_d;
    if (params.data_type == "single-cell" && model == "p_glmm_sc" && !params.do_interaction) {
        Eigen::VectorXd ns(static_cast<Eigen::Index>(pheno_data.cell_counts.size()));
        for (size_t j = 0; j < pheno_data.cell_counts.size(); ++j) {
            ns(static_cast<Eigen::Index>(j)) = static_cast<double>(pheno_data.cell_counts[j]);
        }
        X_d = between_donor_columns(donor_mean_covariates(cov_data.sc_data, ns));
        if (use_cell_groups) {
            group_X_d = group_donor_mean_covariates(
                cov_data.sc_data,
                ns,
                cell_groups.cell_to_group,
                cell_groups.n_groups
            );
        }
    }

    // Iterate over features.
    for (size_t i = 0; i < pheno_data.n_pheno; ++i) {

        std::vector<double> main_pvals;
        std::vector<std::vector<double>> int_pvals(n_int);
        std::vector<double> int_acat_pvals;
        std::vector<std::vector<double>> group_pvals_cis(use_cell_groups ? cell_groups.n_groups : 0);
        std::vector<double> group_het_pvals_cis;
        std::vector<double> group_linear_pvals_cis;
        std::vector<double> group_combined_pvals_cis;

        bool mode_trans = mode == "trans";

        int cis_window_start = 0;
        int cis_window_end = 0;
        int chrom = 0;
        if (mode == "cis" || mode_trans) {
            cis_window_start = pheno_data.window_start[i];
            cis_window_end = pheno_data.window_end[i];
            chrom = pheno_data.chrom[i];
        }

        int window_start, window_end, window_n;
        if (mode == "cis") {
            window_start = cis_window_start;
            window_end = cis_window_end; 
            window_n = pheno_data.window_n[i];
        } else {
            window_start = 0;
            window_end = n_snps;
            window_n = n_snps;
        }
       
        const Eigen::MatrixXd& G_slice = G.middleCols(window_start, window_n);

        if (params.verbose) {
            if (mode == "cis") {
                std::cout << "Processing " << window_n << 
                    " SNPs for " << pheno_data.pheno_ids[i] <<
                    " in region: " << geno_data.chrom[window_start] <<
                    ":" << geno_data.pos[window_start] <<
                    "-" <<  geno_data.pos[window_end] << std::endl;
            } else {
                std::cout << "Processing SNPs for " << pheno_data.pheno_ids[i] << std::endl;
            }
        }

        const double y_col_sqnorm = Y.col(i).squaredNorm();
        double sigma2 = y_col_sqnorm / (n_samples - n_cov);
        Eigen::VectorXd w;
        if (model == "lm" || model == "lmm") {
            w = Eigen::VectorXd::Ones(n_samples);
        } else {
            w = model_fit.W.row(i);
        }

        Eigen::MatrixXd XtWX_inv, Xt, XtX_inv, XtWZ;
        Eigen::MatrixXd ZtSigma_invX, XtSigma_invX_inv;
        Eigen::VectorXd Xty_res, XtWX_inv_Xty_res, ZtSigma_invZ_diag;
        Eigen::MatrixXd ZtASigma_invAZ, ZtAy_res;
        std::vector<Eigen::MatrixXd> ZtAkSigma_invX, XtWAkZ;
        Eigen::MatrixXd XtW_d;
        Eigen::MatrixXd XtWX_inv_d;
        Eigen::VectorXd XtWX_inv_Xty_d;
        Eigen::MatrixXd Xtz_d;
        Eigen::MatrixXd XtZX_inv_d;
        std::vector<Eigen::MatrixXd> group_XtW;
        std::vector<Eigen::MatrixXd> group_XtWX_inv;
        std::vector<Eigen::VectorXd> group_XtWX_inv_Xty;
        std::vector<Eigen::MatrixXd> group_Xtz;
        std::vector<Eigen::MatrixXd> group_XtZX_inv;
        if (params.data_type != "single-cell" && model != "p_glmm_id") {
            XtWX_inv = (X.transpose() * w.asDiagonal() * X).inverse();
            XtX_inv = (X.transpose() * X).inverse();
            Xt = X.transpose();
        } else {
            XtWZ = model_fit.XtWZ_vec[i];
            XtWX_inv = model_fit.XtWX_inv_vec[i];
            Xty_res = model_fit.Xty_res_vec[i];
            XtWX_inv_Xty_res = XtWX_inv * Xty_res;
            if (model == "p_glmm_sc" || model == "lmm_sc" || model == "p_glmm_id") {
                ZtSigma_invZ_diag = model_fit.ZtSigma_invZ_diag_vec[i];
                ZtSigma_invX = model_fit.ZtSigma_invX_vec[i];
                XtSigma_invX_inv = model_fit.XtSigma_invX_inv_vec[i];
                if (params.do_interaction) {
                    ZtASigma_invAZ = model_fit.ZtASigma_invAZ_vec[i];
                    ZtAkSigma_invX = model_fit.ZtAkSigma_invX_vec[i];
                    ZtAy_res = model_fit.ZtAy_res_vec[i];
                    XtWAkZ = model_fit.XtWAkZ_vec[i];
                } else if (model == "p_glmm_sc") {
                    XtW_d = X_d.transpose() * w.asDiagonal();
                    XtWX_inv_d = (XtW_d * X_d).inverse();
                    XtWX_inv_Xty_d = XtWX_inv_d * (X_d.transpose() * Y.col(i));
                    Xtz_d = X_d.transpose() * ZtSigma_invZ_diag.asDiagonal();
                    XtZX_inv_d = (Xtz_d * X_d).inverse();
                    if (use_cell_groups) {
                        const size_t n_groups = cell_groups.n_groups;
                        group_XtW.resize(n_groups);
                        group_XtWX_inv.resize(n_groups);
                        group_XtWX_inv_Xty.resize(n_groups);
                        group_Xtz.resize(n_groups);
                        group_XtZX_inv.resize(n_groups);
                        for (size_t gi = 0; gi < n_groups; ++gi) {
                            if (!model_fit.glmm_converged_g_vec[i][gi]) {
                                continue;
                            }
                            const Eigen::MatrixXd& Xg = group_X_d[gi];
                            const Eigen::VectorXd& mu_g = model_fit.mu_out_g_vec[i][gi];
                            const Eigen::VectorXd& y_g = model_fit.y_out_g_vec[i][gi];
                            const Eigen::VectorXd& z_g = model_fit.ZtSigma_invZ_diag_g_vec[i][gi];
                            group_XtW[gi] = Xg.transpose() * mu_g.asDiagonal();
                            group_XtWX_inv[gi] = (group_XtW[gi] * Xg).inverse();
                            group_XtWX_inv_Xty[gi] = group_XtWX_inv[gi] * (Xg.transpose() * y_g);
                            group_Xtz[gi] = Xg.transpose() * z_g.asDiagonal();
                            group_XtZX_inv[gi] = (group_Xtz[gi] * Xg).inverse();
                        }
                    }
                }
            }
        }

        Eigen::VectorXd g_s(n_samples);
        Eigen::VectorXd g(n_samples);

        std::vector<std::string> variant_lines;
        bool non_converged_gene = false;
        
        // Iterate over SNPs in the window.
        for (int k = window_start; k < window_end; ++k) {
            
            // Index into G_slice from 0 to window_n.
            int slice_ind = k - window_start; 

            std::stringstream variant_line;
            double u = 0.0, v = 0.0, gtg = 0.0;
            double main_beta, main_se, main_zscore, main_pval_snp;
            const double nan_val = std::numeric_limits<double>::quiet_NaN();
            std::vector<double> int_beta(n_int, nan_val);
            std::vector<double> int_se(n_int, nan_val);
            std::vector<double> int_zscore(n_int, nan_val);
            std::vector<double> int_pval_snp(n_int, nan_val);
            double int_acat_snp = nan_val;

            std::vector<double> group_betas;
            std::vector<double> group_ses;
            std::vector<double> group_pvals;
            WeightedTrendResult group_linear_result{std::numeric_limits<double>::quiet_NaN(),
                                                    std::numeric_limits<double>::quiet_NaN(),
                                                    std::numeric_limits<double>::quiet_NaN()};
            double group_acat_pvalue = std::numeric_limits<double>::quiet_NaN();
            CochranQResult het_result{std::numeric_limits<double>::quiet_NaN(),
                                      std::numeric_limits<double>::quiet_NaN(),
                                      0};
            if (use_cell_groups) {
                group_betas.assign(cell_groups.n_groups, std::numeric_limits<double>::quiet_NaN());
                group_ses.assign(cell_groups.n_groups, std::numeric_limits<double>::quiet_NaN());
                group_pvals.assign(cell_groups.n_groups, std::numeric_limits<double>::quiet_NaN());
            }

            // Exclude variants in the cis window when in trans mode.
            if (mode_trans && chrom == geno_data.chrom[k] && k < cis_window_end && k > cis_window_start) {
                continue;
            }

            g = G_slice.col(slice_ind);
            bool model_converged = false;
            if (is_glmm(model)) {
                model_converged = model_fit.glmm_converged[i];
            } else if (model == "lmm_sc" && params.do_interaction) {
                model_converged = model_fit.lmm_converged[i];
            } else if (model == "p_glm" || model == "nb_glm") {
                model_converged = model_fit.glm_converged[i];
            } else {
                model_converged = true;
            }

            if (geno_data.mac[k] < params.min_mac || !model_converged) {

                main_beta = main_se = main_zscore = main_pval_snp = std::numeric_limits<double>::quiet_NaN();
                std::fill(int_beta.begin(), int_beta.end(), nan_val);
                std::fill(int_se.begin(), int_se.end(), nan_val);
                std::fill(int_zscore.begin(), int_zscore.end(), nan_val);
                std::fill(int_pval_snp.begin(), int_pval_snp.end(), nan_val);
                if (use_cell_groups) {
                    std::fill(group_betas.begin(), group_betas.end(), std::numeric_limits<double>::quiet_NaN());
                    std::fill(group_ses.begin(), group_ses.end(), std::numeric_limits<double>::quiet_NaN());
                    std::fill(group_pvals.begin(), group_pvals.end(), std::numeric_limits<double>::quiet_NaN());
                }

            } else if (!params.do_interaction) {

                Eigen::VectorXd spa_genotype;

                if (params.data_type == "bulk" && model != "p_glmm_id") {
                    g_s = g - X * (XtWX_inv * (Xt * g.cwiseProduct(w)));
                    u = g_s.cwiseProduct(w).dot(Y.col(i));
                    gtg = g_s.cwiseProduct(w).dot(g_s);
                    v = gtg;
                    if (model == "lmm" || (model == "nb_glm" && params.use_quant_res)) {
                        v *= sigma2;
                    } else if (is_glmm(model)) {
                        v *= model_fit.tr[i];
                    }
                    if (is_poisson_glmm(model)) {
                        spa_genotype = g_s;
                    }
                } else if (model == "p_glmm_sc") {

                    Eigen::VectorXd t = XtW_d * g;
                    u = g.dot(Y.col(i)) - t.dot(XtWX_inv_Xty_d);
                    Eigen::VectorXd t_z = Xtz_d * g;
                    v = g.cwiseProduct(ZtSigma_invZ_diag).dot(g) - t_z.dot(XtZX_inv_d * t_z);
                    spa_genotype = g - X_d * (XtWX_inv_d * t);

                } else if (model == "lmm_sc") {

                    Eigen::VectorXd t = XtWZ * g;
                    u = g.dot(Y.col(i)) - t.dot(XtWX_inv_Xty_res);
                    Eigen::VectorXd t_p = ZtSigma_invX.transpose() * g;
                    v = g.cwiseProduct(ZtSigma_invZ_diag).dot(g) - t_p.dot(XtSigma_invX_inv * t_p);

                } else if (model == "p_glmm_id") {

                    Eigen::VectorXd t = XtWZ * g;
                    u = g.dot(Y.col(i)) - t.dot(XtWX_inv_Xty_res);
                    Eigen::VectorXd t_p = ZtSigma_invX.transpose() * g;
                    v = g.cwiseProduct(ZtSigma_invZ_diag).dot(g) - t_p.dot(XtSigma_invX_inv * t_p);
                    spa_genotype = g - X * (XtWX_inv * t);

                }

                if (v > 0) {
                    main_beta = u / v;
                    main_se = 1 / std::sqrt(v);
                    main_zscore = main_beta / main_se;

                    if (model == "lm") {
                        const double df = n_samples - n_cov - 1;
                        const double s = (df + 1 - main_zscore * main_zscore) / df;
                        main_se = std::sqrt(s / v);
                        main_zscore = main_beta / main_se;
                        main_pval_snp = 2 * pt(std::abs(main_zscore), df, false);
                    } else {
                        main_pval_snp = 2 * pnorm(std::abs(main_zscore), false);
                        if (is_poisson_glmm(model)) {
                            const double normal_pval = main_pval_snp;
                            main_pval_snp = poisson_saddlepoint_pvalue(
                                w,
                                spa_genotype,
                                u,
                                v,
                                normal_pval,
                                params.spa_cutoff
                            );
                            if (main_pval_snp != normal_pval) {
                                const double z = qnorm(main_pval_snp / 2.0, false);
                                main_se = std::abs(main_beta) / z;
                                main_zscore = main_beta / main_se;
                            }
                        }
                    }
                } else {
                    main_beta = main_se = main_zscore = main_pval_snp = nan_val;
                }

                if (mode == "cis") {
                    main_pvals.push_back(main_pval_snp);
                }

                if (use_cell_groups) {
                    for (size_t gi = 0; gi < cell_groups.n_groups; ++gi) {
                        if (!model_fit.glmm_converged_g_vec[i][gi]) {
                            group_betas[gi] = group_ses[gi] = group_pvals[gi] = std::numeric_limits<double>::quiet_NaN();
                            continue;
                        }

                        const Eigen::VectorXd& y_g_donor = model_fit.y_out_g_vec[i][gi];
                        const Eigen::VectorXd& ZtSigma_invZ_diag_g = model_fit.ZtSigma_invZ_diag_g_vec[i][gi];

                        Eigen::VectorXd t_g = group_XtW[gi] * g;
                        double u_g = g.dot(y_g_donor) - t_g.dot(group_XtWX_inv_Xty[gi]);
                        Eigen::VectorXd t_z_g = group_Xtz[gi] * g;
                        double v_g = g.cwiseProduct(ZtSigma_invZ_diag_g).dot(g) - t_z_g.dot(group_XtZX_inv[gi] * t_z_g);

                        if (v_g <= 0.0 || std::isnan(v_g)) {
                            group_betas[gi] = group_ses[gi] = group_pvals[gi] = std::numeric_limits<double>::quiet_NaN();
                        } else {
                            double beta_g = u_g / v_g;
                            double se_g = 1.0 / std::sqrt(v_g);
                            group_betas[gi] = beta_g;
                            group_ses[gi] = se_g;
                            const Eigen::VectorXd& mu_g = model_fit.mu_out_g_vec[i][gi];
                            Eigen::VectorXd spa_genotype_g = g - group_X_d[gi] * (group_XtWX_inv[gi] * t_g);
                            const double normal_pval_g = 2 * pnorm(std::abs(beta_g / se_g), false);
                            group_pvals[gi] = poisson_saddlepoint_pvalue(
                                mu_g,
                                spa_genotype_g,
                                u_g,
                                v_g,
                                normal_pval_g,
                                params.spa_cutoff
                            );
                            if (group_pvals[gi] != normal_pval_g) {
                                const double z_g = qnorm(group_pvals[gi] / 2.0, false);
                                group_ses[gi] = std::abs(beta_g) / z_g;
                            }
                        }
                    }
                    het_result = compute_cochran_q(group_betas, group_ses);
                    if (cell_groups.has_values) {
                        group_linear_result = compute_weighted_trend(group_betas, group_ses, group_linear_scores);
                        group_acat_pvalue = ACAT({
                            group_linear_result.pvalue,
                            het_result.pvalue
                        });
                    }

                    if (mode == "cis") {
                        for (size_t gi = 0; gi < cell_groups.n_groups; ++gi) {
                            group_pvals_cis[gi].push_back(group_pvals[gi]);
                        }
                        group_het_pvals_cis.push_back(het_result.pvalue);
                        if (cell_groups.has_values) {
                            group_linear_pvals_cis.push_back(group_linear_result.pvalue);
                            group_combined_pvals_cis.push_back(group_acat_pvalue);
                        }
                    }
                }

            } else {
                if (params.data_type == "bulk") {
                    Eigen::MatrixXd Z(g.size(), static_cast<Eigen::Index>(m_int));
                    Z.col(0) = g - X * (XtX_inv * (Xt * g));
                    for (size_t ik = 0; ik < n_int; ++ik) {
                        Eigen::VectorXd g_int_raw = X.col(cov_data.interaction_inds[ik]).cwiseProduct(g);
                        Z.col(static_cast<Eigen::Index>(ik + 1)) =
                            g_int_raw - X * (XtX_inv * (Xt * g_int_raw));
                    }

                    Eigen::MatrixXd ZtZ = Z.transpose() * Z;
                    Eigen::VectorXd ZtY = Z.transpose() * Y.col(i);
                    Eigen::VectorXd beta = ZtZ.ldlt().solve(ZtY);
                    Eigen::MatrixXd cov_mat = ZtZ.inverse();

                    double full_rss = (Y.col(i) - Z * beta).squaredNorm();
                    double sigma_hat = full_rss / static_cast<double>(Y.rows() - static_cast<int>(m_int));
                    cov_mat *= sigma_hat;

                    main_beta = beta(0);
                    main_se = std::sqrt(cov_mat(0, 0));
                    main_zscore = main_beta / main_se;
                    bool bad_se = (main_se < 0) || std::isnan(main_zscore);
                    for (size_t ik = 0; ik < n_int; ++ik) {
                        int_beta[ik] = beta(static_cast<Eigen::Index>(ik + 1));
                        int_se[ik] = std::sqrt(cov_mat(static_cast<Eigen::Index>(ik + 1),
                                                       static_cast<Eigen::Index>(ik + 1)));
                        int_zscore[ik] = int_beta[ik] / int_se[ik];
                        if ((int_se[ik] < 0) || std::isnan(int_zscore[ik])) {
                            bad_se = true;
                        }
                    }

                    if (bad_se) {
                        main_beta = main_se = main_zscore = main_pval_snp = nan_val;
                        std::fill(int_beta.begin(), int_beta.end(), nan_val);
                        std::fill(int_se.begin(), int_se.end(), nan_val);
                        std::fill(int_zscore.begin(), int_zscore.end(), nan_val);
                        std::fill(int_pval_snp.begin(), int_pval_snp.end(), nan_val);
                    } else {
                        main_pval_snp = 2 * pnorm(std::abs(main_zscore), false);
                        for (size_t ik = 0; ik < n_int; ++ik) {
                            int_pval_snp[ik] = 2 * pnorm(std::abs(int_zscore[ik]), false);
                        }
                    }

                } else {

                    Eigen::VectorXd U = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(m_int));
                    Eigen::MatrixXd V = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(m_int),
                                                              static_cast<Eigen::Index>(m_int));
                    std::vector<Eigen::VectorXd> t(m_int);
                    std::vector<Eigen::VectorXd> t_p(m_int);
                    for (size_t a = 0; a < m_int; ++a) {
                        t[a] = XtWAkZ[a] * g;
                        t_p[a] = ZtAkSigma_invX[a].transpose() * g;
                        U(static_cast<Eigen::Index>(a)) =
                            g.dot(ZtAy_res.col(static_cast<Eigen::Index>(a))) - t[a].dot(XtWX_inv_Xty_res);
                    }
                    for (size_t a = 0; a < m_int; ++a) {
                        for (size_t b = 0; b < m_int; ++b) {
                            Eigen::VectorXd diag_ab = ZtASigma_invAZ.col(static_cast<Eigen::Index>(a * m_int + b));
                            V(static_cast<Eigen::Index>(a), static_cast<Eigen::Index>(b)) =
                                g.cwiseProduct(diag_ab).dot(g) - t_p[a].dot(XtSigma_invX_inv * t_p[b]);
                        }
                    }

                    double main_u = U(0);
                    double main_v = V(0, 0);
                    main_beta = main_u / main_v;
                    main_se = 1 / std::sqrt(main_v);
                    main_zscore = main_beta / main_se;
                    if ((main_se < 0) || std::isnan(main_zscore)) {
                        main_beta = main_se = main_zscore = main_pval_snp = nan_val;
                    } else {
                        main_pval_snp = 2 * pnorm(std::abs(main_zscore), false);
                    }

                    if (n_int > 0 && main_v > 0.0 && !std::isnan(main_v)) {
                        for (size_t ik = 0; ik < n_int; ++ik) {
                            const Eigen::Index k1 = static_cast<Eigen::Index>(ik + 1);
                            const double u_k = U(k1);
                            const double v_k = V(k1, k1);
                            const double v_k0 = V(k1, 0);
                            const double u_c = u_k - (v_k0 / main_v) * main_u;
                            const double v_c = v_k - (v_k0 * v_k0) / main_v;
                            int_beta[ik] = u_c / v_c;
                            int_se[ik] = 1.0 / std::sqrt(v_c);
                            int_zscore[ik] = int_beta[ik] / int_se[ik];
                            if ((int_se[ik] < 0) || std::isnan(int_zscore[ik])) {
                                int_beta[ik] = int_se[ik] = int_zscore[ik] = int_pval_snp[ik] = nan_val;
                            } else {
                                int_pval_snp[ik] = 2 * pnorm(std::abs(int_zscore[ik]), false);
                            }
                        }
                    }
                }

                if (n_int > 1) {
                    std::vector<double> int_pvals_finite;
                    int_pvals_finite.reserve(n_int);
                    for (double p : int_pval_snp) {
                        if (!std::isnan(p)) {
                            int_pvals_finite.push_back(p);
                        }
                    }
                    int_acat_snp = ACAT(int_pvals_finite);
                }

                bool effect_too_large = main_beta > 100.0 || main_beta < -100.0;
                for (double beta : int_beta) {
                    effect_too_large = effect_too_large || beta > 100.0 || beta < -100.0;
                }
                if (effect_too_large && !non_converged_gene) {
                    non_converged_gene = true;
                    main_pvals.clear();
                    for (auto& pvals : int_pvals) {
                        pvals.clear();
                    }
                    int_acat_pvals.clear();
                    variant_lines.clear();
                }
                if (non_converged_gene) {
                    main_pval_snp = nan_val;
                    std::fill(int_pval_snp.begin(), int_pval_snp.end(), nan_val);
                    int_acat_snp = nan_val;
                }

                if (mode == "cis") {
                    main_pvals.push_back(main_pval_snp);
                    for (size_t ik = 0; ik < n_int; ++ik) {
                        int_pvals[ik].push_back(int_pval_snp[ik]);
                    }
                    if (n_int > 1) {
                        int_acat_pvals.push_back(int_acat_snp);
                    }
                }
            }

            variant_line << 
                pheno_data.pheno_ids[i] << "\t" <<
                geno_data.snp_id[k] << "\t" <<
                geno_data.chrom[k] << "\t" <<
                geno_data.pos[k] << "\t" <<
                geno_data.alt[k] << "\t" <<
                geno_data.ref[k] << "\t" <<
                geno_data.maf[k] << "\t" <<
                main_beta << "\t" << 
                main_se << "\t" <<
                main_pval_snp;

            if (model == "p_glm") {
                variant_line << "\t" << model_fit.glm_converged[i];
            } else if (model == "lm_cw") {
                variant_line << "\t" << model_fit.sigma2[i] <<
                    "\t" << model_fit.tau0[i];
            } else if (model == "nb_glm") {
                variant_line << "\t" << model_fit.glm_converged[i] <<
                    "\t" << model_fit.phi[i] <<
                    "\t" << model_fit.phi_converged[i];
            } else if (model == "p_glmm" || 
                       model == "p_glmm_grm" || 
                       model == "p_glmm_id" ||
                       ((model == "p_glmm_sc") & !params.do_interaction)) {
                variant_line << "\t" << model_fit.glmm_converged[i] <<
                    "\t" << model_fit.sigma2[i];
            } else if ((model == "p_glmm_sc") & params.do_interaction) {
                variant_line << "\t" << model_fit.glmm_converged[i] <<
                    "\t" << model_fit.tau0[i];
                if (n_int == 1) {
                    variant_line <<
                        "\t" << model_fit.tau1[i] <<
                        "\t" << model_fit.tau01[i];
                }
            } else if ((model == "lmm_sc") & params.do_interaction) {
                variant_line << "\t" << model_fit.lmm_converged[i] <<
                    "\t" << model_fit.sigma2[i] <<
                    "\t" << model_fit.tau0[i] <<
                    "\t" << model_fit.tau1[i];
            } else if (model == "nb_glmm") {
                variant_line << "\t" << model_fit.glmm_converged[i] << 
                    "\t" << model_fit.phi[i] <<
                    "\t" << model_fit.phi[i] <<
                    "\t" << model_fit.phi_converged[i];
            }

            if (params.do_interaction) {
                for (size_t ik = 0; ik < n_int; ++ik) {
                    variant_line << "\t" <<
                        int_beta[ik] << "\t" <<
                        int_se[ik] << "\t" <<
                        int_pval_snp[ik];
                }
                if (n_int > 1) {
                    variant_line << "\t" << int_acat_snp;
                }
            }

            if (use_cell_groups) {
                for (size_t gi = 0; gi < cell_groups.n_groups; ++gi) {
                    if (cell_groups.has_values) {
                        variant_line << "\t" << cell_groups.group_values[gi];
                    }
                    variant_line << "\t" << group_betas[gi]
                                 << "\t" << group_ses[gi]
                                 << "\t" << group_pvals[gi];
                }
                variant_line << "\t" << het_result.q
                             << "\t" << het_result.pvalue;
                if (cell_groups.has_values) {
                    variant_line << "\t" << group_linear_result.beta
                                 << "\t" << group_linear_result.se
                                 << "\t" << group_linear_result.pvalue
                                 << "\t" << group_acat_pvalue;
                }
            }

            variant_line << "\n";
            ++n_variants;
            const bool keep_variant = !params.use_max_pvalue
                || (std::isfinite(main_pval_snp) && main_pval_snp < params.max_pvalue);
            if (!keep_variant) {
                continue;
            }
            if (params.do_interaction) {
                variant_lines.push_back(variant_line.str());
            } else {
                variant_file << variant_line.str();
            }
        }

        for (const auto& line : variant_lines) {
            variant_file << line;
        }

        if (mode == "cis") {
            std::stringstream region_line;

            region_line << 
                pheno_data.pheno_ids[i] << "\t" <<
                pheno_data.chrom[i] << "\t" <<
                pheno_data.start[i] << "\t" <<
                pheno_data.end[i] << "\t" <<
                ACAT(main_pvals);

            if (params.do_interaction) {
                for (size_t ik = 0; ik < n_int; ++ik) {
                    region_line << "\t" << ACAT(int_pvals[ik]);
                }
                if (n_int > 1) {
                    region_line << "\t" << ACAT(int_acat_pvals);
                }
            } 

            if (use_cell_groups) {
                for (size_t gi = 0; gi < cell_groups.n_groups; ++gi) {
                    region_line << "\t" << ACAT(group_pvals_cis[gi]);
                }
                region_line << "\t" << ACAT(group_het_pvals_cis);
                if (cell_groups.has_values) {
                    region_line << "\t" << ACAT(group_linear_pvals_cis)
                                << "\t" << ACAT(group_combined_pvals_cis);
                }
            }

            region_line << "\n";
            region_file << region_line.str();
        }
    }

    if (mode == "cis") {
        region_file.close();
    }
    variant_file.close();

    if (params.use_max_pvalue) {
        std::ofstream n_file(params.out + "-n-variants.txt");
        n_file << n_variants << "\n";
    }
}
