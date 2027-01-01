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

#include "Residualise.hpp"
#include "QTLMappingUtils.hpp"
#include "Data.hpp"
#include "ModelFit.hpp"
#include "GLM.hpp"
#include "LM.hpp"
#include "LM_CW.hpp"
#include "LMM.hpp"
#include "LMM_SC.hpp"
#include "LMM_SC_INT.hpp"
#include "NBGLM.hpp"
#include "GLMM_GRM.hpp"
#include "GLMM_SC.hpp"
#include "GLMM_SC_Donor.hpp"
#include "GLMM_SC_INT.hpp"
#include "GLMM_SC_INT_Donor.hpp"
#include "GLMM_SC_INT_MULTI.hpp"
#include "NBGLMM.hpp"
#include "Phi.hpp"

#include <iostream>
#include <vector>
#include <string>
#include <numeric>
#include <algorithm>
#include <cstdlib>
#include <limits>
#include <cmath>
#include <boost/math/special_functions/beta.hpp>

void interaction_trace_ratios(
    const Eigen::MatrixXd& P,
    const Eigen::VectorXd& w,
    const Eigen::MatrixXd& X,
    const std::vector<int>& interaction_inds,
    double tr,
    std::vector<double>& var_ratio,
    std::vector<double>& cross_ratio
);

void store_glmm_sc(const GLMM_SC& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit);
void store_glmm_sc(const GLMM_SC_Donor& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit);

// These move the larger summaries out of the interaction fit.
void store_glmm_sc_int(GLMM_SC_INT& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit);
void store_glmm_sc_int(GLMM_SC_INT_Donor& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit);
void store_glmm_sc_int(GLMM_SC_INT_MULTI& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit);

void residualise(Params& params, ModelFit& model_fit, CovData& cov_data, PhenoData& pheno_data, GRM& grm, CellGroups& cell_groups) {

    Eigen::MatrixXd& Y = pheno_data.data;
    if (params.data_type == "single-cell") {
        Y = Eigen::MatrixXd::Zero(pheno_data.n_samples, pheno_data.n_pheno);
    }
    
    // We need to expand 'bulk' covariate data into single-cell covariate data.
    if (params.data_type == "single-cell" && cov_data.cov_data_type == "bulk") {
        cov_data.expand_cov_data(pheno_data.cell_counts);
    }

    Eigen::MatrixXd& X = (params.data_type == "single-cell") ? cov_data.sc_data : cov_data.data;

    int n_pheno = pheno_data.n_pheno;

    if (params.model == "lmm" || params.model == "lm" || params.model == "lm_cw") {
        std::cout << "\nPerforming rank normalization..." << std::endl;
        rank_normalize(Y); 
        std::cout << "Rank normalization finished." << std::endl;
    }

    Eigen::VectorXd& offset = pheno_data.offset;
    Eigen::MatrixXd& W = model_fit.W;
    W.resize(n_pheno, pheno_data.n_samples);

    std::vector<double>& tr = model_fit.tr;
    std::vector<double>& phi = model_fit.phi;
    std::vector<double>& sigma2 = model_fit.sigma2;
    std::vector<double>& tau0 = model_fit.tau0;
    std::vector<double>& tau1 = model_fit.tau1;
    std::vector<double>& tau01 = model_fit.tau01;

    std::vector<bool>& glm_converged = model_fit.glm_converged;
    std::vector<bool>& phi_converged = model_fit.phi_converged;
    std::vector<bool>& glmm_converged = model_fit.glmm_converged;
    std::vector<bool>& lmm_converged = model_fit.lmm_converged;
    std::vector<Eigen::MatrixXd>& XtWX_inv_vec = model_fit.XtWX_inv_vec;
    std::vector<Eigen::VectorXd>& Xty_res_vec = model_fit.Xty_res_vec;
    std::vector<Eigen::MatrixXd>& XtWZ_vec = model_fit.XtWZ_vec;
    std::vector<Eigen::VectorXd>& ZtSigma_invZ_diag_vec = model_fit.ZtSigma_invZ_diag_vec;
    std::vector<Eigen::MatrixXd>& ZtSigma_invX_vec = model_fit.ZtSigma_invX_vec;
    std::vector<Eigen::MatrixXd>& XtSigma_invX_inv_vec = model_fit.XtSigma_invX_inv_vec;
    std::vector<Eigen::MatrixXd>& ZtASigma_invAZ_vec = model_fit.ZtASigma_invAZ_vec;
    std::vector<std::vector<Eigen::MatrixXd>>& ZtAkSigma_invX_vec = model_fit.ZtAkSigma_invX_vec;
    std::vector<Eigen::MatrixXd>& ZtAy_res_vec = model_fit.ZtAy_res_vec;
    std::vector<std::vector<Eigen::MatrixXd>>& XtWAkZ_vec = model_fit.XtWAkZ_vec;
    std::vector<std::vector<double>>& int_var_ratio = model_fit.int_var_ratio;
    std::vector<std::vector<double>>& int_cross_ratio = model_fit.int_cross_ratio;
    std::vector<std::vector<Eigen::MatrixXd>> XtWX_inv_g_vec;
    std::vector<std::vector<Eigen::VectorXd>> Xty_res_g_vec;
    std::vector<std::vector<Eigen::MatrixXd>> XtWZ_g_vec;
    std::vector<std::vector<Eigen::VectorXd>> y_out_g_vec;
    std::vector<std::vector<Eigen::VectorXd>> mu_out_g_vec;
    std::vector<std::vector<Eigen::VectorXd>> ZtSigma_invZ_diag_g_vec;
    std::vector<std::vector<Eigen::MatrixXd>> ZtSigma_invX_g_vec;
    std::vector<std::vector<Eigen::MatrixXd>> XtSigma_invX_inv_g_vec;
    std::vector<std::vector<double>> sigma2_g_vec;
    std::vector<std::vector<bool>> glmm_converged_g_vec;
    Eigen::VectorXd ns(pheno_data.cell_counts.size());
    for (size_t idx = 0; idx < pheno_data.cell_counts.size(); ++idx) {
        ns(idx) = static_cast<double>(pheno_data.cell_counts[idx]);
    }

    if ((params.model == "lmm_sc") & !params.do_interaction) {
        
        std::cout <<"\nFitting single-cell LMMs..." << std::endl;

        const int n_donors = ns.size();
        const int p = X.cols();
        Eigen::VectorXd cum_ns = Eigen::VectorXd::Zero(n_donors);
        for (int i = 1; i < n_donors; ++i) {
            cum_ns(i) = cum_ns(i - 1) + ns(i - 1);
        }
        Eigen::MatrixXd XtX = X.transpose() * X;
        Eigen::MatrixXd X_tilde = Eigen::MatrixXd::Zero(n_donors, p);
        Eigen::MatrixXd ZtX = Eigen::MatrixXd::Zero(n_donors, p);
        for (int j = 0; j < p; ++j) {
            for (int i = 0; i < n_donors; ++i) {
                const double sum = X.col(j).segment(cum_ns(i), ns(i)).sum();
                ZtX(i, j) = sum;
                X_tilde(i, j) = sum / std::sqrt(ns(i));
            }
        }

        for (int i = 0; i < n_pheno; ++i) {

            Eigen::VectorXd y = pheno_data.sc_data.col(i);
            rank_normalize_vec(y);
            LMM_SC lmm_sc(X, y, ns, XtX, X_tilde, ZtX);
            lmm_sc.fit();

            Y.col(i) = lmm_sc.y_out;
            W.row(i) = lmm_sc.mu_out;
            XtWX_inv_vec.push_back(lmm_sc.XtWX_inv);
            Xty_res_vec.push_back(lmm_sc.Xty_res);
            XtWZ_vec.push_back(lmm_sc.XtWZ);
            ZtSigma_invZ_diag_vec.push_back(lmm_sc.ZtSigma_invZ_diag);
            ZtSigma_invX_vec.push_back(lmm_sc.ZtSigma_invX);
            XtSigma_invX_inv_vec.push_back(lmm_sc.XtSigma_invX_inv);
            sigma2.push_back(lmm_sc.sigma2);
        }
        std::cout << "Null single-cell LMMs fitted." << std::endl;

    } else if ((params.model == "p_glmm_sc") & !params.do_interaction) {

        const size_t N_sc = static_cast<size_t>(X.rows());
        const size_t c_sc = static_cast<size_t>(X.cols());
        const size_t n_donors_sc = static_cast<size_t>(ns.size());
        const Eigen::VectorXd cum_ns_sc = donor_cum_ns(ns);
        if (cell_groups.n_groups > 0) {
            if (cell_groups.cell_to_group.size() != N_sc) {
                std::cerr << "Error: cell_to_group size does not match number of cells when fitting per-group GLMMs." << std::endl;
                std::exit(1);
            }
        }

        const bool use_donors = !params.ablate_donor_acceleration && !params.ablate_donor_totals;
        const bool collapse_donors = use_donors && covariates_constant_within_donor(X, ns, cum_ns_sc);
        const bool accelerate_donors = use_donors && !collapse_donors && cell_groups.n_groups == 0;
        const bool cell_level = !collapse_donors && !accelerate_donors;
        Eigen::MatrixXd X_d;

        std::cout <<"\nFitting single-cell Poisson GLMMs..." << std::endl;

        if (accelerate_donors) {
            DonorDesign design(X, offset, ns);
            for (int i = 0; i < n_pheno; ++i) {
                GLMM_SC_Donor p_glmm_sc(design, pheno_data.sc_data.col(i));
                p_glmm_sc.fit();

                store_glmm_sc(p_glmm_sc, i, Y, model_fit);
            }
        }

        if (collapse_donors) {
            std::cout << "Covariates are constant within donor, collapsing to donor totals..." << std::endl;
            X_d = donor_covariates(X, ns, cum_ns_sc);
            Eigen::VectorXd offset_d = donor_offsets(offset, ns, cum_ns_sc);
            Eigen::VectorXd ns_d = Eigen::VectorXd::Ones(ns.size());
            for (int i = 0; i < n_pheno; ++i) {
                auto poisson = std::unique_ptr<Family>(new Poisson());
                Eigen::VectorXd y_d = donor_totals(pheno_data.sc_data.col(i), ns, cum_ns_sc);
                GLMM_SC p_glmm_sc(X_d, y_d, offset_d, std::move(poisson), ns_d);
                p_glmm_sc.fit();

                store_glmm_sc(p_glmm_sc, i, Y, model_fit);
            }
        }

        if (cell_level) {
            if (params.ablate_donor_acceleration) {
                std::cout << "Forcing per-cell computation for null fits." << std::endl;
            }
            for (int i = 0; i < n_pheno; ++i) {
                auto poisson = std::unique_ptr<Family>(new Poisson());
                Eigen::VectorXd y = pheno_data.sc_data.col(i);
                GLMM_SC p_glmm_sc(X, y, offset, std::move(poisson), ns);
                p_glmm_sc.fit();

                store_glmm_sc(p_glmm_sc, i, Y, model_fit);
            }
        }

        if (cell_groups.n_groups > 0) {
            for (int i = 0; i < n_pheno; ++i) {
                const double nan_val = std::numeric_limits<double>::quiet_NaN();
                std::vector<Eigen::MatrixXd> XtWX_inv_g(cell_groups.n_groups, Eigen::MatrixXd::Zero(c_sc, c_sc));
                std::vector<Eigen::VectorXd> Xty_res_g(cell_groups.n_groups, Eigen::VectorXd::Zero(c_sc));
                std::vector<Eigen::MatrixXd> XtWZ_g(cell_groups.n_groups, Eigen::MatrixXd::Zero(c_sc, n_donors_sc));
                std::vector<Eigen::VectorXd> y_out_g(cell_groups.n_groups, Eigen::VectorXd::Zero(n_donors_sc));
                std::vector<Eigen::VectorXd> mu_out_g(cell_groups.n_groups, Eigen::VectorXd::Zero(n_donors_sc));
                std::vector<Eigen::VectorXd> ZtSigma_invZ_diag_g(cell_groups.n_groups, Eigen::VectorXd::Zero(n_donors_sc));
                std::vector<Eigen::MatrixXd> ZtSigma_invX_g(cell_groups.n_groups, Eigen::MatrixXd::Zero(n_donors_sc, c_sc));
                std::vector<Eigen::MatrixXd> XtSigma_invX_inv_g(cell_groups.n_groups, Eigen::MatrixXd::Zero(c_sc, c_sc));
                std::vector<double> sigma2_g(cell_groups.n_groups, nan_val);
                std::vector<bool> converged_g(cell_groups.n_groups, false);

                Eigen::VectorXd y_col = pheno_data.sc_data.col(i);

                for (size_t gi = 0; gi < cell_groups.n_groups; ++gi) {
                    std::vector<size_t> donor_keep_g;
                    donor_keep_g.reserve(n_donors_sc);

                    Eigen::MatrixXd X_g;
                    Eigen::VectorXd y_g;
                    Eigen::VectorXd offset_g;
                    Eigen::VectorXd ns_g;

                    if (collapse_donors) {
                        std::vector<double> y_kept;
                        std::vector<double> offset_kept;
                        y_kept.reserve(n_donors_sc);
                        offset_kept.reserve(n_donors_sc);
                        for (size_t d = 0; d < n_donors_sc; ++d) {
                            const size_t start = static_cast<size_t>(cum_ns_sc(static_cast<Eigen::Index>(d)));
                            const size_t end = start + static_cast<size_t>(ns(static_cast<Eigen::Index>(d)));
                            double y_sum = 0.0;
                            double off_max = -std::numeric_limits<double>::infinity();
                            int n_cells_d_g = 0;
                            for (size_t k = start; k < end; ++k) {
                                if (cell_groups.cell_to_group[k] == static_cast<int>(gi)) {
                                    y_sum += y_col(static_cast<Eigen::Index>(k));
                                    off_max = std::max(off_max, offset(static_cast<Eigen::Index>(k)));
                                    n_cells_d_g++;
                                }
                            }
                            if (n_cells_d_g == 0) {
                                continue;
                            }
                            double exp_sum = 0.0;
                            for (size_t k = start; k < end; ++k) {
                                if (cell_groups.cell_to_group[k] == static_cast<int>(gi)) {
                                    exp_sum += std::exp(offset(static_cast<Eigen::Index>(k)) - off_max);
                                }
                            }
                            donor_keep_g.push_back(d);
                            y_kept.push_back(y_sum);
                            offset_kept.push_back(off_max + std::log(exp_sum));
                        }
                        const size_t n_donors_g = donor_keep_g.size();
                        X_g.resize(static_cast<Eigen::Index>(n_donors_g), static_cast<Eigen::Index>(c_sc));
                        y_g.resize(static_cast<Eigen::Index>(n_donors_g));
                        offset_g.resize(static_cast<Eigen::Index>(n_donors_g));
                        ns_g = Eigen::VectorXd::Ones(static_cast<Eigen::Index>(n_donors_g));
                        for (size_t d = 0; d < n_donors_g; ++d) {
                            const Eigen::Index dst = static_cast<Eigen::Index>(d);
                            X_g.row(dst) = X_d.row(static_cast<Eigen::Index>(donor_keep_g[d]));
                            y_g(dst) = y_kept[d];
                            offset_g(dst) = offset_kept[d];
                        }
                    } else {
                        std::vector<size_t> cell_inds_g;
                        cell_inds_g.reserve(N_sc);
                        std::vector<int> ns_g_kept;
                        ns_g_kept.reserve(n_donors_sc);
                        for (size_t d = 0; d < n_donors_sc; ++d) {
                            const size_t start = static_cast<size_t>(cum_ns_sc(static_cast<Eigen::Index>(d)));
                            const size_t end = start + static_cast<size_t>(ns(static_cast<Eigen::Index>(d)));
                            int n_cells_d_g = 0;
                            for (size_t k = start; k < end; ++k) {
                                if (cell_groups.cell_to_group[k] == static_cast<int>(gi)) {
                                    cell_inds_g.push_back(k);
                                    n_cells_d_g++;
                                }
                            }
                            if (n_cells_d_g > 0) {
                                donor_keep_g.push_back(d);
                                ns_g_kept.push_back(n_cells_d_g);
                            }
                        }
                        const size_t cells_g = cell_inds_g.size();
                        const size_t n_donors_g = donor_keep_g.size();
                        X_g.resize(static_cast<Eigen::Index>(cells_g), static_cast<Eigen::Index>(c_sc));
                        y_g.resize(static_cast<Eigen::Index>(cells_g));
                        offset_g.resize(static_cast<Eigen::Index>(cells_g));
                        for (size_t k = 0; k < cells_g; ++k) {
                            const Eigen::Index src = static_cast<Eigen::Index>(cell_inds_g[k]);
                            const Eigen::Index dst = static_cast<Eigen::Index>(k);
                            X_g.row(dst) = X.row(src);
                            y_g(dst) = y_col(src);
                            offset_g(dst) = offset(src);
                        }
                        ns_g.resize(static_cast<Eigen::Index>(n_donors_g));
                        for (size_t d = 0; d < n_donors_g; ++d) {
                            ns_g(static_cast<Eigen::Index>(d)) = static_cast<double>(ns_g_kept[d]);
                        }
                    }

                    const size_t n_donors_g = donor_keep_g.size();
                    if (n_donors_g == 0) {
                        XtWX_inv_g[gi].setConstant(nan_val);
                        Xty_res_g[gi].setConstant(nan_val);
                        XtWZ_g[gi].setConstant(nan_val);
                        y_out_g[gi].setConstant(nan_val);
                        mu_out_g[gi].setConstant(nan_val);
                        ZtSigma_invZ_diag_g[gi].setConstant(nan_val);
                        ZtSigma_invX_g[gi].setConstant(nan_val);
                        XtSigma_invX_inv_g[gi].setConstant(nan_val);
                        converged_g[gi] = false;
                        continue;
                    }
                    auto poisson_g = std::unique_ptr<Family>(new Poisson());
                    GLMM_SC fit_g(X_g, y_g, offset_g, std::move(poisson_g), ns_g);
                    fit_g.fit();

                    if (!fit_g.glmm_converged) {
                        XtWX_inv_g[gi].setConstant(nan_val);
                        Xty_res_g[gi].setConstant(nan_val);
                        XtWZ_g[gi].setConstant(nan_val);
                        y_out_g[gi].setConstant(nan_val);
                        mu_out_g[gi].setConstant(nan_val);
                        ZtSigma_invZ_diag_g[gi].setConstant(nan_val);
                        ZtSigma_invX_g[gi].setConstant(nan_val);
                        XtSigma_invX_inv_g[gi].setConstant(nan_val);
                        converged_g[gi] = false;
                        continue;
                    }

                    XtWX_inv_g[gi] = fit_g.XtWX_inv;
                    Xty_res_g[gi] = fit_g.Xty_res;
                    XtSigma_invX_inv_g[gi] = fit_g.XtSigma_invX_inv;
                    for (size_t d = 0; d < n_donors_g; ++d) {
                        const Eigen::Index full_d = static_cast<Eigen::Index>(donor_keep_g[d]);
                        const Eigen::Index kept_d = static_cast<Eigen::Index>(d);
                        y_out_g[gi](full_d) = fit_g.y_out(kept_d);
                        mu_out_g[gi](full_d) = fit_g.mu_out(kept_d);
                        ZtSigma_invZ_diag_g[gi](full_d) = fit_g.ZtSigma_invZ_diag(kept_d);
                        XtWZ_g[gi].col(full_d) = fit_g.XtWZ.col(kept_d);
                        ZtSigma_invX_g[gi].row(full_d) = fit_g.ZtSigma_invX.row(kept_d);
                    }
                    sigma2_g[gi] = fit_g.sigma2;
                    converged_g[gi] = fit_g.glmm_converged;
                }

                XtWX_inv_g_vec.push_back(XtWX_inv_g);
                Xty_res_g_vec.push_back(Xty_res_g);
                XtWZ_g_vec.push_back(XtWZ_g);
                y_out_g_vec.push_back(y_out_g);
                mu_out_g_vec.push_back(mu_out_g);
                ZtSigma_invZ_diag_g_vec.push_back(ZtSigma_invZ_diag_g);
                ZtSigma_invX_g_vec.push_back(ZtSigma_invX_g);
                XtSigma_invX_inv_g_vec.push_back(XtSigma_invX_inv_g);
                sigma2_g_vec.push_back(sigma2_g);
                glmm_converged_g_vec.push_back(converged_g);
            }
        }
        std::cout << "Null single-cell Poisson GLMMs fitted." << std::endl;

    } else if (params.model == "p_glmm_id") {

        std::cout << "\nFitting null Poisson GLMMs with independent sample random effects..." << std::endl;
        Eigen::VectorXd ns_id = Eigen::VectorXd::Ones(pheno_data.n_samples);
        for (int i = 0; i < n_pheno; ++i) {

            auto poisson = std::unique_ptr<Family>(new Poisson());
            Eigen::VectorXd y = Y.col(i);
            GLMM_SC p_glmm_id(X, y, offset, std::move(poisson), ns_id);
            p_glmm_id.fit();

            store_glmm_sc(p_glmm_id, i, Y, model_fit);
        }
        std::cout << "Null Poisson GLMMs fitted." << std::endl;

    } else if ((params.model == "p_glmm_sc") & params.do_interaction) {

        std::cout <<"\nFitting null random slope single-cell Poisson GLMMs..." << std::endl;
        const size_t K = cov_data.interaction_inds.size();
        const bool use_donors = cell_groups.n_groups == 0 &&
            !params.ablate_donor_acceleration && !params.ablate_donor_totals;
        Eigen::MatrixXd X_int;
        if (K != 1 && !use_donors) {
            X_int.resize(X.rows(), static_cast<Eigen::Index>(K));
            for (size_t k = 0; k < K; ++k) {
                X_int.col(static_cast<Eigen::Index>(k)) = X.col(cov_data.interaction_inds[k]);
            }
        }
        std::unique_ptr<DonorInteractionDesign> design;
        if (use_donors) {
            try {
                design = std::make_unique<DonorInteractionDesign>(X, offset, ns, cov_data.interaction_inds);
            } catch (const std::invalid_argument& error) {
                std::cerr << "Error: " << error.what() << "." << std::endl;
                std::exit(1);
            }
        }
        for (int i = 0; i < n_pheno; ++i) {

            auto y = pheno_data.sc_data.col(i);

            if (design) {
                GLMM_SC_INT_Donor fit(*design, y);
                fit.fit();
                store_glmm_sc_int(fit, i, Y, model_fit);
                if (K == 1) {
                    tau1.push_back(fit.tau(2));
                    tau01.push_back(fit.tau(1));
                }
            } else if (K == 1) {
                auto x = X.col(cov_data.interaction_inds[0]);
                GLMM_SC_INT p_glmm(X, y, x, offset, std::make_unique<Poisson>(), ns);
                p_glmm.fit();
                store_glmm_sc_int(p_glmm, i, Y, model_fit);
            } else {
                GLMM_SC_INT_MULTI p_glmm(X, y, X_int, offset, std::make_unique<Poisson>(), ns);
                p_glmm.fit();
                store_glmm_sc_int(p_glmm, i, Y, model_fit);
            }
        }
        std::cout << "Null random-slope single-cell Poisson GLMMs fitted." << std::endl;

    } else if ((params.model == "lmm_sc") & params.do_interaction) {

        std::cout << "\nFitting null random slope single-cell LMMs..." << std::endl;

        const int n_donors = static_cast<int>(ns.size());
        const int p = static_cast<int>(X.cols());
        Eigen::VectorXd cum_ns_lmm = Eigen::VectorXd::Zero(n_donors);
        for (int d = 1; d < n_donors; ++d) {
            cum_ns_lmm(d) = cum_ns_lmm(d - 1) + ns(d - 1);
        }

        Eigen::VectorXd x = cov_data.sc_data.col(cov_data.interaction_inds[0]);
        Eigen::MatrixXd XTX = X.transpose() * X;
        std::vector<Eigen::MatrixXd> ZiTZis(n_donors);
        std::vector<Eigen::MatrixXd> ZiTXis(n_donors);
        for (int d = 0; d < n_donors; ++d) {
            const Eigen::Index start = static_cast<Eigen::Index>(cum_ns_lmm(d));
            const Eigen::Index ni = static_cast<Eigen::Index>(ns(d));
            const auto x_i = x.segment(start, ni);
            const auto X_i = X.block(start, 0, ni, p);

            Eigen::MatrixXd ZiTZi(2, 2);
            ZiTZi(0, 0) = ns(d);
            ZiTZi(0, 1) = x_i.sum();
            ZiTZi(1, 0) = ZiTZi(0, 1);
            ZiTZi(1, 1) = x_i.squaredNorm();
            ZiTZis[d] = ZiTZi;

            Eigen::MatrixXd ZiTX(2, p);
            ZiTX.row(0) = X_i.colwise().sum();
            ZiTX.row(1) = x_i.transpose() * X_i;
            ZiTXis[d] = ZiTX;
        }

        for (int i = 0; i < n_pheno; ++i) {
            Eigen::VectorXd y = pheno_data.sc_data.col(i);
            rank_normalize_vec(y);

            LMM_SC_INT lmm_int(X, y, x, ns, XTX, ZiTZis, ZiTXis);
            lmm_int.fit();

            Y.col(i) = lmm_int.y_out;
            W.row(i) = lmm_int.mu_out;
            XtWX_inv_vec.push_back(lmm_int.XtWX_inv);
            Xty_res_vec.push_back(lmm_int.Xty_res);
            XtWZ_vec.push_back(lmm_int.XtWZ);
            ZtSigma_invZ_diag_vec.push_back(lmm_int.ZtSigma_invZ_diag);
            ZtSigma_invX_vec.push_back(lmm_int.ZtSigma_invX);
            XtSigma_invX_inv_vec.push_back(lmm_int.XtSigma_invX_inv);

            const Eigen::Index n_d = static_cast<Eigen::Index>(n_donors);
            Eigen::MatrixXd ZtAy_res = Eigen::MatrixXd::Zero(n_d, 2);
            ZtAy_res.col(0) = lmm_int.y_out;
            ZtAy_res.col(1) = lmm_int.ZtDy_res;

            Eigen::MatrixXd ZtASigma_invAZ = Eigen::MatrixXd::Zero(n_d, 4);
            ZtASigma_invAZ.col(0) = lmm_int.ZtSigma_invZ_diag;
            ZtASigma_invAZ.col(1) = lmm_int.ZtDSigma_invZ_diag;
            ZtASigma_invAZ.col(2) = lmm_int.ZtDSigma_invZ_diag;
            ZtASigma_invAZ.col(3) = lmm_int.ZtDSigma_invDZ_diag;

            std::vector<Eigen::MatrixXd> ZtAkSigma_invX(2);
            ZtAkSigma_invX[0] = lmm_int.ZtSigma_invX;
            ZtAkSigma_invX[1] = lmm_int.ZtDSigma_invX;

            std::vector<Eigen::MatrixXd> XtWAkZ(2);
            XtWAkZ[0] = lmm_int.XtWZ;
            XtWAkZ[1] = lmm_int.XtWDZ;

            ZtASigma_invAZ_vec.push_back(ZtASigma_invAZ);
            ZtAkSigma_invX_vec.push_back(ZtAkSigma_invX);
            ZtAy_res_vec.push_back(ZtAy_res);
            XtWAkZ_vec.push_back(XtWAkZ);
            lmm_converged.push_back(lmm_int.lmm_converged);
            sigma2.push_back(lmm_int.sigma2);
            tau0.push_back(lmm_int.theta(1));
            tau1.push_back(lmm_int.theta(3));
        }
        std::cout << "Null random-slope single-cell LMMs fitted." << std::endl;

    } else if (params.model == "lmm") {

        std::cout << "\nPerforming eigen decomposition of GRM..." << std::endl;
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(grm.mat);
        Eigen::MatrixXd Q = eig.eigenvectors();
        Eigen::VectorXd lambda = eig.eigenvalues();
        std::cout << "Eigen decomposition of GRM finished." << std::endl;

        if ((lambda.array() < 0).any()) {
            std::cerr << "\nError: GRM has negative eigenvalues. Please check that the GRM is positive semi-definite." << std::endl;
            exit(1);
        }

        Eigen::MatrixXd QtY, QtX;
        std::cout << "\nComputing rotated matrices..." << std::endl;
        QtY = (Q.transpose() * Y).eval();
        QtX = (Q.transpose() * X).eval();
        std::cout << "Rotated matrices computed." << std::endl;

        std::cout << "\nFitting null LMMs..." << std::endl;
        for (int i = 0; i < n_pheno; ++i) {

            LMM lmm(QtX, QtY.col(i), lambda);
            lmm.fit();

            Eigen::DiagonalMatrix<double, Eigen::Dynamic> D_inv = lmm.D_inv;
            if (params.do_interaction) {
                Y.col(i) = Q * D_inv * (QtY.col(i) - QtX * lmm.beta) / std::sqrt(lmm.sigma2);
            } else {
                Y.col(i) = (Q * D_inv * (QtY.col(i) - QtX * lmm.beta)) / lmm.sigma2;
            }
        
        }
        std::cout << "Null LMMs fitted." << std::endl;

    } else if (params.model == "lm") {

        std::cout << "\nFitting null LMs..." << std::endl;
        for (int i = 0; i < n_pheno; ++i) {

            LM lm(X, Y.col(i));
            lm.fit();

            Y.col(i) = (Y.col(i) - X * lm.beta) / std::sqrt(lm.s);
        }
        std::cout << "Null LMs fitted." << std::endl;

    } else if (params.model == "lm_cw") {

        std::cout << "\nFitting null LMs with cell-number weights..." << std::endl;
        Eigen::VectorXd sample_ns = pheno_data.sample_n_cells;
        for (int i = 0; i < n_pheno; ++i) {

            LM_CW lm_cw(X, Y.col(i), sample_ns);
            lm_cw.fit();

            Y.col(i) = (Y.col(i) - X * lm_cw.beta) / std::sqrt(lm_cw.sigma2);
            W.row(i) = lm_cw.w;
            sigma2.push_back(lm_cw.sigma2);
            tau0.push_back(lm_cw.delta);
        }
        std::cout << "Null LMs with cell weights fitted." << std::endl;

    } else if (params.model == "p_glmm" || params.model == "p_glmm_grm") {
        
        std::cout << "\nFitting null Poisson GLMMs with GRM..." << std::endl;
        for (int i = 0; i < n_pheno; ++i) {

            auto poisson = std::unique_ptr<Family>(new Poisson());
            GLMM_GRM p_glmm_grm(X, Y.col(i), offset, std::move(poisson), grm.mat);
            p_glmm_grm.fit();

            const auto& mu = p_glmm_grm.mu;
            Y.col(i) = (Y.col(i).array() - mu.array()) / mu.array();
            W.row(i) = mu;
            tr.push_back(compute_r_approx(p_glmm_grm.P, mu, X));
            if (params.do_interaction) {
                std::vector<double> var_ratio;
                std::vector<double> cross_ratio;
                interaction_trace_ratios(p_glmm_grm.P, mu, X, cov_data.interaction_inds, tr.back(), var_ratio, cross_ratio);
                int_var_ratio.push_back(std::move(var_ratio));
                int_cross_ratio.push_back(std::move(cross_ratio));
            }
            glmm_converged.push_back(p_glmm_grm.glmm_converged);
            sigma2.push_back(p_glmm_grm.sigma2);
        }
        std::cout << "Null Poisson GLMMs fitted." << std::endl;

    } else if (params.model == "nb_glm") {

        std::cout << "\nFitting null NB-GLMs..." << std::endl;
        for (int i = 0; i < n_pheno; ++i) {

            bool use_apl = params.use_apl;
            NBGLM nb_glm(X, Y.col(i), offset, use_apl);
            nb_glm.fit();

            if (!nb_glm.glm_converged) {
                Y.col(i).setZero();
                W.row(i).setOnes();
            } else if (!params.use_quant_res) {
                Y.col(i) = (Y.col(i).array() - (X * nb_glm.beta + offset).array().exp()) / nb_glm.mu.array();
                W.row(i) = nb_glm.mu.array() / (1 + nb_glm.phi * nb_glm.mu.array());
            } else {
                const double size = 1.0 / nb_glm.phi;
                for (size_t j = 0; j < pheno_data.n_samples; ++j) {
                    const double y_raw = Y(j, i);
                    const double y = std::round(y_raw);
                    const double mu = nb_glm.mu(j);
                    const double p = size / (mu + size);
                    double a = 0.0;
                    if (y > 0.0) {
                        a = boost::math::ibeta(size, std::max(y, 1.0), p);
                    }
                    double b = boost::math::ibeta(size, y + 1.0, p);
                    a = std::max(0.0, std::min(a, 1.0));
                    b = std::max(a,   std::min(b, 1.0));
                    double u = 0.5 * (a + b);
                    u = std::max(1e-12, std::min(u, 1.0 - 1e-12));
                    Y(j, i) = qnorm(u, true);
                }
                W.row(i).setOnes();
            }

            phi.push_back(nb_glm.phi);
            phi_converged.push_back(nb_glm.phi_converged);
            glm_converged.push_back(nb_glm.glm_converged);
        }
        std::cout << "Null NB-GLMs fitted." << std::endl;

    } else if (params.model == "p_glm") {

        std::cout << "\nFitting null Poisson-GLMs..." << std::endl;
        for (int i = 0; i < n_pheno; ++i) {

            auto poisson = std::unique_ptr<Family>(new Poisson());
            GLM p_glm(X, Y.col(i), offset, std::move(poisson));
            p_glm.fit();

            Y.col(i) = (Y.col(i).array() - (X * p_glm.beta + offset).array().exp()) / p_glm.mu.array();
            W.row(i) = p_glm.mu.array();
            glm_converged.push_back(p_glm.glm_converged);
        }
        std::cout << "Null Poisson GLMs fitted." << std::endl;

    } else if (params.model == "nb_glmm") {

        std::cout << "\nFitting null NB GLMMs..." << std::endl;
        for (int i = 0; i < n_pheno; ++i) {

            bool use_apl = params.use_apl;
            NBGLMM nb_glmm(X, Y.col(i), offset, grm.mat, use_apl);
            nb_glmm.fit();

            if (params.do_interaction) {
                const double size = 1.0 / nb_glmm.phi;
                for (size_t j = 0; j < pheno_data.n_samples; ++j) {
                    const double y = std::max(0.0, std::round(Y(j, i)));
                    const double mu = std::max(nb_glmm.mu(j), 1e-12);
                    const double p = size / (mu + size);
                    double a = 0.0;
                    if (y > 0.0) {
                        a = boost::math::ibeta(size, std::max(y, 1.0), p);
                    }
                    double b = boost::math::ibeta(size, y + 1.0, p);
                    a = std::max(0.0, std::min(a, 1.0));
                    b = std::max(a,   std::min(b, 1.0));
                    double u = 0.5 * (a + b);
                    u = std::max(1e-12, std::min(u, 1.0 - 1e-12));
                    Y(j, i) = qnorm(u, true);
                }
                W.row(i).setOnes();
            } else {
                Y.col(i) = (Y.col(i).array() - nb_glmm.mu.array()) / nb_glmm.mu.array();
                W.row(i) = nb_glmm.mu.array() / (1 + nb_glmm.phi * nb_glmm.mu.array());
            }

            Eigen::MatrixXd P = nb_glmm.P;
            Eigen::VectorXd w = nb_glmm.mu;
            tr.push_back(compute_r_approx(P, w, X));
            phi.push_back(nb_glmm.phi);
            phi_converged.push_back(nb_glmm.phi_converged);
            glmm_converged.push_back(nb_glmm.glmm_converged);
            sigma2.push_back(nb_glmm.sigma2);
        }
        std::cout << "Null NB GLMMs fitted." << std::endl;
    
    }

    if (cell_groups.n_groups > 0) {
        model_fit.n_groups = cell_groups.n_groups;
        model_fit.group_ids = cell_groups.group_ids;
        model_fit.XtWX_inv_g_vec = XtWX_inv_g_vec;
        model_fit.Xty_res_g_vec = Xty_res_g_vec;
        model_fit.XtWZ_g_vec = XtWZ_g_vec;
        model_fit.y_out_g_vec = y_out_g_vec;
        model_fit.mu_out_g_vec = mu_out_g_vec;
        model_fit.ZtSigma_invZ_diag_g_vec = ZtSigma_invZ_diag_g_vec;
        model_fit.ZtSigma_invX_g_vec = ZtSigma_invX_g_vec;
        model_fit.XtSigma_invX_inv_g_vec = XtSigma_invX_inv_g_vec;
        model_fit.sigma2_g_vec = sigma2_g_vec;
        model_fit.glmm_converged_g_vec = glmm_converged_g_vec;
    }

    pheno_data.data = Y;
}

double compute_r_approx(
    const Eigen::MatrixXd& P,
    const Eigen::VectorXd& w,
    const Eigen::MatrixXd& X
) {
    Eigen::MatrixXd W = w.asDiagonal();
    Eigen::MatrixXd WX = W * X;

    double tr_P = P.trace();
    double tr_W = w.sum();

    Eigen::MatrixXd XtWX_inv = (X.transpose() * W * X).inverse();
    Eigen::MatrixXd XtW2X = (X.transpose() * (w.array() * w.array()).matrix().asDiagonal() * X);
    Eigen::MatrixXd XtW3X = (X.transpose() * (w.array() * w.array() * w.array()).matrix().asDiagonal() * X);

    double tr_WPw = tr_W - (XtW2X * XtWX_inv).trace();
    double a = tr_P / tr_WPw;
    
    double tr_PWPw = (P * W).trace() - (((P * WX) * XtWX_inv) * WX.transpose()).trace();
    double b = 2 * tr_PWPw / pow(tr_WPw, 2);

    double tmp = (XtW2X * XtWX_inv * XtW2X * XtWX_inv).trace();
    double tr_WPwWPw = (w.array() * w.array()).sum() - 2 * (XtW3X * XtWX_inv).trace() + tmp;
    double c = ((2 * tr_WPwWPw) * tr_P) / pow(tr_WPw, 3);

    return a - b + c;
}

void store_glmm_sc(const GLMM_SC& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit) {
    Y.col(i) = fit.y_out;
    model_fit.W.row(i) = fit.mu_out;
    model_fit.XtWX_inv_vec.push_back(fit.XtWX_inv);
    model_fit.Xty_res_vec.push_back(fit.Xty_res);
    model_fit.XtWZ_vec.push_back(fit.XtWZ);
    model_fit.ZtSigma_invZ_diag_vec.push_back(fit.ZtSigma_invZ_diag);
    model_fit.ZtSigma_invX_vec.push_back(fit.ZtSigma_invX);
    model_fit.XtSigma_invX_inv_vec.push_back(fit.XtSigma_invX_inv);
    model_fit.glmm_converged.push_back(fit.glmm_converged);
    model_fit.sigma2.push_back(fit.sigma2);
}

void store_glmm_sc(const GLMM_SC_Donor& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit) {
    Y.col(i) = fit.y_out;
    model_fit.W.row(i) = fit.mu_out;
    model_fit.XtWX_inv_vec.push_back(fit.XtWX_inv);
    model_fit.Xty_res_vec.push_back(fit.Xty_res);
    model_fit.XtWZ_vec.push_back(fit.XtWZ);
    model_fit.ZtSigma_invZ_diag_vec.push_back(fit.ZtSigma_invZ_diag);
    model_fit.ZtSigma_invX_vec.push_back(fit.ZtSigma_invX);
    model_fit.XtSigma_invX_inv_vec.push_back(fit.XtSigma_invX_inv);
    model_fit.glmm_converged.push_back(fit.glmm_converged);
    model_fit.sigma2.push_back(fit.sigma2);
}

void store_glmm_sc_int(GLMM_SC_INT& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit) {
    Y.col(i) = fit.y_out;
    model_fit.W.row(i) = fit.mu_out;
    model_fit.XtWX_inv_vec.push_back(std::move(fit.XtWX_inv));
    model_fit.Xty_res_vec.push_back(std::move(fit.Xty_res));
    model_fit.XtSigma_invX_inv_vec.push_back(std::move(fit.XtSigma_invX_inv));
    model_fit.glmm_converged.push_back(fit.glmm_converged);
    model_fit.tau0.push_back(fit.tau(0));
    model_fit.XtWZ_vec.push_back(fit.XtWZ);
    model_fit.ZtSigma_invZ_diag_vec.push_back(fit.ZtSigma_invZ_diag);
    model_fit.ZtSigma_invX_vec.push_back(fit.ZtSigma_invX);

    const Eigen::Index n = fit.y_out.size();
    Eigen::MatrixXd ZtAy_res(n, 2);
    ZtAy_res.col(0) = fit.y_out;
    ZtAy_res.col(1) = fit.ZtDy_res;
    Eigen::MatrixXd ZtASigma_invAZ(n, 4);
    ZtASigma_invAZ.col(0) = fit.ZtSigma_invZ_diag;
    ZtASigma_invAZ.col(1) = fit.ZtDSigma_invZ_diag;
    ZtASigma_invAZ.col(2) = fit.ZtDSigma_invZ_diag;
    ZtASigma_invAZ.col(3) = fit.ZtDSigma_invDZ_diag;

    model_fit.ZtASigma_invAZ_vec.push_back(std::move(ZtASigma_invAZ));
    model_fit.ZtAkSigma_invX_vec.push_back({fit.ZtSigma_invX, fit.ZtDSigma_invX});
    model_fit.ZtAy_res_vec.push_back(std::move(ZtAy_res));
    model_fit.XtWAkZ_vec.push_back({fit.XtWZ, fit.XtWDZ});
    model_fit.tau1.push_back(fit.tau(2));
    model_fit.tau01.push_back(fit.tau(1));
}

void store_glmm_sc_int(GLMM_SC_INT_Donor& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit) {
    Y.col(i) = fit.y_out;
    model_fit.W.row(i) = fit.mu_out;
    model_fit.XtWX_inv_vec.push_back(std::move(fit.XtWX_inv));
    model_fit.Xty_res_vec.push_back(std::move(fit.Xty_res));
    model_fit.XtSigma_invX_inv_vec.push_back(std::move(fit.XtSigma_invX_inv));
    model_fit.glmm_converged.push_back(fit.glmm_converged);
    model_fit.tau0.push_back(fit.tau(0));
    model_fit.XtWZ_vec.push_back(fit.XtWAkZ.front());
    model_fit.ZtSigma_invZ_diag_vec.push_back(fit.ZtASigma_invAZ.col(0));
    model_fit.ZtSigma_invX_vec.push_back(fit.ZtAkSigma_invX.front());
    model_fit.ZtASigma_invAZ_vec.push_back(std::move(fit.ZtASigma_invAZ));
    model_fit.ZtAkSigma_invX_vec.push_back(std::move(fit.ZtAkSigma_invX));
    model_fit.ZtAy_res_vec.push_back(std::move(fit.ZtAy_res));
    model_fit.XtWAkZ_vec.push_back(std::move(fit.XtWAkZ));
}

void store_glmm_sc_int(GLMM_SC_INT_MULTI& fit, int i, Eigen::MatrixXd& Y, ModelFit& model_fit) {
    Y.col(i) = fit.y_out;
    model_fit.W.row(i) = fit.mu_out;
    model_fit.XtWX_inv_vec.push_back(std::move(fit.XtWX_inv));
    model_fit.Xty_res_vec.push_back(std::move(fit.Xty_res));
    model_fit.XtSigma_invX_inv_vec.push_back(std::move(fit.XtSigma_invX_inv));
    model_fit.glmm_converged.push_back(fit.glmm_converged);
    model_fit.tau0.push_back(fit.tau(0));
    model_fit.XtWZ_vec.push_back(fit.XtWAkZ.front());
    model_fit.ZtSigma_invZ_diag_vec.push_back(fit.ZtASigma_invAZ.col(0));
    model_fit.ZtSigma_invX_vec.push_back(fit.ZtAkSigma_invX.front());
    model_fit.ZtASigma_invAZ_vec.push_back(std::move(fit.ZtASigma_invAZ));
    model_fit.ZtAkSigma_invX_vec.push_back(std::move(fit.ZtAkSigma_invX));
    model_fit.ZtAy_res_vec.push_back(std::move(fit.ZtAy_res));
    model_fit.XtWAkZ_vec.push_back(std::move(fit.XtWAkZ));
}

void interaction_trace_ratios(
    const Eigen::MatrixXd& P,
    const Eigen::VectorXd& w,
    const Eigen::MatrixXd& X,
    const std::vector<int>& interaction_inds,
    double tr,
    std::vector<double>& var_ratio,
    std::vector<double>& cross_ratio
) {
    const Eigen::Index n = w.size();
    const Eigen::MatrixXd XtWX_inv = (X.transpose() * w.asDiagonal() * X).ldlt().solve(
        Eigen::MatrixXd::Identity(X.cols(), X.cols()));
    Eigen::VectorXd pdiag = P.diagonal();
    Eigen::VectorXd adiag(n);
    for (Eigen::Index i = 0; i < n; ++i) {
        const double h = X.row(i).dot(XtWX_inv * X.row(i).transpose());
        adiag(i) = w(i) - w(i) * w(i) * h;
    }

    var_ratio.resize(interaction_inds.size());
    cross_ratio.resize(interaction_inds.size());
    const double nan_val = std::numeric_limits<double>::quiet_NaN();
    for (size_t k = 0; k < interaction_inds.size(); ++k) {
        const Eigen::VectorXd x = X.col(interaction_inds[k]);
        const double var_den = (x.array().square() * adiag.array()).sum();
        const double var_num = (x.array().square() * pdiag.array()).sum();
        var_ratio[k] = (std::isfinite(var_den) && std::abs(var_den) > 0.0) ? var_num / var_den : nan_val;

        const double cross_den = (x.array() * adiag.array()).sum();
        const double cross_num = (x.array() * pdiag.array()).sum();
        const double abs_den = (x.array().abs() * adiag.array().abs()).sum();
        const double fallback = (std::isfinite(tr) && std::isfinite(var_ratio[k]) && tr > 0.0 && var_ratio[k] > 0.0)
            ? std::sqrt(tr * var_ratio[k]) : nan_val;
        const bool signed_ok = std::isfinite(cross_den) && std::isfinite(cross_num) &&
            std::isfinite(abs_den) && abs_den > 0.0 &&
            std::abs(cross_den) >= 0.05 * abs_den;
        const double signed_ratio = signed_ok ? cross_num / cross_den : nan_val;
        cross_ratio[k] = (std::isfinite(signed_ratio) && signed_ratio > 0.0) ? signed_ratio : fallback;
    }
}
