#ifndef GLMM_SC_INT_DONOR_HPP
#define GLMM_SC_INT_DONOR_HPP

#include "GLMM_SC_Donor.hpp"
#include <Eigen/Eigenvalues>
#include <stdexcept>
#include <utility>

namespace donor_interaction {

using Eigen::Index;
using Eigen::MatrixXd;
using Eigen::VectorXd;
using DonorRows = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

// Upper triangle by row, including the diagonal.
inline Index packed_index(Index a, Index b, Index q) {
    return a * q - a * (a + 1) / 2 + b;
}

namespace detail {

constexpr double eps = std::numeric_limits<double>::epsilon();

inline const Eigen::Ref<VectorXd>& checked_sizes(const Eigen::Ref<MatrixXd>& X,
    const Eigen::Ref<VectorXd>& offset, const Eigen::Ref<VectorXd>& ns,
    const std::vector<int>& contexts) {
    if (!X.rows() || !ns.size() || offset.size() != X.rows() ||
        !X.allFinite() || !offset.allFinite() || contexts.empty()) {
        throw std::invalid_argument("Invalid donor interaction design");
    }
    Index remaining = X.rows();
    for (double size : ns) {
        if (!(size >= 1 && size <= remaining && std::floor(size) == size)) {
            throw std::invalid_argument("Invalid donor cell counts");
        }
        remaining -= static_cast<Index>(size);
    }
    if (remaining) throw std::invalid_argument("Donor cell counts do not cover the design");
    std::vector<bool> used(X.cols());
    for (int col : contexts) {
        if (col < 0 || col >= X.cols() || used[col]) {
            throw std::invalid_argument("Interaction columns must be distinct design columns");
        }
        used[col] = true;
    }
    return ns;
}

inline bool factor(Eigen::PartialPivLU<MatrixXd>& lu, const MatrixXd& mat) {
    if (!mat.allFinite()) return false;
    lu.compute(mat);
    return (lu.matrixLU().diagonal().array() != 0.).all() && lu.rcond() > mat.cols() * eps;
}

template<typename Row>
void unpack(const Row& packed, MatrixXd& out) {
    const Index q = out.rows();
    for (Index a = 0; a < q; ++a) {
        for (Index b = a; b < q; ++b) {
            out(a, b) = out(b, a) = packed(packed_index(a, b, q));
        }
    }
}

inline double relative_change(const VectorXd& x, const VectorXd& old, double tol) {
    return ((x - old).array().abs() / (x.array().abs() + old.array().abs() + tol)).maxCoeff();
}

} // namespace detail

struct CovarianceSpec {
    const bool diagonal;
    std::vector<std::pair<Index, Index>> pairs;

    explicit CovarianceSpec(Index q) : diagonal(q != 2) {
        if (!diagonal) {
            pairs = {{0, 0}, {0, 1}, {1, 1}};
            return;
        }
        for (Index a = 0; a < q; ++a) {
            pairs.emplace_back(a, a);
        }
    }

    VectorXd initial() const {
        if (!diagonal) return Eigen::Vector3d(1., .5, 1.);
        VectorXd tau = VectorXd::Constant(pairs.size(), 1e-4);
        tau(0) = 1.;
        return tau;
    }

    void matrix(const VectorXd& tau, MatrixXd& G) const {
        G.setZero();
        for (Index j = 0; j < tau.size(); ++j) {
            const auto pair = pairs[j];
            G(pair.first, pair.second) = G(pair.second, pair.first) = tau(j);
        }
    }

    bool feasible(const MatrixXd& G) const {
        if (!G.allFinite()) return false;
        if (!diagonal) {
            return G(0, 0) >= 0. && G(1, 1) >= 0. &&
                   G(0, 0) * G(1, 1) - G(0, 1) * G(0, 1) >= 0.;
        }
        return G.diagonal().minCoeff() >= 0.;
    }
};

} // namespace donor_interaction

// Shared by all genes; keep the context columns first in the cell design.
struct DonorInteractionDesign : DonorDesign {
    Eigen::Index K;
    std::vector<Eigen::Index> columns; // grouped -> input: donor, contexts, extra

    DonorInteractionDesign(const Eigen::Ref<Eigen::MatrixXd>& X,
                           const Eigen::Ref<Eigen::VectorXd>& offset,
                           const Eigen::Ref<Eigen::VectorXd>& ns,
                           const std::vector<int>& contexts)
        : DonorDesign(X, offset, donor_interaction::detail::checked_sizes(X, offset, ns, contexts)),
          K(contexts.size()), columns(donor_cols) {
        for (Eigen::Index k = 0; k < K; ++k) {
            const auto at = std::find(cell_cols.begin() + k, cell_cols.end(), contexts[k]);
            if (at == cell_cols.end()) {
                throw std::invalid_argument("Interaction columns must vary within at least one donor");
            }
            const Eigen::Index from = at - cell_cols.begin();
            if (from != k) {
                Z.col(k).swap(Z.col(from));
                std::iter_swap(cell_cols.begin() + k, at);
            }
        }
        columns.insert(columns.end(), cell_cols.begin(), cell_cols.end());
    }

    auto contexts() const { return Z.leftCols(K); }
    auto extra() const { return Z.rightCols(Z.cols() - K); }
};

namespace donor_interaction {

struct WorkingMoments {
    DonorRows S, B, response_correction;
    MatrixXd DZ;
    VectorXd extra_response_correction, raw_Z, det_S;

    WorkingMoments(Index n, Index q, Index m)
        : S(n, q * (q + 1) / 2), B(n * q, m), response_correction(n, q), DZ(m, m),
          extra_response_correction(m), raw_Z(m), det_S(q == 2 ? n : 0) {}
};

} // namespace donor_interaction

class GLMM_SC_INT_Donor {
    using Index = Eigen::Index;
    using MatrixXd = Eigen::MatrixXd;
    using VectorXd = Eigen::VectorXd;
    using DonorRows = donor_interaction::DonorRows;

    enum class Stage { FirstGLM, GLM, FirstPQL, PQL };

    const DonorInteractionDesign& design;
    const Eigen::Ref<VectorXd> y;
    const MatrixXd& A;
    const Index n, K, q, m, p, c;

    // Donor-major summaries: Q = R' Sigma^-1 R (packed by donor),
    // L = R' Sigma^-1 X, and r is the donor working residual.
    donor_interaction::WorkingMoments work;
    DonorRows u, Q, L, r;
    VectorXd delta, score, trace, raw_rhs, rhs;
    MatrixXd H, F, AI;
    Eigen::PartialPivLU<MatrixXd> h_lu, f_lu;

    // Parameters (fixed coefficients in grouped column order).
    const donor_interaction::CovarianceSpec covariance;
    VectorXd beta;
    MatrixXd G;
    int iter = 0;

public:
    // Scan summaries in input-column order, as in GLMM_SC_INT_MULTI.
    VectorXd mu_out, y_out, Xty_res;
    MatrixXd XtWX_inv, XtSigma_invX_inv, ZtASigma_invAZ, ZtAy_res;
    std::vector<MatrixXd> XtWAkZ, ZtAkSigma_invX;

    VectorXd tau;
    bool glmm_converged = false;

    bool fit() {
        if (!init_params()) return mark_failed();

        bool exhausted = false;
        while (iter < max_iter) {
            if (!update_mixed_system()) return mark_failed();

            const VectorXd beta_prev = beta, tau_prev = tau;
            update_beta();
            update_projected_response();
            update_u();
            // The BLUP and AI both use the incoming weights and covariance.
            if (!beta.allFinite() || !u.allFinite() || !update_tau(exhausted)) return mark_failed();

            ++iter;
            check_converge(beta_prev, tau_prev);
            if (!update_w()) return mark_failed();
            if (glmm_converged || (exhausted && q > 2)) break;
            exhausted = false;
        }

        if (at_covariance_boundary() || (exhausted && q > 2)) glmm_converged = false;
        if (!update_mixed_system() || !prepare_scan_summaries()) return mark_failed();
        compute_output();
        return true;
    }

    GLMM_SC_INT_Donor(const DonorInteractionDesign& design_, const Eigen::Ref<VectorXd>& y_)
        : design(design_), y(y_), A(design.A),
          n(design.n), K(design.K), q(K + 1), m(design.extra().cols()), p(A.cols()), c(design.c),
          work(n, q, m), u(DonorRows::Zero(n, q)), Q(n, work.S.cols()),
          L(n * q, c), r(n, q), delta(c), raw_rhs(c), rhs(c), H(c, c), F(c, c),
          h_lu(c), f_lu(c), covariance(q), beta(VectorXd::Zero(c)), G(q, q), tau(covariance.initial()),
          reduce_kernel(q == 2 ? &GLMM_SC_INT_Donor::compute_donor_mixed_moments<true>
                               : &GLMM_SC_INT_Donor::compute_donor_mixed_moments<false>),
          count_moments(n, q), extra_counts(m),
          intercept(n), weight(design.max_size), eta(design.max_size),
          correction(design.max_size), gz(m), h_i(q), Gz(q),
          slopes(n, K), gram_extra(m, m), weighted_A(n, p), donor_mixed(n, K + m),
          basis(design.max_size, q == 2 ? 0 : q),
          weighted_basis(design.max_size, std::max(q == 2 ? Index(0) : q, m)),
          S_i(q, q), Q_i(q, q), GTB_i(q, m), donor_system(q, q),
          donor_rhs(q, q + m + 1), donor_solution(q, q + m + 1),
          QJ(q, covariance.pairs.size()),
          V(c, covariance.pairs.size()), solved_L(c, q), Kii(q, q), donor_lu(q) {
        covariance.matrix(tau, G);
    }

private:
    bool prepare_response() {
        if (y.size() != design.N || !y.allFinite() || (y.array() < 0.).any() ||
            (y.array() > 0.).count() < 2) return false;
        for (Index i = 0; i < n; ++i) {
            const auto yi = y.segment(design.start(i), design.size(i));
            count_moments(i, 0) = yi.sum();
            count_moments.row(i).tail(K).noalias() =
                yi.transpose() * design.contexts().middleRows(design.start(i), design.size(i));
        }
        extra_counts.noalias() = design.extra().transpose() * y;
        return count_moments.allFinite() && extra_counts.allFinite();
    }

    // Refresh cell weights and collapse them into donor moments in one pass.
    bool update_w(Stage stage = Stage::PQL) {
        working_stage = stage;
        const bool first_glm = stage == Stage::FirstGLM;
        // For K=1, clip the working predictor from the first PQL step onward.
        const bool clip_working_predictor = q == 2 && (stage == Stage::FirstPQL || stage == Stage::PQL);
        intercept.noalias() = A * beta.head(p);
        intercept += u.col(0);
        slopes = u.rightCols(K).rowwise() + beta.segment(p, K).transpose();
        work.DZ.setZero();
        work.response_correction.setZero();
        work.extra_response_correction.setZero();
        work.raw_Z = extra_counts;

        for (Index i = 0; i < n; ++i) {
            if (!update_donor_weights(i, stage)) return false;
            const Index start = design.start(i), rows = design.size(i);
            const auto C = design.contexts().middleRows(start, rows);
            const auto Z = design.extra().middleRows(start, rows);
            const auto w = weight.head(rows);
            const auto raw = eta.head(rows);
            auto b = work.B.middleRows(i * q, q);
            auto s = work.S.row(i);
            if (q == 2) {
                const auto x = C.col(0);
                s << w.sum(), w.dot(x), (w.array() * x.array().square()).sum();
                double det = std::fma(s(0), s(2), -s(1) * s(1));
                if (det <= 1e-6 * s(0) * s(2)) {
                    // Centre the determinant calculation only, not the context.
                    const double mean = (w.array() * (x.array() - x(0))).sum() / s(0);
                    det = s(0) * (w.array() * (x.array() - x(0) - mean).square()).sum();
                }
                work.det_S(i) = det;
            } else {
                auto R = basis.topRows(rows);
                R.col(0).setOnes();
                R.rightCols(K) = C;
                auto WR = weighted_basis.topLeftCorner(rows, q);
                WR = R.array().colwise() * w.array();
                for (Index a = 0; a < q; ++a) {
                    for (Index j = a; j < q; ++j) {
                        s(donor_interaction::packed_index(a, j, q)) = R.col(a).dot(WR.col(j));
                    }
                }
            }
            if (m) {
                auto WZ = weighted_basis.topLeftCorner(rows, m);
                WZ = Z.array().colwise() * w.array();
                b.row(0) = WZ.colwise().sum();
                b.bottomRows(K).noalias() = C.transpose() * WZ;
                work.raw_Z -= b.row(0).transpose();
                for (Index j = 0; j < m; ++j) {
                    for (Index a = 0; a <= j; ++a) work.DZ(a, j) += Z.col(a).dot(WZ.col(j));
                }
            }
            if (first_glm || (clip_working_predictor && ((raw.array() < -30.).any() || (raw.array() > 30.).any()))) {
                auto v = correction.head(rows);
                if (first_glm) v = w.array() * (raw - design.offset.segment(start, rows)).array();
                else v = w.array() * (raw.array().max(-30.).min(30.) - raw.array());
                work.response_correction(i, 0) = v.sum();
                work.response_correction.row(i).tail(K).noalias() = v.transpose() * C;
                if (m) work.extra_response_correction.noalias() += Z.transpose() * v;
            }
        }
        work.DZ.triangularView<Eigen::StrictlyLower>() = work.DZ.transpose();
        return work.S.allFinite() && work.B.allFinite() && work.DZ.allFinite() &&
            work.response_correction.allFinite() && work.extra_response_correction.allFinite() && work.det_S.allFinite();
    }

    bool update_mixed_system() {
        return (this->*reduce_kernel)() && factor_mixed_system();
    }

    // Assemble and factor X' Sigma^-1 X and build the RHS for the beta increment.
    bool factor_mixed_system() {
        const auto factor_H = [&] {
            assemble_fixed_effect_gram(Q, L.rightCols(m), gram_extra, H);
            return donor_interaction::detail::factor(h_lu, H);
        };
        // Rebuild the extra block before factoring if subtraction lost precision.
        const bool use_residual_gram_first = m &&
            !(gram_extra.diagonal().array() > 1e-8 * work.DZ.diagonal().array()).all();
        if (use_residual_gram_first && !recompute_extra_gram_from_residuals()) return false;

        if (!factor_H()) {
            // Retry only when an extra block exists and it hasn't been rebuilt yet.
            if (!m || use_residual_gram_first) return false;
            if (!recompute_extra_gram_from_residuals()) return false;
            if (!factor_H()) return false;
        }
        assemble_fixed_effect_rhs(r, gz, rhs);
        return rhs.allFinite();
    }

    void update_beta() {
        delta = h_lu.solve(rhs);
        beta += delta;
    }

    // Donor-level counterpart of update_Py_tilde(): keep only r = R' P t.
    void update_projected_response() {
        for (Index i = 0; i < n; ++i) {
            r.row(i).noalias() -= delta.transpose() * L.middleRows(i * q, q).transpose();
        }
    }

    void update_u() {
        u.noalias() = r * G;
    }

    void compute_average_information() {
        const Index d = covariance.pairs.size();
        AI.setZero(d, d);
        score.setZero(d);
        trace.setZero(d);
        V.setZero();
        for (Index i = 0; i < n; ++i) {
            donor_interaction::detail::unpack(Q.row(i), Q_i);
            const auto Li = L.middleRows(i * q, q);
            solved_L = h_lu.solve(Li.transpose());
            Kii = Q_i;
            Kii.noalias() -= Li * solved_L;
            for (Index j = 0; j < d; ++j) {
                const Index a = covariance.pairs[j].first, b = covariance.pairs[j].second;
                const double ra = r(i, a), rb = r(i, b);
                trace(j) += a == b ? Kii(a, a) : Kii(a, b) + Kii(b, a);
                score(j) += a == b ? ra * ra : 2 * ra * rb;
                V.col(j).noalias() += rb * Li.row(a).transpose();
                QJ.col(j) = rb * Q_i.col(a);
                if (a != b) {
                    V.col(j).noalias() += ra * Li.row(b).transpose();
                    QJ.col(j).noalias() += ra * Q_i.col(b);
                }
            }
            for (Index j = 0; j < d; ++j) {
                const Index a = covariance.pairs[j].first, b = covariance.pairs[j].second;
                for (Index l = j; l < d; ++l) {
                    AI(j, l) += r(i, b) * QJ(a, l) + (a != b ? r(i, a) * QJ(b, l) : 0.);
                }
            }
        }
        score -= trace;
        AI.noalias() -= V.transpose() * h_lu.solve(V);
        AI.triangularView<Eigen::StrictlyLower>() = AI.transpose();
    }

    bool prepare_scan_summaries() {
        assemble_fixed_effect_gram(work.S, work.B, work.DZ, F);
        if (!donor_interaction::detail::factor(f_lu, F)) return false;
        // The scan uses raw y - mu moments, not the working residual used in the fit.
        ZtAy_res = count_moments - work.S.leftCols(q);
        assemble_fixed_effect_rhs(ZtAy_res, work.raw_Z, raw_rhs);
        return raw_rhs.allFinite();
    }

    // R_i' W_i X_i, before applying the random-effect covariance correction.
    void compute_weighted_random_fixed_crossproduct(Index i, MatrixXd& U) const {
        const auto s = work.S.row(i);
        U.leftCols(p).noalias() = s.head(q).transpose() * A.row(i);
        for (Index a = 0; a < q; ++a) {
            for (Index b = 1; b < q; ++b) {
                U(a, p + b - 1) = s(donor_interaction::packed_index(std::min(a, b), std::max(a, b), q));
            }
        }
        if (m) U.rightCols(m) = work.B.middleRows(i * q, q);
    }

    static constexpr int max_iter = 50;
    static constexpr double tol = 1e-5;
    using Reduction = bool (GLMM_SC_INT_Donor::*)();
    const Reduction reduce_kernel;
    Stage working_stage = Stage::PQL;
    DonorRows count_moments;
    VectorXd extra_counts;
    // Reused scratch space for one donor block.
    VectorXd intercept, weight, eta, correction, gz, h_i, Gz;
    MatrixXd slopes, gram_extra, weighted_A, donor_mixed, basis, weighted_basis;
    MatrixXd S_i, Q_i, GTB_i, donor_system, donor_rhs, donor_solution;
    MatrixXd QJ, V, solved_L, Kii;
    Eigen::PartialPivLU<MatrixXd> donor_lu;

    void allocate_output() {
        mu_out.resize(n);
        y_out.resize(n);
        Xty_res.resize(c);
        XtWX_inv.resize(c, c);
        XtSigma_invX_inv.resize(c, c);
        ZtASigma_invAZ.resize(n, q * q);
        ZtAy_res.resize(n, q);
        XtWAkZ.resize(q);
        ZtAkSigma_invX.resize(q);
        for (Index a = 0; a < q; ++a) {
            XtWAkZ[a].resize(c, n);
            ZtAkSigma_invX[a].resize(n, c);
        }
    }

    void compute_output() {
        allocate_output();
        mu_out = work.S.col(0);
        y_out = ZtAy_res.col(0);
        const MatrixXd fi = f_lu.inverse(), hi = h_lu.inverse();
        const auto& cols = design.columns;
        Xty_res(cols) = raw_rhs;
        XtWX_inv(cols, cols) = fi;
        XtSigma_invX_inv(cols, cols) = hi;
        MatrixXd Ui(q, c);
        for (Index i = 0; i < n; ++i) {
            compute_weighted_random_fixed_crossproduct(i, Ui);
            for (Index a = 0; a < q; ++a) {
                XtWAkZ[a](cols, i) = Ui.row(a).transpose();
                ZtAkSigma_invX[a](i, cols) = L.row(i * q + a);
            }
        }
        for (Index a = 0; a < q; ++a) {
            for (Index b = a; b < q; ++b) {
                const auto block = Q.col(donor_interaction::packed_index(a, b, q));
                ZtASigma_invAZ.col(a * q + b) = block;
                if (a != b) ZtASigma_invAZ.col(b * q + a) = block;
            }
        }
    }

    bool mark_failed() {
        allocate_output();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        glmm_converged = false;
        tau.setConstant(nan);
        mu_out.setConstant(nan);
        y_out.setConstant(nan);
        Xty_res.setConstant(nan);
        XtWX_inv.setConstant(nan);
        XtSigma_invX_inv.setConstant(nan);
        ZtASigma_invAZ.setConstant(nan);
        ZtAy_res.setConstant(nan);
        for (auto& mat : XtWAkZ) mat.setConstant(nan);
        for (auto& mat : ZtAkSigma_invX) mat.setConstant(nan);
        return false;
    }

    bool init_params() {
        return prepare_response() && fit_glm() && update_w(Stage::FirstPQL);
    }

    void check_converge(const VectorXd& beta_prev, const VectorXd& tau_prev) {
        const double beta_change = donor_interaction::detail::relative_change(beta, beta_prev, tol);
        const double tau_change = donor_interaction::detail::relative_change(tau, tau_prev, tol);
        glmm_converged = 2 * std::max(beta_change, tau_change) < tol;
    }

    bool at_covariance_boundary() const {
        if (covariance.diagonal) return G.diagonal().minCoeff() <= 1e-8;
        return tau(0) <= 1e-8 || tau(2) <= 1e-8 || G.determinant() <= 1e-8 * tau(0) * tau(2);
    }

    bool fit_glm() {
        // First IRLS response: log(y+.1)-offset +(y-mu)/mu. Subsequent
        // means are not clipped by the Poisson GLM (even for K=1).
        double previous_dev = 1.;
        for (int step = 0; step < 25; ++step) {
            if (!update_w(step == 0 ? Stage::FirstGLM : Stage::GLM)) return false;
            assemble_fixed_effect_gram(work.S, work.B, work.DZ, F);
            r = count_moments - work.S.leftCols(q) + work.response_correction;
            gz = work.raw_Z + work.extra_response_correction;
            assemble_fixed_effect_rhs(r, gz, rhs);
            Eigen::ColPivHouseholderQR<MatrixXd> qr(F);
            beta += qr.solve(rhs);
            if (!beta.allFinite()) return false;

            intercept.noalias() = A * beta.head(p);
            slopes.rowwise() = beta.segment(p, K).transpose();
            double dev = 0.;
            for (Index i = 0; i < n; ++i) {
                if (!update_donor_weights(i, Stage::GLM)) return false;
                for (Index j = 0; j < design.size(i); ++j) {
                    const double yy = y(design.start(i) + j);
                    dev += yy == 0. ? weight(j) : yy * (std::log(yy) - eta(j)) - yy + weight(j);
                }
            }
            dev *= 2.;
            if (!std::isfinite(dev)) return false;
            if (std::abs(dev - previous_dev) / (.1 + std::abs(dev)) < 1e-8) return true;
            previous_dev = dev;
        }
        return true;
    }

    bool update_donor_weights(Index i, Stage stage) {
        const Index start = design.start(i), rows = design.size(i);
        auto w = weight.head(rows);
        auto raw = eta.head(rows);
        if (stage == Stage::FirstGLM) {
            w = y.segment(start, rows).array() + .1;
            raw = w.array().log();
        } else {
            const auto C = design.contexts().middleRows(start, rows);
            if (q == 2) raw = C.col(0) * slopes(i, 0);
            else raw.noalias() = C * slopes.row(i).transpose();
            if (m) raw.noalias() += design.extra().middleRows(start, rows) * beta.tail(m);
            raw.array() += design.offset.segment(start, rows).array() + intercept(i);
            if (!raw.allFinite()) return false;
            // The first PQL step keeps the unclipped GLM weights, even for K=1.
            if (q == 2 && stage == Stage::PQL) w = raw.array().max(-30.).min(30.).exp();
            else w = raw.array().exp();
        }
        // Keep the representable range of the archived Poisson weight formula.
        return (w.array() >= 2e-154).all() && (w.array() <= 6e153).all();
    }

    template<bool FastTwo>
    bool compute_donor_mixed_moments() {
        gram_extra = work.DZ;
        gz = work.raw_Z + work.extra_response_correction;
        for (Index i = 0; i < n; ++i) {
            if (!solve_donor_system<FastTwo>(i)) return false;
            for (Index a = 0; a < q; ++a) {
                for (Index j = a; j < q; ++j) Q(i, donor_interaction::packed_index(a, j, q)) = Q_i(a, j);
            }
            const auto Tz = donor_solution.col(q + m);
            h_i.noalias() = Q_i * u.row(i).transpose();
            r.row(i) = (h_i + Tz).transpose(); // Before projection off the fixed effects.

            auto Li = L.middleRows(i * q, q);
            Li.leftCols(p).noalias() = Q_i.col(0) * A.row(i);
            Li.middleCols(p, K) = Q_i.rightCols(K);
            if (m) {
                const auto B = donor_rhs.middleCols(q, m);
                const auto TB = donor_solution.middleCols(q, m);
                GTB_i.noalias() = G * TB;
                Gz.noalias() = G * Tz;
                gram_extra.noalias() -= B.transpose() * GTB_i;
                gz.noalias() -= B.transpose() * Gz;
                gz.noalias() += TB.transpose() * u.row(i).transpose();
                Li.rightCols(m) = TB;
            }
        }
        return true;
    }

    template<bool FastTwo>
    bool solve_donor_system(Index i) {
        // Solve the same system for [S, B, corrected residual] in both kernels.
        const auto s = work.S.row(i);
        donor_interaction::detail::unpack(s, S_i);
        donor_rhs.leftCols(q) = S_i;
        donor_rhs.middleCols(q, m) = work.B.middleRows(i * q, q);
        donor_rhs.col(q + m) = (count_moments.row(i) + work.response_correction.row(i) - s.head(q)).transpose();
        donor_system.noalias() = S_i * G;
        donor_system.diagonal().array() += 1.;
        if (FastTwo) {
            using Eigen::Matrix2d;
            const double det_g = G(0, 0) * G(1, 1) - G(1, 0) * G(0, 1);
            const double det_s = work.det_S(i);
            const double denom = 1. + (S_i.cwiseProduct(G)).sum() + det_s * det_g;
            if (denom > 0. && std::isfinite(denom)) {
                const Matrix2d T = (Matrix2d() << donor_system(1, 1), -donor_system(0, 1),
                                 -donor_system(1, 0), donor_system(0, 0)).finished() / denom;
                const Matrix2d adj_g = (Matrix2d() << G(1, 1), -G(0, 1), -G(1, 0), G(0, 0)).finished();
                donor_solution.leftCols<2>() = (S_i + det_s * adj_g) / denom;
                donor_solution.rightCols(m + 1).noalias() = T * donor_rhs.rightCols(m + 1);
                if (accept_donor_solution()) return true;
            }
            // Retry this block only; both kernels solve the same frozen system.
        }
        donor_lu.compute(donor_system);
        if ((donor_lu.matrixLU().diagonal().array() == 0.).any()) return false;
        donor_solution = donor_lu.solve(donor_rhs);
        return accept_donor_solution();
    }

    bool accept_donor_solution() {
        if (!donor_solution.allFinite()) return false;
        // Per-column backward error: a large moment must not mask a failed residual solve.
        const double system_scale = donor_system.cwiseAbs().rowwise().sum().maxCoeff();
        for (Index j = 0; j < donor_rhs.cols(); ++j) {
            const double error = (donor_system * donor_solution.col(j) - donor_rhs.col(j))
                .lpNorm<Eigen::Infinity>();
            const double scale = donor_rhs.col(j).lpNorm<Eigen::Infinity>() +
                system_scale * donor_solution.col(j).lpNorm<Eigen::Infinity>();
            if (!std::isfinite(error) || !std::isfinite(scale) || error > 128 * q * donor_interaction::detail::eps * scale) return false;
        }
        const auto Q_raw = donor_solution.leftCols(q);
        const double asymmetry = (Q_raw - Q_raw.transpose()).cwiseAbs().maxCoeff();
        if (asymmetry > 1e-8 * Q_raw.cwiseAbs().maxCoeff()) return false;
        Q_i = .5 * (Q_raw + Q_raw.transpose());
        return true;
    }

    bool recompute_extra_gram_from_residuals() {
        // For each donor, Z' Sigma^-1 Z = E' W E + P' P,
        // where E = Z - R G TB, P = root' TB and G = root root'.
        Eigen::SelfAdjointEigenSolver<MatrixXd> eigen(G);
        if (eigen.info() != Eigen::Success) return false;
        const MatrixXd root = eigen.eigenvectors() * eigen.eigenvalues().cwiseMax(0.).cwiseSqrt().asDiagonal();
        MatrixXd penalty(q, m);
        gram_extra.setZero();
        for (Index i = 0; i < n; ++i) {
            const Index start = design.start(i), rows = design.size(i);
            const auto C = design.contexts().middleRows(start, rows);
            const auto Z = design.extra().middleRows(start, rows);
            if (!update_donor_weights(i, working_stage)) return false;
            const auto TB = L.middleRows(i * q, q).rightCols(m);
            GTB_i.noalias() = G * TB;
            auto residual = weighted_basis.topLeftCorner(rows, m);
            residual.noalias() = C * GTB_i.bottomRows(K);
            residual = Z - residual;
            residual.rowwise() -= GTB_i.row(0);
            residual.array().colwise() *= weight.head(rows).cwiseSqrt().array();
            penalty.noalias() = root.transpose() * TB;
            gram_extra.noalias() += residual.transpose() * residual;
            gram_extra.noalias() += penalty.transpose() * penalty;
        }
        return gram_extra.allFinite();
    }

    // Build X' W X or X' Sigma^-1 X from donor moments and the extra-covariate block.
    void assemble_fixed_effect_gram(const DonorRows& random_gram,
                                    const Eigen::Ref<const DonorRows>& random_extra,
                                    const MatrixXd& extra_gram, MatrixXd& out) {
        weighted_A = A.array().colwise() * random_gram.col(0).array();
        out.topLeftCorner(p, p).noalias() = A.transpose() * weighted_A;
        donor_mixed.leftCols(K) = random_gram.middleCols(1, K);
        out.bottomRightCorner(K + m, K + m).setZero();
        for (Index i = 0; i < n; ++i) {
            for (Index a = 1; a < q; ++a) {
                for (Index j = a; j < q; ++j) {
                    out(p + a - 1, p + j - 1) += random_gram(i, donor_interaction::packed_index(a, j, q));
                }
            }
            if (m) {
                donor_mixed.row(i).tail(m) = random_extra.row(i * q);
                out.block(p, p + K, K, m) += random_extra.middleRows(i * q + 1, K);
            }
        }
        out.topRightCorner(p, K + m).noalias() = A.transpose() * donor_mixed;
        if (m) out.bottomRightCorner(m, m) = extra_gram;
        out.triangularView<Eigen::StrictlyLower>() = out.transpose();
    }

    // Map donor intercept moments through A, sum context moments, and append extra moments.
    template<typename Rows>
    void assemble_fixed_effect_rhs(const Eigen::MatrixBase<Rows>& donor_moments,
                                   const VectorXd& extra_moments, VectorXd& out) const {
        out.head(p).noalias() = A.transpose() * donor_moments.col(0);
        out.segment(p, K) = donor_moments.rightCols(K).colwise().sum().transpose();
        if (m) out.tail(m) = extra_moments;
    }

    bool update_tau(bool& exhausted) {
        compute_average_information();
        if (!score.allFinite()) return false;
        Eigen::PartialPivLU<MatrixXd> lu;
        if (!donor_interaction::detail::factor(lu, AI)) return false;
        const VectorXd step = lu.solve(score);
        if (!step.allFinite()) return false;
        const double damping = std::pow(.9, iter / 10);
        VectorXd trial(tau.size());
        MatrixXd G_trial(q, q);
        for (double scale = damping; scale >= 1e-10; scale *= .5) {
            trial = tau + scale * step;
            covariance.matrix(trial, G_trial);
            if (covariance.feasible(G_trial)) {
                tau.swap(trial);
                G.swap(G_trial);
                return true;
            }
        }
        exhausted = true;
        return true;
    }
};

#endif
