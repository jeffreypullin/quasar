#ifndef GLMM_SC_DONOR_HPP
#define GLMM_SC_DONOR_HPP

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

// Design shared by every gene: donor-constant and cell-varying columns.
struct DonorDesign {
    const Eigen::Ref<Eigen::VectorXd> offset;
    Eigen::Index N;
    Eigen::Index c;
    Eigen::Index n;
    Eigen::Index max_size;
    Eigen::MatrixXd A;
    Eigen::MatrixXd Z;
    std::vector<Eigen::Index> starts;
    std::vector<Eigen::Index> donor_cols;
    std::vector<Eigen::Index> cell_cols;

    DonorDesign(
        const Eigen::Ref<Eigen::MatrixXd> X,
        const Eigen::Ref<Eigen::VectorXd> offset_,
        const Eigen::Ref<Eigen::VectorXd> ns
    ) :
        offset(offset_)
    {
        N = X.rows();
        c = X.cols();
        n = ns.size();
        max_size = 0;
        starts.reserve(n + 1);
        starts.push_back(0);
        for (double size : ns) {
            const Eigen::Index count = static_cast<Eigen::Index>(size);
            starts.push_back(starts.back() + count);
            max_size = std::max(max_size, count);
        }

        for (Eigen::Index j = 0; j < c; ++j) {
            bool constant = true;
            for (Eigen::Index i = 0; i < n && constant; ++i) {
                constant = (X.col(j).segment(start(i), size(i)).array() == X(start(i), j)).all();
            }
            (constant ? donor_cols : cell_cols).push_back(j);
        }
        A.resize(n, donor_cols.size());
        Z.resize(N, cell_cols.size());
        for (Eigen::Index j = 0; j < A.cols(); ++j) {
            for (Eigen::Index i = 0; i < A.rows(); ++i) {
                A(i, j) = X(start(i), donor_cols[j]);
            }
        }
        for (Eigen::Index j = 0; j < Z.cols(); ++j) {
            Z.col(j) = X.col(cell_cols[j]);
        }
    };

    Eigen::Index start(Eigen::Index i) const { return starts[i]; }
    Eigen::Index size(Eigen::Index i) const { return starts[i + 1] - starts[i]; }
};

class GLMM_SC_Donor {
    
    private:
        const DonorDesign& design;
        const Eigen::Ref<Eigen::VectorXd> y;
        const Eigen::Ref<Eigen::VectorXd> offset;
        const Eigen::MatrixXd& A;
        const Eigen::MatrixXd& Z;
        const std::vector<Eigen::Index>& donor_cols;
        const std::vector<Eigen::Index>& cell_cols;
        const Eigen::Index N;
        const Eigen::Index c;
        const Eigen::Index n;
        const double tol = 1e-5;
        const int max_iter = 50;

    public:

        // Response summaries and weighted normal equations in input column order.
        Eigen::VectorXd Y;
        Eigen::VectorXd T;
        Eigen::VectorXd M;
        Eigen::VectorXd d;
        Eigen::VectorXd q;
        Eigen::MatrixXd B;
        Eigen::MatrixXd C;
        Eigen::MatrixXd F;
        Eigen::MatrixXd H;
        Eigen::MatrixXd XtSigma_invX_inv;
        Eigen::MatrixXd ZtSigma_invX;
        Eigen::VectorXd u; // stored in donor order
        double cy = 0;

        // Scratch storage reused across donors and iterations.
        Eigen::MatrixXd centred;
        Eigen::MatrixXd scaled;
        Eigen::MatrixXd L;
        Eigen::VectorXd weights;
        Eigen::VectorXd alpha;
        Eigen::VectorXd gamma;
        Eigen::VectorXd ell;
        Eigen::VectorXd delta;
        Eigen::VectorXd rhs;
        Eigen::VectorXd t;
        Eigen::VectorXd r;
        Eigen::VectorXd b;
        Eigen::VectorXd projected;
        Eigen::PartialPivLU<Eigen::MatrixXd> lu;
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr;

        // Output.
        Eigen::VectorXd y_out;
        Eigen::VectorXd mu_out;
        Eigen::MatrixXd XtWX_inv;
        Eigen::VectorXd Xty_res;
        Eigen::MatrixXd XtWZ;
        // Diagonal of Z^T Sigma^{-1} Z: mu_i / (1 + sigma2 * mu_i).
        Eigen::VectorXd ZtSigma_invZ_diag;

        // Parameters
        Eigen::VectorXd beta;
        Eigen::VectorXd beta_prev;
        double sigma2;
        double sigma2_prev;

        // Control parameters.
        bool glmm_converged;
        int iter;
        double step_size;

        Eigen::Index start(Eigen::Index i) const { return design.start(i); }
        Eigen::Index size(Eigen::Index i) const { return design.size(i); }

        void allocate() {
            M.resize(n);
            d.resize(n);
            q.resize(n);
            B.resize(n, c);
            C.resize(Z.cols(), Z.cols());
            F.resize(n, c);
            H.resize(c, c);
            centred.resize(design.max_size, Z.cols() > 1 ? Z.cols() : 0);
            scaled.resizeLike(centred);
            XtWX_inv.resize(c, c);
            XtSigma_invX_inv.resize(c, c);
            L.resize(c, n);
            weights.resize(design.max_size);
            alpha.resize(A.cols());
            gamma.resize(Z.cols());
            ell.resize(n);
            delta.resize(c);
            rhs.resize(c);
            t.resize(n);
            r.resize(n);
            b.resize(c);
            projected.resize(c);
            for (Eigen::Index j = 0; j < A.cols(); ++j) {
                B.col(donor_cols[j]) = A.col(j);
            }
        }

        bool accumulate(Eigen::Index i, const Eigen::Ref<const Eigen::VectorXd>& w) {
            // Outside this range the original reciprocal/squared-reciprocal
            // weight calculation may overflow or lose precision to subnormals.
            constexpr double lower = 2e-154, upper = 6e153;
            if (!(w.array() >= lower).all() || !(w.array() <= upper).all()) {
                return false;
            }
            M(i) = w.sum();
            const Eigen::Index k = Z.cols();
            if (k == 0) {
                return true;
            }

            const auto z = Z.middleRows(start(i), size(i));
            if (k == 1) {
                const double mean = z.col(0).dot(w) / M(i);
                B(i, cell_cols[0]) = mean;
                C(0, 0) += (w.array() * (z.col(0).array() - mean).square()).sum();
            } else {
                auto e = centred.topRows(z.rows());
                auto we = scaled.topRows(z.rows());
                for (Eigen::Index j = 0; j < k; ++j) {
                    const double mean = z.col(j).dot(w) / M(i);
                    B(i, cell_cols[j]) = mean;
                    e.col(j) = z.col(j).array() - mean;
                }
                we = e.array().colwise() * w.array();
                C.noalias() += e.transpose() * we;
            }
            return true;
        }

        bool invert(Eigen::MatrixXd& inverse) {
            // Match the dense inverse used by GLMM_SC, rejecting rank-deficient systems.
            lu.compute(H);
            if ((lu.matrixLU().diagonal().array() == 0).any() ||
                !(lu.rcond() > H.cols() * std::numeric_limits<double>::epsilon())) {
                return false;
            }
            inverse = lu.inverse();
            return inverse.allFinite();
        }

        bool prepare_response() {
            if (y.size() != N || !y.allFinite() || (y.array() < 0).any()) {
                return false;
            }
            Y.resize(n);
            for (Eigen::Index i = 0; i < n; ++i) {
                Y(i) = y.segment(start(i), size(i)).sum();
            }
            const double total = Y.sum();
            // All-zero counts have no finite Poisson intercept estimate.
            if (!(total > 0) || !std::isfinite(total)) {
                return false;
            }
            T.resize(c);
            for (Eigen::Index j = 0; j < A.cols(); ++j) {
                T(donor_cols[j]) = A.col(j).dot(Y);
            }
            for (Eigen::Index j = 0; j < Z.cols(); ++j) {
                T(cell_cols[j]) = Z.col(j).dot(y);
            }
            double ylogy = 0;
            for (Eigen::Index j = 0; j < y.size(); ++j) {
                if (y(j) > 0) {
                    ylogy += y(j) * std::log(y(j));
                }
            }
            cy = ylogy - y.dot(offset) - total;
            return T.allFinite() && std::isfinite(cy);
        }

        // Poisson working weights are the fitted means. Accumulate their moments
        // directly from donor blocks instead of storing a full working vector.
        bool update_w() {
            for (Eigen::Index j = 0; j < alpha.size(); ++j) {
                alpha(j) = beta(donor_cols[j]);
            }
            for (Eigen::Index j = 0; j < gamma.size(); ++j) {
                gamma(j) = beta(cell_cols[j]);
            }
            ell.noalias() = A * alpha;
            ell += u;
            C.setZero();
            for (Eigen::Index i = 0; i < n; ++i) {
                const Eigen::Index first = start(i), rows = size(i);
                auto w = weights.head(rows);
                if (gamma.size()) {
                    w.noalias() = Z.middleRows(first, rows) * gamma;
                    w = (w.array() + offset.segment(first, rows).array() + ell(i)).exp();
                } else {
                    w = (offset.segment(first, rows).array() + ell(i)).exp();
                }
                if (!accumulate(i, w)) {
                    return false;
                }
            }
            return true;
        }

        bool update_weighted_XtX(double variance) {
            d = (1 + variance * M.array()).inverse();
            q = M.array() * d.array();
            F = B.array().colwise() * q.array();
            H.noalias() = B.transpose() * F;
            for (Eigen::Index j = 0; j < C.cols(); ++j) {
                for (Eigen::Index i = 0; i < C.rows(); ++i) {
                    H(cell_cols[i], cell_cols[j]) += C(i, j);
                }
            }
            return (d.array() > 0).all() && H.allFinite();
        }

        bool initial_equations(Eigen::VectorXd& h) {
            h.setZero(c);
            C.setZero();
            for (Eigen::Index i = 0; i < n; ++i) {
                const Eigen::Index first = start(i), rows = size(i);
                const auto yi = y.segment(first, rows);
                auto w = weights.head(rows);
                w = yi.array() + 0.1; // Poisson::init
                if (!accumulate(i, w)) {
                    return false;
                }
                // Reuse the donor buffer for the initial weighted working response.
                w = w.array() * (w.array().log() - offset.segment(first, rows).array())
                    + (yi - w).array();
                const double sum = w.sum();
                for (Eigen::Index j = 0; j < A.cols(); ++j) {
                    h(donor_cols[j]) += A(i, j) * sum;
                }
                for (Eigen::Index j = 0; j < Z.cols(); ++j) {
                    h(cell_cols[j]) += Z.col(j).segment(first, rows).dot(w);
                }
            }
            return h.allFinite() && update_weighted_XtX(0);
        }

        bool update_XtSigma_invX_inv() {
            return update_weighted_XtX(sigma2) && invert(XtSigma_invX_inv);
        }

        void update_beta() {
            t = d.array() * (M.array() * u.array() + (Y - M).array());
            // T + B'(t - Y), evaluating the donor-only block directly to avoid
            // cancelling two large donor totals.
            r = t - Y;
            for (Eigen::Index j : donor_cols) {
                rhs(j) = B.col(j).dot(t);
            }
            for (Eigen::Index j : cell_cols) {
                rhs(j) = T(j) + B.col(j).dot(r);
            }
            delta.noalias() = XtSigma_invX_inv * rhs;
            beta_prev = beta;
            beta += delta;
        }

        void update_u() {
            r = t;
            r.noalias() -= F * delta;
            u = sigma2 * r;
        }

        double compute_trPOmega() {
            L.noalias() = XtSigma_invX_inv * F.transpose();
            return q.sum() - (F.array() * L.transpose().array()).sum();
        }

        bool update_sigma2() {
            const double tau = compute_trPOmega();
            b.noalias() = F.transpose() * r;
            projected.noalias() = XtSigma_invX_inv * b;
            const double score = r.squaredNorm() - tau;
            const double ai = (q.array() * r.array().square()).sum() - b.dot(projected);
            if (!(ai > 0) || !std::isfinite(ai)) {
                return false;
            }
            const double ratio = score / ai;
            if (!std::isfinite(ratio) || !std::isfinite(sigma2 + step_size * ratio)) {
                return false;
            }

            sigma2_prev = sigma2;
            double step = step_size;
            for (;;) {
                sigma2 = sigma2_prev + step * ratio;
                if (sigma2 < tol && sigma2_prev < tol) {
                    sigma2 = 0;
                }
                if (sigma2 >= 0) {
                    break;
                }
                step *= 0.5;
            }
            return true;
        }

        void update_step_size() {
            if ((iter + 1) % 10 == 0) {
                step_size *= 0.9;
            }
        }

        void check_converge() {
            const double b_diff = ((beta - beta_prev).array().abs() /
                (beta.array().abs() + beta_prev.array().abs() + tol)).maxCoeff();
            const double v_diff = std::abs(sigma2 - sigma2_prev) /
                (std::abs(sigma2) + std::abs(sigma2_prev) + tol);
            glmm_converged = 2 * std::max(b_diff, v_diff) < tol;
        }

        bool compute_output() {
            if (!update_weighted_XtX(0) || !invert(XtWX_inv)) {
                return false;
            }
            XtWZ = F.transpose();
            Xty_res = T;
            Xty_res.noalias() -= B.transpose() * M;
            mu_out = M;
            y_out = Y - M;

            if (!update_XtSigma_invX_inv()) {
                return false;
            }
            ZtSigma_invX = F;
            ZtSigma_invZ_diag = q;
            return Xty_res.allFinite();
        }

        GLMM_SC_Donor(
            const DonorDesign& design_,
            const Eigen::Ref<Eigen::VectorXd> y_
        ) :
            design(design_),
            y(y_),
            offset(design.offset),
            A(design.A),
            Z(design.Z),
            donor_cols(design.donor_cols),
            cell_cols(design.cell_cols),
            N(design.N),
            c(design.c),
            n(design.n),
            lu(c),
            qr(c, c)
        {
            init_params();
        };

        bool fit_glm() {
            if (!initial_equations(rhs)) {
                return false;
            }
            double dev = 1;
            constexpr double glm_tol = 1e-8;
            for (int j = 0; j < 25; ++j) {
                if (j != 0) {
                    if (!update_weighted_XtX(0)) {
                        return false;
                    }
                    rhs.noalias() = H * beta;
                    rhs += T;
                    rhs.noalias() -= B.transpose() * M;
                }
                qr.compute(H);
                if (qr.rank() != H.cols()) {
                    return false;
                }
                XtWX_inv = qr.inverse();
                beta.noalias() = XtWX_inv * rhs;
                if (!beta.allFinite() || !update_w()) {
                    return false;
                }

                const double old = dev;
                dev = 2 * (cy - T.dot(beta) + M.sum());
                if (!std::isfinite(dev)) {
                    return false;
                }
                if (std::abs(dev - old) / (0.1 + std::abs(dev)) < glm_tol) {
                    break;
                }
            }
            return true;
        }

        void init_params() {
            allocate();
            sigma2 = 0.01;
            step_size = 1;
            iter = 0;
            glmm_converged = false;
            u.setZero(n);
            if (!prepare_response() || !fit_glm()) {
                mark_failed();
            }
        }

        void mark_failed() {
            // Give failed fits correctly sized outputs for the score test.
            const double nan = std::numeric_limits<double>::quiet_NaN();
            glmm_converged = false;
            sigma2 = nan;
            mu_out.setConstant(n, nan);
            y_out.setConstant(n, nan);
            Xty_res.setConstant(c, nan);
            ZtSigma_invZ_diag.setConstant(n, nan);
            XtWX_inv.setConstant(c, c, nan);
            XtWZ.setConstant(c, n, nan);
            ZtSigma_invX.setConstant(n, c, nan);
            XtSigma_invX_inv.setConstant(c, c, nan);
        }

        void fit() {
            if (std::isnan(sigma2)) {
                return;
            }

            while (iter < max_iter) {
                if (!update_XtSigma_invX_inv()) {
                    return mark_failed();
                }
                update_beta();
                update_u();
                // The variance update still uses the incoming weights and information.
                if (!beta.allFinite() || !u.allFinite() || !update_sigma2()) {
                    return mark_failed();
                }
                if (!update_w()) {
                    return mark_failed();
                }

                check_converge();
                if (glmm_converged) {
                    break;
                }
                update_step_size();
                ++iter;
            }
            if (!glmm_converged || sigma2 > 5 || !compute_output()) {
                mark_failed();
            }
        }
};

#endif
