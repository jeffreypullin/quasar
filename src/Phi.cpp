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

#include <Eigen/Dense>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/trigamma.hpp>
#include <cmath>
#include <iostream>
#include <brent_fmin.hpp>

double theta_score(Eigen::VectorXd y, Eigen::VectorXd mu, double theta) {
    
    double score = 0.0;
    for (int i = 0; i < y.size(); ++i) {
        score += boost::math::digamma(theta + y(i)) 
                 - boost::math::digamma(theta) 
                 + std::log(theta) 
                 + 1.0 
                 - std::log(theta + mu(i)) 
                 - (y(i) + theta) / (mu(i) + theta);
    }
    return score;
}

double theta_info(Eigen::VectorXd y, Eigen::VectorXd mu, double theta) {
    
    double info = 0.0;
    for (int i = 0; i < y.size(); ++i) {
        info += - boost::math::trigamma(theta + y(i)) 
                + boost::math::trigamma(theta) 
                - 1.0 / theta 
                + 2.0 / (mu(i) + theta) 
                - (y(i) + theta) / std::pow(mu(i) + theta, 2);
    }
    return info;
}

double estimate_phi_ml(Eigen::VectorXd y, Eigen::VectorXd mu, bool& phi_converged) {

    // TODO: Make these parameters.
    int max_iter = 20;
    double tol = 1e-5;
    
    phi_converged = false;
    double phi, theta;
    theta = y.size() / (y.array() / mu.array() - 1).square().sum();
   
    // trigamma(theta) overflows a double for theta below ~1e-154.
    constexpr double theta_min = 1e-8;
    if (!std::isfinite(theta) || theta < theta_min) {
        theta = theta_min;
    }

    double delta = 1;
    for (int i = 0; i < max_iter; ++i) {
       
        theta = std::max(std::abs(theta), theta_min);
        delta = theta_score(y, mu, theta) / theta_info(y, mu, theta);
        theta += delta;

        if (std::abs(delta) < tol) {
            phi_converged = true;
            break;
        }

    }

    if (abs(theta) > 1e5) {
        theta = 1e5;
    }

    phi = 1 / theta;
    if (phi < 0) {
        phi = 0;
        std::cout << "Warning: phi < 0, setting to 0" << std::endl;
    }
    return phi;
}

double estimate_phi_apl(Eigen::VectorXd y, Eigen::VectorXd mu, const Eigen::MatrixXd& X, bool& phi_converged) {

    double phi, theta;
    std::function<double(double)> apl = [&y, &mu, &X](double theta) { 
        double ll = 0.0, cr_adj, value;
        for (int i = 0; i < y.size(); i++) {
            ll += std::lgamma(y(i) + theta) 
                - std::lgamma(theta)
                - std::lgamma(y(i) + 1.0)
                + theta * std::log(theta)
                + y(i) * std::log(mu(i))
                - (theta + y(i)) * std::log(theta + mu(i));
        }
        Eigen::VectorXd w = (theta * mu.array()) / (mu.array() + theta).array();
        cr_adj = 0.5 * std::log((X.transpose() *  w.asDiagonal() * X).determinant());
        value = -1 * (ll - cr_adj);
        return value;
    };

    theta = Brent_fmin(0.00, 100000, apl, 2e-5);
    phi = 1 / theta; 
    // FIXME: Improve Brent algorithm diagnostics.
    phi_converged = true;
    if (phi < 0) {
        phi = 0;
        std::cout << "Warning: phi < 0, setting to 0" << std::endl;
    }
    return phi;
}
