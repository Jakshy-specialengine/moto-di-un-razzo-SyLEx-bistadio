#include "obliqueshock_beta_razzo_balistico.hpp"
#include <cmath>
#include <limits>
#include <algorithm>

double obliqueshock_beta_point(double M, double delta, double gamma, const std::string& tipo) {
    const double PI = 3.14159265358979323846;

    // Regime subsonico (M <= 1): restituisce NaN
    if (M <= 1.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    int n = (tipo == "debole" || tipo == "DEBOLE") ? 1 : 0;

    double M2 = M * M;
    double M4 = M2 * M2;
    double tan_d = std::tan(delta);
    double tan_d2 = tan_d * tan_d;

    double term1 = 1.0 + 0.5 * (gamma - 1.0) * M2;
    double term2 = 1.0 + 0.5 * (gamma + 1.0) * M2;

    double lambda_sq = (M2 - 1.0) * (M2 - 1.0) - 3.0 * term1 * term2 * tan_d2;

    // Urto staccato (lambda^2 < 0): sul naso e' urto normale (pi/2)
    if (lambda_sq < 0.0) {
        return PI / 2.0;
    }

    // Urto obliquo attaccato (lambda^2 >= 0)
    double lambda = std::sqrt(lambda_sq);
    if (lambda < 1e-12) {
        return PI / 2.0;
    }

    double num_chi = std::pow(M2 - 1.0, 3.0) - 9.0 * term1 * (term1 + 0.25 * (gamma + 1.0) * M4) * tan_d2;
    double chi = num_chi / (lambda * lambda * lambda);
    chi = std::max(-1.0, std::min(1.0, chi));

    double beta = std::atan((M2 - 1.0 + 2.0 * lambda * std::cos((4.0 * PI * n + std::acos(chi)) / 3.0)) / (3.0 * term1 * tan_d));
    return beta;
}

std::vector<double> obliqueshock_beta_razzo_balistico(const std::vector<double>& M, double delta, double gamma, const std::string& tipo) {
    std::vector<double> beta(M.size());
    for (size_t i = 0; i < M.size(); ++i) {
        beta[i] = obliqueshock_beta_point(M[i], delta, gamma, tipo);
    }
    return beta;
}
