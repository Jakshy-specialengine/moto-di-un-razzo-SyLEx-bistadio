#pragma once
#include <vector>

struct State {
    double v[5]; // [x, vx, y, vy, c_sound]
};

struct SimParams {
    double m_0;
    double A_cross;
    double rho_0;
    double g_0;
    double R_E;
    double Thrust;
    double m_rate;
    double theta_0;
    double m_prop_1;
    double m_prop_2;
    double m_pay;
    double m_0_2;
    double t_burn_1;
    double diameter;
    double length;
    double fn;
};

struct OdeResult {
    std::vector<double> t;
    std::vector<State> s;
};

State equazioni_di_moto_razzo_balistico(double t, const State& s, const SimParams& p);
OdeResult ode45_solver(double t0, double tf, const State& s0, const SimParams& p, double rel_tol = 1e-6, double abs_tol = 1e-8);
