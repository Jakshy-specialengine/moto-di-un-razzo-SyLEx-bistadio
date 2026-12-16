#include "equazioni_di_moto_razzo_balistico.hpp"
#include "drag_coefficient_razzo_balistico.hpp"
#include <cmath>

static double my_max(double a, double b) { return (a > b) ? a : b; }
static double my_clamp(double x, double lo, double hi) { return (x < lo) ? lo : ((x > hi) ? hi : x); }

State equazioni_di_moto_razzo_balistico(double t, const State& s, const SimParams& p) {
    State dsdt;
    for (int i = 0; i < 5; ++i) dsdt.v[i] = 0.0;

    double r_x = s.v[0];
    double r_y = s.v[2] + p.R_E;
    double r_norm = std::hypot(r_x, r_y);

    const double Temp_0 = 288.15;
    const double L = 0.0065;
    const double R_aria = 287.0;
    const double gamma = 1.4;

    double h = my_max(0.0, r_norm - p.R_E);
    double rho = 0.0;
    double exp_tropo = (p.g_0 / (R_aria * L)) - 1.0;

    if (h <= 11000.0) {
        rho = p.rho_0 * std::pow(1.0 - (L * h) / Temp_0, exp_tropo);
    } else {
        double rho_11 = p.rho_0 * std::pow(1.0 - (L * 11000.0) / Temp_0, exp_tropo);
        rho = rho_11 * std::exp(-p.g_0 * (h - 11000.0) / (R_aria * 216.65));
    }

    double drdt = (s.v[0] * s.v[1] + (s.v[2] + p.R_E) * s.v[3]) / r_norm;
    double z = my_max(0.0, r_norm - p.R_E);

    double dTempdr = 0.0;
    if (z <= 11019.0)       dTempdr = -0.00648;
    else if (z <= 20063.0)  dTempdr = 0.0;
    else if (z <= 32162.0)  dTempdr = 0.00099;
    else if (z <= 47350.0)  dTempdr = 0.00276;
    else if (z <= 51413.0)  dTempdr = 0.0;
    else if (z <= 71802.0)  dTempdr = -0.00274;
    else if (z <= 86000.0)  dTempdr = -0.00195;
    else if (z <= 91000.0)  dTempdr = 0.0;
    else if (z <= 100000.0) dTempdr = 0.00091;
    else                    dTempdr = 0.0;

    double mu_E = p.g_0 * (p.R_E * p.R_E);

    double m_dry_1 = p.m_0 - p.m_prop_1;
    double m_dry_2 = p.m_0_2 - p.m_prop_2;

    double m = 0.0;
    double T_attuale = 0.0;

    if ((p.m_0 - p.m_rate * t) > m_dry_1) {
        m = p.m_0 - p.m_rate * t;
        T_attuale = p.Thrust;
    } else if ((p.m_0_2 - p.m_rate * (t - p.t_burn_1)) > m_dry_2) {
        m = p.m_0_2 - p.m_rate * (t - p.t_burn_1);
        T_attuale = p.Thrust;
    } else {
        m = p.m_pay;
        T_attuale = 0.0;
    }

    double v = std::hypot(s.v[1], s.v[3]);
    double c_sound = my_max(200.0, s.v[4]); // Protezione numerica da divisione per zero
    double Mach = v / c_sound;
    double c_drag = drag_coefficient_razzo_balistico(Mach, p.fn, p.diameter, p.length, T_attuale);

    double distanza_lancio = std::hypot(s.v[0], s.v[2]);
    const double L_rampa = 15.0;

    double theta = (distanza_lancio < L_rampa || v < 1e-4) ? p.theta_0 : std::atan2(s.v[3], s.v[1]);
    double v_x_hat = std::cos(theta);
    double v_y_hat = std::sin(theta);

    double r_cubed = r_norm * r_norm * r_norm;
    double f_grav_x = mu_E * r_x / r_cubed;
    double f_grav_y = mu_E * r_y / r_cubed;

    double D = 0.5 * rho * (v * v) * p.A_cross * c_drag;

    dsdt.v[0] = s.v[1];
    dsdt.v[1] = T_attuale * v_x_hat / m - D * v_x_hat / m - f_grav_x;
    dsdt.v[2] = s.v[3];
    dsdt.v[3] = T_attuale * v_y_hat / m - D * v_y_hat / m - f_grav_y;
    dsdt.v[4] = 0.5 * (gamma * R_aria / c_sound) * dTempdr * drdt;

    return dsdt;
}

OdeResult ode45_solver(double t0, double tf, const State& s0, const SimParams& p, double rel_tol, double abs_tol) {
    const double c2 = 1.0/5.0, c3 = 3.0/10.0, c4 = 4.0/5.0, c5 = 8.0/9.0;
    const double a21 = 1.0/5.0;
    const double a31 = 3.0/40.0, a32 = 9.0/40.0;
    const double a41 = 44.0/45.0, a42 = -56.0/15.0, a43 = 32.0/9.0;
    const double a51 = 19372.0/6561.0, a52 = -25360.0/2187.0, a53 = 64448.0/6561.0, a54 = -212.0/729.0;
    const double a61 = 9017.0/3168.0, a62 = -355.0/33.0, a63 = 46732.0/5247.0, a64 = 49.0/176.0, a65 = -5103.0/18656.0;

    const double b1 = 35.0/384.0, b3 = 500.0/1113.0, b4 = 125.0/192.0, b5 = -2187.0/6784.0, b6 = 11.0/84.0;
    const double e1 = b1 - 5179.0/57600.0;
    const double e3 = b3 - 7571.0/16695.0;
    const double e4 = b4 - 393.0/640.0;
    const double e5 = b5 + 92097.0/339200.0;
    const double e6 = b6 - 187.0/2100.0;
    const double e7 = -1.0/40.0;

    OdeResult res;
    double t = t0;
    State s = s0;
    double h = 0.05;

    res.t.push_back(t);
    res.s.push_back(s);

    const double h_max = 0.2;
    const double h_min = 1e-9;

    while (t < tf) {
        if (h > h_max) h = h_max;
        if (t + h > tf) h = tf - t;
        if (h < h_min) break;

        State k1 = equazioni_di_moto_razzo_balistico(t, s, p);
        State s2;
        for (int i = 0; i < 5; ++i) s2.v[i] = s.v[i] + h * a21 * k1.v[i];
        State k2 = equazioni_di_moto_razzo_balistico(t + c2 * h, s2, p);

        State s3;
        for (int i = 0; i < 5; ++i) s3.v[i] = s.v[i] + h * (a31 * k1.v[i] + a32 * k2.v[i]);
        State k3 = equazioni_di_moto_razzo_balistico(t + c3 * h, s3, p);

        State s4;
        for (int i = 0; i < 5; ++i) s4.v[i] = s.v[i] + h * (a41 * k1.v[i] + a42 * k2.v[i] + a43 * k3.v[i]);
        State k4 = equazioni_di_moto_razzo_balistico(t + c4 * h, s4, p);

        State s5;
        for (int i = 0; i < 5; ++i) s5.v[i] = s.v[i] + h * (a51 * k1.v[i] + a52 * k2.v[i] + a53 * k3.v[i] + a54 * k4.v[i]);
        State k5 = equazioni_di_moto_razzo_balistico(t + c5 * h, s5, p);

        State s6;
        for (int i = 0; i < 5; ++i) s6.v[i] = s.v[i] + h * (a61 * k1.v[i] + a62 * k2.v[i] + a63 * k3.v[i] + a64 * k4.v[i] + a65 * k5.v[i]);
        State k6 = equazioni_di_moto_razzo_balistico(t + h, s6, p);

        State s_next;
        for (int i = 0; i < 5; ++i) {
            s_next.v[i] = s.v[i] + h * (b1 * k1.v[i] + b3 * k3.v[i] + b4 * k4.v[i] + b5 * k5.v[i] + b6 * k6.v[i]);
        }
        State k7 = equazioni_di_moto_razzo_balistico(t + h, s_next, p);

        double err_norm = 0.0;
        for (int i = 0; i < 5; ++i) {
            double err_i = h * (e1 * k1.v[i] + e3 * k3.v[i] + e4 * k4.v[i] + e5 * k5.v[i] + e6 * k6.v[i] + e7 * k7.v[i]);
            double tol_i = abs_tol + rel_tol * my_max(std::fabs(s.v[i]), std::fabs(s_next.v[i]));
            err_norm = my_max(err_norm, std::fabs(err_i) / tol_i);
        }

        if (err_norm <= 1.0) {
            t += h;
            s = s_next;
            res.t.push_back(t);
            res.s.push_back(s);

            double quota = std::hypot(s.v[0], s.v[2] + p.R_E) - p.R_E;
            double downrange = p.R_E * std::atan2(s.v[0], s.v[2] + p.R_E);
            if (quota <= 0.0 && downrange > 100.0) break;
        }

        double factor = (err_norm == 0.0) ? 2.0 : my_clamp(0.9 * std::pow(err_norm, -0.2), 0.2, 2.5);
        h *= factor;
    }

    return res;
}
