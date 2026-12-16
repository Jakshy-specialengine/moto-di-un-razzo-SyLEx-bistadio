#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include "equazioni_di_moto_razzo_balistico.hpp"
#include "obliqueshock_beta_razzo_balistico.hpp"

int main() {
    const double PI = 3.14159265358979323846;

    const double g_0 = 9.81;
    const double gamma = 1.4;
    const double R_E = 6378.0 * 1e3;
    const double rho_0 = 1.225;
    const double diameter = 0.7;
    const double length = 15.0;
    const double Ln = 3.0;
    const double delta = std::atan2(diameter / 2.0, Ln);
    const double fn = Ln / diameter;
    const double A_cross = PI * (diameter * diameter) / 4.0;

    const double m_0 = 6500.0;
    const double m_prop_1 = 2000.0;
    const double m_prop_2 = 2000.0;
    const double m_s_1 = 1000.0;
    const double m_s_2 = 900.0;
    const double m_pay = 600.0;
    const double m_0_2 = m_0 - m_prop_1 - m_s_1;

    const double Thrust = 325000.0;
    const double I_sp = 270.0;
    const double m_rate = Thrust / (I_sp * g_0);
    const double t_burn_1 = m_prop_1 / m_rate;
    const double t_burn_2 = m_prop_2 / m_rate;

    const double SCALA = 1000.0;

    double t_0 = 0.0;
    double t_f = 700.0;
    State s_0;
    s_0.v[0] = 0.0; s_0.v[1] = 0.0; s_0.v[2] = 0.0; s_0.v[3] = 0.0; s_0.v[4] = 340.294;

    double inclinazione = 82.0;
    const int N_angoli = 80;

    std::vector<double> vettore_inclinazione(N_angoli);
    std::vector<double> X_sens(N_angoli);
    std::vector<double> Y_max_sens(N_angoli);

    std::vector<double> T_volo, X_plot, Y_plot, Mach_plot;

    for (int k = 0; k < N_angoli; ++k) {
        double theta_0 = inclinazione * PI / 180.0;

        SimParams params = {
            m_0, A_cross, rho_0, g_0, R_E, Thrust, m_rate, theta_0,
            m_prop_1, m_prop_2, m_pay, m_0_2, t_burn_1, diameter, length, fn
        };

        OdeResult sol = ode45_solver(t_0, t_f, s_0, params, 1e-6, 1e-8);

        size_t N = sol.t.size();
        std::vector<double> quota_suolo_par(N), downrange_par(N);
        size_t idx_atterraggio_par = N - 1;
        bool trovato_atterraggio = false;
        double max_q = -1e9;

        for (size_t i = 0; i < N; ++i) {
            quota_suolo_par[i] = std::hypot(sol.s[i].v[0], sol.s[i].v[2] + R_E) - R_E;
            downrange_par[i]   = R_E * std::atan2(sol.s[i].v[0], sol.s[i].v[2] + R_E);

            if (quota_suolo_par[i] > max_q) max_q = quota_suolo_par[i];

            if (!trovato_atterraggio && quota_suolo_par[i] <= 0.0 && downrange_par[i] > 100.0) {
                idx_atterraggio_par = i;
                trovato_atterraggio = true;
            }
        }

        if (std::fabs(inclinazione - 82.0) < 1e-6) {
            for (size_t i = 0; i <= idx_atterraggio_par; ++i) {
                T_volo.push_back(sol.t[i]);
                X_plot.push_back(downrange_par[i]);
                Y_plot.push_back(quota_suolo_par[i]);

                double V = std::hypot(sol.s[i].v[1], sol.s[i].v[3]);
                double C = sol.s[i].v[4];
                Mach_plot.push_back(V / C);
            }
        }

        X_sens[k] = downrange_par[idx_atterraggio_par];
        Y_max_sens[k] = max_q;
        vettore_inclinazione[k] = inclinazione;

        inclinazione += 0.1;
    }

    // Individuazione punti chiave
    size_t idx_apogeo = 0;
    double quota_max = Y_plot[0];
    for (size_t i = 1; i < Y_plot.size(); ++i) {
        if (Y_plot[i] > quota_max) {
            quota_max = Y_plot[i];
            idx_apogeo = i;
        }
    }

    size_t idx_mach_max = 0;
    double mach_max = Mach_plot[0];
    for (size_t i = 1; i < Mach_plot.size(); ++i) {
        if (Mach_plot[i] > mach_max) {
            mach_max = Mach_plot[i];
            idx_mach_max = i;
        }
    }

    size_t idx_b1 = 0, idx_b2 = 0;
    double min_diff_b1 = 1e9, min_diff_b2 = 1e9;
    for (size_t i = 0; i < T_volo.size(); ++i) {
        if (std::fabs(T_volo[i] - t_burn_1) < min_diff_b1) {
            min_diff_b1 = std::fabs(T_volo[i] - t_burn_1);
            idx_b1 = i;
        }
        if (std::fabs(T_volo[i] - (t_burn_1 + t_burn_2)) < min_diff_b2) {
            min_diff_b2 = std::fabs(T_volo[i] - (t_burn_1 + t_burn_2));
            idx_b2 = i;
        }
    }

    double t_karman_start = -1.0, t_karman_end = -1.0;
    for (size_t i = 0; i < Y_plot.size(); ++i) {
        if (Y_plot[i] >= 100000.0) {
            if (t_karman_start < 0.0) t_karman_start = T_volo[i];
            t_karman_end = T_volo[i];
        }
    }
    double t_microg = (t_karman_start >= 0.0) ? (t_karman_end - t_karman_start) : 0.0;

    // Calcolo angolo d'urto obliquo beta lungo la traiettoria
    std::vector<double> beta_rad = obliqueshock_beta_razzo_balistico(Mach_plot, delta, gamma, "debole");
    double beta_Mach_inf_deg = ((gamma + 1.0) * delta / 2.0) * 180.0 / PI;

    std::printf("--- RISULTATI SYLEX BLOCK 2 (82 deg) ---\n");
    std::printf("Apogeo:        %.2f km\n", quota_max / 1000.0);
    std::printf("Downrange:     %.2f km\n", X_plot.back() / 1000.0);
    std::printf("Microgravita': %.2f min\n", t_microg / 60.0);
    std::printf("Mach Max:      %.2f\n", mach_max);

    // Esportazione CSV
    std::FILE* f_traj = std::fopen("sylex_traiettoria.csv", "w");
    std::fprintf(f_traj, "t,downrange_km,quota_km,mach,beta_deg\n");
    for (size_t i = 0; i < T_volo.size(); ++i) {
        double b_deg = std::isnan(beta_rad[i]) ? NAN : (beta_rad[i] * 180.0 / PI);
        std::fprintf(f_traj, "%f,%f,%f,%f,%f\n",
                     T_volo[i], X_plot[i]/SCALA, Y_plot[i]/SCALA, Mach_plot[i], b_deg);
    }
    std::fclose(f_traj);

    std::FILE* f_events = std::fopen("sylex_eventi.csv", "w");
    std::fprintf(f_events, "evento,x_km,y_km,mach,valore_extra\n");
    std::fprintf(f_events, "lancio,%f,%f,%f,0\n", X_plot.front()/SCALA, Y_plot.front()/SCALA, Mach_plot.front());
    std::fprintf(f_events, "b1,%f,%f,%f,0\n", X_plot[idx_b1]/SCALA, Y_plot[idx_b1]/SCALA, Mach_plot[idx_b1]);
    std::fprintf(f_events, "b2,%f,%f,%f,0\n", X_plot[idx_b2]/SCALA, Y_plot[idx_b2]/SCALA, Mach_plot[idx_b2]);
    std::fprintf(f_events, "mach_max,%f,%f,%f,0\n", X_plot[idx_mach_max]/SCALA, Y_plot[idx_mach_max]/SCALA, mach_max);
    std::fprintf(f_events, "apogeo,%f,%f,%f,%f\n", X_plot[idx_apogeo]/SCALA, quota_max/SCALA, Mach_plot[idx_apogeo], t_microg/60.0);
    std::fprintf(f_events, "atterraggio,%f,0,%f,%f\n", X_plot.back()/SCALA, Mach_plot.back(), beta_Mach_inf_deg);
    std::fclose(f_events);

    std::FILE* f_sens = std::fopen("apogeo_sensibilita.csv", "w");
    std::fprintf(f_sens, "inclinazione_deg,apogeo_km,downrange_km\n");
    for (int k = 0; k < N_angoli; ++k) {
        std::fprintf(f_sens, "%f,%f,%f\n", vettore_inclinazione[k], Y_max_sens[k]/SCALA, X_sens[k]/SCALA);
    }
    std::fclose(f_sens);

    std::printf("Generazione grafici con Python...\n");
    std::system("py plot_razzo_balistico.py");

    return 0;
}
