#include "drag_coefficient_razzo_balistico.hpp"
#include <cmath>

double drag_coefficient_razzo_balistico(double Mach, double fn, double diameter, double length, double T_attuale) {
    double c_drag = 0.3;

    /*
    // MODELLO AVANZATO WAVE + BASE DRAG (decommenta per attivare)
    const double PI = 3.14159265358979323846;
    double S_ref  = PI * std::pow(diameter / 2.0, 2.0);
    double A_exit = PI * std::pow(diameter / 6.0, 2.0);

    // BODY DRAG
    double c_drag_body_wave_0 = 0.0;
    if (Mach > 1.0) {
        c_drag_body_wave_0 = 3.6 / (fn * (Mach - 1.0) + 3.0);
    }

    double factor = 1.0 - (A_exit / S_ref);

    // BASE DRAG
    double c_drag_base_coast = 0.0;
    if (Mach > 1.0) {
        if (std::abs(T_attuale) > 1e-6) {
            c_drag_base_coast = (0.25 / Mach) * factor;
        } else {
            c_drag_base_coast = 0.25 / Mach;
        }
    } else {
        if (std::abs(T_attuale) > 1e-6) {
            c_drag_base_coast = (0.12 + 0.13 * Mach * Mach) * factor;
        } else {
            c_drag_base_coast = 0.12 + 0.13 * Mach * Mach;
        }
    }

    c_drag = c_drag_body_wave_0 + c_drag_base_coast;
    */

    return c_drag;
}
