#include <cmath>
#include <algorithm>
#include <stdexcept>

struct MieGruneisenParams {
    double rho0;   // Reference density (kg/m^3)
    double c0;     // Bulk sound speed (m/s)
    double s;      // Linear Hugoniot slope coefficient (dimensionless)
    double gamma0; // Reference Gruneisen parameter (dimensionless)
    double c_min;  // Minimum sound speed floor for numerical stability (m/s)
};

struct ThermoState {
    double pressure;
    double sound_speed;
};

ThermoState compute_mie_gruneisen(double rho, double e, const MieGruneisenParams& params) {
    if (rho <= 0.0) {
        throw std::invalid_argument("Density must be strictly positive.");
    }

    const double rho0 = params.rho0;
    const double c0 = params.c0;
    const double s = params.s;
    const double gamma0 = params.gamma0;

    const double eta = rho / rho0;
    const double mu = eta - 1.0;
    const double rho0_c0_sq = rho0 * c0 * c0;

    double P = 0.0;
    double c_sq = 0.0;

    if (mu > 0.0) {
        // Compression branch (standard Us-up Hugoniot)
        const double denom = 1.0 - (s - 1.0) * mu;
        if (denom <= 1e-12) {
            throw std::runtime_error("Compression exceeds Hugoniot asymptotic limit.");
        }

        const double denom_sq = denom * denom;
        const double denom_cu = denom_sq * denom;

        const double P_H = (rho0_c0_sq * mu * (1.0 + mu)) / denom_sq;
        const double dPH_dmu = rho0_c0_sq * (1.0 + (s + 1.0) * mu) / denom_cu;

        P = P_H * (1.0 - 0.5 * gamma0 * mu) + rho0 * gamma0 * e;

        const double dP_drho_e = (dPH_dmu * (1.0 - 0.5 * gamma0 * mu) - 0.5 * gamma0 * P_H) / rho0;
        const double dP_de_rho = rho0 * gamma0;

        c_sq = dP_drho_e + (P / (rho * rho)) * dP_de_rho;
    } else {
        // Expansion / Tension branch (linear acoustic reference)
        P = rho0_c0_sq * mu + rho0 * gamma0 * e;

        const double dP_drho_e = c0 * c0;
        const double dP_de_rho = rho0 * gamma0;

        c_sq = dP_drho_e + (P / (rho * rho)) * dP_de_rho;
    }

    // Apply sound speed floor to maintain hyperbolicity in deep tension
    const double c_min_sq = params.c_min * params.c_min;
    const double c = std::sqrt(std::max(c_sq, c_min_sq));

    return {P, c};
}

