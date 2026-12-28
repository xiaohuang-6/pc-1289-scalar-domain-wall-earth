// Independent ISO C++17 axisymmetric nonlinear scalar-field PDE solver for PC-1289:
//   d_t^2 a - (1/r) d_r (r d_r a) - d_z^2 a + 2(a^2 - 1) a + g(r, z) a = 0      (symmetron / Stadnik 2020)
//   d_t^2 a - (1/r) d_r (r d_r a) - d_z^2 a + 2(a^2 - 1) a + g(r, z) (a + 1) = 0 (asymmetric / DMS 2022)
//
// Features:
//  - Exact conservative cylindrical finite-volume Laplacian (zero-flux axis, cell-centered r_i=(i+0.5)*h)
//  - High-order subcell volume-weighted density jump (default 8x8, configurable) or smooth tanh boundary
//  - PREM Earth piecewise-polynomial density profile (Dziewonski & Anderson 1981)
//  - Exact 1D spherical Newton-Thomas static solver + 2D discrete PDE relaxation to residual < 1e-12
//  - Background-subtracted evolution u = a - a_inc (zero vacuum lattice dispersion for planar walls)
//  - Velocity-Verlet (2nd-order symplectic) and Yoshida-4 (4th-order symplectic) time integrators
//  - Automatic CFL & stiff-coupling stability enforcement
//  - Exact even-symmetry quadratic axial extrapolation a(0,z) = (9 a_0 - a_1)/8 & bilinear z/r probes
//  - Multi-angle surface probes, altitude probes (LEO/GPS), contact-angle, pinch-off & energy-balance diagnostics
//  - Optional curved spherical wall (coupled 1D-spherical exact vacuum wave background)
//  - Fully deterministic under single-thread execution with -ffp-contract=off

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

constexpr double PI = 3.1415926535897932384626433832795;

struct Config {
    std::string model = "sym";       // "sym" (Stadnik Z2-symmetric) or "dms" (I=(a+1)^2)
    std::string profile = "uniform"; // "uniform", "smooth", "prem"
    std::string stepper = "verlet";  // "verlet" or "yoshida4"
    double R = 2.0;
    double g = 4.0;
    double v = 0.25;
    double h = 0.2;
    double cfl = 0.35;
    double pad_r = 30.0;       // extra radial domain beyond R
    double pad_z = 30.0;       // extra axial domain beyond R
    double z_start_gap = 6.0;  // wall starts at -(R + z_start_gap)
    double t_after = 12.0;     // continue past free exit +(R + z_start_gap)/v by t_after (or use t_end)
    bool has_t_end = false;
    double t_end_override = 0.0;
    double sponge_w = 5.0;
    double sponge_amp = 2.0;
    int subcell = 8;
    double smooth_eps = 0.1;
    double wall_rw = 0.0;      // 0 = planar; >0 = convex expanding, <0 = concave contracting spherical wall
    bool dump_ts = false;
    bool dump_contour = false;
    bool dump_static = false;
    bool dump_sign_contour = false;
    double sign_contour_tmin = 45.0;
    double sign_contour_dt = 5.0;
    bool no_sponge = false;
    bool free_test = false;
    int relax_steps = 8000;
    double relax_tol = 1e-11;
    std::string out_path = "";
    std::string label = "";
    double extra_diag_dt = 0.5;
    bool check_energy = true;
    int threads = 1;
};

// PREM (Dziewonski & Anderson 1981, PEPI 25, 297-356) density in g/cm^3 as function of x = r / R_earth.
// Mean density of this profile integrated over the sphere is computed dynamically and normalized to 1.0.
double prem_rho_gcm3(double x) {
    if (x >= 1.0) return 0.0;
    if (x < 0.0) x = 0.0;
    const double R_E = 6371.0;
    double r = x * R_E;
    if (r < 1221.5) { // inner core
        return 13.0885 - 8.8381 * x * x;
    } else if (r < 3480.0) { // outer core
        return 12.5815 - 1.2638 * x - 3.6426 * x * x - 5.5281 * x * x * x;
    } else if (r < 5701.0) { // lower mantle
        return 7.9565 - 6.4761 * x + 5.5283 * x * x - 3.0807 * x * x * x;
    } else if (r < 5771.0) { // transition zone 1
        return 5.3197 - 1.4836 * x;
    } else if (r < 5971.0) { // transition zone 2
        return 11.2494 - 8.0298 * x;
    } else if (r < 6151.0) { // transition zone 3
        return 7.1089 - 3.8045 * x;
    } else if (r < 6346.6) { // LVZ + LID
        return 2.6910 + 0.6924 * x;
    } else if (r < 6356.0) { // lower crust
        return 2.900;
    } else if (r < 6368.0) { // upper crust
        return 2.600;
    } else { // ocean layer replaced by effective solid crust/water (PREM ocean = 1.020)
        return 1.020;
    }
}

double prem_mean_density() {
    static double cached = -1.0;
    if (cached > 0.0) return cached;
    // Integrate 3 x^2 prem_rho(x) dx accurately on piecewise intervals
    const double R_E = 6371.0;
    std::vector<double> knots = {0.0, 1221.5/R_E, 3480.0/R_E, 5701.0/R_E, 5771.0/R_E,
                                 5971.0/R_E, 6151.0/R_E, 6346.6/R_E, 6356.0/R_E, 6368.0/R_E, 1.0};
    double sum = 0.0;
    for (size_t k = 0; k + 1 < knots.size(); ++k) {
        double a = knots[k], b = knots[k+1];
        int N = 200;
        double dx = (b - a) / N;
        double s = 0.0;
        for (int i = 0; i <= N; ++i) {
            double x = a + i * dx;
            // evaluate slightly inside interval at endpoints
            double xe = x;
            if (i == 0) xe = a + 1e-12 * (b - a);
            if (i == N) xe = b - 1e-12 * (b - a);
            double w = (i == 0 || i == N) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0);
            s += w * 3.0 * x * x * prem_rho_gcm3(xe);
        }
        sum += s * dx / 3.0;
    }
    cached = sum;
    return cached;
}

double g_point(const Config& cfg, double r, double z) {
    if (cfg.g == 0.0) return 0.0;
    double rho = std::sqrt(r * r + z * z);
    if (cfg.profile == "uniform") {
        return (rho < cfg.R) ? cfg.g : 0.0;
    } else if (cfg.profile == "smooth") {
        return 0.5 * cfg.g * (1.0 - std::tanh((rho - cfg.R) / cfg.smooth_eps));
    } else if (cfg.profile == "prem") {
        if (rho >= cfg.R) return 0.0;
        return cfg.g * (prem_rho_gcm3(rho / cfg.R) / prem_mean_density());
    }
    std::cerr << "Unknown profile: " << cfg.profile << "\n";
    std::exit(2);
}

// Volume-weighted average of g(r, z) in cylindrical cell [r-h/2, r+h/2] x [z-h/2, z+h/2]
double g_cell(const Config& cfg, double r, double z, double h) {
    if (cfg.g == 0.0) return 0.0;
    double r0 = r - 0.5 * h, r1 = r + 0.5 * h;
    double z0 = z - 0.5 * h, z1 = z + 0.5 * h;
    double d_min_z = (z0 <= 0.0 && z1 >= 0.0) ? 0.0 : std::min(std::abs(z0), std::abs(z1));
    double d_max_z = std::max(std::abs(z0), std::abs(z1));
    double rho_min = std::sqrt(r0 * r0 + d_min_z * d_min_z);
    double rho_max = std::sqrt(r1 * r1 + d_max_z * d_max_z);
    if (cfg.profile == "uniform") {
        if (rho_max < cfg.R) return cfg.g;
        if (rho_min >= cfg.R) return 0.0;
    } else if (cfg.profile == "smooth") {
        if (rho_min > cfg.R + 10.0 * cfg.smooth_eps) return 0.0;
        if (rho_max < cfg.R - 10.0 * cfg.smooth_eps) return cfg.g;
    } else if (cfg.profile == "prem") {
        if (rho_min >= cfg.R) return 0.0;
    }
    int ns = cfg.subcell;
    double num = 0.0, den = 0.0;
    double dr = h / ns, dz = h / ns;
    for (int jr = 0; jr < ns; ++jr) {
        double rs = r0 + (jr + 0.5) * dr;
        for (int jz = 0; jz < ns; ++jz) {
            double zs = z0 + (jz + 0.5) * dz;
            num += rs * g_point(cfg, rs, zs);
            den += rs;
        }
    }
    return num / den;
}

// Tridiagonal Thomas solver: sub a[1..n-1], diag b[0..n-1], sup c[0..n-2], rhs d[0..n-1]
void thomas(const std::vector<double>& a, std::vector<double> b,
            const std::vector<double>& c, std::vector<double> d, std::vector<double>& x) {
    int n = static_cast<int>(b.size());
    x.resize(n);
    for (int i = 1; i < n; ++i) {
        double m = a[i] / b[i - 1];
        b[i] -= m * c[i - 1];
        d[i] -= m * d[i - 1];
    }
    x[n - 1] = d[n - 1] / b[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        x[i] = (d[i] - c[i] * x[i + 1]) / b[i];
    }
}

// 1D spherical static solver: a'' + (2/r) a' - 2(a^2 - 1)a - g(r)*f(a) = 0
// with a'(0) = 0, a(rmax) = a_far (+1 for sym, -1 for dms base state)
struct Static1D {
    double dr;
    double rmax;
    std::vector<double> r; // cell-centered (i+0.5)*dr
    std::vector<double> a;
    std::vector<double> g;
    double residual;
};

Static1D solve_static_1d(const Config& cfg, double rmax) {
    Static1D s;
    s.dr = std::min(0.005, cfg.h / 10.0);
    int n = static_cast<int>(std::ceil(rmax / s.dr));
    s.rmax = n * s.dr;
    s.r.resize(n);
    s.g.resize(n);
    s.a.resize(n);
    double inv_dr2 = 1.0 / (s.dr * s.dr);
    bool is_dms = (cfg.model == "dms");
    double a_far = is_dms ? -1.0 : 1.0;

    for (int i = 0; i < n; ++i) {
        double rc = (i + 0.5) * s.dr;
        s.r[i] = rc;
        // High-res radial subcell average for shell volume weighting
        double r0 = i * s.dr, r1 = (i + 1) * s.dr;
        if (cfg.profile == "uniform" && (r1 <= cfg.R || r0 >= cfg.R)) {
            s.g[i] = (r1 <= cfg.R) ? cfg.g : 0.0;
        } else {
            int ns = 16;
            double num = 0.0, den = 0.0;
            for (int k = 0; k < ns; ++k) {
                double rs = r0 + (k + 0.5) * (s.dr / ns);
                num += rs * rs * g_point(cfg, rs, 0.0);
                den += rs * rs;
            }
            s.g[i] = num / den;
        }
        if (is_dms) {
            s.a[i] = -1.0; // exact static state in DMS when vacuum is -1!
        } else {
            double g0 = cfg.g;
            if (rc < cfg.R) {
                double am = (g0 < 2.0) ? std::sqrt(1.0 - 0.5 * g0) : (1.0 / std::sqrt(std::max(g0, 1.0)));
                s.a[i] = am + (1.0 - am) * std::pow(rc / std::max(cfg.R, 1e-6), 4);
            } else {
                s.a[i] = 1.0 - 0.5 * std::exp(-2.0 * (rc - cfg.R)) * (cfg.R / rc);
            }
        }
    }

    if (is_dms || cfg.g == 0.0) {
        if (cfg.g == 0.0) std::fill(s.a.begin(), s.a.end(), a_far);
        s.residual = 0.0;
        return s;
    }

    std::vector<double> sub(n, 0.0), diag(n, 0.0), sup(n, 0.0), rhs(n, 0.0), da(n, 0.0);
    for (int it = 0; it < 60; ++it) {
        double max_res = 0.0;
        for (int i = 0; i < n; ++i) {
            double rm = i * s.dr;
            double rp = (i + 1) * s.dr;
            double vol = (rp * rp * rp - rm * rm * rm) / 3.0;
            double wm = (i == 0) ? 0.0 : (rm * rm) / (vol * s.dr);
            double wp = (rp * rp) / (vol * s.dr);
            double am = (i == 0) ? s.a[i] : s.a[i - 1];
            double ap = (i == n - 1) ? a_far : s.a[i + 1];
            double lap = wp * (ap - s.a[i]) - wm * (s.a[i] - am);
            double ai = s.a[i];
            double F = lap - 2.0 * (ai * ai - 1.0) * ai - s.g[i] * ai;
            max_res = std::max(max_res, std::abs(F));
            sub[i] = wm;
            sup[i] = (i == n - 1) ? 0.0 : wp;
            diag[i] = -(wp + wm) - (6.0 * ai * ai - 2.0 + s.g[i]);
            rhs[i] = -F;
        }
        s.residual = max_res;
        if (max_res < 1e-13) break;
        thomas(sub, diag, sup, rhs, da);
        double step = 1.0;
        for (int i = 0; i < n; ++i) {
            s.a[i] += step * da[i];
            if (s.a[i] < 0.0) s.a[i] = 1e-6;
        }
        (void)inv_dr2;
    }
    return s;
}

double interp_1d(const Static1D& s, double rho) {
    if (rho <= s.r[0]) {
        // even quadratic extrapolation from r0=dr/2, r1=3dr/2
        double a0 = s.a[0], a1 = s.a[1];
        double c0 = (9.0 * a0 - a1) / 8.0;
        double c2 = (a1 - a0) / (2.0 * s.dr * s.dr);
        return c0 + c2 * rho * rho;
    }
    double f = (rho - s.r[0]) / s.dr;
    int i = static_cast<int>(f);
    if (i >= static_cast<int>(s.r.size()) - 2) return s.a.back();
    double t = f - i;
    // Cubic Lagrange interpolation on [i-1, i, i+1, i+2]
    if (i >= 1) {
        double y0 = s.a[i-1], y1 = s.a[i], y2 = s.a[i+1], y3 = s.a[i+2];
        double c0 = -t*(t-1)*(t-2)/6.0;
        double c1 = (t+1)*(t-1)*(t-2)/2.0;
        double c2 = -(t+1)*t*(t-2)/2.0;
        double c3 = (t+1)*t*(t-1)/6.0;
        return c0*y0 + c1*y1 + c2*y2 + c3*y3;
    }
    return (1.0 - t) * s.a[i] + t * s.a[i + 1];
}

// Compute 2D exact probe value via even axial symmetry at r=0 and bilinear/bicubic interpolation
double sample_field(const std::vector<double>& F, int Nr, int Nz, double h, double zmin,
                    double rp, double zp) {
    auto at = [&](int i, int j) -> double {
        i = std::clamp(i, 0, Nr - 1);
        j = std::clamp(j, 0, Nz - 1);
        return F[static_cast<size_t>(i) * Nz + j];
    };
    auto sample_z = [&](int i, double z) -> double {
        double fj = (z - zmin) / h;
        int j = static_cast<int>(std::floor(fj));
        double t = fj - j;
        if (j >= 1 && j + 2 < Nz) {
            double y0 = at(i, j-1), y1 = at(i, j), y2 = at(i, j+1), y3 = at(i, j+2);
            double c0 = -t*(t-1)*(t-2)/6.0;
            double c1 = (t+1)*(t-1)*(t-2)/2.0;
            double c2 = -(t+1)*t*(t-2)/2.0;
            double c3 = (t+1)*t*(t-1)/6.0;
            return c0*y0 + c1*y1 + c2*y2 + c3*y3;
        }
        return (1.0 - t) * at(i, j) + t * at(i, j + 1);
    };
    if (rp <= 1e-12) {
        // Exact even-symmetry quadratic extrapolation using r0 = h/2, r1 = 3h/2
        return (9.0 * sample_z(0, zp) - sample_z(1, zp)) / 8.0;
    }
    double fi = rp / h - 0.5;
    int i = static_cast<int>(std::floor(fi));
    double s = fi - i;
    if (i < 0) {
        // Interpolate evenly between r=-h/2 (same as +h/2), +h/2, +3h/2
        double f0 = sample_z(0, zp), f1 = sample_z(1, zp);
        double c0 = (9.0 * f0 - f1) / 8.0;
        double c2 = (f1 - f0) / (2.0 * h * h);
        return c0 + c2 * rp * rp;
    }
    if (i >= 1 && i + 2 < Nr) {
        double y0 = sample_z(i-1, zp), y1 = sample_z(i, zp), y2 = sample_z(i+1, zp), y3 = sample_z(i+2, zp);
        double c0 = -s*(s-1)*(s-2)/6.0;
        double c1 = (s+1)*(s-1)*(s-2)/2.0;
        double c2 = -(s+1)*s*(s-2)/2.0;
        double c3 = (s+1)*s*(s-1)/6.0;
        return c0*y0 + c1*y1 + c2*y2 + c3*y3;
    }
    return (1.0 - s) * sample_z(i, zp) + s * sample_z(i + 1, zp);
}

// Compute crossings and waveform statistics for a probe time series
struct ProbeStats {
    double a_start = 0.0;
    double a_end = 0.0;
    double first_cross = std::numeric_limits<double>::quiet_NaN();
    double last_cross = std::numeric_limits<double>::quiet_NaN();
    int cross_count = 0;
    double min_a2 = 1e9;
    double t_min_a2 = std::numeric_limits<double>::quiet_NaN();
    double max_dev_a2 = 0.0;
    double dose = 0.0; // integral (a_start^2 - a(t)^2) dt
    double half_width = std::numeric_limits<double>::quiet_NaN();
};

ProbeStats analyze_probe(const std::vector<double>& times, const std::vector<double>& vals) {
    ProbeStats p;
    if (times.empty()) return p;
    p.a_start = vals.front();
    p.a_end = vals.back();
    double a02 = p.a_start * p.a_start;
    for (size_t k = 0; k < times.size(); ++k) {
        double a2 = vals[k] * vals[k];
        if (a2 < p.min_a2) { p.min_a2 = a2; p.t_min_a2 = times[k]; }
        if (std::abs(a2 - a02) > p.max_dev_a2) p.max_dev_a2 = std::abs(a2 - a02);
        if (k > 0) {
            double dt = times[k] - times[k - 1];
            double v0 = vals[k - 1], v1 = vals[k];
            p.dose += 0.5 * ((a02 - v0 * v0) + (a02 - v1 * v1)) * dt;
            if ((v0 > 0.0 && v1 <= 0.0) || (v0 < 0.0 && v1 >= 0.0) || (v0 == 0.0 && v1 != 0.0 && k == 1)) {
                double tc = times[k - 1] + dt * (v0 / (v0 - v1));
                if (p.cross_count == 0) p.first_cross = tc;
                p.last_cross = tc;
                p.cross_count++;
            }
        }
    }
    // FWHM of deficit a02 - a(t)^2
    double peak = a02 - p.min_a2;
    if (peak > 1e-6) {
        double half = 0.5 * peak;
        double t_lo = std::numeric_limits<double>::quiet_NaN();
        double t_hi = std::numeric_limits<double>::quiet_NaN();
        for (size_t k = 1; k < times.size(); ++k) {
            double d0 = a02 - vals[k - 1] * vals[k - 1];
            double d1 = a02 - vals[k] * vals[k];
            if (std::isnan(t_lo) && d0 < half && d1 >= half) {
                t_lo = times[k - 1] + (times[k] - times[k - 1]) * ((half - d0) / (d1 - d0));
            }
            if (d0 >= half && d1 < half) {
                t_hi = times[k - 1] + (times[k] - times[k - 1]) * ((half - d0) / (d1 - d0));
            }
        }
        if (!std::isnan(t_lo) && !std::isnan(t_hi) && t_hi > t_lo) {
            p.half_width = t_hi - t_lo;
        }
    }
    return p;
}

// Track exact contact angle of a=0 contour intersecting sphere r = R, plus pinch-off detection
struct GeometryDiag {
    bool wall_on_sphere = false;
    double theta_deg = std::numeric_limits<double>::quiet_NaN(); // polar angle from -z (upstream) = 0 to +z = 180
    double contact_angle_deg = std::numeric_limits<double>::quiet_NaN(); // angle between wall normal & radial normal
    bool bubble_detached = false; // closed a>0 region enclosing sphere separated from far wall
    double far_wall_z = std::numeric_limits<double>::quiet_NaN();
};

GeometryDiag measure_geometry(const std::vector<double>& a_tot, int Nr, int Nz, double h, double zmin, double R) {
    GeometryDiag gd;
    // Far wall position at r = min(R + 10, (Nr-6)*h)
    double r_far = std::min(R + 10.0, (Nr - 8) * h);
    double z_prev = zmin + 2 * h;
    double v_prev = sample_field(a_tot, Nr, Nz, h, zmin, r_far, z_prev);
    for (int j = 3; j < Nz - 2; ++j) {
        double z = zmin + j * h;
        double v = sample_field(a_tot, Nr, Nz, h, zmin, r_far, z);
        if ((v_prev < 0.0 && v >= 0.0) || (v_prev > 0.0 && v <= 0.0)) {
            gd.far_wall_z = z_prev + (z - z_prev) * (v_prev / (v_prev - v));
            break;
        }
        z_prev = z; v_prev = v;
    }
    // Check a=0 crossing along circle of radius R + 0.15 (just outside surface boundary layer)
    double rs = R + 0.15;
    const int NA = 360;
    int first_k = -1;
    double th_cross = std::numeric_limits<double>::quiet_NaN();
    for (int k = 1; k <= NA; ++k) {
        double th0 = PI * (k - 1) / NA; // 0 = -z (upstream), PI = +z (downstream)
        double th1 = PI * k / NA;
        double v0 = sample_field(a_tot, Nr, Nz, h, zmin, rs * std::sin(th0), -rs * std::cos(th0));
        double v1 = sample_field(a_tot, Nr, Nz, h, zmin, rs * std::sin(th1), -rs * std::cos(th1));
        if ((v0 < 0.0 && v1 >= 0.0) || (v0 > 0.0 && v1 <= 0.0)) {
            th_cross = th0 + (th1 - th0) * (v0 / (v0 - v1));
            first_k = k;
            break;
        }
    }
    if (first_k >= 0) {
        gd.wall_on_sphere = true;
        gd.theta_deg = th_cross * 180.0 / PI;
        double rc = rs * std::sin(th_cross);
        double zc = -rs * std::cos(th_cross);
        double eps = std::max(0.05, 0.5 * h);
        double ar = (sample_field(a_tot, Nr, Nz, h, zmin, rc + eps, zc) -
                     sample_field(a_tot, Nr, Nz, h, zmin, std::max(0.0, rc - eps), zc)) /
                    ((rc + eps) - std::max(0.0, rc - eps));
        double az = (sample_field(a_tot, Nr, Nz, h, zmin, rc, zc + eps) -
                     sample_field(a_tot, Nr, Nz, h, zmin, rc, zc - eps)) / (2.0 * eps);
        double gnorm = std::sqrt(ar * ar + az * az);
        if (gnorm > 1e-8) {
            double er = std::sin(th_cross), ez = -std::cos(th_cross);
            double c = std::clamp((ar * er + az * ez) / gnorm, -1.0, 1.0);
            // angle between tangent to wall and outward radial vector (i.e. 90 deg when grad a || tangent)
            gd.contact_angle_deg = std::acos(std::abs(c)) * 180.0 / PI;
        }
    }
    // Topological pinch-off test: downstream pole has a > +0.05, far wall has passed z > R + 2,
    // and along a closed semicircular shell outside the sphere (radius r_shell = R + d_s, for some d_s in [0.4, 5])
    // ALL points have a < -0.05 (so the +vacuum bubble around the sphere is genuinely detached from the far wall).
    double a_down = sample_field(a_tot, Nr, Nz, h, zmin, 0.0, R + 0.15);
    if (a_down > 0.05 && !std::isnan(gd.far_wall_z) && gd.far_wall_z > R + 2.0) {
        double max_ds = std::min(5.0, (Nr - 6) * h - R);
        for (double ds = 0.4; ds <= max_ds; ds += 0.25) {
            double rs_chk = R + ds;
            bool all_neg = true;
            for (int k = 0; k <= 60; ++k) {
                double th = PI * k / 60.0;
                if (sample_field(a_tot, Nr, Nz, h, zmin, rs_chk * std::sin(th), -rs_chk * std::cos(th)) > -0.05) {
                    all_neg = false;
                    break;
                }
            }
            if (all_neg) {
                gd.bubble_detached = true;
                break;
            }
        }
    }
    return gd;
}

struct SignContourSnap {
    double t = 0.0;
    double core_a_center = 0.0;
    double core_min_a = 0.0;
    double core_max_a = 0.0;
    double core_09R_max_a = 0.0;
    bool core_all_neg = false;
    double e_ball = 0.0;
    double far_z = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> shell_ds;
    std::vector<double> shell_min_a;
    std::vector<double> shell_max_a;
    double best_pos_shell_ds = std::numeric_limits<double>::quiet_NaN();
    double best_strong_shell_ds = std::numeric_limits<double>::quiet_NaN();
    double max_shell_min_a = -1e9;
    bool closed_neg_core = false;
    bool all_rays_single_cross = false;
    double r0_min = std::numeric_limits<double>::quiet_NaN();
    double r0_max = std::numeric_limits<double>::quiet_NaN();
    double r0_up = std::numeric_limits<double>::quiet_NaN();
    double r0_eq = std::numeric_limits<double>::quiet_NaN();
    double r0_dn = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> r0_ray;
    std::vector<int> ray_cross_cnt;
};

SignContourSnap measure_sign_contour(const std::vector<double>& a_tot, int Nr, int Nz, double h,
                                     double zmin, double R, double sponge_w, double t_now,
                                     double e_ball, double far_z) {
    SignContourSnap sc;
    sc.t = t_now;
    sc.e_ball = e_ball;
    sc.far_z = far_z;
    sc.core_a_center = sample_field(a_tot, Nr, Nz, h, zmin, 0.0, 0.0);
    double cmin = 1e9, cmax = -1e9, c09max = -1e9;
    for (int i = 0; i < Nr; ++i) {
        double ri = (i + 0.5) * h;
        if (ri > R) break;
        for (int j = 0; j < Nz; ++j) {
            double zj = zmin + j * h;
            double rho2 = ri * ri + zj * zj;
            if (rho2 <= R * R) {
                double av = a_tot[static_cast<size_t>(i) * Nz + j];
                if (av < cmin) cmin = av;
                if (av > cmax) cmax = av;
                if (rho2 <= 0.81 * R * R && av > c09max) c09max = av;
            }
        }
    }
    sc.core_min_a = cmin;
    sc.core_max_a = cmax;
    sc.core_09R_max_a = c09max;
    sc.core_all_neg = (cmax < 0.0);

    double rmax_safe = Nr * h - sponge_w - 0.5;
    std::vector<double> ds_list = {0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0};
    for (double ds : ds_list) {
        double rs = R + ds;
        if (rs >= rmax_safe) continue;
        double smin = 1e9, smax = -1e9;
        const int NA = 180;
        for (int k = 0; k <= NA; ++k) {
            double th = PI * k / NA;
            double av = sample_field(a_tot, Nr, Nz, h, zmin, rs * std::sin(th), -rs * std::cos(th));
            if (av < smin) smin = av;
            if (av > smax) smax = av;
        }
        sc.shell_ds.push_back(ds);
        sc.shell_min_a.push_back(smin);
        sc.shell_max_a.push_back(smax);
        if (smin > sc.max_shell_min_a) sc.max_shell_min_a = smin;
        if (std::isnan(sc.best_pos_shell_ds) && smin > 0.05) sc.best_pos_shell_ds = ds;
        if (std::isnan(sc.best_strong_shell_ds) && smin > 0.50) sc.best_strong_shell_ds = ds;
    }
    sc.closed_neg_core = (sc.core_max_a < 0.0 && sc.max_shell_min_a > 0.05);

    const int NR_ANGLES = 37; // 0, 5, ..., 180 deg
    double rho_ray_max = std::min(R + 6.0, rmax_safe);
    double dr = 0.025;
    int nr_pts = static_cast<int>(std::floor(rho_ray_max / dr));
    bool all_once = true;
    double r0min = 1e9, r0max = -1e9;
    for (int m = 0; m < NR_ANGLES; ++m) {
        double th = PI * m / (NR_ANGLES - 1);
        double st = std::sin(th), ct = -std::cos(th); // 0 = -z upstream, PI = +z downstream
        double v_prev = sample_field(a_tot, Nr, Nz, h, zmin, 0.0, 0.0);
        int cnt = 0;
        double r_first = std::numeric_limits<double>::quiet_NaN();
        for (int k = 1; k <= nr_pts; ++k) {
            double rho = k * dr;
            double v = sample_field(a_tot, Nr, Nz, h, zmin, rho * st, rho * ct);
            if ((v_prev < 0.0 && v >= 0.0) || (v_prev > 0.0 && v <= 0.0)) {
                double rc = (k - 1) * dr + dr * (v_prev / (v_prev - v));
                if (cnt == 0) r_first = rc;
                cnt++;
            }
            v_prev = v;
        }
        sc.r0_ray.push_back(r_first);
        sc.ray_cross_cnt.push_back(cnt);
        if (cnt != 1) all_once = false;
        if (!std::isnan(r_first)) {
            if (r_first < r0min) r0min = r_first;
            if (r_first > r0max) r0max = r_first;
        }
    }
    sc.all_rays_single_cross = all_once;
    if (r0min < r0max + 1e-12) {
        sc.r0_min = r0min;
        sc.r0_max = r0max;
    }
    sc.r0_up = sc.r0_ray.front();
    sc.r0_eq = sc.r0_ray[(NR_ANGLES - 1) / 2];
    sc.r0_dn = sc.r0_ray.back();
    return sc;
}

std::string json_num(double x, int prec = 10) {
    if (std::isnan(x) || std::isinf(x)) return "null";
    std::ostringstream os;
    os << std::setprecision(prec) << std::defaultfloat << x;
    return os.str();
}

void write_probe_json(std::ostream& os, const std::string& name, const ProbeStats& p, bool comma) {
    os << "    \"" << name << "\": {"
       << "\"a_start\": " << json_num(p.a_start, 9)
       << ", \"a_end\": " << json_num(p.a_end, 9)
       << ", \"first_cross\": " << json_num(p.first_cross, 9)
       << ", \"last_cross\": " << json_num(p.last_cross, 9)
       << ", \"cross_count\": " << p.cross_count
       << ", \"min_a2\": " << json_num(p.min_a2, 9)
       << ", \"t_min_a2\": " << json_num(p.t_min_a2, 9)
       << ", \"max_dev_a2\": " << json_num(p.max_dev_a2, 9)
       << ", \"dose\": " << json_num(p.dose, 9)
       << ", \"fwhm\": " << json_num(p.half_width, 9)
       << "}" << (comma ? "," : "") << "\n";
}

} // namespace

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto need = [&](const std::string& name) -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << name << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (arg == "--model") cfg.model = need(arg);
        else if (arg == "--profile") cfg.profile = need(arg);
        else if (arg == "--stepper") cfg.stepper = need(arg);
        else if (arg == "--R") cfg.R = std::stod(need(arg));
        else if (arg == "--g") cfg.g = std::stod(need(arg));
        else if (arg == "--v") cfg.v = std::stod(need(arg));
        else if (arg == "--h") cfg.h = std::stod(need(arg));
        else if (arg == "--cfl") cfg.cfl = std::stod(need(arg));
        else if (arg == "--pad_r") cfg.pad_r = std::stod(need(arg));
        else if (arg == "--pad_z") cfg.pad_z = std::stod(need(arg));
        else if (arg == "--z_gap") cfg.z_start_gap = std::stod(need(arg));
        else if (arg == "--t_after") cfg.t_after = std::stod(need(arg));
        else if (arg == "--t_end") { cfg.has_t_end = true; cfg.t_end_override = std::stod(need(arg)); }
        else if (arg == "--sponge_w") cfg.sponge_w = std::stod(need(arg));
        else if (arg == "--subcell") cfg.subcell = std::stoi(need(arg));
        else if (arg == "--smooth_eps") cfg.smooth_eps = std::stod(need(arg));
        else if (arg == "--wall_rw") cfg.wall_rw = std::stod(need(arg));
        else if (arg == "--out") cfg.out_path = need(arg);
        else if (arg == "--label") cfg.label = need(arg);
        else if (arg == "--threads") cfg.threads = std::stoi(need(arg));
        else if (arg == "--relax_steps") cfg.relax_steps = std::stoi(need(arg));
        else if (arg == "--relax_tol") cfg.relax_tol = std::stod(need(arg));
        else if (arg == "--dump_ts") cfg.dump_ts = true;
        else if (arg == "--dump_contour") cfg.dump_contour = true;
        else if (arg == "--dump_static") cfg.dump_static = true;
        else if (arg == "--dump_sign_contour") cfg.dump_sign_contour = true;
        else if (arg == "--sign_contour_tmin") cfg.sign_contour_tmin = std::stod(need(arg));
        else if (arg == "--sign_contour_dt") cfg.sign_contour_dt = std::stod(need(arg));
        else if (arg == "--no_sponge") cfg.no_sponge = true;
        else if (arg == "--free_test") cfg.free_test = true;
        else { std::cerr << "Unknown arg: " << arg << "\n"; return 2; }
    }

#ifdef _OPENMP
    omp_set_num_threads(cfg.threads);
#endif

    const double h = cfg.h;
    const double inv_h2 = 1.0 / (h * h);
    const double gamma = 1.0 / std::sqrt(1.0 - cfg.v * cfg.v);
    const bool is_dms = (cfg.model == "dms");
    const bool is_curved = (cfg.wall_rw != 0.0);
    const double rw_abs = std::abs(cfg.wall_rw);
    const bool is_concave = (cfg.wall_rw < 0.0);

    const double Lr = cfg.R + cfg.pad_r;
    const double Lz = cfg.R + cfg.pad_z;
    const int Nr = static_cast<int>(std::round(Lr / h));
    const int half_Nz = static_cast<int>(std::round(Lz / h));
    const int Nz = 2 * half_Nz + 1;
    const double zmin = -half_Nz * h;
    const double rmax_actual = Nr * h;

    const double t_start = -(cfg.R + cfg.z_start_gap) / cfg.v;
    const double t_end = cfg.has_t_end
                             ? cfg.t_end_override
                             : ((cfg.R + cfg.z_start_gap) / cfg.v + cfg.t_after);

    // Precompute radial FV geometry weights and cell-averaged coupling g_{i,j}
    std::vector<double> r_c(Nr), wm(Nr), wp(Nr);
    for (int i = 0; i < Nr; ++i) {
        double ri = (i + 0.5) * h;
        double rm = i * h;
        double rp = (i + 1) * h;
        r_c[i] = ri;
        wm[i] = rm / (ri * h * h);
        wp[i] = rp / (ri * h * h);
    }
    const size_t N = static_cast<size_t>(Nr) * Nz;
    std::vector<double> g_grid(N, 0.0);
    std::vector<double> sponge(N, 0.0);
    double g_max = 0.0;
    const double r_sp0 = rmax_actual - cfg.sponge_w;
    const double z_sp0 = half_Nz * h - cfg.sponge_w;
    for (int i = 0; i < Nr; ++i) {
        double ri = r_c[i];
        double sr = (!cfg.no_sponge && ri > r_sp0) ? (ri - r_sp0) / cfg.sponge_w : 0.0;
        for (int j = 0; j < Nz; ++j) {
            double zj = zmin + j * h;
            size_t idx = static_cast<size_t>(i) * Nz + j;
            double gv = cfg.free_test ? 0.0 : g_cell(cfg, ri, zj, h);
            g_grid[idx] = gv;
            if (gv > g_max) g_max = gv;
            double sz = (!cfg.no_sponge && std::abs(zj) > z_sp0) ? (std::abs(zj) - z_sp0) / cfg.sponge_w : 0.0;
            double s = std::max(sr, sz);
            sponge[idx] = cfg.sponge_amp * s * s;
        }
    }

    // Exact linearized stability limit for 2D cylindrical leapfrog/Verlet
    const double lam_max = 8.0 * inv_h2 + g_max + 4.0;
    const double dt_stab = 2.0 / std::sqrt(lam_max);
    double dt = std::min(cfg.cfl * h, 0.80 * dt_stab);
    if (cfg.stepper == "yoshida4") dt = std::min(dt, 0.65 * dt_stab);
    int n_steps = static_cast<int>(std::ceil((t_end - t_start) / dt));
    dt = (t_end - t_start) / n_steps;

    // Step 1: exact 1D spherical static profile + 2D relaxation on the exact discrete FV operator
    double rmax_1d = std::sqrt(rmax_actual * rmax_actual + (half_Nz * h) * (half_Nz * h)) + 5.0;
    Static1D s1d = solve_static_1d(cfg, rmax_1d);

    std::vector<double> a_stat(N, is_dms ? -1.0 : 1.0);
    double relax_res = 0.0;
    if (!cfg.free_test && cfg.g > 0.0 && !is_dms) {
        for (int i = 0; i < Nr; ++i) {
            double ri = r_c[i];
            for (int j = 0; j < Nz; ++j) {
                double zj = zmin + j * h;
                double rho = std::sqrt(ri * ri + zj * zj);
                a_stat[static_cast<size_t>(i) * Nz + j] = interp_1d(s1d, rho);
            }
        }
        // Damped Red-Black Gauss-Seidel Newton relaxation of exact 2D discrete operator
        for (int it = 0; it < cfg.relax_steps; ++it) {
            double max_r = 0.0;
            // Red-black Gauss-Seidel Newton step
            for (int color = 0; color < 2; ++color) {
                #pragma omp parallel for reduction(max:max_r) schedule(static)
                for (int i = 0; i < Nr - 1; ++i) {
                    int j0 = (color + i) & 1;
                    if (j0 == 0) j0 = 2;
                    for (int j = j0; j < Nz - 1; j += 2) {
                        size_t idx = static_cast<size_t>(i) * Nz + j;
                        double am = (i == 0) ? a_stat[idx] : a_stat[idx - Nz];
                        double ap = a_stat[idx + Nz];
                        double azm = a_stat[idx - 1];
                        double azp = a_stat[idx + 1];
                        double ai = a_stat[idx];
                        double lap = wp[i] * (ap - ai) - wm[i] * (ai - am) + inv_h2 * (azp - 2.0 * ai + azm);
                        double Rval = lap - 2.0 * (ai * ai - 1.0) * ai - g_grid[idx] * ai;
                        double diag = -(wp[i] + wm[i] + 2.0 * inv_h2) - (6.0 * ai * ai - 2.0 + g_grid[idx]);
                        double da = -Rval / diag;
                        a_stat[idx] = std::clamp(ai + 0.9 * da, 0.0, 1.05);
                        if (std::abs(Rval) > max_r) max_r = std::abs(Rval);
                    }
                }
            }
            relax_res = max_r;
            if (max_r < cfg.relax_tol) break;
        }
    }

    // Compute exact discrete static energy (excess over vacuum a=+/-1)
    auto compute_energy = [&](const std::vector<double>& a_tot, const std::vector<double>& vel,
                              double r_cut, bool only_ball) -> double {
        double E = 0.0;
        for (int i = 0; i < Nr - 1; ++i) {
            double ri = r_c[i];
            double vol = 2.0 * PI * ri * h * h;
            for (int j = 1; j < Nz - 1; ++j) {
                double zj = zmin + j * h;
                if (only_ball && ri * ri + zj * zj > r_cut * r_cut) continue;
                size_t idx = static_cast<size_t>(i) * Nz + j;
                double ai = a_tot[idx];
                double vi = vel[idx];
                double dr_p = (a_tot[idx + Nz] - ai) / h;
                double dz_p = (a_tot[idx + 1] - ai) / h;
                double w = 0.5 * (ai * ai - 1.0) * (ai * ai - 1.0);
                double coupling = is_dms ? 0.5 * g_grid[idx] * (ai + 1.0) * (ai + 1.0)
                                         : 0.5 * g_grid[idx] * ai * ai;
                double e_grad = 0.5 * ((ri + 0.5 * h) / ri * dr_p * dr_p + dz_p * dz_p);
                E += vol * (0.5 * vi * vi + e_grad + w + coupling);
            }
        }
        return E;
    };

    std::vector<double> zero_v(N, 0.0);
    double E_static_ball = compute_energy(a_stat, zero_v, cfg.R + 4.0, true);
    double E_static_all = compute_energy(a_stat, zero_v, 0.0, false);

    // Compute exact 1D background wave if curved spherical wall is requested
    std::vector<double> cw_a, cw_v, cw_acc;
    double cw_dr = 0.0;
    double cw_rmax = 0.0;
    double cw_center_z = is_concave
        ? (rw_abs - (cfg.R + cfg.z_start_gap))
        : (-(cfg.R + cfg.z_start_gap) - rw_abs);
    int cw_n = 0;
    auto init_curved_bg = [&]() {
        cw_dr = std::min(0.02, h / 4.0);
        cw_rmax = std::max(rmax_actual, rw_abs + 2.0 * Lz) + 20.0;
        cw_n = static_cast<int>(std::ceil(cw_rmax / cw_dr));
        cw_a.assign(cw_n, is_concave ? -1.0 : 1.0);
        cw_v.assign(cw_n, 0.0);
        cw_acc.assign(cw_n, 0.0);
        for (int i = 0; i < cw_n; ++i) {
            double rr = (i + 0.5) * cw_dr;
            double xi = gamma * (rr - rw_abs);
            double sech = 1.0 / std::cosh(xi);
            if (is_concave) {
                // Inside rr < rw_abs (ahead, near sphere): a=+1; outside (behind): a=-1; shrinks inward (R_b'=-v)
                cw_a[i] = -std::tanh(xi);
                cw_v[i] = -gamma * cfg.v * sech * sech;
            } else {
                // Inside rr < rw_abs (behind): a=-1; outside (ahead, near sphere): a=+1; expands outward (R_b'=+v)
                cw_a[i] = std::tanh(xi);
                cw_v[i] = -gamma * cfg.v * sech * sech;
            }
        }
    };
    auto step_curved_bg = [&](double d_outer) {
        const double outer_bc = is_concave ? -1.0 : 1.0;
        const double dt_max_1d = 0.4 * cw_dr;
        const int nsub = std::max(1, static_cast<int>(std::ceil(std::abs(d_outer) / dt_max_1d)));
        const double dsub = d_outer / nsub;
        auto fill_acc = [&]() {
            for (int i = 0; i < cw_n; ++i) {
                double rm = i * cw_dr, rp = (i + 1) * cw_dr;
                double vol = (rp * rp * rp - rm * rm * rm) / 3.0;
                double am = (i == 0) ? cw_a[0] : cw_a[i - 1];
                double ap = (i == cw_n - 1) ? outer_bc : cw_a[i + 1];
                double lap = ((rp * rp) * (ap - cw_a[i]) - (rm * rm) * (cw_a[i] - am)) / (vol * cw_dr);
                double ai = cw_a[i];
                cw_acc[i] = lap - 2.0 * (ai * ai - 1.0) * ai;
            }
        };
        for (int s = 0; s < nsub; ++s) {
            fill_acc();
            for (int i = 0; i < cw_n; ++i) cw_v[i] += 0.5 * dsub * cw_acc[i];
            for (int i = 0; i < cw_n; ++i) cw_a[i] += dsub * cw_v[i];
            fill_acc();
            for (int i = 0; i < cw_n; ++i) cw_v[i] += 0.5 * dsub * cw_acc[i];
        }
    };
    auto eval_curved = [&](double rr) -> double {
        double f = rr / cw_dr - 0.5;
        int i = static_cast<int>(std::floor(f));
        if (i < 0) return cw_a[0];
        if (i >= cw_n - 1) return is_concave ? -1.0 : 1.0;
        double s = f - i;
        return (1.0 - s) * cw_a[i] + s * cw_a[i + 1];
    };
    if (is_curved) init_curved_bg();

    // Exact planar incident wall at z, t:
    // For "sym": wall travels +z from -1 (behind) to +1 (ahead), so at t_start = -(R+gap)/v, sphere sits in +1 vacuum.
    // For "dms": wall travels +z from +1 (behind) to -1 (ahead) so sphere sits initially in a=-1 unshifted vacuum!
    auto inc_a = [&](double r, double z, double t) -> double {
        if (is_curved) {
            double rr = std::sqrt(r * r + (z - cw_center_z) * (z - cw_center_z));
            double v = eval_curved(rr);
            return is_dms ? -v : v;
        }
        double xi = gamma * (z - cfg.v * t);
        double w = std::tanh(xi);
        return is_dms ? -w : w;
    };
    auto inc_at = [&](double z, double t) -> double {
        double xi = gamma * (z - cfg.v * t);
        double sech = 1.0 / std::cosh(xi);
        double wt = -gamma * cfg.v * sech * sech;
        return is_dms ? -wt : wt;
    };

    // Difference field u = a - a_inc, du/dt = vu
    std::vector<double> u(N, 0.0), vu(N, 0.0), acc(N, 0.0), a_tot(N, 0.0);
    for (int i = 0; i < Nr; ++i) {
        double ri = r_c[i];
        for (int j = 0; j < Nz; ++j) {
            double zj = zmin + j * h;
            size_t idx = static_cast<size_t>(i) * Nz + j;
            double ai = inc_a(ri, zj, t_start);
            double ati = is_curved ? 0.0 : inc_at(zj, t_start);
            double ast = a_stat[idx];
            if (is_dms) {
                u[idx] = 0.0;
                vu[idx] = 0.0;
            } else {
                u[idx] = (ast - 1.0) * ai;
                vu[idx] = (ast - 1.0) * ati;
            }
            if (cfg.free_test) {
                u[idx] = 0.0;
                vu[idx] = 0.0;
            }
            a_tot[idx] = ai + u[idx];
        }
    }

    auto compute_acc = [&](const std::vector<double>& u_in, const std::vector<double>& vu_in,
                           double t_now, std::vector<double>& acc_out) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < Nr - 1; ++i) {
            double wmi = wm[i], wpi = wp[i];
            for (int j = 1; j < Nz - 1; ++j) {
                size_t idx = static_cast<size_t>(i) * Nz + j;
                double ui = u_in[idx];
                double um = (i == 0) ? ui : u_in[idx - Nz];
                double up = u_in[idx + Nz];
                double uzm = u_in[idx - 1];
                double uzp = u_in[idx + 1];
                double lap = wpi * (up - ui) - wmi * (ui - um) + inv_h2 * (uzp - 2.0 * ui + uzm);
                double ai = is_curved ? (is_dms ? -eval_curved(std::sqrt(r_c[i]*r_c[i] + (zmin+j*h-cw_center_z)*(zmin+j*h-cw_center_z)))
                                                : eval_curved(std::sqrt(r_c[i]*r_c[i] + (zmin+j*h-cw_center_z)*(zmin+j*h-cw_center_z))))
                                      : (is_dms ? -std::tanh(gamma * ((zmin + j * h) - cfg.v * t_now))
                                                : std::tanh(gamma * ((zmin + j * h) - cfg.v * t_now)));
                double nl = 2.0 * ui * (3.0 * ai * ai + 3.0 * ai * ui + ui * ui - 1.0);
                double matter = is_dms ? g_grid[idx] * (ai + ui + 1.0) : g_grid[idx] * (ai + ui);
                acc_out[idx] = lap - nl - matter - sponge[idx] * vu_in[idx];
            }
        }
    };

    // Velocity-Verlet kick-drift-kick step for time-dependent damped system (exact symplectic when sponge=0)
    auto verlet_step = [&](double& t_cur, double dt_step) {
        compute_acc(u, vu, t_cur, acc);
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < N; ++idx) {
            vu[idx] += 0.5 * dt_step * acc[idx];
            u[idx] += dt_step * vu[idx];
        }
        if (is_curved) step_curved_bg(dt_step);
        t_cur += dt_step;
        compute_acc(u, vu, t_cur, acc);
        // Handle linear damping implicitly in the second half-kick for exact stability
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < N; ++idx) {
            double sp = sponge[idx];
            if (sp > 0.0) {
                // acc already contains -sp*vu_old; remove it and apply trapezoidal damping
                double acc_clean = acc[idx] + sp * vu[idx];
                vu[idx] = (vu[idx] + 0.5 * dt_step * acc_clean) / (1.0 + 0.5 * dt_step * sp);
            } else {
                vu[idx] += 0.5 * dt_step * acc[idx];
            }
        }
    };

    // Yoshida 4th-order symplectic integrator (for cross-check)
    const double cbrt2 = std::cbrt(2.0);
    const double y_w1 = 1.0 / (2.0 - cbrt2);
    const double y_w0 = -cbrt2 / (2.0 - cbrt2);

    // Probe definitions:
    struct ProbeDef { std::string name; double r; double z; };
    std::vector<ProbeDef> pdefs = {
        {"upstream",    0.0,                        -cfg.R},
        {"center",      0.0,                         0.0},
        {"downstream",  0.0,                         cfg.R},
        {"equator",     cfg.R,                       0.0},
        {"deg30",       cfg.R * std::sin(PI/6),     -cfg.R * std::cos(PI/6)},
        {"deg45",       cfg.R * std::sin(PI/4),     -cfg.R * std::cos(PI/4)},
        {"deg60",       cfg.R * std::sin(PI/3),     -cfg.R * std::cos(PI/3)},
        {"deg120",      cfg.R * std::sin(2*PI/3),   -cfg.R * std::cos(2*PI/3)},
        {"deg135",      cfg.R * std::sin(3*PI/4),   -cfg.R * std::cos(3*PI/4)},
        {"deg150",      cfg.R * std::sin(5*PI/6),   -cfg.R * std::cos(5*PI/6)},
        {"alt_leo_up",  0.0,                        -cfg.R * 1.063},
        {"alt_leo_dn",  0.0,                         cfg.R * 1.063},
        {"alt_05R_dn",  0.0,                         cfg.R * 1.5},
        {"alt_1R_dn",   0.0,                         cfg.R * 2.0},
        {"alt_gps_dn",  0.0,                         cfg.R * 4.17},
        {"alt_gps_eq",  cfg.R * 4.17,                0.0},
        {"far_r10",     std::min(10.0, rmax_actual - 8.0), 0.0}
    };
    std::vector<double> times;
    std::vector<std::vector<double>> traces(pdefs.size());
    std::vector<double> e_ball_hist, e_tot_hist, e_times;
    std::vector<double> geom_times, geom_theta, geom_cang, geom_farz;
    std::vector<int> geom_pinch;
    std::vector<SignContourSnap> sign_snaps;
    double next_sc_t = cfg.sign_contour_tmin;
    double t_pinch_first = std::numeric_limits<double>::quiet_NaN();
    double t_pinch_last = std::numeric_limits<double>::quiet_NaN();
    double max_contact_dev = 0.0;
    double mean_contact_deg = 0.0;
    int n_contact = 0;

    auto record_state = [&](double t_now, bool do_heavy, bool is_last) {
        times.push_back(t_now);
        for (size_t k = 0; k < pdefs.size(); ++k) {
            double ai = inc_a(pdefs[k].r, pdefs[k].z, t_now);
            double ui = sample_field(u, Nr, Nz, h, zmin, pdefs[k].r, pdefs[k].z);
            traces[k].push_back(ai + ui);
        }
        bool do_sc = cfg.dump_sign_contour && (t_now >= next_sc_t - 1e-9 || is_last);
        if (do_heavy || do_sc) {
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < Nr; ++i) {
                double ri = r_c[i];
                for (int j = 0; j < Nz; ++j) {
                    size_t idx = static_cast<size_t>(i) * Nz + j;
                    a_tot[idx] = inc_a(ri, zmin + j * h, t_now) + u[idx];
                }
            }
            GeometryDiag gd = measure_geometry(a_tot, Nr, Nz, h, zmin, cfg.R);
            double eb_cur = std::numeric_limits<double>::quiet_NaN();
            if (do_heavy) {
                geom_times.push_back(t_now);
                geom_theta.push_back(gd.theta_deg);
                geom_cang.push_back(gd.contact_angle_deg);
                geom_farz.push_back(gd.far_wall_z);
                geom_pinch.push_back(gd.bubble_detached ? 1 : 0);
                if (gd.bubble_detached) {
                    if (std::isnan(t_pinch_first)) t_pinch_first = t_now;
                    t_pinch_last = t_now;
                }
                if (!std::isnan(gd.contact_angle_deg) && gd.theta_deg > 30.0 && gd.theta_deg < 150.0) {
                    mean_contact_deg += gd.contact_angle_deg;
                    n_contact++;
                    max_contact_dev = std::max(max_contact_dev, std::abs(gd.contact_angle_deg - 90.0));
                }
                if (cfg.check_energy) {
                    std::vector<double> v_tot(N, 0.0);
                    #pragma omp parallel for schedule(static)
                    for (int i = 0; i < Nr; ++i) {
                        for (int j = 0; j < Nz; ++j) {
                            size_t idx = static_cast<size_t>(i) * Nz + j;
                            v_tot[idx] = (is_curved ? 0.0 : inc_at(zmin + j * h, t_now)) + vu[idx];
                        }
                    }
                    double eb = compute_energy(a_tot, v_tot, cfg.R + 4.0, true);
                    double et = compute_energy(a_tot, v_tot, 0.0, false);
                    eb_cur = eb - E_static_ball;
                    e_times.push_back(t_now);
                    e_ball_hist.push_back(eb_cur);
                    e_tot_hist.push_back(et - E_static_all);
                }
            }
            if (do_sc) {
                if (std::isnan(eb_cur)) {
                    std::vector<double> v_tot(N, 0.0);
                    #pragma omp parallel for schedule(static)
                    for (int i = 0; i < Nr; ++i) {
                        for (int j = 0; j < Nz; ++j) {
                            size_t idx = static_cast<size_t>(i) * Nz + j;
                            v_tot[idx] = (is_curved ? 0.0 : inc_at(zmin + j * h, t_now)) + vu[idx];
                        }
                    }
                    eb_cur = compute_energy(a_tot, v_tot, cfg.R + 4.0, true) - E_static_ball;
                }
                sign_snaps.push_back(measure_sign_contour(a_tot, Nr, Nz, h, zmin, cfg.R, cfg.sponge_w, t_now, eb_cur, gd.far_wall_z));
                while (next_sc_t <= t_now + 1e-9) next_sc_t += cfg.sign_contour_dt;
            }
        }
    };

    double t_cur = t_start;
    int heavy_stride = std::max(1, static_cast<int>(std::round(cfg.extra_diag_dt / dt)));
    record_state(t_cur, true, false);

    double max_u_free = 0.0;
    for (int step = 1; step <= n_steps; ++step) {
        if (cfg.stepper == "yoshida4") {
            verlet_step(t_cur, y_w1 * dt);
            verlet_step(t_cur, y_w0 * dt);
            verlet_step(t_cur, y_w1 * dt);
        } else {
            verlet_step(t_cur, dt);
        }
        if (cfg.free_test) {
            for (double uv : u) max_u_free = std::max(max_u_free, std::abs(uv));
        }
        bool do_heavy = (step % heavy_stride == 0) || (step == n_steps);
        record_state(t_cur, do_heavy, step == n_steps);
    }

    // Check residual energy near sphere at end and peak excess energy
    double e_excess_end = e_ball_hist.empty() ? 0.0 : e_ball_hist.back();
    double e_tot_start = e_tot_hist.empty() ? 0.0 : e_tot_hist.front();
    double e_tot_end = e_tot_hist.empty() ? 0.0 : e_tot_hist.back();
    double e_tot_max_drift = 0.0;
    for (double et : e_tot_hist) e_tot_max_drift = std::max(e_tot_max_drift, std::abs(et - e_tot_start));

    // Causal check: distance from sphere surface to sponge onset vs elapsed time from first wall contact
    double causal_dist = std::min(cfg.pad_r, cfg.pad_z) - cfg.sponge_w;
    double elapsed_from_hit = t_end - (-cfg.R / cfg.v);
    bool strictly_causal = (2.0 * causal_dist >= elapsed_from_hit);

    // Output JSON
    std::ostringstream out;
    out << "{\n";
    out << "  \"label\": \"" << cfg.label << "\",\n";
    out << "  \"model\": \"" << cfg.model << "\",\n";
    out << "  \"profile\": \"" << cfg.profile << "\",\n";
    out << "  \"stepper\": \"" << cfg.stepper << "\",\n";
    out << "  \"R\": " << json_num(cfg.R, 8) << ",\n";
    out << "  \"g\": " << json_num(cfg.g, 8) << ",\n";
    out << "  \"v\": " << json_num(cfg.v, 8) << ",\n";
    out << "  \"gamma\": " << json_num(gamma, 10) << ",\n";
    out << "  \"h\": " << json_num(h, 10) << ",\n";
    out << "  \"dt\": " << json_num(dt, 10) << ",\n";
    out << "  \"dt_stab\": " << json_num(dt_stab, 10) << ",\n";
    out << "  \"n_steps\": " << n_steps << ",\n";
    out << "  \"Nr\": " << Nr << ",\n";
    out << "  \"Nz\": " << Nz << ",\n";
    out << "  \"Lr\": " << json_num(rmax_actual, 8) << ",\n";
    out << "  \"Lz\": " << json_num(half_Nz * h, 8) << ",\n";
    out << "  \"subcell\": " << cfg.subcell << ",\n";
    out << "  \"smooth_eps\": " << json_num(cfg.smooth_eps, 8) << ",\n";
    out << "  \"wall_rw\": " << json_num(cfg.wall_rw, 8) << ",\n";
    out << "  \"sponge_w\": " << json_num(cfg.sponge_w, 8) << ",\n";
    out << "  \"t_start\": " << json_num(t_start, 9) << ",\n";
    out << "  \"t_end\": " << json_num(t_end, 9) << ",\n";
    out << "  \"causal_margin\": " << json_num(2.0 * causal_dist - elapsed_from_hit, 8) << ",\n";
    out << "  \"strictly_causal\": " << (strictly_causal ? "true" : "false") << ",\n";
    out << "  \"static_1d_residual\": " << json_num(s1d.residual, 6) << ",\n";
    out << "  \"static_2d_residual\": " << json_num(relax_res, 6) << ",\n";
    out << "  \"static_1d_center\": " << json_num(interp_1d(s1d, 0.0), 10) << ",\n";
    out << "  \"static_1d_surface\": " << json_num(interp_1d(s1d, cfg.R), 10) << ",\n";
    out << "  \"D_free\": " << json_num(2.0 / (gamma * cfg.v), 12) << ",\n";
    out << "  \"free_upstream\": " << json_num(-cfg.R / cfg.v, 10) << ",\n";
    out << "  \"free_downstream\": " << json_num(cfg.R / cfg.v, 10) << ",\n";
    out << "  \"free_test_max_u\": " << json_num(max_u_free, 6) << ",\n";
    out << "  \"E_static_ball\": " << json_num(E_static_ball, 10) << ",\n";
    out << "  \"E_static_all\": " << json_num(E_static_all, 10) << ",\n";
    out << "  \"E_excess_ball_end\": " << json_num(e_excess_end, 10) << ",\n";
    out << "  \"E_excess_ball_peak\": " << json_num(e_ball_hist.empty() ? 0.0 : *std::max_element(e_ball_hist.begin(), e_ball_hist.end()), 10) << ",\n";
    out << "  \"E_tot_start\": " << json_num(e_tot_start, 10) << ",\n";
    out << "  \"E_tot_end\": " << json_num(e_tot_end, 10) << ",\n";
    out << "  \"E_tot_max_drift\": " << json_num(e_tot_max_drift, 10) << ",\n";
    out << "  \"pinch_off_detected\": " << (std::isnan(t_pinch_first) ? "false" : "true") << ",\n";
    out << "  \"t_pinch_first\": " << json_num(t_pinch_first, 8) << ",\n";
    out << "  \"t_pinch_last\": " << json_num(t_pinch_last, 8) << ",\n";
    out << "  \"mean_contact_angle_deg\": " << (n_contact > 0 ? json_num(mean_contact_deg / n_contact, 6) : "null") << ",\n";
    out << "  \"max_contact_dev_from_90\": " << (n_contact > 0 ? json_num(max_contact_dev, 6) : "null") << ",\n";
    out << "  \"n_contact_samples\": " << n_contact << ",\n";
    out << "  \"probes\": {\n";
    for (size_t k = 0; k < pdefs.size(); ++k) {
        ProbeStats ps = analyze_probe(times, traces[k]);
        write_probe_json(out, pdefs[k].name, ps, k + 1 < pdefs.size());
    }
    out << "  }";
    if (cfg.dump_ts) {
        out << ",\n  \"ts\": {\n";
        int stride = std::max(1, static_cast<int>(times.size()) / 400);
        out << "    \"t\": [";
        for (size_t k = 0; k < times.size(); k += stride) {
            if (k > 0) out << ", ";
            out << json_num(times[k], 6);
        }
        out << "]";
        for (size_t p = 0; p < 4; ++p) {
            out << ",\n    \"" << pdefs[p].name << "\": [";
            for (size_t k = 0; k < times.size(); k += stride) {
                if (k > 0) out << ", ";
                out << json_num(traces[p][k], 7);
            }
            out << "]";
        }
        out << "\n  }";
    }
    if (cfg.dump_contour) {
        out << ",\n  \"geom\": {\n    \"t\": [";
        for (size_t k = 0; k < geom_times.size(); ++k) { if (k) out << ", "; out << json_num(geom_times[k], 6); }
        out << "],\n    \"theta_deg\": [";
        for (size_t k = 0; k < geom_theta.size(); ++k) { if (k) out << ", "; out << json_num(geom_theta[k], 5); }
        out << "],\n    \"contact_deg\": [";
        for (size_t k = 0; k < geom_cang.size(); ++k) { if (k) out << ", "; out << json_num(geom_cang[k], 5); }
        out << "],\n    \"far_z\": [";
        for (size_t k = 0; k < geom_farz.size(); ++k) { if (k) out << ", "; out << json_num(geom_farz[k], 5); }
        out << "],\n    \"pinch\": [";
        for (size_t k = 0; k < geom_pinch.size(); ++k) { if (k) out << ", "; out << geom_pinch[k]; }
        out << "]\n  }";
    }
    if (cfg.dump_sign_contour) {
        out << ",\n  \"sign_contours\": [\n";
        for (size_t s = 0; s < sign_snaps.size(); ++s) {
            const auto& sc = sign_snaps[s];
            out << "    {\"t\": " << json_num(sc.t, 7)
                << ", \"core_a_center\": " << json_num(sc.core_a_center, 8)
                << ", \"core_min_a\": " << json_num(sc.core_min_a, 8)
                << ", \"core_max_a\": " << json_num(sc.core_max_a, 8)
                << ", \"core_09R_max_a\": " << json_num(sc.core_09R_max_a, 8)
                << ", \"core_all_neg\": " << (sc.core_all_neg ? "true" : "false")
                << ", \"e_ball\": " << json_num(sc.e_ball, 8)
                << ", \"far_z\": " << json_num(sc.far_z, 7)
                << ", \"best_pos_shell_ds\": " << json_num(sc.best_pos_shell_ds, 5)
                << ", \"best_strong_shell_ds\": " << json_num(sc.best_strong_shell_ds, 5)
                << ", \"max_shell_min_a\": " << json_num(sc.max_shell_min_a, 8)
                << ", \"closed_neg_core\": " << (sc.closed_neg_core ? "true" : "false")
                << ", \"all_rays_single_cross\": " << (sc.all_rays_single_cross ? "true" : "false")
                << ", \"r0_min\": " << json_num(sc.r0_min, 6)
                << ", \"r0_max\": " << json_num(sc.r0_max, 6)
                << ", \"r0_up\": " << json_num(sc.r0_up, 6)
                << ", \"r0_eq\": " << json_num(sc.r0_eq, 6)
                << ", \"r0_dn\": " << json_num(sc.r0_dn, 6)
                << ", \"shell_ds\": [";
            for (size_t k = 0; k < sc.shell_ds.size(); ++k) { if (k) out << ", "; out << json_num(sc.shell_ds[k], 5); }
            out << "], \"shell_min_a\": [";
            for (size_t k = 0; k < sc.shell_min_a.size(); ++k) { if (k) out << ", "; out << json_num(sc.shell_min_a[k], 6); }
            out << "], \"shell_max_a\": [";
            for (size_t k = 0; k < sc.shell_max_a.size(); ++k) { if (k) out << ", "; out << json_num(sc.shell_max_a[k], 6); }
            out << "], \"r0_ray\": [";
            for (size_t k = 0; k < sc.r0_ray.size(); ++k) { if (k) out << ", "; out << json_num(sc.r0_ray[k], 5); }
            out << "], \"ray_cross_cnt\": [";
            for (size_t k = 0; k < sc.ray_cross_cnt.size(); ++k) { if (k) out << ", "; out << sc.ray_cross_cnt[k]; }
            out << "]}" << (s + 1 < sign_snaps.size() ? "," : "") << "\n";
        }
        out << "  ]";
    }
    if (cfg.dump_static) {
        out << ",\n  \"static_profile\": {\n    \"r\": [";
        int step = std::max(1, static_cast<int>(s1d.r.size()) / 200);
        for (size_t k = 0; k < s1d.r.size(); k += step) {
            if (k) out << ", ";
            out << json_num(s1d.r[k], 6);
        }
        out << "],\n    \"a\": [";
        for (size_t k = 0; k < s1d.r.size(); k += step) {
            if (k) out << ", ";
            out << json_num(s1d.a[k], 8);
        }
        out << "]\n  }";
    }
    out << "\n}\n";

    if (!cfg.out_path.empty()) {
        std::ofstream ofs(cfg.out_path);
        ofs << out.str();
        ofs.close();
    } else {
        std::cout << out.str();
    }
    return 0;
}
