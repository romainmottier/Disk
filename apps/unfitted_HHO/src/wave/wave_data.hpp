/*
 * Unfitted HHO methods for the elasto-acoustic wave equations: materials,
 * options and manufactured solutions.
 *
 * Conventions (as in the fitted HHO methods of the wave_propagation app):
 *  - solid: velocity v = d_t u, stress sigma = C eps(u),
 *        rho_s d_t v - div sigma = f,   C^-1 d_t sigma - eps(v) = 0;
 *  - fluid: velocity potential phi, p = d_t phi (minus the pressure),
 *    q = grad phi / rho_f (velocity),
 *        rho_f d_t q - grad p = 0,      kappa^-1 d_t p - div q = g;
 *  - interface Gamma, n_s the unit normal pointing out of the solid:
 *        sigma n_s - p n_s = g_sigma,   (v - q).n_s = g_v,
 *    the data being zero for the physical coupling (manufactured solutions
 *    use nonzero data).
 * Second-order formulation: unknowns u and phi, with the same coupling.
 */

#pragma once

#include <array>
#include <cmath>
#include <string>

#include <Eigen/Dense>

#include "diskpp/mesh/point.hpp"
#include "diskpp/mesh/cut_types.hpp"

namespace uwave {

enum class medium { fluid, solid };

template<typename T>
struct materials {
    T rho_f = 1.0, c_f = 1.0;                         // fluid density and sound speed
    T rho_s = 1.0, cp = std::sqrt(3.0), cs = 1.0;     // solid density, P and S wave speeds

    T kappa()  const { return rho_f * c_f * c_f; }
    T mu()     const { return rho_s * cs * cs; }
    T lambda() const { return rho_s * cp * cp - 2.0 * mu(); }
    T c_max()  const { return std::max(c_f, cp); }
};

/* Options of the wave solver (the geometry is described by the options of
 * the elliptic app, see preprocessor.hpp) */
struct wave_options {
    size_t      formulation = 1;    // 1: first order (velocity-stress / velocity-pressure), 2: second order (u, phi)
    size_t      method = 0;         // 0: cell agglomeration, 1: polynomial extension, 2: none (subcells)
    bool        solid_negative = true; // solid on the negative side of the level set
    double      tf = 0.5;           // final time
    double      cfl = 0.1;          // dt = cfl h / c_max (h: diameter of the background cells)
    size_t      steps = 0;          // number of time steps (overrides cfl if > 0)
    std::string scheme = "erk4";    // erk1..erk4, leapfrog (second order)
    std::string faces = "direct";   // second order: direct (factorization) or splitting (fixed point)
    double      fp_tol = 1e-14;     // splitting: relative increment
    size_t      fp_max = 5000;
    double      eta_f = 0.8;        // first order: weight of the fluid stabilization (eta_f / (rho_f c_f))
    double      eta_s = 1.5;        // first order: weight of the solid stabilization (eta_s rho_s c_s)
    bool        stab_h = false;     // first order: weight scaled by 1/h
    double      gamma = 1.0;        // second order: weight of the stabilization (gamma/h, x 2mu or 1/rho_f)
    double      gamma_factor = 0.0; // second order: gamma = factor * gamma* (0: gamma fixed)
    double      split_dep = 0.0;    // second order, splitting with the polynomial extension: the block of D
                                    //   of the faces of the ill-cut subcells is split_dep times the block of
                                    //   KFF, gamma* excluding these faces (0: splitting of Steins et al.)
    bool        gamma_local = false;// gamma* per element instead of global
    double      eta_N = -1.0;       // polynomial extension, s^N: x >= 0 fixed; x < 0: |x| (first order),
                                    //   |x| 20 (k+1)^2 (second order)
    double      eta_M = 1000.0;     // polynomial extension: weight of the mass stabilization (governs the time step)
    size_t      test = 0;           // 0: manufactured solution (convergence), 1: application (Ricker source)
    std::array<double, 3> src = {0.5, 0.1, 0.5}; // application: center of the source (fluid)
    double      f0 = 12.0;          // application: central frequency of the Ricker wavelet
    double      t0 = -1.0;          // application: delay (< 0: 1.2 / f0)
    double      src_width = 0.01;   // application: width of the Gaussian of the source
    std::string snapshots = "";     // application: times of the snapshots, comma separated
    size_t      grid = 800;         // application: snapshot grid (grid x grid points)
    size_t      energy_every = 10;  // application: energy written every n steps
    bool        init_gauss = false; // application: no source, initial pressure exp(-pi^2 |x - src|^2 / lambda^2),
                                    //   lambda = c_f / f0 (point source of Gar6more2D, signature d/dt of a Gaussian)
    std::string sensors = "";       // application: points x,y[,z];x,y[,z];... (primal fields every step, sensors.txt)
    bool        matrix_free = true; // local blocks of the regular elements kept once per class, products by blocks
    bool        dump = false;       // write the description of the elements (2D, elements_l<level>.txt)
    bool        time_poly = true;   // manufactured solution polynomial (true) or sinusoidal in time
    bool        time_zero = true;   // manufactured solution vanishing with its time derivative at t = 0
    bool        sin_zero = false;   // sinusoidal in time, the fields (not their time derivatives) vanishing at t = 0
    std::string init = "l2";        // second order: initial data by the L2 (local) or Ritz (global) projection
    materials<double> mat;
    size_t      cfl_study = 0;      // 1: estimate the spectral radius of the evolution operator
    bool        energy = false;     // print the energy history
};

/***************************************************************************/
/*                       MANUFACTURED SOLUTIONS                            */
/***************************************************************************/

/* S(x) = prod_d sin(m_d pi x_d), its gradient and Hessian */
template<typename T, size_t DIM>
struct sine_product {
    std::array<T, DIM> m;

    T value(const disk::point<T,DIM>& x) const {
        T v = 1;
        for (size_t d = 0; d < DIM; d++)
            v *= std::sin(m[d]*M_PI*x[d]);
        return v;
    }

    Eigen::Matrix<T,DIM,1> gradient(const disk::point<T,DIM>& x) const {
        Eigen::Matrix<T,DIM,1> g;
        for (size_t i = 0; i < DIM; i++) {
            T v = m[i]*M_PI*std::cos(m[i]*M_PI*x[i]);
            for (size_t d = 0; d < DIM; d++)
                if (d != i)
                    v *= std::sin(m[d]*M_PI*x[d]);
            g(i) = v;
        }
        return g;
    }

    Eigen::Matrix<T,DIM,DIM> hessian(const disk::point<T,DIM>& x) const {
        Eigen::Matrix<T,DIM,DIM> H;
        for (size_t i = 0; i < DIM; i++)
            for (size_t j = 0; j < DIM; j++) {
                T v = 1;
                for (size_t d = 0; d < DIM; d++) {
                    T a = m[d]*M_PI*x[d];
                    if (d == i && d == j)
                        v *= -m[d]*m[d]*M_PI*M_PI*std::sin(a);
                    else if (d == i || d == j)
                        v *= m[d]*M_PI*std::cos(a);
                    else
                        v *= std::sin(a);
                }
                H(i,j) = v;
            }
        return H;
    }
};

/* Manufactured solution: phi = S_phi(x) a(t), u_e = S_e(x) b(t), with
 * a(t) = 1 + t + t^2, b(t) = 1 - t + t^2 (or sinusoidal, see below). Both fields vanish on the
 * boundary of the unit square (cube) and do not satisfy the transmission
 * conditions: the jumps g_sigma, g_v are data of the problem. */
template<typename T, size_t DIM>
struct manufactured_solution {
    using point_type = disk::point<T,DIM>;
    using vec = Eigen::Matrix<T,DIM,1>;
    using mat = Eigen::Matrix<T,DIM,DIM>;

    materials<T>                    mt;
    sine_product<T,DIM>             Sphi;
    std::array<sine_product<T,DIM>, DIM> Su;

    explicit manufactured_solution(const materials<T>& m) : mt(m) {
        if constexpr (DIM == 2) {
            Sphi.m = {1, 2};
            Su[0].m = {1, 1};
            Su[1].m = {2, 1};
        } else {
            Sphi.m = {1, 2, 1};
            Su[0].m = {1, 1, 1};
            Su[1].m = {2, 1, 1};
            Su[2].m = {1, 1, 2};
        }
    }

    /* time dependence: polynomial of degree 2 (default; the time schemes
     * then add almost no error and the errors are those of the space
     * discretization), or sinusoidal of pulsation omega = pi, below the
     * lowest eigenfrequency of the unit square / cube (sqrt(2) pi, sqrt(3) pi
     * for c = 1: with omega = sqrt(2) pi, the source resonates with the mode
     * (1,1) and the errors stagnate on fine meshes), with phases so that no
     * field nor time derivative vanishes at t = 0 or at the usual final times */
    bool polynomial = true;
    T omega = M_PI, tha = 0.3, thb = 0.7;
    /* zero_start: a(t) = t^2 + t^3, b(t) = t^2 - t^3/2: the fields and
     * their first time derivatives vanish at t = 0, so that the initial data
     * are zero (any projection is exact) and the source starts smoothly,
     * which does not excite the high-frequency modes of the conservative
     * schemes */
    bool zero_start = false;
    T a_(T t)   const { return zero_start ? t*t + t*t*t : polynomial ? 1 + t + t*t : std::cos(omega*t + tha); }
    T da_(T t)  const { return zero_start ? 2*t + 3*t*t : polynomial ? 1 + 2*t     : -omega*std::sin(omega*t + tha); }
    T dda_(T t) const { return zero_start ? 2 + 6*t     : polynomial ? T(2)        : -omega*omega*std::cos(omega*t + tha); }
    T b_(T t)   const { return zero_start ? t*t - 0.5*t*t*t : polynomial ? 1 - t + t*t : std::sin(omega*t + thb); }
    T db_(T t)  const { return zero_start ? 2*t - 1.5*t*t    : polynomial ? -1 + 2*t    : omega*std::cos(omega*t + thb); }
    T ddb_(T t) const { return zero_start ? 2 - 3*t          : polynomial ? T(2)        : -omega*omega*std::sin(omega*t + thb); }

    /* The loads are linear in (a, a', a'', b, b', b''): with unit = i >= 0,
     * these coefficients are the i-th unit vector, which gives the spatial
     * loads F_i such that F(t) = sum_i c_i(t) F_i (see time_coefficients) */
    int unit = -1;
    T a(T t)   const { return unit < 0 ? a_(t)   : T(unit == 0); }
    T da(T t)  const { return unit < 0 ? da_(t)  : T(unit == 1); }
    T dda(T t) const { return unit < 0 ? dda_(t) : T(unit == 2); }
    T b(T t)   const { return unit < 0 ? b_(t)   : T(unit == 3); }
    T db(T t)  const { return unit < 0 ? db_(t)  : T(unit == 4); }
    T ddb(T t) const { return unit < 0 ? ddb_(t) : T(unit == 5); }
    std::array<T, 6> time_coefficients(T t) const {
        return {a_(t), da_(t), dda_(t), b_(t), db_(t), ddb_(t)};
    }

    /* fluid */
    T   phi(const point_type& x, T t)    const { return Sphi.value(x) * a(t); }
    T   dphi(const point_type& x, T t)   const { return Sphi.value(x) * da(t); }   // p
    T   ddphi(const point_type& x, T t)  const { return Sphi.value(x) * dda(t); }
    vec q(const point_type& x, T t)      const { return Sphi.gradient(x) * a(t) / mt.rho_f; }
    vec dq(const point_type& x, T t)     const { return Sphi.gradient(x) * da(t) / mt.rho_f; }
    T   p(const point_type& x, T t)      const { return dphi(x, t); }
    /* g = kappa^-1 d_tt phi - div(grad phi / rho_f) */
    T   g(const point_type& x, T t) const {
        return Sphi.value(x) * dda(t) / mt.kappa() - Sphi.hessian(x).trace() * a(t) / mt.rho_f;
    }

    /* solid */
    vec u_space(const point_type& x) const {
        vec r;
        for (size_t e = 0; e < DIM; e++)
            r(e) = Su[e].value(x);
        return r;
    }
    mat grad_u_space(const point_type& x) const {
        mat G;
        for (size_t e = 0; e < DIM; e++)
            G.row(e) = Su[e].gradient(x).transpose();
        return G;
    }
    vec u(const point_type& x, T t)   const { return u_space(x) * b(t); }
    vec v(const point_type& x, T t)   const { return u_space(x) * db(t); }   // d_t u
    vec dv(const point_type& x, T t)  const { return u_space(x) * ddb(t); }
    mat sigma_space(const point_type& x) const {
        mat G = grad_u_space(x);
        mat eps = 0.5*(G + G.transpose());
        return 2.0*mt.mu()*eps + mt.lambda()*eps.trace()*mat::Identity();
    }
    mat sigma(const point_type& x, T t) const { return sigma_space(x) * b(t); }
    mat dsigma(const point_type& x, T t) const { return sigma_space(x) * db(t); }
    /* f = rho_s d_tt u - div sigma, div sigma = mu lap u + (lambda + mu) grad div u */
    vec f(const point_type& x, T t) const {
        vec lap, graddiv = vec::Zero();
        for (size_t e = 0; e < DIM; e++) {
            mat H = Su[e].hessian(x);
            lap(e) = H.trace();
            graddiv += H.col(e);    // d_i (d_e u_e) = H_e(i, e)
        }
        vec divs = mt.mu()*lap + (mt.lambda() + mt.mu())*graddiv;
        return mt.rho_s * u_space(x) * ddb(t) - divs * b(t);
    }

    /* jumps on Gamma (n_s: normal pointing out of the solid) */
    vec g_sigma(const point_type& x, const vec& ns, T t) const {
        return sigma(x, t)*ns - p(x, t)*ns;
    }
    T g_v(const point_type& x, const vec& ns, T t) const {
        return (v(x, t) - q(x, t)).dot(ns);
    }
};

} // namespace uwave
