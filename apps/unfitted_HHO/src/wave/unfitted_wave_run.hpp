/*
 * Unfitted HHO methods for the elasto-acoustic wave equations: convergence
 * test with a manufactured solution, on a mesh of any type of diskpp.
 */

#pragma once

#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

#include "diskpp/mesh/mesh.hpp"
#include "diskpp/mesh/cut_mesh.hpp"
#include "diskpp/methods/hho"

#include "../common/preprocessor.hpp"
#include "wave_data.hpp"
#include "wave_elements.hpp"
#include "wave_system.hpp"
#include "wave_schemes.hpp"

namespace uwave {

class stopwatch {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
public:
    void tic() { t0 = std::chrono::steady_clock::now(); }
    double toc() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
};

/* Spectral radius of the operator x -> A(x) by the power method:
 * |A^n x|^(1/n), n iterations */
template<typename T, typename Op>
T spectral_radius(const Op& A, size_t n_unknowns, size_t iterations = 400, dvec<T>* mode = nullptr)
{
    dvec<T> x = dvec<T>::Random(n_unknowns);
    x /= x.norm();
    T logsum = 0, last = 0;
    for (size_t i = 0; i < iterations; i++) {
        dvec<T> y = A(x);
        T r = y.norm();
        if (r == T(0))
            return 0;
        if (i >= iterations/2)
            logsum += std::log(r);
        last = r;
        x = y / r;
    }
    (void)last;
    if (mode)
        *mode = x;
    return std::exp(logsum / (iterations - iterations/2));
}

/* Elements on which the dominant mode x (cell unknowns) concentrates: share of
 * |x|^2 per element, with the geometry of the element (CFL debugging) */
template<typename Sys, typename Msh>
void
print_mode_localization(const Sys& sys, const Msh& msh, const dvec<typename Sys::scalar_type>& x, size_t top = 5)
{
    using T = typename Sys::scalar_type;
    std::vector<std::pair<T, size_t>> share;
    T tot = x.squaredNorm();
    for (size_t e = 0; e < sys.elems.size(); e++)
        share.push_back({x.segment(sys.cell_off[e], sys.cell_len[e]).squaredNorm() / tot, e});
    std::sort(share.begin(), share.end(), [](auto& a, auto& b) { return a.first > b.first; });
    for (size_t i = 0; i < std::min(top, share.size()); i++) {
        size_t e = share[i].second;
        const auto& E = sys.elems[e];
        T cellm = 0;
        for (auto m : E.members)
            cellm += measure(msh, msh[m]);
        std::cout << "         mode: element " << e << " share " << share[i].first
                  << (E.med == medium::fluid ? " fluid" : " solid") << " cells " << E.members.size()
                  << " cut " << E.cut_members.size() << " fraction " << E.measure / cellm
                  << (E.ill_cut ? " ill-cut" : "") << " dependents " << E.dependents.size()
                  << " partner " << E.partner << " h " << E.h << std::endl;
    }
}

/* Split of the Rayleigh quotient a(z, z) / m(z, z) of the dominant mode z = (x,
 * xF) of the second-order formulation by term and by element (CFL
 * debugging, needs the terms recorded by the assembly with UWAVE_MODE) */
template<typename Sys, typename Msh>
void
print_rayleigh_split(const Sys& sys, const Msh& msh, const dvec<typename Sys::scalar_type>& x,
                     const dvec<typename Sys::scalar_type>& xF, size_t top = 8)
{
    using T = typename Sys::scalar_type;
    const char* names[6] = {"rec", "stab", "sN", "mass", "massExt", "massSmall"};
    dvec<T> z(sys.NT + sys.NF);
    z.head(sys.NT) = x;
    z.tail(sys.NF) = xF;
    std::vector<std::array<T, 6>> per(sys.elems.size());
    for (auto& p : per)
        p.fill(0);
    std::array<T, 6> tot;
    tot.fill(0);
    for (auto& t : sys.dbg_terms) {
        dvec<T> v(t.map.size());
        for (size_t i = 0; i < t.map.size(); i++)
            v(i) = t.map[i] < 0 ? T(0) : z(t.map[i]);
        T c = v.dot(t.L * v);
        per[t.e][t.type] += c;
        tot[t.type] += c;
    }
    T en = tot[0] + tot[1] + tot[2], ms = tot[3] + tot[4] + tot[5];
    std::cout << "         rayleigh: " << en / ms << " = (rec " << tot[0] << " + stab " << tot[1] << " + sN " << tot[2]
              << ") / (mass " << tot[3] << " + massExt " << tot[4] << " + massSmall " << tot[5] << ")" << std::endl;
    std::vector<std::pair<T, size_t>> order;
    for (size_t e = 0; e < per.size(); e++)
        order.push_back({per[e][0] + per[e][1] + per[e][2], e});
    std::sort(order.begin(), order.end(), [](auto& a, auto& b) { return a.first > b.first; });
    for (size_t i = 0; i < std::min(top, order.size()); i++) {
        size_t e = order[i].second;
        const auto& E = sys.elems[e];
        T cellm = 0;
        for (auto m : E.members)
            cellm += measure(msh, msh[m]);
        auto qps = element_quadrature(msh, E, 4);
        T x0 = 1e30, x1 = -1e30, y0 = 1e30, y1 = -1e30;
        for (auto& qp : qps) {
            x0 = std::min(x0, qp.point()[0]); x1 = std::max(x1, qp.point()[0]);
            y0 = std::min(y0, qp.point()[1]); y1 = std::max(y1, qp.point()[1]);
        }
        auto bar = barycenter(msh, msh[E.members[0]]);
        std::cout << "         energy: element " << e << " share " << order[i].first / en << " (";
        for (int t = 0; t < 6; t++)
            if (per[e][t] != T(0))
                std::cout << " " << names[t] << " " << per[e][t] / (t < 3 ? en : ms);
        std::cout << " ) fraction " << E.measure / cellm << (E.ill_cut ? " ill-cut" : "") << " deps "
                  << E.dependents.size() << " mdeps " << E.mass_dependents.size() << " partner " << E.partner
                  << " bbox " << (x1 - x0) / E.h << " x " << (y1 - y0) / E.h << " cell (" << bar[0] << ", " << bar[1]
                  << ")";
        if (E.partner >= 0) {
            auto pb = barycenter(msh, msh[sys.elems[E.partner].members[0]]);
            std::cout << " partner at (" << (pb[0] - bar[0]) / E.h << ", " << (pb[1] - bar[1]) / E.h << ") h";
        }
        std::cout << std::endl;
    }
}

/* Description of the elements (2D, for the figures): "cell id x y x y ..."
 * (vertices), "interface id x y x y ..." (points of T^Gamma), "element e side
 * medium ill_cut partner members..." */
template<disk::CutMesh Mesh>
void
dump_elements(const Mesh& msh, const std::vector<wave_element<Mesh>>& elems, const std::string& filename)
{
    std::ofstream ofs(filename);
    ofs << std::setprecision(10);
    for (auto& cl : msh) {
        ofs << "cell " << offset(msh, cl);
        for (auto& p : points(msh, cl))
            ofs << " " << p[0] << " " << p[1];
        ofs << std::endl;
        if (disk::is_cut(msh, cl)) {
            ofs << "interface " << offset(msh, cl);
            for (auto& qp : disk::integrate_interface(msh, cl, 12, disk::location::IN_NEGATIVE_SIDE))
                ofs << " " << qp.point()[0] << " " << qp.point()[1];
            ofs << std::endl;
        }
    }
    for (size_t e = 0; e < elems.size(); e++) {
        const auto& E = elems[e];
        ofs << "element " << e << " " << (E.side == disk::location::IN_NEGATIVE_SIDE ? "neg" : "pos") << " "
            << (E.med == medium::solid ? "solid" : "fluid") << " " << E.ill_cut << " " << E.partner;
        for (auto m : E.members)
            ofs << " " << m;
        ofs << std::endl;
    }
}

template<typename Mesh>
void
wave_convergence(const simulation_options& geo, const wave_options& wo)
{
    using T = typename Mesh::coordinate_type;
    static const size_t DIM = Mesh::dimension;
    using pre = preprocessor<Mesh>;
    using cut_mesh_type = typename pre::cut_mesh_type;
    using point_type = typename Mesh::point_type;
    using vec = Eigen::Matrix<T, DIM, 1>;
    using matd = Eigen::Matrix<T, DIM, DIM>;

    auto level_set_function = pre::make_level_set_function(geo);
    materials<T> mt = wo.mat;
    manufactured_solution<T, DIM> sol(mt);
    sol.problem = (wo.problem == "free") ? 1 : (wo.problem == "solid2") ? 2 : 0;
    sol.polynomial = wo.time_poly;
    sol.zero_start = wo.time_zero;
    sol.cos_zero = wo.cos_zero;
    if (wo.sin_zero) {
        /* a(t) = sin(omega t), b(t) = sin(omega t): zero initial potential
         * and displacement, only the initial velocities are nonzero */
        sol.tha = -0.5*M_PI;
        sol.thb = 0;
    }

    std::cout << "    Formulation " << wo.formulation << ", method "
              << (wo.method == 0 ? "cell agglomeration" : wo.method == 1 ? "polynomial extension" : "none")
              << ", solid on the " << (wo.solid_negative ? "negative" : "positive") << " side, scheme "
              << wo.scheme << std::endl;

    std::ofstream ofs("wave_errors.txt");
    ofs << "# k level h dt steps fluid_primal fluid_dual solid_primal solid_dual (problem " << wo.problem
        << (wo.problem == "solid2" ? ": second solid in the fluid columns)" : ")") << std::endl;

    size_t k_min = std::min(geo.k_min, geo.degree);
    size_t l_min = std::min(geo.l_min, geo.l_divs);
    for (size_t k = k_min; k <= geo.degree; k++) {
        std::array<T, 5> prev = {0, 0, 0, 0, 0};
        for (size_t l = l_min; l <= geo.l_divs; l++) {
            stopwatch sw;
            wave_degrees deg;
            deg.kf = k;
            deg.kd = k;
            deg.kc = (wo.formulation == 1) ? k : k + 1;

            /* mesh, agglomeration, elements */
            auto msh = pre::msh_generation(level_set_function, l, geo, geometry_options(geo, k), wo.method == 1);
            disk::cut_agglomeration agglo;
            if (wo.method == 0)
                agglo = disk::make_cell_agglomeration(msh, false, geo.pairing != 0, geo.pairing == 2);
            auto macros = make_macro_cells(msh, agglo);
            disk::cut_basis_options<T, DIM> bopt;
            bopt.kind = disk::cut_basis_kind::orthonormal;
            bopt.cache = std::make_shared<disk::cut_basis_cache<T, DIM>>();
            bopt.cache->degree = deg.kc;
            bopt.cache->face_degree = deg.kf;
            auto elems = (wo.method == 1) ? make_wave_elements_extension(msh, wo.solid_negative, deg.kc, bopt.cache.get(), wo.cluster_h, wo.pair_ring)
                                          : make_wave_elements(msh, macros, wo.solid_negative, deg.kc, bopt.cache.get());
            set_problem_media(elems, wo.problem);
            add_mass_partners(msh, elems, wo.theta_mass, wo.method == 1 && wo.thin_cluster, wo.fat_own);
            size_t n_ill = 0;
            for (auto& E : elems)
                n_ill += E.ill_cut ? 1 : 0;

            /* h: largest diameter (convergence); the time step uses the
             * smallest one (locally refined meshes) */
            T h = 0, hmin = std::numeric_limits<T>::max();
            for (auto& cl : msh) {
                h = std::max(h, diameter(msh, cl));
                hmin = std::min(hmin, diameter(msh, cl));
            }
            size_t ncut = 0;
            for (auto& cl : msh)
                if (disk::is_cut(msh, cl))
                    ncut++;

            if ((wo.dump || std::getenv("UWAVE_DUMP")) && DIM == 2)
                dump_elements(msh, elems, "elements_l" + std::to_string(l) + ".txt");
            wave_system<cut_mesh_type> sys(msh, std::move(elems), wo, deg, bopt);
            if (wo.cfl_adapt && wo.formulation == 2) {
                /* spectral adaptation of the weights (wave_system::adapt_cfl):
                 * assembly keeping the local terms, adaptation, assembly with
                 * the adapted weights, verification of the certificate */
                auto [ra, rv] = sys.assemble_adapted();
                std::ofstream af("adapt.txt", std::ios::app);
                af << std::setprecision(10) << k << " " << l << " " << geo.radius << " " << ra.lambda_D << " " << ra.patches
                   << " " << ra.max_size << " " << ra.adapted_mass << " " << ra.adapted_stab << " " << ra.infeasible << " "
                   << ra.s_max_used << " " << ra.t_min_used << " " << rv.worst << " " << rv.infeasible << " "
                   << ra.too_large << " " << ra.merged << std::endl;
            }
            else
                sys.assemble();
            /* separable loads: F(t) = sum_i c_i(t) F_i */
            std::array<dvec<T>, 6> Fi;
            for (int i = 0; i < 6; i++) {
                auto s1 = sol;
                s1.unit = i;
                Fi[i] = sys.load(s1, 0.0);
            }
            auto load = [&](T t) -> dvec<T> {
                auto c = sol.time_coefficients(t);
                dvec<T> F = c[0]*Fi[0];
                for (int i = 1; i < 6; i++)
                    F += c[i]*Fi[i];
                return F;
            };
            double t_asm = sw.toc();

            /* CFL study: spectral radius of the evolution operator (no time
             * integration). First order: ERK4 stable for dt rho(B) <~ 2.8;
             * second order: leapfrog stable for dt^2 lambda_max(M^-1 K) < 4,
             * ERK4 for dt rho <~ 2.8, rho the spectral radius of the
             * operator (x, x') -> (x', -M^-1 (K x + C x')). */
            if (wo.cfl_study) {
                T fmin = 1;
                for (auto& E : sys.elems)
                    fmin = std::min(fmin, E.measure / measure(msh, msh[E.members[0]]));
                T cfl_a = 0, cfl_b = 0, rho = 0, lam = 0;
                if (wo.formulation == 1) {
                    first_order_operator<cut_mesh_type> op(sys);
                    dvec<T> mode;
                    rho = spectral_radius<T>([&](const dvec<T>& x) -> dvec<T> { return op.apply(x); }, sys.NT, 1000,
                                             &mode);
                    cfl_a = 2.8 / rho * mt.c_max() / h;
                    if (std::getenv("UWAVE_MODE"))
                        print_mode_localization(sys, msh, mode);
                }
                else {
                    if (wo.cfl_cert) {
                        /* certified bound by groups (cfl_study 2: the certificate only) */
                        auto ct = sys.certificate();
                        T lc = std::max(ct.lambda_D, ct.lambda_cut);
                        T cd = 2.0 / std::sqrt(ct.lambda_D) * mt.c_max() / h, cc = 2.0 / std::sqrt(lc) * mt.c_max() / h;
                        std::cout << "      CFL certificate: lambda_D " << ct.lambda_D << ", " << ct.groups
                                  << " groups of cut elements, max " << ct.lambda_cut / ct.lambda_D
                                  << " lambda_D: certified cfl " << cc << " (" << cc / cd << " cfl_D)" << std::endl;
                        for (auto& w : ct.worst) {
                            std::cout << "         group " << w.first / ct.lambda_D << " lambda_D:";
                            for (auto e : w.second) {
                                const auto& E = sys.elems[e];
                                T cm = 0;
                                for (auto c : E.members)
                                    cm += measure(msh, msh[c]);
                                std::cout << " " << e << (E.ill_cut ? "d" : "") << "(" << E.measure / cm << ")";
                            }
                            std::cout << std::endl;
                        }
                        std::ofstream cf("cert.txt", std::ios::app);
                        cf << std::setprecision(10) << k << " " << l << " " << geo.radius << " " << geo.threshold << " "
                           << sys.eta_M() << " " << sys.eta_N() << " " << fmin << " " << h << " " << ct.lambda_D << " "
                           << ct.lambda_cut << " " << ct.groups << " " << cd << " " << cc << std::endl;
                        if (wo.cfl_study == 2)
                            continue;
                    }
                    second_order_operator<cut_mesh_type> op(sys, wo.faces == "splitting");
                    dvec<T> mode;
                    lam = spectral_radius<T>([&](const dvec<T>& x) -> dvec<T> { return op.minv(op.stiffness(x)); },
                                             sys.NT, 1000, &mode);
                    if (std::getenv("UWAVE_MODE")) {
                        print_mode_localization(sys, msh, mode);
                        if constexpr (DIM == 2)
                            print_rayleigh_split(sys, msh, mode, dvec<T>(op.faces(mode)));
                    }
                    size_t NT = sys.NT;
                    rho = spectral_radius<T>([&](const dvec<T>& Y) -> dvec<T> {
                        dvec<T> R(2*NT);
                        R.head(NT) = Y.tail(NT);
                        R.tail(NT) = -op.minv(op.stiffness(Y.head(NT)) + sys.C * Y.tail(NT));
                        return R;
                    }, 2*NT, 1000);
                    cfl_a = 2.0 / std::sqrt(lam) * mt.c_max() / h;
                    cfl_b = 2.8 / rho * mt.c_max() / h;
                }
                std::cout << "      CFL: formulation " << wo.formulation << " k " << k << " l " << l << " R " << geo.radius
                          << " min fraction " << fmin << " rho " << rho << " lambda_max " << lam << " cfl "
                          << cfl_a << " " << cfl_b << std::endl;
                std::ofstream cf("cfl.txt", std::ios::app);
                cf << std::setprecision(10) << wo.formulation << " " << wo.method << " " << k << " " << l << " "
                   << geo.radius << " " << geo.threshold << " " << sys.eta_M() << " " << sys.eta_N() << " " << fmin
                   << " " << h << " " << rho << " " << lam << " " << cfl_a << " " << cfl_b << std::endl;
                continue;
            }

            /* time step */
            size_t N = wo.steps;
            if (N == 0)
                N = std::max<size_t>(1, std::ceil(wo.tf * mt.c_max() / (wo.cfl * hmin)));
            T dt = wo.tf / N;

            /* exact fields at time t */
            auto p_at   = [&](T t) { return [&, t](const point_type& x) { return sol.p(x, t); }; };
            auto phi_at = [&](T t) { return [&, t](const point_type& x) { return sol.phi(x, t); }; };
            auto v_at   = [&](T t) { return [&, t](const point_type& x) -> vec { return sol.v(x, t); }; };
            auto u_at   = [&](T t) { return [&, t](const point_type& x) -> vec { return sol.u(x, t); }; };
            auto q_at   = [&](T t) { return [&, t](const point_type& x) -> vec { return sol.q(x, t); }; };
            auto s_at   = [&](T t) { return [&, t](const point_type& x, int m) -> matd { return sol.sigma(x, t, m); }; };
            auto zero_v = [](const point_type&) -> vec { return vec::Zero(); };
            auto zero_m = [](const point_type&) -> matd { return matd::Zero(); };

            typename wave_system<cut_mesh_type>::field_errors err, errt;
            std::string extra;
            sw.tic();
            if (wo.formulation == 1) {
                first_order_operator<cut_mesh_type> op(sys);
                auto f = [&](T t, const dvec<T>& y) -> dvec<T> { return op.apply(y) + op.minv(load(t)); };
                dvec<T> y = sys.project(p_at(0), v_at(0), q_at(0), s_at(0));
                erk_tableau<T> tab(wo.scheme == "leapfrog" ? 4 : std::stoi(wo.scheme.substr(3)));
                T E0 = 0.5 * y.dot(sys.apply_M(y));
                erk_workspace<T> ws;
                for (size_t n = 0; n < N; n++)
                    erk_step(tab, f, n*dt, dt, y, ws);
                err = sys.errors(y, p_at(wo.tf), v_at(wo.tf), q_at(wo.tf), s_at(wo.tf));
                if (wo.energy)
                    extra = " energy " + std::to_string(E0) + " -> " + std::to_string(0.5 * y.dot(sys.apply_M(y)));
            }
            else {
                size_t NT = sys.NT;
                /* Ritz projection with a mass shift of the exact solution at
                 * time t: (K + M) x = F(t) - M Pi x''(t) - C Pi x'(t) + M Pi x(t)
                 * (K: full stiffness with the faces). The L2 projection would
                 * excite the high-frequency modes, which the conservative
                 * schemes do not damp. */
                /* (K + M) solved by elimination of the cell unknowns, block
                 * diagonal (one block per cluster), then a factorization on
                 * the faces */
                /* initial data first, the factorization of the Ritz projection
                 * being released before that of the faces (peak memory) */
                dvec<T> ritz0, ritz1;
                if (wo.init == "l2") {
                    /* L2 projections (local) */
                    ritz0 = sys.project(phi_at(0), u_at(0), zero_v, zero_m);
                    if (wo.scheme == "leapfrog")
                        ritz1 = sys.project(phi_at(dt), u_at(dt), zero_v, zero_m);
                }
                else {
                    typename wave_system<cut_mesh_type>::ritz_solver ritz_solver(sys, wo.faces == "cg" || wo.faces == "pcg");
                    auto ritz = [&](T t) -> dvec<T> {
                        auto ftt = [&](const point_type& x) { return sol.ddphi(x, t); };
                        auto utt = [&](const point_type& x) -> vec { return sol.dv(x, t); };
                        dvec<T> b = load(t) - sys.apply_M(sys.project(ftt, utt, zero_v, zero_m))
                                  - sys.C * sys.project(p_at(t), v_at(t), zero_v, zero_m)
                                  + sys.apply_M(sys.project(phi_at(t), u_at(t), zero_v, zero_m));
                        return ritz_solver.solve(b);
                    };
                    ritz0 = ritz(0);
                    if (wo.scheme == "leapfrog")
                        ritz1 = ritz(dt);
                }
                second_order_operator<cut_mesh_type> op(sys, wo.faces == "splitting");
                if (wo.scheme == "leapfrog") {
                    typename wave_system<cut_mesh_type>::leapfrog_inverse Ainv(sys, dt);
                    dvec<T> x0 = ritz0;
                    dvec<T> x1 = ritz1;
                    dvec<T> x2;
                    for (size_t n = 1; n <= N; n++) {
                        dvec<T> rhs = sys.apply_M(2.0*x1 - x0) + (0.5*dt) * (sys.C * x0)
                                    + dt*dt * (load(n*dt) - op.stiffness(x1));
                        x2 = Ainv.apply(rhs);
                        x0 = x1;
                        x1 = x2;
                    }
                    /* x0 = x^N, x1 = x^{N+1}; velocity at t_N centered with x^{N-1} unknown: use
                     * (x^{N+1} - x^N)/dt at t_N + dt/2 is first order; one more history value: */
                    dvec<T> w = (x1 - x0) / dt;
                    err  = sys.errors(x0, phi_at(wo.tf), u_at(wo.tf), zero_v, zero_m);
                    errt = sys.errors(w, p_at(wo.tf + 0.5*dt), v_at(wo.tf + 0.5*dt), zero_v, zero_m);
                }
                else {
                    erk_tableau<T> tab(std::stoi(wo.scheme.substr(3)));
                    auto f = [&](T t, const dvec<T>& Y) -> dvec<T> {
                        dvec<T> R(2*NT);
                        R.head(NT) = Y.tail(NT);
                        R.tail(NT) = op.minv(load(t) - op.stiffness(Y.head(NT)) - sys.C * Y.tail(NT));
                        return R;
                    };
                    dvec<T> Y(2*NT);
                    Y.head(NT) = ritz0;
                    Y.tail(NT) = sys.project(p_at(0), v_at(0), zero_v, zero_m);
                    erk_workspace<T> ws;
                    for (size_t n = 0; n < N; n++)
                        erk_step(tab, f, n*dt, dt, Y, ws);
                    err  = sys.errors(Y.head(NT), phi_at(wo.tf), u_at(wo.tf), zero_v, zero_m);
                    errt = sys.errors(dvec<T>(Y.tail(NT)), p_at(wo.tf), v_at(wo.tf), zero_v, zero_m);
                }
                err.fluid_dual = errt.fluid_primal;   // time derivatives
                err.solid_dual = errt.solid_primal;
                if (op.fp_calls > 0)
                    extra = " face iterations: " + std::to_string(double(op.fp_iterations)/op.fp_calls)
                          + " its on average, max " + std::to_string(op.fp_max_iter);
            }
            double t_run = sw.toc();

            std::array<T, 5> cur = {h, err.fluid_primal, err.fluid_dual, err.solid_primal, err.solid_dual};
            std::cout << bold << "   k = " << k << ", l = " << l << reset << ": " << msh.cells_size() << " cells ("
                      << ncut << " cut), "  << sys.elems.size() << " elements (" << n_ill << " ill-cut), " << sys.NT << " cell + " << sys.NF
                      << " face unknowns, dt = " << dt << " (" << N << " steps), assembly " << t_asm
                      << " s, time loop " << t_run << " s" << extra << std::endl;
            std::cout << std::scientific << std::setprecision(3)
                      << (wo.problem == "solid2" ? "      solid2 " : "      fluid ")
                      << (wo.problem == "solid2" ? (wo.formulation == 1 ? "v " : "u ") : (wo.formulation == 1 ? "p " : "phi "))
                      << cur[1]
                      << (wo.problem == "solid2" ? (wo.formulation == 1 ? "  sigma " : "  u_t ")
                                                 : (wo.formulation == 1 ? "  q " : "  phi_t ")) << cur[2]
                      << "   solid " << (wo.formulation == 1 ? "v " : "u ") << cur[3]
                      << (wo.formulation == 1 ? "  sigma " : "  u_t ") << cur[4] << std::defaultfloat << std::endl;
            if (prev[0] > 0) {
                std::cout << std::fixed << std::setprecision(2) << "      orders:";
                for (size_t i = 1; i < 5; i++)
                    std::cout << " " << std::log(prev[i]/cur[i]) / std::log(prev[0]/cur[0]);
                std::cout << std::defaultfloat << std::setprecision(6) << std::endl;
            }
            ofs << k << " " << l << " " << std::setprecision(10) << h << " " << dt << " " << N;
            for (size_t i = 1; i < 5; i++)
                ofs << " " << cur[i];
            ofs << std::endl;
            prev = cur;
        }
    }
}

template<typename Mesh>
void wave_application(const simulation_options& geo, const wave_options& wo);

} // namespace uwave

void run_wave_quadrangles(const simulation_options& geo, const uwave::wave_options& wo);
void run_wave_triangles(const simulation_options& geo, const uwave::wave_options& wo);
void run_wave_polygons(const simulation_options& geo, const uwave::wave_options& wo);
void run_wave_hexahedra(const simulation_options& geo, const uwave::wave_options& wo);
void run_wave_tetrahedra(const simulation_options& geo, const uwave::wave_options& wo);
void run_wave_polyhedra(const simulation_options& geo, const uwave::wave_options& wo);

/* the meshes of type Mesh, or their local refinements if the interface does
 * not cut once some of their cells */
template<typename Mesh>
void
run_wave_mesh(const simulation_options& geo, const uwave::wave_options& wo)
{
    if (!geo.refined_mesh && geo.refinement > 0 && preprocessor<Mesh>::needs_refinement(geo)) {
        std::cout << "        The interface does not cut once some cells: local refinement of these cells" << std::endl;
        auto g = geo;
        g.refined_mesh = true;
        if constexpr (Mesh::dimension == 2)
            run_wave_polygons(g, wo);
        else
            run_wave_polyhedra(g, wo);
        return;
    }
    if (wo.test == 1)
        uwave::wave_application<Mesh>(geo, wo);
    else
        uwave::wave_convergence<Mesh>(geo, wo);
}
