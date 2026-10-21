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
T spectral_radius(const Op& A, size_t n_unknowns, size_t iterations = 400)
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
    return std::exp(logsum / (iterations - iterations/2));
}

/* Groups of cell unknowns coupled by M + dt/2 C: elements connected through
 * the interface pieces of their cut cells */
template<disk::CutMesh Mesh>
std::vector<std::vector<size_t>>
coupled_groups(const wave_system<Mesh>& sys)
{
    std::vector<size_t> parent(sys.elems.size());
    std::iota(parent.begin(), parent.end(), 0);
    std::function<size_t(size_t)> find = [&](size_t c) { return parent[c] == c ? c : parent[c] = find(parent[c]); };
    for (auto& iq : sys.iquad)
        parent[find(iq.es)] = find(iq.ef);
    for (size_t e = 0; e < sys.elems.size(); e++)
        if (sys.elems[e].partner >= 0)
            parent[find(e)] = find(sys.elems[e].partner);
    std::map<size_t, std::vector<size_t>> comp;
    for (size_t e = 0; e < sys.elems.size(); e++)
        for (size_t i = 0; i < sys.cell_len[e]; i++)
            comp[find(e)].push_back(sys.cell_off[e] + i);
    std::vector<std::vector<size_t>> ret;
    for (auto& c : comp)
        ret.push_back(std::move(c.second));
    return ret;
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
    materials<T> mt;
    mt.rho_f = wo.mat.rho_f; mt.c_f = wo.mat.c_f; mt.rho_s = wo.mat.rho_s; mt.cp = wo.mat.cp; mt.cs = wo.mat.cs;
    manufactured_solution<T, DIM> sol(mt);
    sol.polynomial = wo.time_poly;

    std::cout << "    Formulation " << wo.formulation << ", method "
              << (wo.method == 0 ? "cell agglomeration" : wo.method == 1 ? "polynomial extension" : "none")
              << ", solid on the " << (wo.solid_negative ? "negative" : "positive") << " side, scheme "
              << wo.scheme << std::endl;

    std::ofstream ofs("wave_errors.txt");
    ofs << "# k level h dt steps fluid_primal fluid_dual solid_primal solid_dual" << std::endl;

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
                agglo = disk::make_cell_agglomeration(msh, false, geo.pairing != 0);
            auto macros = make_macro_cells(msh, agglo);
            disk::cut_basis_options<T, DIM> bopt;
            bopt.kind = disk::cut_basis_kind::orthonormal;
            bopt.cache = std::make_shared<disk::cut_basis_cache<T, DIM>>();
            bopt.cache->degree = deg.kc;
            bopt.cache->face_degree = deg.kf;
            auto elems = (wo.method == 1) ? make_wave_elements_extension(msh, wo.solid_negative, deg.kc, bopt.cache.get())
                                          : make_wave_elements(msh, macros, wo.solid_negative, deg.kc, bopt.cache.get());
            size_t n_ill = 0;
            for (auto& E : elems)
                n_ill += E.ill_cut ? 1 : 0;

            T h = 0;
            for (auto& cl : msh)
                h = std::max(h, diameter(msh, cl));
            size_t ncut = 0;
            for (auto& cl : msh)
                if (disk::is_cut(msh, cl))
                    ncut++;

            if ((wo.dump || std::getenv("UWAVE_DUMP")) && DIM == 2)
                dump_elements(msh, elems, "elements_l" + std::to_string(l) + ".txt");
            wave_system<cut_mesh_type> sys(msh, std::move(elems), wo, deg, bopt);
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
                    rho = spectral_radius<T>([&](const dvec<T>& x) -> dvec<T> { return op.apply(x); }, sys.NT, 1000);
                    cfl_a = 2.8 / rho * mt.c_max() / h;
                }
                else {
                    second_order_operator<cut_mesh_type> op(sys, wo.faces == "splitting");
                    lam = spectral_radius<T>([&](const dvec<T>& x) -> dvec<T> { return op.Minv * op.stiffness(x); },
                                             sys.NT, 1000);
                    size_t NT = sys.NT;
                    rho = spectral_radius<T>([&](const dvec<T>& Y) -> dvec<T> {
                        dvec<T> R(2*NT);
                        R.head(NT) = Y.tail(NT);
                        R.tail(NT) = -(op.Minv * (op.stiffness(Y.head(NT)) + sys.C * Y.tail(NT)));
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
                   << geo.radius << " " << geo.threshold << " " << wo.eta_M << " " << sys.eta_N() << " " << fmin
                   << " " << h << " " << rho << " " << lam << " " << cfl_a << " " << cfl_b << std::endl;
                continue;
            }

            /* time step */
            size_t N = wo.steps;
            if (N == 0)
                N = std::max<size_t>(1, std::ceil(wo.tf * mt.c_max() / (wo.cfl * h)));
            T dt = wo.tf / N;

            /* exact fields at time t */
            auto p_at   = [&](T t) { return [&, t](const point_type& x) { return sol.p(x, t); }; };
            auto phi_at = [&](T t) { return [&, t](const point_type& x) { return sol.phi(x, t); }; };
            auto v_at   = [&](T t) { return [&, t](const point_type& x) -> vec { return sol.v(x, t); }; };
            auto u_at   = [&](T t) { return [&, t](const point_type& x) -> vec { return sol.u(x, t); }; };
            auto q_at   = [&](T t) { return [&, t](const point_type& x) -> vec { return sol.q(x, t); }; };
            auto s_at   = [&](T t) { return [&, t](const point_type& x) -> matd { return sol.sigma(x, t); }; };
            auto zero_v = [](const point_type&) -> vec { return vec::Zero(); };
            auto zero_m = [](const point_type&) -> matd { return matd::Zero(); };

            typename wave_system<cut_mesh_type>::field_errors err, errt;
            std::string extra;
            sw.tic();
            if (wo.formulation == 1) {
                first_order_operator<cut_mesh_type> op(sys);
                auto f = [&](T t, const dvec<T>& y) -> dvec<T> { return op.apply(y) + op.Minv*load(t); };
                dvec<T> y = sys.project(p_at(0), v_at(0), q_at(0), s_at(0));
                erk_tableau<T> tab(wo.scheme == "leapfrog" ? 4 : std::stoi(wo.scheme.substr(3)));
                T E0 = 0.5 * y.dot(sys.M * y);
                for (size_t n = 0; n < N; n++)
                    erk_step(tab, f, n*dt, dt, y);
                err = sys.errors(y, p_at(wo.tf), v_at(wo.tf), q_at(wo.tf), s_at(wo.tf));
                if (wo.energy)
                    extra = " energy " + std::to_string(E0) + " -> " + std::to_string(0.5 * y.dot(sys.M * y));
            }
            else {
                second_order_operator<cut_mesh_type> op(sys, wo.faces == "splitting");
                size_t NT = sys.NT;
                /* Ritz projection with a mass shift of the exact solution at
                 * time t: (K + M) x = F(t) - M Pi x''(t) - C Pi x'(t) + M Pi x(t)
                 * (K: full stiffness with the faces). The L2 projection would
                 * excite the high-frequency modes, which the conservative
                 * schemes do not damp. */
                /* (K + M) solved by elimination of the cell unknowns, block
                 * diagonal (one block per cluster), then a factorization on
                 * the faces */
                sparse<T> Att = sys.KTT + sys.M;
                sparse<T> Ainv_tt = group_inverse(Att, sys.mass_groups);
                sparse<T> AiKtf = Ainv_tt * sys.KTF;
                sparse<T> Sf = sys.KFF - sys.KFT * AiKtf;
                /* direct solver, or conjugate gradient when the faces are not
                 * factorized (3D) */
                bool ritz_cg = (wo.faces != "direct" && wo.faces != "ldlt");
#ifdef HAVE_INTEL_MKL
                Eigen::PardisoLLT<sparse<T>> ritz_solver;
#else
                Eigen::SimplicialLDLT<sparse<T>> ritz_solver;
#endif
                Eigen::ConjugateGradient<sparse<T>, Eigen::Lower|Eigen::Upper> ritz_cg_solver;
                if (ritz_cg) {
                    ritz_cg_solver.setTolerance(1e-13);
                    ritz_cg_solver.setMaxIterations(50000);
                    ritz_cg_solver.compute(Sf);
                }
                else {
                    ritz_solver.compute(Sf);
                    if (ritz_solver.info() != Eigen::Success)
                        throw std::runtime_error("factorization of the condensed K + M failed");
                }
                auto ritz = [&](T t) -> dvec<T> {
                    auto ftt = [&](const point_type& x) { return sol.ddphi(x, t); };
                    auto utt = [&](const point_type& x) -> vec { return sol.dv(x, t); };
                    dvec<T> b = load(t) - sys.M * sys.project(ftt, utt, zero_v, zero_m)
                              - sys.C * sys.project(p_at(t), v_at(t), zero_v, zero_m)
                              + sys.M * sys.project(phi_at(t), u_at(t), zero_v, zero_m);
                    dvec<T> Aib = Ainv_tt * b;
                    dvec<T> rf = -(sys.KFT * Aib);
                    dvec<T> xf = ritz_cg ? dvec<T>(ritz_cg_solver.solve(rf)) : dvec<T>(ritz_solver.solve(rf));
                    return Aib - AiKtf * xf;
                };
                if (wo.scheme == "leapfrog") {
                    sparse<T> A = sys.M + (0.5*dt) * sys.C;
                    sparse<T> Ainv = group_inverse(A, coupled_groups(sys));
                    dvec<T> x0 = ritz(0);
                    dvec<T> x1 = ritz(dt);
                    dvec<T> x2;
                    for (size_t n = 1; n <= N; n++) {
                        dvec<T> rhs = sys.M * (2.0*x1 - x0) + (0.5*dt) * (sys.C * x0)
                                    + dt*dt * (load(n*dt) - op.stiffness(x1));
                        x2 = Ainv * rhs;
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
                        R.tail(NT) = op.Minv * (load(t) - op.stiffness(Y.head(NT)) - sys.C * Y.tail(NT));
                        return R;
                    };
                    dvec<T> Y(2*NT);
                    Y.head(NT) = ritz(0);
                    Y.tail(NT) = sys.project(p_at(0), v_at(0), zero_v, zero_m);
                    for (size_t n = 0; n < N; n++)
                        erk_step(tab, f, n*dt, dt, Y);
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
                      << "      fluid " << (wo.formulation == 1 ? "p " : "phi ") << cur[1]
                      << (wo.formulation == 1 ? "  q " : "  phi_t ") << cur[2]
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
