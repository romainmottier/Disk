/*
 * Application of the unfitted HHO method for the elasto-acoustic wave
 * equations: a Ricker point source in the fluid, zero initial data (or,
 * with init_gauss, no source and an initial Gaussian pressure, or, for the
 * problems without fluid, an initial velocity grad of a Gaussian), snapshots of
 * the pressure and of the solid velocity sampled on a uniform grid
 * (Cartesian meshes; a plane z = const in 3D), time series at sensors, and
 * history of the discrete energy.
 *
 * Snapshot files snapshot_<i>.bin: int32 nx, ny, float64 time, then float32
 * arrays (row-major, y slowest) mask (0 fluid, 1 solid, -1 not sampled),
 * pressure (fluid), velocity components (solid).
 *
 * Sensors file sensors.txt: one line per time step, t then, for each
 * sensor, the primal field (p = d_t phi in the fluid, the d components of
 * the velocity in the solid) of the cell unknowns of the element containing
 * it (located by the bounding boxes of the mesh cells: Cartesian meshes).
 */

#pragma once

#include <cstdint>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "unfitted_wave_run.hpp"

namespace uwave {

/* Ricker wavelet of central frequency f0, delayed by t0 */
template<typename T>
T ricker(T t, T f0, T t0) {
    T a = M_PI*M_PI*f0*f0*(t - t0)*(t - t0);
    return (1.0 - 2.0*a) * std::exp(-a);
}

/* Values of the cell unknowns x on a uniform grid of [0,1]^2 (or of the
 * plane z = zplane of [0,1]^3): fluid primal scalar and solid primal vector */
template<disk::CutMesh Mesh>
void
write_snapshot(const wave_system<Mesh>& sys, const dvec<typename Mesh::coordinate_type>& x, size_t n,
               typename Mesh::coordinate_type zplane, typename Mesh::coordinate_type time,
               bool pressure_sign_flip, const std::string& filename)
{
    using T = typename Mesh::coordinate_type;
    static const size_t DIM = Mesh::dimension;
    const auto& msh = sys.msh;
    std::vector<float> mask(n*n, -1.0f), pres(n*n, 0.0f), vel(DIM*n*n, 0.0f);
    T dx = 1.0 / n;
    const auto& ls = *msh.level_set_function;

    for (size_t e = 0; e < sys.elems.size(); e++) {
        const auto& E = sys.elems[e];
        disk::cut_scalar_basis<Mesh> cb(E.frame, sys.deg.kc);
        size_t r = sys.cell_off[e] + sys.dual_len[e];
        for (auto m : E.members) {
            auto pts = points(msh, msh[m]);
            auto lo = pts[0], hi = pts[0];
            for (auto& p : pts)
                for (size_t d = 0; d < DIM; d++) {
                    lo[d] = std::min(lo[d], p[d]);
                    hi[d] = std::max(hi[d], p[d]);
                }
            if constexpr (DIM == 3)
                if (zplane < lo[2] || zplane > hi[2])
                    continue;
            long i0 = std::max<long>(0, std::floor(lo[0]/dx - 0.5)), i1 = std::min<long>(n-1, std::ceil(hi[0]/dx));
            long j0 = std::max<long>(0, std::floor(lo[1]/dx - 0.5)), j1 = std::min<long>(n-1, std::ceil(hi[1]/dx));
            for (long j = j0; j <= j1; j++)
                for (long i = i0; i <= i1; i++) {
                    typename Mesh::point_type pt;
                    pt[0] = (i + 0.5)*dx;
                    pt[1] = (j + 0.5)*dx;
                    if constexpr (DIM == 3)
                        pt[2] = zplane;
                    bool inside = true;
                    for (size_t d = 0; d < DIM; d++)
                        inside = inside && pt[d] >= lo[d] && pt[d] <= hi[d];
                    if (!inside)
                        continue;
                    auto side = (ls(pt) < 0) ? disk::location::IN_NEGATIVE_SIDE : disk::location::IN_POSITIVE_SIDE;
                    if (side != E.side)
                        continue;
                    auto phi = cb.eval_basis(pt);
                    size_t g = j*n + i;
                    if (E.med == medium::fluid) {
                        T v = phi.dot(x.segment(r, phi.size()));
                        mask[g] = 0.0f;
                        pres[g] = float(pressure_sign_flip ? -v : v);
                    }
                    else {
                        mask[g] = 1.0f;
                        for (size_t d = 0; d < DIM; d++) {
                            T v = 0;
                            for (Eigen::Index b = 0; b < phi.size(); b++)
                                v += phi(b) * x(r + DIM*b + d);
                            vel[d*n*n + g] = float(v);
                        }
                    }
                }
        }
    }
    std::ofstream ofs(filename, std::ios::binary);
    int32_t nn[2] = {int32_t(n), int32_t(n)};
    double tt = time;
    ofs.write((const char*)nn, sizeof(nn));
    ofs.write((const char*)&tt, sizeof(tt));
    ofs.write((const char*)mask.data(), mask.size()*sizeof(float));
    ofs.write((const char*)pres.data(), pres.size()*sizeof(float));
    ofs.write((const char*)vel.data(), vel.size()*sizeof(float));
}

/* Sensor: element containing the point and values of its cell basis */
template<typename T>
struct sensor {
    long      elem = -1;
    size_t    row = 0;     // first primal cell unknown
    bool      fluid = true;
    dvec<T>   phi;         // cell basis at the point
};

template<disk::CutMesh Mesh>
std::vector<sensor<typename Mesh::coordinate_type>>
locate_sensors(const wave_system<Mesh>& sys, const std::string& spec)
{
    using T = typename Mesh::coordinate_type;
    static const size_t DIM = Mesh::dimension;
    const auto& msh = sys.msh;
    const auto& ls = *msh.level_set_function;
    std::vector<sensor<T>> out;
    std::stringstream ss(spec);
    std::string tok;
    while (std::getline(ss, tok, ';')) {
        if (tok.empty())
            continue;
        std::stringstream ps(tok);
        std::string c;
        typename Mesh::point_type pt;
        for (size_t d = 0; d < DIM && std::getline(ps, c, ','); d++)
            pt[d] = std::stod(c);
        auto side = (ls(pt) < 0) ? disk::location::IN_NEGATIVE_SIDE : disk::location::IN_POSITIVE_SIDE;
        sensor<T> sn;
        for (size_t e = 0; e < sys.elems.size() && sn.elem < 0; e++) {
            const auto& E = sys.elems[e];
            if (E.side != side)
                continue;
            for (auto m : E.members) {
                auto pts = points(msh, msh[m]);
                bool inside = true;
                for (size_t d = 0; d < DIM; d++) {
                    T lo = pts[0][d], hi = pts[0][d];
                    for (auto& p : pts) {
                        lo = std::min(lo, p[d]);
                        hi = std::max(hi, p[d]);
                    }
                    inside = inside && pt[d] >= lo && pt[d] <= hi;
                }
                if (inside) {
                    disk::cut_scalar_basis<Mesh> cb(E.frame, sys.deg.kc);
                    sn.elem = e;
                    sn.row = sys.cell_off[e] + sys.dual_len[e];
                    sn.fluid = (E.med == medium::fluid);
                    sn.phi = cb.eval_basis(pt);
                    break;
                }
            }
        }
        if (sn.elem < 0)
            throw std::runtime_error("sensor outside the mesh: " + tok);
        std::cout << "    sensor (" << tok << "): element " << sn.elem << (sn.fluid ? " (fluid)" : " (solid)")
                  << std::endl;
        out.push_back(sn);
    }
    return out;
}

template<typename T>
void
write_sensors(std::ofstream& ofs, const std::vector<sensor<T>>& sens, const dvec<T>& x, size_t dim, T t)
{
    if (sens.empty())
        return;
    ofs << t;
    for (auto& sn : sens) {
        if (sn.fluid)
            ofs << " " << sn.phi.dot(x.segment(sn.row, sn.phi.size()));
        else
            for (size_t d = 0; d < dim; d++) {
                T v = 0;
                for (Eigen::Index b = 0; b < sn.phi.size(); b++)
                    v += sn.phi(b) * x(sn.row + dim*b + d);
                ofs << " " << v;
            }
    }
    ofs << "\n";
}

template<typename Mesh>
void
wave_application(const simulation_options& geo, const wave_options& wo)
{
    using T = typename Mesh::coordinate_type;
    static const size_t DIM = Mesh::dimension;
    using pre = preprocessor<Mesh>;
    using cut_mesh_type = typename pre::cut_mesh_type;
    using point_type = typename Mesh::point_type;

    auto level_set_function = pre::make_level_set_function(geo);
    materials<T> mt;
    mt = wo.mat;
    size_t k = geo.degree, l = geo.l_divs;

    stopwatch sw;
    wave_degrees deg;
    deg.kf = k;
    deg.kd = k;
    deg.kc = (wo.formulation == 1) ? k : k + 1;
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
    auto elems = (wo.method == 1) ? make_wave_elements_extension(msh, wo.solid_negative, deg.kc, bopt.cache.get(), wo.cluster_h)
                                  : make_wave_elements(msh, macros, wo.solid_negative, deg.kc, bopt.cache.get());
    set_problem_media(elems, wo.problem);
    add_mass_partners(msh, elems, wo.theta_mass, wo.method == 1 && wo.thin_cluster, wo.fat_own);
    T h = std::numeric_limits<T>::max();   // smallest diameter (time step)
    for (auto& cl : msh)
        h = std::min(h, diameter(msh, cl));
    wave_system<cut_mesh_type> sys(msh, std::move(elems), wo, deg, bopt);
    if (wo.cfl_adapt && wo.formulation == 2)
        sys.assemble_adapted();   // weights adapted patch by patch (time step of the uncut cells)
    else
        sys.assemble();

    /* source: Ricker wavelet times a Gaussian centered at src, in the fluid
     * equation */
    point_type src;
    for (size_t d = 0; d < DIM; d++)
        src[d] = wo.src[d];
    T width = wo.src_width, f0 = wo.f0, t0 = (wo.t0 > 0) ? wo.t0 : 1.2/wo.f0;
    T gnorm = 1.0 / std::pow(2.0*M_PI*width*width, 0.5*DIM);
    dvec<T> Fsrc = dvec<T>::Zero(sys.NT);
    for (size_t e = 0; e < sys.elems.size(); e++) {
        if (sys.elems[e].med != medium::fluid)
            continue;
        const auto& eq = sys.equad[e];
        dvec<T> g(eq.w.size());
        for (size_t q = 0; q < eq.pts.size(); q++)
            g(q) = eq.w(q) * gnorm * std::exp(-(eq.pts[q] - src).to_vector().squaredNorm() / (2.0*width*width));
        Fsrc.segment(sys.cell_off[e] + sys.dual_len[e], eq.C.cols()) += eq.C.transpose() * g;
    }
    if (wo.init_gauss)
        Fsrc.setZero();
    auto load = [&](T t) -> dvec<T> { return ricker(t, f0, t0) * Fsrc; };

    /* initial Gaussian pressure p = d_t phi, of wavelength lambda = c_f / f0:
     * equivalent to the point source of Gar6more2D of signature
     * d/dt exp(-pi^2 f0^2 t^2). Problems without fluid (free, solid2):
     * initial velocity grad psi, psi the same Gaussian with lambda = c_P / f0
     * of the medium of the source, zero displacement and stress: the P wave
     * of the point source of Gar6more2D */
    bool elastic = (wo.problem != "coupled");
    T lam = mt.c_f / wo.f0;
    if (elastic) {
        bool neg = (*msh.level_set_function)(src) < 0;
        bool first = (neg == wo.solid_negative);
        lam = (first ? mt.cp : mt.cp2) / wo.f0;
    }
    auto p0 = [&](const point_type& x) -> T {
        if (!wo.init_gauss || elastic)
            return 0;
        return std::exp(-M_PI*M_PI * (x - src).to_vector().squaredNorm() / (lam*lam));
    };
    using vec = Eigen::Matrix<T, DIM, 1>;
    using matd = Eigen::Matrix<T, DIM, DIM>;
    auto v0f = [&](const point_type& x) -> vec {
        if (!wo.init_gauss || !elastic)
            return vec::Zero();
        vec d = (x - src).to_vector();
        return (-2.0*M_PI*M_PI/(lam*lam) * std::exp(-M_PI*M_PI * d.squaredNorm() / (lam*lam))) * d;
    };
    auto zero_v = [](const point_type&) -> vec { return vec::Zero(); };
    auto zero_m = [](const point_type&) -> matd { return matd::Zero(); };
    auto sens = locate_sensors(sys, wo.sensors);
    std::ofstream sfs;
    if (!sens.empty()) {
        sfs.open("sensors.txt");
        sfs << std::setprecision(12);
    }

    size_t N = wo.steps;
    if (N == 0)
        N = std::max<size_t>(1, std::ceil(wo.tf * mt.c_max() / (wo.cfl * h)));
    T dt = wo.tf / N;
    std::cout << "    Application: " << msh.cells_size() << " cells, " << sys.elems.size() << " elements, " << sys.NT
              << " cell + " << sys.NF << " face unknowns, dt = " << dt << ", " << N << " steps, assembly "
              << sw.toc() << " s" << std::endl;

    /* snapshot times */
    std::vector<T> snaps;
    {
        std::stringstream ss(wo.snapshots);
        std::string tok;
        while (std::getline(ss, tok, ','))
            if (!tok.empty())
                snaps.push_back(std::stod(tok));
    }
    size_t next_snap = 0, isnap = 0;
    std::ofstream efs("energy.txt");
    efs << std::setprecision(16);
    T zplane = 0.5;
    auto snap_name = [&]() { return "snapshot_" + std::to_string(isnap++) + ".bin"; };

    sw.tic();
    if (wo.formulation == 1) {
        first_order_operator<cut_mesh_type> op(sys);
        auto f = [&](T t, const dvec<T>& y) -> dvec<T> { return op.apply(y) + op.minv(load(t)); };
        dvec<T> y = sys.project(p0, v0f, zero_v, zero_m);
        erk_tableau<T> tab(4);
        erk_workspace<T> ws;
        write_sensors(sfs, sens, y, DIM, T(0));
        for (size_t n = 0; n < N; n++) {
            erk_step(tab, f, n*dt, dt, y, ws);
            T t = (n+1)*dt;
            write_sensors(sfs, sens, y, DIM, t);
            if (n % wo.energy_every == 0)
                efs << t << " " << 0.5 * y.dot(sys.apply_M(y)) << std::endl;
            while (next_snap < snaps.size() && t >= snaps[next_snap] - 0.5*dt) {
                write_snapshot(sys, y, wo.grid, zplane, t, true, snap_name());
                next_snap++;
            }
        }
    }
    else {
        second_order_operator<cut_mesh_type> op(sys, wo.faces == "splitting");
        typename wave_system<cut_mesh_type>::leapfrog_inverse Ainv(sys, dt);
        /* x0 = 0, x1 = dt v0 + dt^2/2 M^-1 (F(0) - C v0) (Taylor), v0 the
         * projection of the initial velocity (d_t phi = p0 in the fluid) */
        dvec<T> x0 = dvec<T>::Zero(sys.NT), x1 = x0, x2;
        dvec<T> v0 = sys.project(p0, v0f, zero_v, zero_m);
        if (wo.init_gauss) {
            x1 = dt * v0 + (0.5*dt*dt) * op.minv(load(0) - sys.C * v0);
            write_sensors(sfs, sens, v0, DIM, T(0));
        }
        for (size_t n = 1; n <= N; n++) {
            dvec<T> Sx = op.stiffness(x1);
            dvec<T> rhs = sys.apply_M(2.0*x1 - x0) + (0.5*dt) * (sys.C * x0) + dt*dt * (load(n*dt) - Sx);
            x2 = Ainv.apply(rhs);
            T t = n*dt;
            if (n % wo.energy_every == 0) {
                dvec<T> d = (x2 - x1) / dt;
                efs << t + 0.5*dt << " " << 0.5 * d.dot(sys.apply_M(d)) + 0.5 * x2.dot(Sx) << std::endl;
            }
            if (!sens.empty() || (next_snap < snaps.size() && t >= snaps[next_snap] - 0.5*dt)) {
                dvec<T> w = (x2 - x0) / (2.0*dt);   // time derivative at t_n: p = d_t phi, v = d_t u
                write_sensors(sfs, sens, w, DIM, t);
                while (next_snap < snaps.size() && t >= snaps[next_snap] - 0.5*dt) {
                    write_snapshot(sys, w, wo.grid, zplane, t, true, snap_name());
                    next_snap++;
                }
            }
            x0 = x1;
            x1 = x2;
        }
        if (op.fp_calls > 0)
            std::cout << "    fixed point: " << double(op.fp_iterations)/op.fp_calls << " iterations on average, max "
                      << op.fp_max_iter << std::endl;
    }
    std::cout << "    Time loop: " << sw.toc() << " s, " << isnap << " snapshots" << std::endl;
}

} // namespace uwave
