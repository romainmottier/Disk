/*
 * Explicit time integration of the unfitted HHO discretization of the
 * elasto-acoustic wave equations.
 *
 * First order: the face unknowns are eliminated face by face (the face block
 * KFF is block diagonal: least-squares stabilization), which gives the
 * evolution operator B = -M^-1 (KTT - KTF KFF^-1 KFT) of the cell unknowns,
 * applied by sparse products, and the ERK(s) schemes. The coupling only
 * involves the cell unknowns of the cut cells.
 *
 * Second order: the face unknowns solve KFF xF = -KFT x, either by a
 * factorization (reference) or by the fixed-point splitting of Steins, Ern,
 * Jamond and Drui, KFF = D + R with D = gamma sigma* block diagonal, which
 * only inverts block-diagonal matrices. Time schemes: ERK(s) on (x, dx/dt),
 * and the leapfrog scheme with the centered coupling, whose matrix
 * M + dt/2 C is block diagonal (one block per group of elements coupled
 * through the interface pieces of their cut cells).
 */

#pragma once

#include <array>
#include <functional>
#include <vector>

#include "wave_system.hpp"

namespace uwave {

/* Butcher tableaux of the ERK(s) schemes of order s (s = 1..4) */
template<typename T>
struct erk_tableau {
    std::vector<std::vector<T>> a;
    std::vector<T> b, c;

    explicit erk_tableau(size_t s) {
        switch (s) {
            case 1: a = {{0}}; b = {1}; c = {0}; break;
            case 2: a = {{0, 0}, {0.5, 0}}; b = {0, 1}; c = {0, 0.5}; break;
            case 3: a = {{0, 0, 0}, {0.5, 0, 0}, {-1, 2, 0}}; b = {1.0/6, 2.0/3, 1.0/6}; c = {0, 0.5, 1}; break;
            case 4: a = {{0, 0, 0, 0}, {0.5, 0, 0, 0}, {0, 0.5, 0, 0}, {0, 0, 1, 0}};
                    b = {1.0/6, 1.0/3, 1.0/3, 1.0/6}; c = {0, 0.5, 0.5, 1}; break;
            default: throw std::invalid_argument("ERK(s): s = 1..4");
        }
    }
    size_t stages() const { return b.size(); }
};

/* One step of ERK(s) for y' = f(t, y) */
template<typename T, typename F>
void erk_step(const erk_tableau<T>& tab, const F& f, T t, T dt, dvec<T>& y)
{
    size_t s = tab.stages();
    std::vector<dvec<T>> k(s);
    for (size_t i = 0; i < s; i++) {
        dvec<T> yi = y;
        for (size_t j = 0; j < i; j++)
            if (tab.a[i][j] != T(0))
                yi += dt * tab.a[i][j] * k[j];
        k[i] = f(t + tab.c[i]*dt, yi);
    }
    for (size_t i = 0; i < s; i++)
        if (tab.b[i] != T(0))
            y += dt * tab.b[i] * k[i];
}

/* Evolution operator of the first-order formulation, applied in factored
 * form: B x = -M^-1 (KTT x - KTF KFF^-1 KFT x) (cheaper in memory and in
 * operations than the assembled dG-like operator, especially in 3D); the
 * regular elements are processed by blocks in matrix-free mode */
template<disk::CutMesh Mesh>
class first_order_operator {
    using T = typename Mesh::coordinate_type;
    const wave_system<Mesh>& sys;

public:
    sparse<T> KFFinv;

    explicit first_order_operator(const wave_system<Mesh>& s) : sys(s) {
        KFFinv = group_inverse(sys.KFF, contiguous_groups(sys.piece_off, sys.piece_len));
    }

    dvec<T> apply(const dvec<T>& x) const {
        dvec<T> xf = KFFinv * sys.apply_KFT(x);
        return sys.apply_B(x, xf);
    }

    dvec<T> minv(const dvec<T>& v) const { return sys.apply_Minv(v); }

    /* face unknowns of the cell unknowns y */
    dvec<T> faces(const dvec<T>& y) const {
        return -(KFFinv * sys.apply_KFT(y));
    }
};

/* Preconditioned conjugate gradient for A x = b (A applied by apply,
 * preconditioner by precond), x: initial guess; stops when the
 * preconditioned residual is below tol times |x|. Returns the iterations. */
template<typename T, typename A, typename P>
size_t pcg(const A& apply, const P& precond, const dvec<T>& b, dvec<T>& x, T tol, size_t max_iter)
{
    dvec<T> r = b - apply(x);
    dvec<T> z = precond(r);
    if (z.norm() <= tol * x.norm())
        return 0;
    dvec<T> p = z;
    T rz = r.dot(z);
    for (size_t it = 1; it <= max_iter; it++) {
        dvec<T> q = apply(p);
        T alpha = rz / p.dot(q);
        x += alpha * p;
        r -= alpha * q;
        z = precond(r);
        if (z.norm() <= tol * x.norm())
            return it;
        T rz1 = r.dot(z);
        p = z + (rz1 / rz) * p;
        rz = rz1;
    }
    return max_iter;
}

/* Face solver and stiffness of the second-order formulation */
template<disk::CutMesh Mesh>
class second_order_operator {
    using T = typename Mesh::coordinate_type;
    const wave_system<Mesh>& sys;
    bool splitting;
#ifdef HAVE_INTEL_MKL
    Eigen::PardisoLLT<sparse<T>> direct;
    bool use_pardiso = true;
#endif
    Eigen::SimplicialLDLT<sparse<T>> ldlt;
    Eigen::ConjugateGradient<sparse<T>, Eigen::Lower|Eigen::Upper> cg;
    bool use_cg = false;
    sparse<T> Dinv, R;
    sparse<T> Pinv;    // pcg: inverse of the diagonal blocks of KFF
    bool use_pcg = false, use_dpcg = false;
    dvec<T> xF;    // warm start of the fixed point

public:
    size_t fp_iterations = 0, fp_calls = 0, fp_max_iter = 0;

    dvec<T> minv(const dvec<T>& v) const { return sys.apply_Minv(v); }

    second_order_operator(const wave_system<Mesh>& s, bool split) : sys(s), splitting(split || s.opts.faces == "dpcg") {
        if (sys.opts.faces == "pcg") {
            /* conjugate gradient preconditioned by the diagonal blocks of KFF
             * (one per piece of face), warm started */
            use_pcg = true;
            Pinv = group_inverse(block_diagonal(sys.KFF, sys.piece_off, sys.piece_len),
                                 contiguous_groups(sys.piece_off, sys.piece_len));
        }
        else if (splitting) {
            sparse<T> D = sys.DFF;
            if (sys.opts.split_dep > 0) {
                /* faces of the ill-cut subcells: damped block Jacobi */
                std::vector<long> piece(sys.NF, -1);
                for (size_t p = 0; p < sys.piece_off.size(); p++)
                    for (size_t i = 0; i < sys.piece_len[p]; i++)
                        piece[sys.piece_off[p] + i] = p;
                std::vector<Eigen::Triplet<T>> tr;
                for (int c = 0; c < sys.DFF.outerSize(); c++)
                    for (typename sparse<T>::InnerIterator it(sys.DFF, c); it; ++it)
                        if (!sys.dependent_piece[piece[it.row()]])
                            tr.emplace_back(it.row(), it.col(), it.value());
                for (int c = 0; c < sys.KFF.outerSize(); c++)
                    for (typename sparse<T>::InnerIterator it(sys.KFF, c); it; ++it)
                        if (piece[it.row()] == piece[it.col()] && sys.dependent_piece[piece[it.row()]])
                            tr.emplace_back(it.row(), it.col(), sys.opts.split_dep * it.value());
                D.setZero();
                D.setFromTriplets(tr.begin(), tr.end());
            }
            Dinv = group_inverse(D, contiguous_groups(sys.piece_off, sys.piece_len));
            R = sys.KFF - D;
            /* dpcg: the splitting accelerated by conjugate gradients
             * preconditioned by D (as in the fast mode of wave_propagation):
             * same solution and same stopping test, the increment of one
             * splitting step |D^-1 (b - KFF x)| <= tol |x|; few iterations since
             * the spectrum of D^-1 KFF lies in [1, 1 + gamma^star / gamma] */
            use_dpcg = (sys.opts.faces == "dpcg");
        }
        else if (sys.opts.faces == "cg") {
            use_cg = true;
            cg.setTolerance(1e-13);
            cg.setMaxIterations(20000);
            cg.compute(sys.KFF);
        }
        else {
#ifdef HAVE_INTEL_MKL
            use_pardiso = (sys.opts.faces != "ldlt");
            if (use_pardiso) {
                direct.compute(sys.KFF);
                if (direct.info() != Eigen::Success)
                    throw std::runtime_error("factorization of KFF failed");
            }
            else
#endif
            {
                ldlt.compute(sys.KFF);
                if (ldlt.info() != Eigen::Success)
                    throw std::runtime_error("factorization of KFF failed");
            }
        }
        xF = dvec<T>::Zero(sys.NF);
    }

    /* xF = -KFF^-1 KFT x */
    dvec<T> faces(const dvec<T>& x) {
        dvec<T> b = -sys.apply_KFT(x);
        if (use_pcg || use_dpcg) {
            const sparse<T>& P = use_dpcg ? Dinv : Pinv;
            T tol = use_dpcg ? T(sys.opts.fp_tol) : T(1e-13);
            size_t it = pcg<T>([&](const dvec<T>& v) -> dvec<T> { return sys.KFF * v; },
                               [&](const dvec<T>& v) -> dvec<T> { return P * v; }, b, xF, tol, 20000);
            fp_iterations += it;
            fp_calls++;
            fp_max_iter = std::max(fp_max_iter, it);
            return xF;
        }
        if (use_cg) {
            xF = cg.solveWithGuess(b, xF);
            fp_iterations += cg.iterations();
            fp_calls++;
            fp_max_iter = std::max<size_t>(fp_max_iter, cg.iterations());
            return xF;
        }
        if (!splitting) {
#ifdef HAVE_INTEL_MKL
            if (use_pardiso)
                return direct.solve(b);
#endif
            return ldlt.solve(b);
        }
        size_t it = 0;
        for (; it < sys.opts.fp_max; it++) {
            dvec<T> xn = Dinv * (b - R * xF);
            T inc = (xn - xF).norm(), nrm = xn.norm();
            xF = xn;
            if (inc <= sys.opts.fp_tol * nrm || nrm == T(0))
                break;
        }
        fp_iterations += it + 1;
        fp_calls++;
        fp_max_iter = std::max(fp_max_iter, it + 1);
        return xF;
    }

    /* Schur complement of the stiffness applied to x */
    dvec<T> stiffness(const dvec<T>& x) {
        return sys.apply_KTT(x) + sys.apply_KTF(faces(x));
    }
};

} // namespace uwave
