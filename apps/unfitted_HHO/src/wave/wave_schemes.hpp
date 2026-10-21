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

/* Evolution operator of the first-order formulation */
template<disk::CutMesh Mesh>
class first_order_operator {
    using T = typename Mesh::coordinate_type;

public:
    sparse<T> Minv, KFFinv, B;

    explicit first_order_operator(const wave_system<Mesh>& sys) {
        KFFinv = group_inverse(sys.KFF, contiguous_groups(sys.piece_off, sys.piece_len));
        Minv = group_inverse(sys.M, sys.mass_groups);
        sparse<T> KFFinvKFT = KFFinv * sys.KFT;
        sparse<T> S = sys.KTT - sys.KTF * KFFinvKFT;
        B = -(Minv * S);
        B.makeCompressed();
    }

    /* face unknowns of the cell unknowns y */
    dvec<T> faces(const wave_system<Mesh>& sys, const dvec<T>& y) const {
        return -(KFFinv * (sys.KFT * y));
    }
};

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
    sparse<T> Dinv, R;
    dvec<T> xF;    // warm start of the fixed point

public:
    sparse<T> Minv;
    size_t fp_iterations = 0, fp_calls = 0, fp_max_iter = 0;

    second_order_operator(const wave_system<Mesh>& s, bool split) : sys(s), splitting(split) {
        Minv = group_inverse(sys.M, sys.mass_groups);
        if (splitting) {
            Dinv = group_inverse(sys.DFF, contiguous_groups(sys.piece_off, sys.piece_len));
            R = sys.KFF - sys.DFF;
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
        dvec<T> b = -(sys.KFT * x);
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
        return sys.KTT * x + sys.KTF * faces(x);
    }
};

} // namespace uwave
