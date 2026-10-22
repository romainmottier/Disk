/*
 * Global unknowns, matrices, loads, projections and errors of the unfitted
 * HHO discretization of the elasto-acoustic wave equations.
 *
 * Cell unknowns (one block per element, ordered as the elements):
 *  - first order:  [ dual | primal cell ]  (fluid: q, p_T; solid: sigma, v_T)
 *  - second order: [ primal cell ]         (fluid: phi_T; solid: u_T)
 * Face unknowns: one block per piece (F, side) of a face carrying unknowns
 * (faces of the boundary of the elements, not on the boundary of the domain,
 * where the Dirichlet data are zero).
 *
 * Semi-discrete systems (cells T, faces F):
 *  - first order:  M dy/dt + K y = F(t), K skew-symmetric up to the
 *    stabilization and the coupling (cell unknowns of the cut cells);
 *  - second order: M d2x/dt2 + C dx/dt + K x = F(t), C skew-symmetric
 *    (coupling of the cell unknowns of the cut cells).
 */

#pragma once

#include <algorithm>
#include <chrono>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>

#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#ifdef HAVE_INTEL_MKL
#include <Eigen/PardisoSupport>
#endif

#include "wave_operators.hpp"

namespace uwave {

template<typename T>
using sparse = Eigen::SparseMatrix<T>;

/* matrices only used in products: row-major, so that Eigen parallelizes the
 * products by dense vectors (OpenMP) */
template<typename T>
using sparse_rm = Eigen::SparseMatrix<T, Eigen::RowMajor>;

/* Inverse of a matrix whose nonzero entries only couple the indices of a
 * same group (block diagonal up to a permutation) */
template<typename T>
sparse<T>
group_inverse(const sparse<T>& A, const std::vector<std::vector<size_t>>& groups)
{
    std::vector<Eigen::Triplet<T>> trip;
    std::vector<long> local(A.rows(), -1);
    for (auto& g : groups) {
        for (size_t i = 0; i < g.size(); i++)
            local[g[i]] = i;
        dmat<T> D = dmat<T>::Zero(g.size(), g.size());
        for (size_t j = 0; j < g.size(); j++)
            for (typename sparse<T>::InnerIterator it(A, g[j]); it; ++it) {
                if (local[it.row()] < 0)
                    throw std::logic_error("group_inverse: the matrix couples two groups");
                D(local[it.row()], j) = it.value();
            }
        dmat<T> Di = D.partialPivLu().inverse();
        for (size_t i = 0; i < g.size(); i++)
            for (size_t j = 0; j < g.size(); j++)
                if (Di(i,j) != T(0))
                    trip.emplace_back(g[i], g[j], Di(i,j));
        for (auto i : g)
            local[i] = -1;
    }
    sparse<T> R(A.rows(), A.cols());
    R.setFromTriplets(trip.begin(), trip.end());
    return R;
}

/* Diagonal blocks of A, the blocks being [off_p, off_p + len_p) (pieces of
 * faces) */
template<typename T>
sparse<T>
block_diagonal(const sparse<T>& A, const std::vector<size_t>& off, const std::vector<size_t>& len)
{
    std::vector<long> piece(A.rows(), -1);
    for (size_t p = 0; p < off.size(); p++)
        for (size_t i = 0; i < len[p]; i++)
            piece[off[p] + i] = p;
    std::vector<Eigen::Triplet<T>> tr;
    for (int c = 0; c < A.outerSize(); c++)
        for (typename sparse<T>::InnerIterator it(A, c); it; ++it)
            if (piece[it.row()] == piece[it.col()])
                tr.emplace_back(it.row(), it.col(), it.value());
    sparse<T> D(A.rows(), A.cols());
    D.setFromTriplets(tr.begin(), tr.end());
    return D;
}

/* Contiguous blocks [off, off + len) as groups */
inline std::vector<std::vector<size_t>>
contiguous_groups(const std::vector<size_t>& off, const std::vector<size_t>& len)
{
    std::vector<std::vector<size_t>> g(off.size());
    for (size_t i = 0; i < off.size(); i++) {
        g[i].resize(len[i]);
        std::iota(g[i].begin(), g[i].end(), off[i]);
    }
    return g;
}

/* Quadrature data of an element for the loads, projections and errors */
template<typename T, size_t DIM>
struct element_quad {
    std::vector<disk::point<T,DIM>>  pts;
    dvec<T>                          w;
    dmat<T>                          C;   // cell basis values (points x nc)
    dmat<T>                          D;   // dual basis values (points x nd)
};

/* Interface data of a cut cell */
template<typename T, size_t DIM>
struct interface_quad {
    size_t                                  es, ef;  // solid and fluid elements
    std::vector<disk::point<T,DIM>>         pts;
    dvec<T>                                 w;
    std::vector<Eigen::Matrix<T,DIM,1>>     ns;      // normal pointing out of the solid
    dmat<T>                                 Cs, Cf;  // cell basis values of the solid and fluid elements
};

template<disk::CutMesh Mesh>
class wave_system {

public:
    using T = typename Mesh::coordinate_type;
    static const size_t DIM = Mesh::dimension;
    static const size_t NSYM = sym_size<DIM>();
    using point_type = typename Mesh::point_type;
    using vector_type = dvec<T>;

    const Mesh&                             msh;
    std::vector<wave_element<Mesh>>         elems;
    wave_options                            opts;
    wave_degrees                            deg;
    disk::cut_basis_options<T, DIM>         bopt;
    materials<T>                            mat;
    bool                                    first_order;

    /* numbering */
    std::vector<size_t>                     cell_off, cell_len, dual_len;
    std::map<size_t, size_t>                piece_of;    // 2 face + (side == positive) -> piece
    std::vector<size_t>                     piece_off, piece_len;
    size_t                                  NT = 0, NF = 0;

    /* matrices */
    sparse<T>   M, KTT, KTF, KFT, KFF, C;
    sparse<T>   DFF;                    // second order: block-diagonal part gamma sigma* of KFF (splitting)
    std::vector<T> gamma_star;          // second order: critical weight of each element
    std::vector<bool> dependent_piece;  // pieces of faces of the ill-cut subcells (polynomial extension)
    std::vector<T> gamma_elem;          // second order: weight of the stabilization of each element

    /* quadratures */
    std::vector<element_quad<T,DIM>>     equad;
    std::vector<interface_quad<T,DIM>>   iquad;

    wave_system(const Mesh& m, std::vector<wave_element<Mesh>>&& el, const wave_options& o,
                const wave_degrees& d, const disk::cut_basis_options<T, DIM>& b)
        : msh(m), elems(std::move(el)), opts(o), deg(d), bopt(b)
    {
        mat = opts.mat;
        first_order = (opts.formulation == 1);
        classify();
        number();
    }

    /***********************************************************************/
    /*                    CLASSES OF REGULAR ELEMENTS                       */
    /***********************************************************************/

    /* class of each element: the regular elements (one uncut cell, no
     * extension) of the same shape and medium have the same local operators;
     * -1 for the other elements (cut, agglomerated, extension) */
    std::vector<long> cls;
    size_t n_classes = 0;

    static bool regular(const wave_element<Mesh>& E) {
        return E.members.size() == 1 && E.cut_members.empty() && !E.ill_cut && E.partner < 0 && E.dependents.empty();
    }

    /* Classes of the regular elements (key: shape of the cell and of its
     * faces, see uncut_cell_key, and medium), and reordering of the elements:
     * the regular elements first, grouped by class, so that the unknowns of a
     * class are contiguous */
    void classify() {
        std::map<std::vector<long long>, long> keys;
        std::vector<long> c(elems.size(), -1);
        for (size_t e = 0; e < elems.size(); e++) {
            if (!regular(elems[e]))
                continue;
            std::vector<long long> key;
            uncut_cell_key(msh, msh[elems[e].members[0]], T(0), key);
            key.push_back(elems[e].med == medium::solid ? 1 : 0);
            auto it = keys.emplace(key, long(keys.size())).first;
            c[e] = it->second;
        }
        n_classes = keys.size();
        std::vector<size_t> perm(elems.size());
        std::iota(perm.begin(), perm.end(), 0);
        auto rank = [&](size_t e) { return c[e] >= 0 ? c[e] : long(n_classes); };
        std::stable_sort(perm.begin(), perm.end(), [&](size_t a, size_t b) { return rank(a) < rank(b); });
        std::vector<long> inv(elems.size());
        for (size_t i = 0; i < perm.size(); i++)
            inv[perm[i]] = i;
        std::vector<wave_element<Mesh>> sorted;
        sorted.reserve(elems.size());
        cls.assign(elems.size(), -1);
        for (size_t i = 0; i < perm.size(); i++) {
            sorted.push_back(std::move(elems[perm[i]]));
            cls[i] = c[perm[i]];
            auto& E = sorted.back();
            if (E.partner >= 0)
                E.partner = inv[E.partner];
            for (auto& dep : E.dependents)
                dep = inv[dep];
        }
        elems = std::move(sorted);
    }

    size_t ncomp(medium md) const { return md == medium::solid ? DIM : 1; }

    /* Global numbering of the cell and face unknowns */
    void number() {
        size_t nc  = disk::cut_scalar_basis<Mesh>::size(deg.kc);
        size_t nd  = disk::cut_scalar_basis<Mesh>::size(deg.kd);
        size_t fbs = disk::cut_face_basis<Mesh>::size(deg.kf);
        NT = 0;
        for (auto& E : elems) {
            size_t dl = 0;
            if (first_order)
                dl = (E.med == medium::solid) ? NSYM*nd : DIM*nd;
            cell_off.push_back(NT);
            dual_len.push_back(dl);
            cell_len.push_back(dl + ncomp(E.med)*nc);
            NT += cell_len.back();
        }
        NF = 0;
        for (auto& E : elems)
            for (auto& fm : E.faces) {
                if (msh.is_boundary(fm.first))
                    continue;
                size_t key = piece_key(fm.first, E.side);
                if (piece_of.count(key))
                    continue;
                piece_of[key] = piece_off.size();
                piece_off.push_back(NF);
                piece_len.push_back(ncomp(E.med)*fbs);
                NF += piece_len.back();
            }
    }

    size_t piece_key(const typename Mesh::face_type& fc, disk::location side) const {
        return 2*offset(msh, fc) + (side == disk::location::IN_POSITIVE_SIDE ? 1 : 0);
    }

    /* Global index of the local unknown i of the element e (primal layout
     * [cell | faces] preceded by the dual unknowns in the first-order
     * formulation); -1 for the face unknowns on the boundary of the domain */
    std::vector<long>
    local_to_global(size_t e, const local_operators<Mesh>& lo) const {
        const auto& E = elems[e];
        std::vector<long> map;
        for (size_t i = 0; i < cell_len[e]; i++)
            map.push_back(cell_off[e] + i);
        for (auto& fm : E.faces) {
            if (msh.is_boundary(fm.first)) {
                for (size_t i = 0; i < lo.face_size(); i++)
                    map.push_back(-1);
                continue;
            }
            auto p = piece_of.at(piece_key(fm.first, E.side));
            for (size_t i = 0; i < lo.face_size(); i++)
                map.push_back(NT + piece_off[p] + i);
        }
        return map;
    }

    /* Weight of the stabilization of the element e */
    T stab_weight(size_t e) const {
        const auto& E = elems[e];
        if (first_order) {
            T w = (E.med == medium::fluid) ? opts.eta_f / (mat.rho_f * mat.c_f) : opts.eta_s * mat.rho_s * mat.cs;
            return opts.stab_h ? w / E.h : w;
        }
        T c = (E.med == medium::fluid) ? 1.0/mat.rho_f : 2.0*mat.mu();
        return gamma_elem[e] * c / E.h;
    }

    /* Global indices of the primal unknowns [cell | faces] of the element e
     * (polynomial extension: columns of the dependent ill-cut subcells) */
    std::vector<long>
    primal_map(size_t e) const {
        local_operators<Mesh> lo(msh, elems[e], deg, bopt);
        auto m = local_to_global(e, lo);
        return std::vector<long>(m.begin() + dual_len[e], m.end());
    }

    /* Groups of the block-diagonal mass matrix: the elements, or the
     * clusters of a well-cut subcell and of its dependent ill-cut subcells
     * (polynomial extension) */
    std::vector<std::vector<size_t>> mass_groups;

    /* Weight of s^N and of the mass stabilization */
    T eta_N() const {
        if (opts.eta_N >= 0)
            return opts.eta_N;
        return first_order ? -opts.eta_N : -opts.eta_N * (deg.kf + 1) * (deg.kf + 1);
    }

    /* Local data shared by the regular elements of a class */
    struct local_data {
        dmat<T> M;          // cell mass [dual | primal cell]
        dmat<T> K;          // first order: [dual | primal]; second order: reconstruction part [primal]
        dmat<T> S_unit;     // second order: face mass (sigma*)
        dmat<T> stab;       // second order: stabilization with the weight of the class
        T       gstar = 0;
    };

    /* Matrix-free blocks of a class of regular elements, whose cell unknowns
     * are [off, off + nc ne) (nc per element, contiguous) */
    struct class_blocks {
        size_t  e0 = 0, ne = 0, off = 0, nc = 0, nf = 0;
        dmat<T> Ktt, Ktf, Kft, Mm, Mi;
        dmat<T> D, E;            // first order: -Mi Ktt, -Mi Ktf
        dmat<T> Ai;              // second order: (Ktt + M)^-1 (Ritz projection)
        dmat<T> Kff;             // second order: face-face block (matrix-free products of KFF)
        std::vector<long> face;  // global face unknown of the local face unknown i of the element j (ne x nf), -1: boundary
        /* scatter by face unknown (no write conflicts between threads):
         * the entries sc_idx[sc_ptr[n] .. sc_ptr[n+1]) of a matrix nf x ne
         * (column-major) are summed into the face unknown sc_g[n] */
        std::vector<size_t> sc_ptr, sc_idx;
        std::vector<long>   sc_g;
        mutable dmat<T>     buf_in, buf_out;   // work arrays (nf x ne)
    };
    std::vector<class_blocks> classes;
    size_t NT_reg = 0;           // cell unknowns of the regular elements in matrix-free mode: [0, NT_reg)
    sparse<T> Minv_irr;          // inverse of the mass of the other elements
    /* restrictions to the cell unknowns of the other elements [NT_reg, NT)
     * (rows, or columns for KFT), so that the sparse products do not run over
     * the whole vectors */
    sparse_rm<T> KTTi, KTFi, KFTi, Mi_, Minvi;
    sparse_rm<T> KFFi;           // second order: face-face part of the other elements (KFF = KFFi + classes)
    sparse_rm<T> KFF_rm;         // second order: KFF for the assembled product (see tune_KFF)

    bool mf() const { return opts.matrix_free; }

    /* Assembly of all the matrices. In matrix-free mode, the cell rows and
     * columns of the regular elements are not assembled (KTT, KTF, KFT, M only
     * hold the other elements), their local blocks being kept once per class;
     * KFF is always complete. */
    void assemble() {
        std::vector<Eigen::Triplet<T>> tM, tTT, tTF, tFT, tFF, tC, tD, tFFi;
        std::vector<std::shared_ptr<const dmat<T>>> A_rec(elems.size()), S_unit(elems.size());
        std::vector<dmat<T>> S_crit(elems.size());
        std::vector<std::vector<long>> maps(elems.size()), pmaps(elems.size());
        std::vector<std::shared_ptr<local_data>> cache(n_classes);

        /* faces_only: only the face rows and columns (regular elements in
         * matrix-free mode) */
        auto add = [&](const dmat<T>& L, const std::vector<long>& map, std::vector<Eigen::Triplet<T>>* tri_ff,
                       bool faces_only = false) {
            for (Eigen::Index i = 0; i < L.rows(); i++) {
                if (map[i] < 0)
                    continue;
                bool fi = size_t(map[i]) >= NT;
                if (faces_only && !fi)
                    continue;
                for (Eigen::Index j = 0; j < L.cols(); j++) {
                    if (map[j] < 0 || L(i,j) == T(0))
                        continue;
                    bool fj = size_t(map[j]) >= NT;
                    if (faces_only && !fj)
                        continue;
                    if (!fi && !fj)      tTT.emplace_back(map[i], map[j], L(i,j));
                    else if (!fi && fj)  tTF.emplace_back(map[i], map[j] - NT, L(i,j));
                    else if (fi && !fj)  tFT.emplace_back(map[i] - NT, map[j], L(i,j));
                    else                 tri_ff->emplace_back(map[i] - NT, map[j] - NT, L(i,j));
                }
            }
        };
        auto add_mass = [&](const dmat<T>& L, const std::vector<long>& map) {
            for (Eigen::Index i = 0; i < L.rows(); i++)
                for (Eigen::Index j = 0; j < L.cols(); j++)
                    if (L(i,j) != T(0))
                        tM.emplace_back(map[i], map[j], L(i,j));
        };

        gamma_star.assign(elems.size(), 0.0);
        gamma_elem.assign(elems.size(), opts.gamma);
        dependent_piece.assign(piece_off.size(), false);
        for (auto& E : elems)
            if (E.ill_cut)
                for (auto& fm : E.faces)
                    if (!msh.is_boundary(fm.first))
                        dependent_piece[piece_of.at(piece_key(fm.first, E.side))] = true;
        for (size_t e = 0; e < elems.size(); e++)
            pmaps[e] = primal_map(e);

        for (size_t e = 0; e < elems.size(); e++) {
            const auto& E = elems[e];
            local_operators<Mesh> lo(msh, E, deg, bopt);
            maps[e] = local_to_global(e, lo);
            size_t nd = lo.dual_size(), cs = lo.cell_size();
            bool reg = cls[e] >= 0;
            bool skip_cells = reg && mf();
            std::shared_ptr<local_data> ld;
            if (reg)
                ld = cache[cls[e]];

            /* local operators (once per class for the regular elements) */
            if (!ld) {
                ld = std::make_shared<local_data>();
                /* reconstruction: own unknowns (cell only for an ill-cut subcell
                 * of the polynomial extension), then the dependent ill-cut
                 * subcells, whose faces are lifted with the extended test
                 * functions */
                dmat<T> B0 = lo.reconstruction_rhs(!E.ill_cut);
                size_t cols = B0.cols();
                std::vector<dmat<T>> Bd;
                for (auto d : E.dependents) {
                    Bd.push_back(lo.dependent_reconstruction(elems[d]));
                    cols += Bd.back().cols();
                }
                dmat<T> B(nd, cols);
                B.leftCols(B0.cols()) = B0;
                size_t c0 = B0.cols();
                for (auto& b : Bd) {
                    B.block(0, c0, nd, b.cols()) = b;
                    c0 += b.cols();
                }
                T cm = (E.med == medium::fluid) ? 1.0/mat.kappa() : mat.rho_s;
                ld->M = dmat<T>::Zero(cell_len[e], cell_len[e]);
                if (first_order)
                    ld->M.block(0, 0, nd, nd) = lo.dual_mass(&mat);
                ld->M.block(dual_len[e], dual_len[e], cs, cs) = lo.cell_mass(cm);
                if (first_order) {
                    ld->K = dmat<T>::Zero(nd + cols, nd + cols);
                    ld->K.block(0, nd, nd, cols) = -B;
                    ld->K.block(nd, 0, cols, nd) = B.transpose();
                    dmat<T> S = lo.stabilization(stab_weight(e));
                    ld->K.block(nd, nd, S.rows(), S.cols()) += S;
                }
                else {
                    /* (c G, G) or (C E, E): B^T Mu^-1 W Mu^-1 B */
                    dmat<T> Mu = lo.dual_mass(nullptr);
                    dmat<T> W;
                    if (E.med == medium::fluid)
                        W = Mu / mat.rho_f;
                    else
                        W = 2.0*mat.mu()*Mu + mat.lambda()*lo.trace_mass(lo.scalar_mass(lo.db));
                    Eigen::LDLT<dmat<T>> ldlt(Mu);
                    dmat<T> G = ldlt.solve(B);
                    ld->K = G.transpose() * W * G;
                    ld->S_unit = lo.face_mass();
                }
                if (reg)
                    cache[cls[e]] = ld;
            }

            std::vector<long> cmap(maps[e].begin(), maps[e].begin() + cell_len[e]);
            if (!skip_cells)
                add_mass(ld->M, cmap);

            std::vector<long> map = maps[e];
            for (auto d : E.dependents)
                map.insert(map.end(), pmaps[d].begin(), pmaps[d].end());

            if (first_order)
                add(ld->K, map, &tFF, skip_cells);
            else {
                A_rec[e] = std::shared_ptr<const dmat<T>>(ld, &ld->K);
                S_unit[e] = std::shared_ptr<const dmat<T>>(ld, &ld->S_unit);
                size_t np = ld->K.rows();
                if (reg && ld->gstar > 0)
                    gamma_star[e] = ld->gstar;
                else {
                    /* face masses of the dependents, for gamma* */
                    S_crit[e] = dmat<T>::Zero(np, np);
                    S_crit[e].topLeftCorner(ld->S_unit.rows(), ld->S_unit.cols()) = ld->S_unit;
                    size_t o = ld->S_unit.rows();
                    if (opts.split_dep <= 0)
                        for (auto d : E.dependents) {
                            local_operators<Mesh> lod(msh, elems[d], deg, bopt);
                            dmat<T> Sd = lod.face_mass();
                            S_crit[e].block(o, o, Sd.rows(), Sd.cols()) = Sd;
                            o += Sd.rows();
                        }
                    /* with split_dep, gamma* on the own faces only: the faces
                     * of the dependent ill-cut subcells get their own block of D */
                    gamma_star[e] = critical_weight(e, ld->K, S_crit[e], map);
                    S_crit[e].resize(0, 0);
                    if (reg)
                        ld->gstar = gamma_star[e];
                }
                maps[e] = map;
            }

            /* polynomial extension: s^N and mass stabilization on T^i */
            for (auto d : E.dependents) {
                const auto& S = elems[d];
                T cm = (E.med == medium::fluid) ? 1.0/mat.kappa() : mat.rho_s;
                disk::cut_scalar_basis<Mesh> cbS(S.frame, deg.kc);
                dmat<T> I = dmat<T>::Identity(lo.ncomp(), lo.ncomp());
                dmat<T> R = local_operators<Mesh>::kron(lo.extension_scalar_penalty(lo.cb, cbS), I);
                std::vector<long> pc(maps[e].begin() + dual_len[e], maps[e].begin() + cell_len[e]);
                pc.insert(pc.end(), pmaps[d].begin(), pmaps[d].begin() + (cell_len[d] - dual_len[d]));
                T wN;
                if (first_order)
                    wN = eta_N() * stab_weight(e) / E.h;
                else {
                    T cN = (E.med == medium::fluid) ? 1.0/mat.rho_f : mat.lambda() + 2.0*mat.mu();
                    wN = eta_N() * cN / (E.h * E.h);
                }
                add(wN * R, pc, &tFF);
                add_mass(opts.eta_M * cm * R, pc);
                if (first_order) {
                    disk::cut_scalar_basis<Mesh> dbS(S.frame, deg.kd);
                    dmat<T> Q = (E.med == medium::fluid) ? dmat<T>(mat.rho_f * dmat<T>::Identity(DIM, DIM))
                                                          : lo.sym_compliance(&mat);
                    dmat<T> Rd = local_operators<Mesh>::kron(lo.extension_scalar_penalty(lo.db, dbS), Q);
                    std::vector<long> dm;
                    for (size_t i = 0; i < dual_len[e]; i++) dm.push_back(cell_off[e] + i);
                    for (size_t i = 0; i < dual_len[d]; i++) dm.push_back(cell_off[d] + i);
                    add_mass(opts.eta_M * Rd, dm);
                }
            }
        }

        if (!first_order) {
            T gmax = *std::max_element(gamma_star.begin(), gamma_star.end());
            for (size_t e = 0; e < elems.size(); e++)
                if (opts.gamma_factor > 0)
                    gamma_elem[e] = opts.gamma_factor * (opts.gamma_local ? gamma_star[e] : gmax);
            for (size_t e = 0; e < elems.size(); e++)
                if (elems[e].ill_cut && opts.gamma_factor > 0 && opts.gamma_local)
                    gamma_elem[e] = gamma_elem[elems[e].partner];
            for (size_t e = 0; e < elems.size(); e++) {
                bool reg = cls[e] >= 0;
                bool skip_cells = reg && mf();
                auto own = primal_map(e);
                T w = stab_weight(e);
                add(*A_rec[e], maps[e], &tFF, skip_cells);
                if (mf() && !reg)
                    add(*A_rec[e], maps[e], &tFFi, true);
                std::shared_ptr<local_data> ld = reg ? cache[cls[e]] : nullptr;
                dmat<T> stab_irr;
                const dmat<T>* stab;
                if (reg) {
                    if (ld->stab.size() == 0) {
                        local_operators<Mesh> lo(msh, elems[e], deg, bopt);
                        ld->stab = lo.stabilization(w);
                    }
                    stab = &ld->stab;
                }
                else {
                    local_operators<Mesh> lo(msh, elems[e], deg, bopt);
                    stab_irr = lo.stabilization(w);
                    stab = &stab_irr;
                }
                add(*stab, own, &tFF, skip_cells);
                if (mf() && !reg)
                    add(*stab, own, &tFFi, true);
                /* block-diagonal face part gamma sigma* */
                add(w * (*S_unit[e]), own, &tD);
            }
            std::cout << "         gamma*: max " << gmax << ", gamma: "
                      << *std::min_element(gamma_elem.begin(), gamma_elem.end()) << " .. "
                      << *std::max_element(gamma_elem.begin(), gamma_elem.end()) << std::endl;
        }

        /* mass groups */
        {
            std::vector<size_t> parent(elems.size());
            std::iota(parent.begin(), parent.end(), 0);
            std::function<size_t(size_t)> find = [&](size_t c) { return parent[c] == c ? c : parent[c] = find(parent[c]); };
            for (size_t e = 0; e < elems.size(); e++)
                if (elems[e].partner >= 0)
                    parent[find(e)] = find(elems[e].partner);
            std::map<size_t, std::vector<size_t>> comp;
            for (size_t e = 0; e < elems.size(); e++)
                for (size_t i = 0; i < cell_len[e]; i++)
                    comp[find(e)].push_back(cell_off[e] + i);
            mass_groups.clear();
            for (auto& c : comp)
                mass_groups.push_back(std::move(c.second));
        }

        /* coupling of the cut cells */
        build_interface_quadratures();
        for (auto& iq : iquad) {
            local_operators<Mesh> los(msh, elems[iq.es], deg, bopt);
            local_operators<Mesh> lof(msh, elems[iq.ef], deg, bopt);
            dmat<T> I = dmat<T>::Zero(DIM*los.nc, lof.nc);
            for (size_t e = 0; e < DIM; e++) {
                dvec<T> we(iq.w.size());
                for (Eigen::Index q = 0; q < iq.w.size(); q++)
                    we(q) = iq.w(q) * iq.ns[q](e);
                dmat<T> P = iq.Cs.transpose() * we.asDiagonal() * iq.Cf;
                for (Eigen::Index b = 0; b < P.rows(); b++)
                    I.row(DIM*b + e) += P.row(b);
            }
            size_t rs = cell_off[iq.es] + dual_len[iq.es];   // rows of v_T / u_T
            size_t rf = cell_off[iq.ef] + dual_len[iq.ef];   // rows of p_T / phi_T
            auto& tri = first_order ? tTT : tC;
            for (Eigen::Index i = 0; i < I.rows(); i++)
                for (Eigen::Index j = 0; j < I.cols(); j++) {
                    tri.emplace_back(rs + i, rf + j, -I(i,j));
                    tri.emplace_back(rf + j, rs + i, I(i,j));
                }
        }

        M.resize(NT, NT);     M.setFromTriplets(tM.begin(), tM.end());
        KTT.resize(NT, NT);   KTT.setFromTriplets(tTT.begin(), tTT.end());
        KTF.resize(NT, NF);   KTF.setFromTriplets(tTF.begin(), tTF.end());
        KFT.resize(NF, NT);   KFT.setFromTriplets(tFT.begin(), tFT.end());
        KFF.resize(NF, NF);   KFF.setFromTriplets(tFF.begin(), tFF.end());
        KFFi.resize(NF, NF);  KFFi.setFromTriplets(tFFi.begin(), tFFi.end());
        C.resize(NT, NT);     C.setFromTriplets(tC.begin(), tC.end());
        DFF.resize(NF, NF);   DFF.setFromTriplets(tD.begin(), tD.end());
        tM.clear(); tTT.clear(); tTF.clear(); tFT.clear(); tFF.clear(); tC.clear(); tD.clear(); tFFi.clear();

        /* matrix-free blocks of the classes */
        classes.clear();
        NT_reg = 0;
        if (mf()) {
            size_t e = 0;
            while (e < elems.size() && cls[e] >= 0) {
                class_blocks cb;
                cb.e0 = e;
                cb.off = cell_off[e];
                cb.nc = cell_len[e];
                const auto& ld = *cache[cls[e]];
                dmat<T> K = ld.K;
                if (!first_order)
                    K += ld.stab;
                size_t nloc = K.rows();
                size_t nr = first_order ? cb.nc : cb.nc - dual_len[e];   // rows of the cell unknowns in K
                cb.nf = nloc - nr;
                /* second order: K has the primal unknowns only, as the cell block */
                cb.Ktt = K.topLeftCorner(nr, nr);
                cb.Ktf = K.topRightCorner(nr, cb.nf);
                cb.Kft = K.bottomLeftCorner(cb.nf, nr);
                if (!first_order)
                    cb.Kff = K.bottomRightCorner(cb.nf, cb.nf);
                cb.Mm  = ld.M;
                cb.Mi  = ld.M.inverse();
                if (first_order) {
                    cb.D = -cb.Mi * cb.Ktt;
                    cb.E = -cb.Mi * cb.Ktf;
                }
                else
                    cb.Ai = (cb.Ktt + cb.Mm).inverse();
                long c = cls[e];
                while (e < elems.size() && cls[e] == c) {
                    auto m = maps[e];
                    for (size_t i = 0; i < cb.nf; i++) {
                        long g = m[cb.nc + i];
                        cb.face.push_back(g < 0 ? -1 : g - long(NT));
                    }
                    cb.ne++;
                    e++;
                }
                NT_reg = cell_off[e - 1] + cell_len[e - 1];
                /* scatter by face unknown */
                {
                    std::vector<std::pair<long, size_t>> gi;
                    for (size_t t = 0; t < cb.face.size(); t++)
                        if (cb.face[t] >= 0)
                            gi.emplace_back(cb.face[t], t);
                    std::sort(gi.begin(), gi.end());
                    cb.sc_ptr.push_back(0);
                    for (size_t n = 0; n < gi.size(); n++) {
                        if (n == 0 || gi[n].first != gi[n-1].first) {
                            if (n > 0)
                                cb.sc_ptr.push_back(n);
                            cb.sc_g.push_back(gi[n].first);
                        }
                        cb.sc_idx.push_back(gi[n].second);
                    }
                    cb.sc_ptr.push_back(gi.size());
                }
                classes.push_back(std::move(cb));
            }
            /* inverse of the mass of the other elements */
            std::vector<std::vector<size_t>> irr;
            for (auto& g : mass_groups)
                if (g.front() >= NT_reg)
                    irr.push_back(g);
            Minv_irr = group_inverse(M, irr);
            size_t ni = NT - NT_reg;
            KTTi  = KTT.bottomRightCorner(ni, ni);
            KTFi  = KTF.bottomRows(ni);
            KFTi  = KFT.rightCols(ni);
            Mi_   = M.bottomRightCorner(ni, ni);
            Minvi = Minv_irr.bottomRightCorner(ni, ni);
            size_t nreg = 0;
            for (auto& cb : classes)
                nreg += cb.ne;
            std::cout << "         matrix-free: " << classes.size() << " classes of regular elements (" << nreg
                      << " of " << elems.size() << " elements)" << std::endl;
        }
        else
            Minv_irr = group_inverse(M, mass_groups);

        build_element_quadratures();
    }

    /***********************************************************************/
    /*        PRODUCTS (MATRIX-FREE FOR THE REGULAR ELEMENTS)              */
    /***********************************************************************/

    using cmap_t = Eigen::Map<const dmat<T>>;
    using map_t  = Eigen::Map<dmat<T>>;

    /* gather the face unknowns y of the elements of a class: nf x ne */
    void gather_faces(const class_blocks& cb, const dvec<T>& y, dmat<T>& Y) const {
        Y.resize(cb.nf, cb.ne);
        T* d = Y.data();
        const long* f = cb.face.data();
        const T* yy = y.data();
        long n = long(cb.nf * cb.ne);
        #pragma omp parallel for schedule(static)
        for (long t = 0; t < n; t++)
            d[t] = f[t] < 0 ? T(0) : yy[f[t]];
    }

    dmat<T> gather_faces(const class_blocks& cb, const dvec<T>& y) const {
        dmat<T> Y;
        gather_faces(cb, y, Y);
        return Y;
    }

    /* y += Y summed by face unknown (parallel over the face unknowns) */
    void scatter_faces(const class_blocks& cb, const dmat<T>& Y, dvec<T>& y) const {
        const T* d = Y.data();
        T* yy = y.data();
        long ng = long(cb.sc_g.size());
        #pragma omp parallel for schedule(static)
        for (long n = 0; n < ng; n++) {
            T acc = 0;
            for (size_t m = cb.sc_ptr[n]; m < cb.sc_ptr[n+1]; m++)
                acc += d[cb.sc_idx[m]];
            yy[cb.sc_g[n]] += acc;
        }
    }

    /* second order: y = KFF x (matrix-free for the regular elements, if
     * faster than the assembled KFF, see tune_KFF) */
    bool kff_mf = true;
    bool kff_by_blocks() const { return mf() && kff_mf; }
    void apply_KFF(const dvec<T>& x, dvec<T>& y) const {
        if (!kff_by_blocks()) {
            if (KFF_rm.size() > 0)
                y.noalias() = KFF_rm * x;
            else
                y.noalias() = KFF * x;
            return;
        }
        y.noalias() = KFFi * x;
        for (auto& cb : classes) {
            gather_faces(cb, x, cb.buf_in);
            cb.buf_out.resize(cb.nf, cb.ne);
            cb.buf_out.noalias() = cb.Kff * cb.buf_in;
            scatter_faces(cb, cb.buf_out, y);
        }
    }

    /* Choice of the product by KFF: by blocks or assembled, the faster one
     * (small blocks and many irregular elements favour the assembled one) */
    void tune_KFF() {
        KFF_rm = KFF;
        if (!mf())
            return;
        if (classes.empty()) {
            kff_mf = false;
            return;
        }
        dvec<T> x = dvec<T>::Random(NF), y(NF);
        auto time = [&](bool m) {
            kff_mf = m;
            apply_KFF(x, y);
            auto t0 = std::chrono::steady_clock::now();
            for (int i = 0; i < 5; i++)
                apply_KFF(x, y);
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        };
        double t_mf = time(true), t_as = time(false);
        kff_mf = t_mf < t_as;
        if (kff_mf)
            KFF_rm = sparse_rm<T>();
        std::cout << "         product by KFF: " << (kff_mf ? "by blocks" : "assembled") << " (" << t_mf/5 << " / "
                  << t_as/5 << " s)" << std::endl;
    }

    /* rows of the cell unknowns of K in the cell unknowns (second order: no
     * dual unknowns) */
    size_t class_rows(const class_blocks& cb) const { return cb.Ktt.rows(); }

    size_t ni() const { return NT - NT_reg; }

    dvec<T> apply_KFT(const dvec<T>& x) const {
        if (!mf())
            return KFT * x;
        dvec<T> r = KFTi * x.tail(ni());
        for (auto& cb : classes) {
            cmap_t X(x.data() + cb.off, cb.nc, cb.ne);
            cb.buf_out.resize(cb.nf, cb.ne);
            cb.buf_out.noalias() = cb.Kft * X;
            scatter_faces(cb, cb.buf_out, r);
        }
        return r;
    }

    dvec<T> apply_KTF(const dvec<T>& y) const {
        if (!mf())
            return KTF * y;
        dvec<T> r(NT);
        r.tail(ni()) = KTFi * y;
        for (auto& cb : classes) {
            map_t R(r.data() + cb.off, cb.nc, cb.ne);
            gather_faces(cb, y, cb.buf_in);
            R.noalias() = cb.Ktf * cb.buf_in;
        }
        return r;
    }

    dvec<T> apply_KTT(const dvec<T>& x) const {
        if (!mf())
            return KTT * x;
        dvec<T> r(NT);
        r.tail(ni()) = KTTi * x.tail(ni());
        for (auto& cb : classes) {
            cmap_t X(x.data() + cb.off, cb.nc, cb.ne);
            map_t R(r.data() + cb.off, cb.nc, cb.ne);
            R.noalias() = cb.Ktt * X;
        }
        return r;
    }

    dvec<T> apply_M(const dvec<T>& x) const {
        if (!mf())
            return M * x;
        dvec<T> r(NT);
        r.tail(ni()) = Mi_ * x.tail(ni());
        for (auto& cb : classes) {
            cmap_t X(x.data() + cb.off, cb.nc, cb.ne);
            map_t R(r.data() + cb.off, cb.nc, cb.ne);
            R.noalias() = cb.Mm * X;
        }
        return r;
    }

    dvec<T> apply_Minv(const dvec<T>& x) const {
        if (!mf())
            return Minv_irr * x;
        dvec<T> r(NT);
        r.tail(ni()) = Minvi * x.tail(ni());
        for (auto& cb : classes) {
            cmap_t X(x.data() + cb.off, cb.nc, cb.ne);
            map_t R(r.data() + cb.off, cb.nc, cb.ne);
            R.noalias() = cb.Mi * X;
        }
        return r;
    }

    /* first order: B x = -M^-1 (KTT x - KTF y), y = KFF^-1 KFT x the face
     * unknowns (given); fused blocks D, E for the regular elements */
    dvec<T> apply_B(const dvec<T>& x, const dvec<T>& y) const {
        if (!mf())
            return -(Minv_irr * (KTT * x - KTF * y));
        dvec<T> r(NT);
        r.tail(ni()) = -(Minvi * (KTTi * x.tail(ni()) - KTFi * y));
        for (auto& cb : classes) {
            cmap_t X(x.data() + cb.off, cb.nc, cb.ne);
            map_t R(r.data() + cb.off, cb.nc, cb.ne);
            R.noalias() = cb.D * X;
            gather_faces(cb, y, cb.buf_in);
            R.noalias() -= cb.E * cb.buf_in;
        }
        return r;
    }

    /* Groups of the cell unknowns coupled by M + dt/2 C or by the mass:
     * elements connected through the interface pieces of their cut cells
     * and the clusters of the polynomial extension; in matrix-free mode, the
     * regular elements (single elements) are left out */
    std::vector<std::vector<size_t>> coupled_groups() const {
        std::vector<size_t> parent(elems.size());
        std::iota(parent.begin(), parent.end(), 0);
        std::function<size_t(size_t)> find = [&](size_t c) { return parent[c] == c ? c : parent[c] = find(parent[c]); };
        for (auto& iq : iquad)
            parent[find(iq.es)] = find(iq.ef);
        for (size_t e = 0; e < elems.size(); e++)
            if (elems[e].partner >= 0)
                parent[find(e)] = find(elems[e].partner);
        std::map<size_t, std::vector<size_t>> comp;
        for (size_t e = 0; e < elems.size(); e++) {
            if (mf() && cls[e] >= 0)
                continue;
            for (size_t i = 0; i < cell_len[e]; i++)
                comp[find(e)].push_back(cell_off[e] + i);
        }
        std::vector<std::vector<size_t>> ret;
        for (auto& c : comp)
            ret.push_back(std::move(c.second));
        return ret;
    }

    /* (M + dt/2 C)^-1 of the leapfrog scheme */
    struct leapfrog_inverse {
        const wave_system& sys;
        sparse_rm<T> Ainv;
        leapfrog_inverse(const wave_system& s, T dt) : sys(s) {
            sparse<T> A = sys.M + (0.5*dt) * sys.C;
            Ainv = group_inverse(A, sys.coupled_groups());
        }
        dvec<T> apply(const dvec<T>& r) const {
            dvec<T> x = Ainv * r;
            for (auto& cb : sys.classes) {
                cmap_t R(r.data() + cb.off, cb.nc, cb.ne);
                map_t X(x.data() + cb.off, cb.nc, cb.ne);
                X.noalias() = cb.Mi * R;
            }
            return x;
        }
    };

    /* Solver of (K + M) [x; xf] = [b; 0] (Ritz projection with mass shift),
     * by elimination of the cell unknowns: direct on the faces, or
     * preconditioned conjugate gradient (matrix-free mode or iterative face
     * solvers) */
    struct ritz_solver {
        const wave_system& sys;
        sparse<T> Ainv_irr, AiKtf, Pinv;
        bool iterative;
#ifdef HAVE_INTEL_MKL
        Eigen::PardisoLLT<sparse<T>> direct;
#else
        Eigen::SimplicialLDLT<sparse<T>> direct;
#endif
        ritz_solver(const wave_system& s, bool iter) : sys(s), iterative(iter) {
            sparse<T> Att = sys.KTT + sys.M;
            std::vector<std::vector<size_t>> irr;
            for (auto& g : sys.mass_groups)
                if (g.front() >= sys.NT_reg)
                    irr.push_back(g);
            Ainv_irr = group_inverse(Att, irr);
            if (iterative)
                Pinv = group_inverse(block_diagonal(sys.KFF, sys.piece_off, sys.piece_len),
                                     contiguous_groups(sys.piece_off, sys.piece_len));
            else {
                AiKtf = Ainv_irr * sys.KTF;
                sparse<T> Sf = sys.KFF - sys.KFT * AiKtf;
                /* regular elements: local condensation - Kft (Ktt + M)^-1 Ktf */
                std::vector<Eigen::Triplet<T>> tr;
                for (auto& cb : sys.classes) {
                    dmat<T> L = cb.Kft * cb.Ai * cb.Ktf;
                    for (size_t j = 0; j < cb.ne; j++)
                        for (size_t a = 0; a < cb.nf; a++) {
                            long ga = cb.face[j*cb.nf + a];
                            if (ga < 0)
                                continue;
                            for (size_t b = 0; b < cb.nf; b++) {
                                long gb = cb.face[j*cb.nf + b];
                                if (gb >= 0 && L(a,b) != T(0))
                                    tr.emplace_back(ga, gb, -L(a,b));
                            }
                        }
                }
                if (!tr.empty()) {
                    sparse<T> Sr(sys.NF, sys.NF);
                    Sr.setFromTriplets(tr.begin(), tr.end());
                    Sf += Sr;
                }
                direct.compute(Sf);
                if (direct.info() != Eigen::Success)
                    throw std::runtime_error("factorization of the condensed K + M failed");
            }
        }
        dvec<T> Ainv(const dvec<T>& r) const {
            dvec<T> x = Ainv_irr * r;
            for (auto& cb : sys.classes) {
                cmap_t R(r.data() + cb.off, cb.nc, cb.ne);
                map_t X(x.data() + cb.off, cb.nc, cb.ne);
                X.noalias() = cb.Ai * R;
            }
            return x;
        }
        dvec<T> solve(const dvec<T>& b) const {
            dvec<T> Aib = Ainv(b);
            dvec<T> rf = -sys.apply_KFT(Aib);
            dvec<T> xf;
            if (iterative) {
                xf = dvec<T>::Zero(sys.NF);
                auto Sf = [&](const dvec<T>& y) -> dvec<T> { return sys.KFF * y - sys.apply_KFT(Ainv(sys.apply_KTF(y))); };
                pcg_solve(Sf, [&](const dvec<T>& v) -> dvec<T> { return Pinv * v; }, rf, xf);
            }
            else
                xf = direct.solve(rf);
            return Aib - Ainv(sys.apply_KTF(xf));
        }
        template<typename A, typename P>
        static void pcg_solve(const A& apply, const P& precond, const dvec<T>& b, dvec<T>& x) {
            dvec<T> r = b - apply(x), z = precond(r), p = z;
            T rz = r.dot(z), bn = b.norm();
            if (bn == T(0))
                return;
            for (size_t it = 0; it < 50000; it++) {
                dvec<T> q = apply(p);
                T alpha = rz / p.dot(q);
                x += alpha * p;
                r -= alpha * q;
                if (r.norm() <= T(1e-14) * bn)
                    return;
                z = precond(r);
                T rz1 = r.dot(z);
                p = z + (rz1 / rz) * p;
                rz = rz1;
            }
        }
    };


    /* Largest eigenvalue mu of A_rec,FF x = mu (c/h) sigma*_FF x on the
     * face unknowns of the local map (those with sigma* > 0): the splitting
     * converges if gamma > gamma* (Steins, Ern, Jamond, Drui) */
    T critical_weight(size_t e, const dmat<T>& A, const dmat<T>& S, const std::vector<long>& map) const {
        std::vector<size_t> idx;
        for (size_t i = 0; i < map.size(); i++)
            if ((map[i] >= long(NT) || map[i] < 0) && S(i,i) > T(0))   // faces, also on the boundary
                idx.push_back(i);
        if (idx.empty())
            return 0;
        dmat<T> Af(idx.size(), idx.size()), Sf(idx.size(), idx.size());
        for (size_t i = 0; i < idx.size(); i++)
            for (size_t j = 0; j < idx.size(); j++) {
                Af(i,j) = A(idx[i], idx[j]);
                Sf(i,j) = S(idx[i], idx[j]);
            }
        const auto& E = elems[e];
        T c = (E.med == medium::fluid) ? 1.0/mat.rho_f : 2.0*mat.mu();
        Sf *= c / E.h;
        Eigen::GeneralizedSelfAdjointEigenSolver<dmat<T>> es(Af, Sf, Eigen::EigenvaluesOnly);
        return es.eigenvalues().maxCoeff();
    }

    /* Cut cells: solid and fluid elements and quadrature of the interface */
    void build_interface_quadratures() {
        iquad.clear();
        std::map<size_t, std::pair<long, long>> sides;   // cut cell -> (solid, fluid) elements
        for (size_t e = 0; e < elems.size(); e++)
            for (auto c : elems[e].cut_members) {
                auto& s = sides.emplace(c, std::make_pair(-1L, -1L)).first->second;
                if (elems[e].med == medium::solid) s.first = e; else s.second = e;
            }
        for (auto& cs : sides) {
            if (cs.second.first < 0 || cs.second.second < 0)
                throw std::logic_error("cut cell without solid or fluid element");
            interface_quad<T,DIM> iq;
            iq.es = cs.second.first;
            iq.ef = cs.second.second;
            auto cl = msh[cs.first];
            size_t qdeg = 2*deg.kc + 2;
            auto qps = disk::integrate_interface(msh, cl, qdeg, disk::location::IN_NEGATIVE_SIDE);
            auto nrm = disk::interface_normals(msh, cl, qdeg);
            T sgn = opts.solid_negative ? T(1) : T(-1);
            iq.w = quadrature_weights(qps);
            for (size_t q = 0; q < qps.size(); q++) {
                iq.pts.push_back(qps[q].point());
                iq.ns.push_back(sgn * nrm[q]);
            }
            disk::cut_scalar_basis<Mesh> cbs(elems[iq.es].frame, deg.kc), cbf(elems[iq.ef].frame, deg.kc);
            iq.Cs = basis_values(cbs, qps);
            iq.Cf = basis_values(cbf, qps);
            iquad.push_back(std::move(iq));
        }
    }

    void build_element_quadratures() {
        equad.resize(elems.size());
        for (size_t e = 0; e < elems.size(); e++) {
            auto qps = element_quadrature(msh, elems[e], 2*deg.kc + 2);
            auto& eq = equad[e];
            eq.w = quadrature_weights(qps);
            eq.pts.clear();
            for (auto& qp : qps)
                eq.pts.push_back(qp.point());
            disk::cut_scalar_basis<Mesh> cb(elems[e].frame, deg.kc), db(elems[e].frame, deg.kd);
            eq.C = basis_values(cb, qps);
            eq.D = basis_values(db, qps);
        }
    }

    /***********************************************************************/
    /*                      LOADS AND PROJECTIONS                          */
    /***********************************************************************/

    /* Load vector at time t of the manufactured solution: sources in the
     * primal rows and jumps on the interface */
    template<typename Sol>
    vector_type load(const Sol& sol, T t) const {
        vector_type F = vector_type::Zero(NT);
        for (size_t e = 0; e < elems.size(); e++) {
            const auto& eq = equad[e];
            size_t r = cell_off[e] + dual_len[e];
            if (elems[e].med == medium::fluid) {
                dvec<T> wf(eq.w.size());
                for (size_t q = 0; q < eq.pts.size(); q++)
                    wf(q) = eq.w(q) * sol.g(eq.pts[q], t);
                F.segment(r, eq.C.cols()) += eq.C.transpose() * wf;
            }
            else {
                dmat<T> wf(eq.w.size(), DIM);
                for (size_t q = 0; q < eq.pts.size(); q++)
                    wf.row(q) = eq.w(q) * sol.f(eq.pts[q], t).transpose();
                dmat<T> P = eq.C.transpose() * wf;   // nc x DIM
                for (Eigen::Index b = 0; b < P.rows(); b++)
                    for (size_t d = 0; d < DIM; d++)
                        F(r + DIM*b + d) += P(b, d);
            }
        }
        for (auto& iq : iquad) {
            size_t rs = cell_off[iq.es] + dual_len[iq.es];
            size_t rf = cell_off[iq.ef] + dual_len[iq.ef];
            dmat<T> gs(iq.w.size(), DIM);
            dvec<T> gv(iq.w.size());
            for (size_t q = 0; q < iq.pts.size(); q++) {
                gs.row(q) = iq.w(q) * sol.g_sigma(iq.pts[q], iq.ns[q], t).transpose();
                gv(q) = iq.w(q) * sol.g_v(iq.pts[q], iq.ns[q], t);
            }
            dmat<T> P = iq.Cs.transpose() * gs;
            for (Eigen::Index b = 0; b < P.rows(); b++)
                for (size_t d = 0; d < DIM; d++)
                    F(rs + DIM*b + d) += P(b, d);
            F.segment(rf, iq.Cf.cols()) += iq.Cf.transpose() * gv;
        }
        return F;
    }

    /* L2 projection of the fields on the cell unknowns: scalar s (fluid
     * primal), vector v (solid primal), and in the first-order formulation
     * vector qv (fluid dual) and matrix sm (solid dual). */
    template<typename FS, typename FV, typename FQ, typename FSig>
    vector_type project(const FS& s, const FV& v, const FQ& qv, const FSig& sm) const {
        vector_type x = vector_type::Zero(NT);
        auto Es = symmetric_basis<T, DIM>();
        for (size_t e = 0; e < elems.size(); e++) {
            const auto& eq = equad[e];
            size_t nq = eq.pts.size(), nc = eq.C.cols(), nd = eq.D.cols();
            dmat<T> Mc = eq.C.transpose() * eq.w.asDiagonal() * eq.C;
            Eigen::LDLT<dmat<T>> lc(Mc);
            size_t r = cell_off[e] + dual_len[e];
            if (elems[e].med == medium::fluid) {
                dvec<T> f(nq);
                for (size_t q = 0; q < nq; q++)
                    f(q) = eq.w(q) * s(eq.pts[q]);
                x.segment(r, nc) = lc.solve(eq.C.transpose() * f);
            }
            else {
                dmat<T> f(nq, DIM);
                for (size_t q = 0; q < nq; q++)
                    f.row(q) = eq.w(q) * v(eq.pts[q]).transpose();
                dmat<T> P = lc.solve(eq.C.transpose() * f);
                for (size_t b = 0; b < nc; b++)
                    for (size_t d = 0; d < DIM; d++)
                        x(r + DIM*b + d) = P(b, d);
            }
            if (!first_order)
                continue;
            dmat<T> Md = eq.D.transpose() * eq.w.asDiagonal() * eq.D;
            Eigen::LDLT<dmat<T>> ld(Md);
            size_t r0 = cell_off[e];
            if (elems[e].med == medium::fluid) {
                dmat<T> f(nq, DIM);
                for (size_t q = 0; q < nq; q++)
                    f.row(q) = eq.w(q) * qv(eq.pts[q]).transpose();
                dmat<T> P = ld.solve(eq.D.transpose() * f);
                for (size_t a = 0; a < nd; a++)
                    for (size_t d = 0; d < DIM; d++)
                        x(r0 + DIM*a + d) = P(a, d);
            }
            else {
                dmat<T> f(nq, NSYM);
                for (size_t q = 0; q < nq; q++) {
                    auto S = sm(eq.pts[q]);
                    for (size_t c = 0; c < NSYM; c++)
                        f(q, c) = eq.w(q) * (S.cwiseProduct(Es[c])).sum();
                }
                dmat<T> P = ld.solve(eq.D.transpose() * f);
                for (size_t a = 0; a < nd; a++)
                    for (size_t c = 0; c < NSYM; c++)
                        x(r0 + NSYM*a + c) = P(a, c);
            }
        }
        return x;
    }

    /***********************************************************************/
    /*                               ERRORS                                */
    /***********************************************************************/

    /* L2 errors of the cell unknowns x: fluid primal, fluid dual, solid
     * primal, solid dual (first order) or the primal unknowns and their
     * time derivatives xt (second order, dual entries = time derivatives) */
    struct field_errors {
        T fluid_primal = 0, fluid_dual = 0, solid_primal = 0, solid_dual = 0;
    };

    template<typename FS, typename FV, typename FQ, typename FSig>
    field_errors errors(const vector_type& x, const FS& s, const FV& v, const FQ& qv, const FSig& sm) const {
        field_errors err;
        std::vector<std::pair<T, size_t>> worst;   // debug: largest primal errors (UWAVE_DEBUG)
        bool dbg = std::getenv("UWAVE_DEBUG") != nullptr;
        auto Es = symmetric_basis<T, DIM>();
        for (size_t e = 0; e < elems.size(); e++) {
            const auto& eq = equad[e];
            size_t nq = eq.pts.size(), nc = eq.C.cols(), nd = eq.D.cols();
            size_t r = cell_off[e] + dual_len[e], r0 = cell_off[e];
            T before = err.fluid_primal + err.solid_primal;
            if (elems[e].med == medium::fluid) {
                dvec<T> ph = eq.C * x.segment(r, nc);
                for (size_t q = 0; q < nq; q++) {
                    T d = s(eq.pts[q]) - ph(q);
                    err.fluid_primal += eq.w(q) * d * d;
                }
                if (first_order) {
                    for (size_t q = 0; q < nq; q++) {
                        Eigen::Matrix<T,DIM,1> qh = Eigen::Matrix<T,DIM,1>::Zero();
                        for (size_t a = 0; a < nd; a++)
                            for (size_t d = 0; d < DIM; d++)
                                qh(d) += eq.D(q, a) * x(r0 + DIM*a + d);
                        err.fluid_dual += eq.w(q) * (qv(eq.pts[q]) - qh).squaredNorm();
                    }
                }
            }
            else {
                for (size_t q = 0; q < nq; q++) {
                    Eigen::Matrix<T,DIM,1> vh = Eigen::Matrix<T,DIM,1>::Zero();
                    for (size_t b = 0; b < nc; b++)
                        for (size_t d = 0; d < DIM; d++)
                            vh(d) += eq.C(q, b) * x(r + DIM*b + d);
                    err.solid_primal += eq.w(q) * (v(eq.pts[q]) - vh).squaredNorm();
                    if (first_order) {
                        Eigen::Matrix<T,DIM,DIM> sh = Eigen::Matrix<T,DIM,DIM>::Zero();
                        for (size_t a = 0; a < nd; a++)
                            for (size_t c = 0; c < NSYM; c++)
                                sh += eq.D(q, a) * x(r0 + NSYM*a + c) * Es[c];
                        err.solid_dual += eq.w(q) * (sm(eq.pts[q]) - sh).squaredNorm();
                    }
                }
            }
            if (dbg)
                worst.push_back(std::make_pair(err.fluid_primal + err.solid_primal - before, e));
        }
        if (dbg) {
            std::sort(worst.rbegin(), worst.rend());
            for (size_t i = 0; i < std::min<size_t>(8, worst.size()); i++) {
                const auto& E = elems[worst[i].second];
                auto bar = barycenter(msh, msh[E.members[0]]);
                std::cout << "         element " << worst[i].second << (E.med == medium::fluid ? " fluid" : " solid")
                          << " err^2 " << worst[i].first << " members " << E.members.size() << " cut "
                          << E.cut_members.size() << " measure/h^d " << E.measure/std::pow(E.h/std::sqrt(T(DIM)), DIM)
                          << " faces " << E.faces.size() << " at " << bar << std::endl;
            }
        }
        err.fluid_primal = std::sqrt(err.fluid_primal);
        err.fluid_dual   = std::sqrt(err.fluid_dual);
        err.solid_primal = std::sqrt(err.solid_primal);
        err.solid_dual   = std::sqrt(err.solid_dual);
        return err;
    }
};

} // namespace uwave
