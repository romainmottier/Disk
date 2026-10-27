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
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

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
    size_t                                  es = 0;  // solid element (first solid)
    long                                    ef = -1; // fluid element (second solid, problem solid2; -1: void, free)
    size_t                                  cell;    // cut cell
    std::vector<disk::point<T,DIM>>         pts;
    dvec<T>                                 w;
    std::vector<Eigen::Matrix<T,DIM,1>>     ns;      // normal pointing out of the solid
    dmat<T>                                 Cs, Cf;  // cell basis values of the solid and fluid elements
    T                                       fs = 0, ff = 0; // relative measures of the two sides in the cut cell
};

template<disk::CutMesh Mesh>
class wave_system {

public:
    using T = typename Mesh::coordinate_type;
    static const size_t DIM = Mesh::dimension;
    static const size_t NSYM = sym_size<DIM>();
    using point_type = typename Mesh::point_type;
    using vector_type = dvec<T>;
    using scalar_type = T;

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
    /* first order, upwind coupling of the cut cells (no interface unknown) */
    bool                                    upwind = false;

    /* matrices */
    sparse<T>   M, KTT, KTF, KFT, KFF, C;
    sparse<T>   DFF;                    // second order: block-diagonal part gamma sigma* of KFF (splitting)
    std::vector<T> gamma_star;          // second order: critical weight of each element
    std::vector<bool> dependent_piece;  // pieces of faces whose block of the splitting is that of KFF: faces
                                        // of the ill-cut subcells (polynomial extension, split_dep) and of the
                                        // elements whose weight is below their critical weight (gamma_cut)
    bool capped = false;                // some weights below the critical weights (gamma_cut)

    /* factor of the blocks of KFF in the splitting (0: none) */
    T split_factor() const {
        if (opts.split_dep > 0)
            return opts.split_dep;
        return capped ? T(2) : T(0);
    }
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
        upwind = first_order && opts.coupling == "upwind";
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
        return E.members.size() == 1 && E.cut_members.empty() && !E.ill_cut && E.partner < 0 && E.dependents.empty()
            && E.mass_dependents.empty();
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
            key.push_back(elems[e].med == medium::solid ? 1 + elems[e].mat : 0);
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
            for (auto& dep : E.mass_dependents)
                dep = inv[dep];
            for (auto& dep : E.dependents)
                dep = inv[dep];
        }
        elems = std::move(sorted);
    }

    size_t ncomp(medium md) const { return md == medium::solid ? DIM : 1; }

    /* material of the element e (solid: its own, problem solid2) */
    materials<T> matof(size_t e) const { return elems[e].med == medium::solid ? mat.solid(elems[e].mat) : mat; }
    /* medium class: 0 fluid, 1 solid, 2 second solid */
    int mclass(size_t e) const { return elems[e].med == medium::solid ? 1 + elems[e].mat : 0; }

    /* Global numbering of the cell and face unknowns */
    void number() {
        size_t nc  = disk::cut_scalar_basis<Mesh>::size(deg.kc);
        size_t nd  = disk::cut_scalar_basis<Mesh>::size(deg.kd);
        size_t fbs = disk::cut_face_basis<Mesh>::size(deg.kf);
        NT = 0;
        for (auto& E : elems) {
            size_t dl = 0;
            if (first_order && !(E.ill_cut && opts.ext_mass == "cluster"))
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
        const auto m = matof(e);
        if (first_order) {
            T w = (E.med == medium::fluid) ? opts.eta_f / (m.rho_f * m.c_f) : opts.eta_s * m.rho_s * m.cs;
            return opts.stab_h ? w / E.h : w;
        }
        T c = (E.med == medium::fluid) ? 1.0/m.rho_f : 2.0*m.mu();
        if (opts.dep_h_own && E.ill_cut)
            return gamma_elem[e] * c / (E.h * std::pow(fraction(e), T(1) / DIM));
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

    /* Weight of the mass stabilization of the ill-cut subcells (--eta-M x < 0:
     * -x (k+1)^2, e.g. -5: eta_N / 4 for eta_N = 20 (k+1)^2, the defect of the
     * dependents then oscillating at the frequency 2 c_P / h) */
    T eta_M() const {
        if (opts.eta_M >= 0)
            return opts.eta_M;
        return -opts.eta_M * (deg.kf + 1) * (deg.kf + 1);
    }

    /* Weight of s^N and of the mass stabilization */
    T eta_N() const {
        T k2 = (deg.kf + 1) * (deg.kf + 1);
        if (!opts.eta_N_set)
            return first_order ? T(1) : 20 * k2;
        if (opts.eta_N >= 0)
            return opts.eta_N;
        return first_order ? -opts.eta_N : -opts.eta_N * k2;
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

    /* CFL debugging (UWAVE_MODE): local terms of the energy and of the mass,
     * to split the Rayleigh quotient of the dominant mode by element and by
     * term (0 reconstruction, 1 stabilization, 2 s^N, 3 mass, 4 mass
     * stabilization of the extension, 5 mass stabilization of the small
     * elements) */
    struct debug_term {
        size_t e;
        int type;
        dmat<T> L;
        std::vector<long> map;
    };
    std::vector<debug_term> dbg_terms;
    bool dbg_on = std::getenv("UWAVE_MODE") != nullptr;
    std::vector<bool> dbg_keep;   // elements whose local terms are kept (empty: all)
    std::vector<std::vector<size_t>> adapt_partition;   // (merged) patches of the last adaptation
    void dbg_add(size_t e, int type, const dmat<T>& L, const std::vector<long>& map) {
        if (dbg_on && (dbg_keep.empty() || dbg_keep[e]))
            dbg_terms.push_back({e, type, L, map});
    }

    /* Matrices and element data for the analysis of the mass (UWAVE_EXPORT) */
    void export_matrices(const std::string& dir, const std::vector<Eigen::Triplet<T>>& tMN,
                         const std::vector<Eigen::Triplet<T>>& tMC,
                         const std::vector<Eigen::Triplet<T>>& tSN,
                         const std::vector<Eigen::Triplet<T>>& tMT) const {
        if (mf())
            throw std::invalid_argument("UWAVE_EXPORT: --matrix-free 0 needed");
        auto write = [&](const std::string& name, const sparse<T>& A) {
            std::ofstream f(dir + "/" + name + ".mtx");
            f << "%%MatrixMarket matrix coordinate real general\n" << A.rows() << " " << A.cols() << " "
              << A.nonZeros() << "\n" << std::setprecision(17);
            for (int c = 0; c < A.outerSize(); c++)
                for (typename sparse<T>::InnerIterator it(A, c); it; ++it)
                    f << it.row() + 1 << " " << it.col() + 1 << " " << it.value() << "\n";
        };
        sparse<T> MN(NT, NT), MC(NT, NT), SN(NT, NT), MT(NT, NT);
        MT.setFromTriplets(tMT.begin(), tMT.end());
        MN.setFromTriplets(tMN.begin(), tMN.end());
        MC.setFromTriplets(tMC.begin(), tMC.end());
        SN.setFromTriplets(tSN.begin(), tSN.end());
        write("M", M); write("KTT", KTT); write("KTF", KTF); write("KFT", KFT); write("KFF", KFF);
        write("C", C); write("MN", MN); write("MC", MC); write("SN", SN); write("MT", MT);
        std::ofstream f(dir + "/elements.txt");
        f << std::setprecision(17) << "# NT " << NT << " NF " << NF << " first_order " << first_order
          << " eta_M " << eta_M() << " eta_N " << eta_N() << " eta_M_thin " << opts.eta_M_thin << "\n"
          << "# e cell_off cell_len dual_len ill_cut partner solid mat frac h ndeps nmassdeps regular cx cy\n";
        for (size_t e = 0; e < elems.size(); e++) {
            const auto& E = elems[e];
            T cellm = 0;
            for (auto c : E.members)
                cellm += measure(msh, msh[c]);
            auto bc = barycenter(msh, msh[E.members[0]]);
            f << e << " " << cell_off[e] << " " << cell_len[e] << " " << dual_len[e] << " " << E.ill_cut << " "
              << E.partner << " " << (E.med == medium::solid) << " " << E.mat << " " << E.measure / cellm << " "
              << E.h << " " << E.dependents.size() << " " << E.mass_dependents.size() << " " << (cls[e] >= 0)
              << " " << bc.x() << " " << bc.y() << "\n";
        }
        std::cout << "         matrices written to " << dir << std::endl;
    }

    /* Second order, spectral adaptation of the weights (--cfl-adapt, adapt_cfl):
     * factors of the weights of the mass stabilizations of each element
     * (mass_scale, applied to the ties of which it is the partner or the fat
     * neighbor) and of the stabilization of the cut elements (gamma_scale) */
    std::vector<T> mass_scale, gamma_scale;

    /* Elements adjacent through a piece of face (same side), from the geometry */
    std::vector<std::vector<size_t>> piece_elements() const {
        std::vector<std::vector<size_t>> touch(piece_off.size());
        for (size_t e = 0; e < elems.size(); e++)
            for (auto& fm : elems[e].faces)
                if (!msh.is_boundary(fm.first))
                    touch[piece_of.at(piece_key(fm.first, elems[e].side))].push_back(e);
        return touch;
    }

    /* Groups of the cell-cell couplings: clusters (partner and dependents), the
     * two sides of the cut cells, the ties of the mass stabilization */
    std::vector<size_t> coupling_groups() const {
        size_t ne = elems.size();
        std::vector<size_t> par(ne);
        std::iota(par.begin(), par.end(), 0);
        auto find = [&](size_t c) {
            while (par[c] != c)
                c = par[c] = par[par[c]];
            return c;
        };
        auto unite = [&](size_t a, size_t b) {
            a = find(a);
            b = find(b);
            if (a != b)
                par[a] = b;
        };
        for (size_t e = 0; e < ne; e++) {
            for (auto d : elems[e].dependents)
                unite(e, d);
            for (auto d : elems[e].mass_dependents)
                unite(e, d);
        }
        for (auto& iq : iquad)
            if (iq.ef >= 0)
                unite(iq.es, iq.ef);
        std::vector<size_t> root(ne);
        for (size_t e = 0; e < ne; e++)
            root[e] = find(e);
        return root;
    }

    /* Merging rounds of the failing patches of the adaptation (UWAVE_ADAPT_MERGE, default 2) */
    static int merge_rounds() {
        const char* v = std::getenv("UWAVE_ADAPT_MERGE");
        return v ? std::atoi(v) : 2;
    }

    /* Keep the local terms of the irregular elements, of their face neighbors
     * (the patches) and of one more layer per merging round, and of one regular
     * element per class (adapt_cfl) */
    void prepare_adapt() {
        dbg_on = true;
        dbg_keep.assign(elems.size(), false);
        auto touch = piece_elements();
        for (size_t e = 0; e < elems.size(); e++)
            dbg_keep[e] = cls[e] < 0;
        for (int layer = 0; layer < 1 + merge_rounds(); layer++) {
            auto keep = dbg_keep;
            for (auto& t : touch)
                if (std::any_of(t.begin(), t.end(), [&](size_t e) { return dbg_keep[e]; }))
                    for (auto e : t)
                        keep[e] = true;
            dbg_keep = std::move(keep);
        }
        std::vector<bool> seen(n_classes, false);
        for (size_t e = 0; e < elems.size(); e++) {
            if (cls[e] < 0)
                dbg_keep[e] = true;
            else if (!seen[cls[e]]) {
                seen[cls[e]] = true;
                dbg_keep[e] = true;
            }
        }
    }

    /* Spectral adaptation of the weights (second-order formulation; the local
     * terms of the assembly having been kept, prepare_adapt). Each group of the
     * cell-cell couplings that contains cut elements forms a patch with the
     * regular elements sharing a piece of face with it, each regular element
     * being assigned to one patch only. On a patch, the faces internal to it
     * are eliminated and the other ones set to zero, which gives the local
     * problem (S_P(t), M_P(s)), s being the factor of the weights of the mass
     * stabilizations of the group and t that of the weights of the
     * stabilization of its cut elements (and of the penalty of its cut cells);
     * lambda_P(s, t) is nonincreasing in s and nondecreasing in t. We keep s = t
     * = 1 if lambda_P <= lambda_D, the value of an uncut cell with zero faces;
     * otherwise the patch is first merged with the patches and regular elements
     * adjacent to it (lambda_{P u Q} <= max(lambda_P, lambda_Q): the faces
     * between them are eliminated instead of set to zero), twice at most, and
     * if it still fails, we take the smallest s <= s_max, then the largest
     * t >= t_min, for which it holds. By the certificate (the patches being unions of groups),
     * lambda_max(M^-1 S) <= max(lambda_D, max_P lambda_P) = lambda_D for the
     * adapted weights: the stable time step of the uncut cells. With apply =
     * false, only the eigenvalues are reported (verification). */
    struct adapt_report {
        T lambda_D = 0, worst = 0;            // worst lambda_P / lambda_D of the patches
        size_t patches = 0, adapted_mass = 0, adapted_stab = 0, infeasible = 0, max_size = 0;
        size_t too_large = 0;                 // patches above the size cap (not adapted, not certified)
        size_t merged = 0;                    // failing patches which hold once merged with their neighbors
        T s_max_used = 1, t_min_used = 1;
    };

    adapt_report adapt_cfl(bool apply = true, T s_max = 1024, T t_min = 0.05) {
        adapt_report rep;
        size_t ne = elems.size();
        std::vector<std::vector<size_t>> terms(ne);
        for (size_t i = 0; i < dbg_terms.size(); i++)
            terms[dbg_terms[i].e].push_back(i);
        auto touch = piece_elements();
        auto root = coupling_groups();

        /* patches: groups with cut elements, and their regular face neighbors */
        std::map<size_t, size_t> pid;
        std::vector<std::vector<size_t>> patch;
        std::vector<long> pof(ne, -1);
        for (size_t e = 0; e < ne; e++)
            if (cls[e] < 0) {
                auto r = pid.emplace(root[e], patch.size());
                if (r.second)
                    patch.emplace_back();
            }
        for (size_t e = 0; e < ne; e++) {
            auto it = pid.find(root[e]);
            if (it != pid.end()) {
                patch[it->second].push_back(e);
                pof[e] = it->second;
            }
        }
        std::vector<std::map<size_t, size_t>> shared(ne);   // regular element -> patch -> shared pieces
        for (auto& t : touch)
            for (auto a : t)
                for (auto b : t)
                    if (a != b && pof[a] < 0 && pof[b] >= 0 && cls[a] >= 0)
                        shared[a][pof[b]]++;
        for (size_t e = 0; e < ne; e++)
            if (!shared[e].empty()) {
                auto best = std::max_element(shared[e].begin(), shared[e].end(),
                                             [](auto& x, auto& y) { return x.second < y.second; });
                patch[best->first].push_back(e);
                pof[e] = best->first;
            }

        /* local matrices of a set of elements: cells, internal faces */
        struct local_mats { dmat<T> K0, K1, M0, M1; size_t nc = 0; bool has_mass_stab = false; };
        auto build = [&](const std::vector<size_t>& P) {
            local_mats L;
            std::unordered_map<long, long> loc;
            for (auto e : P)
                for (size_t i = 0; i < cell_len[e]; i++)
                    loc.emplace(long(cell_off[e] + i), long(loc.size()));
            L.nc = loc.size();
            std::set<size_t> inP(P.begin(), P.end());
            std::set<size_t> pieces;
            for (auto e : P)
                for (auto& fm : elems[e].faces)
                    if (!msh.is_boundary(fm.first)) {
                        size_t p = piece_of.at(piece_key(fm.first, elems[e].side));
                        if (std::all_of(touch[p].begin(), touch[p].end(), [&](size_t x) { return inP.count(x) > 0; }))
                            pieces.insert(p);
                    }
            for (auto p : pieces)
                for (size_t i = 0; i < piece_len[p]; i++)
                    loc.emplace(long(NT + piece_off[p] + i), long(loc.size()));
            size_t n = loc.size();
            L.K0 = dmat<T>::Zero(n, n); L.K1 = dmat<T>::Zero(n, n);
            L.M0 = dmat<T>::Zero(L.nc, L.nc); L.M1 = dmat<T>::Zero(L.nc, L.nc);
            for (auto e : P)
                for (auto ti : terms[e]) {
                    const auto& dt = dbg_terms[ti];
                    dmat<T>* D;
                    bool mass = dt.type >= 3 && dt.type <= 5;
                    if (dt.type == 0 || dt.type == 2 || (dt.type == 1 && cls[e] >= 0))
                        D = &L.K0;
                    else if (dt.type == 1 || dt.type == 6)
                        D = &L.K1;
                    else if (dt.type == 3)
                        D = &L.M0;
                    else {
                        D = &L.M1;
                        L.has_mass_stab = true;
                    }
                    for (Eigen::Index i = 0; i < dt.L.rows(); i++) {
                        if (dt.map[i] < 0)
                            continue;
                        auto fi = loc.find(dt.map[i]);
                        if (fi == loc.end()) {
                            if (size_t(dt.map[i]) < NT)
                                throw std::logic_error("adapt_cfl: cell unknown outside its group");
                            continue;   // shared face: zero
                        }
                        for (Eigen::Index j = 0; j < dt.L.cols(); j++) {
                            if (dt.map[j] < 0 || dt.L(i, j) == T(0))
                                continue;
                            auto fj = loc.find(dt.map[j]);
                            if (fj == loc.end())
                                continue;
                            if (mass && (fi->second >= long(L.nc) || fj->second >= long(L.nc)))
                                continue;
                            (*D)(fi->second, fj->second) += dt.L(i, j);
                        }
                    }
                }
            return L;
        };
        auto schur = [&](const local_mats& L, T t) {
            dmat<T> K = L.K0 + t * L.K1;
            size_t nc = L.nc, nf = K.rows() - nc;
            dmat<T> S = K.topLeftCorner(nc, nc);
            if (nf > 0)
                S -= K.topRightCorner(nc, nf) * K.bottomRightCorner(nf, nf).ldlt().solve(K.bottomLeftCorner(nf, nc));
            return dmat<T>(T(0.5) * (S + S.transpose()));
        };
        auto lambda = [&](const local_mats& L, T s, T t) {
            Eigen::GeneralizedSelfAdjointEigenSolver<dmat<T>> es(schur(L, t), L.M0 + s * L.M1, Eigen::EigenvaluesOnly);
            return es.eigenvalues().maxCoeff();
        };

        /* lambda_D: regular elements, all faces set to zero */
        {
            std::vector<bool> seen(n_classes, false);
            for (size_t e = 0; e < ne; e++)
                if (cls[e] >= 0 && !seen[cls[e]] && !terms[e].empty()) {
                    seen[cls[e]] = true;
                    local_mats L = build({e});
                    L.K0.conservativeResize(L.nc, L.nc);   // (no internal face)
                    L.K1 = dmat<T>::Zero(L.nc, L.nc);
                    rep.lambda_D = std::max(rep.lambda_D, lambda(L, 1, 1));
                }
        }
        rep.patches = patch.size();
        for (auto& P : patch)
            rep.max_size = std::max(rep.max_size, P.size());
        /* no regular element (an interface spanning a few cells, all cut): there is no time step of the
         * uncut cells to keep, the weights are not adapted */
        if (rep.lambda_D <= 0)
            return rep;
        T lD = rep.lambda_D * (1 + 1e-9);
        auto ok = [&](const local_mats& L, T s, T t) {
            Eigen::LLT<dmat<T>> llt(lD * (L.M0 + s * L.M1) - schur(L, t));
            return llt.info() == Eigen::Success;
        };
        /* the eigenvalues are only computed for the report (UWAVE_ADAPT_REPORT):
         * the method only needs the Cholesky tests; the patches are independent */
        bool report = std::getenv("UWAVE_ADAPT_REPORT") != nullptr;
        /* size cap of the dense local problems: the patches of an interface which is not resolved by the
         * mesh (a few cells across, all cut and tied together) gather tens of thousands of unknowns; they are
         * left unadapted and reported */
        const size_t cap = 6000;
        auto dofs = [&](const std::vector<size_t>& P) {
            size_t n = 0;
            std::set<size_t> inP(P.begin(), P.end());
            std::set<size_t> pcs;
            for (auto e : P) {
                n += cell_len[e];
                for (auto& fm : elems[e].faces)
                    if (!msh.is_boundary(fm.first)) {
                        size_t p = piece_of.at(piece_key(fm.first, elems[e].side));
                        if (std::all_of(touch[p].begin(), touch[p].end(), [&](size_t x) { return inP.count(x) > 0; }))
                            pcs.insert(p);
                    }
            }
            for (auto p : pcs)
                n += piece_len[p];
            return n;
        };
        /* verification: the partition into the (merged) patches on which the weights were adapted, to which
         * the certificate applies (merging again would group the patches differently, the adapted ones no
         * longer failing) */
        if (!apply && !adapt_partition.empty()) {
            patch = adapt_partition;
            std::fill(pof.begin(), pof.end(), -1);
            for (size_t ip = 0; ip < patch.size(); ip++)
                for (auto e : patch[ip])
                    pof[e] = long(ip);
        }
        size_t np = patch.size();
        std::vector<size_t> psize(np);
        for (size_t ip = 0; ip < np; ip++)
            psize[ip] = dofs(patch[ip]);
        /* f on the patches ids, in parallel, the largest ones by a few threads only (dense matrices of up to
         * cap^2 entries) */
        auto for_patches = [&](const std::vector<size_t>& ids, auto&& f) {
            for (int big = 0; big < 2; big++) {
                std::vector<size_t> sel;
                for (auto ip : ids)
                    if ((psize[ip] > cap / 3) == bool(big))
                        sel.push_back(ip);
#ifdef _OPENMP
                int nt = big ? std::min(4, omp_get_max_threads()) : omp_get_max_threads();
#else
                int nt = 1;
#endif
                #pragma omp parallel for schedule(dynamic) num_threads(nt)
                for (size_t i = 0; i < sel.size(); i++)
                    f(sel[i]);
            }
        };
        // 0 holds, 1 by the mass, 2 by the stabilization, 3 infeasible (fails), 4 too large, 5 fails (to treat)
        std::vector<int> how(np, 0);
        auto test = [&](const std::vector<size_t>& ids) {
            for_patches(ids, [&](size_t ip) { how[ip] = psize[ip] > cap ? 4 : ok(build(patch[ip]), 1, 1) ? 0 : 5; });
        };
        std::vector<size_t> all(np);
        std::iota(all.begin(), all.end(), 0);
        test(all);

        /* merging: a failing patch absorbs the patches and the regular elements adjacent to it, whose
         * shared faces are then eliminated instead of set to zero, so that lambda_{P u Q} <=
         * max(lambda_P, lambda_Q) (the test can only improve); twice at most, within the size cap */
        std::vector<bool> alive(np, true), merged(np, false);
        for (int layer = 0; layer < (apply || adapt_partition.empty() ? merge_rounds() : 0); layer++) {
            std::vector<size_t> grown;
            for (size_t ip = 0; ip < np; ip++) {
                if (!alive[ip] || how[ip] != 5)
                    continue;
                std::set<size_t> nbp, nbe;
                bool whole = true;   // an irregular element outside the patches cannot be added alone
                for (auto e : patch[ip])
                    for (auto& fm : elems[e].faces)
                        if (!msh.is_boundary(fm.first))
                            for (auto x : touch[piece_of.at(piece_key(fm.first, elems[e].side))]) {
                                if (pof[x] >= 0 && size_t(pof[x]) != ip)
                                    nbp.insert(pof[x]);
                                else if (pof[x] < 0 && cls[x] >= 0 && !terms[x].empty())
                                    nbe.insert(x);   // (a regular element whose terms were not kept stays out)
                                else if (pof[x] < 0 && cls[x] < 0)
                                    whole = false;
                            }
                if (!whole || std::any_of(nbp.begin(), nbp.end(), [&](size_t q) { return how[q] == 4; }))
                    continue;
                std::vector<size_t> Q = patch[ip];
                for (auto q : nbp)
                    Q.insert(Q.end(), patch[q].begin(), patch[q].end());
                Q.insert(Q.end(), nbe.begin(), nbe.end());
                size_t n = dofs(Q);
                if (n > cap)
                    continue;
                for (auto q : nbp) {
                    alive[q] = false;
                    patch[q].clear();
                }
                for (auto e : Q)
                    pof[e] = long(ip);
                patch[ip] = std::move(Q);
                psize[ip] = n;
                merged[ip] = true;
                grown.push_back(ip);
            }
            // (a patch grown earlier in the round may have been absorbed since)
            grown.erase(std::remove_if(grown.begin(), grown.end(), [&](size_t ip) { return !alive[ip]; }), grown.end());
            if (grown.empty())
                break;
            test(grown);
        }

        /* weights of the patches which still fail */
        std::vector<T> ps(np, 1), pt(np, 1), pw(np, 0);
        std::vector<size_t> todo;
        for (size_t ip = 0; ip < np; ip++)
            if (alive[ip] && how[ip] == 5) {
                if (apply)
                    todo.push_back(ip);
                else
                    how[ip] = 3;   // verification: the certificate does not hold on this patch
            }
        for_patches(todo, [&](size_t ip) {
            local_mats L = build(patch[ip]);
            T s = 1, t = 1;
            bool found = false;
            if (L.has_mass_stab) {
                T lo = 1, hi = 2;
                while (hi <= s_max && !ok(L, hi, 1)) {
                    lo = hi;
                    hi *= 2;
                }
                if (hi <= s_max) {
                    for (int it = 0; it < 6; it++) {
                        T mid = std::sqrt(lo * hi);
                        (ok(L, mid, 1) ? hi : lo) = mid;
                    }
                    s = hi;
                    found = true;
                    how[ip] = 1;
                }
            }
            /* the mass alone does not suffice: the stabilization alone (s = 1),
             * a large mass weight being useless there and costly in accuracy;
             * both only as a last resort */
            for (T sv : {T(1), s_max}) {
                if (found)
                    break;
                T hi = 1, lo = T(0.8);
                while (lo >= t_min && !ok(L, sv, lo)) {
                    hi = lo;
                    lo *= T(0.8);
                }
                if (lo >= t_min) {
                    for (int it = 0; it < 6; it++) {
                        T mid = 0.5 * (lo + hi);
                        (ok(L, sv, mid) ? lo : hi) = mid;
                    }
                    s = sv;
                    t = lo;
                    found = true;
                    how[ip] = 2;
                }
            }
            if (!found) {
                s = s_max;
                t = t_min;
                how[ip] = 3;
            }
            ps[ip] = s;
            pt[ip] = t;
        });
        std::vector<size_t> live;
        for (size_t ip = 0; ip < np; ip++)
            if (alive[ip])
                live.push_back(ip);
        if (apply) {
            adapt_partition.clear();
            for (auto ip : live)
                adapt_partition.push_back(patch[ip]);
        }
        if (report)
            for_patches(live, [&](size_t ip) {
                pw[ip] = how[ip] == 4 ? T(2) : lambda(build(patch[ip]), ps[ip], pt[ip]) / rep.lambda_D;
            });
        else
            for (auto ip : live)
                pw[ip] = how[ip] == 3 || how[ip] == 4 ? T(2) : T(1);
        auto in_group = [&](size_t e) { return cls[e] < 0 || pid.count(root[e]) > 0; };
        if (report && apply) {
            /* per patch: lambda_P / lambda_D before and after, parameters, and the
             * cut elements of its groups (cell centre, relative measure, ill-cut) */
            std::ofstream pf("patches.txt", std::ios::app);
            pf << std::setprecision(10);
            for (auto ip : live) {
                const auto& P = patch[ip];
                if (how[ip] == 4)
                    continue;
                pf << deg.kf << " " << ip << " " << lambda(build(P), 1, 1) / rep.lambda_D << " " << pw[ip] << " "
                   << ps[ip] << " " << pt[ip] << " " << P.size();
                for (auto e : P)
                    if (cls[e] < 0 && in_group(e)) {
                        auto bc = barycenter(msh, msh[elems[e].members[0]]);
                        pf << " " << bc[0] << " " << bc[1] << " " << fraction(e) << " " << elems[e].ill_cut;
                    }
                pf << "\n";
            }
        }
        for (auto ip : live) {
            if (apply && how[ip] != 0 && how[ip] != 4)
                for (auto e : patch[ip])
                    if (in_group(e)) {
                        mass_scale[e] = ps[ip];
                        if (cls[e] < 0)
                            gamma_scale[e] = pt[ip];
                    }
            rep.adapted_mass += (how[ip] == 1);
            rep.adapted_stab += (how[ip] == 2);
            rep.infeasible += (how[ip] == 3);
            rep.too_large += (how[ip] == 4);
            rep.merged += (how[ip] == 0 && merged[ip]);
            rep.s_max_used = std::max(rep.s_max_used, ps[ip]);
            rep.t_min_used = std::min(rep.t_min_used, pt[ip]);
            rep.worst = std::max(rep.worst, pw[ip]);
        }
        return rep;
    }

    /* Assembly with the weights adapted patch by patch (--cfl-adapt, second
     * order): assembly keeping the local terms of the patches, adaptation,
     * assembly with the adapted weights, verification of the certificate; the
     * reports of the adaptation and of the verification are printed */
    std::pair<adapt_report, adapt_report> assemble_adapted() {
        prepare_adapt();
        assemble();
        auto ra = adapt_cfl(true);
        dbg_terms.clear();
        assemble();
        auto rv = adapt_cfl(false);
        adapt_partition.clear();
        dbg_terms.clear();
        dbg_on = std::getenv("UWAVE_MODE") != nullptr;
        dbg_keep.clear();
        std::cout << "      CFL adaptation: lambda_D " << ra.lambda_D << ", " << ra.patches << " patches (up to "
                  << ra.max_size << " elements), " << ra.adapted_mass << " by the mass (s <= " << ra.s_max_used
                  << "), " << ra.adapted_stab << " by the stabilization (t >= " << ra.t_min_used << "), "
                  << ra.infeasible << " infeasible"
                  << (ra.merged ? ", " + std::to_string(ra.merged) + " hold once merged with their neighbors" : std::string())
                  << (ra.too_large ? ", " + std::to_string(ra.too_large) +
                                                          " too large (not adapted)" : std::string())
                  << "; certificate "
                  << (ra.lambda_D <= 0 ? std::string("not applicable (no regular element)")
                      : rv.infeasible  ? "fails on " + std::to_string(rv.infeasible) + " patches"
                                       : std::string("holds on all patches"))
                  << (std::getenv("UWAVE_ADAPT_REPORT") ? " (max lambda_P / lambda_D " + std::to_string(rv.worst) + ")"
                                                         : std::string()) << std::endl;
        return {ra, rv};
    }

    /* Certified bound of the stable time step of the second-order formulation
     * (--cfl-cert, assembled matrices). The elements are grouped by the
     * cell-cell couplings of the stiffness and of the mass. On each group, the
     * face unknowns shared with other groups are set to zero and the internal
     * ones are eliminated, which gives the Schur complement S_G; since the
     * stiffness is a sum of group terms once the shared faces vanish,
     * lambda_max(M^-1 S) <= max_G lambda_max(S_G, M_G). A regular element
     * forms its own group, of value lambda_D (all its faces set to zero),
     * which bounds the largest eigenvalue of the uncut mesh. */
    struct cfl_certificate {
        T lambda_D = 0;     // regular elements (maximum over the classes)
        T lambda_cut = 0;   // groups of the cut elements
        size_t groups = 0;  // number of groups of cut elements
        std::vector<std::pair<T, std::vector<size_t>>> worst;
    };

    cfl_certificate certificate(size_t nworst = 5) const {
        if (mf() || first_order)
            throw std::invalid_argument("--cfl-cert: second-order formulation, --matrix-free 0");
        size_t ne = elems.size(), np = piece_off.size();
        std::vector<size_t> eod(NT), pod(NF);
        for (size_t e = 0; e < ne; e++)
            for (size_t i = 0; i < cell_len[e]; i++)
                eod[cell_off[e] + i] = e;
        for (size_t p = 0; p < np; p++)
            for (size_t i = 0; i < piece_len[p]; i++)
                pod[piece_off[p] + i] = p;
        std::vector<size_t> parent(ne);
        std::iota(parent.begin(), parent.end(), 0);
        std::function<size_t(size_t)> find = [&](size_t c) { return parent[c] == c ? c : parent[c] = find(parent[c]); };
        for (const sparse<T>* A : {&KTT, &M})
            for (int c = 0; c < A->outerSize(); c++)
                for (typename sparse<T>::InnerIterator it(*A, c); it; ++it)
                    if (it.value() != T(0)) {
                        size_t a = find(eod[it.row()]), b = find(eod[it.col()]);
                        if (a != b)
                            parent[a] = b;
                    }
        /* elements touching each piece of face (cell-face couplings) */
        std::vector<std::vector<size_t>> touch(np);
        for (int c = 0; c < KTF.outerSize(); c++)
            for (typename sparse<T>::InnerIterator it(KTF, c); it; ++it)
                if (it.value() != T(0))
                    touch[pod[c]].push_back(eod[it.row()]);
        std::map<size_t, size_t> gid;
        std::vector<std::vector<size_t>> grp, gpieces;
        for (size_t e = 0; e < ne; e++) {
            auto r = gid.emplace(find(e), grp.size());
            if (r.second) {
                grp.emplace_back();
                gpieces.emplace_back();
            }
            grp[r.first->second].push_back(e);
        }
        for (size_t p = 0; p < np; p++) {
            auto& t = touch[p];
            if (t.empty())
                continue;
            size_t r = find(t[0]);
            bool internal = std::all_of(t.begin(), t.end(), [&](size_t e) { return find(e) == r; });
            if (internal)
                gpieces[gid.at(r)].push_back(p);
        }
        auto extract = [](const sparse<T>& A, const std::vector<long>& rows, const std::vector<long>& cols) {
            std::unordered_map<long, long> rp;
            for (size_t i = 0; i < rows.size(); i++)
                rp[rows[i]] = i;
            dmat<T> B = dmat<T>::Zero(rows.size(), cols.size());
            for (size_t j = 0; j < cols.size(); j++)
                for (typename sparse<T>::InnerIterator it(A, cols[j]); it; ++it) {
                    auto f = rp.find(it.row());
                    if (f != rp.end())
                        B(f->second, j) = it.value();
                }
            return B;
        };
        auto local = [&](size_t g) -> T {
            std::vector<long> cells, faces;
            for (auto e : grp[g])
                for (size_t i = 0; i < cell_len[e]; i++)
                    cells.push_back(cell_off[e] + i);
            for (auto p : gpieces[g])
                for (size_t i = 0; i < piece_len[p]; i++)
                    faces.push_back(piece_off[p] + i);
            dmat<T> S = extract(KTT, cells, cells);
            if (!faces.empty()) {
                dmat<T> Ktf = extract(KTF, cells, faces);
                dmat<T> Kff = extract(KFF, faces, faces);
                S -= Ktf * Kff.ldlt().solve(Ktf.transpose());
            }
            S = T(0.5) * (S + S.transpose()).eval();
            dmat<T> Mg = extract(M, cells, cells);
            Eigen::GeneralizedSelfAdjointEigenSolver<dmat<T>> es(S, Mg, Eigen::EigenvaluesOnly);
            return es.eigenvalues().maxCoeff();
        };
        cfl_certificate out;
        std::vector<bool> seen(n_classes, false);
        std::vector<size_t> cutg;
        for (size_t g = 0; g < grp.size(); g++) {
            size_t e = grp[g][0];
            if (grp[g].size() == 1 && cls[e] >= 0) {
                if (!seen[cls[e]]) {
                    seen[cls[e]] = true;
                    out.lambda_D = std::max(out.lambda_D, local(g));
                }
            }
            else
                cutg.push_back(g);
        }
        std::vector<T> lam(cutg.size());
        #pragma omp parallel for schedule(dynamic)
        for (size_t i = 0; i < cutg.size(); i++)
            lam[i] = local(cutg[i]);
        std::vector<size_t> ord(cutg.size());
        std::iota(ord.begin(), ord.end(), 0);
        std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return lam[a] > lam[b]; });
        out.groups = cutg.size();
        if (!ord.empty())
            out.lambda_cut = lam[ord[0]];
        for (size_t i = 0; i < std::min(nworst, ord.size()); i++)
            out.worst.emplace_back(lam[ord[i]], grp[cutg[ord[i]]]);
        return out;
    }

    /* Assembly of all the matrices. In matrix-free mode, the cell rows and
     * columns of the regular elements are not assembled (KTT, KTF, KFT, M only
     * hold the other elements), their local blocks being kept once per class;
     * KFF is always complete. */
    void assemble() {
        std::vector<Eigen::Triplet<T>> tM, tTT, tTF, tFT, tFF, tC, tD, tFFi;
        /* UWAVE_EXPORT=dir: matrices written for the analysis of the mass (no
         * effect on the computation): mass stabilization of the extension per
         * unit weight (MN) and mass of the partner polynomials extended to
         * their dependents (MC, cluster mass completion) */
        const char* exp_dir = std::getenv("UWAVE_EXPORT");
        std::vector<Eigen::Triplet<T>> tMN, tMC, tSN, tMT;
        auto add_exp = [](std::vector<Eigen::Triplet<T>>& tr, const dmat<T>& L, const std::vector<long>& map) {
            for (Eigen::Index i = 0; i < L.rows(); i++)
                for (Eigen::Index j = 0; j < L.cols(); j++)
                    if (L(i,j) != T(0))
                        tr.emplace_back(map[i], map[j], L(i,j));
        };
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
        if (mass_scale.size() != elems.size())
            mass_scale.assign(elems.size(), T(1));
        if (gamma_scale.size() != elems.size())
            gamma_scale.assign(elems.size(), T(1));
        dependent_piece.assign(piece_off.size(), false);
        for (auto& E : elems)
            if (E.ill_cut)
                for (auto& fm : E.faces)
                    if (!msh.is_boundary(fm.first))
                        dependent_piece[piece_of.at(piece_key(fm.first, E.side))] = true;
        for (size_t e = 0; e < elems.size(); e++)
            pmaps[e] = primal_map(e);

        /* interface pieces of the cut cells; problem solid2, second order:
         * pieces in the reconstruction of each element (its own and those of
         * its dependents), and other columns of the reconstruction (cell
         * unknowns of the other side) */
        build_interface_quadratures();
        bool pseudo_face = !first_order && two_solids();
        if (first_order && two_solids() && !pseudo_iface() && !upwind)
            throw std::invalid_argument("problem solid2, first order: --interface pseudo or upwind coupling");
        if (pseudo_face && opts.method == 1 && opts.ext_mass != "cluster")
            throw std::invalid_argument("problem solid2, second order: --ext-mass cluster only");
        std::vector<std::vector<size_t>> pieces_of(elems.size());
        if (pseudo_face)
            for (size_t i = 0; i < iquad.size(); i++)
                for (long o : {long(iquad[i].es), iquad[i].ef}) {
                    long r = (elems[o].ill_cut && elems[o].partner >= 0) ? elems[o].partner : o;
                    pieces_of[r].push_back(i);
                }
        std::vector<std::vector<long>> xmaps(elems.size());

        for (size_t e = 0; e < elems.size(); e++) {
            const auto& E = elems[e];
            const auto me = matof(e);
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
                /* ext_mass == cluster: the L2 products of the reconstruction and
                 * of the dual variable of T^i are those of the cluster, T^i united
                 * with its dependents S^i, with the extended test functions (the
                 * cell terms of the dependents are added), and the ill-cut
                 * subcells have no reconstruction nor dual variable of their own */
                bool cluster = (opts.ext_mass == "cluster");
                bool no_rec = cluster && E.ill_cut;
                dmat<T> B0 = lo.reconstruction_rhs(!E.ill_cut);
                size_t cols = B0.cols();
                std::vector<dmat<T>> Bd;
                for (auto d : E.dependents) {
                    Bd.push_back(lo.dependent_reconstruction(elems[d], cluster));
                    cols += Bd.back().cols();
                }
                dmat<T> Msc = lo.scalar_mass(lo.db);
                if (cluster)
                    for (auto d : E.dependents)
                        Msc += lo.scalar_mass_on(lo.db, elems[d]);
                dmat<T> B(nd, cols);
                B.leftCols(B0.cols()) = B0;
                size_t c0 = B0.cols();
                for (auto& b : Bd) {
                    B.block(0, c0, nd, b.cols()) = b;
                    c0 += b.cols();
                }
                if (pseudo_face && !no_rec && !pieces_of[e].empty())
                    add_pseudo_face_terms(e, lo, pieces_of[e], B0.cols(), Bd, pmaps, B, xmaps[e]);
                T cm = (E.med == medium::fluid) ? 1.0/me.kappa() : me.rho_s;
                ld->M = dmat<T>::Zero(cell_len[e], cell_len[e]);
                if (first_order && dual_len[e] > 0)
                    ld->M.block(0, 0, nd, nd) = lo.dual_mass_from(Msc, &me);
                ld->M.block(dual_len[e], dual_len[e], cs, cs) = lo.cell_mass(cm);
                if (first_order && no_rec)
                    ld->K = lo.stabilization(stab_weight(e));
                else if (first_order) {
                    ld->K = dmat<T>::Zero(nd + cols, nd + cols);
                    ld->K.block(0, nd, nd, cols) = -B;
                    ld->K.block(nd, 0, cols, nd) = B.transpose();
                    dmat<T> S = lo.stabilization(stab_weight(e));
                    ld->K.block(nd, nd, S.rows(), S.cols()) += S;
                }
                else {
                    /* (c G, G) or (C E, E): B^T Mu^-1 W Mu^-1 B */
                    dmat<T> Mu = lo.dual_mass_from(Msc, nullptr);
                    dmat<T> W;
                    if (E.med == medium::fluid)
                        W = Mu / me.rho_f;
                    else
                        W = 2.0*me.mu()*Mu + me.lambda()*lo.trace_mass(Msc);
                    Eigen::LDLT<dmat<T>> ldlt(Mu);
                    dmat<T> G = ldlt.solve(B);
                    ld->K = no_rec ? dmat<T>(dmat<T>::Zero(cols, cols)) : dmat<T>(G.transpose() * W * G);
                    ld->S_unit = lo.face_mass();
                }
                if (reg)
                    cache[cls[e]] = ld;
            }

            std::vector<long> cmap(maps[e].begin(), maps[e].begin() + cell_len[e]);
            if (!skip_cells)
                add_mass(ld->M, cmap);
            dbg_add(e, 3, ld->M, cmap);

            std::vector<long> map = maps[e];
            for (auto d : E.dependents)
                map.insert(map.end(), pmaps[d].begin(), pmaps[d].end());
            map.insert(map.end(), xmaps[e].begin(), xmaps[e].end());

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

            /* thin subcells tied to this element: mass stabilization on this element */
            T eta_mid = T(opts.eta_M_thin) * mass_scale[e];
            for (auto d : E.mass_dependents) {
                const auto& S = elems[d];
                T cm = (E.med == medium::fluid) ? 1.0/me.kappa() : me.rho_s;
                disk::cut_scalar_basis<Mesh> cbS(S.frame, deg.kc);
                dmat<T> I = dmat<T>::Identity(lo.ncomp(), lo.ncomp());
                dmat<T> R = local_operators<Mesh>::kron(lo.extension_scalar_penalty(lo.cb, cbS), I);
                std::vector<long> pc(maps[e].begin() + dual_len[e], maps[e].begin() + cell_len[e]);
                pc.insert(pc.end(), pmaps[d].begin(), pmaps[d].begin() + (cell_len[d] - dual_len[d]));
                add_mass(eta_mid * cm * R, pc);
                dbg_add(e, 5, eta_mid * cm * R, pc);
                if (exp_dir)
                    add_exp(tMT, cm * R, pc);
                if (first_order) {
                    disk::cut_scalar_basis<Mesh> dbS(S.frame, deg.kd);
                    dmat<T> Q = (E.med == medium::fluid) ? dmat<T>(me.rho_f * dmat<T>::Identity(DIM, DIM))
                                                          : lo.sym_compliance(&me);
                    dmat<T> Rd = local_operators<Mesh>::kron(lo.extension_scalar_penalty(lo.db, dbS), Q);
                    std::vector<long> dm;
                    for (size_t i = 0; i < dual_len[e]; i++) dm.push_back(cell_off[e] + i);
                    for (size_t i = 0; i < dual_len[d]; i++) dm.push_back(cell_off[d] + i);
                    add_mass(eta_mid * Rd, dm);
                    if (exp_dir)
                        add_exp(tMT, Rd, dm);
                }
            }
            /* polynomial extension: s^N and mass stabilization on T^i */
            for (auto d : E.dependents) {
                const auto& S = elems[d];
                T cm = (E.med == medium::fluid) ? 1.0/me.kappa() : me.rho_s;
                disk::cut_scalar_basis<Mesh> cbS(S.frame, deg.kc);
                dmat<T> I = dmat<T>::Identity(lo.ncomp(), lo.ncomp());
                dmat<T> R = local_operators<Mesh>::kron(lo.extension_scalar_penalty(lo.cb, cbS), I);
                std::vector<long> pc(maps[e].begin() + dual_len[e], maps[e].begin() + cell_len[e]);
                pc.insert(pc.end(), pmaps[d].begin(), pmaps[d].begin() + (cell_len[d] - dual_len[d]));
                T wN;
                if (first_order)
                    wN = eta_N() * stab_weight(e) / E.h;
                else {
                    T cN = (E.med == medium::fluid) ? 1.0/me.rho_f : me.lambda() + 2.0*me.mu();
                    wN = eta_N() * cN / (E.h * E.h);
                }
                add(wN * R, pc, &tFF);
                add_mass(eta_M() * mass_scale[e] * cm * R, pc);
                if (exp_dir) {
                    add_exp(tMN, cm * R, pc);
                    add_exp(tSN, (wN / eta_N()) * R, pc);
                    std::vector<long> pe(maps[e].begin() + dual_len[e], maps[e].begin() + cell_len[e]);
                    add_exp(tMC, cm * local_operators<Mesh>::kron(lo.scalar_mass_on(lo.cb, S), I), pe);
                }
                dbg_add(e, 4, eta_M() * mass_scale[e] * cm * R, pc);
                dbg_add(e, 2, wN * R, pc);
                if (first_order && dual_len[d] > 0) {
                    disk::cut_scalar_basis<Mesh> dbS(S.frame, deg.kd);
                    dmat<T> Q = (E.med == medium::fluid) ? dmat<T>(me.rho_f * dmat<T>::Identity(DIM, DIM))
                                                          : lo.sym_compliance(&me);
                    dmat<T> Rd = local_operators<Mesh>::kron(lo.extension_scalar_penalty(lo.db, dbS), Q);
                    std::vector<long> dm;
                    for (size_t i = 0; i < dual_len[e]; i++) dm.push_back(cell_off[e] + i);
                    for (size_t i = 0; i < dual_len[d]; i++) dm.push_back(cell_off[d] + i);
                    add_mass(eta_M() * mass_scale[e] * Rd, dm);
                }
            }
        }

        if (!first_order) {
            T gmax = *std::max_element(gamma_star.begin(), gamma_star.end());
            for (size_t e = 0; e < elems.size(); e++)
                if (opts.gamma_factor > 0)
                    gamma_elem[e] = opts.gamma_factor * (opts.gamma_local ? gamma_star[e] : gmax);
            if (opts.gamma_cut != "local" && opts.gamma_factor > 0)
                cap_gamma_cut();
            for (size_t e = 0; e < elems.size(); e++)
                if (elems[e].ill_cut && opts.gamma_factor > 0 && opts.gamma_local)
                    gamma_elem[e] = gamma_elem[elems[e].partner];
            /* spectral adaptation (adapt_cfl): reduced weights of cut elements,
             * whose faces then take the blocks of KFF in the splitting */
            for (size_t e = 0; e < elems.size(); e++)
                if (cls[e] < 0 && gamma_scale[e] != T(1)) {
                    gamma_elem[e] *= gamma_scale[e];
                    capped = true;
                    for (auto& fm : elems[e].faces)
                        if (!msh.is_boundary(fm.first))
                            dependent_piece[piece_of.at(piece_key(fm.first, elems[e].side))] = true;
                }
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
                dbg_add(e, 0, *A_rec[e], maps[e]);
                dbg_add(e, 1, *stab, own);
                /* block-diagonal face part gamma sigma* */
                add(w * (*S_unit[e]), own, &tD);
            }
            if (pseudo_face)
                for (auto& iq : iquad) {
                    dmat<T> S;
                    std::vector<long> gm;
                    pseudo_face_stab_local(iq, S, gm);
                    for (Eigen::Index i = 0; i < S.rows(); i++)
                        for (Eigen::Index j = 0; j < S.cols(); j++)
                            if (S(i, j) != T(0))
                                tTT.emplace_back(gm[i], gm[j], S(i, j));
                    dbg_add(iq.es, 6, S, gm);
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

        /* coupling of the cut cells (problems free and solid2: upwind states
         * in the first-order formulation, no coupling term in the second
         * order, the pseudo-face being in the reconstructions) */
        for (auto& iq : iquad) {
            if (iq.ef < 0 || two_solids()) {
                if (pseudo_iface()) {
                    /* first order, two solids: pseudo-face in the reconstructions
                     * of the dual equations and penalty (free surface: natural) */
                    if (first_order && iq.ef >= 0) {
                        add_pseudo_face_first_order(iq, tTT);
                        add_pseudo_face_stabilization(iq, tTT);
                    }
                }
                else if (upwind)
                    add_upwind_coupling(iq, tTT);
                continue;
            }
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
            if (upwind) {
                add_upwind_coupling(iq, tTT);
                continue;
            }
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
        if (exp_dir)
            export_matrices(exp_dir, tMN, tMC, tSN, tMT);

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
            if (iq.ef >= 0)
                parent[find(iq.es)] = find(size_t(iq.ef));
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
        const auto m = matof(e);
        T c = (E.med == medium::fluid) ? 1.0/m.rho_f : 2.0*m.mu();
        Sf *= c / E.h;
        Eigen::GeneralizedSelfAdjointEigenSolver<dmat<T>> es(Af, Sf, Eigen::EigenvaluesOnly);
        return es.eigenvalues().maxCoeff();
    }

    /* Relative measure of the element in its cells */
    T fraction(size_t e) const {
        T m = 0;
        for (auto c : elems[e].members)
            m += measure(msh, msh[c]);
        return elems[e].measure / m;
    }

    /* Second order: weights of the stabilization of the non-regular elements
     * (opts.gamma_cut). The critical weight gamma*_T of a thin subcell grows
     * like the ratio of its faces to its measure, and so would its
     * stabilization, which then sets the time step: the weight is capped by
     * that of the regular elements of the same medium (regular), possibly
     * times the relative measure of the element (fraction) or a factor
     * (kappa). */
    void cap_gamma_cut() {
        T greg[3] = {0, 0, 0}, gall = 0;
        for (size_t e = 0; e < elems.size(); e++)
            if (cls[e] >= 0) {
                int m = mclass(e);
                greg[m] = std::max(greg[m], gamma_star[e]);
                gall = std::max(gall, gamma_star[e]);
            }
        if (gall == T(0))
            return;
        for (int m = 0; m < 3; m++)
            if (greg[m] == T(0))
                greg[m] = gall;
        for (size_t e = 0; e < elems.size(); e++) {
            if (cls[e] >= 0)
                continue;
            T g = opts.gamma_factor * greg[mclass(e)];
            if (opts.gamma_cut == "fraction")
                g *= fraction(e);
            else if (opts.gamma_cut != "regular")
                g *= std::stod(opts.gamma_cut);
            gamma_elem[e] = std::min(gamma_elem[e], g);
            if (gamma_elem[e] < gamma_star[e]) {
                /* the splitting uses the blocks of KFF on its faces */
                capped = true;
                for (auto& fm : elems[e].faces)
                    if (!msh.is_boundary(fm.first))
                        dependent_piece[piece_of.at(piece_key(fm.first, elems[e].side))] = true;
            }
        }
    }

    /* First order, upwind coupling of a cut cell (no unknown on the
     * interface), built on the coupling of fitted meshes (MEKG, MEG): there,
     * the faces lying on Gamma carry an acoustic and an elastic unknown, the
     * reconstructions and the stabilizations of both sides use them, and the
     * coupling (v_F.n, q_F) - (p_F n, w_F) only involves them; their
     * equations are local to each interface face, and their elimination gives
     * the state of the Riemann problem between the two sides, with the
     * impedances of the stabilization Z_s = tau_s, Z_f = 1 / tau_f (n out of
     * the solid):
     *   v*.n = (Z_s v.n + Z_f q.n + p - sigma_nn) / (Z_s + Z_f),
     *   v*_t = v_t - (sigma n)_t / Z_s,
     *   p*   = p + Z_f (q.n - v*.n).
     * On the interface pieces T^Gamma of the cut cells, the same states are
     * expressed pointwise, at the quadrature points of T^Gamma, with the
     * traces of the cell and dual unknowns (the elimination is done once,
     * locally to each cut cell): the primal equations get (v*.n, q) in the
     * fluid and -(p* n, w) in the solid, and the reconstructions use p* and v*
     * on T^Gamma instead of the traces of the cell unknowns. The interface
     * terms of the energy are -Z_f |q.n - v*.n|^2 - |p* - sigma_nn|^2 / Z_s -
     * |(sigma n)_t|^2 / Z_s: the coupling is dissipative.
     *
     * Local system: A over [C | G], C the dual unknowns of the elements
     * owning the reconstructions and the cell unknowns of the two sides
     * (global indices cmap), G the scaled pointwise states sqrt(w_q) x(x_q)
     * (fluid nq, solid DIM nq); the coupling is A_CC - A_CG A_GG^-1 A_GC, and
     * the interface data g_v, g_sigma enter as -A_CG A_GG^-1 F_G. */
    struct upwind_local {
        std::vector<long> cmap;
        dmat<T> ACC, ACG, AGC, AGGinv;
    };

    upwind_local upwind_system(const interface_quad<T,DIM>& iq) const {
        upwind_local U;
        size_t nq = iq.pts.size();
        size_t nGl = (1 + DIM)*nq;
        auto Es = symmetric_basis<T, DIM>();
        dvec<T> sw = iq.w.cwiseMax(T(0)).cwiseSqrt();
        std::map<long, size_t> pos;
        auto local = [&](long g) {
            auto it = pos.find(g);
            if (it != pos.end())
                return it->second;
            pos[g] = U.cmap.size();
            U.cmap.push_back(g);
            return U.cmap.size() - 1;
        };
        /* local indices of the two sides */
        struct side_idx { size_t own, e, nco; std::vector<size_t> dual, cell; };
        side_idx S[2];
        /* problems without fluid: free (no side 0, sigma* n = g_sigma, the
         * state of the free surface v* = v - (sigma n - g_sigma) / Z_s) and
         * solid2 (side 0 is the second solid, the state v_Gamma being shared
         * by the two solids: elimination of a fitted interface face) */
        bool has_f = iq.ef >= 0, solid_f = two_solids();
        for (int s = 0; s < 2; s++) {
            if (s == 0 && !has_f)
                continue;
            bool solid = (s == 1) || solid_f;
            size_t e = (s == 1) ? iq.es : size_t(iq.ef);
            S[s].e = e;
            S[s].own = elems[e].ill_cut ? size_t(elems[e].partner) : e;
            S[s].nco = solid ? DIM : 1;
            for (size_t i = 0; i < dual_len[S[s].own]; i++)
                S[s].dual.push_back(local(cell_off[S[s].own] + i));
            for (size_t i = 0; i < cell_len[e] - dual_len[e]; i++)
                S[s].cell.push_back(local(cell_off[e] + dual_len[e] + i));
        }
        size_t nC = U.cmap.size();
        dmat<T> A = dmat<T>::Zero(nC + nGl, nC + nGl);
        auto gidx = [&](bool solid, size_t q, size_t d) { return nC + (solid ? nq + DIM*q + d : q); };
        for (int s = 0; s < 2; s++) {
            if (s == 0 && !has_f)
                continue;
            bool solid = (s == 1) || solid_f;
            const auto& Si = S[s];
            const dmat<T>& C = (s == 1) ? iq.Cs : iq.Cf;
            size_t nc = C.cols();
            disk::cut_scalar_basis<Mesh> db(elems[Si.own].frame, deg.kd);
            size_t nd = db.size();
            T tau = stab_weight(Si.e);
            for (size_t q = 0; q < nq; q++) {
                dvec<T> D = db.eval_basis(iq.pts[q]);
                Eigen::Matrix<T,DIM,1> no = (s == 1) ? iq.ns[q] : Eigen::Matrix<T,DIM,1>(-iq.ns[q]);
                T w = iq.w(q);
                /* reconstruction (x_Gamma - x_T, tau n): rows dual, columns cell
                 * (-w) and pointwise state (+sqrt w); K: -B on the dual rows,
                 * B^T on the primal rows */
                auto addB = [&](size_t row, size_t col, T v) {
                    A(row, col) -= v;
                    A(col, row) += v;
                };
                for (size_t a = 0; a < nd; a++) {
                    if (solid) {
                        for (size_t cc = 0; cc < NSYM; cc++) {
                            Eigen::Matrix<T,DIM,1> tn = Es[cc] * no;
                            for (size_t d = 0; d < DIM; d++) {
                                T f = D(a) * tn(d);
                                if (f == T(0))
                                    continue;
                                addB(Si.dual[NSYM*a + cc], gidx(true, q, d), sw(q) * f);
                                for (size_t b = 0; b < nc; b++)
                                    addB(Si.dual[NSYM*a + cc], Si.cell[DIM*b + d], -w * f * C(q, b));
                            }
                        }
                    }
                    else {
                        for (size_t j = 0; j < DIM; j++) {
                            T f = D(a) * no(j);
                            addB(Si.dual[DIM*a + j], gidx(false, q, 0), sw(q) * f);
                            for (size_t b = 0; b < nc; b++)
                                addB(Si.dual[DIM*a + j], Si.cell[b], -w * f * C(q, b));
                        }
                    }
                }
                /* stabilization tau |x_T(x_q) - x_Gamma|^2 w_q, componentwise */
                for (size_t d = 0; d < Si.nco; d++) {
                    std::vector<std::pair<size_t, T>> op;
                    for (size_t b = 0; b < nc; b++)
                        op.push_back({Si.cell[Si.nco*b + d], sw(q) * C(q, b)});
                    op.push_back({gidx(solid, q, d), T(-1)});
                    for (auto& i : op)
                        for (auto& j : op)
                            A(i.first, j.first) += tau * i.second * j.second;
                }
            }
        }
        /* coupling: fluid rows + (v_Gamma.n, q_Gamma), solid rows - (p_Gamma n, w_Gamma)
         * (no fluid: unused fluid states) */
        for (size_t q = 0; q < nq; q++) {
            if (!has_f || solid_f) {
                A(gidx(false, q, 0), gidx(false, q, 0)) = T(1);
                continue;
            }
            for (size_t d = 0; d < DIM; d++) {
                A(gidx(false, q, 0), gidx(true, q, d)) += iq.ns[q](d);
                A(gidx(true, q, d), gidx(false, q, 0)) -= iq.ns[q](d);
            }
        }
        U.ACC = A.topLeftCorner(nC, nC);
        U.ACG = A.topRightCorner(nC, nGl);
        U.AGC = A.bottomLeftCorner(nGl, nC);
        /* A_GG is block diagonal by point: (p_q, v_q) */
        U.AGGinv = dmat<T>::Zero(nGl, nGl);
        for (size_t q = 0; q < nq; q++) {
            std::vector<size_t> id = {q};
            for (size_t d = 0; d < DIM; d++)
                id.push_back(nq + DIM*q + d);
            dmat<T> Bq(id.size(), id.size());
            for (size_t i = 0; i < id.size(); i++)
                for (size_t j = 0; j < id.size(); j++)
                    Bq(i, j) = A(nC + id[i], nC + id[j]);
            dmat<T> Bi = Bq.partialPivLu().inverse();
            for (size_t i = 0; i < id.size(); i++)
                for (size_t j = 0; j < id.size(); j++)
                    U.AGGinv(id[i], id[j]) = Bi(i, j);
        }
        return U;
    }

    bool two_solids() const { return opts.problem == "solid2"; }
    /* problems without fluid: interface through the pseudo-face (both
     * formulations, as the unfitted HHO methods of Burman and Ern) or, in
     * the first-order formulation, through the upwind states */
    bool pseudo_iface() const { return opts.problem != "coupled" && opts.interface == "pseudo"; }

    /* Problem solid2: weights of the pseudo-face value on the interface,
     * u* = k_s u_s + k_f u_f (traces of the cell unknowns of the first and
     * second solids): bem, the trace of the stiffer solid (larger mu, the
     * first one if equal), so that only the reconstruction of the softer
     * solid has an interface term and the penalty has its weight (Burman,
     * Ern; Burman, Duran, Ern; Burman, Ern, Mottier); mu, k = mu / (mu_s +
     * mu_f) */
    std::pair<T, T> pseudo_face_weights(const interface_quad<T,DIM>& iq) const {
        T ms = matof(iq.es).mu(), mf = matof(iq.ef).mu();
        if (opts.pf_weights == "bem")
            return ms >= mf ? std::make_pair(T(1), T(0)) : std::make_pair(T(0), T(1));
        if (opts.pf_weights == "frac") {
            /* the trace of each side weighted by the stiffness of its medium
             * and by the measure of the other side, so that the jump is lifted
             * into the larger subcell: k_s = mu_s f_f / (mu_s f_f + mu_f f_s) */
            T a = ms * iq.ff, b = mf * iq.fs;
            return {a / (a + b), b / (a + b)};
        }
        return {ms / (ms + mf), mf / (ms + mf)};
    }

    /* Problem solid2, first order: interface terms of the reconstructions
     * of the dual equations, (v* - v_o, b n_o) = k_x (v_x - v_o, b n_o) on
     * T^Gamma, with the dual test functions of the element owning the dual
     * unknowns (partner of an ill-cut subcell), as -B in the dual rows and
     * B^T in the primal rows (the primal equations are tested with the same
     * reconstructions, so that the coupling does no work besides the
     * penalty), into KTT */
    void add_pseudo_face_first_order(const interface_quad<T,DIM>& iq, std::vector<Eigen::Triplet<T>>& tri) const {
        auto Es = symmetric_basis<T, DIM>();
        auto kw = pseudo_face_weights(iq);
        for (int s = 0; s < 2; s++) {
            size_t o = (s == 0) ? iq.es : size_t(iq.ef), x = (s == 0) ? size_t(iq.ef) : iq.es;
            T kx = (s == 0) ? kw.second : kw.first;
            if (kx == T(0))
                continue;
            const dmat<T>& Co = (s == 0) ? iq.Cs : iq.Cf;
            const dmat<T>& Cx = (s == 0) ? iq.Cf : iq.Cs;
            size_t own = elems[o].ill_cut && elems[o].partner >= 0 ? size_t(elems[o].partner) : o;
            disk::cut_scalar_basis<Mesh> db(elems[own].frame, deg.kd);
            size_t nd = db.size();
            size_t ro = cell_off[o] + dual_len[o], rx = cell_off[x] + dual_len[x];
            /* local blocks summed over the quadrature points, then scattered
             * (triplets per point: tens of GB in 3D) */
            dmat<T> Lo = dmat<T>::Zero(NSYM*nd, DIM*Co.cols()), Lx = dmat<T>::Zero(NSYM*nd, DIM*Cx.cols());
            for (size_t q = 0; q < iq.pts.size(); q++) {
                dvec<T> D = db.eval_basis(iq.pts[q]);
                Eigen::Matrix<T,DIM,1> n = (s == 0) ? iq.ns[q] : Eigen::Matrix<T,DIM,1>(-iq.ns[q]);
                for (size_t a = 0; a < nd; a++)
                    for (size_t c = 0; c < NSYM; c++) {
                        Eigen::Matrix<T,DIM,1> tn = Es[c] * n;
                        for (size_t d = 0; d < DIM; d++) {
                            T f = kx * iq.w(q) * D(a) * tn(d);
                            if (f == T(0))
                                continue;
                            for (Eigen::Index b = 0; b < Co.cols(); b++)
                                Lo(NSYM*a + c, DIM*b + d) -= f * Co(q, b);
                            for (Eigen::Index b = 0; b < Cx.cols(); b++)
                                Lx(NSYM*a + c, DIM*b + d) += f * Cx(q, b);
                        }
                    }
            }
            size_t rd = cell_off[own];
            for (Eigen::Index i = 0; i < Lo.rows(); i++) {
                for (Eigen::Index j = 0; j < Lo.cols(); j++)
                    if (Lo(i, j) != T(0)) {
                        tri.emplace_back(rd + i, ro + j, -Lo(i, j));
                        tri.emplace_back(ro + j, rd + i, Lo(i, j));
                    }
                for (Eigen::Index j = 0; j < Lx.cols(); j++)
                    if (Lx(i, j) != T(0)) {
                        tri.emplace_back(rd + i, rx + j, -Lx(i, j));
                        tri.emplace_back(rx + j, rd + i, Lx(i, j));
                    }
            }
        }
    }

    /* Problem solid2, second order: interface terms of the reconstruction of
     * the element e on the pieces T^Gamma of its cells and of those of its
     * dependents, (u* - u_o, tau n_o) = k_x (u_x - u_o, tau n_o), u_o the
     * trace of the cell unknown of the subcell on the side of e, u_x that of
     * the other side; the columns of u_x are appended to B (global indices
     * in xmap). No unknown on the interface: the two sides are coupled
     * through their reconstructions. */
    void add_pseudo_face_terms(size_t e, const local_operators<Mesh>& lo, const std::vector<size_t>& pieces,
                               size_t b0cols, const std::vector<dmat<T>>& Bd,
                               const std::vector<std::vector<long>>& pmaps, dmat<T>& B, std::vector<long>& xmap) const {
        const auto& E = elems[e];
        auto Es = symmetric_basis<T, DIM>();
        size_t nd = lo.db.size();
        for (auto pi : pieces) {
            const auto& iq = iquad[pi];
            auto col_of = [&](long o) -> long {   // column of the cell block of o in B, -1: other side
                if (size_t(o) == e)
                    return 0;
                size_t c = b0cols;
                for (size_t j = 0; j < E.dependents.size(); j++) {
                    if (long(E.dependents[j]) == o)
                        return c;
                    c += Bd[j].cols();
                }
                return -1;
            };
            bool first = col_of(long(iq.es)) >= 0;
            long own = first ? long(iq.es) : iq.ef, oth = first ? iq.ef : long(iq.es);
            size_t oc = col_of(own);
            const dmat<T>& Co = first ? iq.Cs : iq.Cf;
            const dmat<T>& Cx = first ? iq.Cf : iq.Cs;
            auto kw = pseudo_face_weights(iq);
            T kx = first ? kw.second : kw.first;
            if (kx == T(0))
                continue;
            size_t xc = B.cols(), ncx = Cx.cols();
            B.conservativeResize(Eigen::NoChange, xc + DIM*ncx);
            B.rightCols(DIM*ncx).setZero();
            for (size_t q = 0; q < iq.pts.size(); q++) {
                dvec<T> D = lo.db.eval_basis(iq.pts[q]);
                Eigen::Matrix<T,DIM,1> n = first ? iq.ns[q] : Eigen::Matrix<T,DIM,1>(-iq.ns[q]);
                for (size_t a = 0; a < nd; a++)
                    for (size_t c = 0; c < NSYM; c++) {
                        Eigen::Matrix<T,DIM,1> tn = Es[c] * n;
                        for (size_t d = 0; d < DIM; d++) {
                            T f = kx * iq.w(q) * D(a) * tn(d);
                            if (f == T(0))
                                continue;
                            for (Eigen::Index b = 0; b < Co.cols(); b++)
                                B(NSYM*a + c, oc + DIM*b + d) -= f * Co(q, b);
                            for (size_t b = 0; b < ncx; b++)
                                B(NSYM*a + c, xc + DIM*b + d) += f * Cx(q, b);
                        }
                    }
            }
            xmap.insert(xmap.end(), pmaps[oth].begin(), pmaps[oth].begin() + DIM*ncx);
        }
    }

    /* Problem solid2, second order: stabilization of the two sides against
     * the pseudo-face value, sum_i tau_i |u_i - u*|^2 = (tau_s k_f^2 + tau_f
     * k_s^2) |u_s - u_f|^2 on T^Gamma, into KTT */
    /* penalty s^G of a cut cell as a local matrix on the cell unknowns of its
     * two sides (components interleaved), with its global indices */
    void pseudo_face_stab_local(const interface_quad<T,DIM>& iq, dmat<T>& Sf, std::vector<long>& gm) const {
        std::vector<Eigen::Triplet<T>> tri;
        add_pseudo_face_stabilization(iq, tri);
        std::map<long, long> loc;
        for (auto& t : tri)
            loc.emplace(t.row(), 0);
        gm.clear();
        for (auto& l : loc) {
            l.second = gm.size();
            gm.push_back(l.first);
        }
        Sf = dmat<T>::Zero(gm.size(), gm.size());
        for (auto& t : tri)
            Sf(loc.at(t.row()), loc.at(t.col())) += t.value();
    }

    void add_pseudo_face_stabilization(const interface_quad<T,DIM>& iq, std::vector<Eigen::Triplet<T>>& tri) const {
        auto kw = pseudo_face_weights(iq);
        T beta = stab_weight(iq.es) * kw.second * kw.second + stab_weight(iq.ef) * kw.first * kw.first;
        size_t ns = iq.Cs.cols(), nf = iq.Cf.cols();
        dmat<T> V(iq.pts.size(), ns + nf);
        V.leftCols(ns) = iq.Cs;
        V.rightCols(nf) = -iq.Cf;
        dmat<T> S = beta * V.transpose() * iq.w.asDiagonal() * V;
        std::vector<long> map;
        for (size_t b = 0; b < ns; b++)
            map.push_back(cell_off[iq.es] + dual_len[iq.es] + DIM*b);
        for (size_t b = 0; b < nf; b++)
            map.push_back(cell_off[iq.ef] + dual_len[iq.ef] + DIM*b);
        for (Eigen::Index i = 0; i < S.rows(); i++)
            for (Eigen::Index j = 0; j < S.cols(); j++)
                if (S(i, j) != T(0))
                    for (size_t d = 0; d < DIM; d++)
                        tri.emplace_back(map[i] + d, map[j] + d, S(i, j));
    }

    /* Upwind coupling of a cut cell: A_CC - A_CG A_GG^-1 A_GC into KTT */
    void add_upwind_coupling(const interface_quad<T,DIM>& iq, std::vector<Eigen::Triplet<T>>& tri) const {
        auto U = upwind_system(iq);
        dmat<T> K = U.ACC - U.ACG * (U.AGGinv * U.AGC);
        for (Eigen::Index i = 0; i < K.rows(); i++)
            for (Eigen::Index j = 0; j < K.cols(); j++)
                if (K(i, j) != T(0))
                    tri.emplace_back(U.cmap[i], U.cmap[j], K(i, j));
    }

    /* Cut cells: solid and fluid elements and quadrature of the interface */
    void build_interface_quadratures() {
        iquad.clear();
        std::map<size_t, std::pair<long, long>> sides;   // cut cell -> (solid, fluid) elements
        for (size_t e = 0; e < elems.size(); e++)
            for (auto c : elems[e].cut_members) {
                auto& s = sides.emplace(c, std::make_pair(-1L, -1L)).first->second;
                if (elems[e].med == medium::solid && elems[e].mat == 0) s.first = e; else s.second = e;
            }
        for (auto& cs : sides) {
            if (cs.second.first < 0 || (cs.second.second < 0 && opts.problem != "free"))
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
            disk::cut_scalar_basis<Mesh> cbs(elems[iq.es].frame, deg.kc);
            iq.Cs = basis_values(cbs, qps);
            if (iq.ef >= 0) {
                disk::cut_scalar_basis<Mesh> cbf(elems[iq.ef].frame, deg.kc);
                iq.Cf = basis_values(cbf, qps);
            }
            iq.cell = cs.first;
            {
                T mc = measure(msh, cl), m = 0;
                for (auto& qp : integrate(msh, cl, 0, elems[iq.es].side))
                    m += qp.weight();
                iq.fs = m / mc;
                iq.ff = 1 - iq.fs;
            }
            iquad.push_back(std::move(iq));
        }
    }

    /* element whose dual unknowns represent the dual variable on the element
     * (its partner for an ill-cut subcell of the cluster variant) */
    size_t dual_owner(size_t e) const {
        if (first_order && dual_len[e] == 0 && elems[e].ill_cut && elems[e].partner >= 0)
            return size_t(elems[e].partner);
        return e;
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
            disk::cut_scalar_basis<Mesh> cb(elems[e].frame, deg.kc), db(elems[dual_owner(e)].frame, deg.kd);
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
                    wf.row(q) = eq.w(q) * sol.f(eq.pts[q], t, elems[e].mat).transpose();
                dmat<T> P = eq.C.transpose() * wf;   // nc x DIM
                for (Eigen::Index b = 0; b < P.rows(); b++)
                    for (size_t d = 0; d < DIM; d++)
                        F(r + DIM*b + d) += P(b, d);
            }
        }
        for (auto& iq : iquad) {
            bool fluid = iq.ef >= 0 && !two_solids();
            size_t rs = cell_off[iq.es] + dual_len[iq.es];
            size_t rf = iq.ef >= 0 ? cell_off[iq.ef] + dual_len[iq.ef] : 0;
            dmat<T> gs(iq.w.size(), DIM);
            dvec<T> gv = dvec<T>::Zero(iq.w.size());
            for (size_t q = 0; q < iq.pts.size(); q++) {
                gs.row(q) = iq.w(q) * sol.g_sigma(iq.pts[q], iq.ns[q], t).transpose();
                if (fluid)
                    gv(q) = iq.w(q) * sol.g_v(iq.pts[q], iq.ns[q], t);
            }
            if (upwind && !pseudo_iface()) {
                /* the jumps enter the equations of the pointwise states */
                size_t nq = iq.pts.size();
                auto U = upwind_system(iq);
                /* tested with the scaled pointwise states: sqrt(w_q) g(x_q), gv and
                 * gs holding w_q g(x_q) */
                dvec<T> FG((1 + DIM)*nq);
                for (size_t q = 0; q < nq; q++) {
                    T s = iq.w(q) > T(0) ? T(1) / std::sqrt(iq.w(q)) : T(0);
                    FG(q) = gv(q) * s;
                    for (size_t d = 0; d < DIM; d++)
                        FG(nq + DIM*q + d) = gs(q, d) * s;
                }
                dvec<T> X = U.ACG * (U.AGGinv * FG);
                for (size_t i = 0; i < U.cmap.size(); i++)
                    F(U.cmap[i]) -= X(i);
                continue;
            }
            /* second order, two solids: (g_sigma, w*), w* = k_s w_s + k_f w_f */
            T ks = T(1);
            if (two_solids()) {
                auto kw = pseudo_face_weights(iq);
                ks = kw.first;
                dmat<T> Pf = kw.second * iq.Cf.transpose() * gs;
                for (Eigen::Index b = 0; b < Pf.rows(); b++)
                    for (size_t d = 0; d < DIM; d++)
                        F(rf + DIM*b + d) += Pf(b, d);
            }
            dmat<T> P = ks * iq.Cs.transpose() * gs;
            for (Eigen::Index b = 0; b < P.rows(); b++)
                for (size_t d = 0; d < DIM; d++)
                    F(rs + DIM*b + d) += P(b, d);
            if (fluid)
                F.segment(rf, iq.Cf.cols()) += iq.Cf.transpose() * gv;
        }
        return F;
    }

    /* field f at x for the solid m (functions of the point only, or of the
     * point and of the solid, problem solid2) */
    template<typename F>
    static auto at(const F& f, const point_type& x, int m) {
        if constexpr (std::is_invocable_v<const F&, const point_type&, int>)
            return f(x, m);
        else
            return f(x);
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
                    f.row(q) = eq.w(q) * at(v, eq.pts[q], elems[e].mat).transpose();
                dmat<T> P = lc.solve(eq.C.transpose() * f);
                for (size_t b = 0; b < nc; b++)
                    for (size_t d = 0; d < DIM; d++)
                        x(r + DIM*b + d) = P(b, d);
            }
            if (!first_order || dual_len[e] == 0)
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
                    auto S = at(sm, eq.pts[q], elems[e].mat);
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
     * time derivatives xt (second order, dual entries = time derivatives);
     * problem solid2: the errors of the second solid in the fluid entries */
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
            size_t r = cell_off[e] + dual_len[e], r0 = cell_off[dual_owner(e)];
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
                int m = elems[e].mat;
                T& ep = (m == 1) ? err.fluid_primal : err.solid_primal;
                T& ed = (m == 1) ? err.fluid_dual : err.solid_dual;
                for (size_t q = 0; q < nq; q++) {
                    Eigen::Matrix<T,DIM,1> vh = Eigen::Matrix<T,DIM,1>::Zero();
                    for (size_t b = 0; b < nc; b++)
                        for (size_t d = 0; d < DIM; d++)
                            vh(d) += eq.C(q, b) * x(r + DIM*b + d);
                    ep += eq.w(q) * (at(v, eq.pts[q], m) - vh).squaredNorm();
                    if (first_order) {
                        Eigen::Matrix<T,DIM,DIM> sh = Eigen::Matrix<T,DIM,DIM>::Zero();
                        for (size_t a = 0; a < nd; a++)
                            for (size_t c = 0; c < NSYM; c++)
                                sh += eq.D(q, a) * x(r0 + NSYM*a + c) * Es[c];
                        ed += eq.w(q) * (at(sm, eq.pts[q], m) - sh).squaredNorm();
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
