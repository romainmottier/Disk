/*
 * Elements of the unfitted HHO discretization of the elasto-acoustic wave
 * equations.
 *
 * An element is the part, on one side of the interface, of one cell of the
 * mesh or of an agglomerated cell (union of a few cells, see
 * agglo_operators.hpp): it carries one cell polynomial of each unknown, the
 * faces of its boundary carry the face unknowns, and the interface pieces of
 * its cut cells carry no unknown (the coupling uses the traces of the cell
 * unknowns). The side of the solid is fixed by the options; the other side
 * is fluid.
 */

#pragma once

#include <map>
#include <set>
#include <memory>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "diskpp/mesh/cut_mesh.hpp"
#include "diskpp/bases/cut_bases.hpp"
#include "../common/agglo_operators.hpp"
#include "../common/quadrature_matrices.hpp"
#include "wave_data.hpp"

namespace uwave {

template<disk::CutMesh Mesh>
struct wave_element {
    using T         = typename Mesh::coordinate_type;
    using face_type = typename Mesh::face_type;
    static const size_t DIM = Mesh::dimension;

    disk::location                              side;
    medium                                      med;
    int                                         mat = 0;     // solid: material (1: second solid, problem solid2)
    std::vector<size_t>                         members;     // cells, of which the part on "side"
    std::vector<std::pair<face_type, size_t>>   faces;       // boundary faces with a part on "side", owner cell
    std::vector<size_t>                         cut_members; // members cut by the interface
    T                                           h = 0;       // diameter of the union of the cells
    T                                           measure = 0; // measure of the part on "side"
    std::shared_ptr<const disk::cut_basis_frame<T, DIM>> frame; // orthonormal basis of the element
    size_t                                      macro = 0;   // index of the agglomerated cell
    /* polynomial extension: ill-cut subcell (its own unknowns are tied to
     * the extension of those of its partner), partner, and dependent ill-cut
     * subcells of a well-cut subcell */
    bool                                        ill_cut = false;
    long                                        partner = -1;
    std::vector<size_t>                         dependents;
    /* thin subcells tied to this element by the mass stabilization only
     * (add_mass_partners) */
    std::vector<size_t>                         mass_dependents;
};

/* Does the face fc have a part on the side "side"? */
template<disk::CutMesh Mesh>
bool
face_on_side(const Mesh& msh, const typename Mesh::face_type& fc, disk::location side)
{
    auto loc = disk::locate(msh, fc);
    if (loc != side && loc != disk::location::ON_INTERFACE)
        return false;
    return !integrate(msh, fc, 0, side).empty();
}

/* Quadrature of the part on "side" of the element */
template<disk::CutMesh Mesh>
std::vector<disk::quadrature_point<typename Mesh::coordinate_type, Mesh::dimension>>
element_quadrature(const Mesh& msh, const wave_element<Mesh>& E, size_t degree)
{
    std::vector<disk::quadrature_point<typename Mesh::coordinate_type, Mesh::dimension>> qps;
    for (auto m : E.members) {
        auto q = integrate(msh, msh[m], degree, E.side);
        qps.insert(qps.end(), q.begin(), q.end());
    }
    return qps;
}

/* Elements of the mesh: the sides of the agglomerated cells (macros), or of
 * the cells of the mesh if macros is made of single cells. The bases are
 * orthonormal on the part of each element on its side. */
template<disk::CutMesh Mesh>
std::vector<wave_element<Mesh>>
make_wave_elements(const Mesh& msh, const std::vector<macro_cell<Mesh>>& macros, bool solid_negative,
                   size_t degree, disk::cut_basis_cache<typename Mesh::coordinate_type, Mesh::dimension>* cache)
{
    using T = typename Mesh::coordinate_type;
    std::vector<wave_element<Mesh>> elems;

    auto solid_side = solid_negative ? disk::location::IN_NEGATIVE_SIDE : disk::location::IN_POSITIVE_SIDE;

    for (size_t q = 0; q < macros.size(); q++) {
        const auto& Q = macros[q];
        for (auto side : macro_sides(Q)) {
            wave_element<Mesh> E;
            E.side  = side;
            E.med   = (side == solid_side) ? medium::solid : medium::fluid;
            E.macro = q;
            E.h     = Q.h;
            std::vector<std::pair<typename Mesh::cell_type, disk::location>> pieces;
            for (auto m : Q.members) {
                auto cl = msh[m];
                bool cut = disk::is_cut(msh, cl);
                if (!cut && disk::locate(msh, cl) != side)
                    continue;
                E.members.push_back(m);
                if (cut)
                    E.cut_members.push_back(m);
                pieces.push_back(std::make_pair(cl, side));
                for (auto& qp : integrate(msh, cl, 0, side))
                    E.measure += qp.weight();
            }
            for (auto& fm : Q.faces)
                if (face_on_side(msh, fm.first, side))
                    E.faces.push_back(fm);

            if (E.members.size() == 1 && E.cut_members.empty())
                E.frame = disk::cut_cell_basis_frame(msh, msh[E.members[0]], side, degree, cache);
            else
                E.frame = disk::make_cut_basis_frame(msh, pieces, degree);
            elems.push_back(std::move(E));
        }
    }

    return elems;
}

/* Elements of the polynomial extension: all the subcells, with their own
 * unknowns. The basis of an ill-cut subcell (S, i) is orthonormal on S^i
 * united with the part T^i of its partner T, where the extension of the
 * polynomials of T is compared with those of S. Needs the pairing of
 * make_polynomial_extension. */
template<disk::CutMesh Mesh>
std::vector<wave_element<Mesh>>
make_wave_elements_extension(const Mesh& msh, bool solid_negative, size_t degree,
                             disk::cut_basis_cache<typename Mesh::coordinate_type, Mesh::dimension>* cache,
                             bool cluster_h = false, int pair_ring = 1)
{
    std::vector<wave_element<Mesh>> elems;
    auto solid_side = solid_negative ? disk::location::IN_NEGATIVE_SIDE : disk::location::IN_POSITIVE_SIDE;
    std::map<size_t, size_t> elem_of;   // 2 cell + (side == positive) -> element

    auto key = [](size_t c, disk::location side) { return 2*c + (side == disk::location::IN_POSITIVE_SIDE ? 1 : 0); };

    for (auto& cl : msh) {
        size_t c = offset(msh, cl);
        bool cut = disk::is_cut(msh, cl);
        std::vector<disk::location> sides;
        if (cut)
            sides = {disk::location::IN_NEGATIVE_SIDE, disk::location::IN_POSITIVE_SIDE};
        else
            sides = {disk::locate(msh, cl)};
        const auto& ccd = msh.cut_cell_data[c];
        for (auto side : sides) {
            wave_element<Mesh> E;
            E.side = side;
            E.med  = (side == solid_side) ? medium::solid : medium::fluid;
            E.macro = c;
            E.h = diameter(msh, cl);
            E.members = {c};
            if (cut)
                E.cut_members = {c};
            for (auto& qp : integrate(msh, cl, 0, side))
                E.measure += qp.weight();
            for (auto& fc : faces(msh, cl))
                if (face_on_side(msh, fc, side))
                    E.faces.push_back(std::make_pair(fc, c));
            E.ill_cut = cut && ccd.stabilizing_cell.has_value()
                     && ((ccd.cut == disk::cut_type::T_KO_NEG && side == disk::location::IN_NEGATIVE_SIDE)
                      || (ccd.cut == disk::cut_type::T_KO_POS && side == disk::location::IN_POSITIVE_SIDE));
            if (E.ill_cut) {
                auto T = msh[ccd.stabilizing_cell.value()];
                std::vector<std::pair<typename Mesh::cell_type, disk::location>> pieces = {{cl, side}, {T, side}};
                E.frame = disk::make_cut_basis_frame(msh, pieces, degree);
            }
            else if (!cut)
                E.frame = disk::cut_cell_basis_frame(msh, cl, side, degree, cache);
            else {
                std::vector<std::pair<typename Mesh::cell_type, disk::location>> pieces = {{cl, side}};
                E.frame = disk::make_cut_basis_frame(msh, pieces, degree);
            }
            elem_of[key(c, side)] = elems.size();
            elems.push_back(std::move(E));
        }
    }
    /* partners and dependents */
    for (size_t e = 0; e < elems.size(); e++) {
        auto& E = elems[e];
        if (!E.ill_cut)
            continue;
        size_t t = msh.cut_cell_data[E.members[0]].stabilizing_cell.value();
        auto it = elem_of.find(key(t, E.side));
        if (it == elem_of.end() || elems[it->second].ill_cut)
            throw std::logic_error("polynomial extension: the partner of an ill-cut subcell is not well cut");
        E.partner = it->second;
        elems[it->second].dependents.push_back(e);
    }
    if (pair_ring == 2) {
        /* test of the proximity assumption (not a method): each dependent is
         * re-paired with the well-cut subcell of largest relative measure that
         * shares a face with its partner but not with itself */
        std::map<std::pair<size_t, int>, std::vector<size_t>> by_face;
        for (size_t e = 0; e < elems.size(); e++)
            for (auto& fm : elems[e].faces)
                by_face[{offset(msh, fm.first), elems[e].side == disk::location::IN_POSITIVE_SIDE ? 1 : 0}].push_back(e);
        auto neighbors = [&](size_t e) {
            std::set<size_t> n;
            for (auto& fm : elems[e].faces)
                for (auto p : by_face[{offset(msh, fm.first), elems[e].side == disk::location::IN_POSITIVE_SIDE ? 1 : 0}])
                    if (p != e)
                        n.insert(p);
            return n;
        };
        auto frac = [&](size_t e) {
            typename Mesh::coordinate_type m = 0;
            for (auto c : elems[e].members)
                m += measure(msh, msh[c]);
            return elems[e].measure / m;
        };
        for (auto& E : elems)
            E.dependents.clear();
        for (size_t e = 0; e < elems.size(); e++) {
            auto& E = elems[e];
            if (!E.ill_cut)
                continue;
            auto ns = neighbors(e);
            long best = -1;
            for (auto p : neighbors(E.partner))
                if (p != e && !ns.count(p) && !elems[p].ill_cut && (best < 0 || frac(p) > frac(best)))
                    best = p;
            if (best >= 0)
                E.partner = best;
            elems[E.partner].dependents.push_back(e);
        }
    }
    if (cluster_h) {
        /* the elements of a cluster (a subcell and its dependents) take the
         * diameter of the union of their cells, as an agglomerated cell */
        for (auto& E : elems) {
            if (E.dependents.empty())
                continue;
            std::vector<typename Mesh::point_type> pts;
            auto add_pts = [&](const wave_element<Mesh>& F) {
                for (auto c : F.members)
                    for (auto& p : points(msh, msh[c]))
                        pts.push_back(p);
            };
            add_pts(E);
            for (auto d : E.dependents)
                add_pts(elems[d]);
            typename Mesh::coordinate_type h = 0;
            for (size_t i = 0; i < pts.size(); i++)
                for (size_t j = i + 1; j < pts.size(); j++)
                    h = std::max(h, (pts[i] - pts[j]).to_vector().norm());
            E.h = h;
            for (auto d : E.dependents)
                elems[d].h = h;
        }
    }
    return elems;
}

/* Mass stabilization of the thin elements (any stabilization of the
 * ill-cut cells): every element whose part on its side has a relative
 * measure below theta_mass, and which is not ill-cut (it may be the partner
 * of ill-cut subcells), is tied
 * by the mass stabilization only to the neighbor element on the same side
 * sharing a face (or else a vertex, staircase of cut cells) of largest
 * relative measure, provided it is at least theta_mass and has no partner
 * itself. The thin well-cut parts then no longer restrict the time step of
 * explicit schemes. */
template<disk::CutMesh Mesh>
void
add_mass_partners(const Mesh& msh, std::vector<wave_element<Mesh>>& elems, double theta_mass,
                  bool cluster = false, bool fat_own = true)
{
    using T = typename Mesh::coordinate_type;
    if (theta_mass <= 0)
        return;
    /* the element with its dependent ill-cut subcells (cluster: a partner
     * of the polynomial extension is thin if its cluster is, as the
     * agglomerated cell of the same subcells) */
    auto group = [&](size_t e) {
        std::vector<size_t> g{e};
        if (cluster)
            g.insert(g.end(), elems[e].dependents.begin(), elems[e].dependents.end());
        return g;
    };
    auto fraction = [&](size_t e) {
        T m = 0, mi = 0;
        for (auto d : group(e)) {
            for (auto c : elems[d].members)
                m += measure(msh, msh[c]);
            mi += elems[d].measure;
        }
        return mi / m;
    };
    /* elements sharing each (face, side) */
    std::map<std::pair<size_t, int>, std::vector<size_t>> by_face;
    for (size_t e = 0; e < elems.size(); e++)
        for (auto& fm : elems[e].faces)
            if (!msh.is_boundary(fm.first))
                by_face[{offset(msh, fm.first), elems[e].side == disk::location::IN_POSITIVE_SIDE ? 1 : 0}].push_back(e);
    std::vector<T> frac(elems.size()), own(elems.size());
    for (size_t e = 0; e < elems.size(); e++) {
        frac[e] = fraction(e);
        T m = 0;
        for (auto c : elems[e].members)
            m += measure(msh, msh[c]);
        own[e] = elems[e].measure / m;
    }
    /* do two elements (with their dependents) have cells sharing a vertex? */
    auto touch = [&](size_t ea, size_t eb) {
        for (auto da : group(ea))
        for (auto db : group(eb))
        for (auto a : elems[da].members)
            for (auto b : elems[db].members) {
                auto pa = points(msh, msh[a]);
                auto pb = points(msh, msh[b]);
                T tol = 1e-10 * diameter(msh, msh[a]);
                for (auto& x : pa)
                    for (auto& y : pb)
                        if ((x - y).to_vector().norm() <= tol)
                            return true;
            }
        return false;
    };
    size_t added = 0, diagonal = 0, second = 0, none = 0;
    for (size_t e = 0; e < elems.size(); e++) {
        auto& E = elems[e];
        if (E.partner >= 0 || E.ill_cut || frac[e] >= theta_mass)
            continue;
        /* a fat neighbor: its own subcell is fat (it carries the mass that
         * controls the thin element), whether it has dependents or not; with
         * cluster == false, the elements tied to another one are excluded */
        auto ok = [&](size_t p) {
            if (p == e || elems[p].ill_cut)
                return false;
            if (cluster && fat_own)
                return own[p] >= theta_mass;
            return elems[p].partner < 0 && frac[p] >= theta_mass;
        };
        auto score = [&](size_t p) { return (cluster && fat_own) ? own[p] : frac[p]; };
        long best = -1;
        std::vector<size_t> ring;   // face neighbors
        for (auto d : group(e))
        for (auto& fm : elems[d].faces) {
            if (msh.is_boundary(fm.first))
                continue;
            auto it = by_face.find({offset(msh, fm.first), E.side == disk::location::IN_POSITIVE_SIDE ? 1 : 0});
            for (auto p : it->second) {
                if (p != e)
                    ring.push_back(p);
                if (ok(p) && (best < 0 || score(p) > score(best)))
                    best = p;
            }
        }
        if (best < 0) {
            /* no face neighbor large enough (staircase of cut cells): the
             * neighbors through a vertex, reached through the face neighbors */
            for (auto n : ring)
                for (auto& fm : elems[n].faces) {
                    if (msh.is_boundary(fm.first))
                        continue;
                    auto it = by_face.find({offset(msh, fm.first), E.side == disk::location::IN_POSITIVE_SIDE ? 1 : 0});
                    for (auto p : it->second)
                        if (ok(p) && (best < 0 || score(p) > score(best)) && touch(e, p))
                            best = p;
                }
            if (best >= 0)
                diagonal++;
        }
        if (best < 0) {
            /* none through a vertex either (coarse simplicial meshes, where all
             * the neighbors of a cut cell can be cut): the fat elements of the
             * second ring, the neighbors of the face neighbors */
            for (auto n : ring)
                for (auto& fm : elems[n].faces) {
                    if (msh.is_boundary(fm.first))
                        continue;
                    auto it = by_face.find({offset(msh, fm.first), E.side == disk::location::IN_POSITIVE_SIDE ? 1 : 0});
                    for (auto p : it->second)
                        if (ok(p) && (best < 0 || score(p) > score(best)))
                            best = p;
                }
            if (best >= 0)
                second++;
        }
        if (best < 0) {
            /* none in the second ring either (coarse tetrahedral meshes, large
             * agglomerated cells): breadth-first search through the faces, up
             * to four rings, the closest fat element being taken */
            std::set<size_t> seen(ring.begin(), ring.end());
            seen.insert(e);
            std::vector<size_t> front(ring.begin(), ring.end());
            for (size_t r = 0; r < 4 && best < 0; r++) {
                std::vector<size_t> next;
                for (auto n : front)
                    for (auto& fm : elems[n].faces) {
                        if (msh.is_boundary(fm.first))
                            continue;
                        auto it = by_face.find({offset(msh, fm.first),
                                                E.side == disk::location::IN_POSITIVE_SIDE ? 1 : 0});
                        for (auto p : it->second)
                            if (seen.insert(p).second)
                                next.push_back(p);
                    }
                for (auto p : next)
                    if (ok(p) && (best < 0 || score(p) > score(best)))
                        best = p;
                front = next;
            }
            if (best >= 0)
                second++;
        }
        if (best < 0) {
            none++;
            continue;
        }
        E.partner = best;
        elems[best].mass_dependents.push_back(e);
        added++;
    }
    std::cout << "         mass stabilization of the small elements (theta_mass = " << theta_mass << "): " << added
              << " elements (" << diagonal << " through a vertex, " << second << " in the second or further rings), " << none
              << " without fat neighbor" << std::endl;
}

/* Media of the problem (wave_options::problem): coupled (the elements of
 * the fluid side are fluid), free (the elements of the fluid side are
 * removed: void, free surface on Gamma) or solid2 (they are made of the
 * second solid). Called before add_mass_partners. */
template<disk::CutMesh Mesh>
void
set_problem_media(std::vector<wave_element<Mesh>>& elems, const std::string& problem)
{
    if (problem == "solid2") {
        for (auto& E : elems)
            if (E.med == medium::fluid) {
                E.med = medium::solid;
                E.mat = 1;
            }
        return;
    }
    if (problem != "free")
        return;
    std::vector<long> inv(elems.size(), -1);
    std::vector<wave_element<Mesh>> kept;
    for (size_t e = 0; e < elems.size(); e++)
        if (elems[e].med == medium::solid) {
            inv[e] = kept.size();
            kept.push_back(std::move(elems[e]));
        }
    for (auto& E : kept) {
        if (E.partner >= 0)
            E.partner = inv[E.partner];
        for (auto& d : E.dependents)
            d = inv[d];
        for (auto& d : E.mass_dependents)
            d = inv[d];
    }
    elems = std::move(kept);
}

/* Symmetric matrices E_c, orthonormal for the Frobenius product: the
 * diagonal ones first, then (e_i e_j^T + e_j e_i^T)/sqrt(2), i < j */
template<typename T, size_t DIM>
std::vector<Eigen::Matrix<T, DIM, DIM>>
symmetric_basis()
{
    std::vector<Eigen::Matrix<T, DIM, DIM>> ret;
    for (size_t i = 0; i < DIM; i++) {
        Eigen::Matrix<T, DIM, DIM> E = Eigen::Matrix<T, DIM, DIM>::Zero();
        E(i,i) = 1.0;
        ret.push_back(E);
    }
    for (size_t i = 0; i < DIM; i++)
        for (size_t j = i+1; j < DIM; j++) {
            Eigen::Matrix<T, DIM, DIM> E = Eigen::Matrix<T, DIM, DIM>::Zero();
            E(i,j) = E(j,i) = 1.0/std::sqrt(2.0);
            ret.push_back(E);
        }
    return ret;
}

template<size_t DIM>
constexpr size_t sym_size() { return DIM*(DIM+1)/2; }

} // namespace uwave
