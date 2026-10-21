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
#include <memory>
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
                             disk::cut_basis_cache<typename Mesh::coordinate_type, Mesh::dimension>* cache)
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
    return elems;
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
