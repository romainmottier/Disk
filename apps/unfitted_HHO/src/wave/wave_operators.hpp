/*
 * Local operators of the unfitted HHO discretization of the elasto-acoustic
 * wave equations, on an element (see wave_elements.hpp).
 *
 * Local unknowns of an element with nf faces (cell basis of degree kc, face
 * basis of degree kf, reconstruction / dual space of degree kd):
 *  - fluid: [ p_T (nc) | p_F1 (fbs) | ... ]         reconstruction G in P^kd(R^d)
 *  - solid: [ v_T (d nc) | v_F1 (d fbs) | ... ]     reconstruction E in P^kd(R^dxd_sym)
 * the vector unknowns being interleaved (d a + e). The dual space is indexed
 * by d a + e (fluid) and by nsym a + c (solid, matrices E_c of
 * symmetric_basis).
 */

#pragma once

#include <vector>

#include <Eigen/Dense>

#include "wave_elements.hpp"

namespace uwave {

template<typename T>
using dmat = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;

template<typename T>
using dvec = Eigen::Matrix<T, Eigen::Dynamic, 1>;

/* Degrees of the discretization */
struct wave_degrees {
    size_t kc;  // cell
    size_t kf;  // faces
    size_t kd;  // reconstruction (dual variable of the first-order formulation)
};

template<disk::CutMesh Mesh>
class local_operators {

    using T = typename Mesh::coordinate_type;
    static const size_t DIM = Mesh::dimension;
    static const size_t NSYM = sym_size<DIM>();

    const Mesh&                                     msh;
    const wave_element<Mesh>&                       E;
    wave_degrees                                    deg;
    const disk::cut_basis_options<T, DIM>&          bopt;

public:
    disk::cut_scalar_basis<Mesh>    cb;   // cell basis
    disk::cut_scalar_basis<Mesh>    db;   // dual / reconstruction basis
    size_t                          nc, nd, fbs, nf;

    local_operators(const Mesh& m, const wave_element<Mesh>& e, const wave_degrees& d,
                    const disk::cut_basis_options<T, DIM>& opt)
        : msh(m), E(e), deg(d), bopt(opt), cb(e.frame, d.kc), db(e.frame, d.kd)
    {
        nc  = cb.size();
        nd  = db.size();
        fbs = disk::cut_face_basis<Mesh>::size(d.kf);
        nf  = E.faces.size();
    }

    /* number of components of the primal unknown */
    size_t ncomp() const { return E.med == medium::solid ? DIM : 1; }
    /* number of rows of the dual space */
    size_t dual_size() const { return E.med == medium::solid ? NSYM*nd : DIM*nd; }
    size_t cell_size() const { return ncomp()*nc; }
    size_t face_size() const { return ncomp()*fbs; }
    size_t primal_size() const { return cell_size() + nf*face_size(); }

    /* (phi_a, phi_b) on the element, for the scalar basis b of degree k */
    dmat<T> scalar_mass(const disk::cut_scalar_basis<Mesh>& b) const {
        auto qps = element_quadrature(msh, E, 2*b.degree());
        auto V = basis_values(b, qps);
        return weighted_product(V, quadrature_weights(qps), V);
    }

    /* Right-hand side of the reconstruction: rows = dual space, columns =
     * primal unknowns [cell | faces]. Fluid: (G p, r) = (grad p_T, r) +
     * sum_F (p_F - p_T, r.n)_F; solid: (E v, tau) = (eps(v_T), tau) +
     * sum_F (v_F - v_T, tau n)_F. No term on the interface: the
     * reconstruction uses the trace of the cell unknown there. */
    dmat<T> reconstruction_rhs(bool with_faces = true) const {
        dmat<T> B = dmat<T>::Zero(dual_size(), primal_size());

        /* cell term */
        {
            auto qps = element_quadrature(msh, E, deg.kd + std::max<size_t>(deg.kc, 1) - 1);
            auto w  = quadrature_weights(qps);
            auto D  = basis_values(db, qps);
            auto dC = basis_gradients<DIM>(cb, qps);
            for (size_t j = 0; j < DIM; j++) {
                dmat<T> P = weighted_product(D, w, dC[j]);  // (phi_a, d_j phi_b)
                if (E.med == medium::fluid)
                    add_component_rows<DIM>(B, 0, P, j);
                else
                    add_sym_term(B, 0, P, [&](const Eigen::Matrix<T,DIM,DIM>& Ec, size_t e) { return Ec(e, j); });
            }
        }
        if (with_faces)
            add_face_terms(B, E, cb);
        return B;
    }

    /* Polynomial extension: contribution of the unknowns of the dependent
     * ill-cut subcell S to the reconstruction of this element, the test
     * functions being extended to S: sum_F (v_F - v_S, tau^+ n_S)_F over the
     * faces of S^i. Columns: primal unknowns of S [cell | faces]. */
    dmat<T> dependent_reconstruction(const wave_element<Mesh>& S, bool with_cell = false) const {
        disk::cut_scalar_basis<Mesh> cbS(S.frame, deg.kc);
        size_t cols = ncomp()*(cbS.size() + S.faces.size()*fbs);
        dmat<T> B = dmat<T>::Zero(dual_size(), cols);
        add_face_terms(B, S, cbS);
        if (with_cell) {
            /* cell term on S^i, (grad v_S, r^+) or (eps(v_S), tau^+) (reconstruction
             * of the cluster, L2 product on T^i united with its dependents) */
            auto qps = element_quadrature(msh, S, deg.kd + std::max<size_t>(deg.kc, 1) - 1);
            auto w  = quadrature_weights(qps);
            auto D  = basis_values(db, qps);
            auto dC = basis_gradients<DIM>(cbS, qps);
            for (size_t j = 0; j < DIM; j++) {
                dmat<T> P = weighted_product(D, w, dC[j]);
                if (E.med == medium::fluid)
                    add_component_rows<DIM>(B, 0, P, j);
                else
                    add_sym_term(B, 0, P, [&](const Eigen::Matrix<T,DIM,DIM>& Ec, size_t e) { return Ec(e, j); });
            }
        }
        return B;
    }

    /* (phi_a, phi_b) on another element S, for the scalar basis b of this
     * element (extension of its polynomials to S) */
    dmat<T> scalar_mass_on(const disk::cut_scalar_basis<Mesh>& b, const wave_element<Mesh>& S) const {
        auto qps = element_quadrature(msh, S, 2*b.degree());
        auto V = basis_values(b, qps);
        return weighted_product(V, quadrature_weights(qps), V);
    }

    /* mass of the dual variable for a given scalar mass M of the dual basis */
    dmat<T> dual_mass_from(const dmat<T>& M, const materials<T>* mt) const {
        if (E.med == medium::fluid) {
            T c = mt ? mt->rho_f : T(1);
            return c * vector_mass<DIM>(M);
        }
        T a = 1, beta = 0;
        if (mt) {
            a = 1.0/(2.0*mt->mu());
            beta = mt->lambda()/(DIM*mt->lambda() + 2.0*mt->mu());
        }
        return a * (sym_mass(M) - beta * trace_mass(M));
    }

    /* (u_S - u^+, w_S - w^+) on the part of this element, for the scalar
     * bases bt of this element and bs of S: matrix over [this | S] */
    dmat<T> extension_scalar_penalty(const disk::cut_scalar_basis<Mesh>& bt,
                                     const disk::cut_scalar_basis<Mesh>& bs) const {
        auto qps = element_quadrature(msh, E, bt.degree() + bs.degree());
        auto w  = quadrature_weights(qps);
        auto Vt = basis_values(bt, qps);
        auto Vs = basis_values(bs, qps);
        size_t n1 = bt.size(), n2 = bs.size();
        dmat<T> R = dmat<T>::Zero(n1 + n2, n1 + n2);
        R.block(0, 0, n1, n1)   = weighted_product(Vt, w, Vt);
        R.block(n1, n1, n2, n2) = weighted_product(Vs, w, Vs);
        R.block(0, n1, n1, n2)  = -weighted_product(Vt, w, Vs);
        R.block(n1, 0, n2, n1)  = R.block(0, n1, n1, n2).transpose();
        return R;
    }

    /* Coefficient matrix of the components: identity (vectors) or C^-1 in
     * the basis E_c (solid dual, null material: identity) */
    dmat<T> sym_compliance(const materials<T>* mt) const {
        auto Es = symmetric_basis<T, DIM>();
        dmat<T> Q = dmat<T>::Identity(NSYM, NSYM);
        if (!mt)
            return Q;
        T beta = mt->lambda()/(DIM*mt->lambda() + 2.0*mt->mu());
        for (size_t c = 0; c < NSYM; c++)
            for (size_t c2 = 0; c2 < NSYM; c2++)
                Q(c, c2) -= beta * Es[c].trace() * Es[c2].trace();
        return Q / (2.0*mt->mu());
    }

    /* R (x) Q with the components interleaved (index nc i + c) */
    static dmat<T> kron(const dmat<T>& R, const dmat<T>& Q) {
        size_t nc = Q.rows();
        dmat<T> out = dmat<T>::Zero(nc*R.rows(), nc*R.cols());
        for (Eigen::Index i = 0; i < R.rows(); i++)
            for (Eigen::Index j = 0; j < R.cols(); j++)
                if (R(i,j) != T(0))
                    out.block(nc*i, nc*j, nc, nc) = R(i,j) * Q;
        return out;
    }

    /* Least-squares stabilization (Lehrenfeld-Schoeberl if kc > kf) with
     * weight "weight": sum_F weight (Pi_F u_T - u_F, Pi_F w_T - w_F)_F,
     * componentwise for the solid. Columns [cell | faces]. */
    dmat<T> stabilization(T weight) const {
        size_t ns = nc + nf*fbs;
        dmat<T> S = dmat<T>::Zero(ns, ns);
        for (size_t i = 0; i < nf; i++) {
            const auto& fc = E.faces[i].first;
            disk::cut_face_basis<Mesh> fb(msh, fc, deg.kf, E.side, bopt);
            auto qps = integrate(msh, fc, deg.kf + deg.kc, E.side);
            if (qps.empty())
                continue;
            auto w = quadrature_weights(qps);
            auto F = basis_values(fb, qps);
            dmat<T> MF = weighted_product(F, w, F);
            dmat<T> TF = weighted_product(F, w, basis_values(cb, qps));
            dmat<T> op = dmat<T>::Zero(fbs, ns);
            op.block(0, 0, fbs, nc) = MF.ldlt().solve(TF);
            op.block(0, nc + i*fbs, fbs, fbs) = -dmat<T>::Identity(fbs, fbs);
            S += weight * op.transpose() * MF * op;
        }
        return expand_components(S);
    }

    /* Face part sigma* of the stabilization: sum_F (u_F, w_F)_F (unit
     * weight), columns [cell | faces] */
    dmat<T> face_mass() const {
        size_t ns = nc + nf*fbs;
        dmat<T> S = dmat<T>::Zero(ns, ns);
        for (size_t i = 0; i < nf; i++) {
            const auto& fc = E.faces[i].first;
            disk::cut_face_basis<Mesh> fb(msh, fc, deg.kf, E.side, bopt);
            auto qps = integrate(msh, fc, 2*deg.kf, E.side);
            if (qps.empty())
                continue;
            auto F = basis_values(fb, qps);
            S.block(nc + i*fbs, nc + i*fbs, fbs, fbs) = weighted_product(F, quadrature_weights(qps), F);
        }
        return expand_components(S);
    }

    /* Mass of the dual variable, weighted by the material: fluid rho_f (q, r),
     * solid (C^-1 sigma, tau). Unweighted (identity coefficient) if
     * material is null. */
    dmat<T> dual_mass(const materials<T>* mt) const {
        dmat<T> M = scalar_mass(db);
        if (E.med == medium::fluid) {
            T c = mt ? mt->rho_f : T(1);
            return c * vector_mass<DIM>(M);
        }
        /* C^-1 tau = (tau - beta tr(tau) I) / (2 mu), beta = lambda / (d lambda + 2 mu) */
        T a = 1, beta = 0;
        if (mt) {
            a = 1.0/(2.0*mt->mu());
            beta = mt->lambda()/(DIM*mt->lambda() + 2.0*mt->mu());
        }
        return a * (sym_mass(M) - beta * trace_mass(M));
    }

    /* (tr tau, tr tau') for the dual basis of the solid */
    dmat<T> trace_mass(const dmat<T>& M) const {
        auto Es = symmetric_basis<T, DIM>();
        dmat<T> R = dmat<T>::Zero(NSYM*nd, NSYM*nd);
        for (size_t a = 0; a < nd; a++)
            for (size_t b = 0; b < nd; b++)
                for (size_t c = 0; c < NSYM; c++)
                    for (size_t c2 = 0; c2 < NSYM; c2++)
                        R(NSYM*a + c, NSYM*b + c2) = M(a,b) * Es[c].trace() * Es[c2].trace();
        return R;
    }

    dmat<T> sym_mass(const dmat<T>& M) const {
        dmat<T> R = dmat<T>::Zero(NSYM*nd, NSYM*nd);
        for (size_t a = 0; a < nd; a++)
            for (size_t b = 0; b < nd; b++)
                for (size_t c = 0; c < NSYM; c++)
                    R(NSYM*a + c, NSYM*b + c) = M(a,b);
        return R;
    }

    /* Mass of the primal cell unknown, weighted by coeff */
    dmat<T> cell_mass(T coeff) const {
        dmat<T> M = scalar_mass(cb);
        if (E.med == medium::fluid)
            return coeff * M;
        return coeff * vector_mass<DIM>(M);
    }

private:
    /* Face terms of the reconstruction, for the faces of the element F
     * (this element or a dependent ill-cut subcell) with the cell basis
     * cbF: sum_F (v_F - v_F_cell, tau n_F)_F, columns [cell | faces] of F */
    void add_face_terms(dmat<T>& B, const wave_element<Mesh>& F, const disk::cut_scalar_basis<Mesh>& cbF) const {
        size_t csz = ncomp()*cbF.size();
        for (size_t i = 0; i < F.faces.size(); i++) {
            const auto& fc = F.faces[i].first;
            Eigen::Matrix<T, DIM, 1> n = normal(msh, msh[F.faces[i].second], fc);
            disk::cut_face_basis<Mesh> fb(msh, fc, deg.kf, F.side, bopt);
            auto qps = integrate(msh, fc, deg.kd + std::max(deg.kf, deg.kc), F.side);
            if (qps.empty())
                continue;
            auto w = quadrature_weights(qps);
            auto D = basis_values(db, qps);
            dmat<T> GF = weighted_product(D, w, basis_values(fb, qps));
            dmat<T> GC = weighted_product(D, w, basis_values(cbF, qps));
            size_t fo = csz + i*face_size();
            if (E.med == medium::fluid) {
                for (size_t j = 0; j < DIM; j++) {
                    add_component_rows<DIM>(B, fo, GF, j, T(n(j)));
                    add_component_rows<DIM>(B, 0, GC, j, T(-n(j)));
                }
            }
            else {
                auto tn = [&](const Eigen::Matrix<T,DIM,DIM>& Ec, size_t e) { return T((Ec*n)(e)); };
                add_sym_term(B, fo, GF, tn);
                add_sym_term(B, 0, GC, tn, -1.0);
            }
        }
    }

    /* B(nsym a + c, col0 + d b + e) += scale * coef(E_c, e) P(a, b) */
    template<typename Coef>
    void add_sym_term(dmat<T>& B, size_t col0, const dmat<T>& P, const Coef& coef, T scale = 1) const {
        auto Es = symmetric_basis<T, DIM>();
        for (size_t c = 0; c < NSYM; c++)
            for (size_t e = 0; e < DIM; e++) {
                T s = scale * coef(Es[c], e);
                if (s == T(0))
                    continue;
                for (Eigen::Index a = 0; a < P.rows(); a++)
                    for (Eigen::Index b = 0; b < P.cols(); b++)
                        B(NSYM*a + c, col0 + DIM*b + e) += s * P(a, b);
            }
    }

    /* Scalar matrix with columns [cell (nc) | faces (nf fbs)] to the layout
     * of the primal unknowns (componentwise for the solid) */
    dmat<T> expand_components(const dmat<T>& S) const {
        if (E.med == medium::fluid)
            return S;
        auto map = [&](size_t i, size_t e) {
            if (i < nc)
                return DIM*i + e;
            return DIM*nc + DIM*(i - nc) + e;
        };
        dmat<T> R = dmat<T>::Zero(DIM*S.rows(), DIM*S.cols());
        for (Eigen::Index i = 0; i < S.rows(); i++)
            for (Eigen::Index j = 0; j < S.cols(); j++)
                for (size_t e = 0; e < DIM; e++)
                    R(map(i,e), map(j,e)) = S(i,j);
        return R;
    }
};

/* Coupling on the interface piece of the cut cell cl between the solid
 * element Es and the fluid element Ef: I(d b + e, a) = (phi^s_b ns_e, phi^f_a)
 * over T^Gamma, ns pointing out of the solid. */
template<disk::CutMesh Mesh>
dmat<typename Mesh::coordinate_type>
interface_coupling(const Mesh& msh, size_t cl, const disk::cut_scalar_basis<Mesh>& cbs,
                   const disk::cut_scalar_basis<Mesh>& cbf, bool solid_negative)
{
    using T = typename Mesh::coordinate_type;
    static const size_t DIM = Mesh::dimension;
    auto c = msh[cl];
    size_t deg = cbs.degree() + cbf.degree();
    auto qps = disk::integrate_interface(msh, c, deg, disk::location::IN_NEGATIVE_SIDE);
    auto nrm = disk::interface_normals(msh, c, deg);
    auto Vs = basis_values(cbs, qps);
    auto Vf = basis_values(cbf, qps);
    auto w  = quadrature_weights(qps);
    dmat<T> I = dmat<T>::Zero(DIM*cbs.size(), cbf.size());
    T sgn = solid_negative ? T(1) : T(-1);
    for (size_t e = 0; e < DIM; e++) {
        qm_vector<T> we(w.size());
        for (Eigen::Index q = 0; q < w.size(); q++)
            we(q) = sgn * w(q) * nrm[q](e);
        dmat<T> P = weighted_product(Vs, we, Vf);
        for (Eigen::Index b = 0; b < P.rows(); b++)
            I.row(DIM*b + e) += P.row(b);
    }
    return I;
}

} // namespace uwave
