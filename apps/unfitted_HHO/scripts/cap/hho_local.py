#!/usr/bin/env python3
"""Local model of the second-order unfitted HHO discretization (elasticity, free
surface, polynomial extension) on a Cartesian grid of unit squares cut by a
straight line, for the computer-assisted proof of the feasibility of the
cut-independent time step (apps/unfitted_HHO/src/wave: wave_operators.hpp,
wave_system.hpp::assemble, wave_elements.hpp).

Degrees: cells P^{k+1}, faces P^k, reconstruction P^k_sym (k = 1 here, any k
supported by the formulas).  The scalar type is generic (float or arb): every
geometric quantity is a polynomial in the parameters, the clipping of the
edges by the line being the only non-polynomial operation (clamp_div), and
all the integrals are continuous when a subcell or a piece of face vanishes:
the integrals over a subcell use a vector field G n that vanishes on the line
(only the edges of the square contribute), and the face unknowns use the basis
{1, sqrt(3)(2 s / l - 1)} of the piece, whose integrals are polynomials in the
length l of the piece.

Grid: cell (i, j) = [i, i+1] x [j, j+1]; line n . x = c, solid side n . x < c.
"""
import math
from fractions import Fraction as Fr
from itertools import product

# ---------------------------------------------------------------------------
# scalar backend

class FloatBackend:
    zero = 0.0
    one = 1.0

    @staticmethod
    def const(x):
        return float(x)

    @staticmethod
    def sqrt(x):
        return math.sqrt(x)

    @staticmethod
    def clamp_div(num, den):
        """clamp(num / den, 0, 1) for den >= 0 (den = 0: 0 or 1 by the sign of num)"""
        if num <= 0:
            return 0.0
        if num >= den:
            return 1.0
        return num / den


# ---------------------------------------------------------------------------
# bivariate polynomials {(a, b): coef}

class Poly:
    __slots__ = ('t',)

    def __init__(self, t=None):
        self.t = t if t is not None else {}

    @staticmethod
    def mono(a, b, c):
        return Poly({(a, b): c})

    def __add__(self, o):
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r[k] + v if k in r else v
        return Poly(r)

    def __sub__(self, o):
        return self + o.scale(-1)

    def scale(self, s):
        return Poly({k: v * s for k, v in self.t.items()})

    def __mul__(self, o):
        if not isinstance(o, Poly):
            return self.scale(o)
        r = {}
        for (a, b), v in self.t.items():
            for (c, d), w in o.t.items():
                k = (a + c, b + d)
                r[k] = r[k] + v * w if k in r else v * w
        return Poly(r)

    def deg(self):
        return max((a + b for a, b in self.t), default=0)

    def deriv(self, j):
        r = {}
        for (a, b), v in self.t.items():
            if j == 0 and a > 0:
                r[(a - 1, b)] = v * a
            elif j == 1 and b > 0:
                r[(a, b - 1)] = v * b
        return Poly(r)

    def shift(self, dx, dy):
        """q(X, Y) = p(X + dx, Y + dy), dx and dy exact (integers or halves)"""
        r = {}
        for (a, b), v in self.t.items():
            for i in range(a + 1):
                ci = math.comb(a, i) * dx ** (a - i)
                if ci == 0:
                    continue
                for j in range(b + 1):
                    cj = math.comb(b, j) * dy ** (b - j)
                    if cj == 0:
                        continue
                    k = (i, j)
                    w = v * (ci * cj)
                    r[k] = r[k] + w if k in r else w
        return Poly(r)

    def on_line(self, x0, y0, ex, ey):
        """univariate coefficients of s -> p(x0 + s ex, y0 + s ey) (exact x0, y0, ex, ey)"""
        out = {}
        for (a, b), v in self.t.items():
            # (x0 + s ex)^a (y0 + s ey)^b
            for i in range(a + 1):
                ci = math.comb(a, i) * x0 ** (a - i) * ex ** i
                if ci == 0:
                    continue
                for j in range(b + 1):
                    cj = math.comb(b, j) * y0 ** (b - j) * ey ** j
                    if cj == 0:
                        continue
                    m = i + j
                    w = v * (ci * cj)
                    out[m] = out[m] + w if m in out else w
        return out


# ---------------------------------------------------------------------------
# geometry of a cut cell: moments of the solid part, in coordinates centered at
# the center of the cell

def poly_mul_1d(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] = r[i + j] + a * b
    return r


class AmbiguousVertex(Exception):
    pass


class InfeasibleSigns(Exception):
    pass


class CellGeometry:
    """Solid part P of the unit square centered at the origin, P = {n . X < cl}"""

    # edges A -> B of the centered square (A, B exact), outward normal
    EDGES = [((-0.5, -0.5), (1, 0), (0, -1)),   # bottom
             ((0.5, -0.5), (0, 1), (1, 0)),     # right
             ((-0.5, 0.5), (1, 0), (0, 1)),     # top
             ((-0.5, -0.5), (0, 1), (-1, 0))]   # left

    def __init__(self, B, nx, ny, cl, maxdeg, portions=None, labels=None, corners=None):
        """portions, labels ('full', 'cross', 'empty') of the edges and solid corners: given when the signs
        of the vertices are fixed (branch of a box straddling an event)"""
        self.B, self.nx, self.ny, self.cl = B, nx, ny, cl
        self.labels = labels
        # inside portions [s0, s1] of the edges
        if portions is not None:
            self.portions = portions
        else:
            self.portions = []
            for (A, d, nu) in self.EDGES:
                tA = nx * A[0] + ny * A[1] - cl
                dd = nx * d[0] + ny * d[1]
                self.portions.append(self.portion(B, tA, dd))
        # corners: the uncut squares get the exact moments (the field G would cancel badly)
        self.state = 'cut'
        if corners is not None:
            if all(corners):
                self.state = 'solid'
            elif not any(corners):
                self.state = 'void'
        else:
            tc = [nx * x + ny * y - cl for x in (-0.5, 0.5) for y in (-0.5, 0.5)]
            if all(B.is_neg(t) for t in tc):
                self.state = 'solid'
            elif all(B.is_nonneg(t) for t in tc):
                self.state = 'void'
        self.mom = {}
        for p in range(maxdeg + 1):
            for q in range(maxdeg + 1 - p):
                if self.state == 'solid':
                    self.mom[(p, q)] = B.const(square_moment(p) * square_moment(q))
                elif self.state == 'void':
                    self.mom[(p, q)] = B.zero
                else:
                    self.mom[(p, q)] = self.moment(p, q)

    @staticmethod
    def portion(B, tA, dd):
        """inside part {s in [0, 1]: tA + s dd < 0} = [s0, s1]"""
        if isinstance(dd, float) and dd == 0.0:
            return (B.zero, B.one) if tA < 0 else (B.zero, B.zero)
        if B.is_nonneg(dd):
            return (B.zero, B.clamp_div(-tA, dd))
        return (B.clamp_div(tA, -dd), B.one)

    def moment(self, p, q):
        """int_P X^p Y^q = sum over the edges of (n . nu) int G, G = sum_k f_k t^{k+1}/(k+1)"""
        B, nx, ny, cl = self.B, self.nx, self.ny, self.cl
        total = B.zero
        for e, (A, d, nu) in enumerate(self.EDGES):
            nnu = nx * nu[0] + ny * nu[1]
            s0, s1 = self.portions[e]
            # along the edge: X = A0 + s d0, Y = A1 + s d1 (polynomials in s and u)
            # f(X - u n) = (X - u nx)^p (Y - u ny)^q as polynomial in (s, u): coefs[k][m]
            # t(s) = tA + s dd
            tA = nx * A[0] + ny * A[1] - cl
            dd = nx * d[0] + ny * d[1]
            # X(s) - u nx: linear in s (exact) and u
            px = {(0, 0): B.const(A[0]), (1, 0): B.const(d[0]), (0, 1): -nx}
            py = {(0, 0): B.const(A[1]), (1, 0): B.const(d[1]), (0, 1): -ny}
            f = {(0, 0): B.one}
            for _ in range(p):
                f = _mul2(f, px)
            for _ in range(q):
                f = _mul2(f, py)
            # G(s) = sum_k f_k(s) t(s)^{k+1} / (k+1)
            tpow = [B.one]
            G = {}
            kmax = max(k for (_, k) in f)
            t1 = [tA, dd]
            tp = [B.one]
            tps = []
            for k in range(kmax + 1):
                tp = poly_mul_1d(tp, t1)
                tps.append(tp)
            for (m, k), v in f.items():
                tk = tps[k]
                for i, w in enumerate(tk):
                    G[m + i] = G.get(m + i, B.zero) + v * w * B.const(Fr(1, k + 1))
            # int_{s0}^{s1} G(s) ds (G = 0 on the line: the bounds carry no derivative)
            ng = getattr(B, 'nograd', None)
            if ng is not None:
                s0, s1 = ng(s0), ng(s1)
            acc = B.zero
            for m, v in G.items():
                acc = acc + v * (s1 ** (m + 1) - s0 ** (m + 1)) * B.const(Fr(1, m + 1))
            total = total + nnu * acc
        return total

    def integrate(self, poly):
        r = self.B.zero
        for k, v in poly.t.items():
            r = r + v * self.mom[k]
        return r


def square_moment(p):
    """int_{-1/2}^{1/2} x^p dx"""
    return Fr(0) if p % 2 else Fr(1, (p + 1) * 2 ** p)


def _mul2(f, g):
    r = {}
    for (a, b), v in f.items():
        for (c, d), w in g.items():
            k = (a + c, b + d)
            r[k] = r[k] + v * w if k in r else v * w
    return r


FloatBackend.is_nonneg = staticmethod(lambda x: x >= 0)
FloatBackend.is_neg = staticmethod(lambda x: x < 0)


# ---------------------------------------------------------------------------
# HHO data

SYM = [((1.0, 0.0), (0.0, 0.0)), ((0.0, 0.0), (0.0, 1.0))]


def sym_basis(B):
    r2 = B.one / B.sqrt(B.const(2))
    z, o = B.zero, B.one
    return [((o, z), (z, z)), ((z, z), (z, o)), ((z, r2), (r2, z))]


def scalar_basis(deg, kind='monomial'):
    """monomials (2X)^a (2Y)^b, a + b <= deg, X centered at the cell center; kind 'legendre': products of
    Legendre polynomials sqrt(2a+1) P_a(2X) sqrt(2b+1) P_b(2Y), orthonormal on the unit square (exact rational
    coefficients times square roots, as floats: any fixed basis gives the same eigenvalues)"""
    out = []
    if kind == 'monomial':
        for s in range(deg + 1):
            for b in range(s + 1):
                out.append(Poly.mono(s - b, b, float(2 ** s)))
        return out
    def leg(n):
        # coefficients of P_n(2X) in powers of X
        c = {}
        for m in range(n // 2 + 1):
            coef = (-1) ** m * math.comb(n, m) * math.comb(2 * n - 2 * m, n) / 2 ** n
            c[n - 2 * m] = coef * 2 ** (n - 2 * m)
        return c
    for s in range(deg + 1):
        for b in range(s + 1):
            a = s - b
            pa, pb = leg(a), leg(b)
            nrm = math.sqrt((2 * a + 1) * (2 * b + 1))
            out.append(Poly({(i, j): nrm * ci * cj for i, ci in pa.items() for j, cj in pb.items()}))
    return out


class Config:
    """Grid cells cut by the line, elements of the solid side, pieces of faces"""

    def __init__(self, B, nx, ny, c, cells, k=1, mu=1.0, lam=1.0, rho=1.0, eta_N=None, eta_M=1000.0,
                 eta_thin=1.0, t_of=None, fan=False, geo_class=None, vsign=None, hcross=None, basis='monomial'):
        """hcross(i, j): crossing parameter of the horizontal edge (i, j, 0) (chart of the small angles, where
        the line crosses the grid line y = j0 at x*: x* - i, without dividing by sin phi), or None"""
        self.hcross = hcross
        """t_of(x, y): n . (x, y) - c at exact points (tighter enclosures than from nx, ny, c)"""
        self.B, self.nx, self.ny, self.c = B, nx, ny, c
        self.t_of = t_of if t_of is not None else (lambda x, y: nx * x + ny * y - c)
        self.k = k
        self.kc, self.kf, self.kd = k + 1, k, k
        self.mu, self.lam, self.rho = B.const(mu), B.const(lam), B.const(rho)
        self.eta_N = B.const(eta_N if eta_N is not None else 20 * (k + 1) ** 2)
        self.eta_M, self.eta_thin = B.const(eta_M), B.const(eta_thin)
        self.h = B.sqrt(B.const(2))
        maxdeg = 2 * self.kc
        self.geo = {}
        self.vsign = vsign
        for (i, j) in cells:
            cl = -self.t_of(i + 0.5, j + 0.5)
            gc = geo_class if geo_class is not None else (CellGeometryFan if fan else CellGeometry)
            if vsign is None:
                self.geo[(i, j)] = gc(B, nx, ny, cl, maxdeg)
            else:
                edges = [(i, j, 0), (i + 1, j, 1), (i, j + 1, 0), (i, j, 1)]
                pcs = [self.piece(e) for e in edges]
                corners = [self.vertex_solid(x, y) for x in (i, i + 1) for y in (j, j + 1)]
                self.geo[(i, j)] = gc(B, nx, ny, cl, maxdeg, portions=[(p[2], p[3]) for p in pcs],
                                      labels=[self.piece_label(e) for e in edges], corners=corners)
        self.cb = scalar_basis(self.kc, basis)
        self.db = scalar_basis(self.kd, basis)
        self.E = sym_basis(B)

    def frac(self, cell):
        return self.geo[cell].mom[(0, 0)]

    # pieces of faces: edge (i, j, 0) from (i, j) to (i+1, j), (i, j, 1) from (i, j) to (i, j+1)
    def vertex_solid(self, x, y):
        if (x, y) in self.vsign:
            return self.vsign[(x, y)]
        t = self.t_of(x, y)
        if self.B.is_neg(t):
            return True
        if self.B.is_nonneg(t):
            return False
        raise AmbiguousVertex((x, y))

    def piece_label(self, edge):
        i, j, o = edge
        b = (i + 1, j) if o == 0 else (i, j + 1)
        sa, sb = self.vertex_solid(i, j), self.vertex_solid(*b)
        if sa and sb:
            return 'full'
        if not sa and not sb:
            return 'empty'
        if sa and not sb:
            return 'cross'
        raise InfeasibleSigns(edge)

    def piece(self, edge):
        """(start point, direction, s0, s1) of the solid part of the edge"""
        i, j, o = edge
        d = (1, 0) if o == 0 else (0, 1)
        tA = self.t_of(i, j)
        dd = self.nx * d[0] + self.ny * d[1]
        if self.vsign is not None:
            lab = self.piece_label(edge)
            B = self.B
            if lab == 'full':
                return (i, j), d, B.zero, B.one
            if lab == 'empty':
                return (i, j), d, B.zero, B.zero
            if o == 0 and self.hcross is not None and self.hcross(i, j) is not None:
                return (i, j), d, B.zero, self.hcross(i, j)
            return (i, j), d, B.zero, -tA / dd
        s0, s1 = CellGeometry.portion(self.B, tA, dd)
        return (i, j), d, s0, s1

    @staticmethod
    def cell_edges(cell):
        """edges of the cell with the outward normal"""
        i, j = cell
        return [((i, j, 0), (0, -1)), ((i + 1, j, 1), (1, 0)), ((i, j + 1, 0), (0, 1)), ((i, j, 1), (-1, 0))]

    def face_betas(self, poly_global_center, center, edge):
        """k = 1 interface of face_betas_k: (beta0, beta1, l)"""
        b, l = self.face_betas_k(poly_global_center, center, edge)
        return b[0], b[1], l

    def face_betas_k(self, poly_global_center, center, edge):
        """beta_j = (w, q_j)_F / l, j = 0..kf, q_j = sqrt(2j+1) P_j(2 sigma / l - 1) (Legendre on the piece, of
        squared norm l), for w = poly (centered at center) on the piece of edge, as polynomials in l (no
        division): ([beta_0, ..., beta_kf], l)"""
        B = self.B
        if not hasattr(self, '_fcache'):
            self._fcache = {}
        if edge not in self._fcache:
            (i0, j0), d, s0, s1 = self.piece(edge)
            l = s1 - s0
            # int_0^1 x^m P_j(2x - 1) dx = sum_i (-1)^(j+i) C(j,i) C(j+i,i) / (m+i+1)
            mmax = 2 * self.kc + 3
            Ls = []
            for jj in range(self.kf + 1):
                rj = B.sqrt(B.const(2 * jj + 1))
                col, lm = [], B.one
                for m in range(mmax):
                    c = sum(Fr((-1) ** (jj + ii) * math.comb(jj, ii) * math.comb(jj + ii, ii), m + ii + 1)
                            for ii in range(jj + 1))
                    col.append(lm * rj * B.const(c) if c != 0 else B.zero)
                    lm = lm * l
                Ls.append(col)
            s0zero = (s0 is B.zero) or (s0 == 0)
            self._fcache[edge] = ((i0, j0), d, s0, l, Ls, s0zero)
        (i0, j0), d, s0, l, Ls, s0zero = self._fcache[edge]
        x0, y0 = i0 - center[0], j0 - center[1]
        coef = poly_global_center.on_line(x0, y0, d[0], d[1])
        if s0zero:
            wm = coef
        else:
            wm = {}
            for m, v in coef.items():
                for r in range(m + 1):
                    cr = v * math.comb(m, r) * (s0 ** (m - r))
                    wm[r] = wm[r] + cr if r in wm else cr
        out = []
        for jj in range(self.kf + 1):
            b = B.zero
            for m, v in wm.items():
                if isinstance(v, (int, float)) and v == 0:
                    continue
                b = b + Ls[jj][m] * v
            out.append(b)
        return out, l


# ---------------------------------------------------------------------------
# moments by the fan formula on the boundary of the solid part (bounded terms)

def fan_coefficients(p, q):
    """int_{T(0, a, b)} x^p y^q = cross(a, b) sum c_{ij} a_x^i a_y^j b_x^(p-i) b_y^(q-j)"""
    out = []
    norm = Fr(math.factorial(p) * math.factorial(q), math.factorial(p + q + 2))
    for i in range(p + 1):
        for j in range(q + 1):
            out.append((i, j, norm * math.comb(i + j, i) * math.comb(p + q - i - j, p - i)))
    return out


class CellGeometryFan(CellGeometry):
    """Same as CellGeometry, the moments of a cut cell being computed by the fan formula on the
    boundary of the solid part: the parts of the edges (bottom, right, top, left, clamped) and the
    chord, whose ends P1 (on the left or top edge) and P2 (on the bottom or right edge) are
    continuous; for normals n = (nx, ny) with nx >= 0, ny > 0 (solid below the line)."""

    @staticmethod
    def portion(B, tA, dd):
        # dd >= 0 on every edge for these normals; a ball of nx = sin(phi) at phi = 0 dips below 0 by rounding,
        # which must not select the branch of the decreasing edges
        if B.__name__ == 'ArbBackend' and not B.is_neg(dd):
            return (B.zero, B.clamp_div(-tA, dd))
        return CellGeometry.portion(B, tA, dd)

    def moment(self, p, q):
        B = self.B
        if not hasattr(self, '_segs'):
            self._segs = self.boundary()
        coefs = [(i, j, B.const(c)) for (i, j, c) in fan_coefficients(p, q)]
        total = B.zero
        for (a, b) in self._segs:
            cr = a[0] * b[1] - a[1] * b[0]
            acc = B.zero
            for (i, j, c) in coefs:
                acc = acc + c * (a[0] ** i) * (a[1] ** j) * (b[0] ** (p - i)) * (b[1] ** (q - j))
            total = total + cr * acc
        return total

    def boundary(self):
        """ccw segments of the boundary of the solid part"""
        B = self.B
        h = B.const(Fr(1, 2))
        mh = -h
        (s0b, s1b), (s0r, s1r), (s0t, s1t), (s0l, s1l) = self.portions
        # edge points (exact corners + s along the edge)
        bot = ((mh, mh), (mh + s1b, mh))           # bottom: from (-1/2,-1/2) to the right
        rgt = ((h, mh), (h, mh + s1r))             # right: upwards
        top = ((mh + s1t, h), (mh, h))             # top: from x = -1/2 + s1t to the left
        lft = ((mh, mh + s1l), (mh, mh))           # left: downwards
        # chord: P2 = end of the solid part of bottom+right, P1 = end of the solid part of left+top
        if self.labels is not None:
            P2 = rgt[1] if self.labels[0] == 'full' else bot[1]
            P1 = top[0] if self.labels[3] == 'full' else lft[0]
            return [bot, rgt, (P2, P1), top, lft]
        P2 = rgt[1] if B.is_nonneg(s1b - 1) else bot[1]
        if not (B.is_nonneg(s1b - 1) or B.is_neg(s1b - 1)):
            P2 = (hull_pt(B, bot[1][0], rgt[1][0]), hull_pt(B, bot[1][1], rgt[1][1]))
        P1 = top[0] if B.is_nonneg(s1l - 1) else lft[0]
        if not (B.is_nonneg(s1l - 1) or B.is_neg(s1l - 1)):
            P1 = (hull_pt(B, top[0][0], lft[0][0]), hull_pt(B, top[0][1], lft[0][1]))
        return [bot, rgt, (P2, P1), top, lft]


def hull_pt(B, x, y):
    """the two formulas of a chord end agree at the corner where they switch: hull of both values and
    (generalized gradient) of both gradients"""
    from arb_backend import hull
    from flint import arb
    hl = lambda a, b: hull(min(arb(a).lower(), arb(b).lower()), max(arb(a).upper(), arb(b).upper()))
    if B.__name__ == 'ArbBackend':
        return hl(x, y)
    if B.__name__ == 'TMBackend':
        from tm import tm_hull
        return tm_hull(x, y)
    if B.__name__ == 'TM2Backend':
        from tm2 import t2_hull
        return t2_hull(x, y)
    if B.__name__ == 'DualBackend':
        from dual import D
        x, y = D.lift(x), D.lift(y)
        return D(hl(x.v, y.v), tuple(hl(a, b) for a, b in zip(x.g, y.g)))
    raise ArithmeticError('ambiguous chord end')


# ---------------------------------------------------------------------------
# moments by the field G n (G = 0 on the line), branch by branch: on an edge with
# t(s) = dd (s - s*), dd >= 0, the solid part is [0, clamp(s*)] and
#   cross (0 <= s* <= 1): int_0^{s*} G = sum_k dd^{k+1}/(k+1) int_{-s*}^0 f_k(s* + sig) sig^{k+1} dsig,
#   full (s* >= 1):       int_0^1 G,      empty (s* <= 0): 0,
# smooth formulas that agree to first order where they switch (G vanishes at s*): the hull of two
# branches costs O(r^2) only.

def _poly1_mul(p, q, B):
    r = [B.zero] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] = r[i + j] + a * b
    return r


class CellGeometryG2(CellGeometry):

    def moment(self, p, q):
        B = self.B
        nx, ny, cl = self.nx, self.ny, self.cl
        total = B.zero
        for e, (A, d, nu) in enumerate(self.EDGES):
            nnu = nx * nu[0] + ny * nu[1]
            tA = nx * A[0] + ny * A[1] - cl
            dd = nx * d[0] + ny * d[1]
            # f(X - u n) along the edge, X = A + s d: coefficients F[(m, k)] of s^m u^k
            px = {(0, 0): B.const(A[0]), (1, 0): B.const(d[0]), (0, 1): -nx}
            py = {(0, 0): B.const(A[1]), (1, 0): B.const(d[1]), (0, 1): -ny}
            f = {(0, 0): B.one}
            for _ in range(p):
                f = _mul2(f, px)
            for _ in range(q):
                f = _mul2(f, py)
            kmax = max(k for (_, k) in f)
            # which branches are possible
            if B.is_neg(tA) and B.is_neg(tA + dd):
                branches = ['full']
            elif B.is_nonneg(tA) and B.is_nonneg(tA + dd):
                branches = ['empty']
            else:
                if not B.is_nonneg(dd - B.const(Fr(1, 10 ** 6))):
                    raise ArithmeticError('G2 moments: edge nearly parallel to the line')
                sst = -tA / dd
                branches = []
                if not B.is_neg(sst) and not B.is_neg(1 - sst):
                    branches.append('cross')
                if not B.is_neg(sst - 1):
                    branches.append('full')
                if not B.is_neg(-sst):
                    branches.append('empty')
                if len(branches) > 1 and 'cross' not in branches:
                    branches.append('cross')
            vals = []
            for br in branches:
                if br == 'empty':
                    vals.append(B.zero)
                elif br == 'full':
                    G = {}
                    t1 = [tA, dd]
                    tp = [B.one]
                    tps = []
                    for k in range(kmax + 1):
                        tp = _poly1_mul(tp, t1, B)
                        tps.append(tp)
                    acc = B.zero
                    for (m, k), v in f.items():
                        for i, w in enumerate(tps[k]):
                            acc = acc + v * w * B.const(Fr(1, (k + 1) * (m + i + 1)))
                    vals.append(acc)
                else:
                    sst = -tA / dd
                    # f_k(s* + sig) = sum_j c_{kj} sig^j
                    acc = B.zero
                    spow = [B.one]
                    for _ in range(p + q + kmax + 3):
                        spow.append(spow[-1] * sst)
                    ddp = [B.one]
                    for _ in range(kmax + 2):
                        ddp.append(ddp[-1] * dd)
                    for (m, k), v in f.items():
                        # s^m = (s* + sig)^m = sum_j C(m, j) s*^(m-j) sig^j
                        for j in range(m + 1):
                            cj = v * math.comb(m, j) * spow[m - j]
                            ex = j + k + 1
                            # int_{-s*}^0 sig^ex = -(-s*)^(ex+1)/(ex+1) = (-1)^ex s*^(ex+1)/(ex+1)
                            sign = 1 if ex % 2 == 0 else -1
                            acc = acc + cj * ddp[k + 1] * spow[ex + 1] * B.const(Fr(sign, (k + 1) * (ex + 1)))
                    vals.append(acc)
            if len(vals) == 1:
                val = vals[0]
            else:
                val = vals[0]
                for v2 in vals[1:]:
                    val = _hull_any(B, val, v2)
            total = total + nnu * val
        return total


def _hull_any(B, x, y):
    if B.__name__ == 'TM2Backend':
        from tm2 import t2_hull
        return t2_hull(x, y)
    if B.__name__ == 'TMBackend':
        from tm import tm_hull
        return tm_hull(x, y)
    if B.__name__ == 'ArbBackend':
        from arb_backend import hull
        from flint import arb
        return hull(min(arb(x).lower(), arb(y).lower()), max(arb(x).upper(), arb(y).upper()))
    raise ArithmeticError('ambiguous branch')
