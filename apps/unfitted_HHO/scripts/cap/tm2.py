"""Second-order Taylor models in ball arithmetic: for all delta in [-1, 1]^2,
  x(delta) in c + a1 d1 + a2 d2 + q11 d1^2 + q12 d1 d2 + q22 d2^2 + [-e, e],
the parameters of a box being p = p_c + r * delta.  The linear and quadratic
parts are propagated exactly (their cancellations are kept); only the
remainders of order 3 are enclosed."""
from flint import arb, arb_mat
from arb_backend import ArbBackend, hull

NP = 2
NQ = 3                        # (1,1), (1,2), (2,2)
QIDX = [(0, 0), (0, 1), (1, 1)]
ZERO = arb(0)


def up(x):
    return arb(arb(x).upper())


def qprod(a, b):
    """quadratic coefficients of (a . d)(b . d)"""
    return (a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[1] * b[1])


ZA = (ZERO,) * NP
ZQ = (ZERO,) * NQ


class T2:
    __slots__ = ('c', 'a', 'q', 'e')

    def __init__(self, c, a=None, q=None, e=None):
        self.c = c if isinstance(c, arb) else ArbBackend.const(c)
        self.a = a if a is not None else ZA
        self.q = q if q is not None else ZQ
        self.e = e if e is not None else ZERO

    def is_const(self):
        return self.a is ZA and self.q is ZQ and self.e is ZERO

    @staticmethod
    def lift(x):
        return x if isinstance(x, T2) else T2(x)

    def la(self):
        s = ZERO
        for x in self.a:
            s = s + abs(x)
        return up(s)

    def lq(self):
        s = ZERO
        for x in self.q:
            s = s + abs(x)
        return up(s)

    def rad(self):
        return up(self.la() + self.lq() + self.e)

    def range(self):
        R = self.rad()
        return hull(self.c - R, self.c + R)

    def __add__(self, o):
        if not isinstance(o, T2):
            return T2(self.c + ArbBackend.const(o), self.a, self.q, self.e)
        if o.is_const():
            return T2(self.c + o.c, self.a, self.q, self.e)
        if self.is_const():
            return T2(self.c + o.c, o.a, o.q, o.e)
        return T2(self.c + o.c, tuple(x + y for x, y in zip(self.a, o.a)),
                  tuple(x + y for x, y in zip(self.q, o.q)), up(self.e + o.e))

    __radd__ = __add__

    def __neg__(self):
        if self.is_const():
            return T2(-self.c)
        return T2(-self.c, tuple(-x for x in self.a), tuple(-x for x in self.q), self.e)

    def __sub__(self, o):
        return self + (-T2.lift(o))

    def __rsub__(self, o):
        return T2.lift(o) - self

    def __mul__(self, o):
        if isinstance(o, T2) and o.is_const():
            o = o.c
        if not isinstance(o, T2):
            s = o if isinstance(o, arb) else ArbBackend.const(o)
            if self.is_const():
                return T2(self.c * s)
            return T2(self.c * s, tuple(x * s for x in self.a), tuple(x * s for x in self.q),
                      ZERO if self.e is ZERO else up(self.e * abs(s)))
        if self.is_const():
            return o * self.c
        c = self.c * o.c
        a = tuple(self.c * y + o.c * x for x, y in zip(self.a, o.a))
        pq = qprod(self.a, o.a)
        q = tuple(self.c * y + o.c * x + z for x, y, z in zip(self.q, o.q, pq))
        la, lq, la2, lq2 = self.la(), self.lq(), o.la(), o.lq()
        e = (la * lq2 + lq * la2 + lq * lq2
             + self.e * (abs(o.c) + la2 + lq2 + o.e) + o.e * (abs(self.c) + la + lq))
        return T2(c, a, q, up(e))

    __rmul__ = __mul__

    def _unary(self, f, d1, d2, d3bound):
        """f(c) + f'(c) u + f''(c) u^2 / 2 + |f'''| R^3 / 6, u = L + Q + eps"""
        R = self.rad()
        xr = hull(self.c - R, self.c + R)
        f1, f2 = d1(self.c), d2(self.c)
        la, lq, e = self.la(), self.lq(), self.e
        pq = qprod(self.a, self.a)
        q = tuple(f1 * x + f2 * y / 2 for x, y in zip(self.q, pq))
        rem = (abs(f1) * e + abs(f2) / 2 * (2 * la * lq + lq * lq + 2 * (la + lq) * e + e * e)
               + d3bound(xr) * R * R * R / 6)
        return T2(f(self.c), tuple(f1 * x for x in self.a), q, up(rem))

    def inv(self):
        xr = self.range()
        if xr.lower() <= 0 and xr.upper() >= 0:
            raise ZeroDivisionError('Taylor model: 1/x with 0 in the range')
        return self._unary(lambda c: 1 / c, lambda c: -1 / (c * c), lambda c: 2 / (c * c * c),
                           lambda r: abs(6 / (r * r * r * r)).upper())

    def __truediv__(self, o):
        if not isinstance(o, T2):
            return self * (1 / ArbBackend.const(o))
        return self * o.inv()

    def __rtruediv__(self, o):
        return T2.lift(o) * self.inv()

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        r = T2(arb(1))
        for _ in range(n):
            r = r * self
        return r

    def sqrt(self):
        return self._unary(lambda c: c.sqrt(), lambda c: 1 / (2 * c.sqrt()), lambda c: -1 / (4 * c * c.sqrt()),
                           lambda r: abs(3 / (8 * r * r * r.sqrt())).upper())

    def sin(self):
        return self._unary(lambda c: c.sin(), lambda c: c.cos(), lambda c: -c.sin(), lambda r: abs(r.cos()).upper())

    def cos(self):
        return self._unary(lambda c: c.cos(), lambda c: -c.sin(), lambda c: -c.cos(), lambda r: abs(r.sin()).upper())

    def __eq__(self, o):
        if isinstance(o, (int, float)) and o == 0:
            return self.c == 0 and all(x == 0 for x in self.a) and all(x == 0 for x in self.q) and self.e == 0
        return NotImplemented

    def __ne__(self, o):
        r = self.__eq__(o)
        return r if r is NotImplemented else not r

    __hash__ = None


def t2_hull(x, y):
    x, y = T2.lift(x), T2.lift(y)
    m = (x + y) * arb(0.5)
    d = (x - y).range()
    return T2(m.c, m.a, m.q, up(m.e + abs(d).upper() / 2))


class TM2Backend:
    zero = T2(arb(0))
    one = T2(arb(1))

    @staticmethod
    def const(x):
        if isinstance(x, T2):
            return x
        return T2(ArbBackend.const(x))

    @staticmethod
    def sqrt(x):
        return T2.lift(x).sqrt()

    @staticmethod
    def is_nonneg(x):
        return T2.lift(x).range().lower() >= 0

    @staticmethod
    def is_neg(x):
        return T2.lift(x).range().upper() < 0

    @staticmethod
    def clamp_div(num, den):
        num, den = T2.lift(num), T2.lift(den)
        if num.range().upper() <= 0:
            return T2(arb(0))
        if (num - den).range().lower() >= 0:
            return T2(arb(1))
        if den.range().lower() <= 0:
            return T2(arb(0.5), None, None, arb(0.5))
        q = num / den
        rq = q.range()
        if rq.lower() >= 0 and rq.upper() <= 1:
            return q
        lo = max(arb(0), arb(rq.lower()))
        hi = min(arb(1), arb(rq.upper()))
        if hi < lo:
            hi = lo
        return T2((lo + hi) / 2, None, None, up((hi - lo) / 2))


# ---------------------------------------------------------------------------
# matrices: (C, [A_k], [Q_kl], E)

def tmat2(L):
    L = [[T2.lift(x) for x in row] for row in L]
    C = arb_mat([[x.c for x in row] for row in L])
    A = [arb_mat([[x.a[k] for x in row] for row in L]) for k in range(NP)]
    Q = [arb_mat([[x.q[k] for x in row] for row in L]) for k in range(NQ)]
    E = arb_mat([[x.e for x in row] for row in L])
    return C, A, Q, E


def tlist2(C, A, Q, E):
    r, c = C.nrows(), C.ncols()
    return [[T2(C[i, j], tuple(A[k][i, j] for k in range(NP)), tuple(Q[k][i, j] for k in range(NQ)), up(E[i, j]))
             for j in range(c)] for i in range(r)]


def mabs(M):
    return arb_mat([[up(abs(M[i, j])) for j in range(M.ncols())] for i in range(M.nrows())])


def mup(M):
    return arb_mat([[up(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())])


def sabs(Ms):
    s = mabs(Ms[0])
    for M in Ms[1:]:
        s = s + mabs(M)
    return mup(s)


def matq(Ax, Ay):
    """quadratic coefficient matrices of (Ax . d)(Ay . d)"""
    return [Ax[0] * Ay[0], Ax[0] * Ay[1] + Ax[1] * Ay[0], Ax[1] * Ay[1]]


def tmatmul2(X, Y):
    Cx, Ax, Qx, Ex = X
    Cy, Ay, Qy, Ey = Y
    C = Cx * Cy
    A = [Cx * Ay[k] + Ax[k] * Cy for k in range(NP)]
    P = matq(Ax, Ay)
    Q = [Cx * Qy[k] + Qx[k] * Cy + P[k] for k in range(NQ)]
    aAx, aQx, aAy, aQy = sabs(Ax), sabs(Qx), sabs(Ay), sabs(Qy)
    E = (aAx * aQy + aQx * aAy + aQx * aQy + Ex * (mabs(Cy) + aAy + aQy + Ey) + (mabs(Cx) + aAx + aQx) * Ey)
    return C, A, Q, mup(E)


def ttranspose2(X):
    C, A, Q, E = X
    return C.transpose(), [a.transpose() for a in A], [q.transpose() for q in Q], E.transpose()


def tsolve2(Mm, Bm):
    """X = M^-1 B, orders 0, 1, 2 exact, remainder by a Neumann argument"""
    Cm, Am, Qm, Em = Mm
    Cb, Ab, Qb, Eb = Bm
    Minv = Cm.inv()
    X0 = Minv * Cb
    X1 = [Minv * (Ab[k] - Am[k] * X0) for k in range(NP)]
    LX1 = matq(Am, X1)
    X2 = [Minv * (Qb[k] - LX1[k] - Qm[k] * X0) for k in range(NQ)]
    N = mabs(Minv)
    aL, aQ = sabs(Am), sabs(Qm)
    Dm = aL + aQ + Em
    ND = N * Dm
    q = arb(max(sum(up(ND[i, j]) for j in range(ND.ncols())).upper() for i in range(ND.nrows())))
    if not q < 1:
        raise ArithmeticError('tsolve2: perturbation too large')
    aX0, aX1, aX2 = mabs(X0), sabs(X1), sabs(X2)
    F = N * (Eb + aL * aX2 + aQ * (aX1 + aX2) + Em * (aX0 + aX1 + aX2))
    n, m = F.nrows(), F.ncols()
    s = [up(max(arb(F[i, j].upper()) for i in range(n)) / (1 - q)) for j in range(m)]
    Sm = arb_mat([[s[j] for j in range(m)] for i in range(Dm.ncols())])
    E = F + ND * Sm
    return X0, X1, X2, mup(E)
