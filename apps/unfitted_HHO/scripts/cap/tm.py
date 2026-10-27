"""First-order Taylor models in ball arithmetic (affine arithmetic with a
remainder): x(delta) in c + a . delta + [-e, e] for all delta in [-1, 1]^NP,
the parameters of a box being p = p_c + r * delta.  The linear parts are
propagated exactly (the cancellations are kept), only the quadratic
remainders are enclosed: the widths are O(r^2)."""
from flint import arb, arb_mat
from arb_backend import ArbBackend, hull

NP = 2
ZERO = arb(0)


def up(x):
    """exact point >= x"""
    return arb(arb(x).upper())


class T:
    __slots__ = ('c', 'a', 'e')

    def __init__(self, c, a=None, e=None):
        self.c = c if isinstance(c, arb) else ArbBackend.const(c)
        self.a = a if a is not None else (ZERO,) * NP
        self.e = e if e is not None else ZERO

    @staticmethod
    def lift(x):
        return x if isinstance(x, T) else T(x)

    def lin(self):
        """bound of |a . delta|"""
        s = ZERO
        for x in self.a:
            s = s + abs(x)
        return up(s)

    def rad(self):
        return up(self.lin() + self.e)

    def range(self):
        R = self.rad()
        return hull(self.c - R, self.c + R)

    def __add__(self, o):
        if not isinstance(o, T):
            return T(self.c + ArbBackend.const(o), self.a, self.e)
        return T(self.c + o.c, tuple(x + y for x, y in zip(self.a, o.a)), up(self.e + o.e))

    __radd__ = __add__

    def __neg__(self):
        return T(-self.c, tuple(-x for x in self.a), self.e)

    def __sub__(self, o):
        return self + (-T.lift(o))

    def __rsub__(self, o):
        return T.lift(o) - self

    def __mul__(self, o):
        if not isinstance(o, T):
            s = ArbBackend.const(o)
            return T(self.c * s, tuple(x * s for x in self.a), up(self.e * abs(s)))
        e = abs(self.c) * o.e + abs(o.c) * self.e + (self.lin() + self.e) * (o.lin() + o.e)
        return T(self.c * o.c, tuple(self.c * y + o.c * x for x, y in zip(self.a, o.a)), up(e))

    __rmul__ = __mul__

    def _unary(self, f, df, d2bound):
        """f(c) + f'(c)(x - c) + remainder, |f''| <= d2bound(range)"""
        R = self.rad()
        xr = hull(self.c - R, self.c + R)
        d = df(self.c)
        e = abs(d) * self.e + d2bound(xr) * R * R / 2
        return T(f(self.c), tuple(d * x for x in self.a), up(e))

    def inv(self):
        xr = self.range()
        if xr.lower() <= 0 and xr.upper() >= 0:
            raise ZeroDivisionError('Taylor model: 1/x with 0 in the range')
        return self._unary(lambda c: 1 / c, lambda c: -1 / (c * c), lambda r: abs(2 / (r * r * r)).upper())

    def __truediv__(self, o):
        if not isinstance(o, T):
            return self * (1 / ArbBackend.const(o))
        return self * o.inv()

    def __rtruediv__(self, o):
        return T.lift(o) * self.inv()

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        r = T(arb(1))
        for _ in range(n):
            r = r * self
        return r

    def sqrt(self):
        return self._unary(lambda c: c.sqrt(), lambda c: 1 / (2 * c.sqrt()),
                           lambda r: abs(1 / (4 * r * r.sqrt())).upper())

    def sin(self):
        return self._unary(lambda c: c.sin(), lambda c: c.cos(), lambda r: abs(r.sin()).upper())

    def cos(self):
        return self._unary(lambda c: c.cos(), lambda c: -c.sin(), lambda r: abs(r.cos()).upper())

    def __eq__(self, o):
        if isinstance(o, (int, float)) and o == 0:
            return self.c == 0 and all(x == 0 for x in self.a) and self.e == 0
        return NotImplemented

    def __ne__(self, o):
        r = self.__eq__(o)
        return r if r is NotImplemented else not r

    __hash__ = None


def tm_hull(x, y):
    """a model of a function equal to x or to y at each point"""
    x, y = T.lift(x), T.lift(y)
    m = (x + y) * arb(0.5)
    d = (x - y).range()
    return T(m.c, m.a, up(m.e + abs(d).upper() / 2))


class TMBackend:
    zero = T(arb(0))
    one = T(arb(1))

    @staticmethod
    def const(x):
        if isinstance(x, T):
            return x
        return T(ArbBackend.const(x))

    @staticmethod
    def sqrt(x):
        return T.lift(x).sqrt()

    @staticmethod
    def is_nonneg(x):
        return T.lift(x).range().lower() >= 0

    @staticmethod
    def is_neg(x):
        return T.lift(x).range().upper() < 0

    @staticmethod
    def clamp_div(num, den):
        num, den = T.lift(num), T.lift(den)
        rn = num.range()
        if rn.upper() <= 0:
            return T(arb(0))
        if (num - den).range().lower() >= 0:
            return T(arb(1))
        if den.range().lower() <= 0:
            # den may vanish: the quotient is only known to lie in [0, 1]
            return T(arb(0.5), None, arb(0.5))
        q = num / den
        rq = q.range()
        if rq.lower() >= 0 and rq.upper() <= 1:
            return q
        lo = max(arb(0), arb(rq.lower()))
        hi = min(arb(1), arb(rq.upper()))
        if hi < lo:
            hi = lo
        return T((lo + hi) / 2, None, up((hi - lo) / 2))


# ---------------------------------------------------------------------------
# matrices of Taylor models: (C, [A_k], E) with arb_mat C, A_k and E (bounds >= 0)

def tmat(L):
    """list of lists of T -> (C, A, E)"""
    L = [[T.lift(x) for x in row] for row in L]
    C = arb_mat([[x.c for x in row] for row in L])
    A = [arb_mat([[x.a[k] for x in row] for row in L]) for k in range(NP)]
    E = arb_mat([[x.e for x in row] for row in L])
    return C, A, E


def tlist(C, A, E):
    r, c = C.nrows(), C.ncols()
    return [[T(C[i, j], tuple(A[k][i, j] for k in range(NP)), up(E[i, j])) for j in range(c)] for i in range(r)]


def mabs(M):
    return arb_mat([[up(abs(M[i, j])) for j in range(M.ncols())] for i in range(M.nrows())])


def mup(M):
    return arb_mat([[up(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())])


def lin_bound(A):
    s = mabs(A[0])
    for k in range(1, NP):
        s = s + mabs(A[k])
    return mup(s)


def tmatmul(X, Y):
    Cx, Ax, Ex = X
    Cy, Ay, Ey = Y
    C = Cx * Cy
    A = [Cx * Ay[k] + Ax[k] * Cy for k in range(NP)]
    Rx = lin_bound(Ax) + Ex
    Ry = lin_bound(Ay) + Ey
    E = mabs(Cx) * Ey + Ex * mabs(Cy) + Rx * Ry
    return C, A, mup(E)


def ttranspose(X):
    C, A, E = X
    return C.transpose(), [a.transpose() for a in A], E.transpose()


def tsolve(Mm, Bm):
    """X = M^-1 B for Taylor-model matrices: first-order part exact, remainder bounded by a Neumann
    argument (q = ||N D||_inf < 1)"""
    Cm, Am, Em = Mm
    Cb, Ab, Eb = Bm
    Minv = Cm.inv()
    X0 = Minv * Cb
    A = [Minv * (Ab[k] - Am[k] * X0) for k in range(NP)]
    N = mabs(Minv)
    Dm = lin_bound(Am) + Em
    R = lin_bound(Ab) + Eb
    ND = N * Dm
    q = max(sum(up(ND[i, j]) for j in range(ND.ncols())).upper() for i in range(ND.nrows()))
    q = arb(q)
    if not q < 1:
        raise ArithmeticError('tsolve: perturbation too large')
    absX0 = mabs(X0)
    F = N * (R + Dm * absX0)
    n, m = F.nrows(), F.ncols()
    # |Y_ij| <= s_j, s_j = max_i F_ij / (1 - q)
    s = [up(max(arb(F[i, j].upper()) for i in range(n)) / (1 - q)) for j in range(m)]
    Sm = arb_mat([[s[j] for j in range(m)] for i in range(Dm.ncols())])
    E = N * (Eb + Em * absX0) + ND * Sm
    return X0, A, mup(E)
