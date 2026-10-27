"""Forward differentiation in ball arithmetic: x = (value, gradient) with arb
components, the value and the gradient being enclosures over a box of the
parameters.  Used for the centered form f(p) in f(c) + grad f(box) . (p - c)."""
from fractions import Fraction
from flint import arb
from arb_backend import ArbBackend, hull

NP = 2   # number of parameters


class D:
    __slots__ = ('v', 'g')

    def __init__(self, v, g=None):
        self.v = v if isinstance(v, arb) else ArbBackend.const(v)
        self.g = g if g is not None else (arb(0),) * NP

    @staticmethod
    def lift(x):
        return x if isinstance(x, D) else D(x)

    def __add__(self, o):
        o = D.lift(o)
        return D(self.v + o.v, tuple(a + b for a, b in zip(self.g, o.g)))

    __radd__ = __add__

    def __neg__(self):
        return D(-self.v, tuple(-a for a in self.g))

    def __sub__(self, o):
        return self + (-D.lift(o))

    def __rsub__(self, o):
        return D.lift(o) - self

    def __mul__(self, o):
        if not isinstance(o, D):
            c = ArbBackend.const(o)
            return D(self.v * c, tuple(a * c for a in self.g))
        return D(self.v * o.v, tuple(a * o.v + self.v * b for a, b in zip(self.g, o.g)))

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = D.lift(o)
        q = self.v / o.v
        return D(q, tuple((a - q * b) / o.v for a, b in zip(self.g, o.g)))

    def __rtruediv__(self, o):
        return D.lift(o) / self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return D(arb(1))
        r = self
        for _ in range(n - 1):
            r = r * self
        return r

    def sqrt(self):
        s = self.v.sqrt()
        return D(s, tuple(a / (2 * s) for a in self.g))

    def sin(self):
        return D(self.v.sin(), tuple(a * self.v.cos() for a in self.g))

    def cos(self):
        return D(self.v.cos(), tuple(-a * self.v.sin() for a in self.g))

    # comparisons with exact numbers only (structure tests: zero entries of the bases)
    def __eq__(self, o):
        if isinstance(o, (int, float)) and o == 0:
            return self.v == 0 and all(a == 0 for a in self.g)
        return NotImplemented

    def __ne__(self, o):
        r = self.__eq__(o)
        return r if r is NotImplemented else not r

    __hash__ = None


class DualBackend:
    zero = D(arb(0))
    one = D(arb(1))

    @staticmethod
    def const(x):
        if isinstance(x, D):
            return x
        return D(ArbBackend.const(x))

    @staticmethod
    def sqrt(x):
        return D.lift(x).sqrt()

    @staticmethod
    def is_nonneg(x):
        return D.lift(x).v.lower() >= 0

    @staticmethod
    def is_neg(x):
        return D.lift(x).v.upper() < 0

    @staticmethod
    def nograd(x):
        """the bounds of the integrals over the solid part: the field G vanishes on the line, so that
        their derivatives do not contribute (Leibniz rule; clamped bounds are constant)"""
        x = D.lift(x)
        return D(x.v)

    @staticmethod
    def clamp_div(num, den):
        num, den = D.lift(num), D.lift(den)
        v = ArbBackend.clamp_div(num.v, den.v)
        n, d = num.v, den.v
        if n.upper() <= 0 or n.lower() >= d.upper():
            return D(v)                        # clamped on the whole box
        if d.lower() <= 0:
            raise ArithmeticError('clamp_div: denominator not bounded away from 0')
        q = n / d
        gq = tuple((a - q * b) / d for a, b in zip(num.g, den.g))
        if n.lower() > 0 and n.upper() < d.lower():
            return D(v, gq)                    # inside on the whole box
        # partly clamped: generalized gradient, convex hull of 0 and the gradient of the quotient
        return D(v, tuple(hull(min(arb(0), a.lower()), max(arb(0), a.upper())) for a in gq))
