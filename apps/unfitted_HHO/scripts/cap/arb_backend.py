"""Ball arithmetic backend (python-flint arb) for the local model of hho_local.py:
every quantity is an enclosure valid for all the parameters of a box."""
from fractions import Fraction
from flint import arb


def hull(lo, hi):
    """arb ball containing [lo, hi] (lo, hi arb or numbers)"""
    lo, hi = arb(lo), arb(hi)
    a, b = lo.lower(), hi.upper()
    return (a + b) / 2 + arb(0, ((b - a) / 2).upper())


class ArbBackend:
    zero = arb(0)
    one = arb(1)

    @staticmethod
    def const(x):
        if isinstance(x, Fraction):
            return arb(x.numerator) / x.denominator
        if isinstance(x, int):
            return arb(x)
        return arb(x)   # floats: exact binary values (only for exact data: halves, signs)

    @staticmethod
    def sqrt(x):
        return arb(x).sqrt()

    @staticmethod
    def is_nonneg(x):
        return arb(x).lower() >= 0

    @staticmethod
    def is_neg(x):
        return arb(x).upper() < 0

    @staticmethod
    def clamp_div(num, den):
        """enclosure of clamp(num / den, 0, 1) for den >= 0, for all num and den in their balls"""
        num, den = arb(num), arb(den)
        if num.upper() <= 0:
            return arb(0)
        if num.lower() >= den.upper():
            return arb(1)
        # lower end: smallest num, largest den
        nl = num.lower()
        if nl <= 0:
            lo = arb(0)
        else:
            lo = (arb(nl) / den.upper()).lower()
            lo = min(lo, arb(1))
        # upper end: largest num, smallest den
        nu, dl = num.upper(), den.lower()
        if dl <= 0 or nu >= dl:
            hi = arb(1)
        else:
            hi = min((arb(nu) / dl).upper(), arb(1))
        return hull(lo, hi)
