"""The exact Shoom distorted Kerr quadrupole through second order in the tide.

M=1, u=i a, +---, Boyer-Lindquist coordinates and weighted indices as in geom.
Read first and twice the second coefficient for two independently labelled
copies of the same monic mass quadrupole.
"""

from geom import A, c, delta, eq, g, plus, s, scale, sym, unit, z, zero
from kerr_waves import u
from sources import no


class J:
    """Quadratic jet with parameter eta=-2 r^2 G20 / 3."""

    def __init__(self, p=zero, q=zero, v=zero):
        self.t = tuple((k * unit).norm() for k in (p, q, v))

    def __getitem__(self, index):
        return self.t[index]

    def __neg__(self):
        return J(*(-a for a in self.t))

    def __add__(self, b):
        return J(*(x + y for x, y in zip(self.t, b.t)))

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        if not isinstance(b, J):
            return J(*(a * b for a in self.t))
        return J(*(sum((self[i] * b[n - i] for i in range(n + 1)), zero) for n in range(3)))

    def inv(self):
        a, b, q = self.t
        inv = 1 / a
        return J(inv, -b * inv**2, b * b * inv**3 - q * inv**2)

    def __truediv__(self, b):
        return self * b.inv()

    def sq(self):
        return self * self


def aligned():
    # Remove a common hyperbolic factor before taking the two derivatives.
    # The resulting coefficients are polynomials in the spin.
    V = 1 - z
    d2 = 1 + u * u
    L = 2 * V * z * s
    T = 2 * delta * c
    W = (V * V * (3 * c * c - 1) - d2 * z * z * (1 + c * c)) / 2
    F2 = (W + d2 * z * z) ** 2 - V * V * c * c * (V * V - d2 * z * z * s)
    p = J(1, -L, d2 * L * L / 2)
    q = J(1, -d2 * L, d2 * L * L / 2)
    C = J(1, 0, T * T / 2)
    R = J(0, T)
    exp2 = J(1, 2 * W, 2 * W * W)
    exp3 = J(1, -2 * W, 2 * W * W + 2 * F2)
    AA = p.sq() * delta + C.sq() * (s * z * z * u * u)
    BB = (p * V + q * z).sq() - (C * c + R).sq() * (z * z * u * u)
    CC = p * (C + R * c) * delta + C * (p * (d2 * z * z) + q * (V * z)) * s
    F = AA * exp2 / BB
    H = (F - CC / BB) * (2 * u * z)
    met = {
        (0, 0): F,
        (0, 3): H,
        (3, 3): (J(delta * s) + H.sq()) / F,
        (1, 1): BB * exp3 * (-1 / delta),
        (2, 2): BB * exp3 * (-1 / s),
    }

    def at(n):
        return (sym(lambda i, j: met.get((i, j), J())[n]), [zero] * 4)

    assert no(plus(at(0), scale((g, A), -1)))
    one = scale(at(1), -2 * unit / 3)
    two = scale(at(2), 8 * unit / 9)
    assert no(eq(one, 2, 0))
    return one, two
