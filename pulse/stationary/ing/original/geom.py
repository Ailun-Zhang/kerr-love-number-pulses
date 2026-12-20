"""Independent stationary Einstein-Maxwell buffer computation.
Boyer-Lindquist t,r,c=cos(theta),w=i phi. +---. z=M/r, u=i a/M, q=Q/M.
Factor r^d from a Cartesian perturbation of degree d and r per lower spherical
index (-1 for an upper one). Derivatives reduce d by one. Keep four (respectively six) orders below
the applied branch for the mass tides (respectively the octupoles). No horizon solution assumed.
"""

import flint as f
from functools import lru_cache
import os

f.ctx.threads = 1

D = int(os.environ.get("KN_RADIAL_DEPTH", "4"))
ctx = f.fmpq_mpoly_ctx.get(["z", "c", "u", "q"])
Z, Y, U, Q = ctx.gens()
M = Z ** (D + 1)
S = 1 - Y * Y
one = ctx.constant(1)


@lru_cache(None)
def sp(k):
    return S**k


def trim(p):
    return p % M if p and p.degrees()[0] > D else p


class F:
    __slots__ = ("p", "b")

    def __init__(self, p, b=0):
        self.p = p if isinstance(p, f.fmpq_mpoly) else ctx.constant(p)
        self.b = b

    def __neg__(self):
        return F(-self.p, self.b)

    def __bool__(self):
        return bool(self.p)

    def __add__(self, k):
        if not k:
            return self
        if not isinstance(k, F):
            k = F(k)
        if not self:
            return k
        if k.b == self.b:
            return F(self.p + k.p, self.b)
        s = min(k.b, self.b)
        return F(self.p * sp(self.b - s) + k.p * sp(k.b - s), s)

    __radd__ = __add__

    def __sub__(self, k):
        return self + (-k)

    def __rsub__(self, k):
        return -self + k

    def __mul__(self, k):
        if not k or not self:
            return zero
        if isinstance(k, F):
            return F(trim(self.p * k.p), self.b + k.b)
        return F(self.p * k, self.b)

    __rmul__ = __mul__

    def __truediv__(self, k):
        return self * k.inv() if isinstance(k, F) else F(self.p / k, self.b)

    def __rtruediv__(self, k):
        return self.inv() * k

    def inv(self):
        v = self.p % Z
        assert v.is_constant()
        h = F(one / v, -self.b)
        e = unit - self * h
        b = h
        while e:
            b *= unit + e
            e *= e
        return b

    def __pow__(self, n):
        if n == 0:
            return unit
        if n < 0:
            return self.inv() ** (-n)
        return F(trim(self.p**n), self.b * n)

    def dr(self, d):
        return F(self.p * d - Z * self.p.derivative(0), self.b)

    def dy(self):
        if not self.b:
            return F(self.p.derivative(1))
        return F(self.p.derivative(1) * S - 2 * self.b * Y * self.p, self.b - 1)

    def norm(self):
        if not self:
            return zero
        p, b = self.p, self.b
        while b < 0:
            r, q = divmod(p, S)
            if q:
                break
            b += 1
            p = r
        return F(p, b)

    def __repr__(self):
        return str(self.p) + (f"*s^{self.b}" if self.b else "")


zero, unit, z, c, s, u, q = F(0), F(1), F(Z), F(Y), F(1, 1), F(U), F(Q)


def pars():
    ua = os.getenv("USE_U")
    qa = os.getenv("USE_Q")
    return ((u if ua == None else F(f.fmpq(ua))), (q if qa == None else F(f.fmpq(qa))))


spin, charge = pars()
# No cosmological constant. Electrovacuum with a signed dimensionless charge.
a = spin * z
p = charge * z
sig = 1 - a * a * c * c
delta = 1 - 2 * z - a * a + p * p
h = 1 - a * a
si = 1 / sig
delinv = 1 / delta
w = (2 * z - p * p) * si
I = range(4)
W = [0, 0, 1, 1]


def mat(fn):
    return [[fn(i, j) for j in I] for i in I]


def matop(fn):
    return [(i, j, fn(i, j)) for i in I for j in I if j >= i]


def sym(fn):
    a = mat(lambda i, j: zero)
    for i in I:
        for j in range(i, 4):
            a[j][i] = a[i][j] = fn(i, j).norm()
    return a


def mm(P, L):
    return mat(lambda i, j: sum((P[i][k] * L[k][j] for k in I), zero).norm())


def invpair(g, x):
    return mm(g, mm(x, g))


def color(a):
    return [a, zero, zero, a * spin * z * s]


A = color(-p * si)
g = [
    [1 - w, zero, zero, -w * a * s],
    [zero, -sig * delinv, zero, zero],
    [zero, zero, -sig / s, zero],
    [-w * a * s, zero, zero, (h - w * a * a * s) * s],
]
gi = [
    [(h * h + delta * a * a * s) * si * delinv, zero, zero, w * a * delinv],
    [zero, -delta * si, zero, zero],
    [zero, zero, -s * si, zero],
    [w * a * delinv, zero, zero, (delta + a * a * s) * delinv * si / s],
]
assert not any(x - int(i == j) for i, j, x in matop(lambda i, j: mm(g, gi)[i][j]))


def der(x, d, i, m, log=False):
    if not x:
        return zero
    if log:
        return x if i == 1 else zero
    return zero if i == 0 else x.dr(d) if i == 1 else x.dy() - m * c * x / s if i == 2 else m * x


def christ(h, d, m, log=False):
    def fn(k, i, j):
        return (
            der(h[k][i], d + W[k] + W[i], j, m, log)
            + der(h[k][j], d + W[k] + W[j], i, m, log)
            - der(h[i][j], d + W[i] + W[j], k, m, log)
        ) / 2

    return [sym(lambda i, j: fn(k, i, j)) for k in I]


def curl(A, d, m, log=False):
    return mat(lambda i, j: der(A[j], d + W[j], i, m, log) - der(A[i], d + W[i], j, m, log))


def cg(up, gam):
    return [sym(lambda i, j: sum((up[k][b] * gam[b][i][j] for b in I), zero)) for k in I]


def sumg(*gs):
    return [sym(lambda i, j: sum((t[k][i][j] for t in gs), zero)) for k in I]


def rd(ch, d, m, log=False):
    return sym(
        lambda i, j: sum(
            (
                der(ch[k][i][j], d - 1 + W[i] + W[j] - W[k], k, m, log)
                - der(ch[k][i][k], d - 1 + W[i], j, m, log)
                for k in I
            ),
            zero,
        )
    )


def rp(G, H):
    return sym(
        lambda i, j: sum((G[k][k][l] * H[l][i][j] - G[k][j][l] * H[l][i][k] for k in I for l in I), zero)
    )


def md(FF, d, m, log=False):
    return [sum((der(FF[i][j], d - 1 - W[i] - W[j], i, m, log) for i in I), zero).norm() for j in I]


def mp(G, FF):
    return [sum((G[i][i][j] * FF[j][k] for i in I for j in I), zero).norm() for k in I]


def addm(*terms):
    return mat(lambda i, j: sum((t[i][j] for t in terms), zero).norm())


def negm(t):
    return mat(lambda i, j: -t[i][j])


def addv(*terms):
    return [sum((t[i] for t in terms), zero).norm() for i in I]


def tr(P, T):
    return sum((P[i][j] * T[i][j] for i in I for j in I), zero).norm()


def mulm(t, v):
    return mat(lambda i, j: (t[i][j] * v).norm())


def diffproj(h, d, m):
    return der(h, d, 1, m)


# Nilpotent polarization. Treat the two linear perturbations as dual variables.
# A jet product is a sum over all ordered partitions. Keep the 12 mixed term.
def part(i):
    return [(a, i ^ a) for a in range(i + 1) if i & a == a]


def field0():
    lo = christ(g, 0, 0)
    wire = curl(A, 0, 0)
    return (
        g,
        A,
        gi,
        lo,
        cg(gi, lo),
        wire,
        mm(gi, wire),
        mm(mm(gi, wire), gi),
        mm(wire, mm(gi, wire)),
        zero,
    )


def extend(dic, i, h, a, d, m):
    # data layout g,A,up,low,Gamma,F,upF,upFup,FupF,traceF
    pairs = part(i)
    inv = negm(mm(gi, addm(mm(h, gi), *(mm(dic[j][0], dic[k][2]) for j, k in pairs if j and k))))
    lo = christ(h, d, m)
    ff = curl(a, d, m)
    dic[i] = [h, a, inv, lo, None, ff]

    def comp(pos1, pos2, fn=mm, summ=addm):
        return summ(*(fn(dic[j][pos1], dic[k][pos2]) for j, k in pairs))

    dic[i][4] = comp(2, 3, cg, sumg)
    dic[i].extend([comp(2, 5)])
    dic[i].extend([comp(6, 2)])
    dic[i].extend([comp(5, 6)])
    dic[i].append(sum((tr(dic[j][2], dic[k][8]) for j, k in pairs), zero).norm())


def calc(dic, i, d, m):
    pairs = part(i)

    def comp(pos1, pos2, fn, summ=addm):
        return summ(*(fn(dic[j][pos1], dic[k][pos2]) for j, k in pairs))

    ric = addm(
        rd(dic[i][4], d, m), comp(4, 4, rp), mulm(dic[i][8], -2), mulm(comp(0, 9, mulm), f.fmpq(1, 2))
    )
    maxw = addv(md(dic[i][7], d, m), comp(4, 7, mp, addv))
    return ric, maxw


def empty():
    return mat(lambda i, j: zero), [zero] * 4


def plus(a, b):
    return addm(a[0], b[0]), addv(a[1], b[1])


def scale(a, x):
    return mulm(a[0], x), [(v * x).norm() for v in a[1]]


bg = field0()
bg = bg[:-1] + (tr(gi, bg[8]),)


def eq(field, d, m):
    dic = {0: bg}
    extend(dic, 1, *field, d, m)
    return calc(dic, 1, d, m)


def cross(f1, f2, m1, m2):
    dic = {0: bg}
    extend(dic, 1, *f1, 2, m1)
    extend(dic, 2, *f2, 2, m2)
    extend(dic, 3, *empty(), 4, m1 + m2)
    return calc(dic, 3, 4, m1 + m2)


if __name__ == "__main__":
    y = calc({0: bg}, 0, 0, 0)
    assert not any([x for row in y[0] for x in row] + y[1]), y
    print("full charged BL background equations passed", flush=True)
