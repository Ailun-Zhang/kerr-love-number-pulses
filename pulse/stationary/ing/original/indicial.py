"""Independent all-spin check. Full stationary exterior Einstein-Maxwell equations.
Use BL coordinates, tensor harmonics of a round sphere only as a basis,
and Regge-Wheeler angular gauge, with an inertial polar axis.
At each level the algebraic map is the flat-space Frobenius indicial matrix.
No Hertz or curvature equations and no charging transformation are used."""

from geom import *
from fractions import Fraction
import time


@lru_cache(None)
def Ylm(l, m):
    assert m >= 0 and l >= m
    n = l - m
    a = [f.fmpq(0)] * (n + 3)
    a[n] = f.fmpq(1)
    for j in range(n - 2, -1, -2):
        a[j] = -a[j + 2] * (j + 1) * (j + 2) / ((n - j) * (n + j + 2 * m + 1))
    return sum((c**j * x for j, x in enumerate(a) if x), zero)


def shape(k, l, m):
    Y = Ylm(l, m)
    P = [m * Y / s, s * Y.dy() - m * c * Y]
    g, A = empty()
    if k in (0, 1, 2):
        i, j = ((0, 0), (0, 1), (1, 1))[k]
        g[i][j] = g[j][i] = Y
    elif k == 3:
        g[2][2] = Y / s
        g[3][3] = -Y * s
    elif k in (4, 5):
        for i in (0, 1):
            g[2 + i][k - 4] = g[k - 4][2 + i] = P[i]
    elif k in (6, 7):
        A[k - 6] = Y
    else:
        A[2:4] = P
    return g, A


def generator(kind, l, m):
    a = shape(0, l, m)
    if kind == "A":
        return shape(6, l, m)
    return plus(plus(a, shape(2, l, m)), shape(3, l, m))


def basis(m, ellmax):
    for l in range(m, ellmax + 1):
        if m == 0:
            js = [4, 8] if l % 2 else ([0, 2, 3, 6] if l else [0, 2, 6])
        else:
            js = [4, 5, 8] if (l - m) % 2 else [0, 1, 2, 3, 6, 7]
        for j in js:
            yield (l, j), shape(j, l, m)


def level(field, n, check=True):
    out = {}
    for slot, p0 in [(4 * i + j, field[0][i][j]) for i in I for j in range(i, 4)] + [
        (16 + i, field[1][i]) for i in I
    ]:
        if not p0:
            continue
        q = p0.norm()
        assert q.b >= -4, (q.b, slot)
        a = q.p * sp(q.b + 4)
        for (j, k, ns, nq), v in a.terms():
            if check and j < n:
                raise ArithmeticError(("residual", slot, j, k, ns, nq, v))
            if j == n:
                out[slot, int(k), int(ns), int(nq)] = v
    return out


@lru_cache(None)
def cols(k, m, ellmax, log):
    rec = []
    for (l, j), u0 in basis(m, ellmax):
        col = level(eq(u0, k, m), 0)
        rec.append(((l, j), u0, col))
    if log:
        for symbol, slot in [("g", 4), ("A", 8)]:
            t = shape(slot, k, m) if (k - m) % 2 else generator(symbol, k, m)
            assert not level(eq(t, k, m), 0)
            col = level(scale(plus(eq(t, k + 1, m), scale(eq(t, k - 1, m), -1)), f.fmpq(1, 2)), 0)
            rec.append(((k, symbol), t, col))
    return rec


def solve(src, k, m, ellmax, fixed=None, log=False):
    fixed = fixed or {}
    vv = cols(k, m, ellmax, log)
    nms = [w[0] for w in vv]
    powers = sorted(
        {(0, 0)} | set((a, b) for _, _, a, b in src) | {(a, b) for w in fixed.values() for a, b in w}
    )
    loc = {v: j for j, v in enumerate(powers)}
    rw = sorted({(i, j) for _, h0, col in vv for i, j, a, b in col} | {(i, j) for i, j, a, b in src})
    rd = {v: j for j, v in enumerate(rw)}
    n = len(vv)
    ss = f.fmpq_mat(len(rw) + len(fixed), n + len(powers))
    for t, (_, h0, col) in enumerate(vv):
        for (i, j, a, b), v in col.items():
            assert not (a or b)
            ss[rd[i, j], t] = v
    for (i, j, a, b), v in src.items():
        ss[rd[i, j], n + loc[a, b]] = -v
    for j, (key, op) in enumerate(fixed.items()):
        ss[len(rw) + j, nms.index(key)] = 1
        for p, val in op.items():
            ss[len(rw) + j, n + loc[p]] = val
    rr, rnk = ss.rref()
    sol = empty()
    pivs = []
    logterms = {}
    terms = {}
    for j in range(rnk):
        piv = next(i for i in range(n + len(powers)) if rr[j, i])
        if piv >= n:
            raise ValueError(("inconsistency", k, m, ellmax, powers[piv - n], log, len(src)))
        pivs.append(piv)
        name, u0, co = vv[piv]
        fac = F(
            ctx.from_dict(
                {(0, 0, a, b): rr[j, n + i] for i, (a, b) in enumerate(powers) if rr[j, n + i]}
            )
        )
        if not fac:
            continue
        if isinstance(name[1], str):
            logterms[name[1]] = fac
        else:
            terms[name] = fac
            sol = plus(sol, scale(u0, fac))
    return sol, [v for i, v in enumerate(nms) if i not in pivs], terms, logterms
