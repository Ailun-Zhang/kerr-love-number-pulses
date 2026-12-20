"""Inhomogeneous stationary vacuum Einstein equations in four dimensions.

The columns are ordinary metric components in a spherical gauge and
entire homogeneous modes multiplying ln r.
"""

import math
import time
from functools import lru_cache

from geom import (
    D,
    F,
    U,
    bg,
    calc,
    ctx,
    der,
    empty,
    eq,
    extend,
    f,
    plus,
    s,
    scale,
    unit,
    z,
    zero,
)
from indicial import level
from kerr_waves import H, Qrat, incident, mode, u
from sources import logder, no


@lru_cache(None)
def signed_shape(kind, l, m):
    """Regge-Wheeler angular gauge, signed m."""
    hm = H(l, m)
    g0, b0 = empty()
    if kind in (0, 1, 2):
        i, j = ((0, 0), (0, 1), (1, 1))[kind]
        g0[i][j] = g0[j][i] = hm
    elif kind == 3:
        g0[2][2], g0[3][3] = hm / s, -hm * s
    else:
        assert kind in (4, 5)
        ax = [m * hm / s, s * der(hm, 0, 2, m)]
        for i in (0, 1):
            g0[2 + i][kind - 4] = g0[kind - 4][2 + i] = ax[i].norm()
    return g0, b0


@lru_cache(None)
def ordinary(l, m, kind, k):
    val = signed_shape(kind, l, m)
    return (l, kind), val, level(eq(val, k, m), 0)


@lru_cache(None)
def logcolumn(l, m, mag, k):
    # The ordinary field equation of an entire homogeneous wave times ln r
    # is d/dk of the Euler-degree operator. The symmetric difference is exact.
    val = mode(l, m, mag, k < 0)
    return (l, "log"), val, level(logder(val, k, m), 0)


@lru_cache(None)
def columns(k, m, top, parity, log):
    assert abs(m) >= 1
    ans = []
    for l in range(abs(m), top + 1):
        mag = (l - parity) % 2
        for j in (4, 5) if mag else (0, 1, 2, 3):
            ans.append(ordinary(l, m, j, k))
    l = max(k, -k - 1)
    if log and l >= max(abs(m), 2):
        assert top >= l
        ans.append(logcolumn(l, m, (l - parity) % 2, k))
    return ans


def solve(src, col, fixed):
    names = [item[0] for item in col]
    powers = sorted(
        {0}
        | {a for _, _, a, _ in src}
        | {int(a) for v in fixed.values() for (_, _, a, _), _ in v.p.terms()}
    )
    pw = {v: i for i, v in enumerate(powers)}
    rows = sorted(
        {(i, j) for _, _, tab in col for i, j, a, b in tab} | {(i, j) for i, j, a, b in src}
    )
    ix = {v: i for i, v in enumerate(rows)}
    n = len(col)
    tab = f.fmpq_mat(len(rows) + len(fixed), n + len(pw))
    for j, (_, _, row) in enumerate(col):
        for (i, h, a, b), v in row.items():
            assert not (a or b)
            tab[ix[i, h], j] = v
    for (i, h, a, b), v in src.items():
        assert not b
        tab[ix[i, h], n + pw[a]] = -v
    for i, (key, v) in enumerate(fixed.items()):
        tab[len(rows) + i, names.index(key)] = 1
        for (j, h, a, b), x in v.p.terms():
            assert not (j or h or b or v.b)
            tab[len(rows) + i, n + pw[int(a)]] = x
    rr, rank = tab.rref()
    sol, waves, terms = empty(), empty(), {}
    free = set(names)
    for i in range(rank):
        j = next(j for j in range(n + len(pw)) if rr[i, j])
        if j >= n:
            raise ValueError(("incompatible", powers[j - n], len(rows), names))
        key, val, _ = col[j]
        free.remove(key)
        fac = F(ctx.from_dict({(0, 0, a, 0): rr[i, n + h] for a, h in pw.items() if rr[i, n + h]}))
        if not fac:
            continue
        terms[key] = fac
        if key[1] == "log":
            waves = plus(waves, scale(val, fac))
        else:
            sol = plus(sol, scale(val, fac))
    assert all(name[1] != "log" for name in free)
    return sol, waves, terms, free


def support(res, d, n, m, col, after, read):
    """Reserve polar force/translation or axial precession/tilt pivots."""
    k = d - n
    axial = not d % 2
    assert k in ((1, 0) if axial else (1, -1)) and n + int(axial) < D and abs(m) == 1
    key = (1, 4 if k == 1 else 5) if axial else (1, 0 if k == 1 else 3)
    if axial and not u:
        # Schwarzschild first: no frame rotation, no free tilt.
        return key, zero
    nextcol = after
    if axial:
        after = columns(k - 2, m, d + n + 2, d % 2, read)

    def trial(v):
        sol = solve(level(res, n), col, {key: v})[0]
        tmp = plus(res, eq(scale(sol, z**n), d, m))
        if not axial:
            return level(tmp, n + 1)
        step = solve(level(tmp, n + 1), nextcol, {})[0]
        return level(plus(tmp, eq(scale(step, z ** (n + 1)), d, m)), n + 2)

    r0, r1 = trial(zero), trial(unit)
    rows = sorted(
        {(i, j) for _, _, tab in after for i, j, a, b in tab}
        | {(i, j) for tab in (r0, r1) for i, j, a, b in tab}
    )
    ix = {v: i for i, v in enumerate(rows)}
    mat = f.fmpq_mat(len(after), len(rows))
    for i, (_, _, tab) in enumerate(after):
        for (j, h, a, b), v in tab.items():
            assert not (a or b)
            mat[i, ix[j, h]] = v
    tt, rank = mat.rref()
    piv = [next(j for j in range(len(rows)) if tt[i, j]) for i in range(rank)]

    def obs(residue):
        data = [ctx.constant(0) for _ in rows]
        for (i, j, a, b), val in residue.items():
            data[ix[i, j]] += val * U**a
        return [
            data[j]
            - sum((tt[i, j] * data[p] for i, p in enumerate(piv) if tt[i, j]), ctx.constant(0))
            for j in range(len(rows))
            if j not in piv
        ]

    val = None
    for left, right in zip(obs(r0), obs(r1)):
        if left == right:
            assert not left, (m, k, left)
        else:
            result, rem = divmod(-left, right - left)
            assert not rem and (val is None or result == val)
            val = result
    assert val is not None
    return key, F(val)


def build(d, m, source, read, center=0, verbose=False):
    assert abs(m) >= 1
    out, waves, terms, pivs = empty(), empty(), {}, {}
    res = source
    for n in range(D + 1):
        k = d - n
        top = max(d + n, -k - 1)
        col = columns(k, m, top, d % 2, read)
        fixed = {}
        if abs(m) == 1 and k in ((1, -1) if d % 2 else (1, 0)):
            after = columns(k - 1, m, top + 1, d % 2, read)
            key, value = support(res, d, n, m, col, after, read)
            fixed[key] = value
            pivs[k] = value
        if abs(m) == 1 and k == -2 and center is not None:
            fixed[1, 0 if d % 2 else 4] = F(center)
        part, wav, coeff, free = solve(level(res, n), col, fixed)
        row = scale(part, z**n)
        out = plus(out, row)
        res = plus(res, eq(row, d, m))
        if not no(wav):
            add = scale(wav, z**n)
            waves = plus(waves, add)
            res = plus(res, logder(add, d, m))
        for (l, typ), val in coeff.items():
            if typ == "log":
                terms[k] = val
        if verbose:
            print(
                " step",
                d,
                m,
                k,
                "kernel",
                sorted(free),
                "fixed",
                fixed,
                "log",
                terms.get(k),
                flush=True,
            )
        assert not level(res, n)
    assert no(res) and no(eq(waves, d, m))
    return out, waves, terms, pivs


def add_pair_waves(val, d, m):
    # Additional regular and decaying solutions in the buffer.  The latter
    # need not be future-regular. They test the freedom of the local solve.
    ell = max(abs(m), 2)
    assert d >= ell
    odd = (d - ell) % 2
    extra = scale(mode(ell, m, odd), z ** (d - ell) * Qrat(2, 7))
    extra = plus(extra, scale(mode(ell, m, odd, True), z ** (d + ell + 1) * Qrat(-3, 11)))
    assert no(eq(extra, d, m))
    return plus(val, extra)


def experiment(inputs, center=0, vary=False, verbose=False):
    """Read both logarithms from the third-order Ricci equations."""
    assert len(inputs) == 3
    state, cache = {0: bg}, {}
    norm = math.prod(math.factorial(inputs.count(x)) for x in set(inputs))
    start = time.time()
    for mask in (1, 2, 4, 3, 5, 6, 7):
        parts = tuple(x for j, x in enumerate(inputs) if mask & (1 << j))
        d, m = map(sum, zip(*parts))
        if parts in cache:
            state[mask] = cache[parts]
            continue
        if len(parts) == 1:
            val, wav = incident(d, m), empty()
        else:
            extend(state, mask, *empty(), d, m)
            src = calc(state, mask, d, m)
            val, wav, logs, pivs = build(d, m, src, mask == 7, center, verbose)
            if vary and len(parts) == 2:
                val = add_pair_waves(val, d, m)
            if pivs and verbose:
                print("dipole BL pivots", parts, pivs, flush=True)
        extend(state, mask, *val, d, m)
        assert no(plus(calc(state, mask, d, m), logder(wav, d, m))) and no(eq(wav, d, m))
        cache[parts] = state[mask]
        if verbose:
            print("4D", parts, "all equations passed", round(time.time() - start, 2), flush=True)
    return {k: v / norm for k, v in logs.items()}, scale(wav, Qrat(1, norm))
