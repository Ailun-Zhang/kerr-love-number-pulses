"""All-charge, all-spin physical 4D stationary field equations. Degrees six and
three of the induced field. No separated perturbation or charge symmetry in the solve.
The harmonics in this module have the factor S^(m/2) removed.
"""

from indicial import *
import math, json


def solid_c(l, m, k):
    """Project a pure Cartesian solid electric moment on the raw free column."""
    assert l >= k >= m and not (l - k) % 2
    b = unit
    term = unit
    for i in range(1, (l - k) // 2 + 1):
        term *= -u * u * z * z * f.fmpq(m - 2 * i + 2, 2 * i)
        b += term
    rr = unit - u * u * z * z * s
    v = b * sum(
        (c ** int(p) * v * rr ** ((l - m - int(p)) // 2) for (a, p, j, t), v in Ylm(l, m).p.terms()),
        zero,
    )
    assert v.b >= 0
    data = {int(j): val for (n, j, i, t), val in (v.p * sp(v.b)).terms() if n == l - k}
    for i in range(l, k - 1, -2):
        value = data.get(i - m, f.fmpq(0))
        for (_, t, _, _), val in Ylm(i, m).p.terms():
            data[int(t)] = data.get(int(t), 0) - value * val
    return value


def logder(v, d, m):
    return scale(plus(eq(v, d + 1, m), scale(eq(v, d - 1, m), -1)), f.fmpq(1, 2))


def no(field):
    return not any(a for row in field[0] for a in row) and not any(field[1])


def build(d, m, source, tag, read=False):
    out = empty()
    res = source
    logfield = empty()
    logres = empty()
    terms = {}
    for n in range(0, D + 1):
        k = d - n
        lm = d + n
        col = (0, 6) if not (k - m) % 2 else (4, 8)
        flags = {(k, name): {} for name in col} if k >= m else {}
        if k >= m and tag and col[0] == 0:
            # h_tt=-2U and A_t=-V in the solver.
            a = solid_c(d, m, k)
            if a:
                flags[k, 0 if tag == "G" else 6] = {(n, 0): (-2 if tag == "G" else -1) * a}
        if m == 1 and d == 3 and k in (1, -1):
            from support import support

            flags.update(support(res, n, d, m, lm, flags))
        if read and not no(logres):
            z0, _, _, _ = solve(level(logres, n), k, m, lm, flags, False)
            trace = scale(z0, z**n)
            logfield = plus(logfield, trace)
            logres = plus(logres, eq(trace, d, m))
            res = plus(res, logder(trace, d, m))
            assert not level(logres, n)
        part, free, items, lg = solve(level(res, n), k, m, lm, flags, read and k >= m)
        row = scale(part, z**n)
        out = plus(out, row)
        res = plus(res, eq(row, d, m))
        if lg:
            terms[k] = lg
            for key, val in lg.items():
                y = generator(key, k, m) if col[0] == 0 else shape(4 if key == "g" else 8, k, m)
                addition = scale(y, z**n * val)
                logfield = plus(logfield, addition)
                logres = plus(logres, eq(addition, d, m))
                res = plus(res, logder(addition, d, m))
        assert not level(res, n) and not level(logres, n)
    assert no(res) and no(logres)
    return out, logfield, terms


def solve_4d(drivers, raw=False):
    # Three independent nilpotents, including all multiplicities before factorials.
    state = {0: bg}
    auth = {}
    start = time.time()
    norm = math.prod(math.factorial(drivers.count(g)) for g in set(drivers))
    for j in (1, 2, 4, 3, 5, 6, 7):
        legs = tuple(drivers[k] for k in range(3) if j & (1 << k))
        d = sum(l for l, m, spec in legs)
        m = sum(w for l, w, spec in legs)
        tag = legs[0][2] if len(legs) == 1 else None
        if legs not in auth:
            extend(state, j, *empty(), d, m)
            src = calc(state, j, d, m)
            regular, waves, logs = build(d, m, src, tag, j == 7)
            assert j == 7 or not logs
            auth[legs] = regular, waves, logs
        else:
            regular, waves, logs = auth[legs]
        extend(state, j, *regular, d, m)
        check0 = calc(state, j, d, m)
        assert no(plus(check0, logder(waves, d, m))) and no(eq(waves, d, m))
        print("equations checked", j, legs, round(time.time() - start, 2), flush=True)
    inc = {}
    for l, p in logs.items():
        v = -f.fmpq(l + 1 if (l - m) % 2 else 1, norm)
        inc[l] = [p.get("g", zero) * v / 2, p.get("A", zero) * v]
    if raw:
        return inc
    assert m == 6 and max(inc) <= 8
    for l in sorted(inc, reverse=True):
        if (l - m) % 2:
            continue
        for k in sorted(inc):
            if k >= l or (k - l) % 2:
                continue
            a = solid_c(l, m, k) * u ** (l - k)
            inc[k] = [x - a * b for x, b in zip(inc[k], inc[l])]
    print("solid", inc, flush=True)
    return inc


if __name__ == "__main__":
    import sys

    tags = sys.argv[1] if len(sys.argv) > 1 else "GGG"
    levels = tuple(map(int, sys.argv[2])) if len(sys.argv) > 2 else (2, 2, 6)
    data = solve_4d([(l, 2, b) for l, b in zip(levels, tags)])
    print("finished")
