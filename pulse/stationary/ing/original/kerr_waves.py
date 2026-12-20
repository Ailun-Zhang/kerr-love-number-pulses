"""Kerr linear fields used as data and indicial log columns in the 4D calculation.

Use geom.py conventions (+---), m signed and S**(m/2) suppressed. Set M=1.
No orbit potentials or projected field equations enter the nonlinear calculation.
"""

from functools import lru_cache

from geom import (
    D,
    c,
    charge,
    delta,
    der,
    eq,
    f,
    h,
    plus,
    s,
    scale,
    sig,
    sym,
    unit,
    z,
    zero,
)
from geom import spin as u
from indicial import Ylm
from sources import no

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
assert not charge, "Set USE_Q=0"
Qrat = f.fmpq


@lru_cache(None)
def H(l, m):
    # geom.der differentiates the suppressed factor S^(m/2), even for m<0.
    return Ylm(l, abs(m)) * s ** max(-m, 0)


@lru_cache(None)
def phase(m):
    """exp(m u I), I' = 1/Delta, with zero integration constant at infinity."""
    here, back = unit, zero
    value = unit
    for i in range(1, D + 1):
        nxt = ((2 * i - 2 - u * m) * here + (i - 2) * u * u * back) / i
        value += z**i * nxt
        back, here = here, nxt
    assert not (delta * value.dr(0) - z * m * u * value)
    return value


@lru_cache(None)
def potential(l, m, decay):
    """Hertz W(r) divided by r^e. The two roots are e=l+2 and 1-l."""
    e = 1 - l if decay else l + 2
    here, back = unit, zero
    value = unit
    for i in range(1, D + 1 if decay else min(e, D) + 1):
        k = e - i
        den = (k - l - 2) * (k + l - 1)
        nxt = (u * u * (k + 2) * (k + 1) * back - 2 * (k + 1) * (1 - k + u * m) * here) / den
        value += z**i * nxt
        back, here = here, nxt
    first = value.dr(e)
    second = first.dr(e - 1)
    assert not (delta * second + (2 * (1 + u * m) * z - 2) * first - (l + 2) * (l - 1) * value)
    return value, first, second


@lru_cache(None)
def chiral(l, m, eps, decay):
    # A direct tensor reconstruction with dv, dpsi pulled back into BL coordinates.
    assert l >= max(2, abs(m)) and eps in (-1, 1)
    lam = l * (l + 1)
    nnorm = lam * (lam - 2)
    t = eps * u * z
    hm = H(l, m)
    angular = (s * der(hm, 0, 2, m) + eps * m * hm).norm()
    G = 2 * (c + eps * m) * angular - lam * s * hm
    W, W1, W2 = potential(l, m, decay)
    invZ, invW = 1 / (1 - t * c), 1 / (1 + t * c)
    N = [unit, sig / delta, zero, u * z * s]
    B = [-t, zero, sig / s, eps * h]
    nn = (W * (nnorm * hm - 2 * t * (lam - 2) * angular * invZ)).norm()
    nb = ((lam - 2) * angular * (W1 - W * (invZ + invW)) - t * G * W1 * (invZ - invW)).norm()
    bb = ((W2 - 2 * W1 * invZ) * G).norm()
    mult = -phase(m) * invW**2 / nnorm
    met = sym(
        lambda i, j: mult * (nn * N[i] * N[j] + nb * (N[i] * B[j] + B[i] * N[j]) + bb * B[i] * B[j])
    )
    val = (met, [zero] * 4)
    k = -l - 1 if decay else l
    assert no(eq(val, k, m)), (l, m, eps, decay)
    return val


@lru_cache(None)
def mode(l, m, magnetic=False, decay=False):
    return plus(chiral(l, m, 1, decay), scale(chiral(l, m, -1, decay), -1 if magnetic else 1))


@lru_cache(None)
def incident(l, m):
    val = mode(l, m)
    if l == 3 and abs(m) in (1, 2):
        val = plus(val, scale(mode(2, m, True), 2 * (9 - m * m) * u * z / 15))
    else:
        assert l == 2 or (l == 3 and abs(m) == 3)
    assert no(eq(val, l, m))
    return val
