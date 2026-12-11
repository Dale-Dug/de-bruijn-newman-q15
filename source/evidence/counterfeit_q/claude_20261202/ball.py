#!/usr/bin/env python3
"""
Fixed-point ball arithmetic on Python integers.  No floating point anywhere in this file.

A ball is a pair (m, r) of Python integers and stands for the set of real numbers v with
        | v * 2^P  -  m |  <=  r .
Every operation returns a ball that contains the exact result for every choice of points in the input balls.
"""
from fractions import Fraction
from math import isqrt

P = 384
ONE = 1 << P


def set_precision(bits):
    global P, ONE
    P = bits
    ONE = 1 << P


def from_int(n):
    return (n << P, 0)


def from_frac(fr):
    fr = Fraction(fr)
    m, rem = divmod(fr.numerator << P, fr.denominator)
    return (m, 1 if rem else 0)


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def sub(a, b):
    return (a[0] - b[0], a[1] + b[1])


def neg(a):
    return (-a[0], a[1])


def mul(a, b):
    am, ar = a
    bm, br = b
    return ((am * bm) >> P, ((abs(am) * br + abs(bm) * ar + ar * br) >> P) + 2)


def mul_int(a, n):
    return (a[0] * n, a[1] * abs(n))


def div_int(a, n):
    assert n > 0
    return (a[0] // n, a[1] // n + 2)


def shr(a, k):
    if k == 0:
        return a
    return (a[0] >> k, (a[1] >> k) + 2)


def upper(a):
    return a[0] + a[1]


def lower(a):
    return a[0] - a[1]


def absup(a):
    return abs(a[0]) + a[1]


def bexp(a):
    """exp of a ball."""
    m, r = a
    assert r < ONE
    bl = abs(m).bit_length()
    k = max(0, bl - P + 16)
    y = (m >> k, 1 if k else 0)            # exact value m / 2^(P+k) lies in this ball; |y| < 2^-16
    n = P // 16 + 2                        # 16 (n + 1) >= P + 2
    s = (ONE, 0)
    for i in range(n, 0, -1):
        s = add((ONE, 0), div_int(mul(y, s), i))
    s = (s[0], s[1] + 1)                   # Taylor remainder < one unit
    for _ in range(k):
        s = mul(s, s)
    if r:
        # |exp(v) - exp(x)| <= exp(x) (e^rho - 1) <= 3 rho exp(x) for rho = r / 2^P <= 1
        s = (s[0], s[1] + ((absup(s) * 3 * r) >> P) + 1)
    return s


def bcossin(a):
    """(cos, sin) of a ball."""
    m, r = a
    sgn = -1 if m < 0 else 1
    mm = abs(m)
    bl = mm.bit_length()
    k = max(0, bl - P + 16)
    y = (mm >> k, 1 if k else 0)           # |y| < 2^-16
    y2 = mul(y, y)
    n = P // 32 + 2                        # 32 (n + 1) >= P
    c = (ONE, 0)
    s = (ONE, 0)
    for i in range(n, 0, -1):
        c = sub((ONE, 0), div_int(mul(y2, c), (2 * i - 1) * (2 * i)))
        s = sub((ONE, 0), div_int(mul(y2, s), (2 * i) * (2 * i + 1)))
    s = mul(y, s)
    c = (c[0], c[1] + 1)                   # alternating-series remainders < one unit
    s = (s[0], s[1] + 1)
    for _ in range(k):
        c, s = sub(mul_int(mul(c, c), 2), (ONE, 0)), mul_int(mul(s, c), 2)
    if sgn < 0:
        s = neg(s)
    return (c[0], c[1] + r), (s[0], s[1] + r)   # cos and sin are 1-Lipschitz


def _atan_inv(q, bits):
    """floor-type enclosure of arctan(1/q) * 2^bits as (value, error bound), exact rational partial sums."""
    total = Fraction(0)
    i = 0
    while True:
        term = Fraction(1, (2 * i + 1) * q ** (2 * i + 1))
        if term.denominator > (1 << (bits + 8)):
            break                          # alternating series: remainder <= this first omitted term
        total += term if i % 2 == 0 else -term
        i += 1
    val = (total.numerator << bits) // total.denominator
    return val, 2                          # floor error < 1, omitted tail < 2^-(bits+8)


def bpi():
    g = 16
    a5, e5 = _atan_inv(5, P + g)
    a239, e239 = _atan_inv(239, P + g)
    val = 16 * a5 - 4 * a239
    err = 16 * e5 + 4 * e239
    return (val >> g, (err >> g) + 2)


def bsqrt_int(n):
    return (isqrt(n << (2 * P)), 1)


def to_fraction_bounds(a):
    return Fraction(a[0] - a[1], ONE), Fraction(a[0] + a[1], ONE)


def dec(a, digits=40):
    """decimal string of the midpoint and of the radius (for display only)."""
    m, r = a
    sgn = "-" if m < 0 else ""
    q = abs(m) * 10 ** digits // ONE
    s = str(q).rjust(digits + 1, "0")
    mid = sgn + s[:-digits] + "." + s[-digits:]
    rr = Fraction(r + 1, ONE)
    e = 0
    while rr < 1 and e < 400:
        rr *= 10
        e += 1
    return mid, f"{float(rr):.2f}e-{e}"


