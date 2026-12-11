#!/usr/bin/env python3
"""
Independent high-precision check of the double zero (Python decimal, 150 digits; NOT part of the proof path).
A separate implementation of the same quadrature: decimal exp, a direct Taylor series for cos and sin, no balls.
Reads the 512-bit certificate and evaluates G_0, G_1, G_2 at its centre.
"""
import sys, json
from decimal import Decimal as D, getcontext
getcontext().prec = 150

def dpi():
    getcontext().prec = 170
    def atan_inv(q):
        tot = D(0); i = 0; q = D(q)
        while True:
            term = 1 / ((2 * i + 1) * q ** (2 * i + 1))
            if term < D(10) ** -165: break
            tot += term if i % 2 == 0 else -term
            i += 1
        return tot
    v = 16 * atan_inv(5) - 4 * atan_inv(239)
    getcontext().prec = 150
    return +v

def cossin(x):
    getcontext().prec = 260
    x = D(x); x2 = x * x
    c = D(1); term = D(1); i = 0
    while abs(term) > D(10) ** -250:
        i += 1; term = -term * x2 / ((2 * i - 1) * (2 * i)); c += term
    s = x; term = x; i = 0
    while abs(term) > D(10) ** -250:
        i += 1; term = -term * x2 / ((2 * i) * (2 * i + 1)); s += term
    getcontext().prec = 150
    return +c, +s

cert = json.load(open(sys.argv[1]))
x0 = D(cert["x0"]); t0 = D(cert["t0"])
a = 2 * dpi() / D(15).sqrt()
# representation numbers by enumeration
KMAX = 200
r = [0] * (KMAX + 1)
for n in range(-8, 9):
    for m in range(-24, 25):
        k = m * m + m * n + 4 * n * n
        if 0 < k <= KMAX: r[k] += 1
h = D(1) / 128
G = [D(0), D(0), D(0)]
for n in range(0, 3 * 128 + 1):
    u = n * h
    e1 = u.exp(); e2 = e1 * e1; e3 = e2 * e1
    v = a * e2
    q = (-v).exp()
    S = D(0); qk = D(1)
    for k in range(1, KMAX + 1):
        qk *= q
        if k * v > 330: break
        if r[k]: S += r[k] * k * (k * v - 2) * qk
    w = 2 * a * e3 * S * (t0 * u * u).exp() * (h / 2 if n == 0 else h)
    c, s = cossin(x0 * u)
    G[0] += w * c; G[1] -= w * u * s; G[2] -= w * u * u * c
print("decimal check at the 512-bit centre (150 digits, h = 1/128):")
for j in range(3):
    print(f"   G_{j} = {G[j]:.30e}")
print("   certificate G_2 midpoint =", cert["balls"]["G_2"]["mid"][:45])


