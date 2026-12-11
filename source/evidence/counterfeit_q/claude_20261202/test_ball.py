#!/usr/bin/env python3
"""Tests of ball.py against independent references (Python decimal at 220 digits; not part of the proof path)."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from decimal import Decimal, getcontext
import ball as B

getcontext().prec = 220


def dec_of_fraction(fr):
    return Decimal(fr.numerator) / Decimal(fr.denominator)


def contains(ballv, ref, slack=Decimal(10) ** -200):
    lo, hi = B.to_fraction_bounds(ballv)
    return dec_of_fraction(lo) - slack <= ref <= dec_of_fraction(hi) + slack


def dcos(x):
    # direct Taylor in Decimal (independent of the halving/doubling used in ball.py)
    getcontext().prec = 400
    x = Decimal(x)
    term = Decimal(1); tot = Decimal(1); i = 0
    while abs(term) > Decimal(10) ** -380:
        i += 1
        term = -term * x * x / ((2 * i - 1) * (2 * i))
        tot += term
    getcontext().prec = 220
    return +tot


def dsin(x):
    getcontext().prec = 400
    x = Decimal(x)
    term = x; tot = x; i = 0
    while abs(term) > Decimal(10) ** -380:
        i += 1
        term = -term * x * x / ((2 * i) * (2 * i + 1))
        tot += term
    getcontext().prec = 220
    return +tot


PI_REF = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038196")

ok = True
for bits in (384, 512):
    B.set_precision(bits)
    random.seed(7)
    pi = B.bpi()
    ok &= contains(pi, PI_REF, Decimal(10) ** -190)
    print(f"P={bits}: pi contains reference: {contains(pi, PI_REF, Decimal(10) ** -190)}, radius units {pi[1]}")
    s15 = B.bsqrt_int(15)
    ok &= contains(s15, Decimal(15).sqrt())
    worst = 0
    for trial in range(60):
        fr = Fraction(random.randint(-700 * 10**6, 9 * 10**6), 10**6)
        e = B.bexp(B.from_frac(fr))
        ref = dec_of_fraction(fr).exp()
        c = contains(e, ref)
        ok &= c
        worst = max(worst, e[1].bit_length())
        if not c:
            print("EXP FAIL", fr)
    print(f"   exp: 60 random arguments in [-700, 9]: all contained = {ok}; largest radius 2^{worst - bits}")
    worst = 0
    for trial in range(60):
        fr = Fraction(random.randint(-100 * 10**6, 100 * 10**6), 10**6)
        c_, s_ = B.bcossin(B.from_frac(fr))
        x = dec_of_fraction(fr)
        cc = contains(c_, dcos(x)); ss = contains(s_, dsin(x))
        ok &= cc and ss
        worst = max(worst, c_[1].bit_length(), s_[1].bit_length())
        if not (cc and ss):
            print("TRIG FAIL", fr)
    print(f"   cos, sin: 60 random arguments in [-100, 100]: all contained = {ok}; largest radius 2^{worst - bits}")
    # products and a wide ball
    a = B.from_frac(Fraction(1, 3)); b = B.from_frac(Fraction(-7, 11))
    ok &= contains(B.mul(a, b), dec_of_fraction(Fraction(-7, 33)))
    wide = (B.from_frac(Fraction(1, 2))[0], B.ONE >> 40)
    e = B.bexp(wide)
    lo = (Decimal(1) / 2 - Decimal(2) ** -40).exp(); hi = (Decimal(1) / 2 + Decimal(2) ** -40).exp()
    ok &= contains(e, lo) and contains(e, hi)
    c_, s_ = B.bcossin(wide)
    ok &= contains(c_, dcos(Decimal(1) / 2 - Decimal(2) ** -40)) and contains(c_, dcos(Decimal(1) / 2 + Decimal(2) ** -40))
    ok &= contains(s_, dsin(Decimal(1) / 2 - Decimal(2) ** -40)) and contains(s_, dsin(Decimal(1) / 2 + Decimal(2) ** -40))
    print(f"   wide-ball exp/cos/sin endpoints contained: {ok}")
print("ALL BALL TESTS PASS" if ok else "FAILURE")
sys.exit(0 if ok else 1)


