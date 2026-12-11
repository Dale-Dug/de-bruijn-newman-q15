#!/usr/bin/env python3
"""
Exact-arithmetic replication of the corpus certificate at t = 3/10: a simple nonreal zero of C_{3/10}.
Claude, 2 December 2026.  Proof path: Python integers and Fractions only (ball.py, qcert.py).

For z = x + i y:   C_t(z) = int_0^infty e^{t u^2} Phi_Q(u) cos(z u) du,
    cos(z u) = cos(xu) cosh(yu) - i sin(xu) sinh(yu),      d/dz: -u sin(z u),      d^2/dz^2: -u^2 cos(z u).

Test (Newton operator N(z) = z - a g(z), g = C_t, a ~ 1/g'(z0)) on the closed disc |z - z0| <= rad:
    |a g(z0)| + (|1 - a g'(z0)| + |a| M2 rad) rad < rad        implies a unique zero of g in the disc, and it is simple.
M2 = 210000 bounds |g''| for |Im z| <= 3/25, 0 <= t <= 31/100 (the bound of Lemma 3 of the note times e^{9/25}).
The trapezoid constant is 2^39 instead of 2^38 for the same reason (|cos((x+iy)(u+ib))| <= e^{|x| b + |y| u}).

Usage: python3 -I qcert_complex.py [out.json]
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
import ball as B
import qcert as Q

M2 = 210000
LOG2_TRAP_CONST_C = 39


def G_complex(ev, x, y, t, jmax=2):
    """balls (re, im) for C_t^{(j)}(x + i y), j = 0..jmax; x, y, t balls with |x| <= 31, |y| <= 3/25, 0 <= t <= 31/100."""
    P = B.P
    hs = ev.hs
    geom = ev.geometry()
    acc = [[(0, 0), (0, 0)] for _ in range(jmax + 1)]
    for n in range(ev.nodes + 1):
        heat = B.bexp(B.shr(B.mul_int(t, n * n), 2 * hs))
        w = B.mul(geom[n], heat)
        if n == 0:
            w = B.shr(w, 1)
        c, s = B.bcossin(B.shr(B.mul_int(x, n), hs))
        yu = B.shr(B.mul_int(y, n), hs)
        ep = B.bexp(yu)
        em = B.bexp(B.neg(yu))
        ch = B.shr(B.add(ep, em), 1)
        sh = B.shr(B.sub(ep, em), 1)
        cosz = (B.mul(c, ch), B.neg(B.mul(s, sh)))            # cos(zu)
        sinz = (B.mul(s, ch), B.mul(c, sh))                    # sin(zu)
        for j in range(jmax + 1):
            base = cosz if j % 2 == 0 else sinz
            sign = -1 if j % 4 in (1, 2) else 1
            for part in (0, 1):
                term = B.mul(w, base[part])
                if j:
                    term = B.shr(B.mul_int(term, n ** j), j * hs)
                if sign < 0:
                    term = B.neg(term)
                acc[j][part] = B.add(acc[j][part], term)
    e_bits = (98696 * (1 << hs) // 4 * 14426) // (10 ** 8)
    extra = (1 << max(0, P - (e_bits - LOG2_TRAP_CONST_C - 1))) + 2
    out = []
    for j in range(jmax + 1):
        pr = []
        for part in (0, 1):
            g = B.shr(acc[j][part], hs)
            pr.append((g[0], g[1] + extra))
        out.append(tuple(pr))
    return out


def cabs_up(zb):
    """upper bound (Fraction) for the modulus of a complex ball: |re| + |im| is enough here."""
    return Fraction(B.absup(zb[0]) + B.absup(zb[1]), B.ONE)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else None
    B.set_precision(384)
    ev = Q.Evaluator(7)
    ONE = B.ONE
    t = Fraction(3, 10)
    # centre printed in the corpus certificate (23 September 2026), s = c:
    c_re = Fraction("0.5514106222662167661847274930066")
    c_im = Fraction("15.2220378491102437357970805064390")
    x0 = 2 * c_im
    y0 = 2 * c_re - 1            # z = 2 Im s + i (2 Re s - 1) is the mirror zero; C_t(z) = C_t(-z) = conj C_t(conj z)
    digits = 70
    q = 10 ** digits
    print("corpus centre:  z = %s + %s i" % (Q.fdec(x0, 31), Q.fdec(y0, 31)))
    g = G_complex(ev, B.from_frac(x0), B.from_frac(y0), B.from_frac(t), 1)
    g0 = complex(float(Fraction(g[0][0][0], ONE)), float(Fraction(g[0][1][0], ONE)))
    g1 = complex(float(Fraction(g[1][0][0], ONE)), float(Fraction(g[1][1][0], ONE)))
    print("at the corpus centre: |C| = %.3e, |C'| = %.3e, |C / C'| = %.3e" % (abs(g0), abs(g1), abs(g0 / g1)))
    xs, ys = x0, y0
    for it in range(6):
        g = G_complex(ev, B.from_frac(xs), B.from_frac(ys), B.from_frac(t), 1)
        a0, b0 = Fraction(g[0][0][0], ONE), Fraction(g[0][1][0], ONE)
        a1, b1 = Fraction(g[1][0][0], ONE), Fraction(g[1][1][0], ONE)
        den = a1 * a1 + b1 * b1
        dx = (a0 * a1 + b0 * b1) / den            # (a0 + i b0) / (a1 + i b1)
        dy = (b0 * a1 - a0 * b1) / den
        xs = Fraction(round((xs - dx) * q), q)
        ys = Fraction(round((ys - dy) * q), q)
    rad = Fraction(1, 10 ** 50)
    g = G_complex(ev, B.from_frac(xs), B.from_frac(ys), B.from_frac(t), 1)
    a1, b1 = Fraction(g[1][0][0], ONE), Fraction(g[1][1][0], ONE)
    den = a1 * a1 + b1 * b1
    ar, ai = B.from_frac(a1 / den), B.from_frac(-b1 / den)       # a = 1 / g'(z0), rounded to fixed point
    ar, ai = (ar[0], 0), (ai[0], 0)
    cmul = lambda u, v: (B.sub(B.mul(u[0], v[0]), B.mul(u[1], v[1])), B.add(B.mul(u[0], v[1]), B.mul(u[1], v[0])))
    ag = cmul((ar, ai), g[0])
    one_minus = cmul((ar, ai), g[1])
    one_minus = (B.sub((ONE, 0), one_minus[0]), B.neg(one_minus[1]))
    na = cabs_up((ar, ai))
    lhs = cabs_up(ag) + (cabs_up(one_minus) + na * M2 * rad) * rad
    ok = lhs < rad
    s_re = (ys + 1) / 2
    s_im = xs / 2
    print("refined centre: z0 = %s + %s i" % (Q.fdec(xs, 60), Q.fdec(ys, 60)))
    print("                s0 = %s + %s i" % (Q.fdec(s_re, 60), Q.fdec(s_im, 60)))
    print("distance from the corpus centre in s: %s" % Q.fsci(abs(s_re - c_re) + abs(s_im - c_im)))
    print("|a g(z0)| <= %s,  |1 - a g'(z0)| <= %s,  |a| <= %s" % (Q.fsci(cabs_up(ag)), Q.fsci(cabs_up(one_minus)), Q.fsci(na)))
    print("left side %s  <  rad %s :  %s" % (Q.fsci(lhs), Q.fsci(rad), "PASS" if ok else "FAIL"))
    if out:
        json.dump(dict(title="Simple nonreal zero of the heat-flowed discriminant -15 Epstein completion at t = 3/10",
                       t="3/10", z0_re=Q.fdec(xs, digits), z0_im=Q.fdec(ys, digits), s0_re=Q.fdec(s_re, digits),
                       s0_im=Q.fdec(s_im, digits), disc_radius="1e-50", left_side=Q.fsci(lhs),
                       corpus_centre_s=["0.5514106222662167661847274930066", "15.2220378491102437357970805064390"],
                       distance_from_corpus_centre=Q.fsci(abs(s_re - c_re) + abs(s_im - c_im)),
                       M2=M2, verdict="PASS" if ok else "FAIL"), open(out, "w"), indent=1)
        print("written", out)


