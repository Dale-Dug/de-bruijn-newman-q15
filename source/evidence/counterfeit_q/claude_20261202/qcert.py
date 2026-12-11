#!/usr/bin/env python3
"""
Certified real double zero of the heat-flowed discriminant -15 Epstein completion ("counterfeit" Q).
Claude, 2 December 2026.  Proof path: Python integers and Fractions only (ball.py).  No floating point.

Objects
    a        = 2 pi / sqrt(15)
    r(k)     = #{(m, n) in Z^2 : m^2 + m n + 4 n^2 = k}
    Phi_Q(u) = sum_{k >= 1} r(k) * 2 a k e^{3u} (a k e^{2u} - 2) exp(-a k e^{2u})          (even in u)
    G(x, t)  = C_t(x) = int_0^infty e^{t u^2} Phi_Q(u) cos(x u) du                           (x real)
    G_j      = d^j G / dx^j ;   dG/dt = -G_2

What is certified (see the accompanying note for the proofs of the three truncation bounds):
    balls for G_0, G_1, G_2, G_3 at a rational centre (x0, t0);
    Krawczyk test for f = (G_0, G_1) on the box |x - x0| <= rad, |t - t0| <= rad;
    G_2 != 0 on the box.

Usage:  python3 -I qcert.py [precision_bits] [log2(1/h)] [-log10(rad)] [out.json]
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
import ball as B

U_MAX = 3            # nodes u = n h, 0 <= n <= U_MAX / h
THETA_EXP = 270      # theta sums run to k = K with a (K + 1) e^{2u} >= THETA_EXP
M_DERIV = 140000     # |G_j(x, t)| <= M_DERIV for real x, 0 <= t <= 31/100, 0 <= j <= 5   (note, Lemma 3)
LOG2_TRAP_CONST = 38  # trapezoid constant: 2 cosh(31 pi / 8) J_j <= 2^38 for j <= 5, t <= 31/100 (note, Lemma 1)


def rep_numbers(kmax):
    """r(k) for 1 <= k <= kmax by direct enumeration; cross-checked against the character formula."""
    r = [0] * (kmax + 1)
    nmax = 1
    while 15 * nmax * nmax <= 4 * kmax:
        nmax += 1
    mmax = 1
    while 15 * mmax * mmax <= 16 * kmax:
        mmax += 1
    for n in range(-nmax, nmax + 1):
        for m in range(-mmax - nmax, mmax + nmax + 1):
            k = m * m + m * n + 4 * n * n
            if 0 < k <= kmax:
                r[k] += 1
    chi3 = lambda n: (0, 1, -1)[n % 3]
    chi5 = lambda n: (0, 1, -1, -1, 1)[n % 5]
    for k in range(1, kmax + 1):
        tot = 0
        for d in range(1, k + 1):
            if k % d == 0:
                tot += chi3(d) * chi5(d) + chi3(d) * chi5(k // d)
        assert tot == r[k], (k, tot, r[k])
        assert 2 * r[k] <= 9 * k           # r(k) <= 4.5 k, used in the tail bound
    return r


class Evaluator:
    def __init__(self, hs):
        self.hs = hs                                   # h = 2^-hs
        self.nodes = U_MAX << hs
        self.a = B.div_int(B.mul(B.mul_int(B.bpi(), 2), B.bsqrt_int(15)), 15)
        kmax = int(THETA_EXP / 1.6) + 8
        self.r = rep_numbers(kmax)
        self.kmax = kmax
        self._geom = None

    def geometry(self):
        """t-independent node data: Phi_Q(u_n) as balls, theta tails included in the radii."""
        if self._geom is not None:
            return self._geom
        P = B.P
        out = []
        for n in range(self.nodes + 1):
            u = (n << (P - self.hs), 0)
            e1 = B.bexp(u)
            e2 = B.mul(e1, e1)
            e3 = B.mul(e2, e1)
            v = B.mul(self.a, e2)                       # a e^{2u}
            q = B.bexp(B.neg(v))                        # exp(-a e^{2u})
            vlow = B.lower(v)
            K1 = max(3, -((-THETA_EXP * B.ONE) // vlow))  # K + 1 = ceil(THETA_EXP / v), at least 3
            K = K1 - 1
            assert K <= self.kmax
            s1 = (0, 0)
            s2 = (0, 0)
            qk = (B.ONE, 0)
            for k in range(1, K + 1):
                qk = B.mul(qk, q)
                rk = self.r[k]
                if rk:
                    s1 = B.add(s1, B.mul_int(qk, rk * k))
                    s2 = B.add(s2, B.mul_int(qk, rk * k * k))
            qK1 = B.mul(qk, q)
            # tail: sum_{k > K} r(k) k^j q^k <= 4.5 sum_{k > K} k^3 q^k <= 9 (K+1)^3 q^(K+1)   (j = 1, 2)
            qup = B.upper(q)
            assert 2 * qup * (K1 + 1) ** 3 <= B.ONE * K1 ** 3      # q (1 + 1/(K+1))^3 <= 1/2
            tail = 9 * K1 ** 3 * B.upper(qK1) + 1
            s1 = (s1[0], s1[1] + tail)
            s2 = (s2[0], s2[1] + tail)
            S = B.sub(B.mul(v, s2), B.mul_int(s1, 2))   # sum r(k) k (k v - 2) q^k
            phi = B.mul(B.mul_int(self.a, 2), B.mul(e3, S))
            out.append(phi)
        self._geom = out
        return out

    def G(self, x, t, jmax=3):
        """balls for G_0 .. G_jmax at the balls x, t (0 <= t <= 31/100, |x| <= 31)."""
        P = B.P
        hs = self.hs
        geom = self.geometry()
        acc = [(0, 0) for _ in range(jmax + 1)]
        for n in range(self.nodes + 1):
            heat = B.bexp(B.shr(B.mul_int(t, n * n), 2 * hs))      # exp(t u^2)
            w = B.mul(geom[n], heat)
            if n == 0:
                w = B.shr(w, 1)
            c, s = B.bcossin(B.shr(B.mul_int(x, n), hs))
            wc = B.mul(w, c)
            ws = B.mul(w, s)
            # u^j cos(x u + j pi / 2):  j=0: cos ; 1: -u sin ; 2: -u^2 cos ; 3: u^3 sin ; 4: u^4 cos ; 5: -u^5 sin
            for j in range(jmax + 1):
                base = wc if j % 2 == 0 else ws
                term = B.shr(B.mul_int(base, n ** j), j * hs) if j else base
                if j % 4 in (1, 2):
                    term = B.neg(term)
                acc[j] = B.add(acc[j], term)
        res = []
        # trapezoid error <= 2^LOG2_TRAP_CONST / (exp(pi^2 2^(hs-2)) - 1), node tail beyond u = 3 below 1e-250
        e_bits = (98696 * (1 << hs) // 4 * 14426) // (10 ** 8)     # floor(pi^2 2^(hs-2) log2 e), from below
        extra = (1 << max(0, P - (e_bits - LOG2_TRAP_CONST - 1))) + 2
        for j in range(jmax + 1):
            g = B.shr(acc[j], hs)
            res.append((g[0], g[1] + extra))
        return res


def krawczyk(ev, x0, t0, rad):
    """x0, t0, rad Fractions.  Returns a dict with the exact quantities of the test."""
    xb = B.from_frac(x0)
    tb = B.from_frac(t0)
    assert t0 + rad <= Fraction(31, 100) and abs(x0) + rad <= 31
    G0, G1, G2, G3 = ev.G(xb, tb, 3)
    ONE = B.ONE
    c1, c2, c3 = G1[0], G2[0], G3[0]
    det = Fraction(c2 * c2 - c1 * c3, ONE * ONE)                     # det of midpoint Jacobian [[G1,-G2],[G2,-G3]]
    A = [[Fraction(-c3, ONE) / det, Fraction(c2, ONE) / det],
         [Fraction(-c2, ONE) / det, Fraction(c1, ONE) / det]]
    Ab = [[B.from_frac(A[i][j]) for j in range(2)] for i in range(2)]   # any matrix is admissible; this is the one used
    Aex = [[Fraction(Ab[i][j][0], ONE) for j in range(2)] for i in range(2)]
    Ab = [[(Ab[i][j][0], 0) for j in range(2)] for i in range(2)]       # use the fixed-point matrix exactly
    f = [G0, G1]
    J = [[G1, B.neg(G2)], [G2, B.neg(G3)]]
    Af = [B.add(B.mul(Ab[i][0], f[0]), B.mul(Ab[i][1], f[1])) for i in range(2)]
    E = [[B.sub((ONE if i == j else 0, 0), B.add(B.mul(Ab[i][0], J[0][j]), B.mul(Ab[i][1], J[1][j]))) for j in range(2)]
         for i in range(2)]
    normAf = max(Fraction(B.absup(Af[i]), ONE) for i in range(2))
    eps0 = max(sum(Fraction(B.absup(E[i][j]), ONE) for j in range(2)) for i in range(2))
    normA = max(sum(abs(Aex[i][j]) for j in range(2)) for i in range(2))
    kappa = eps0 + normA * 4 * M_DERIV * rad
    rho = normAf + kappa * rad
    g2_low = Fraction(abs(G2[0]) - G2[1], ONE) - 2 * M_DERIV * rad    # lower bound for |G_2| on the box
    return dict(G=[G0, G1, G2, G3], normAf=normAf, eps0=eps0, normA=normA, kappa=kappa, rho=rho,
                ok=(rho < rad and kappa < 1 and g2_low > 0), g2_low=g2_low)


def newton(ev, x0, t0, steps=5, digits=90):
    """non-rigorous refinement on ball midpoints (only used to choose the centre)."""
    ONE = B.ONE
    q = 10 ** digits
    for it in range(steps):
        G0, G1, G2, G3 = ev.G(B.from_frac(x0), B.from_frac(t0), 3)
        g0, g1, g2, g3 = (Fraction(g[0], ONE) for g in (G0, G1, G2, G3))
        det = -g1 * g3 + g2 * g2
        dx = (-g3 * g0 + g2 * g1) / det          # (dx, dt) = -J^{-1} (g0, g1),  J^{-1} = [[-g3, g2], [-g2, g1]] / det
        dt = (-g2 * g0 + g1 * g1) / det
        x0 = Fraction(round((x0 - dx) * q), q)
        t0 = Fraction(round((t0 - dt) * q), q)
        yield it, x0, t0, abs(dx), abs(dt)


def fdec(fr, digits):
    s = "-" if fr < 0 else ""
    fr = abs(fr)
    n = fr.numerator * 10 ** digits // fr.denominator
    st = str(n).rjust(digits + 1, "0")
    return s + st[:-digits] + "." + st[-digits:]


def fsci(fr):
    fr = Fraction(fr)
    if fr == 0:
        return "0"
    e = 0
    a = abs(fr)
    while a < 1:
        a *= 10; e -= 1
    while a >= 10:
        a /= 10; e += 1
    return ("-" if fr < 0 else "") + f"{float(a):.3f}e{e}"


if __name__ == "__main__":
    bits = int(sys.argv[1]) if len(sys.argv) > 1 else 384
    hs = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    rexp = int(sys.argv[3]) if len(sys.argv) > 3 else 50
    out = sys.argv[4] if len(sys.argv) > 4 else None
    B.set_precision(bits)
    T0 = time.time()
    ev = Evaluator(hs)
    x0 = Fraction(3043467086207523, 10 ** 14)          # double precision starting values
    t0 = Fraction(305270713024305, 10 ** 15)
    digits = 70 if bits <= 400 else 100
    for it, x0, t0, dx, dt in newton(ev, x0, t0, steps=6, digits=digits):
        print(f"newton {it}: |dx| = {fsci(dx)}  |dt| = {fsci(dt)}", flush=True)
    rad = Fraction(1, 10 ** rexp)
    res = krawczyk(ev, x0, t0, rad)
    names = ["G_0", "G_1", "G_2", "G_3"]
    print(f"precision {bits} bits, h = 2^-{hs}, nodes {ev.nodes + 1}, time {time.time() - T0:.1f}s")
    print("x0 =", fdec(x0, digits))
    print("t0 =", fdec(t0, digits))
    for nm, g in zip(names, res["G"]):
        mid, rr = B.dec(g, 60)
        print(f"{nm}(x0,t0) = {mid}  +/- {rr}")
    for k in ("normAf", "eps0", "normA", "kappa", "rho", "g2_low"):
        print(f"{k:7s} = {fsci(res[k])}")
    print("rad     =", fsci(rad))
    print("KRAWCZYK TEST:", "PASS" if res["ok"] else "FAIL")
    if out:
        cert = dict(
            title="Certified real double zero of the heat-flowed discriminant -15 Epstein completion",
            date="2026-12-02", precision_bits=bits, log2_inverse_step=hs, nodes=ev.nodes + 1,
            x0=fdec(x0, digits), t0=fdec(t0, digits), box_radius=f"1e-{rexp}",
            balls={nm: {"mid_times_2^P": str(g[0]), "rad_times_2^P": str(g[1]), "mid": B.dec(g, 70)[0], "rad": B.dec(g, 70)[1]}
                   for nm, g in zip(names, res["G"])},
            krawczyk={k: fsci(res[k]) for k in ("normAf", "eps0", "normA", "kappa", "rho", "g2_low")},
            constants=dict(U_MAX=U_MAX, THETA_EXP=THETA_EXP, M_DERIV=M_DERIV, LOG2_TRAP_CONST=LOG2_TRAP_CONST),
            verdict="PASS" if res["ok"] else "FAIL",
            lower_bound_for_t_star=fdec(t0 - rad, rexp + 2),
            upper_bound_for_t_star=fdec(t0 + rad, rexp + 2),
        )
        with open(out, "w") as fh:
            json.dump(cert, fh, indent=1)
        print("written", out)


