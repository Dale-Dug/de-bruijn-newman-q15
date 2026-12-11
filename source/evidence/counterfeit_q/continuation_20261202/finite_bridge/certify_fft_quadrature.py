"""Directed checks for the shifted-theta quadrature lemma, Q15 at t=219/800.

This verifies explicit analytic majorants; it does not infer a global bound
from a finite sample of the kernel. See Q15_FFT_QUADRATURE_PROOF.txt.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
from mpmath.ctx_iv import MPIntervalContext

HERE = Path(__file__).resolve().parent
iv = MPIntervalContext()
iv.dps = 80
checks = []


def check(name, assertion):
    assert bool(assertion), name
    checks.append(name)


def I(x):
    if isinstance(x, F):
        return iv.mpf(x.numerator) / x.denominator
    return iv.mpf(x)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    # a=2*pi/sqrt(15), elementary rational bounds.
    a_lower, a_upper = F(1256, 775), F(13, 8)
    check('pi > 157/50', iv.pi.a > I(F(157, 50)).b)
    check('pi < 22/7', iv.pi.b < I(F(22, 7)).a)
    check('sqrt15 < 31/8', F(31, 8)**2 > 15)
    check('sqrt15 > 387/100', F(387, 100)**2 < 15)
    check('a upper follows from rational bounds', F(4400, 2709) < a_upper)
    beta, beta_mid = F(81, 500000), F(81, 125000)
    qsmall = F(1, 10000)
    for label, angle, lower in [
        ('upper analytic boundary', F(1, 10000), beta),
        ('central shift', F(1, 2500), beta_mid),
    ]:
        check(label + ' damping lower', a_lower*(angle-angle**3/6) > lower)

    # Exact representation counts. The displayed box contains all q<=2000:
    # |n|<24 and |m|<45+12=57 from q=(m+n/2)^2+15*n^2/4.
    K = 2000
    check('enumeration n range contains all representations', 4*K < 15*24**2)
    check('enumeration m range contains all representations', K < 45**2)
    counts = Counter()
    for n in range(-30, 31):
        for m in range(-80, 81):
            k = m*m+m*n+4*n*n
            if 0 < k <= K:
                counts[k] += 1
    r2_head = sum((F(r, k*k) for k, r in counts.items()), F())
    r2_upper = r2_head + F(12, K)
    check('R2 head plus proven tail < 27/10', r2_upper < F(27, 10))
    check('pointwise coefficient bound constant', F(8, 3)+2 < F(9, 2)+1)
    # For the actual bound r(k)<(8/sqrt(15)+2)k<9k/2, use sqrt15>16/5.
    check('sqrt15 > 16/5', F(16, 5)**2 < 15)
    check('pointwise r(k) <= 9k/2', F(8, 1)/F(16, 5)+2 <= F(9, 2))

    check('sum k^3 tail factor', (1+4*qsmall+qsmall*qsmall)/(1-qsmall)**4 < F(1001, 1000))
    check('2 sum k^2 tail factor', 2*(1+qsmall)/(1-qsmall)**3 < F(1001, 500))
    delta, t, Y, U0 = I(F(9, 3200)), I(F(219, 800)), I(F(3, 2)), I(F(11, 2))
    aa, bb = I(a_upper), I(beta)
    check('Gamma(4+delta) log-convex bound < 6.1', (6*I(4)**delta).b < I(F(61, 10)).a)
    check('Gamma(3+delta) log-convex bound < 2.01', (2*I(3)**delta).b < I(F(201, 100)).a)
    head = I(F(27, 10))*(aa*aa*I(F(61, 10))*bb**(-4-delta)
                              + 2*aa*I(F(201, 100))*bb**(-3-delta))

    def envelope(u, damping):
        w = damping*iv.exp(2*u)
        p = 9*aa*iv.exp(t*u*u+(Y+3)*u)*(I(F(1001, 1000))*aa*iv.exp(2*u)
                                             + I(F(1001, 500)))*iv.exp(-w)
        slope = 2*t*u+Y+5-2*w
        slope_derivative = 2*t-4*w
        return w, p, slope, slope_derivative

    w, density, slope, slope_derivative = envelope(U0, bb)
    check('q at 11/2 below 1e-4', iv.exp(-w).b < I(qsmall).a)
    check('analytic-boundary tail log slope <= -9', slope.b < I(-9).a)
    check('analytic-boundary tail log slope decreases', slope_derivative.b < 0)
    full_l1 = 2*(head+density/9)
    M = I(150000000000000000)
    check('full-line analytic-boundary L1 < 1.5e17', full_l1.b < M.a)
    d, h, X = I(F(3, 20000)), I(F(1, 65536)), I(100000)
    check('frequency below first alias', X.b < (2*iv.pi/h).a)
    alias = M*iv.exp(d*X)/(iv.exp(2*iv.pi*d/h)-1)
    check('alias error < 0.000735', alias.b < I(F(735, 1000000)).a)

    wm, pm, sm, spm = envelope(I(6), I(beta_mid))
    check('central-shift q at 6 below 1e-4', iv.exp(-wm).b < I(qsmall).a)
    check('central-shift tail log slope <= -200', sm.b < I(-200).a)
    check('central-shift tail log slope decreases', spm.b < 0)
    node_tail = pm*h/(iv.exp(200*h)-1)
    check('omitted-node tail < 3.1e-26', node_tail.b < I('3.1e-26').a)
    check('total quadrature and node tail < 0.001', (alias+node_tail).b < I(F(1, 1000)).a)

    # Base modular theta tails, for each coefficient of its degree-two jet.
    theta_tail = 64*13**4*iv.exp(-I(F(12, 5))*13**2)
    theta_ratio = I(F(14, 13))**4*iv.exp(-I(F(12, 5))*27)
    check('base modular theta tail geometric ratio < 1/2', theta_ratio.b < I(F(1, 2)).a)
    check('base modular theta tail < 1e-169', theta_tail.b < I('1e-169').a)
    check('base modular theta assigned tail 1e-120 is sufficient', theta_tail.b < I('1e-120').a)
    receipt = {
        'status': 'PASS',
        'scope': 'Uniform identification of exact finite shifted-theta exponential sum with exp(phi*z) H_(219/800)(z); no sampled-kernel argument.',
        'time': '219/800', 'phi': 'pi/4-1/5000', 'h': '1/65536', 'U': '6',
        'analytic_contour_half_width': '3/20000',
        'z_domain': '|Re z| <= 100000, |Im z| <= 3/2',
        'precision_decimal_digits': 80,
        'R2_exact_head': str(r2_head),
        'R2_exact_head_plus_tail': str(r2_upper),
        'R2_upper_assigned': '27/10',
        'half_line_head_bound': str(head),
        'half_line_tail_density_at_11_over_2': str(density),
        'full_line_boundary_L1_bound': str(full_l1),
        'full_line_boundary_L1_assigned': '150000000000000000',
        'infinite_trapezoid_alias_bound': str(alias),
        'omitted_node_tail_bound': str(node_tail),
        'total_uniform_error_assigned': '1/1000',
        'base_modular_theta_tail_bound': str(theta_tail),
        'passed_checks': checks,
        'dependencies_sha256': {
            'certify_fft_quadrature.py': sha(Path(__file__)),
            '../validated_fft/theta_kernel.cpp': sha(HERE.parent/'validated_fft'/'theta_kernel.cpp'),
        },
    }
    output = HERE/'Q15_FFT_QUADRATURE_RECEIPT.json'
    output.write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({'status': receipt['status'], 'checks': len(checks),
                      'uniform_error': '1/1000', 'receipt': str(output)}, indent=2))


if __name__ == '__main__':
    main()
