"""Rigorous arithmetic envelope for the Gaussian-smoothed Q15 main sums.

This certifies the coefficient side of an AFE argument, not the AFE itself.
Run with ordinary Python, NumPy, and mpmath.  All coefficient enumeration is
integer-only; every logarithm, exponential, square root and complex error
function bound in the certificate uses directed interval arithmetic.

See SMOOTHED_ARITHMETIC_PROOF.txt for the exact quantified statement.
"""
from fractions import Fraction
from pathlib import Path
import json
import math
import time
import numpy as np
from mpmath.ctx_iv import MPIntervalContext

iv = MPIntervalContext()
iv.dps = 48
started = time.time()
T = iv.mpf(219)/800
B = iv.mpf(1)/4
Y = iv.mpf(61)/50
DELTA = iv.mpf(1)/7000
BETA = iv.pi/2
BETA_MAX = BETA + DELTA
C = iv.mpf(5)/6
RATIO_CUSHION = iv.mpf(1001)/1000
KMAX = 1500000
SQRTPI = iv.sqrt(iv.pi)
SIGMAS = {'plus': iv.mpf(5)/8, 'minus': iv.mpf(3)/8}


def serialise(value):
    if isinstance(value, dict):
        return {k: serialise(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [serialise(v) for v in value]
    if isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


# q=(m+n/2)^2+15n^2/4; enumeration rectangle contains the entire ellipse.
r = np.zeros(KMAX+1, dtype=np.int64)
nb = math.isqrt(4*KMAX//15)+1
mb = math.isqrt(KMAX)+nb+2
ms = np.arange(-mb, mb+1, dtype=np.int64)
for n in range(-nb, nb+1):
    qs = ms*ms + ms*n + 4*n*n
    qs = qs[(qs>0) & (qs<=KMAX)]
    np.add.at(r, qs, 1)
assert np.all(r % 2 == 0)
a = r//2
assert a[1] == 1
AK = int(a.sum())
assert AK == 1216714
indices = np.flatnonzero(a[2:])+2
print('Exact lattice enumeration completed:', AK, 'through', KMAX, flush=True)

# Geometric unit-cell ellipse bound, rationally relaxed to A(u)<=5u/6.
assert Fraction(387,100)**2 < 15
assert Fraction(49,40)**2 > Fraction(3,2)
assert iv.pi < iv.mpf(22)/7
assert Fraction(2200,2709)*(1+Fraction(49,4000))**2 < Fraction(5,6)

# Positive vertical-path constant Kpos >= .5 erfi(BETA_MAX/2).
z = BETA_MAX/2
term = z
ksum = iv.mpf(0)
for k in range(50):
    ksum += term/(2*k+1)
    term *= z*z/(k+1)
krem = term/101/(1-z*z/51)
KPOS = iv.mpf(111)/200  # .555
assert (ksum+krem)/SQRTPI < KPOS
KNEG = iv.exp(BETA_MAX*BETA_MAX/4)/2

# F(q)=.5 erfc(-q/2).  A finite complex power series plus an absolute
# geometric tail computes |F| at rational real grid points.  For |q/2|²<32,
# the first omitted (k=160) erf term has the displayed uniform majorant.
M = 160
R2 = iv.mpf(32)
erf_tail = iv.sqrt(R2)*R2**M/(math.factorial(M)*(2*M+1))
erf_tail /= SQRTPI*(1-R2/(M+1))
assert erf_tail < iv.mpf('1e-40')
ftable = {}
for j in range(-200, 441):
    q = iv.mpc(iv.mpf(j)/40, BETA)
    zz = q/2
    assert abs(zz)**2 < R2
    zz2 = zz*zz
    term = zz
    total = iv.mpc(0)
    for k in range(M):
        total += term/(2*k+1)
        term *= -zz2/(k+1)
    approx = iv.mpf(1)/2 + total/SQRTPI
    ftable[j] = abs(approx)+erf_tail
print('Directed complex-erfc table completed.', flush=True)

# Exact n and a_n, followed by directed log and exp values.  Float values
# below choose only grid indices; each choice is separately certified.
terms = []
for nraw in indices:
    n = int(nraw)
    v = iv.ln(n)
    terms.append((n, int(a[n]), v, float(v.mid)))
LK = iv.ln(KMAX)

# n=1 defect, uniformly N>=30000, from the complex Gaussian Mills bound.
LSTART = iv.ln(30000)
n1_defect = iv.exp((BETA_MAX*BETA_MAX-(LSTART-DELTA)**2)/4)
n1_defect /= SQRTPI*(LSTART-DELTA)
assert n1_defect < iv.mpf('1e-11')

# For y>B monotonicity of reflected coefficients holds when n<=N².
# Beyond N² use y=Y; this extra tail is bounded uniformly in N>=30000.
kappa_y = (1-T)*LSTART/2-(1+Y)/2-(1+T)*DELTA/2
assert kappa_y > 0
kextra = iv.exp(BETA_MAX*BETA_MAX/4)/(SQRTPI*(LSTART-DELTA))
extra_y_tail = kextra*C*(1+1/kappa_y)
extra_y_tail *= iv.exp(-LSTART*LSTART/4+(1+(T+iv.mpf(1)/2)*DELTA)*LSTART)
assert extra_y_tail < iv.mpf('1e-7')


def compact_bin(nlo, nhi):
    lo, hi = iv.ln(nlo), iv.ln(nhi)
    mid = (lo+hi)/2
    eps = (hi-lo)/2
    real_radius = eps+iv.mpf(1)/80+DELTA
    distance = eps+iv.mpf(1)/80+2*DELTA
    envelopes = {}
    for j, fval in ftable.items():
        aj = iv.mpf(j)/40
        mindist = abs(aj)-real_radius
        if not (mindist > 0):
            mindist = iv.mpf(0)
        deriv = iv.exp((BETA_MAX*BETA_MAX-mindist*mindist)/4)/(2*SQRTPI)
        envelopes[j] = fval+distance*deriv
    sums = {name: iv.mpf(0) for name in SIGMAS}
    mid_float = float(mid.mid)
    for n, an, v, vf in terms:
        j = round(40*(mid_float-vf))
        assert j in envelopes
        assert abs(mid-v-iv.mpf(j)/40) < iv.mpf(1)/80
        common = T*v*v/4-T*(lo-DELTA)*v/2
        for name, sig in SIGMAS.items():
            sums[name] += an*iv.exp(common-sig*v)*envelopes[j]
    assert LK-hi-DELTA > 0
    ktail = iv.exp(BETA_MAX*BETA_MAX/4)/(SQRTPI*(LK-hi-DELTA))
    bounds = {}
    for name, sig in SIGMAS.items():
        aa = (1-T)/4
        bb = 1-sig+(hi-T*lo+(1+T)*DELTA)/2
        kappa = 2*aa*LK-bb
        assert kappa > 0
        V = iv.exp(-aa*LK*LK+bb*LK-(hi+DELTA)**2/4)
        tail = ktail*(C-iv.mpf(AK)/KMAX+C/kappa)*V
        bounds[name] = {'head': sums[name], 'tail': tail,
                        'total': sums[name]+tail}
    dual = iv.exp(-B*lo)
    margin = 1-n1_defect-bounds['plus']['total']
    margin -= RATIO_CUSHION*(dual*(1+n1_defect+bounds['minus']['total'])+extra_y_tail)
    assert margin > iv.mpf(1)/8
    result = {'N_interval':[nlo,nhi], 'bounds':bounds,
              'dual_factor':dual, 'main_margin':margin}
    print('Compact bin completed:', nlo, nhi, str(margin), flush=True)
    return result


bins = [compact_bin(30000,33000), compact_bin(33000,40000)]

# Every N>=40000: maximise the simple Gaussian F envelopes pointwise in
# L=logN.  For the wrong-side envelope the unconstrained maximum occurs at
# L=(1-t)logn-delta.  This is an actual uniform estimate, not a sample in N.
NUNIFORM = 40000
L0 = iv.ln(NUNIFORM)
sums = {name:iv.mpf(0) for name in SIGMAS}
for n, an, v, vf in terms:
    if v < L0-DELTA:
        common = iv.exp(T*v*v/4-T*(L0-DELTA)*v/2)
        env = common*(1+KPOS*iv.exp(-(L0-v-DELTA)**2/4))
    else:
        opt = (1-T)*v-DELTA
        if opt < L0:
            opt = L0
        neg = KNEG*iv.exp(T*v*v/4-T*(opt-DELTA)*v/2-(v-opt-DELTA)**2/4)
        pos = (1+KPOS)*iv.exp(-T*v*v/4+T*DELTA*v)
        if neg > pos:
            env = neg
        elif pos > neg:
            env = pos
        else:
            env = neg+pos  # safe fallback for overlapping intervals
    for name, sig in SIGMAS.items():
        sums[name] += an*iv.exp(-sig*v)*env
bounds = {}
for name, sig in SIGMAS.items():
    tail = iv.mpf(0)
    for aa, prefactor in [(T*(1-T)/4,KNEG),(T/4,1+KPOS)]:
        bb = 1-sig+T*DELTA
        kappa = 2*aa*LK-bb
        assert kappa > 0
        V = iv.exp(-aa*LK*LK+bb*LK)
        tail += prefactor*(C-iv.mpf(AK)/KMAX+C/kappa)*V
    bounds[name] = {'head':sums[name], 'tail':tail,
                    'total':sums[name]+tail}
dual = iv.exp(-B*L0)
margin = 1-n1_defect-bounds['plus']['total']
margin -= RATIO_CUSHION*(dual*(1+n1_defect+bounds['minus']['total'])+extra_y_tail)
assert margin > iv.mpf(1)/8
print('Infinite N range completed:', str(margin), flush=True)

receipt = {
    'status':'PASS_SMOOTHED_MAIN_SUM_ARITHMETIC',
    'scope':'Uniform arithmetic main-sum inequality; the heated AFE and its analytic error must be proved separately.',
    't':'219/800', 'y_interval':['1/4','61/50'],
    'N_interval':['30000','infinity'],
    'alpha_box':'|Re(alpha)-logN|<=1/7000 and ||Im(alpha)|-pi/2|<=1/7000',
    'reflected_ratio_assumption':'|M_reflected/M_dominant|<=1.001*N^(-y)',
    'coefficient_cutoff':KMAX, 'A_cutoff_exact':AK,
    'nonzero_coefficients_from_2':len(terms),
    'geometric_count':'A(u)<=5u/6 for all real u>=10000',
    'erfc_grid_step':'1/40', 'erfc_series_terms':M,
    'erfc_series_absolute_tail':erf_tail,
    'K_positive':KPOS, 'K_negative':KNEG,
    'n1_defect':n1_defect, 'extra_y_tail':extra_y_tail,
    'compact_bins':bins,
    'uniform_from_40000':{'bounds':bounds,'dual_factor':dual,'main_margin':margin},
    'safe_uniform_main_margin':'>1/8',
    'analytic_error_budget_available':'1/8; if analytic error <1/20, final margin >3/40',
    'prospective_wide_z_cutoff':4*iv.pi*30000/iv.sqrt(15),
    'elapsed_seconds':time.time()-started,
}
out = Path(__file__).with_name('smoothed_arithmetic_certificate.json')
out.write_text(json.dumps(serialise(receipt), indent=2)+'\n')
print(json.dumps(serialise(receipt), indent=2))
