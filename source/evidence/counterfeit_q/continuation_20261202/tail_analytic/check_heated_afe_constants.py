"""Directed checks for the explicit heated, Gaussian-smoothed Q15 AFE.

This verifies scalar inequalities in HEATED_SMOOTHED_AFE_PROOF.txt.
It is not by itself a certificate of the arithmetic main-sum lower bound.
"""
from pathlib import Path
from fractions import Fraction as F
import json
from mpmath.ctx_iv import MPIntervalContext

iv=MPIntervalContext(); iv.dps=55
t=iv.mpf(219)/800
a=t/4
delta=iv.mpf(1)/10
N0=22000
c=2*iv.pi/iv.sqrt(15)
T0=c*N0
L0=iv.ln(N0)
assert T0>35000
assert L0>9 and L0<10

# The explicit elementary lattice bound gives Q(6/5)<9.
assert F(19,5)**2<15
qbound=F(6,5)*(F(20,1)/F(19,5)+F(10,7)+F(20,7)/F(19,5))
assert qbound<9

eta0=iv.mpf(1)/17500
e0=iv.mpf(1)/7000
bmin=1-eta0
Dmin=1-t*eta0
betamax=iv.mpf(393)/250
assert iv.pi/2+e0<betamax
Kmax=iv.sqrt(iv.pi/bmin)*iv.exp(betamax**2/(4*bmin))
Vmax=1/(2*bmin)+betamax**2/(4*bmin**2)
assert Kmax<iv.mpf(33)/10
assert Vmax<iv.mpf(9)/8
assert iv.exp(a*betamax**2)<iv.mpf(6)/5

# Uniformly: L^2/T<1/350, L/T<1/3500, where L=log N.
# Both left sides decrease for N>=N0, as L0>9.
assert L0**2/T0<iv.mpf(1)/350
assert L0/T0<iv.mpf(1)/3500
correction=a/Dmin*(t/175+iv.mpf(1)/175+iv.mpf(1)/4375
                   +(e0+2*eta0*delta)**2)
positive_factor=iv.exp(delta**2+delta*e0+eta0*delta**2+correction)/iv.sqrt(Dmin)
assert positive_factor<iv.mpf(1011)/1000
assert t/(2*Dmin)<iv.mpf(7)/50
assert t/(2*Dmin)*(e0+2*eta0*delta)+delta<iv.mpf(101)/1000
assert t/(2*Dmin)<iv.mpf(3)/20

dmax=iv.mpf(131)/100
negative_correction=2*a/700+dmax/7000+eta0*dmax**2
assert iv.exp(negative_correction)<iv.mpf(1001)/1000
assert iv.sqrt(1-t)>iv.mpf(17)/20
positive_constant=F(900,31)*F(33,10)*F(6,5)*F(1011,1000)
negative_constant=F(900,31)*F(33,10)*F(6,5)*F(1001,1000)*F(20,17)
assert positive_constant<120
assert negative_constant<136

# Reflected/dominant gamma-plus-heat ratio is at most 1.001*N^(-y).
ratio_log_bound=iv.mpf(61)/50*(iv.mpf(5)/35000
                   +t*(iv.mpf(1)/3500+iv.mpf('2.001')/35000))
assert ratio_log_bound<iv.mpf(3)/10000
assert iv.exp(ratio_log_bound)<iv.mpf(1001)/1000

# Explicit monotone error envelopes.
def P(N):
    L=iv.ln(N); T=c*N
    return 120/T*iv.exp(L/10)*(iv.mpf(9)*(L+1)**2/400+iv.mpf(51)/40)
def R(N,d):
    L=iv.ln(N); T=c*N
    return 136/T*(d*d+iv.mpf(9)/8)*iv.exp(d*d/(1-t)+d*L-a*L*L)

p=P(N0)
rp=R(N0,iv.mpf(23)/40)
rm=R(N0,iv.mpf(33)/40)
ratio=iv.mpf(1001)/1000*iv.exp(-L0/4)
combined=p*(1+ratio)+rp+ratio*rm
assert combined<iv.mpf(49)/1000
assert combined+iv.mpf('1e-999')<iv.mpf(1)/20

# Constants used to dispose of |Im w|>T/2 without a Stirling estimate.
rootvar=iv.sqrt(t/(2*(1-t)))
mu=t*iv.mpf(121)/100/(1-t)
zp=iv.exp(1+delta**2)/iv.sqrt(1-t)*iv.exp((iv.mpf(121)/100)**2/(1-t))
zm=iv.exp(1+(iv.mpf(6)/5)**2)/iv.sqrt(1-t)*iv.exp(dmax**2/(1-t))
assert zp+zm<200
assert iv.mpf(221)/100+mu+rootvar<4
assert iv.mpf(6)/5+1<4
linear_negative_bound=iv.mpf(6)/5/iv.sqrt(1-t)*iv.exp(dmax**2/t+dmax**2/(1-t)+iv.mpf(1)/1000)
assert linear_negative_bound<10000

receipt={
  'status':'PASS_HEATED_AFE_SCALAR_CONSTANTS',
  'scope':'Scalar checks for the proved smoothed heated AFE. A separate arithmetic lower bound for its smoothed main sums is required to conclude zero-freeness.',
  'time':'219/800','smoothing_parameter':'1','contour_floor':'1/10',
  'right_convergence_line':'6/5','Q_on_right_bound':'<9',
  'N_lower':N0,'T_lower':str(T0),
  'sigma_domain':['-11/100','111/100'],
  'paired_y_domain':['1/4','61/50'],
  'alpha_error':'|alpha(s)-(log N+i*pi/2)|<=5/T (upper half-plane)',
  'gamma_heat_ratio':'<= (1001/1000) N^(-y)',
  'positive_error_at_N0':str(p),
  'negative_dominant_error_at_N0':str(rp),
  'negative_reflected_error_at_N0':str(rm),
  'reflected_ratio_at_N0':str(ratio),
  'combined_error_envelope_at_N0':str(combined),
  'uniform_combined_normalized_error':'<1/20 for all N>=22000 and paired y in [1/4,61/50]',
  'far_contour_tail':'<1e-999 for both components combined',
  'positive_envelope_constant':str(positive_constant),
  'negative_envelope_constant':str(negative_constant),
  'positive_auxiliary_factor':str(positive_factor),
  'negative_auxiliary_factor':str(iv.exp(negative_correction)),
}
out=Path(__file__).with_name('HEATED_AFE_CONSTANTS.json')
out.write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
