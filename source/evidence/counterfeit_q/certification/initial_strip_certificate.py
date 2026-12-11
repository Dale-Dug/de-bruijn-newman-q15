#!/usr/bin/env python3
"""Exact arithmetic certificate for Q15 zero-free on Re(s)>=6/5.
Only Python standard library. Floating guesses are corrected by integer inequalities.
"""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,time
start=time.time()
N=10_000_000
Q=10**15
Q5=Q**5
sieve=bytearray(b'\x01')*(N+1)
sieve[0:2]=b'\x00\x00'
for p in range(2,isqrt(N)+1):
    if sieve[p]: sieve[p*p:N+1:p]=b'\x00'*(((N-p*p)//p)+1)
primes=[p for p in range(2,N+1) if sieve[p] and p%15 in (2,8)]

def root_upper(n,power):
    """Return k with n^(-power/5) < k/Q, by exact fifth-power comparison."""
    n_power=n**power
    k=max(0,int(Q/(n**(power/5))))
    while k**5*n_power>Q5: k-=1
    while (k+1)**5*n_power<=Q5: k+=1
    assert k**5*n_power<=Q5<(k+1)**5*n_power
    return k+1

def atan_num(n):
    """Upper atan(n^-6/5) with common denominator 15 Q^5."""
    k=root_upper(n,6)
    assert 0<k<Q
    return 15*k*Q**4-5*k**3*Q**2+3*k**5

DEN=15*Q5
finite_num=2*(atan_num(3)+atan_num(5))+4*sum(atan_num(p) for p in primes)
finite=F(finite_num,DEN)
tail=F(0)
firsts={}
for residue in (2,8):
    n=15*((N-residue)//15+1)+residue
    firsts[str(residue)]=n
    # Sum over ALL integers in this progression, using decreasing-function integral.
    tail+=F(root_upper(n,6),Q)+F(root_upper(n,1),3*Q)
tail*=4
upper=finite+tail
pi_lower=F(314159,100000)
assert upper<pi_lower
# Elementary certified pi lower via Machin's formula and alternating rational series.
def atan_lower(v,terms):
    assert terms%2==0
    return sum(((-1)**j*v**(2*j+1)/F(2*j+1) for j in range(terms)),F(0))
def atan_upper(v,terms):
    assert terms%2==1
    return sum(((-1)**j*v**(2*j+1)/F(2*j+1) for j in range(terms)),F(0))
pi_machin_lower=16*atan_lower(F(1,5),12)-4*atan_upper(F(1,239),3)
assert pi_machin_lower>pi_lower
receipt={
 'status':'PASSED',
 'object':'Q15=(zeta L_chi-15+L_chi-3 L_chi5)/2',
 'sigma':'6/5','sieve_limit':N,'prime_residue_classes':[2,8],
 'finite_prime_count':len(primes),'rational_root_denominator':Q,
 'finite_phase_upper_fraction':str(finite),'finite_phase_upper_decimal':float(finite),
 'tail_phase_upper_fraction':str(tail),'tail_phase_upper_decimal':float(tail),
 'full_phase_upper_fraction':str(upper),'full_phase_upper_decimal':float(upper),
 'pi_lower':'314159/100000','strict_margin_over_full_upper':str(pi_lower-upper),
 'first_tail_integers':firsts,
 'arctan_bound':'atan(r) <= r-r^3/3+r^5/5 for 0<=r<=1; monotone polynomial evaluated at exact rational upper bounds',
 'tail_bound':'4 sum_(a=2,8) [n_a^(-6/5)+(1/3)n_a^(-1/5)]',
 'pi_lower_method':'Machin formula: 16 atan(1/5)-4 atan(1/239), exact alternating bounds',
 'conclusion':'Q15 has no zeros on Re(s)>=6/5. Completed C has zeros only in -1/5<Re(s)<6/5, hence |Im(z)|<7/5.',
 'heat_consequence':'Under the stated wide heat normalisation and de Bruijn strip theorem, Lambda_Q <= 49/50.',
 'scope':'Initial strip only; does not certify high-height exclusion near t=0.305270713.',
 'elapsed_seconds':time.time()-start,
}
out=Path(__file__).with_name('initial_strip_receipt.json')
out.write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps({k:v for k,v in receipt.items() if 'fraction' not in k and k!='strict_margin_over_full_upper'},indent=2))
