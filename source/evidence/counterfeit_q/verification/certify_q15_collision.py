#!/usr/bin/env python3
"""Directed interval certificate for one Q15 heat collision, not global Lambda.

No data or executable from the archived Q15 producer is imported.  The
quadratic-form coefficients are counted directly and the real theta integral
is evaluated by a rigorous trapezoidal enclosure.  See THEOREM_AND_BOUNDS.txt.
Dependencies: mpmath only.  All claimed inclusions are interval comparisons.
"""
from pathlib import Path
from collections import Counter
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import json, time
import mpmath as m

OUT = Path(__file__).resolve().parents[1] / 'output'
OUT.mkdir(parents=True, exist_ok=True)
m.mp.dps = 85
m.iv.dps = 85
MP=m.mp; IV=m.iv
STEP_DEN=128
END=4
MAX_FORM=128
ERROR='1e-55'
RADIUS='1e-30'

def coefficients(limit):
    counts=Counter()
    # q=(m+n/2)^2+15n^2/4, so this box contains every q<=128.
    for n in range(-20,21):
        for a in range(-30,31):
            q=a*a+a*n+4*n*n
            if 0<q<=limit: counts[q]+=1
    return sorted(counts.items())

COEFF=coefficients(MAX_FORM)

def build_table(ctx):
    c=2*ctx.pi/ctx.sqrt(ctx.mpf(15))
    out=[]
    for j in range(STEP_DEN*END+1):
        u=ctx.mpf(j)/STEP_DEN
        e2=ctx.exp(2*u); e3=ctx.exp(3*u)
        phi=ctx.mpf(0)
        for q,r in COEFF:
            a=c*q
            phi+=r*2*a*e3*(a*e2-2)*ctx.exp(-a*e2)
        weight=ctx.mpf(1)/(STEP_DEN*(2 if j==0 else 1))
        out.append((u,phi*weight))
    return out

def evaluate(ctx,table,x,t,maxder=3,enclose=False):
    vals=[ctx.mpf(0) for _ in range(maxder+1)]
    for u,w in table:
        base=w*ctx.exp(t*u*u)
        co=ctx.cos(x*u); si=ctx.sin(x*u)
        pattern=(co,-si,-co,si)
        uk=ctx.mpf(1)
        for k in range(maxder+1):
            vals[k]+=base*uk*pattern[k%4]
            uk*=u
    if enclose:
        err=IV.mpf([-MP.mpf(ERROR),MP.mpf(ERROR)])
        vals=[v+err for v in vals]
    return vals

def endpoints(v):
    # Endpoints are exact mpf tuples, not binary64 conversions.
    return MP.make_mpf(v._mpi_[0]),MP.make_mpf(v._mpi_[1])

def render(v,digits=70):
    result=[]
    for exact,rounding in zip(v._mpi_,(ROUND_FLOOR,ROUND_CEILING)):
        sign,man,exp,_=exact
        numerator=(-1 if sign else 1)*man
        denominator=1
        if exp>=0:numerator*=2**exp
        else:denominator=2**(-exp)
        with localcontext() as ctx:
            ctx.prec=digits;ctx.rounding=rounding
            result.append(str(Decimal(numerator)/Decimal(denominator)))
    return result

def strict_inside(v,r):
    lo,hi=endpoints(v)
    return -r<lo and hi<r

def main():
    started=time.time()
    tab=build_table(MP)
    x=MP.mpf('30.43467086207523'); t=MP.mpf('0.305270713024306')
    for _ in range(12):
        h=evaluate(MP,tab,x,t)
        jac=MP.matrix([[h[1],-h[2]],[h[2],-h[3]]])
        step=MP.lu_solve(jac,MP.matrix([-h[0],-h[1]]))
        x+=step[0]; t+=step[1]
        if max(abs(step[0]),abs(step[1]))<MP.mpf('1e-65'):break
    # Decimal centres are exact rationals as far as the certificate is concerned.
    xc=MP.nstr(x,65); tc=MP.nstr(t,65)
    center=[IV.mpf(xc),IV.mpf(tc)]
    radius=MP.mpf(RADIUS)
    delta=[IV.mpf([-radius,radius]),IV.mpf([-radius,radius])]
    box=[center[i]+delta[i] for i in range(2)]
    assert endpoints(box[0])[0]>30 and endpoints(box[0])[1]<31
    assert endpoints(box[1])[0]>0 and endpoints(box[1])[1]<1
    itab=build_table(IV)
    hc=evaluate(IV,itab,*center,enclose=True)
    hb=evaluate(IV,itab,*box,enclose=True)
    J=[[hb[1],-hb[2]],[hb[2],-hb[3]]]
    hm=evaluate(MP,tab,MP.mpf(xc),MP.mpf(tc))
    inverse=MP.inverse(MP.matrix([[hm[1],-hm[2]],[hm[2],-hm[3]]]))
    Y=[[IV.mpf(MP.nstr(inverse[i,j],65)) for j in range(2)] for i in range(2)]
    residual=[hc[0],hc[1]]
    A=[[IV.mpf(1 if i==j else 0)-sum((Y[i][k]*J[k][j] for k in range(2)),IV.mpf(0)) for j in range(2)] for i in range(2)]
    K=[-sum((Y[i][k]*residual[k] for k in range(2)),IV.mpf(0))+sum((A[i][k]*delta[k] for k in range(2)),IV.mpf(0)) for i in range(2)]
    include=all(strict_inside(v,radius) for v in K)
    h2=endpoints(hb[2]); nondegenerate=h2[1]<0 or h2[0]>0
    row_norms=[]
    for row in A:
        row_norms.append(sum(max(abs(a),abs(b)) for a,b in map(endpoints,row)))
    # The acceptance test uses exact endpoint comparisons with the dyadic 1/4.
    # Each row then has absolute sum <1/2. Displayed row norms are diagnostics.
    contraction=all(max(abs(a),abs(b))<MP.mpf(1)/4 for row in A for a,b in map(endpoints,row))
    # Deliberately coarse analytic bounds, all checked with outward intervals.
    disc=4*IV.mpf('1e29')/(IV.exp(64*IV.pi)-1)
    theta=(5*4096*IV.exp(16)*96*(IV.mpf(4)/3)*129**3*IV.exp(-IV.mpf(8)*129/5))
    tail=IV.mpf('1e-300')
    analytic_error=disc+theta+tail
    error_ok=endpoints(analytic_error)[1]<MP.mpf(ERROR)
    receipt={
      'status':'PASS' if include and nondegenerate and contraction and error_ok else 'FAIL',
      'scope':'One unique nondegenerate real double zero; this is a lower-bound certificate, not a global upper bound for Lambda_Q15.',
      'function':'Q15=(zeta*L_chi_-15+L_chi_-3*L_chi_5)/2',
      'normalisation':'H_t(z)=C_t((1+i*z)/2); C_t=exp((t/4)*d_s^2) C; H_t satisfies d_t H=-d_z^2 H',
      'precision_decimal_digits':85,'step_denominator':STEP_DEN,'endpoint':END,'theta_max_form':MAX_FORM,
      'counted_form_values':COEFF,
      'center_x':xc,'center_t':tc,'radius_each_coordinate':RADIUS,
      'root_x_interval':render(box[0]),'root_t_interval':render(box[1]),
      'height_Im_s_interval':render(box[0]/2),
      'krawczyk_displacement':list(map(render,K)),
      'jacobian_contraction_row_norms':[MP.nstr(q,30) for q in row_norms],
      'Hxx_box':render(hb[2]),'Hxxx_box':render(hb[3]),
      'analytic_errors':{'trapezoidal':render(disc),'theta_truncation':render(theta),'lattice_tail':'<1e-300','total':render(analytic_error),'assigned_error':ERROR},
      'checks':{'strict_krawczyk_inclusion':include,'jacobian_contraction':contraction,'nondegenerate_double_zero':nondegenerate,'analytic_error_budget':error_ok},
      'elapsed_seconds':round(time.time()-started,3)
    }
    (OUT/'Q15_Collision_Interval_Certificate.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:v for k,v in receipt.items() if k!='counted_form_values'},indent=2),flush=True)
    assert receipt['status']=='PASS'

if __name__=='__main__':main()
