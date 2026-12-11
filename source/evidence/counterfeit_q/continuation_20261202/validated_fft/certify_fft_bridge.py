"""Validated finite contours for the actual Q15 heat flow.
The separate analytic quadrature and rounding proof receipts are checked
before the finite exponential-sum contour certificate is accepted.

The transform below is an explicit radix-2 algorithm. NumPy FFT is not used
by the certification path. All reported rounding allowances are absolute.
"""
from pathlib import Path
import math,json,time,sys,hashlib,platform
import numpy as np
from mpmath.ctx_iv import MPIntervalContext

ROOT=Path(__file__).resolve().parent
PUBLIC_ROOT=ROOT.parents[3]
PROOF_SOURCE=PUBLIC_ROOT/'sections/computational_appendix.tex'
CACHE_ROOT=PUBLIC_ROOT/'reproduction_work/fft_arrays'
iv=MPIntervalContext();iv.dps=65
N=1<<24;DEN=1<<16;J=6*DEN+1
KL=1629;KR=4_000_000
TWIDDLE_ERROR=2.0**-44
EXP_ERROR=2.0**-44
FFT_ROUND_FACTOR=25*2.0**-43

def norm(v):
    return np.sqrt(v.real*v.real+v.imag*v.imag)

def singleton_complex(x):
    # Each component is an outward MP interval. Conversion endpoints differ
    # by at most one binary64 spacing; midpoint error is below 4u here.
    return complex(float(x.real.mid),float(x.imag.mid))

def unit_roots():
    w=np.empty(N//2,dtype=np.complex128);w[0]=1
    for b in range(23):
        angle=2*iv.pi*(1<<b)/N
        z=complex(float(iv.cos(angle).mid),float(iv.sin(angle).mid))
        m=1<<b;w[m:2*m]=w[:m]*z
    return w

def positive_exp_grid(rate,count=J):
    """e^(rate*j/DEN) using at most19 rounded products per node."""
    out=np.ones(1,dtype=np.float64)
    for b in range((count-1).bit_length()):
        factor=float(iv.exp(iv.mpf(rate)*(1<<b)/DEN).mid)
        out=np.concatenate((out,out*factor))
    return out[:count]

def bit_reverse24(k):
    v=np.asarray(k,dtype=np.uint32).copy()
    v=((v>>1)&0x55555555)|((v&0x55555555)<<1)
    v=((v>>2)&0x33333333)|((v&0x33333333)<<2)
    v=((v>>4)&0x0f0f0f0f)|((v&0x0f0f0f0f)<<4)
    v=((v>>8)&0x00ff00ff)|((v&0x00ff00ff)<<8)
    v=(v>>16)|(v<<16)
    return v>>8

def transform(a,w):
    """Unnormalised positive-sign DFT, output in bit-reversed order."""
    size=len(a);length=size
    while length>=2:
        view=a.reshape(-1,length);half=length//2
        left=view[:,:half].copy();right=view[:,half:].copy()
        view[:,:half]=left+right
        view[:,half:]=(left-right)*w[::size//length]
        length//=2
    return a

def pair_sum(v):
    a=v.copy()
    while len(a)>1:
        n=len(a)//2
        b=a[:2*n].reshape(n,2).sum(axis=1)
        if len(a)&1:b=np.concatenate((b,a[-1:]))
        a=b
    return a[0]

def winding_piece(a):
    p=a[:-1];q=a[1:]
    up=(p.imag<=0)&(q.imag>0);down=(p.imag>0)&(q.imag<=0)
    ids=np.flatnonzero(up|down);total=0;fallback=0
    for j in ids:
        aa=float(p[j].real)*float(q[j].imag)
        bb=float(q[j].real)*float(p[j].imag)
        cross=aa-bb
        err=1e-14*(abs(aa)+abs(bb))+1e-290
        if abs(cross)>err:sign=1 if cross>0 else -1
        else:
            from fractions import Fraction as F
            exact=F(float(p[j].real))*F(float(q[j].imag))-F(float(q[j].real))*F(float(p[j].imag))
            if exact==0:raise AssertionError('polygon passes through horizontal ray degeneracy')
            sign=1 if exact>0 else -1;fallback+=1
        if up[j] and sign>0:total+=1
        if down[j] and sign<0:total-=1
    return total,int(len(ids)),fallback

def curve_check(v,start,stop,error,step_upper,l1,moment_u=6):
    # Degree13 interpolation on nodes k-6,...,k+7. Its difference
    # from the straight chord is <=.288 max |Delta^2 v|, with the
    # exact Bernstein constant 768170636117/2671391923200 < .288.
    second=norm(v[:-2]-2*v[1:-1]+v[2:])
    second_round=1e-13*(norm(v[:-2])+2*norm(v[1:-1])+norm(v[2:]))
    local=np.zeros(stop-start)
    for j in range(-6,6):
        local=np.maximum(local,second[start+j:stop+j]+second_round[start+j:stop+j])
    left=v[start:stop];right=v[start+1:stop+1]
    lower=np.minimum(norm(left),norm(right))*(1-1e-13)
    chord=norm(right-left)*(1+1e-13)
    interpolation=2*l1*(moment_u*step_upper)**14*(math.factorial(7)**2/4)/math.factorial(14)
    round_extra=1e-12*(norm(left)+norm(right)+local)
    allowance=.288*local*(1+1e-12)+3*error+interpolation+round_extra
    gap=lower-chord-allowance
    bad=np.flatnonzero(gap<=0)
    result=dict(segments=stop-start,bad_count=int(len(bad)),
        minimum_absolute_gap=float(gap.min()),
        minimum_relative_gap=float((gap/np.maximum(lower,1e-300)).min()),
        sample_error_upper=error,interpolation_remainder_upper=interpolation,
        max_local_second_difference=float(local.max()),
        bad_indices=(bad[:30]+start).tolist())
    if len(bad):return result,None
    return result,winding_piece(v[start:stop+1])

def main():
    t0=time.time()
    quad_path=ROOT.parent/'finite_bridge/Q15_FFT_QUADRATURE_RECEIPT.json'
    round_path=ROOT/'FFT_ERROR_AND_INTERPOLATION_REVIEW.json'
    quad_receipt=json.loads(quad_path.read_text())
    round_receipt=json.loads(round_path.read_text())
    assert quad_receipt['status']=='PASS'
    assert round_receipt['status']=='PASS_INDEPENDENT_FFT_ERROR_AND_INTERPOLATION_CHECKS'
    assert PROOF_SOURCE.is_file()
    CACHE_ROOT.mkdir(parents=True,exist_ok=True)
    bounds=np.fromfile(ROOT/'kernel_E.bin',dtype=np.float64).reshape(-1,4)
    assert len(bounds)==J
    assert np.all(bounds[:,0]<=bounds[:,1]) and np.all(bounds[:,2]<=bounds[:,3])
    k=(bounds[:,0]+bounds[:,1])*.5+1j*((bounds[:,2]+bounds[:,3])*.5)
    rad=np.maximum(abs(k.real-bounds[:,0]),abs(k.real-bounds[:,1]))+np.maximum(abs(k.imag-bounds[:,2]),abs(k.imag-bounds[:,3]))
    mag=np.maximum(abs(bounds[:,0]),abs(bounds[:,1]))+np.maximum(abs(bounds[:,2]),abs(bounds[:,3]))
    # Evenness and reality imply K(i phi) is real. Its interval must contain0.
    assert bounds[0,2]<=0<=bounds[0,3]
    k[0]=k[0].real
    rad[0]=max(abs(k[0].real-bounds[0,0]),abs(k[0].real-bounds[0,1]))+max(abs(bounds[0,2]),abs(bounds[0,3]))
    w=unit_roots();np.save(CACHE_ROOT/'twiddles_E.npy',w)
    krange=np.arange(KR+10,dtype=np.uint32);rev=bit_reverse24(krange)
    receipt={'status':'IN_PROGRESS','normalisation':'g(z)=exp(phi*z)H_t(z)',
      'time':'219/800','phi':'pi/4-1/5000','h':'1/65536','U':'6',
      'DFT_length':N,'left_index':KL,'right_index':KR,
      'left_x':'1629*pi/128','right_x':'4000000*pi/128',
      'kernel_arithmetic':'MPFR128 directed rectangular intervals',
      'twiddle_absolute_error':TWIDDLE_ERROR,'fft_round_factor':FFT_ROUND_FACTOR,
      'analytic_quadrature_error_used':None,'curves':{}}
    # The analytic lemma proves <1/1000. Retain the deliberately generous
    # allowance10 used by the audited contour calculation.
    quad=float(sys.argv[1]) if len(sys.argv)>1 else 10.0
    assert math.isfinite(quad) and quad>=.001,'allowance must cover the proved 1/1000'
    receipt['analytic_quadrature_error_used']=quad
    total_winding=0
    values={}
    for y in [.25,1.25]:
        ep=positive_exp_grid(y);em=positive_exp_grid(-y)
        coeffp=k*em/(2*DEN);coeffm=np.conj(k)*ep/(2*DEN)
        a=np.zeros(N,dtype=np.complex128)
        a[:J]=coeffp;a[0]=k[0]/(2*DEN)
        a[-np.arange(1,J)]=coeffm[1:]
        l1=float(np.sum(mag*(ep+em))/(2*DEN))*(1+1e-8)
        ein=float(np.sum(rad*(ep+em))/(2*DEN))*(1+1e-8)+(EXP_ERROR+2**-49)*l1
        e=ein*(1+1e-8)+FFT_ROUND_FACTOR*l1+quad
        transform(a,w);v=a[rev];del a
        np.save(CACHE_ROOT/f'line_{y}.npy',v);values[y]=v
        chk,wind=curve_check(v,KL,KR,e,1/40,l1)
        receipt['curves'][f'y={y}']={**chk,'L1_bound':l1,'input_error_bound':ein,'winding_contribution':wind}
        print(json.dumps({f'y={y}':receipt['curves'][f'y={y}'],'elapsed':time.time()-t0}),flush=True)
        if wind:total_winding+=(1 if y==.25 else -1)*wind[0]
    # Direct pairwise-summed evaluations on vertical sides at y=j/32.
    js=np.arange(J,dtype=np.uint64)
    for side,ki in [('left',KL),('right',KR)]:
        wi=(js*ki)&(N-1);phase=w[(wi&(N//2-1)).astype(np.int64)].copy();phase[wi>=N//2]*=-1
        vals=[];errs=[];maxl1=0
        for jy in range(49):
            y=jy/32;ep=positive_exp_grid(y);em=positive_exp_grid(-y)
            arr=(k*em*phase+np.conj(k)*ep*np.conj(phase))/(2*DEN)
            arr[0]*=.5
            val=pair_sum(arr)
            l1=float(np.sum(mag*(ep+em))/(2*DEN))*(1+1e-8);maxl1=max(maxl1,l1)
            ein=float(np.sum(rad*(ep+em))/(2*DEN))*(1+1e-8)
            err=ein+2**-40*l1+quad
            vals.append(val);errs.append(err)
        v=np.asarray(vals);e=max(errs)
        # At the corners use the horizontal FFT values. Their differences
        # from each side's true finite sum are included by increasing e.
        mismatch=max(norm(v[8]-values[.25][ki]),norm(v[40]-values[1.25][ki]))*(1+1e-12)
        e+=mismatch
        v[8]=values[.25][ki];v[40]=values[1.25][ki]
        chk,wind=curve_check(v,8,40,e,1/32,maxl1)
        receipt['curves'][side]={**chk,'L1_bound':maxl1,'corner_replacement_allowance':float(mismatch),'winding_contribution':wind}
        np.save(CACHE_ROOT/f'side_{side}.npy',v)
        print(json.dumps({side:receipt['curves'][side],'elapsed':time.time()-t0}),flush=True)
        if wind:total_winding+=(1 if side=='right' else -1)*wind[0]
    receipt['total_winding']=total_winding
    passed=all(v['bad_count']==0 for v in receipt['curves'].values()) and total_winding==0
    receipt['status']='PASS_FINITE_BRIDGE' if passed else 'FAIL'
    receipt['analytic_quadrature_proved_bound']='1/1000'
    receipt['kernel_sha256']=hashlib.sha256((ROOT/'kernel_E.bin').read_bytes()).hexdigest()
    receipt['dependency_paths_relative_to']='publication_root'
    receipt['analytic_proof_source']='sections/computational_appendix.tex, Appendices F and G'
    receipt['dependencies_sha256']={str(p.relative_to(PUBLIC_ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [
        quad_path,round_path,ROOT/'theta_kernel.cpp',Path(__file__),PROOF_SOURCE]}
    receipt['runtime']={'python':platform.python_version(),'numpy':np.__version__,'platform':platform.platform()}
    receipt['elapsed_seconds']=time.time()-t0
    (ROOT/'FFT_BRIDGE_RECEIPT.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=='__main__':main()
