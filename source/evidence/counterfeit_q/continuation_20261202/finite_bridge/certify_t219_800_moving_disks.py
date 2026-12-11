#!/usr/bin/env python3
"""Uniform Q15 circle counts, marked-pair continuation and moving-disk exclusion.

This certificate is compact in space and time. It does NOT certify the global
remainder strip at t=1/4 and does NOT identify the global Newman constant.

The exact theta evaluator is imported from certify_q15_collision.py. No numpy
or archived numerical results enter any acceptance test. See the separate
Q15_MOVING_DISKS_PROOF.txt for analytic error and continuation arguments.
"""
from pathlib import Path
from fractions import Fraction
from decimal import Decimal
import hashlib, json, math, sys, time
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'verification'))
import certify_q15_collision as c

MP, IV = c.MP, c.IV
MP.dps = 60
IV.dps = 60
OUT = Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)
CHECKPOINT = OUT / 'Q15_T219_800_Moving_Disk_Checkpoint.json'
RECEIPT = OUT / 'Q15_T219_800_Moving_Disk_Certificate.json'
ASSIGNED_ERROR = '1e-29'
MAXDER = 36
SPATIAL_ORDER = 20
TIME_ORDER = 8
CENTER = Fraction(61,2)
START = Fraction(219,800)
S = Fraction(61,200)
TPLUS = Fraction('0.30527071302431')
CONFIGS = [
    {'name':'inner','radius':Fraction(1,2),'arcs':20,'end':S},
]

def lo(v): return c.endpoints(v)[0]
def hi(v): return c.endpoints(v)[1]
def rational(v): return IV.mpf(v.numerator)/v.denominator
def sign(v):
    if lo(v)>0:return 1
    if hi(v)<0:return -1
    return 0
def diagnostic(v):
    return MP.nstr(v,25)
def record_upper(v):
    return c.render(v,55)[1]
def qstr(q):
    return str(q.numerator) + '/' + str(q.denominator)

def analytic_bounds():
    # Bounds uniform for derivatives 0..36, |Re z|<=32, |Im z|<=1,
    # and real 0<=t<=1. The proofs use exact rational comparisons and
    # outward interval checks for the final exponential inequalities.
    boundary = 4000*IV.exp(8)*(4*5**36*IV.exp(40)+1)
    assert hi(boundary)<MP.mpf('1e55')
    disc = 4*IV.mpf('1e55')/(IV.exp(64*IV.pi)-1)
    theta = 5*4**36*IV.exp(20)*96*(IV.mpf(4)/3)*129**3*IV.exp(-IV.mpf(8)*129/5)
    tail = IV.mpf('1e-300')
    assert hi(disc+theta+tail)<MP.mpf(ASSIGNED_ERROR)
    moment21 = 4000*2**21*IV.exp(IV.mpf(83)/5)+1
    assert hi(moment21)<MP.mpf('2e17')
    e4_partial = sum((Fraction(4**j,math.factorial(j)) for j in range(12)),Fraction(0))
    assert e4_partial>Fraction(109,2)
    assert Fraction(8)+37*Fraction(7,10)+2*4+Fraction(63,10)*2==Fraction(109,2)
    # This checks the deliberately conservative geometric inclusion.
    assert hi(IV.sqrt(2)/2)<MP.mpf(3)/4
    return {
        'boundary_L1_upper':record_upper(boundary),
        'assigned_boundary_L1':'1e55',
        'trapezoidal_error':c.render(disc,55),
        'theta_truncation_error':c.render(theta,55),
        'omitted_grid_tail':'<1e-300',
        'total_quadrature_error':c.render(disc+theta+tail,55),
        'assigned_error_each_complex_component':ASSIGNED_ERROR,
        'moment21_from_elementary_bound':c.render(moment21,55),
        'assigned_moment18':'2e17',
        'assigned_moment_21_plus_2k':'4^k * 2e17 for 0<=k<=8',
        'exp4_positive_Taylor_lower':qstr(e4_partial),
        'moving_disk_radius_upper':c.render(IV.sqrt(2)/2,55),
    }

def config_identity():
    source = Path(__file__).read_bytes()
    evaluator = Path(c.__file__).read_bytes()
    return hashlib.sha256(source+evaluator).hexdigest()

def circle_point(radius, arcs, numerator):
    # Exact angle = 2*pi*numerator/arcs, with numerator rational.
    # The interval encloses this exact geometric point.
    theta = 2*IV.pi*rational(numerator)/arcs
    r = rational(radius)
    return rational(CENTER)+IV.mpc(r*IV.cos(theta),r*IV.sin(theta))

def time_slabs(end):
    n = math.ceil((end-START)*256)
    pts=[START+(end-START)*j/n for j in range(n+1)]
    return [(pts[j],pts[j+1]) for j in range(n)]

def main():
    begin=time.time()
    identity=config_identity()
    bounds=analytic_bounds()
    if CHECKPOINT.exists():
        saved=json.loads(CHECKPOINT.read_text())
        assert saved['verifier_identity']==identity, 'Checkpoint belongs to different code; remove it before a fresh run.'
    else:
        saved={'verifier_identity':identity,'cells':{},'windings':{}}
    table=c.build_table(IV)
    e=IV.mpf([-MP.mpf(ASSIGNED_ERROR),MP.mpf(ASSIGNED_ERROR)])
    err=IV.mpc(e,e)
    def derivs(z,t,n):
        assert hi(abs(z.real))<32 and hi(abs(z.imag))<1
        assert lo(t)>=0 and hi(t)<=1
        return [v+err for v in c.evaluate(IV,table,z,t,n)]
    def save():
        tmp=CHECKPOINT.with_suffix('.tmp')
        tmp.write_text(json.dumps(saved,indent=2)+'\n')
        tmp.replace(CHECKPOINT)

    completed=0
    count_total=sum(q['arcs']*len(time_slabs(q['end'])) for q in CONFIGS)
    summaries=[]
    for cfg in CONFIGS:
        name,R,N,end=cfg['name'],cfg['radius'],cfg['arcs'],cfg['end']
        slabs=time_slabs(end)
        # Farthest point of an arc from its midpoint is this exact chord length.
        r=2*rational(R)*IV.sin(IV.pi/(2*N))
        assert hi(r)<MP.mpf('.08')
        # A 1/3 mesh offset prevents the endpoint images from lying exactly on
        # the real ray by conjugation symmetry.
        centers=[circle_point(R,N,Fraction(j)+Fraction(1,3)+Fraction(1,2)) for j in range(N)]
        endpoints=[circle_point(R,N,Fraction(j)+Fraction(1,3)) for j in range(N)]
        for si,(ta,tb) in enumerate(slabs):
            tc=rational((ta+tb)/2)
            h=rational((tb-ta)/2)
            assert hi(h)<=MP.mpf(1)/512
            # Expand first in time at a fixed point of the arc; then expand each
            # coefficient in space at the exact arc midpoint.
            time_rem=IV.mpf('2e17')*h**9/math.factorial(9)
            spatial_rem=IV.mpf('2e17')*IV.exp(4*h)*r**21/math.factorial(21)
            rp=[IV.mpf(1)]
            hp=[IV.mpf(1)]
            for j in range(1,SPATIAL_ORDER+1):rp.append(rp[-1]*r/j)
            for k in range(1,TIME_ORDER+1):hp.append(hp[-1]*h/k)
            for ai,z in enumerate(centers):
                key=f'{name}:{si}:{ai}'
                if key not in saved['cells']:
                    derivatives=derivs(z,tc,MAXDER)
                    # The heat identity gives dt^k dz^j H=(-1)^k H_(j+2k).
                    variation=time_rem+spatial_rem
                    for k in range(TIME_ORDER+1):
                        for j in range(SPATIAL_ORDER+1):
                            if j or k:
                                variation+=abs(derivatives[j+2*k])*rp[j]*hp[k]
                    magnitude=abs(derivatives[0])
                    assert hi(variation)<lo(magnitude), (
                        'image disk reaches zero',key,c.render(variation),c.render(magnitude))
                    saved['cells'][key]={
                        'arc':ai,'slab':si,'time_left':qstr(ta),'time_right':qstr(tb),
                        'variation_upper':record_upper(variation),
                        'center_modulus_lower':c.render(magnitude,55)[0],
                        'relative_radius_upper':record_upper(variation/magnitude),
                    }
                completed+=1
            save()
            print(f'{name}: certified time slab {si+1}/{len(slabs)}; cells {completed}/{count_total}',flush=True)
        if name not in saved['windings']:
            # For the first time slab, its accepted image disks contain every
            # arc at t=START and its endpoint images. Each arc is homotopic,
            # away from zero, to the straight chord of its endpoint images.
            vals=[derivs(z,rational(START),0)[0] for z in endpoints]
            winding=0
            crossings=[]
            for j,a in enumerate(vals):
                b=vals[(j+1)%N]
                sa,sb=sign(a.imag),sign(b.imag)
                assert sa and sb, ('uncertain endpoint imaginary sign',name,j,c.render(a.imag),c.render(b.imag))
                if sa==sb:continue
                cross=(a.real*b.imag-b.real*a.imag)/(b.imag-a.imag)
                sx=sign(cross)
                assert sx,('uncertain ray crossing',name,j,c.render(cross))
                if sx>0:
                    contribution=1 if sa<sb else -1
                    winding+=contribution
                    crossings.append({'arc':j,'orientation':contribution,'crossing_real':c.render(cross,55)})
            assert winding==2,(name,winding)
            saved['windings'][name]={'winding_number':winding,'reference_time':qstr(START),'positive_ray_crossings':crossings}
            save()
        cells=[v for k,v in saved['cells'].items() if k.startswith(name+':')]
        assert len(cells)==N*len(slabs)
        assert saved['windings'][name]['winding_number']==2
        summaries.append({
            'name':name,'positive_center':'61/2','negative_center':'-61/2',
            'radius':qstr(R),'time_interval':[qstr(START),qstr(end)],
            'arcs':N,'time_slabs':len(slabs),'accepted_cells':len(cells),
            'arc_radius':c.render(r,55),
            'maximum_image_disk_relative_radius_upper':str(max(Decimal(v['relative_radius_upper']) for v in cells)),
            'winding_reference':saved['windings'][name],
            'zeros_each_disk_counting_multiplicity':2,
            'negative_disk_reason':'H_t(-z)=H_t(z)',
        })
    collision=json.loads((ROOT/'output'/'Q15_Collision_Interval_Certificate.json').read_text())
    assert collision['status']=='PASS'
    time_box=collision['root_t_interval']
    assert Fraction(time_box[0])>S and Fraction(time_box[1])<TPLUS
    x_box=collision['root_x_interval']
    assert Fraction(x_box[0])>CENTER-Fraction(1,2)
    assert Fraction(x_box[1])<CENTER+Fraction(1,2)
    assert lo(IV.mpf(collision['Hxx_box']))>0
    assert len(saved['cells'])==count_total
    outer_path=ROOT/'output'/'Q15_Moving_Disk_Certificate.json'
    previous=json.loads(outer_path.read_text())
    assert previous['status']=='PASS'
    outer=next(v for v in previous['circles'] if v['name']=='outer')
    assert Fraction(outer['radius'])==Fraction(3,4)
    assert Fraction(outer['positive_center'])==CENTER
    assert outer['zeros_each_disk_counting_multiplicity']==2
    assert Fraction(outer['time_interval'][0])<=START and Fraction(outer['time_interval'][1])>=TPLUS
    receipt={
        'status':'PASS',
        'scope':'Compact uniform zero counts, marked quartet continuation and moving-disk exclusion; no global remainder strip or near-fold global Newman upper.',
        'verifier_identity':identity,
        'precision_decimal_digits':IV.dps,
        'function':'Q15 principal Epstein function; exact pole-cleared theta heat kernel',
        'wide_normalisation':'H_t=C_t((1+iz)/2), partial_t H=-partial_z^2 H',
        'spatial_Taylor_order':SPATIAL_ORDER,'time_Taylor_order':TIME_ORDER,
        'derivatives_evaluated_through':MAXDER,
        'analytic_bounds':bounds,'circles':summaries,
        'outer_dependency_sha256':hashlib.sha256(outer_path.read_bytes()).hexdigest(),
        'outer_count_inherited_from':str(outer_path),
        'accepted_space_time_cells':count_total,
        'collision_certificate_sha256':hashlib.sha256((ROOT/'output'/'Q15_Collision_Interval_Certificate.json').read_bytes()).hexdigest(),
        'collision_time_interval':time_box,
        'conclusions':[
            'Exactly two zeros, counting multiplicity, in each fixed outer disk for every t in [219/800,T_plus] using the previous outer-count certificate.',
            'The certified fold and forward Hermite splitting imply one simple nonreal conjugate pair in each outer disk for every t in [219/800,T_star).',
            'Exactly those pairs lie in the inner disks through time 61/200.',
            'Each moving disk centered at the real part of a marked pair, of radius its imaginary height, lies strictly inside the corresponding outer disk through 61/200.',
            'Every unmarked zero is excluded from both moving disks through 61/200.',
            'The genuinely global initial remainder strip |Im z|<=1/4 at t=219/800 remains an independent unproved obligation.'
        ],
        'elapsed_seconds':round(time.time()-begin,3)
    }
    RECEIPT.write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=='__main__':main()

