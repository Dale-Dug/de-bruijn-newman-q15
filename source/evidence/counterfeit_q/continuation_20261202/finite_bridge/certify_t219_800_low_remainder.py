#!/usr/bin/env python3
"""Finite remainder-strip certificate at the exact time t=219/800.

Counts the rectangle [-1/10,40] x [1/4,13/10], identifies its sole
zero with the already certified marked pair, and uses symmetry. No
claim is made for |Re z|>40. Existing verifier files are not modified.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal
import hashlib, json, math, time, sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'verification'))
import certify_q15_collision as c

MP,IV=c.MP,c.IV
MP.dps=60
IV.dps=60
OUT=Path(__file__).resolve().parent
CHECK=OUT/'Q15_T219_800_Low_Remainder_Checkpoint.json'
RECEIPT=OUT/'Q15_T219_800_Low_Remainder_Certificate.json'
EPS='1e-42'
ORDER=20
T=F(219,800)

def lo(v):return c.endpoints(v)[0]
def hi(v):return c.endpoints(v)[1]
def rat(v):return IV.mpf(v.numerator)/v.denominator
def qs(v):return f'{v.numerator}/{v.denominator}'
def zp(p):return IV.mpc(rat(p[0]),rat(p[1]))
def point(p):return [qs(x) for x in p]
def mid(a,b):return tuple((x+y)/2 for x,y in zip(a,b))
def cbox(v):return {'real':c.render(v.real),'imag':c.render(v.imag)}
def unbox(v):return IV.mpc(IV.mpf(v['real']),IV.mpf(v['imag']))
def sign(v):
    if lo(v)>0:return 1
    if hi(v)<0:return -1
    return 0

def main():
    started=time.time()
    identity=hashlib.sha256(Path(__file__).read_bytes()+Path(c.__file__).read_bytes()).hexdigest()
    if CHECK.exists():
        saved=json.loads(CHECK.read_text())
        assert saved['verifier_identity']==identity,'Stale checkpoint; archive before running changed code.'
    else:saved={'verifier_identity':identity,'accepted_segments':{},'direct_endpoint_values':{}}
    def save():
        tmp=CHECK.with_suffix('.tmp')
        tmp.write_text(json.dumps(saved,indent=2)+'\n');tmp.replace(CHECK)

    disc=4*IV.mpf('1e42')/(IV.exp(64*IV.pi)-1)
    theta=5*4**20*IV.exp(16+IV.mpf('5.2'))*96*(IV.mpf(4)/3)*129**3*IV.exp(-IV.mpf(8)*129/5)
    assert hi(disc+theta+IV.mpf('1e-300'))<MP.mpf(EPS)
    assert rat(F(49,25)-2*T)<rat(F(169,100))
    table=c.build_table(IV)
    error=IV.mpf([-MP.mpf(EPS),MP.mpf(EPS)])
    cerr=IV.mpc(error,error)
    def derivs(z,n):
        assert hi(abs(z.real))<MP.mpf('40.1')
        assert hi(abs(z.imag))<MP.mpf('1.301')
        return [v+cerr for v in c.evaluate(IV,table,z,rat(T),n)]

    def segment(a,b,depth=0):
        key=','.join(point(a))+';'+','.join(point(b))
        if key in saved['accepted_segments']:
            return [(a,b,key)]
        m=mid(a,b)
        r=(abs(b[0]-a[0])+abs(b[1]-a[1]))/2
        assert r<=F(1,8)
        rr=rat(r)
        h=derivs(zp(m),ORDER)
        rem=IV.mpf('2e17')*rr**21/math.factorial(21)
        variation=sum((abs(h[k])*rr**k/math.factorial(k) for k in range(1,21)),IV.mpf(0))+rem
        magnitude=abs(h[0])
        if hi(variation)>=lo(magnitude):
            assert depth<14,('subdivision exhausted',point(a),point(b))
            return segment(a,m,depth+1)+segment(m,b,depth+1)
        # Taylor-enclose the actual rational start vertex. The remainder
        # modulus is <=rem, so adding [-rem,rem] to each component is safe.
        dz=zp(a)-zp(m)
        value=h[0]
        factor=IV.mpc(1)
        for k in range(1,21):
            factor=factor*dz/k
            value+=h[k]*factor
        er=IV.mpf([-hi(rem),hi(rem)])
        value+=IV.mpc(er,er)
        saved['accepted_segments'][key]={
            'start':point(a),'end':point(b),'midpoint':point(m),
            'half_length':qs(r),'depth':depth,
            'variation_upper':c.render(variation)[1],
            'center_modulus_lower':c.render(magnitude)[0],
            'relative_radius_upper':c.render(variation/magnitude)[1],
            'Taylor_remainder_upper':c.render(rem)[1],
            'start_value':cbox(value),
        }
        if len(saved['accepted_segments'])%20==0:
            save();print('Accepted boundary segments:',len(saved['accepted_segments']),flush=True)
        return [(a,b,key)]

    corners=[(F(-1,10),F(1,4)),(F(40),F(1,4)),(F(40),F(13,10)),(F(-1,10),F(13,10))]
    ordered=[]
    for e in range(4):
        a,b=corners[e],corners[(e+1)%4]
        n=math.ceil(4*(abs(b[0]-a[0])+abs(b[1]-a[1])))
        vertices=[tuple(x+(y-x)*F(j,n) for x,y in zip(a,b)) for j in range(n+1)]
        for j in range(n):ordered.extend(segment(vertices[j],vertices[j+1]))
    save()
    assert all(ordered[j][1]==ordered[(j+1)%len(ordered)][0] for j in range(len(ordered)))
    vals=[unbox(saved['accepted_segments'][key]['start_value']) for a,b,key in ordered]
    def direct(j):
        p=ordered[j][0];key=','.join(point(p))
        if key not in saved['direct_endpoint_values']:
            saved['direct_endpoint_values'][key]=cbox(derivs(zp(p),0)[0])
        vals[j]=unbox(saved['direct_endpoint_values'][key])
    for j,v in enumerate(vals):
        if not sign(v.imag):direct(j)
    winding=0;crossings=[]
    for j,a in enumerate(vals):
        k=(j+1)%len(vals);b=vals[k]
        sa,sb=sign(a.imag),sign(b.imag)
        assert sa and sb,('uncertain endpoint ray sign',j)
        if sa==sb:continue
        cross=(a.real*b.imag-b.real*a.imag)/(b.imag-a.imag)
        if not sign(cross):
            direct(j);direct(k);a,b=vals[j],vals[k]
            sa,sb=sign(a.imag),sign(b.imag)
            assert sa and sb
            if sa==sb:continue
            cross=(a.real*b.imag-b.real*a.imag)/(b.imag-a.imag)
        sx=sign(cross)
        assert sx,('uncertain crossing',j)
        if sx>0:
            contribution=1 if sa<sb else -1
            winding+=contribution
            crossings.append({'segment':j,'orientation':contribution,'positive_ray_intersection':c.render(cross)})
    assert winding==1,winding
    save()

    # Exact decimal centre, not a floating-point claimed root.
    zx=F('30.491046699805923580640143159181397289158018537289896096811323089')
    zy=F('0.25329077278629736753901492492274070262358345340139347396362726588')
    radius=F(1,1000000)
    z=zp((zx,zy));rr=rat(radius)
    h=derivs(z,20)
    rem=IV.mpf('2e17')*rr**21/math.factorial(21)
    residual=abs(h[0])+sum((abs(h[k])*rr**k/math.factorial(k) for k in range(2,21)),IV.mpf(0))+rem
    linear=abs(h[1])*rr
    assert hi(residual)<lo(linear)
    assert zy-radius>F(1,4) and zy+radius<F(13,10)
    assert zx-radius>0 and zx+radius<40
    assert hi(abs(z-IV.mpf('30.5'))+rr)<MP.mpf('.5')
    moving=json.loads((ROOT/'output'/'Q15_Moving_Disk_Certificate.json').read_text())
    assert moving['status']=='PASS'
    for circle in moving['circles']:
        assert circle['zeros_each_disk_counting_multiplicity']==2
        assert F(circle['time_interval'][0])<=T<=F(circle['time_interval'][1])
    records=list(saved['accepted_segments'].values())
    receipt={
        'status':'PASS','verifier_identity':identity,
        'scope':'Finite initial remainder strip only; no statement about |Re z|>40.',
        'time_exact':'219/800','rectangle_exact':{'left':'-1/10','right':'40','bottom':'1/4','top':'13/10'},
        'boundary_segments':len(ordered),'maximum_subdivision_depth':max(r['depth'] for r in records),
        'max_image_disk_relative_radius_upper':str(max(Decimal(r['relative_radius_upper']) for r in records)),
        'winding_number':winding,'positive_ray_crossings':crossings,
        'quadrature_error_each_complex_component':EPS,
        'quadrature_errors':{'trapezoidal':c.render(disc),'theta_truncation':c.render(theta),'grid_tail':'<1e-300'},
        'Taylor_order':20,'Taylor_moment_bound_order21':'2e17',
        'marked_root_disk':{
            'center_real':str(zx.numerator)+'/'+str(zx.denominator),
            'center_imag':str(zy.numerator)+'/'+str(zy.denominator),
            'center_real_decimal':'30.491046699805923580640143159181397289158018537289896096811323089',
            'center_imag_decimal':'0.25329077278629736753901492492274070262358345340139347396362726588',
            'radius_exact':'1/1000000','Rouche_residual_upper':c.render(residual)[1],
            'Rouche_linear_lower':c.render(linear)[0],
            'distance_to_inner_center_plus_radius':c.render(abs(z-IV.mpf('30.5'))+rr),
            'zero_count_in_disk':1,
        },
        'moving_disk_certificate_sha256':hashlib.sha256((ROOT/'output'/'Q15_Moving_Disk_Certificate.json').read_bytes()).hexdigest(),
        'global_strip_input':'Initial |Im z|<7/5 and de Bruijn imply |Im z|^2<=49/25-219/400=113/80<169/100.',
        'conclusion':'At exact t=219/800 every unmarked zero with |Re z|<=40 satisfies |Im z|<1/4. The sole upper-rectangle zero is the marked upper zero, by its isolated disk inside the certified inner disk; conjugation and evenness cover all signs.',
        'remaining_global_obligation':'Exclude every unmarked zero with |Re z|>40 and |Im z|>1/4 at t=219/800.',
        'elapsed_seconds':round(time.time()-started,3),
    }
    RECEIPT.write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=='__main__':main()
