// Directed MPFR interval theta kernels. Standalone local verifier prototype.
// MPFR declarations below expose only the public ABI used here; no MPFR code
// is copied or distributed. Link against the installed libmpfr and libgmp.
#include <gmp.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <algorithm>
#include <array>
#include <stdexcept>
#include <chrono>
extern "C" {
typedef long mpfr_prec_t; typedef long mpfr_exp_t;
typedef struct {mpfr_prec_t _mpfr_prec; int _mpfr_sign; mpfr_exp_t _mpfr_exp; mp_limb_t *_mpfr_d;} __mpfr_struct;
typedef __mpfr_struct mpfr_t[1];
typedef __mpfr_struct *mpfr_ptr; typedef const __mpfr_struct *mpfr_srcptr;
typedef enum {MPFR_RNDN=0,MPFR_RNDZ=1,MPFR_RNDU=2,MPFR_RNDD=3,MPFR_RNDA=4} mpfr_rnd_t;
void mpfr_init2(mpfr_ptr,mpfr_prec_t); void mpfr_clear(mpfr_ptr);
int mpfr_set(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t); int mpfr_set_si(mpfr_ptr,long,mpfr_rnd_t);
int mpfr_set_d(mpfr_ptr,double,mpfr_rnd_t); int mpfr_set_str(mpfr_ptr,const char*,int,mpfr_rnd_t);
int mpfr_add(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_sub(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_mul(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_div(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_neg(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_sqrt(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_exp(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_sin(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_cos(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_const_pi(mpfr_ptr,mpfr_rnd_t);
double mpfr_get_d(mpfr_srcptr,mpfr_rnd_t);
int mpfr_cmp(mpfr_srcptr,mpfr_srcptr); int mpfr_cmp_si(mpfr_srcptr,long);
const char* mpfr_get_version(void);
}
static constexpr int PREC=128;
struct R {
 mpfr_t a,b;
 R(long v=0){mpfr_init2(a,PREC);mpfr_init2(b,PREC);mpfr_set_si(a,v,MPFR_RNDN);mpfr_set_si(b,v,MPFR_RNDN);}
 R(const R&o):R(){mpfr_set(a,o.a,MPFR_RNDN);mpfr_set(b,o.b,MPFR_RNDN);}
 R&operator=(const R&o){if(this!=&o){mpfr_set(a,o.a,MPFR_RNDN);mpfr_set(b,o.b,MPFR_RNDN);}return *this;}
 ~R(){mpfr_clear(a);mpfr_clear(b);}
 static R decimal(const char*s){R o;mpfr_set_str(o.a,s,10,MPFR_RNDD);mpfr_set_str(o.b,s,10,MPFR_RNDU);return o;}
 static R dyadic(double v){R o;mpfr_set_d(o.a,v,MPFR_RNDN);mpfr_set_d(o.b,v,MPFR_RNDN);return o;}
 double lo()const{return mpfr_get_d(a,MPFR_RNDD);} double hi()const{return mpfr_get_d(b,MPFR_RNDU);}
 double mid()const{return (lo()+hi())*.5;}
};
R operator+(const R&x,const R&y){R z;mpfr_add(z.a,x.a,y.a,MPFR_RNDD);mpfr_add(z.b,x.b,y.b,MPFR_RNDU);return z;}
R operator-(const R&x,const R&y){R z;mpfr_sub(z.a,x.a,y.b,MPFR_RNDD);mpfr_sub(z.b,x.b,y.a,MPFR_RNDU);return z;}
R operator-(const R&x){R z;mpfr_neg(z.a,x.b,MPFR_RNDD);mpfr_neg(z.b,x.a,MPFR_RNDU);return z;}
R operator*(const R&x,const R&y){R z;mpfr_t tmp;mpfr_init2(tmp,PREC);mpfr_mul(z.a,x.a,y.a,MPFR_RNDD);mpfr_mul(z.b,x.a,y.a,MPFR_RNDU);for(auto p:{x.a,x.b})for(auto q:{y.a,y.b}){mpfr_mul(tmp,p,q,MPFR_RNDD);if(mpfr_cmp(tmp,z.a)<0)mpfr_set(z.a,tmp,MPFR_RNDN);mpfr_mul(tmp,p,q,MPFR_RNDU);if(mpfr_cmp(tmp,z.b)>0)mpfr_set(z.b,tmp,MPFR_RNDN);}mpfr_clear(tmp);return z;}
R inv(const R&x){if(mpfr_cmp_si(x.a,0)<=0&&mpfr_cmp_si(x.b,0)>=0)throw std::runtime_error("interval reciprocal includes zero");R one(1),z;mpfr_div(z.a,one.a,x.b,MPFR_RNDD);mpfr_div(z.b,one.a,x.a,MPFR_RNDU);return z;}
R operator/(const R&x,const R&y){return x*inv(y);}
R square(const R&x){R z;if(mpfr_cmp_si(x.a,0)>=0){mpfr_mul(z.a,x.a,x.a,MPFR_RNDD);mpfr_mul(z.b,x.b,x.b,MPFR_RNDU);}else if(mpfr_cmp_si(x.b,0)<=0){mpfr_mul(z.a,x.b,x.b,MPFR_RNDD);mpfr_mul(z.b,x.a,x.a,MPFR_RNDU);}else{mpfr_t tmp;mpfr_init2(tmp,PREC);mpfr_mul(z.b,x.a,x.a,MPFR_RNDU);mpfr_mul(tmp,x.b,x.b,MPFR_RNDU);if(mpfr_cmp(tmp,z.b)>0)mpfr_set(z.b,tmp,MPFR_RNDN);mpfr_clear(tmp);}return z;}
R sqrt(const R&x){if(mpfr_cmp_si(x.a,0)<0)throw std::runtime_error("negative sqrt interval");R z;mpfr_sqrt(z.a,x.a,MPFR_RNDD);mpfr_sqrt(z.b,x.b,MPFR_RNDU);return z;}
R exp(const R&x){R z;mpfr_exp(z.a,x.a,MPFR_RNDD);mpfr_exp(z.b,x.b,MPFR_RNDU);return z;}
R trig(const R&x,bool cs){R z;mpfr_t m,rad;mpfr_init2(m,PREC);mpfr_init2(rad,PREC);mpfr_add(m,x.a,x.b,MPFR_RNDN);R two(2);mpfr_div(m,m,two.a,MPFR_RNDN);mpfr_sub(rad,x.b,x.a,MPFR_RNDU); // full width covers any midpoint rounding
 if(cs){mpfr_cos(z.a,m,MPFR_RNDD);mpfr_cos(z.b,m,MPFR_RNDU);}else{mpfr_sin(z.a,m,MPFR_RNDD);mpfr_sin(z.b,m,MPFR_RNDU);}mpfr_sub(z.a,z.a,rad,MPFR_RNDD);mpfr_add(z.b,z.b,rad,MPFR_RNDU);mpfr_clear(m);mpfr_clear(rad);return z;}
R pi(){R z;mpfr_const_pi(z.a,MPFR_RNDD);mpfr_const_pi(z.b,MPFR_RNDU);return z;}
R inflate(const R&x,const R&e){R z;mpfr_sub(z.a,x.a,e.b,MPFR_RNDD);mpfr_add(z.b,x.b,e.b,MPFR_RNDU);return z;}
struct C {R r,i; C(const R&x=R(0),const R&y=R(0)):r(x),i(y){} C(long x):r(x),i(0){} };
C operator+(const C&x,const C&y){return C(x.r+y.r,x.i+y.i);} C operator-(const C&x,const C&y){return C(x.r-y.r,x.i-y.i);} C operator-(const C&x){return C(-x.r,-x.i);}
C operator*(const C&x,const C&y){return C(x.r*y.r-x.i*y.i,x.r*y.i+x.i*y.r);} C operator*(const C&x,const R&y){return C(x.r*y,x.i*y);} C operator*(const C&x,long y){return x*R(y);}
C inv(const C&x){R d=inv(square(x.r)+square(x.i));return C(x.r*d,-x.i*d);} C operator/(const C&x,const C&y){return x*inv(y);} C operator/(const C&x,long y){return x*inv(R(y));}
C exp(const C&x){R a=exp(x.r);return C(a*trig(x.i,true),a*trig(x.i,false));}
C sqrt_right(const C&x){if(x.r.lo()<=0)throw std::runtime_error("sqrt requires positive real part");R norm=sqrt(square(x.r)+square(x.i));R a=sqrt((norm+x.r)/R(2));return C(a,x.i/(R(2)*a));}
C inflate(const C&x,const R&e){return C(inflate(x.r,e),inflate(x.i,e));}
struct J {std::array<C,3>a; J(const C&v=C()):a{v,C(),C()}{}};
J operator+(const J&x,const J&y){J z;for(int k=0;k<3;k++)z.a[k]=x.a[k]+y.a[k];return z;}
J operator-(const J&x,const J&y){J z;for(int k=0;k<3;k++)z.a[k]=x.a[k]-y.a[k];return z;}
J operator-(const J&x){J z;for(int k=0;k<3;k++)z.a[k]=-x.a[k];return z;}
J operator*(const J&x,const J&y){J z;for(int k=0;k<3;k++)for(int l=0;l<=k;l++)z.a[k]=z.a[k]+x.a[l]*y.a[k-l];return z;}
J operator*(const J&x,long n){J z;for(int k=0;k<3;k++)z.a[k]=x.a[k]*n;return z;}
J inv(const J&x){J z;z.a[0]=inv(x.a[0]);z.a[1]=-(x.a[1]*z.a[0]*z.a[0]);z.a[2]=-(x.a[1]*z.a[1]+x.a[2]*z.a[0])*z.a[0];return z;}
J sqrt_right(const J&x){J z;z.a[0]=sqrt_right(x.a[0]);z.a[1]=x.a[1]/(z.a[0]*2);z.a[2]=(x.a[2]-z.a[1]*z.a[1])/(z.a[0]*2);return z;}
J constant(const C&v){return J(v);}
using TV=std::array<J,3>; // theta_2, theta_3, theta_4
static R P=pi(), small=R::decimal("1e-120");
TV theta(const J&tau,int depth=0){
 if(depth>30)throw std::runtime_error("modular reduction depth");
 if(tau.a[0].i.lo()>=.85){
  TV ans;ans[1].a[0]=C(1);ans[2].a[0]=C(1);
  // Direct derivatives with respect to reduced tau, then compose its jet.
  std::array<std::array<C,3>,3> d;
  d[1][0]=C(1);d[2][0]=C(1);
  C q=exp(C(R(0),P)*tau.a[0]),q2=q*q;
  C qh=exp(C(R(0),P/R(4))*tau.a[0]);
  C power=q,step=q*q2;
  for(int k=1;k<=12;k++){
   C lam(R(0),P*R(k*k)),term=power*2;
   C d1=term*lam,d2=d1*lam/2;
   d[1][0]=d[1][0]+term;d[1][1]=d[1][1]+d1;d[1][2]=d[1][2]+d2;
   if(k&1){term=-term;d1=-d1;d2=-d2;}
   d[2][0]=d[2][0]+term;d[2][1]=d[2][1]+d1;d[2][2]=d[2][2]+d2;
   power=power*step;step=step*q2;
  }
  power=qh;step=q2;
  for(int k=0;k<=12;k++){
   C lam(R(0),P*R((2*k+1)*(2*k+1))/R(4)),term=power*2;
   d[0][0]=d[0][0]+term;d[0][1]=d[0][1]+term*lam;d[0][2]=d[0][2]+term*lam*lam/2;
   power=power*step;step=step*q2;
  }
  for(int j=0;j<3;j++){
   for(int k=0;k<3;k++)d[j][k]=inflate(d[j][k],small);
   ans[j].a[0]=d[j][0];ans[j].a[1]=d[j][1]*tau.a[1];
   ans[j].a[2]=d[j][1]*tau.a[2]+d[j][2]*tau.a[1]*tau.a[1];
  }return ans;
 }
 long n=std::lround(tau.a[0].r.mid());J q=tau;q.a[0]=q.a[0]-C(n);
 if(q.a[0].r.lo()<-.500001||q.a[0].r.hi()>.500001)throw std::runtime_error("wide modular argument");
 J negi=constant(C(R(0),R(-1)));
 J f=inv(sqrt_right(negi*q));TV b=theta(-inv(q),depth+1),v;
 v[0]=f*b[2];v[1]=f*b[1];v[2]=f*b[0];
 if(n&1)std::swap(v[1],v[2]);
 long nm=((n%8)+8)%8;C phase=exp(C(R(0),P*R(nm)/R(4)));v[0]=constant(phase)*v[0];
 return v;
}
C kernel(const R&u,const R&phi,const R&t){
 C w(u,phi),ew=exp(w),v=ew*ew;C tau=C(R(0),R(2)/sqrt(R(15)))*v;
 J tj(tau);tj.a[1]=tau*2;tj.a[2]=tau*2;
 TV aa=theta(tj),bb=theta(tj*15);
 J th=aa[1]*bb[1]+aa[0]*bb[0];
 return ew*(th.a[1]+th.a[2])*exp((w*w)*t);
}
int main(int argc,char**argv){
 try{
  if(argc<6){std::fprintf(stderr,"usage: theta_kernel eps denominator start stop output.bin\n");return 2;}
  R eps=R::decimal(argv[1]),phi=P/R(4)-eps,t=R(219)/R(800);
  long den=std::atol(argv[2]),start=std::atol(argv[3]),stop=std::atol(argv[4]);
  FILE*f=std::fopen(argv[5],"wb");if(!f)throw std::runtime_error("output open");
  auto now=std::chrono::steady_clock::now();double maxwidth=0,maxabs=0;
  for(long j=start;j<stop;j++){
   C z=kernel(R(j)/R(den),phi,t);double out[4]={z.r.lo(),z.r.hi(),z.i.lo(),z.i.hi()};
   for(int k=0;k<4;k++)if(!std::isfinite(out[k]))throw std::runtime_error("nonfinite endpoint");
   maxwidth=std::max(maxwidth,std::max(out[1]-out[0],out[3]-out[2]));
   maxabs=std::max(maxabs,std::max(std::abs(out[0])+std::abs(out[2]),std::abs(out[1])+std::abs(out[3])));
   std::fwrite(out,sizeof(double),4,f);
   if(j>start&&(j-start)%10000==0){double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-now).count();std::fprintf(stderr,"nodes=%ld seconds=%.2f maxwidth=%.4g maxabs=%.4g\n",j-start,sec,maxwidth,maxabs);}
  }
  std::fclose(f);double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-now).count();
  std::fprintf(stderr,"MPFR=%s bits=%d nodes=%ld seconds=%.3f maxwidth=%.8g maxabs=%.8g\n",mpfr_get_version(),PREC,stop-start,sec,maxwidth,maxabs);
 }catch(const std::exception&e){std::fprintf(stderr,"ERROR: %s\n",e.what());return 1;}return 0;
}
