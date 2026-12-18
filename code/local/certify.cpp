// Gaussian tree comparison.  Requires the rounding model in the paper.
// Compile with g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math.
// Do not define NDEBUG.  All five coordinates vary independently.
// The standard double inputs returned by choose() are arbitrary dual tests.
// Only the subsequent interval calculation contributes to the certificate.
#ifdef NDEBUG
#error "The certificate requires active assertions"
#endif
#ifdef __FAST_MATH__
#error "Do not compile this certificate under fast math"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using namespace std;
inline double lo(double x){return x-0x1p-48*abs(x)-1e-30;}
inline double hi(double x){return x+0x1p-48*abs(x)+1e-30;}
struct I {
 double l,h;
 I(double x=0):l(lo(x)),h(hi(x)){}
 I(double x,double y):l(lo(x)),h(hi(y)){}
 double mid()const{return .5*(l+h);}
 double mag()const{return max(abs(l),abs(h));}
 double err()const{return hi(.5*(h-l));}
};
inline I operator-(I x){return I(-x.h,-x.l);}
inline I operator+(I a,I b){return I(a.l+b.l,a.h+b.h);}
inline I operator-(I a,I b){return I(a.l-b.h,a.h-b.l);}
inline I operator*(I a,I b){
 double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
 return I(min(min(x,y),min(z,w)),max(max(x,y),max(z,w)));
}
inline I sq(I a){return I(a.l<=0&&a.h>=0?0:min(a.l*a.l,a.h*a.h),a.mag()*a.mag());}
inline I iv(I a){assert(a.l>0); return I(1/a.h,1/a.l);}
inline I operator/(I a,I b){return a*iv(b);}
inline I rt(I a){assert(a.l>0); return I(sqrt(a.l),sqrt(a.h));}
double lg0(double x){
 assert(.02<x&&x<8);
 int e; double m=frexp(x,&e); if(m<.707){m*=2;e--;}
 double y=(m-1)/(m+1),t=y*y,p=1./23;
 for(int j=21;j>0;j-=2)p=1./j+t*p;
 return 2*y*p+e*.6931471805599453;
}
I lg(I x){ return I(lg0(x.l)-1e-12,lg0(x.h)+1e-12); }
const double dn=.39894228040143268;
double Phi0(double x){
 assert(abs(x)<=2.7);
 double f=1./97,z=-.5*x*x;
 for(int i=47;i>=0;--i)f=1./(2*i+1)+z/(i+1)*f;
 return .5+dn*x*f;
}
double phi0(double x){
 assert(abs(x)<=2.7);
 double f=1,z=-.5*x*x;
 for(int i=48;i>=1;--i)f=1+z/i*f;
 return dn*f;
}
I Phi(I x){return I(Phi0(x.l)-2e-12,Phi0(x.h)+2e-12);}
I phi(I x){return I(phi0(x.mag())-2e-12,phi0(x.l*x.h<=0?0:min(abs(x.l),abs(x.h)))+2e-12);}
using Vec=array<I,5>;
struct Tilt {double h,T,s,q;};
inline double mills(double x){return phi0(x)/Phi0(x);}
Tilt choose(double t,double m,double v,double a){
 double s=(t-m)/sqrt(v),z=clamp(2.7*(s-1.42),-.9,1.7);
 for(int i=0;i<4;i++){
   double r=mills(z),a=z+r,b=1-r*a,sd=sqrt(b);
   z=clamp(z-(a/sd-s)/(sd-.5*a*r*(a*a-b)/(b*sd)),-.9,1.7);
 }
 double r=mills(z),T=clamp((1-r*(z+r))/v,.49,1.96);
 double dt=clamp(20.4*(a-.7878279),-.3,.3);
 return {clamp(T*m+sqrt(T)*r,-.89,.89),T,-.2142+dt,.83130452+.777345*dt};
}
const I A=1.4675,d=-.28561,sigma=1.22928,r=-.45,L=A*d,C=L/(1+r),w=(A-1)*(A/sigma-1);
const I const1=-lg(sigma)-1-A+sigma-C*L/sq(A)+(1-sq(r))*sq(C)/A;

I bound(Vec x,Tilt dual,Vec* dy){
 auto [p,a,t,m,v]=x;
 I z=rt(p),al=z*a, Q=sq(al),V=1-Q,Y=al*t;
 I S=1-p,f=p-Q,g=t-m;
 I R=f/V, K=S*(v+R*sq(g));
 I ell=S*g*al/V,W=d+ell;
 I T=dual.T,h=dual.h,root=rt(T),u=t*root-h/root;
 I s=dual.s,q=dual.q,y=s/rt(q);
 I act=lg(Phi(y))+(sq(y)+q-1-lg(q)-sq(t))/2-s*a;
 I neg=lg(Phi(u))-lg(root)+sq(h)/(2*T)-h*m+(T-1)*(v+sq(m))/2;
 I eta=(p*t+S*m-al*Y)/V;
 I G=Y*Y+V*sq(eta);
 I J=const1-lg(V)+A*V-2*r*C*Y+(1-A)*G+w*K+sigma*V*sq(W)/K;
 I H=-p*lg(p)-S*lg(S);
 I result=2*(H+p*act+S*neg)+J;
 if(dy){
  I fd=2*sigma*V*W/K, fk=w-sigma*V*sq(W)/sq(K);
  I fY=-2*r*C+2*(1-A)*Y;
  I fV=-iv(V)+A+sigma*sq(W)/K+(1-A)*sq(eta);
  I fe=2*(1-A)*V*eta;
  // eta=t-S*g/V, ell=al*S*g/V, K=S*(v+(p-Q)g^2/V)
  I fE=fd*al-fe, fs=fE*g/V+fk*K/S;
  I fg=fE*S/V+fk*S*2*R*g;
  fV=fV-fE*S*g/sq(V)+fk*S*sq(g)*S/sq(V);
  I fal=fY*t+fd*S*g/V-2*al*fV;
  (*dy)[0]=2*(lg(S/p)+act-neg)+fal*a/(2*z)-fs+fk*S*sq(g)/V;
  (*dy)[1]=-2*p*s+fal*z;
  (*dy)[2]=2*(-p*t+S*root*phi(u)/Phi(u))+fY*al+fe+fg;
  (*dy)[3]=2*S*(-h+(T-1)*m)-fg;
  (*dy)[4]=S*(T-1)+fk*S;
 }
 return result;
}
const double target=.20021299;
unsigned long long nodes=0,leaves=0;
double mx=-100;
int depth=0;
void rec(Vec x,int lev){
 ++nodes;
 Vec mid,D;
 for(int i=0;i<5;i++)mid[i]=x[i].mid();
 auto dual=choose(x[2].mid(),x[3].mid(),x[4].mid(),x[1].mid());
 I cen=bound(mid,dual,nullptr),test=bound(x,dual,&D);
 I y=cen;
 double worst=-1;int split=-1;
 for(int i=0;i<5;i++){
   auto t=D[i]*(x[i]-mid[i]); y=y+t;
   double err=D[i].err()*x[i].err();
   if(err>worst){worst=err;split=i;}
 }
 double ub=min(y.h,test.h);
 if(ub<target){
  ++leaves;
  mx=max(mx,ub);
  depth=max(depth,lev);
  return;
 }
 if(lev>=95 || nodes%5000000==0){
  for(auto v:x)fprintf(stderr,"[%.9g,%.9g] ",v.l,v.h);
  fprintf(stderr,"bound %.12g cen %.12g level %d nodes %llu\n",ub,cen.h,lev,nodes);assert(lev<95);
 }
 int i=split;
 I e=x[i];x[i].h=e.mid(); rec(x,lev+1);
 x[i].l=e.mid(); x[i].h=e.h;rec(x,lev+1);
}
void check_domain(){
 const int N=8192;
 double vl=1,vh=0,gmin=4,gmax=0,mmin=1,mmax=-1;
 for(int i=0;i<N;i++){
  I t=I(.348)+I(.468)*I(i,i+1)/N;
  I R=phi(t)/Phi(t),m=-R+I(-.127,.127);
  auto moment=[&](I b){
   I z=1+b;
   return -2/b*(I(.008)-lg(z)/2-b*sq(R)/(2*z)+lg(Phi(t*rt(z)+b*R/rt(z))/Phi(t)));
  };
  I v=moment(.45)-.016;
  // Division by negative b implemented separately.
  I rho=.22,z=1-rho;
  I bound=2/rho*(I(.008)-lg(z)/2+rho*sq(R)/(2*z)+lg(Phi(t*rt(z)-rho*R/rt(z))/Phi(t)));
  vl=min(vl,v.l);vh=max(vh,bound.h);gmin=min(gmin,(t-m).l);gmax=max(gmax,(t-m).h);
  mmin=min(mmin,m.l);mmax=max(mmax,m.h);
 }
 assert(mmin>-.72&&mmax<-.23&&gmin>.80&&gmax<1.32&&vl>.345&&vh<.70);
 printf("Inactive mean [%.8g,%.8g], tie minus mean [%.8g,%.8g], variance [%.8g,%.8g]\n",mmin,mmax,gmin,gmax,vl,vh);
 I P(.298,.403),a(.744,.827),V=1-P*sq(a);
 assert(V.l>.724&&V.h<.836);
 for(auto p:{I(.298),I(.403)})assert(((1-p)*(.345+p*(1-sq(I(.827)))/.836*sq(I(.80)))).l>.264);
 assert(((1-P)*(.70+P*(1-sq(a))/.724*sq(I(1.32)))).h<.796);
 I b=sigma/I(.264,.796)-A;
 assert(b.l>0&&b.h<3.3);
 I gap=1/sq(I(.836))-sq(3.3/(1+I(3.3)*.836))-2*C*L;
 assert(gap.l>.02);
 printf("Quadratic gap above .02, b [%.8g,%.8g]\n",b.l,b.h);
}
#ifndef CROSSCHECK_ONLY
int main(){
 check_domain();
 Vec x={I(.298,.403),I(.744,.827),I(.348,.816),I(-.72,-.23),I(.345,.70)};
 Vec y={.34260486,.78658114,.59407508,-.473261847,.747276742-.473261847*.473261847},D;
 auto c=bound(y,choose(y[2].mid(),y[3].mid(),y[4].mid(),y[1].mid()),&D);
 printf("at probe %.12g, grad",c.h);for(auto d:D)printf(" %.10g",d.mid()); puts("");fflush(stdout);
 rec(x,0);
 printf("PASS leaves %llu depth %d max upper %.12g\n",leaves,depth,mx);
}

#endif
