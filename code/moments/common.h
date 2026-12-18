#pragma once
#include <cmath>
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <vector>
#include <fstream>
#include <string>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <array>
#include <omp.h>
namespace cert {
using std::max;using std::min;using std::abs;
inline double lo(double x){return x-0x1p-49*abs(x)-1.e-290;}
inline double hi(double x){return x+0x1p-49*abs(x)+1.e-290;}
struct I{
 double a,b;
 I(double x=0.):a(lo(x)),b(hi(x)){}
 I(double x,double y):a(lo(x)),b(hi(y)){}
 double mag()const{return max(abs(a),abs(b));}
};
inline I operator+(I x,I y){return I(x.a+y.a,x.b+y.b);}
inline I operator-(I x,I y){return I(x.a-y.b,x.b-y.a);}
inline I operator-(I x){return I(-x.b,-x.a);}
inline I operator*(I x,I y){
 double a=x.a*y.a,b=x.a*y.b,c=x.b*y.a,d=x.b*y.b;
 return I(min(min(a,b),min(c,d)),max(max(a,b),max(c,d)));
}
inline I sq(I x){double z=x.a*x.a,w=x.b*x.b;return I(x.a*x.b<=0?0:min(z,w),max(z,w));}
inline I inv(I x){assert(x.a>0);return I(1/x.b,1/x.a);}
inline I operator/(I x,I y){return x*inv(y);}
inline I rt(I x){assert(x.a>=0);return I(std::sqrt(x.a),std::sqrt(x.b));}
inline I hull(I x,I y){return I(min(x.a,y.a),max(x.b,y.b));}
inline I pos(I x){return I(max(0.,x.a),max(0.,x.b));}
inline I unit(double x){return I(-x,x);}
inline double exponential(double x){
 assert(abs(x)<=600);
 double y=x/1024,z=1;
 for(int i=17;i>=1;--i) z=1+y*z/i;
 for(int j=0;j<10;++j)z*=z;
 return z;
}
inline I ex(I x){return I(exponential(x.a)*(1-2e-11),exponential(x.b)*(1+2e-11));}
inline double logarithm(double x){
 assert(x>1.e-250&&x<1.e250);
 int e;
 double m=frexp(x,&e);
 if(m<.707){m*=2;--e;}
 double z=(m-1)/(m+1),v=z*z;
 double p=1./17;
 for(int j=15;j>=1;j-=2)p=1./j+p*v;
 return e*.69314718055994530942+2*z*p;
}
inline I lg(I x){return I(logarithm(x.a)-3.e-12,logarithm(x.b)+3.e-12);}
constexpr int NF=2048, K=14;
struct Mills{
 // F(x)=integral_0^infty exp(xu-u²/2) du. Positive Taylor coefficients.
 double poly[2*NF+1][K];
 void init(){
  for(int i=-NF;i<=NF;++i){
   double x=i/64.;
   I f=1.2533141373155002512;
   if(abs(x)>=1){
    I d(0.,50.);
    for(int j=512;j>=1;--j)d=j/(abs(x)+d);
    f=inv(abs(x)+d);
    if(x>0)f=2.5066282746310005024*ex(sq(x)/2)-f;
   }else{
    I a=f,b=1,z=x;
    f=f+b*z;
    for(int j=2;j<48;j++){z=z*x; I c=a/j;f=f+z*c;a=b;b=c;}
    f=f+unit(1.e-26);
   }
   assert(f.a>0&&f.b-f.a<1.e-10*f.a);
   I c[K];c[0]=f;c[1]=1+x*f;
   for(int j=2;j<K;j++) c[j]=(x*c[j-1]+c[j-2])/j;
   double u=1,err=0;
   for(int j=0;j<K;j++){poly[i+NF][j]=(c[j].a+c[j].b)*.5;err=hi(err+hi((c[j].b-c[j].a)*u));u=hi(u/64);}
   if(!(err<3e-10*f.a)){fprintf(stderr,"F %.12g err %.12g\n",x,err/f.a);abort();}
  }
 }
 inline double val(double x)const{
  assert(abs(x)<31.99);
  int i=int(floor(64*x));
  double z=x-i/64.;
  const double *p=poly[i+NF]; double f=p[K-1];
  for(int j=K-2;j>=0;--j)f=f*z+p[j];
  return f;
 }
 inline I operator()(I x)const{return I(val(x.a)*(1-6e-10),val(x.b)*(1+6e-10));}
};
inline Mills F;
const I pi=3.14159265358979323846;
struct Root{
 I s,t,nu,lam,chi,eta,k,l,l2,P,r,m2;
 void init(){
  FILE *f=fopen("anchor.txt","r");assert(f);char line[256];assert(fgets(line,256,f));
  for(auto p:{&s,&t,&nu,&lam,&chi,&eta}){
   double a,b;assert(fscanf(f," bbox %la %la",&a,&b)==2);*p=I(a-1e-15,b+1e-15);
  }
  fclose(f);
  k=.45*chi;l2=lam+sq(k);l=rt(l2);P=rt(lam*(1+sq(s)-sq(t))+k*(chi+2*eta));
  r=-.45*eta/s;m2=rt(lam*sq(t)-sq(r));
 }
};
inline Root G;
struct Node{I f,q,a,v,R,S,dx,dy,tx,ty,P,D,aa,bb;};
inline Node nodes[118];
constexpr double slopes[]={-.62,-.5,-.4,-.325,-.26,-.21,-.17,-.135,-.105,-.08,-.06,-.045,-.033,-.024,-.017,-.012,-.008,-.005,-.003,-.0015,0,.0015,.003,.005,.008,.012,.017,.024,.033,.045,.06,.08,.105,.135,.17,.21,.26,.325,.40};
void prepare(){
 G.init();F.init();
 std::vector<I> grid;I t=.02;
 while(t.b<.654){grid.push_back(-t);t=t*1.11;}
 grid.push_back(-.654);
 std::reverse(grid.begin(),grid.end());
 for(int i=-3;i<=3;i++)grid.push_back(I(i)/200);
 t=.02;
 while(t.b<2499.75){grid.push_back(t);assert(t.b<2||t.a>=2);t=t*(t.b<2?1.11:1.27);}
 grid.push_back(t);assert(grid.size()==118&&t.a>2499.75);
 for(int i=0;i<118;i++){
  Node&d=nodes[i];I f=d.f=grid[i],q=d.q=(1+rt(1+4*sq(f)))/2;
  d.a=f/q;d.v=f/(q+f);d.S=rt(q);d.R=rt(G.l2+.36*(q-1));
  d.dx=rt(G.l2+.36*(q-1-f)); d.dy=rt(q-f);
  d.tx=.36*f/sq(d.R);d.ty=d.a;
  d.P=G.P*rt(d.S)/d.R;d.D=1/rt(d.S);
  d.aa=.36*d.v;d.bb=d.v;
 }
}
}

