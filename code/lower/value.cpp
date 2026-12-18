// The stationary value via direct integration and the vanishing first derivative.
#include "common.h"
using namespace cert;
// Directional value, first derivative, second derivative (no factorial).
struct Jet { I v,d,h; Jet(I x,I y=0,I z=0):v(x),d(y),h(z){} };
Jet operator+(Jet x,Jet y){return {x.v+y.v,x.d+y.d,x.h+y.h};}
Jet operator-(Jet x,Jet y){return {x.v-y.v,x.d-y.d,x.h-y.h};}
Jet operator*(Jet x,Jet y){
 return {x.v*y.v,x.d*y.v+x.v*y.d,x.h*y.v+2*x.d*y.d+x.v*y.h};
}
Jet recip(Jet x){ I a=inv(x.v); return {a,-x.d*sq(a),sq(a)*(2*sq(x.d)*a-x.h)}; }
Jet root(Jet x){ I a=rt(x.v),b=x.d/(2*a); return {a,b,(x.h-2*sq(b))/(2*a)}; }
Jet logj(Jet x){ return {lg(x.v),x.d/x.v,x.h/x.v-sq(x.d/x.v)}; }
void derivatives(){
  I d=unit(1);
  Jet s(G.s,d),t(G.t,d),v(G.nu,d),l(G.lam,d),ch(G.chi,d),et(G.eta,d);
  Jet k=I(.45)*ch, r=I(-.45)*et*recip(s), m=root(l*t*t-r*r);
  Jet invL=recip(root(l+k*k));
  Jet p=l*(I(1)+s*s-t*t)+k*(ch+I(2)*et);
  Jet C=I(.5)*logj(p)+logj(invL);
  for(Jet x:{I(-1)*k*v*invL,(r+k*s)*invL,m*invL,v,s,C}){
    printf("Coefficient and derivative bounds %.12g %.12g %.12g\n",x.v.mag(),x.d.mag(),x.h.mag());
    assert(x.v.mag()<1 && x.d.mag()<12 && x.h.mag()<300);
  }
}
I integrate(){
  I logIntegral=0;
  for(int i=0;i<480;i++){
    I z=(I(i)+.5)/24-10;
    I B=G.nu-G.s*z;
    I row=0;
    for(int j=0;j<240;j++){
      I y=(I(j)+.5)/12-10;
      I A=(G.r*z+G.m2*y-G.k*B)/G.l;
      I Z=G.P/G.l*F(A)+F(B);
      row=row+lg(Z)*(ex(-.5*(sq(y)+sq(z)))/(2*pi*24*12));
    }
    logIntegral=logIntegral+row;
  }
  printf("log Z midpoint integral [%.17g, %.17g]\n",logIntegral.a,logIntegral.b);
  return 2*(logIntegral+unit(2e-12)+unit(1e-15))-sq(G.nu)-sq(G.s)-lg(2*pi);
}
int main(){
  prepare(); derivatives();
  I p=sq(G.P),wide=integrate();
  printf("p [%.17g, %.17g]\nDirect full box S [%.17g, %.17g]\n",p.a,p.b,wide.a,wide.b);
  assert(p.a>.33469910 && p.b<.33469922);
  assert(wide.a>.19812663 && wide.b<.19812721);
  for(I* x:{&G.s,&G.t,&G.nu,&G.lam,&G.chi,&G.eta}){
    double c=(x->a+x->b)*.5;
    assert((*x-I(c)).mag()<2.01e-8 && I(c).a>x->a && I(c).b<x->b);
    *x=I(c);
  }
  G.k=.45*G.chi; G.l2=G.lam+sq(G.k); G.l=rt(G.l2);
  G.P=rt(G.lam*(1+sq(G.s)-sq(G.t))+G.k*(G.chi+2*G.eta));
  G.r=-.45*G.eta/G.s; G.m2=rt(G.lam*sq(G.t)-sq(G.r));
  I value=integrate()+unit(1.1e-10);
  printf("At stationary root S [%.17g, %.17g]\n",value.a,value.b);
  assert(value.a>.1981269210 && value.b<.1981269238);
  printf("PASS stationary formula, including contour and Gaussian tails.\n");
}
