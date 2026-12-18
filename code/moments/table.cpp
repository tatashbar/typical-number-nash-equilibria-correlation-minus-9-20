// All enclosures include the stationary root.
#include "common.h"
#include <cfloat>
using namespace cert;
using std::array;
constexpr int Hx=74, Hy=32, R0=13;
constexpr int Nx=2*R0*Hx, Ny=2*R0*Hy;
constexpr int NFld=58, NMon=70, N6=6, K6=210, Vn=6;
static_assert(LDBL_MANT_DIG>=64 && DBL_MANT_DIG==53);
struct Jl{
  long double a,b;
  static long double err(long double x){return std::abs(x)*0x1p-60L+1e-250L;}
  Jl(long double x=0):a(x-err(x)),b(x+err(x)){}
  Jl(long double x,long double y):a(x-err(x)),b(y+err(y)){}
  I toI()const{return I((double)a,(double)b);}
};
Jl operator+(Jl x,Jl y){return Jl(x.a+y.a,x.b+y.b);}
Jl operator-(Jl x,Jl y){return Jl(x.a-y.b,x.b-y.a);}
Jl operator*(Jl x,Jl y){long double a=x.a*y.a,b=x.a*y.b,c=x.b*y.a,d=x.b*y.b; return Jl(min(min(a,b),min(c,d)),max(max(a,b),max(c,d)));}
Jl operator/(Jl x,Jl y){assert(y.a>0);return x*Jl(1/y.b,1/y.a);}
Jl expT(Jl x){
  x=x/256; assert(x.a>-.65L&&x.b<.65L);
  Jl z=1;
  for(int k=24;k>=1;k--)z=1+x*z/k;
  z=z+Jl(-1e-26L,1e-26L);
  for(int k=0;k<8;k++)z=z*z;
  return z;
}
Jl half0=1.2533141373155002512078826424055L;
constexpr int NG=2048,K0=16;
double M0[2*NG+1][K0];
void initMills(){
 for(int i=-NG;i<=NG;i++){
  long double x=i/128.L;
  Jl val=half0;
  if(std::abs(x)>=1){
   Jl d(0,1025);
   for(int k=1024;k>=1;k--) d=k/(std::abs(x)+d);
   val=1/(std::abs(x)+d);
   if(x>0)val=2*half0*expT(Jl(x)*x/2)-val;
  }else{
   Jl a=half0,b=1,y=x;
   val=val+b*y;
   for(int k=2;k<=48;k++){Jl c=a/k;a=b;b=c;y=y*x;val=val+c*y;}
   val=val+Jl(-1e-26L,1e-26L);
  }
  assert(val.a>0);
  Jl c[K0];c[0]=val;c[1]=1+x*val;
  for(int k=2;k<K0;k++)c[k]=(x*c[k-1]+c[k-2])/k;
  Jl sum=0;long double scale=1;
  for(int k=0;k<K0;k++){
   double m=max(0.,(double)((c[k].a+c[k].b)/2));
   M0[i+NG][k]=m;
   assert(m>=0);
   Jl dx=c[k]-m;
   sum=sum+Jl(0,max(std::abs(dx.a),std::abs(dx.b)))*scale;
   scale/=128;
  }
  assert(sum.b<1e-14L*val.a);
 }
}
double exact_mills(double z){
 int i=int(floor(z*128));
 assert(i>=-NG&&i<=NG);
 double dx=z-i/128.;
 const double *p=M0[i+NG];double f=p[K0-1];
 for(int k=K0-2;k>=0;k--)f=f*dx+p[k];
 return f;
}
I mills(I z){return I(exact_mills(z.a)*(1-4e-14),exact_mills(z.b)*(1+4e-14));}
I xs[Nx],ys[Ny],wx[Nx],wy[Ny];
void grid(int H,int N,I *x,I *w){
 for(int i=0;i<N;i++){
  Jl z=(Jl(i)+.5L)/H-R0;
  x[i]=z.toI();
  w[i]=(expT(Jl(-.5L)*z*z)/(2*half0*H)).toI();
 }
}
struct AD{
 I v;
 array<I,Vn> d;
 AD(I p=0):v(p){}
 AD(double p):v(p){}
 AD(I p,int l):v(p){d[l]=1;}
};
AD operator+(AD x,AD y){AD z=x.v+y.v;for(int k=0;k<Vn;k++)z.d[k]=x.d[k]+y.d[k];return z;}
AD operator-(AD x,AD y){AD z=x.v-y.v;for(int k=0;k<Vn;k++)z.d[k]=x.d[k]-y.d[k];return z;}
AD operator*(AD x,AD y){AD z=x.v*y.v;for(int k=0;k<Vn;k++)z.d[k]=x.d[k]*y.v+x.v*y.d[k];return z;}
AD operator/(AD x,AD y){AD z=x.v/y.v;for(int k=0;k<Vn;k++)z.d[k]=(x.d[k]-y.d[k]*z.v)/y.v;return z;}
AD rt(AD x){AD z=rt(x.v);for(int k=0;k<Vn;k++)z.d[k]=x.d[k]/(2*z.v);return z;}
AD mills(AD x){AD z=mills(x.v);I der=1+x.v*z.v;for(int k=0;k<Vn;k++)z.d[k]=x.d[k]*der;return z;}
template<typename T> struct Param{
 T s,t,nu,lam,chi,eta,k,l,P,r,m2;
 void init(const array<T,Vn>& g){
  s=g[0];t=g[1];nu=g[2];lam=g[3];chi=g[4];eta=g[5];
  k=.45*chi;l=rt(lam+k*k);P=rt(lam*(1+s*s-t*t)+k*(chi+2*eta));
  r=-.45*eta/s;m2=rt(lam*t*t-r*r);
 }
};
using Ix=array<I,Vn>;
using Ax=array<AD,Vn>;
Ax jac[Nx+1];Ix center[Nx+1];
template<typename T>
inline array<T,Vn> stat(const Param<T>& o,T B,T JB,T A){
 T JA=mills(A);
 T P=o.P/o.l*JA/(o.P/o.l*JA+JB);
 T a=P*(A+1/JA),b=(1-P)*(B+1/JB);
 T u=b-o.k/o.l*a,E=B-u;
 T R=a*b+o.k/o.l*(P+A*a-a*a);
 return {a*a,E*E,u,P,R,a*E};
}
template<int L,typename T> void reduce(array<T,L>* z,int n){
 for(int step=1;step<n;step*=2)
  for(int j=0;j+step<n;j+=2*step)
   for(int k=0;k<L;k++)z[j][k]=z[j][k]+z[j+step][k];
}
void certify(Ix& x){
 Ax a;Ix m;
 for(int k=0;k<Vn;k++){
  a[k]=AD(x[k],k);m[k]=(x[k].a+x[k].b)*.5;
 }
 Param<AD> o; o.init(a);
 Param<I> c; c.init(m);
 #pragma omp parallel for
 for(int i=0;i<Nx;i++){
  I X=xs[i];
  AD B=o.nu-o.s*X,JB=mills(B);
  I b=c.nu-c.s*X,jb=mills(b);
  Ax derivatives[Ny];Ix values[Ny];
  for(int j=0;j<Ny;j++){
   AD A=(o.r*X+o.m2*ys[j]-o.k*B)/o.l;
   I y=(c.r*X+c.m2*ys[j]-c.k*b)/c.l;
   Ax z=stat<AD>(o,B,JB,A);
   Ix u=stat<I>(c,b,jb,y);
   for(int l=0;l<Vn;l++){derivatives[j][l]=z[l]*wy[j];values[j][l]=u[l]*wy[j];}
  }
  reduce<Vn>(derivatives,Ny);reduce<Vn>(values,Ny);
  for(int l=0;l<Vn;l++){jac[i][l]=derivatives[0][l]*wx[i]; center[i][l]=values[0][l]*wx[i];}
 }
 reduce<Vn>(jac,Nx);reduce<Vn>(center,Nx);
 Ax tgt={o.l*o.l*o.s*o.s,o.lam*o.t*o.t,o.nu,o.P*o.P,o.l*o.chi,o.l*o.eta};
 Ix gt={c.l*c.l*c.s*c.s,c.lam*c.t*c.t,c.nu,c.P*c.P,c.l*c.chi,c.l*c.eta};
 I D[Vn][Vn],rhs[Vn];
 for(int k=0;k<Vn;k++){
  AD y=jac[0][k]-tgt[k];
  rhs[k]=gt[k]-center[0][k]+unit(2e-16);
  for(int j=0;j<Vn;j++)D[k][j]=y.d[j];
 }
 for(int k=0;k<Vn;k++){
  if(D[k][k].b<0){rhs[k]=-rhs[k];for(auto &z:D[k])z=-z;}
  assert(D[k][k].a>0);
  for(int l=0;l<Vn;l++)if(l!=k){
   I t=D[l][k]/D[k][k];
   for(int j=k+1;j<Vn;j++)D[l][j]=D[l][j]-t*D[k][j];
   rhs[l]=rhs[l]-t*rhs[k];D[l][k]=0;
  }
 }
 for(int j=0;j<Vn;j++){
  I y=m[j]+rhs[j]/D[j][j];
  x[j]=I(max(x[j].a,y.a),min(x[j].b,y.b));assert(x[j].a<x[j].b);
  fprintf(stderr,"root %d [%.17g, %.17g] width %.5g\n",j,x[j].a,x[j].b,x[j].b-x[j].a);
 }
}
using Row=array<I,NMon*NFld+N6*K6>;
Row rows[Nx];
array<I,NFld> fields(I P,I a,I b,I ra,I rb){
 I v=1-a*ra,w=1-b*rb,t=1-P,V=P*t;
 I dA=ra*(a*a-v),dB=rb*(b*b-w);
 array<I,NFld> f;
 int k=0;
 auto terms=[&](I x,int m){
  I aa=x;
  for(int i=0;i<=m;i++){
   I z=aa;
   for(int j=0;j<=m-i;j++){f[k++]=z;z=z*b;}
   aa=aa*a;
  }
 };
 f[k++]=P*v;f[k++]=t*w;
 terms(V,2);
 f[k++]=P*dA;f[k++]=t*dB;
 terms(V*v,1);terms(V*w,1);terms(V*(1-2*P),3);
 f[k++]=P;f[k++]=t;f[k++]=V;terms(1,4);
 f[k++]=v*v;f[k++]=w*w;terms(v,2);terms(w,2);
 assert(k==NFld);
 return f;
}
array<array<int,4>,NMon> indices;
array<array<int,6>,K6> idx6;
void moments(const Ix& x){
 Param<I> o;o.init(x);
 int n=0;
 for(int i=0;i<5;i++)
  for(int j=i;j<5;j++)
   for(int k=j;k<5;k++)
    for(int l=k;l<5;l++)indices[n++]={i,j,k,l};
 assert(n==NMon);
 n=0;
 for(auto ii:indices)for(int u=ii[3];u<5;u++)for(int v=u;v<5;v++)
   idx6[n++]={ii[0],ii[1],ii[2],ii[3],u,v};
 assert(n==K6);
 #pragma omp parallel for
 for(int i=0;i<Nx;i++){
  I X=xs[i],B=o.nu-o.s*X,JB=mills(B),rb=inv(JB),b=B+rb;
  Row& res=rows[i];
  for(int j=0;j<Ny;j++){
   I y=ys[j],A=(o.r*X+o.m2*y-o.k*B)/o.l,JA=mills(A);
   I ra=inv(JA),a=A+ra;
   I P=inv(1+o.l*ra*JB/o.P);
   I m=P*a/o.l,psi=B-(1-P)*b+o.k*m;
   I s[5]={1,X,y,m/o.s,psi*5};
   auto f=fields(P,a,b,ra,rb);
   I mon[NMon];
   for(int k=0;k<NMon;k++){
    auto &ii=indices[k];
    mon[k]=s[ii[0]]*s[ii[1]]*s[ii[2]]*s[ii[3]];
   }
   I mon6[K6];
   int at=0;
   for(int k=0;k<NMon;k++)
    for(int u=indices[k][3];u<5;u++)for(int v=u;v<5;v++)mon6[at++]=mon[k]*s[u]*s[v];
   assert(at==K6);
   I f6[N6]={1,b,b*b,a,a*b,a*a};
   for(int l=0;l<N6;l++){
    I z=wy[j]*f6[l];I *dest=res.data()+NMon*NFld+l*K6;
    #pragma omp simd
    for(int k=0;k<K6;k++)dest[k]=dest[k]+z*mon6[k];
   }
   for(int l=0;l<NFld;l++){
    I z=wy[j]*f[l];I *dest=res.data()+l*NMon;
    #pragma omp simd
    for(int k=0;k<NMon;k++)dest[k]=dest[k]+z*mon[k];
   }
  }
  for(I &v:res)v=v*wx[i];
 }
 reduce<NFld*NMon+N6*K6>(rows,Nx);
 double err=0;
 for(int j=0;j<NFld;j++)for(int k=0;k<NMon;k++){
  auto &ii=indices[k];
  I t=rows[0][j*NMon+k]+unit(1e-12);
  err=max(err,t.b-t.a);
  printf("%d %d %d %d %d %.17g %.17g\n",j,ii[0],ii[1],ii[2],ii[3],lo(t.a),hi(t.b));
 }
 fprintf(stderr,"Max width %.9g across %d moments\n",err,NMon*NFld);
 err=0;
 for(int j=0;j<N6;j++)for(int k=0;k<K6;k++){
  auto &ii=idx6[k];
  I t=rows[0][NFld*NMon+j*K6+k]+unit(1e-12);
  err=max(err,t.b-t.a);
  printf("%d %d %d %d %d %d %d %.17g %.17g\n",j,ii[0],ii[1],ii[2],ii[3],ii[4],ii[5],lo(t.a),hi(t.b));
 }
 fprintf(stderr,"Max width %.9g across %d sextic moments\n",err,K6*N6);
}
int main(){
 G.init();
 grid(Hx,Nx,xs,wx);grid(Hy,Ny,ys,wy);initMills();
 Ix x={G.s,G.t,G.nu,G.lam,G.chi,G.eta};
 certify(x);
 moments(x);
}

