// Directional fourth-moment certificate, interior square only.
// The complement is bounded analytically in the paper.
#ifdef NDEBUG
#error Assertion support required
#endif
#ifdef __FAST_MATH__
#error No fast math
#endif
#include "common.h"
using namespace cert;
I col[12][13],r=-.45,R=rt(1-sq(r)),w,H,a,b,zz;
I region(I x,I y){
 I c=G.s*x,h=G.r*x+G.m2*y,B=G.nu-c,A=(h-G.k*B)/G.l;
 I jx=F(A),js=F(B),weight=jx*G.P/G.l;
 I p=inv(1+js/weight),p0=inv(1+weight/js);
 auto mean=[](I x){return hull(I(x.a)+inv(F(I(x.a))),I(x.b)+inv(F(I(x.b))));};
 I m=p*mean(A)/G.l,dd=p0*mean(B),psi=B*p-p0/js+G.k*m;
 I e=m/G.s,f=(psi-w*e)/H;
 // coefficients of 1, the third normal and the fourth normal
 I z11[3]={x,0,0},z12[3]={r*b*y,-r*a,R};
 I z21[3]={r*x+R*a*y,R*b,0},z22[3]={b*y,-a,0};
 I out=0;
 for(int j=0;j<=1;j++){
  I q0=j?A:B,q=q0.b,t=F(q),ratio=t/(j?jx:js);
  I mean1=q+inv(t),u2=1+q*mean1,u3=2*mean1+q*u2,u4=3*u2+q*u3;
  I m2=u2-sq(mean1),m3=u3-3*mean1*u2+2*mean1*sq(mean1);
  I m4=u4-4*u3*mean1+6*sq(mean1)*u2-3*sq(sq(mean1));
  I d0=-m,d1=j?inv(G.l):I(0),y0=dd,y1=j?0:-1;
  d0=d0+d1*mean1;y0=y0+y1*mean1;I c0=0,c1=0,c2=0;
  for(int k=0;k<12;k++){
   I *z=col[k];int sg=k<6?1:-1;
   for(int l=0;l<3;l++){
    I D=(l==0?z[4]:I(0))-sg*(z[0]*z11[l]+z[1]*z12[l]);
    I g=-D+(l==0?e*z[8]+f*z[9]:I(0));
    I u=z[10]*z21[l]+z[11]*z22[l]+D*(zz-G.k);
    if(l==0)u=u+e*z[6]+f*z[7]+(sg<0?z[5]*B:I(0));
    I t0=u*d0+g*y0+(l==0?z[12]*(j-p):I(0)),t1=u*d1+g*y1;
    c0=c0+sq(t0);c1=c1+2*t0*t1;c2=c2+sq(t1);
   }
  }
  I up=sq(c0)+(2*c0*c2+sq(c1))*m2+2*c1*c2*m3+sq(c2)*m4;
  out=out+3*(j?p:p0)*ratio*up;
 }
 return ex(-(sq(x)+sq(y))/2)*out/(2*pi);
}
int main(int argc,char**argv){
 assert(argc>=3); int N=atoi(argv[2]);assert(N>0&&N<=128);
 std::ifstream file(argv[1]);long long x;
 for(auto& row:col)for(auto &t:row){assert(file>>x);t=I(double(x))/1e10;}
 assert(col[11][5].mag()<.57);
 G.init(); F.init(); w=G.eta/G.s; H=rt(G.lam*sq(G.t)-sq(w)); a=w*R/G.m2;b=H/G.m2;
 zz=unit(.57*.001);
 std::vector<I> sums(20*N);
 #pragma omp parallel for
 for(int i=-10*N;i<10*N;++i){
  I sum=0;
  for(int j=-10*N;j<10*N;++j)sum=sum+region(I(i,i+1)/N,I(j,j+1)/N);
  sums[i+10*N]=sum;
 }
 I total=0;for(auto t:sums) total=total+t;
 total=total/(N*N);
 if(N==64)assert(total.b<900);
 printf("N=%d fourth moment interior upper %.12g\n",N,total.b);
}
