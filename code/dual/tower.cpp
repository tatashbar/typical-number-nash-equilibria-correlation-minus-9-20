// Interval certificate for the exponential Taylor remainder.
#ifdef NDEBUG
#error Assertions required
#endif
#ifdef __FAST_MATH__
#error Strict arithmetic required
#endif
#include "common.h"
using namespace cert;
I col[12][15],r=-.45,R=rt(1-sq(r)),w,H,a,b,zz,rho;
int K0;
struct Acc{
 I mat[12][12];
 void push(I *v, I t){
  for(int i=0;i<12;i++){
    I s=v[i]*t;
    for(int j=i;j<12;j++)mat[i][j]=mat[i][j]+s*v[j];
  }
 }
 void plus(Acc &other){for(int i=0;i<12;i++)for(int j=i;j<12;j++)mat[i][j]=mat[i][j]+other.mat[i][j];}
};
void region(I x,I y,Acc &g){
 I c=G.s*x,h=G.r*x+G.m2*y,B=G.nu-c,A=(h-G.k*B)/G.l;
 I jx=F(A),js=F(B),weight=jx*G.P/G.l;
 I p=inv(1+js/weight),p0=inv(1+weight/js);
 auto mean=[](I x){return hull(I(x.a)+inv(F(I(x.a))),I(x.b)+inv(F(I(x.b))));};
 I mu=mean(A),m=p*mu/G.l,dd=p0*mean(B),psi=B*p-p0/js+G.k*m;
 I vx=p*(1+A*mu)/G.l2-sq(m);
 I e=m/G.s,f=(psi-w*e)/H;
 I z11[3]={x,0,0},z12[3]={r*b*y,-r*a,R};
 I z21[3]={r*x+R*a*y,R*b,0},z22[3]={b*y,-a,0};
 I u[3][12],v[3][12];
 for(int k=0;k<12;k++){
  I *z=col[k];int sg=k<6?1:-1;
  for(int l=0;l<3;l++){
    I D=(l==0?z[4]:I(0))-sg*(z[0]*z11[l]+z[1]*z12[l]);
    v[l][k]=-D+(l==0?e*z[8]+f*z[9]:I(0));
    u[l][k]=z[10]*z21[l]+z[11]*z22[l]+D*(zz-G.k);
    if(l==0)u[l][k]=u[l][k]+e*z[6]+f*z[7]+z[14]*B;
  }
 }
 I den=ex(-(sq(x)+sq(y))/2)/(2*pi);
 for(int j=0;j<=1;j++){
  I q=j?A:B,pre=den*(j?p:p0)/(j?jx:js);
  {
    I iv(0.,1./32.),y0=dd*iv-(j?I(0):I(1)),d0=(j?inv(G.l):I(0))-m*iv;
    I am=0,av=0;
    for(int k=0;k<12;k++){
       I *z=col[k];
       am=am+sq((u[0][k]*d0+v[0][k]*y0+z[12]*(j-p)*iv)*iv+z[13]*(sq(d0)-vx*sq(iv)));
       av=av+sq(u[1][k]*d0+v[1][k]*y0)+sq(u[2][k]*d0+v[2][k]*y0);
    }
    I tau=q*iv+rho*rt(I(am.b))+sq(rho)*av/2;
    if(tau.b>.44){
      fprintf(stderr,"fail tau %.10g at %.8g %.8g label %d\n",tau.b,x.a,y.a,j);abort();
    }
    assert(pre.b<20);
  }
  for(int i=0;i<32*K0;i++){
   I t=I(i,i+1)/K0;
   I dens=pre*ex(I(max(-580.,((sq(q)-sq(t-q))/2).b)))/K0;
   I d=(j?t/G.l:I(0))-m,sy=dd-(j?I(0):t);
   I s[3][12],am=0,av=0;
   for(int k=0;k<12;k++){
    I *z=col[k];
    s[0][k]=u[0][k]*d+v[0][k]*sy+z[12]*(j-p)+z[13]*(sq(d)-vx);
    s[1][k]=u[1][k]*d+v[1][k]*sy;
    s[2][k]=u[2][k]*d+v[2][k]*sy;
    am=am+sq(s[0][k]);av=av+sq(s[1][k])+sq(s[2][k]);
   }
   I A1=rt(I(am.b)),B1=rt(I(av.b)); 
   I ybar=A1+rho*av.b,z=rho*B1;
   I cost=ybar*ex(rho*(A1+rho*av.b/2));
   double m0=(cost*(1+z)).b-9; if(m0>0)g.push(s[0],I(dens.b*hi(m0)));
   double m1=(cost*(3+z+sq(z))).b-9; if(m1>0){I cb=I(dens.b*hi(m1));g.push(s[1],cb);g.push(s[2],cb);}
  }
 }
}
int main(int argc,char**argv){
 assert(argc>=5); int N=atoi(argv[2]);K0=atoi(argv[3]);rho=atof(argv[4]);assert(N>0&&N<=128);
 std::ifstream file(argv[1]);long long x;
 for(auto& row:col)for(auto &t:row){assert(file>>x);t=I(double(x))/1e11;}
 G.init(); F.init(); w=G.eta/G.s; H=rt(G.lam*sq(G.t)-sq(w)); a=w*R/G.m2;b=H/G.m2;
 zz=unit((.63*rho).b);
 std::vector<Acc> sums(20*N);
 #pragma omp parallel for schedule(dynamic)
 for(int i=-10*N;i<10*N;++i){
  for(int j=-10*N;j<10*N;++j)region(I(i,i+1)/N,I(j,j+1)/N,sums[i+10*N]);
 }
 Acc total;for(auto &t:sums) total.plus(t);
 for(int i=0;i<12;i++)for(int j=i;j<12;j++){
   I t=total.mat[i][j]/(N*N);
   printf("%a %a\n",t.a,t.b);
 }
}
