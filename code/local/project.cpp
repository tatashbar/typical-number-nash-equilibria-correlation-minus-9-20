// Ellipsoid transfer to the affine endpoint. Uses the affine interval operations.
#define CROSSCHECK_ONLY
#include "certify.cpp"
#include <vector>
using namespace std;
struct Mat {
 int m,n;
 vector<vector<I>> a;
 explicit Mat(int i=0,int j=0):m(i),n(j),a(i,vector<I>(j)) {}
 auto& operator[](int i){return a.at(i);}
 const auto& operator[](int i)const{return a.at(i);}
};
Mat add(Mat x,const Mat&y,I z=1){
 assert(x.n==y.n&&x.m==y.m);
 for(int i=0;i<x.m;i++)for(int j=0;j<x.n;j++)x[i][j]=x[i][j]+z*y[i][j];
 return x;
}
Mat operator+(Mat x,const Mat&y){return add(x,y);}
Mat operator-(Mat x,const Mat&y){return add(x,y,-1);}
Mat operator*(I x,Mat y){
 for(auto&v:y.a)for(auto&w:v)w=x*w;
 return y;
}
Mat operator*(const Mat&x,const Mat&y){
 assert(x.n==y.m);Mat z(x.m,y.n);
 for(int i=0;i<x.m;i++)for(int k=0;k<x.n;k++)for(int j=0;j<y.n;j++)z[i][j]=z[i][j]+x[i][k]*y[k][j];
 return z;
}
Mat tr(const Mat&x){
 Mat z(x.n,x.m);
 for(int i=0;i<x.m;i++)for(int j=0;j<x.n;j++)z[j][i]=x[i][j];
 return z;
}
Mat vec(I x,I y){Mat z(2,1);z[0][0]=x;z[1][0]=y;return z;}
Mat unit(int n){Mat z(n,n);for(int i=0;i<n;i++)z[i][i]=1;return z;}
Mat two(I a,I b,I c,I d){Mat z(2,2);z.a={{a,b},{c,d}};return z;}
I det(Mat a){assert(a.m==2&&a.n==2);return a[0][0]*a[1][1]-a[0][1]*a[1][0];}
Mat invert(Mat a){return iv(det(a))*two(a[1][1],-a[0][1],-a[1][0],a[0][0]);}
Mat invroot(Mat a){
 I t=rt(det(a));return rt(a[0][0]+a[1][1]+2*t)*invert(a+t*unit(2));
}
I dot2(Mat x){return sq(x[0][0])+sq(x[1][0]);}
Mat gather(initializer_list<Mat> rows){
 Mat z(0,rows.begin()->n);for(auto&x:rows){
  assert(x.n==z.n);z.m+=x.m;
  z.a.insert(z.a.end(),x.a.begin(),x.a.end());
 }
 return z;
}
Mat to(int j,int n=1){Mat z(n,18);for(int i=0;i<n;i++)z[i][j+i]=1;return z;}
Mat load(int m,int n){
 Mat z(m,n);for(auto&row:z.a)for(auto&x:row){
   int val;assert(scanf("%d",&val)==1);x=I(double(val))/1000000;
 }return z;
}
I param(){
 double l,u;assert(scanf("%la%la",&l,&u)==2&&l<u);
 return I(l,u);
}
double verify(Mat z,const char* label){
 assert(z.m==z.n);
 // Symmetric matrix. Replace off-diagonal interval radii by diagonal charges.
 for(int i=0;i<z.n;i++){
   I d0=z[i][i];
   for(int j=0;j<z.n;j++)if(j!=i){
     auto v=i<j?z[i][j]:z[j][i];
     d0=d0-I((v-I(v.mid())).mag());
   }
   z[i][i]=d0.l;
 }
 for(int i=0;i<z.n;i++)for(int j=i+1;j<z.n;j++)z[i][j]=z[i][j].mid();
 double gap=1e12;
 for(int i=0;i<z.n;i++){
  if(z[i][i].l<=0){fprintf(stderr,"%s failed at %d [%g,%g]\n",label,i,z[i][i].l,z[i][i].h);abort();}
  gap=min(gap,z[i][i].l);
  I d0=iv(z[i][i]);for(int j=i+1;j<z.n;j++)for(int k=j;k<z.n;k++)z[j][k]=z[j][k]-z[i][j]*d0*z[i][k];
 }
 return gap;
}
int main(){
 I s=param(),t=param(),nu=param(),lam=param(),chi=param(),eta=param();
 Mat cen=load(6,1),E[2][2];for(auto&mode:E)for(auto&mat:mode){mat=load(6,6);verify(mat,"metric");}
 I q=sq(s),mu=lam*sq(t),th=r*chi,p=lam*(1+q-sq(t))-th*(chi+2*eta);
 I em=((1+r)*chi+(1+r)*(chi*q+eta))/nu,j=eta/s,k=rt(mu-sq(j)),tau=rt(1-sq(r));
 Mat a=vec(s,0),w0=vec(j,k),D=w0+th*a,P=two(iv(s),0,-j/(k*s),iv(k));
 Mat ell=P*vec(em,0),B=P*gather({tr(chi*a+r*w0),tr(-lam*a+th*w0)}),Z=tau*P*gather({tr(w0),tr(chi*w0)});
 Mat W=invroot(ell*tr(ell)+B*tr(B)+Z*tr(Z));
 ell=W*ell;B=W*B;Z=W*Z;
 Mat H=r*B+tau*Z,N=B-(r/tau)*Z,Q=invert(unit(2)-ell*tr(ell));
 I c=-sq(tau)*C/A;
 Mat G=c*N;
 I P0=.342595,al0=.460391,be0=-.107585,k0=.468175,t0=.594088;
 Mat d1=(1-A*k0/sigma)*B+d*unit(2),d2=(be0+d*al0)*ell;
 Mat x0=invert(unit(2)-G+H*d1)*(al0*ell+H*d2),D0=d2-d1*x0;
 I u0=rt(1-dot2(x0));
 Mat center=gather({iv(u0)*x0-a,iv(u0)*D0-D,t0/u0*unit(1)-nu*unit(1),(P0-p)*unit(1)})-cen;
 Mat M(5,5);M.a={{21.714,-16.638,-6.633,-3.903,6.633},{-16.638,18.159,3.613,3.079,-3.270},{-6.633,3.613,5.475,2.612,-4.008},{-3.903,3.079,2.612,3.096,-2.612},{6.633,-3.270,-4.008,-2.612,4.008}};
 M=I(.70)*M;
 I budget=.004186158,km=.084,am=.052;
 for(int i:{1,3}){
  Mat z=M;z[i][i]=z[i][i]-budget/sq(i==1?am:km);
  verify(z,"raw widths");
 }
 Mat pp=to(0),al[2],be[2],kt[2],ti[2],er[2],di[2],rx[2],dx[2],ff[2],const1=I(50)*to(17);
 Mat base(18,18);
 for(int i=0;i<2;i++){
   int o=8*i+1;
   al[i]=to(o);be[i]=to(o+1);kt[i]=to(o+2);ti[i]=to(o+3);er[i]=to(o+4,2);di[i]=to(o+6,2);
   Mat U=gather({pp,to(o,4)});
   base=base+tr(U)*M*U+A/sq(tau)*tr(er[i])*er[i];
 }
 for(int i=0;i<2;i++)rx[i]=H*di[1-i]+ell*al[i]+N*er[i];
 for(int i=0;i<2;i++)dx[i]=invert(unit(2)-G*G)*(rx[i]+G*rx[1-i]);
 for(int i=0;i<2;i++)ff[i]=di[i]+d*dx[i]+(1-A*k0/sigma)*B*dx[1-i]-ell*(be[i]+d*al[i])-(A/sigma)*B*x0*kt[i];
 Mat energy[4];
 auto sign=[](int s,int i){return (s>>i)&1?1.:-1.;};
 I widths[]={.076,.063};
 for(int b=0;b<4;b++){
   energy[b]=base;
   for(int i=0;i<2;i++){
    I h=km*sign(b,i);
    Mat v=tr(ff[i])*Q*B*dx[1-i];
    energy[b]=energy[b]+(sigma/k0)*((1-h/k0)*tr(ff[i])*Q*ff[i]-(A*h/sigma)*(v+tr(v)));
   }
   for(int i=0;i<2;i++)for(int j=0;j<2;j++){
    Mat t(1,18);t[0]=dx[i][j];
    verify(energy[b]+tr(const1)*const1-(budget/sq(widths[j]))*tr(t)*t,"dx bound");
   }
 }
 I umin=.767,umax=.876;
 I length=rt(1-dot2(x0+vec(I(-.076,.076),I(-.063,.063))));
 assert(length.l>umin.h&&length.h<umax.l);
 printf("PASS raw and projected widths, residual lengths [%g,%g]\n",length.l,length.h);
 double mins[2]={1e9,1e9};
 for(int b=0;b<1024;b++){
  Mat xx[2],xx1[2],rr[2],qr[2];I ls[2],lh[2],aa[2];
  for(int i=0;i<2;i++){
   xx[i]=x0+vec(sign(b,2*i)*widths[0],sign(b,2*i+1)*widths[1]);
   aa[i]=al0+sign(b,4+i)*am;
   ls[i]=iv(sign(b,6+i)>0?umin:umax);
   I u=sign(b,8+i)>0?umin:umax;
   lh[i]=iv(u*u0*(u+u0));
   xx1[i]=lh[i]*tr(xx[i]+x0)*dx[i];
   qr[i]=t0*al[i]+aa[i]*ti[i]-(1-r)*(tr(D0)*dx[i]+tr(xx[i])*di[i])+c*tr(xx[i]+x0)*dx[i]+tr(xx[i])*er[1-i];
  }
  for(int i=0;i<2;i++){
   int j=1-i;
   rr[i]=gather({ls[i]*dx[i]+x0*xx1[i],ls[j]*di[i]+D0*xx1[j],ls[j]*ti[i]+t0*xx1[j]});
  }
  Mat tp=gather({I(.5)*(rr[0]+rr[1]),pp})+center*const1;
  Mat tm=gather({I(.5)*(rr[0]-rr[1]),(-r/(2*(1-r))*ls[0]*ls[1])*(qr[0]-qr[1])});
  for(int z=0;z<2;z++){
   Mat V=tr(tp)*E[z][0]*tp+tr(tm)*E[z][1]*tm;
   I radius=z?I(.196):I(.106),u=z?I(.08):I(.05);
   for(int i=0;i<4;i++){
    Mat test=sq(radius)*(((1-u)/budget)*energy[i]+u*tr(const1)*const1)-V;
    mins[z]=min(mins[z],verify(test,z?"E":"M"));
   }
  }
 }
 printf("PASS 4096 corners per metric M < .106, E < .196, pivots above %.7g %.7g\n",mins[0]-1e-11,mins[1]-1e-11);
}
