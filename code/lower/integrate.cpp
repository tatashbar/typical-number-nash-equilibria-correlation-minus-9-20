#include "common.h"
#include "diagonal.h"
using namespace cert;
constexpr int K0=64,KM=K0+1;
double vtab[321][2][18],rat[321],rootk[KM];
double powers[39][KM];
void initmom(){
 for(int j=0;j<=320;j++){
  I r[84],u=I(j)/16;
  if(j){
   int N=2400+400000/(j*j);
   I d(0.,1000.);
   for(int k=N;k>=1;--k){
    d=k/(u+d);
    if(k<=83)r[k]=d;
   }
  }else{
   r[1]=1/I(1.2533141373155002512);
   for(int k=2;k<=83;k++)r[k]=(k-1)/r[k-1];
  }
  assert(r[K0].a>0&&r[K0].b/r[K0].a<1+1e-9);
  rat[j]=r[K0].a;
  for(int l=0;l<2;l++){
   I c=1;
   for(int k=0;k<18;k++){
    if(k)c=c*r[K0-l+k]/k;
    if(!(c.a>0&&c.b/c.a<1+1e-9)){fprintf(stderr,"ratio error at j=%d k=%d %.8g\n",j,k,c.b/c.a-1);abort();}
    vtab[j][l][k]=c.a;
   }
  }
 }
 for(int k=1;k<=K0;k++)rootk[k]=sqrt(double(k));
 for(int i=0;i<39;i++){double v=1;for(int k=1;k<=K0;k++)powers[i][k]=v*=abs(slopes[i]);}
}
inline void moments(double x,double *v){
 v[0]=F.val(x);
 if(x>=0){
  v[1]=1+x*v[0];
  for(int i=2;i<=K0;i++)v[i]=(x*v[i-1]+rootk[i-1]*v[i-2])/rootk[i];
 }else{
  int j=int(ceil(-16*x));assert(j<=320);
  double h=x+j/16.,p=0,q=0;
  for(int i=17;i>=0;--i){p=p*h+vtab[j][0][i];q=q*h+vtab[j][1][i];}
  double r[K0+1];r[K0]=rat[j]*p/q;
  for(int k=K0-1;k>0;--k)r[k]=k/(r[k+1]-x);
  for(int k=1;k<=K0;k++)v[k]=v[k-1]*r[k]/rootk[k];
 }
}
struct Side{
 I J,F0,w;
 double extra;
 alignas(64) double M[2][KM];
 inline void fill(I x,I t,I wt,Diagonal* tbl,bool need){
  w=wt;
  double zl=(I(x.a)/rt(1-I(t.a))).a,zu=(I(x.b)/rt(1-I(t.b))).b;
  if(!(zl>=-17&&zu<=17)){fprintf(stderr,"outside range %.12g %.12g\n",zl,zu);abort();}
  J=sq(w)*I(tbl[0].eval(zl)*(1.-2e-11),tbl[1].eval(zu)*(1.+2e-11));
  F0=F(x)*w;
  if(need){
   moments(x.a,M[0]);moments(x.b,M[1]);
   double u=max(x.b,0.)/sqrt(65.);
   extra=hi(.5*u+sqrt(1.+.25*u*u));
  }
 }
};
struct Task{int i,j;std::vector<int> slopes;};
std::vector<Task> tasks;
Diagonal diag[118][2][2];
bool need[118][2]={};
std::vector<int> list(std::string arg){
 std::vector<int> v;std::istringstream line(arg);int i;
 while(line>>i){assert(i>=0&&i<39);if(i!=20)v.push_back(i);if(line.peek()==',')line.ignore();}
 return v;
}
void read_tasks(){
 std::ifstream inp("grid/sparse24.tsv");assert(inp);std::string line;
 getline(inp,line);
 while(getline(inp,line)){
  std::istringstream s(line); int i,j,n,g;double score;std::string a,b;
  assert(s>>i>>j>>n>>score>>g>>a>>b);auto A=list(a),B=list(b);
  assert(0<=j&&j<=i&&i<118);
  if(i==j){A.insert(A.end(),B.begin(),B.end());sort(A.begin(),A.end());A.erase(unique(A.begin(),A.end()),A.end());}
  tasks.push_back({i,j,A}); if(i!=j)tasks.push_back({j,i,B});
 }
 for(auto &p:tasks)if(p.slopes.size()){need[p.i][0]=1;need[p.j][1]=1;}
 std::sort(tasks.begin(),tasks.end(),[](const Task&a,const Task&b){return a.i==b.i?a.j<b.j:a.i<b.i;});
}
struct Row {double v[40]={};};
inline double mixed(Side&r,Side&s,I N,int idx){
 const int sign=idx>20;
 double *u=r.M[sign],*v=s.M[sign],*p=powers[idx];
 double a=0,b=0; 
 for(int k=1;k<K0;k+=2){
  a+=u[k]*v[k]*p[k];
  b+=u[k+1]*v[k+1]*p[k+1];
 }
 if(!sign){
  double z=(b-a)+3e-6*(b+a);
  return min(0.,z)*r.w.a*s.w.a/N.b*(1-1e-12);
 }
 double t=hi(slopes[idx]*r.extra*s.extra);
 if(t>.999){
  I x=I(u[1])/u[0]+.0001,y=I(v[1])/v[0]+.0001;
  return (3*ex((2*sq(x)+2*sq(y)+10*x*y)/21)).b;
 }
 double tail=u[K0]*v[K0]*p[K0]*t/(1-t);
 return (a+b+tail)*(1+3e-6)*r.w.b*s.w.b/N.a;
}
void point(std::vector<Row>&out,I z,I y,I weight){
 I B=G.nu-G.s*z,A=(G.r*z+G.m2*y-G.k*B)/G.l;
 I c=G.P/G.l,Z=c*F(A)+F(B),m=c*(1+A*F(A))/(Z*G.l),v=(1+B*F(B))/Z;
 if((sq(z)+sq(y)).a>64){
  double U=0,V=0;
  for(auto& n:nodes){U=max(U,((G.l*A-n.aa*m)/n.R).b);V=max(V,((B-n.bb*v)/n.S).b);}
  I e=(2*sq(U)+2*sq(V)+10*I(U)*V)/21;
  double er=(weight*3*ex(e)).b;
  out.back().v[20]=hi(out.back().v[20]+er);
  out.back().v[19]=hi(out.back().v[19]+(weight*10000).b);
  return;
 }
 I minuslog=-2*lg(Z);
 Side R[118],S[118];I rc[118],sc[118];
 for(int i=0;i<118;i++){
  auto&n=nodes[i];
  I a=G.l*A-n.aa*m,b=B-n.bb*v;
  R[i].fill(a/n.R,n.tx,n.P,diag[i][0],need[i][0]);
  S[i].fill(b/n.S,n.ty,n.D,diag[i][1],need[i][1]);
  rc[i]=n.aa*sq(m)+minuslog;
  sc[i]=n.bb*sq(v);
 }
 int idx=0;
 for(auto&p:tasks){
  auto&r=R[p.i];auto&s=S[p.j];
  I N=r.J+s.J+2*r.F0*s.F0;
  auto &o=out[idx++];
  double U=logarithm(N.b)+3e-12;
  I val=(I(U)+rc[p.i]+sc[p.j])*weight;
  o.v[39]=hi(o.v[39]+val.b);
  for(int k:p.slopes){
   double z=mixed(r,s,N,k);
   o.v[k]=hi(o.v[k]+hi(z*(z<0?weight.a:weight.b)));
  }
 }
}
int main(int argc,char**argv){
 prepare();initmom(); read_tasks();
 int A=24,B=12;assert(argc==2);
 fprintf(stderr,"Tasks %zu\n",tasks.size());
 double time=omp_get_wtime();
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<118;i++){
  auto&n=nodes[i];
  diag[i][0][0].init(n.tx.a);diag[i][0][1].init(n.tx.b);
  diag[i][1][0].init(n.ty.a);diag[i][1][1].init(n.ty.b);
 }
 fprintf(stderr,"Tables ready in %.2fs.\n",omp_get_wtime()-time);
 int bs=32;
 std::vector<std::vector<Row>> acc(bs,std::vector<Row>(tasks.size()+1));
 #pragma omp parallel for schedule(dynamic)
 for(int m=0;m<bs;m++){
  for(int i=m;i<20*A;i+=bs){
   I z=(I(i)+.5)/A-10;
   for(int j=0;j<20*B;j++){
    I y=(I(j)+.5)/B-10;
    I w=ex(-.5*(sq(z)+sq(y)))/(2*pi*A*B);
    point(acc[m],z,y,w);
   }
  }
  fprintf(stderr,"chunk %d finished at %.2fs.\n",m,omp_get_wtime()-time);
 }
 double td=0,tl=0;
 for(auto&v:acc){td=hi(td+v.back().v[20]);tl=hi(tl+v.back().v[19]);}
 fprintf(stderr,"Excess on exterior lattice L %.15g D %.15g\n",tl,td);
 assert(td<1e-8&&tl<1e-8);
 std::ofstream f(argv[1]);f<<std::setprecision(17)<<"i,j,L";for(int k=0;k<39;k++)f<<",D"<<k;f<<"\n";
 int ii=0;
 for(auto&p:tasks){
  auto bound=[&](int k){
   double x=0;for(int j=0;j<bs;j++)x=hi(x+acc[j][ii].v[k]);
   assert(std::isfinite(x));return hi(x+1e-9+(k==39?tl:td));
  };
  f<<p.i<<","<<p.j<<","<<bound(39);
  for(int k=0;k<39;k++){
   f<<",";
   if(k==20)f<<0;
   else if(std::find(p.slopes.begin(),p.slopes.end(),k)!=p.slopes.end())f<<bound(k);
  }
  f<<"\n";ii++;
 }
 assert(ii==13875&&f.good());
 fprintf(stderr,"PASS %d ordered directions. All %d points enclosed.\n",ii,400*A*B);
}
