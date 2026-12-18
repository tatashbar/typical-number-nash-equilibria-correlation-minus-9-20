#include "common.h"
using namespace cert;
I mean1(I x){
 auto m=[](double z){return z+inv(F(I(z)));};
 return I(max(0.,m(x.a).a),m(x.b).b);
}
struct Plane { I x,y; }; // real and imaginary divided by t, 0<=t<=1
struct Bound{I phase,mag,cphase,camp;double m,z=0;};
inline bool ray(Bound&v,I re,I im,I den,I scale,I w){
 I z=re/den,iz=im/den, x=re/scale,ix=im/scale;
 if(iz.mag()>.84||ix.mag()>1.1||x.mag()>23||z.mag()>20)return false;
 I theta=I(max(0.,2*z.a),max(0.,2*z.b)+1.78)*iz;
 double a=hi(iz.mag()*iz.mag());
 v.phase=theta+unit(hi(1.15*a));
 I r=den/scale;I jac=1/(r*rt(2-sq(r)));
 I z0=pos(z),zn=pos(-z), c0=ex(sq(z0));
 I J0=jac*I(.43,6.29)*c0;
 v.mag=sq(w)*J0*I(lo((1-a)*ex(-1.78*zn).a),1.);
 double b=hi(.5*ix.mag()*ix.mag());
 v.cphase=mean1(x)*ix+unit(hi(1.15*b));
 v.camp=w*F(x)*I(1-b,1);
 v.z=z0.b;v.m=pos(x).b;
 return true;
}
bool check(double x1,double x2,double y1,double y2,int dim,double d,double &bound){
 I x=I(x1,x2), y=I(y1,y2);
 I B=G.nu-G.s*x,A=(G.r*x+G.m2*y-G.k*B)/G.l;
 I b=dim?I(0):-G.s*d,a=dim?G.m2*d/G.l:(G.r+G.k*G.s)*d/G.l;
 I mu=mean1(A),mv=mean1(B);
 I ra=sq(a)*.5,rb=sq(b)*.5;
 if(ra.b>.15||rb.b>.15)return false;
 I th=mu*a-mv*b+unit(hi(1.05*(ra.b+rb.b)));
 double tm=th.mag(); if(tm>=2.23)return false;
 I ratio=F(B)*G.l/(G.P*F(A))*I(1-rb.b,1/(1-ra.b)),p=1/(1+ratio),q=1-p;
 I pq=I(.25)-sq(p-.5);
 I cs=I(0.,min(2.,(sq(tm)*(.5-sq(tm)/24+sq(sq(tm))/720)).b));
 I dn=1-2*pq*cs;
 if(dn.a<.12)return false;
 I pr=p+pq*(2*p-1)*cs/dn;
 I pi1=pq*th*I(max(0.,lo(1-tm*tm/6)),1)/dn;
 auto change=[](I u){I e=sq(u);return Plane{unit((2*e/(1-e/2)).b),u*(I(0,1)+I(-3.4,.65)*e)};};
 Plane am=change(a),bm=change(b);
 I m=(pr*(mu+am.x)-I(0,1)*pi1*am.y)/G.l;
 I mi=(pr*am.y+pi1*(mu+am.x))/G.l;
 I v=(1-pr)*(mv+bm.x)+I(0,1)*pi1*bm.y;
 I vi=(1-pr)*bm.y-pi1*(mv+bm.x);
 if(m.mag()+mi.mag()+v.mag()+vi.mag()>90)return false;
 Bound R[118],S[118];
 double mx=0,my=0,z1=0,z2=0;
 for(int i=0;i<118;i++){
  auto& n=nodes[i]; 
  if(!ray(R[i],G.l*A-n.aa*m,G.l*a-n.aa*mi,n.dx,n.R,n.P)||
     !ray(S[i],B-n.bb*v,b-n.bb*vi,n.dy,n.S,n.D))return false;
  z1=max(z1,R[i].z);z2=max(z2,S[i].z);mx=max(mx,R[i].m);my=max(my,S[i].m);
 }
 auto fits=[](I a,I b){return max(a.b,b.b)-min(a.a,b.a)<2.82;};
 for(auto &r:R)for(auto &s:S){
   double floor=.013*max(r.mag.a,s.mag.a);
   bool A=r.mag.b>=floor,B=s.mag.b>=floor,C=2.001*r.camp.b*s.camp.b>=floor;
   I c=r.cphase+s.cphase;
   if((A&&!fits(r.phase,r.phase))||(B&&!fits(s.phase,s.phase))||
      (C&&!fits(c,c))||(A&&B&&!fits(r.phase,s.phase))||
      (A&&C&&!fits(r.phase,c))||(B&&C&&!fits(s.phase,c)))return false;
 }
 bound=max(1.e4,(200*ex((2*sq(I(mx))+2*sq(I(my))+10*I(mx)*I(my))/21)).b);
 return true;
}
struct Box{double d,M;};
int main(int argc,char**argv){
 prepare();
 int N=argc>1?atoi(argv[1]):4;
 int low=argc>2?atoi(argv[2]):12;
 int end=argc>3?atoi(argv[3]):90;
 assert(N>0&&(N&(N-1))==0);
 const int cnt=20*N;
 for(int dir=0;dir<2;dir++){
  std::vector<Box> cells(cnt*cnt);
  std::vector<double> ds;
  for(double d=dir?.55:.32;d>.002;d*=.85)ds.push_back(d);
  #pragma omp parallel for schedule(dynamic)
  for(int i=0;i<cnt;i++)for(int j=0;j<cnt;j++){
   double x=double(i)/N-10,y=double(j)/N-10,h=1./N;
   double M=1e50,D=0,target=1e200;
   int fails=0;
   for(auto d:ds){
    double m;
    if(check(x,x+h,y,y+h,dir,d,m)){
     double obj=log(m)-2*3.14159*(dir?14:24)*d;
     if(obj<target){M=m;D=d;target=obj;}else if(++fails>=2)break;
    }
   }
   if(!D){fprintf(stderr,"failed cell %d %g %g\n",dir,x,y);abort();}
   cells[i*cnt+j]=Box{D,M};
  }
  std::ofstream out("strip"+std::to_string(dir)+".csv");
  out<<std::setprecision(17)<<"i,j,d,M\n";
  for(int i=0;i<cnt;i++)for(int j=0;j<cnt;j++){
   auto c=cells[i*cnt+j];out<<i<<","<<j<<","<<c.d<<","<<c.M<<"\n";
  }
  for(int H=low;H<=end;H++){
   double E=0,loc=0,med=0,mm=0,mind=1;int im=0,jm=0;
   for(int j=0;j<cnt;j++){
    I e=0;
    for(int i=0;i<cnt;i++){
     auto c=cells[dir?j*cnt+i:i*cnt+j]; 
     I x=I(double(i)/N-10,double(i+1)/N-10);
     I w=.48*ex(-.5*sq(x));
     auto ker=[&](double d){return 1/(ex(2*pi*H*d)-1);};
     auto h=2*w*c.M*ker(c.d)/N;
     e=e+h;
     if(i==0||i==cnt-1)e=e+2*w*c.M*c.d;
     if(i){
       auto a=cells[dir?j*cnt+i-1:(i-1)*cnt+j];
       if(c.d!=a.d)e=e+2*w*max(a.M,c.M)*abs(c.d-a.d)*ker(min(c.d,a.d));
     }
     double v=h.b*exp(-.5*sq(I(double(j)/N-10,double(j+1)/N-10)).a);
     if(v>loc){loc=v;im=i;jm=j;}
     mind=min(mind,c.d);med+=c.d/(cnt*cnt);mm=max(mm,c.M);
    }
    I y=I(double(j)/N-10,double(j+1)/N-10);
    E=hi(E+(.4*ex(-.5*sq(y))*e).b);
   }
   printf("dir=%d H=%d E<=%.12g peak=%g xy=%.3f,%.3f min=%g avg=%g M=%g\n",dir,H,E,loc,double(im)/N-10,double(jm)/N-10,mind,med,mm);fflush(stdout);
  }
 }
}
