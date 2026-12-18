#define CROSSCHECK_ONLY
#include "certify.cpp"
#ifndef FACTOR
#define FACTOR .70
#endif
#ifndef CAP
#define CAP .20022
#endif
const I cap=CAP, floor0=2*I(.198126921)-I(target);
using Row=array<I,4>;
const Row ctr={.342595,.460391,.468175,I(.594088)+I(.107585)};
const I b0=-.107585;
const Row M[4]={{21.714,-16.638,-3.903,6.633},{-16.638,18.159,3.079,-3.270},{-3.903,3.079,3.096,-2.612},{6.633,-3.270,-2.612,4.008}};
const I fact=FACTOR;
struct Choice {I s,q,T,h,a0,v0;};
Choice fit(Row x){
 auto [P,B,g,v]=x;
 double t=(g.mid()/sqrt(v.mid())),z=clamp(2.7*(t-1.42),-1.5,2.);
 for(int i=0;i<4;i++){
   double r=mills(z),a=z+r,b=1-r*a,sd=sqrt(b);
   z=clamp(z-(a/sd-t)/(sd-.5*a*r*(a*a-b)/(b*sd)),-1.5,2.);
 }
 double r=mills(z); I T=sq(I(z+r)/I(g.mid())),h=I(z)*rt(T);
 double a=B.mid();z=25*(a-.798);
 for(int i=0;i<4;i++){
  double rr=mills(z),aa=z+rr,b=1-rr*aa,sd=sqrt(1+z*aa);
  z=clamp(z-(aa/sd-a)/(b/sd-.5*aa*(aa+z*b)/(sd*sd*sd)),-1.5,1.5);
 }
 I q=1+z*(z+mills(z)),s=I(z)*rt(q),y=s/rt(q),u=h/rt(T);
 return {s,q,T,h,lg(Phi(y))+(sq(y)+q-1-lg(q))/2,lg(Phi(u))+(sq(u)-lg(T))/2};
}
struct Pair{I out[2];Row d[2];};
Pair solve(Row x,Choice o,bool der){
 auto [p,a,g,v]=x; auto [s,q,T,h,a0,v0]=o;
 I z=rt(p),al=z*a,V=1-sq(al),S=1-p,D=S*g,R=1-S/V;
 I K=S*(v+R*sq(g)),L=al*D/V,W=d+L;
 I act=a0-s*a,neg=v0-h*g+T*(v+sq(g))/2;
 I obj=2*(-p*lg(p)-S*lg(S)+p*act+S*neg)+const1-lg(V)+A*V-2*r*C*al*(b0+D)-A*sq(b0)-A*V*sq(L)+(w-1)*K+sigma*V*sq(W)/K;
 Row X={p,al,K,D};
 for(int i=0;i<4;i++)X[i]=X[i]-ctr[i];
 I Q=0;
 Row b;
 for(int i=0;i<4;i++){
  I y=0;
  for(int j=0;j<4;j++)y=y+M[i][j]*X[j];
  b[i]=fact*y;
  Q=Q+b[i]*X[i];
 }
 Pair out;
 for(int j=0;j<2;j++){
  I F=j?fact:I(0), slope=.343*F-r*C;
  I den=A-F*1.467, num=-r*C*al-A*b0+.343*F*X[1];
  out.out[j]=obj+(j?Q:I(0))+sq(num)/den;
  if(!der)continue;
  I fk=(w-1)-sigma*V*sq(W)/sq(K)+(j?2*b[2]:I(0));
  I fl=2*V*(-A*L+sigma*W/K);
  I fv=A-iv(V)-A*sq(L)+sigma*sq(W)/K-fl*L/V+fk*sq(D/V);
  I fa=-2*r*C*(b0+D)+fl*D/V-2*al*fv+2*slope*num/den+(j?2*b[1]:I(0));
  I fd=-2*r*C*al+fl*al/V+fk*2*R*g+(j?2*b[3]:I(0));
  I fs=fk*(v-sq(g));
  out.d[j]={2*(lg(S/p)+act-neg)+fa*a/(2*z)-fd*g-fs+(j?2*b[0]:I(0)), -2*p*s+fa*z, 2*S*(T*g-h)+fd*S, S*(T+fk)};
 }
 return out;
}
unsigned long long kept=0;
void cover(Row x,int lev){
 ++nodes;
 Row mid;
 for(int i=0;i<4;i++)mid[i]=x[i].mid();
 auto dual=fit(mid);
 Pair c=solve(mid,dual,false), b=solve(x,dual,true);
 double ub[2];
 double worst=-1;int split=-1;
 for(int j=0;j<2;j++){
   I y=c.out[j];
   for(int i=0;i<4;i++)y=y+b.d[j][i]*(x[i]-mid[i]);
   ub[j]=min(y.h,b.out[j].h);
 }
 if(nodes%1000000==0){printf("visited %llu leaves %llu kept %llu depth %d\n",nodes,leaves,kept,depth);fflush(stdout);}
 if(ub[0]<floor0.l || ub[1]<cap.l){
    if(ub[1]<cap.l){kept++;mx=max(mx,ub[1]);}
    ++leaves;depth=max(depth,lev);return;
 }
 if(lev>80 || (c.out[0].l>floor0.h && c.out[1].l>cap.h)){
   for(auto v:x)fprintf(stderr,"[%.9g,%.9g] ",v.l,v.h);
   fprintf(stderr,"cen %.12g z %.12g level %d nodes %llu\n",c.out[0].h,c.out[1].h,lev,nodes);abort();
 }
 for(int i=0;i<4;i++){
   double err=b.d[1][i].err()*x[i].err();
   if(err>worst){worst=err;split=i;}
 }
 int i=split;
 I e=x[i];x[i].h=e.mid(); cover(x,lev+1);
 x[i].l=e.mid(); x[i].h=e.h;cover(x,lev+1);
}
int main(){
 Row x={I(.298,.403),I(.744,.827),I(.80,1.32),I(.345,.70)};
 cover(x,0);
 printf("PASS factor %.6g cap %.8g leaves %llu kept %llu depth %d max upper %.14g\n",fact.mid(),cap.mid(),leaves,kept,depth,mx);
 return 0;
}
