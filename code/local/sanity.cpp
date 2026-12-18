#define main oldmain
#include "reduced.cpp"
#undef main
int main(){
 for(int test=0;test<5000;test++){
   auto ran=[](){return rand()/double(RAND_MAX);};
   Row x={.298+.105*ran(),.744+.083*ran(),.80+.52*ran(),.345+.355*ran()};
   Choice o=fit(x);
   auto u=solve(x,o,true);
   double p=x[0].mid(),al=sqrt(p)*x[1].mid(),g=x[2].mid(),v=x[3].mid(),S=1-p,D=S*g;
   for(int j=0;j<2;j++){
    for(int i=0;i<4;i++){
     auto y=x; y[i]=y[i]+1.e-6;
     auto z=x; z[i]=z[i]-1.e-6;
     double d=(solve(y,o,false).out[j].mid()-solve(z,o,false).out[j].mid())/2.e-6;
     assert(abs(u.d[j][i].mid()-d)<1.e-6);
    }
    double F=j?fact.mid():0, beta=b0.mid()+(-r.mid()*C.mid()*al-A.mid()*b0.mid()+.343*F*(al-.460391))/(A.mid()-1.467*F);
    double t=beta+D, m=t-g;
    auto b=bound({x[0],x[1],t,m,v},{o.T.mid()*t-o.h.mid(),o.T.mid(),o.s.mid(),o.q.mid()},nullptr);
    double H[5][5]={{21.714,-16.638,-6.633,-3.903,6.633},{-16.638,18.159,3.613,3.079,-3.270},{-6.633,3.613,5.475,2.612,-4.008},{-3.903,3.079,2.612,3.096,-2.612},{6.633,-3.270,-4.008,-2.612,4.008}};
    double h[5]={p-.342595,al-.460391,beta+.107585,S*(v+(p-al*al)*g*g/(1-al*al))-.468175,t-.594088};
    double Q=0; for(int l=0;l<5;l++)for(int i=0;i<5;i++)Q+=F*H[l][i]*h[l]*h[i];
    assert(abs(b.mid()+Q-u.out[j].mid())<1e-7);
   }
 }
 printf("PASS 5000 points, both eliminations, all derivatives\n");
}
