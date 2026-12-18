// Scalar derivative inequalities for a one-dimensional positive Gaussian ray.
#ifdef NDEBUG
#error Assertions required
#endif
#ifdef __FAST_MATH__
#error Strict arithmetic required
#endif
#include "common.h"
using namespace cert;
int main(){
 F.init();
 constexpr int N=32768;
 double M3=0.,M4=0.;
 for(int j=-8*N;j<8*N;j++){
  I x=I(j,j+1)/N;
  I d=inv(F(x)),m=x+d,v=1-m*d,g=d*(sq(m)-v),h=d*(2*m*v-g)-m*g;
  M3=max(M3,g.mag()); M4=max(M4,h.b);
 }
 std::printf("Ray derivative grid %d cells, absolute third %.10f, fourth upper %.10f\n",16*N,M3,M4);
 assert(M3<.299999&&M4<.119999);
 std::puts("PASS log J derivative bounds on [-8,8]");
}
