#ifndef DIAGONAL_H_INCLUDED
#define DIAGONAL_H_INCLUDED
// g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ... -lgmp
// Diagonal::eval(z) approximates J(sqrt(1-t) z, sqrt(1-t) z; t).
// The input t is the exact value of the double supplied to init().
// For |z|<=17 and the checked range of t, relative error < 1e-11.
// Round to nearest and gradual underflow are assumed. See the section on the diagonal integral.
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <gmpxx.h>
#include <limits>
#include <vector>

#ifdef NDEBUG
#error "Diagonal needs active assertions"
#endif
namespace diag_internal {
using Int=mpz_class;
constexpr int PREC=1152, ORIGIN=2400, LOCAL=256, STEP=64, DEG=13;
inline const Int& one(){
    static const Int val=Int(1)<<PREC;
    return val;
}
inline Int exact(double x){
    if(x==0)return Int(0);
    int e;
    const double m=std::frexp(x,&e);
    assert(PREC+e>=53);
    return Int(std::ldexp(m,53)) << (PREC+e-53);
}
struct Ball {
    Int l,h;
    Ball():l(0),h(0){}
    Ball(Int a,Int b):l(std::move(a)),h(std::move(b)){}
    explicit Ball(long a):l(a*one()),h(l){}
};
inline Ball plus(const Ball& a,const Ball& b){return Ball(a.l+b.l,a.h+b.h);}
inline Ball minus(const Ball& a,const Ball& b){return Ball(a.l-b.h,a.h-b.l);}
inline Ball times(const Ball& a,long b){
    if(b<0)return Ball(a.h*b,a.l*b);
    return Ball(a.l*b,a.h*b);
}
inline Ball over(const Ball& a,unsigned long b){
    assert(b);
    Ball v;
    mpz_fdiv_q_ui(v.l.get_mpz_t(),a.l.get_mpz_t(),b);
    mpz_cdiv_q_ui(v.h.get_mpz_t(),a.h.get_mpz_t(),b);
    return v;
}
inline Ball bypow2(const Ball& a,unsigned b){
    Ball v;
    mpz_fdiv_q_2exp(v.l.get_mpz_t(),a.l.get_mpz_t(),b);
    mpz_cdiv_q_2exp(v.h.get_mpz_t(),a.h.get_mpz_t(),b);
    return v;
}
inline Ball posprod(const Ball& a,const Ball& b){
    assert(a.l>=0 && b.l>=0);
    return bypow2(Ball(a.l*b.l,a.h*b.h),PREC);
}
inline Ball mulfixed(const Ball& a,const Int& b){
    assert(b>=0);
    return bypow2(Ball(a.l*b,a.h*b),PREC);
}
inline Ball divpos(const Ball& a,const Ball& b){
    assert(a.l>=0 && b.l>0);
    Ball v;
    Int x=a.l<<PREC, y=a.h<<PREC;
    mpz_fdiv_q(v.l.get_mpz_t(),x.get_mpz_t(),b.h.get_mpz_t());
    mpz_cdiv_q(v.h.get_mpz_t(),y.get_mpz_t(),b.l.get_mpz_t());
    return v;
}
inline Ball root(const Ball& a){
    assert(a.l>=0);
    Int x=a.l<<PREC,y=a.h<<PREC;
    Ball v;
    mpz_sqrt(v.l.get_mpz_t(),x.get_mpz_t());
    mpz_sqrt(v.h.get_mpz_t(),y.get_mpz_t());
    ++v.h;
    return v;
}
inline Ball atan1(Ball x){
    const Ball c(1L);
    for(int j=0;j<2;++j)
        x=divpos(x,plus(c,root(plus(c,posprod(x,x)))));
    assert(x.l>=0 && 4*x.h<=one());
    const Ball xx=posprod(x,x);
    Ball val,v=x;
    for(int j=0;j<320;++j){
        const Ball term=over(v,2*j+1);
        val=(j&1)?minus(val,term):plus(val,term);
        v=posprod(v,xx);
    }
    // Alternating remainder has positive sign.
    val.h+=over(v,641).h;
    return times(val,4);
}
inline const Ball& pi(){
    static const Ball p=minus(times(atan1(over(Ball(1L),5)),16),
                              times(atan1(over(Ball(1L),239)),4));
    return p;
}
struct Joint {Ball j,u;};
inline Joint initial(const Ball& a){
    const Ball b=minus(Ball(2L),a);
    const Ball theta=(b.h<=a.l)?atan1(root(divpos(b,a))):
        minus(over(pi(),2),atan1(root(divpos(a,b))));
    return {divpos(times(theta,2),root(posprod(a,b))),
            root(divpos(pi(),times(a,2)))};
}
inline std::vector<Joint> origin(const Int& A){
    std::vector<Joint> p(ORIGIN+1);
    p[0]=initial(Ball(A,A));
    p[1]={times(p[0].u,64),Ball(32L)};
    for(int i=2;i<=ORIGIN;++i){
        p[i].j=over(plus(times(p[i-2].j,2048),times(p[i-1].u,64)),i);
        p[i].u=over(mulfixed(times(p[i-2].u,1024),A),i);
    }
    return p;
}
inline Joint center(const std::vector<Joint>& p,int z){
    if(z==0)return p[0];
    Joint w=p.back();
    for(int n=ORIGIN-1;n>=0;--n){
        w.j=plus(p[n].j,bypow2(times(w.j,z),5));
        w.u=plus(p[n].u,bypow2(times(w.u,z),5));
    }
    const Int rem=Int(1)<<(PREC-512);
    w.j.l-=rem; w.j.h+=rem; w.u.l-=rem; w.u.h+=rem;
    assert(w.j.l>0 && w.u.l>0);
    return w;
}
inline double convert(const Ball& b,const Int& threshold){
    assert(b.l<=b.h && b.h>=0);
    if(b.h<=threshold)return 0;
    assert(b.l>0 && ((b.h-b.l)<<60)<=b.l);
    long e=0;
    const double m=mpz_get_d_2exp(&e,b.l.get_mpz_t());
    assert(e-PREC>-900 && e-PREC<900);
    return std::ldexp(m,int(e)-PREC);
}
using Coeff=std::array<double,LOCAL+1>;
inline Coeff shifted(const Joint& base,int z,const Int& a){
    Coeff coeff;
    const Int threshold=base.j.l>>96;
    coeff[0]=convert(base.j,threshold);
    Joint older, prev=base;
    for(int i=1;i<=LOCAL;++i){
        Joint w;
        w.j=over(plus(plus(times(prev.j,4*z),times(older.j,8)),times(prev.u,4)),i);
        const Ball v=plus(times(prev.u,2*z),times(older.u,4));
        w.u=over(plus(mulfixed(v,a),Ball(i==1?2L:0L)),i);
        coeff[i]=convert(w.j,threshold);
        older=std::move(prev);
        prev=std::move(w);
    }
    return coeff;
}
using Row=std::array<double,DEG+1>;
inline Row knot(const Coeff& c,int j){
    const double x=double(j)/(2*STEP);
    Row b={};
    for(int n=LOCAL;n>=0;--n){
        for(int i=DEG;i>0;--i)b[i]=b[i]*x+b[i-1];
        b[0]=b[0]*x+c[n];
    }
    for(double y:b)assert(y>=0 && std::isfinite(y));
    return b;
}
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53,"binary64 required");
}
struct Diagonal {
    std::vector<diag_internal::Row> rows;
    void init(double t){
        using namespace diag_internal;
        const Int A=one()-exact(t);
        assert(std::isfinite(t) && A*10000000>=one() && 20*A<=39*one());
        const auto p=origin(A);
        rows.resize(34*STEP+1);
        for(int z=-17;z<=17;++z){
            const auto c=shifted(center(p,z),z,A);
            for(int j=0;j<(z==17?1:STEP);++j)rows[(z+17)*STEP+j]=knot(c,j);
        }
    }
    double eval(double z) const {
        using namespace diag_internal;
        assert(-17<=z && z<=17 && rows.size()==34*STEP+1);
        const int i=int(std::floor(z*STEP));
        const double x=(z-double(i)/STEP)*.5;
        const auto& p=rows[i+17*STEP];
        double w=p[DEG];
        for(int n=DEG-1;n>=0;--n)w=w*x+p[n];
        return w;
    }
};
#endif
