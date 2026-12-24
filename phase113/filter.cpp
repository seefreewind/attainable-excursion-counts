#include <algorithm>
#include <cstring>
#include <vector>
#include <limits>
#include <cstdint>
using I=__int128;
using U=unsigned __int128;
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==8);

// Accept only exact multiples of the grid, of magnitude strictly below 2^120 ticks.
static bool ticks(double x,int scale,I& result){
    uint64_t bits;
    memcpy(&bits,&x,8);
    int exponent=int((bits>>52)&2047);
    if(!(bits<<1)){result=0;return true;}
    int shift=exponent-1023-52+scale;
    if(!exponent || shift < -52 || shift>67)return false;
    uint64_t m=(bits&((uint64_t(1)<<52)-1))|(uint64_t(1)<<52);
    if(shift<0 && (m&((uint64_t(1)<<(-shift))-1)))return false;
    I v=shift<0 ? I(m>>(-shift)) : I(m)<<shift;
    result=(bits>>63)?-v:v;
    return true;
}

struct Bounds{I lo,hi;};
// floor/ceil(x*y/z), 0<=x<=z, z>0, y>=0. Avoid materializing a 240-bit product.
static Bounds div_bounds(I x,I y,I z){
    if(!x || !y)return {0,0};
    if(x==z)return {y,y};
    U product;
    I v=0,rem=0;
    if(!__builtin_mul_overflow(U(x),U(y),&product)){
        v=I(product/U(z));rem=I(product%U(z));
    }else{
        for(I mask=I(1)<<119;mask;mask>>=1){
            rem=2*rem+((y&mask)?x:0);
            v*=2;
            if(rem>=z){++v;rem-=z;}
            if(rem>=z){++v;rem-=z;}
        }
    }
    return {v,v+(rem!=0)};
}

struct Knot{I l,u,p,q;};
// 0 success, 1 range, 2 undecided, 3 infeasible, 4 work guard.
extern "C" int solve(int n,const double* l,const double* u,const double* p,
                     const double* q,double threshold,int scale,int64_t* out) try {
    if(n<0 || (scale!=96 && scale!=116))return 1;
    I a;
    if(!ticks(threshold,scale,a)||a<=0)return 1;
    vector<Knot> k(size_t(n)+1);
    for(int i=0;i<=n;++i){
        Knot& z=k[i];
        if(!ticks(l[i],scale,z.l)||!ticks(u[i],scale,z.u))return 1;
        if(i<n && (!ticks(p[i],scale,z.p)||!ticks(q[i],scale,z.q)||z.p<0||z.q<0))return 1;
        if(i){
            z.l=max(z.l,k[i-1].l-k[i-1].q);
            z.u=min(z.u,k[i-1].u+k[i-1].p);
        }
        if(z.l>z.u)return 3;
    }
    for(int i=n-1;i>=0;--i){
        k[i].l=max(k[i].l,k[i+1].l-k[i].p);
        k[i].u=min(k[i].u,k[i+1].u+k[i].q);
        if(k[i].l>k[i].u)return 3;
    }
    bool seen=false,high=true;
    int64_t m=0,M=0;
    Bounds D{-1,-1}; // All negative remainders are equivalent.
    for(int i=0;i<=n;++i){
        auto z=k[i];
        if(z.u < -a)seen=false;
        if(!seen && z.l>=a){++m;seen=true;}
        if(i==n)break;
        for(;;){
            I r=high?z.p:z.q,s=high?z.q:z.p;
            I x=high?z.u:-z.l,y=high?k[i+1].u:-k[i+1].l;
            bool absent=high?(x+r<a || y+s<a):(x+r<=a || y+s<=a);
            if(absent || D.lo>=r)break;
            I A=max(I(0),a-x);
            if(r){
                Bounds E{r,r};
                if(y<a){
                    auto v=div_bounds(a-y,r,s);
                    E={r-v.hi,r-v.lo};
                }
                if(high? A>E.lo : A>=E.hi)break;
                if(D.lo>=E.hi)break;
                if(D.hi>=E.hi)return 2;
            }else if(D.hi>=0)return 2;
            if(high && ++M>10000000)return 4;
            high=!high;
            I lo=max(A,D.lo),hi=max(A,D.hi);
            Bounds left{0,0};
            if(r){
                left=div_bounds(lo,s,r);
                if(hi!=lo)left.hi=div_bounds(hi,s,r).hi;
            }
            D={2*a+left.lo,2*a+left.hi};
        }
        I r=high?z.p:z.q;
        D={max(I(-1),D.lo-r),max(I(-1),D.hi-r)};
    }
    out[0]=m;out[1]=n?M:int(k[0].u>=a);
    return 0;
}catch(...){return 1;}
