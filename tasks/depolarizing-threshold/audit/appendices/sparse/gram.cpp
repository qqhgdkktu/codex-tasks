// Integer test of positive definiteness of an exact polarization.
// A stored W is a floor, not a floating-point approximation. Q = 2^50.
// W_k = floor(Q*w_k), C_k = floor(Q*coefficient matrix k).
// Error in sum W_k*C_k is at most Q*(1+4*15) in any entry, since
// sum w_k <= 1, |C_k|<=4Q. L/Q can be any real trial factor on this grid.
#include <cstdint>
#include <array>
using I = int64_t;
using Wide = __int128;
constexpr int K=15;
constexpr I Q=I(1)<<50;
static inline Wide mag(Wide a) { return a<0?-a:a; }

extern "C" int checkbounds(const I *c, int N) {
    for(int k=0;k<K*N*N;++k) if (mag(c[k])>4*Q) return 0;
    for(int i=0;i<N;++i) for(int j=0;j<i;++j) for(int k=0;k<K;++k)
        if(c[(i*N+j)*K+k]!=c[(j*N+i)*K+k]) return 0;
    return 1;
}
extern "C" int gram(const I *c, const I *w, const I *L, int N) {
    if(N<1||N>255)return 0;
    std::array<Wide,255> margin{};
    std::array<int,255> first{};
    for(int k=0;k<K;++k) if(w[k]<0 || w[k]>Q) return 0;
    for(int i=0;i<N;++i) {
        int f=i+1;
        for(int j=0;j<=i;++j) {
            I x=L[i*N+j];
            if (mag(x)>8*Q) return 0;
            if(x && f>j) f=j;
        }
        first[i]=f;
    }
    for(int i=0;i<N;++i) for(int j=0;j<=i;++j) {
        const I *p=c+(i*N+j)*K;
        Wide v=0;
        for(int k=0;k<K;++k) v+=Wide(w[k])*p[k];
        int start=(first[i]>first[j]?first[i]:first[j]);
        const I *a=L+i*N,*b=L+j*N;
        for(int k=start;k<=j;++k) v-=Wide(a[k])*b[k];
        if(i==j) margin[i]+=v;
        else {Wide r=mag(v); margin[i]-=r; margin[j]-=r;}
    }
    for(int i=0;i<N;++i) if(margin[i]<=Wide(N)*62*Q) return 0;
    return 1;
}
