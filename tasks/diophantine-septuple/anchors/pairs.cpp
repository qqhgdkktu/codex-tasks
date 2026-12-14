// Print all compatible pairs of DIFFERENT magnitudes adjacent to both +1 and -1.
// Each row identifies x>0 and signed y with x preceding |y| in the enumeration order
// (order by denominator, then numerator, not numerical order). Negate both for
// the second orbit member. Every {x,-x} is an edge and is implicit.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <vector>

using U = std::uint64_t;
using Wide = unsigned __int128;
struct Frac { U n,d; };

bool is_square(Wide v) {
    // v < 2 * 10^32. No floating point, including in the acceptance step.
    U lo=0, hi=U(1)<<57;
    while (lo+1 < hi) {
        const U mid = lo + (hi-lo)/2;
        if (Wide(mid)*mid <= v) lo=mid;
        else hi=mid;
    }
    return Wide(lo)*lo==v;
}

#ifdef SECOND_PASS
// Same search with a disjoint set of moduli and different block boundaries.
constexpr int P[] = {29,37,41,53,61,73,89,97,101,109,113,137,149,157,173,181,193,197,229,233,241,17,13};
constexpr int Words=24;
#else
constexpr int Words=32;
constexpr int P[] = {23,31,43,47,19,59,67,71,79,83,103,107,127,131,139,151,163,167,179,191};
#endif
constexpr int K = sizeof(P)/sizeof(P[0]);
constexpr int Block=64*Words;
using Mask=std::array<U,Words>;

struct Filter {
    int p;
    std::vector<std::uint8_t> residue;
    std::vector<Mask> good;
    std::vector<std::vector<int>> allowed;
    explicit Filter(int prime, const std::vector<Frac>& xs)
      : p(prime),good(p),allowed(p) {
        if (p>255) throw std::logic_error("residue does not fit");
        // For a nonunit denominator inv is zero. Its placeholder residue 0
        // allows all partners, including when both denominators vanish mod p.
        std::vector<int> inv(p),qr(p);
        for (int i=0;i<p;i++) {
            qr[i*i%p]=1;
            for (int j=1;j<p;j++) if (i*j%p==1) inv[i]=j;
        }
        for (auto x:xs) {
#ifndef SECOND_PASS
            if (!inv[x.d%p]) throw std::logic_error("non-invertible denominator");
#endif
            residue.push_back((x.n%p)*inv[x.d%p]%p);
        }
        for (int t=0;t<p;t++) for (int z=0;z<p;z++)
            if(qr[(1+t*z)%p]) allowed[t].push_back(z);
    }
    void fill(int base, int end) {
        std::vector<Mask> at(p, Mask{});
        for (int j=base;j<end;j++)
            at[residue[j]][(j-base)/64] |= U(1)<<((j-base)%64);
        for (int t=0;t<p;t++) {
            good[t].fill(0);
            for (int z: allowed[t])
                for (int w=0;w<Words;w++) good[t][w] |= at[z][w];
        }
    }
};

int main(int argc, char** argv) {
    if (argc!=2) {std::cerr<<"usage: pairs Q  (1 <= Q <= 100000000)\n";return 2;}
    U Q=0;
    std::string_view s=argv[1];
    const auto parsed=std::from_chars(s.data(), s.data()+s.size(),Q);
    if (parsed.ec!=std::errc{} || parsed.ptr!=s.data()+s.size() || Q<1 || Q>100000000) return 2;
    std::vector<Frac> xs;
    for (U m=2;m*m<Q;m++)
        for (U n=1+(m%2); n<m && m*m+n*n<=Q; n+=2)
            if (std::gcd(m,n)==1) {
                U q=m*m+n*n;
#ifdef SECOND_PASS
                U leg=m*m-n*n+2*m*n;
                xs.push_back({leg*leg-q*q,q*q});
#else
                xs.push_back({4*m*n*(m*m-n*n),q*q});
#endif
            }
    std::sort(xs.begin(),xs.end(),[](Frac x,Frac y){
        return x.d==y.d?x.n<y.n:x.d<y.d;
    });
    const int N=static_cast<int>(xs.size());
    std::vector<Filter> f;
    for (int p:P) f.emplace_back(p,xs);
    U tested=0, edges=0;
    for (int b=0;b<N;b+=Block) {
        const int end=std::min(N,b+Block);
        for (auto& h:f) h.fill(b,end);
        for (int i=0;i<end;i++) for (int sign:{1,-1}) {
            const Mask* a[K];
            for (int k=0;k<K;k++) {
                int t=f[k].residue[i];
                if(sign<0 && t!=0) t=f[k].p-t;
                a[k]=&f[k].good[t];
            }
            Mask candidates;
            for (int w=0;w<Words;w++) {
                U v=(*a[0])[w];
                for(int k=1;k<12;k++) v &= (*a[k])[w];
                candidates[w]=v;
            }
            for (int w=0;w<Words;w++) {
                U v=candidates[w];
                if(!v) continue;
                for(int k=12;k<K;k++) v &= (*a[k])[w];
                while(v) {
                    const int j=b+w*64+__builtin_ctzll(v);
                    v &= v-1;
                    if(j<=i) continue;
                    ++tested;
                    const auto x=xs[i],y=xs[j];
                    const Wide D=Wide(x.d)*y.d,Nxy=Wide(x.n)*y.n;
                    if (is_square(sign==1 ? D+Nxy : D-Nxy)) {
                        ++edges;
                        std::cout<<x.n<<' '<<x.d<<' '<<(sign==1?"":"-")<<y.n<<' '<<y.d<<'\n';
                    }
                }
            }
        }
    }
    std::cerr<<"Q="<<Q<<" magnitudes="<<N<<" tests="<<U(N)*(N-1)
             <<" survivors="<<tested<<" signed_representatives="<<edges<<"\n";
    return std::cout.flush() ? 0 : 1;
}
