// Pre-sieve for squarefree radicands. At every odd prime with at least
// one odd evaluation valuation, d must be a square or zero modulo p.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using U = uint64_t;
struct Period {
    int p, cursor = 0;
    vector<U> pattern;
    Period(int q, int sign) : p(q), pattern(p) {
        vector<U> v(p);
        for(int i=0;i<p;++i) v[(int64_t(i)*i%p*sign+p)%p] = 1;
        for(int k=1;k<64;k*=2) {
            auto t=v;
            for(int i=0;i<p;++i) v[i]|=t[(i+k)%p]<<k;
        }
        for(int i=0;i<p;++i) pattern[i]=v[64*i%p];
    }
    const U* block(int n) {
        if(cursor+n>p && int(pattern.size())<cursor+n) {
            int old=int(pattern.size());
            pattern.resize(cursor+n);
            for(int i=old;i<cursor+n;++i) pattern[i]=pattern[i%p];
        }
        int j=cursor;
        cursor=(cursor+n)%p;
        return pattern.data()+j;
    }
};
bool residual(U d, int sign, U p) {
    U x=d%p;
    if(!x) return true;
    if(sign<0) x=p-x;
    U a=1;
    for(U e=(p-1)/2;e;e>>=1) {
        if(e&1) a=a*x%p;
        x=x*x%p;
    }
    return a==1;
}
int main() {
    ios::sync_with_stdio(false);
    U H;
    int mask, sign, n;
    cin>>H;
    assert(cin && H>0 && H<=1000000000000ULL);
    while(cin>>mask>>sign>>n) {
        assert((sign==1 || sign==-1) && n>=0);
        vector<Period> periods;
        vector<U> large;
        for(int i=0;i<n;++i) {
            U p;
            cin>>p;
            assert(cin && p%2==1 && p>=3 && p<3000000000ULL);
            if(p<=50000) periods.emplace_back(int(p),sign);
            else large.push_back(p);
        }
        const int M=1024;
        const U words=H/64+1;
        for(U start=0;start<words;start+=M) {
            int size=int(min(U(M),words-start));
            U w[M];
            // Multiples of 4 are never squarefree.
            fill(w,w+size,0xeeeeeeeeeeeeeeeeULL);
            for(auto& row: periods) {
                const U* b=row.block(size);
                for(int j=0;j<size;++j) w[j]&=b[j];
            }
            for(int j=0;j<size;++j) {
                U m=w[j];
                while(m) {
                    U d=64*(start+j)+__builtin_ctzll(m);
                    m&=m-1;
                    if(d>H) continue;
                    // The single floating estimate can only remove an
                    // integer checked to be an exact positive square.
                    if(sign>0) {
                        U a=U(sqrt(double(d)));
                        if(a*a==d) continue;
                    }
                    bool ok=true;
                    for(auto p:large) if(!residual(d,sign,p)) { ok=false; break; }
                    if(ok) cout<<mask<<" "<<int64_t(d)*sign<<"\n";
                }
            }
        }
        cout<<mask<<" 0\n";
    }
}
