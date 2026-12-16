// Projected congruence sieve for a three-dimensional box. C++17.
// All local tests come from the input. No arithmetic with curve coefficients
// occurs here. Compile with assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using Word = uint64_t;
using Pair = array<int, 2>;
int positive(int64_t x, int m) {
    int r = int(x % m);
    return r < 0 ? r + m : r;
}
int inverse(int a, int m) {
    for (int j = 1; j < m; ++j) if (a*j % m == 1) return j;
    assert(false);
    return 0;
}
struct Rule {
    int m;
    vector<vector<int>> allowed;
    vector<Pair> valid;
    vector<vector<Word>> ywords;
    // For a fixed x (mod m) and initial y, bit j encodes the existence
    // of some z at y + j*step for j=0,...,63.
    void prepare(int step) {
        ywords.resize(m, vector<Word>(m));
        for (auto [x,y]: valid) ywords[x][y] = 1;
        for (int j=1; j<64; j*=2) {
            for (auto& row : ywords) {
                auto old = row;
                for (int y=0; y<m; ++y)
                    row[y] |= old[(y+j*step)%m] << j;
            }
        }
    }
};
int X,Y,Z;
vector<Rule> rules;
int nr;
uint64_t totalPairs=0, totalTriples=0;
void zscan(int x, int y, const vector<const vector<int>*>& poss,
           int i, int64_t z, int64_t step) {
    // Impose singleton congruences first. Then step through all z in the
    // box if fewer than 8 remain. Otherwise branch on another modulus.
    for (; i>=0 && step<2LL*Z+1; --i) {
        if (poss[i]->size()!=1) continue;
        int m=rules[i].m;
        z += step*positive(((*poss[i])[0]-z)*inverse(int(step%m),m),m);
        step*=m;
    }
    int k=nr-1;
    auto visit=[&](auto&& self,int64_t r,int64_t s,int high)->void {
        if (s*8 < 2LL*Z+1) {
            while (high>=0 && poss[high]->size()==1) --high;
            if (high>=0) {
                int m=rules[high].m;
                int t=inverse(int(s%m),m);
                for (int a : *poss[high])
                    self(self,r+s*positive((a-r)*t,m),s*m,high-1);
                return;
            }
        }
        // Every CRT class is represented by 0 <= r < s.
        const int64_t first = r - ((r+Z)/s)*s;
        for (int64_t w=first; w<=Z; w+=s) {
            bool ok=true;
            for (int j=0; j<nr; ++j) {
                const auto& row=*poss[j];
                if (!binary_search(row.begin(),row.end(),positive(w,rules[j].m))) {
                    ok=false;
                    break;
                }
            }
            if (ok) { ++totalTriples; cout << x << ' ' << y << ' ' << w << '\n'; }
        }
    };
    visit(visit,z,step,k);
}
void pair_test(int x,int y) {
    ++totalPairs;
    vector<const vector<int>*> poss(nr);
    for (int j=0;j<nr;++j) {
        const auto& r=rules[j];
        poss[j]=&r.allowed[positive(x,r.m)*r.m+positive(y,r.m)];
        assert(!poss[j]->empty());
    }
    zscan(x,y,poss,nr-1,0,1);
}
int main() {
    ios::sync_with_stdio(false);
    int prefix;
    cin>>X>>Y>>Z>>nr>>prefix;
    assert(cin && X>=0 && Y>=0 && Z>=0 && max({X,Y,Z})<=600000000);
    assert(nr>0 && nr<=64 && prefix>=0 && prefix<nr);
    rules.resize(nr);
    for(int j=0;j<nr;++j) {
        auto& r=rules[j]; int count;
        cin>>r.m>>count;
        assert(cin && r.m>=2 && r.m<=257 && count>=0);
        const int m=r.m;
        for (int i=0;i<j;++i) assert(gcd(m,rules[i].m)==1);
        r.allowed.resize(m*m);
        for (int i=0;i<count;++i) {
            int x,y,z;
            cin>>x>>y>>z;
            assert(cin && min({x,y,z})>=0 && max({x,y,z})<m);
            auto& row=r.allowed[x*m+y];
            if(row.empty()) r.valid.push_back({x,y});
            row.push_back(z);
        }
        for(auto& row : r.allowed) sort(row.begin(),row.end());
    }
    vector<Pair> starts{{0,0}};
    int step=1;
    for(int j=0;j<prefix;++j) {
        const auto& r=rules[j]; int m=r.m;
        assert(int64_t(step)*m<=100000);
        int t=inverse(step%m,m);
        vector<Pair> next;
        for(auto [x,y] : starts) for(auto [a,b] : r.valid)
            next.push_back({x+step*positive((a-x)*t,m),y+step*positive((b-y)*t,m)});
        starts.swap(next);
        step*=m;
    }
    for (int i=prefix;i<nr;++i) rules[i].prepare(step);
    // Precompute the y masks. The starting y residue varies with the CRT
    // pair, so extend each row cyclically to allow any rotation by a word.
    int nwords=(2*Y/step+64)/64;
    vector<vector<vector<Word>>> lookup(nr);
    vector<int> shift(nr);
    for(int i=prefix;i<nr;++i) {
        auto& r=rules[i]; int m=r.m;
        shift[i]=inverse(64*step%m,m);
        lookup[i].resize(m,vector<Word>(m+nwords));
        for(int x=0;x<m;++x) for(int j=0;j<m+nwords;++j)
            lookup[i][x][j]=r.ywords[x][int(64LL*step*j%m)];
    }
    for(auto [a,b] : starts) {
        int x0=positive(a+X,step)-X, y0=positive(b+Y,step)-Y;
        if(x0>X || y0>Y) continue;
        int len=(Y-y0)/step+1;
        int words=(len+63)/64;
        Word tail=(len%64) ? ((Word(1)<<(len%64))-1):~Word(0);
        int offset[64];
        for(int i=prefix;i<nr;++i) offset[i]=positive(int64_t(y0)*shift[i],rules[i].m);
        for(int x=x0;x<=X;x+=step) {
            const Word* mask[64];
            for(int i=prefix;i<nr;++i)
                mask[i]=lookup[i][positive(x,rules[i].m)].data()+offset[i];
            for(int j=0;j<words;++j) {
                Word w=~Word(0);
                int i=prefix;
                for(; w && i+3<nr; i+=4) w &= mask[i][j]&mask[i+1][j]&mask[i+2][j]&mask[i+3][j];
                for(; w && i<nr; ++i) w &= mask[i][j];
                if(j==words-1) w&=tail;
                while(w) {
                    int y=y0+step*(64*j+__builtin_ctzll(w));
                    pair_test(x,y);
                    w &= w-1;
                }
            }
        }
    }
    cerr<<"pairs "<<totalPairs<<" triples "<<totalTriples<<"\n";
}
