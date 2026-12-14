// Exhaustive all-sign Diophantine tuple census. Compile as C++17.
// See README.md for derivation, completeness and integer bounds.
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <vector>

using namespace std;
using i64 = int64_t;
struct Rational {
    int a, b;
    Rational opposite() const { return {-a, b}; }
    bool operator==(const Rational& y) const { return a == y.a && b == y.b; }
};
ostream& operator<<(ostream& os, Rational x) { return os << x.a << '/' << x.b; }

struct Square {
    static constexpr int modulus = 64 * 3 * 5 * 7 * 11;
    array<uint8_t, modulus> residue{};
    Square() {
        for (i64 i=0; i<modulus; ++i) residue[i*i % modulus] = 1;
    }
    bool compatible(Rational x, Rational y) const {
        int d = x.b * y.b, n = d + x.a * y.a;
        if (n < 0) return false;
        uint64_t z = uint64_t(n)*d;
        if (!residue[z % modulus]) return false;
        // Correct to floor(sqrt(z)) by integer comparisons.
        uint64_t t = uint64_t(sqrt(double(z)));
        while (t*t > z) --t;
        while ((t+1)*(t+1) <= z) ++t;
        return t*t == z;
    }
};

struct Census {
    Square square;
    int emit;
    array<Rational,7> tuple{};
    array<i64,8> all{}, positive{};
    array<vector<Rational>,7> next;
    explicit Census(int emit) : emit(emit) {}
    void record(int k, bool with_opposite, bool all_positive) {
        all[k] += with_opposite ? 1 : 2;
        positive[k] += all_positive;
        if (k >= emit) {
            for (int sign=1; sign >= (with_opposite ? 1 : -1); sign-=2) {
                cout << "tuple " << k;
                for (int i=0; i<k; ++i)
                    cout << ' ' << (sign > 0 ? tuple[i] : tuple[i].opposite());
                cout << '\n';
            }
        }
    }
    void visit(int depth, const vector<Rational>& candidates, bool with_opposite, bool all_positive) {
        for (size_t i=0; i<candidates.size(); ++i) {
            Rational x = tuple[depth] = candidates[i];
            bool both = with_opposite || x == tuple[0].opposite();
            bool pos = all_positive && x.a > 0;
            record(depth+1,both,pos);
            if (depth == 6 || !i) continue;
            auto& out = next[depth];
            out.clear();
            for (size_t j=0; j<i; ++j) {
                Rational y = candidates[j];
                if (square.compatible(x,y)) out.push_back(y);
            }
            if (!out.empty()) visit(depth+1,out,both,pos);
        }
    }
};

struct Graph {
    int H;
    vector<uint16_t> spf;
    vector<uint32_t> degree;
    int index(int a, int b) const { return (a-1)*H + b-1; }
    Rational value(int i) const { return {i/H+1, i%H+1}; }
    explicit Graph(int H): H(H), spf(H*H+1), degree(H*H) {
        for (int p=2; p<=H; ++p) if (!spf[p])
            for (int i=p*p; i<=H*H; i+=p) if (!spf[i]) spf[i]=p;
    }
    // Factor n and generate all divisors <= H. spf stores the least
    // prime factor of composites, zero for primes and for 1.
    void divisors(int n, vector<int>& out) const {
        out.clear();
        out.push_back(1);
        for (int rem=n; rem>1; ) {
            int p = spf[rem] ? spf[rem] : rem;
            size_t l = out.size();
            int m=1;
            do {
                m*=p;
                rem/=p;
                int cap = H/m;
                for (size_t i=0; i<l; ++i)
                    if (out[i] <= cap) out.push_back(out[i]*m);
            } while (rem%p==0);
        }
    }
    // One representative of each unordered edge up to simultaneous
    // negation. x = gz/(hu), y = sign(t-q)*hv/(gw).
    template<typename F> void enumerate(F&& f) const {
        vector<int> den, num;
        for (int q=1; q<=H; ++q) {
            den.clear();
            for (int u=1; u<=q; ++u)
                if (q*q%u == 0 && q*q/u<=H) den.push_back(u);
            for (int t=0; t*t<=H*H+q*q; ++t) if (t!=q && gcd(t,q)==1) {
                int n=abs(t*t-q*q);
                divisors(n,num);
                for (int z:num) if (z >= (n+H-1)/H) {
                    int v=n/z;
                    for (int u:den) {
                        int w=q*q/u;
                        if (u==w && z>v) continue;
                        int limit_g=H/max(z,w), limit_h=H/max(v,u);
                        for (int g=1; g<=limit_g; ++g) if (g==1 || gcd(g,u*v)==1) {
                            int first_h = (u==w && z==v) ? g : 1;
                            for (int h=first_h; h<=limit_h; ++h) if (h==1 || gcd(h,g*z*w)==1) {
                                int a=g*z, b=h*u, c=h*v, d=g*w;
                                if (a==c && b==d && t>q) continue;
                                f(index(a,b),index(c,d), t<q);
                            }
                        }
                    }
                }
            }
        }
    }
    template<typename F> void oriented(F&& f) const {
        enumerate([&](int a, int b, bool neg) {
            if (degree[a]>degree[b] || (degree[a]==degree[b] && a>b)) swap(a,b);
            f(a,b,neg);
        });
    }
    void run(Census& c, uint32_t capacity) {
        enumerate([&](int a,int b,bool) { ++degree[a]; if (a!=b) ++degree[b]; });
        vector<uint32_t> start(H*H+1);
        oriented([&](int a,int,bool) { ++start[a]; });
        cerr << "outdegrees computed at " << double(clock())/CLOCKS_PER_SEC << " CPU seconds\n";
        // Process root ranges independently to bound memory.
        for (int lo=0; lo<H*H; ) {
            int hi=lo;
            uint32_t size=0;
            while (hi<H*H && start[hi]<=capacity-size) {
                size+=start[hi];
                start[hi++]=size;
            }
            if (hi==lo) throw runtime_error("chunk too small");
            vector<int> adjacency(size);
            oriented([&](int a,int b,bool neg) {
                if (a>=lo && a<hi) adjacency[--start[a]] = neg ? -(b+1) : b+1;
            });
            vector<Rational> roots;
            for (int i=lo; i<hi; ++i) if (degree[i]) {
                c.tuple[0]=value(i);
                c.record(1,false,true);
                roots.clear();
                uint32_t end=(i+1==hi ? size : start[i+1]);
                for (uint32_t j=start[i]; j<end; ++j) {
                    int code=adjacency[j];
                    Rational y=value(abs(code)-1);
                    roots.push_back(code<0 ? y.opposite() : y);
                }
                c.visit(1,roots,false,true);
            }
            cerr << "roots " << hi << '/' << H*H << " at " << double(clock())/CLOCKS_PER_SEC << " CPU seconds\n";
            lo=hi;
        }
    }
};

int integer(string_view text, int lo, int hi) {
    int x;
    auto r=from_chars(text.data(),text.data()+text.size(),x);
    if (r.ec!=errc{} || r.ptr!=text.data()+text.size() || x<lo || x>hi)
        throw invalid_argument("argument outside supported range");
    return x;
}
int main(int argc, char **argv) {
    try {
        if (argc<2 || argc>4) throw invalid_argument("usage: search HEIGHT [PRINT_FROM=6] [CHUNK_EDGES=300000000]");
        int H=integer(argv[1],1,7000);
        Census c(argc>=3 ? integer(argv[2],1,6) : 6);
        Graph g(H);
        g.run(c,argc>=4 ? integer(argv[3],1,300000000) : 300000000);
        cout << "height " << H << '\n';
        for (int k=1; k<=7; ++k)
            cout << "size " << k << " all " << c.all[k] << " positive " << c.positive[k] << '\n';
        if (!cout) throw runtime_error("output error");
    } catch (const exception& e) {
        cerr << e.what() << '\n';
        return 2;
    }
}
