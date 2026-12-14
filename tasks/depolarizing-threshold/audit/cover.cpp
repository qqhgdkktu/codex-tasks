// Mikita Aharodni, 14 December 2026.
// A finite certificate on the whole three-qubit chamber. C++17 with __int128.
// All acceptance tests use integers. See paper/unrestricted.tex for the proof.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
using I = std::int64_t;
using Wide = __int128;
using Point = std::array<I, 4>;
using Simplex = std::array<Point, 4>;
using Edge = std::pair<Point, Point>;
constexpr I D = I(1) << 40, t40 = 774947198545, S = 6 * (1 << 18);
constexpr I shift = D >> 17, residual = I(1) << 36;
constexpr int N = 63;
constexpr Simplex start{{{S,0,0,0}, {S,S,0,0}, {S,S/2,S/2,0}, {S,S/3,S/3,S/3}}};
constexpr int polar[] = {10,14,19,25,32,40,49,59,70,82,94,100};
constexpr int azimuth[] = {0,5,10,15,20,25,31,37,43,50,57,65,73,82,91,100};
constexpr int rows = int(std::size(polar)), cols = int(std::size(azimuth))-1;
static_assert(rows == 12 && cols == 15);
void require(bool ok, const char* text) {
    if (!ok) throw std::runtime_error(text);
}
int bits(int i) { return __builtin_popcount(static_cast<unsigned>(i)); }
int parity(int i) { return bits(i) % 2; }
int sign(int i) { return 1-2*parity(i); }
int weight(int i) { return bits((i >> 3) | (i & 7)); }

// X^a Z^b has index 8a+b. Sector 0 is constant, 1,2,3 multiply X,Y,Z.
// The coefficient in sector 2 carries an additional factor i.
int sector(int k) {
    return parity(k >> 3) ? (parity(k & 7) ? 2 : 1) : (parity(k & 7) ? 3 : 0);
}
// Twice the symmetric polarization, in units of S^2. The even component
// of the encoded state is the bitwise complement of the odd component.
I moment(int k, const Point& x, const Point& y) {
    constexpr int words[4] = {1,2,4,7};
    constexpr int index[8] = {-1,0,1,-1,2,-1,-1,3};
    int a = k >> 3, flip = parity(a) ? 7 : 0;
    I v = 0;
    for (int j=0; j<4; ++j) {
        int p = words[j] ^ flip, i = index[p ^ a];
        require(i >= 0, "odd index");
        v += sign(k & p) * (x[i]*y[j] + y[i]*x[j]);
    }
    return v;
}

struct Circle { I c, s, den; };
Circle tangent(int a, int b) {
    require(0 <= a && a < b && b <= 100, "angle grid");
    return {10000-a*b, 100*(a+b), 10000+a*b};
}
struct Node {
    I num[2][4]{}, den;
    Node(int row, int col) {
        Circle v = tangent(azimuth[col],azimuth[col+1]);
        if (row == 0) { // Cap matrix. Only the odd block receives R^2 D_-.
            den = 100*v.den;
            for (int o : {0,1}) {
                num[o][0]=(100+o)*v.den; num[o][1]=20*v.c;
                num[o][2]=(100-o)*v.den; num[o][3]=20*v.s;
            }
        } else {
            Circle u = tangent(polar[row-1],polar[row]);
            den = u.den*v.den;
            for (int o : {0,1}) {
                num[o][0]=den; num[o][1]=u.s*v.c;
                num[o][2]=u.c*v.den; num[o][3]=u.s*v.s;
            }
        }
    }
};

// For the lower triangle, the unrounded Pauli multiplier is
// (left + right) t^wt(k) - 2 left t^(wt(i)+wt(j)). The unknown true
// power differs from each truncated power by at most 12/D.
struct Coefficients {
    I a[N][N]{};
    Coefficients() {
        I p[7] = {D};
        for (int i=1;i<=6;++i) p[i]=I(Wide(p[i-1])*t40/D);
        for (int i=1;i<=N;++i) for (int j=1;j<=i;++j) {
            int k=i^j, l=sign((k&7)&(j>>3)), r=sign((j&7)&(k>>3));
            a[i-1][j-1]=(l+r)*p[weight(k)]-2*l*p[weight(i)+weight(j)];
        }
    }
};
const Coefficients coeff;
struct Pair { I re=0, im=0; };
struct Matrix { Pair a[N][N]; };
void assemble(Matrix& m, const Node& n, const Point& x, const Point& y) {
    Wide f[2][64];
    for (int k=0;k<64;++k) {
        I e = moment(k,x,y);
        for (int o : {0,1}) f[o][k] = Wide(e)*n.num[o][sector(k)];
    }
    const Wide den=Wide(2)*S*S*n.den;
    for (int i=1;i<=N;++i) for (int j=1;j<=i;++j) {
        int k=i^j;
        I h=I((f[parity(i)][k]*coeff.a[i-1][j-1])/den);
        m.a[i-1][j-1] = (sector(k)==2) ? Pair{0,h} : Pair{h,0};
    }
}

// Floor square root by integer Newton iteration on 0 < x < 2^72.
I root(Wide x) {
    I a = residual;
    for (;;) {
        I b=(a+I(x/a))/2;
        if (b>=a) return a;
        a=b;
    }
}
bool small(Wide x) { return -residual <= x && x <= residual; }

// Propose L row by row. Each entry is accepted only after checking BOTH
// component residuals against the exact product on that entry. A failed
// proposal on a mixed coefficient requests subdivision, never acceptance.
bool certify(const Matrix& m) {
    constexpr I up = I(1) << 24; // 2^64 / D
    Pair L[N][N];
    for (int i=0;i<N;++i) for (int j=0;j<=i;++j) {
        Wide re=Wide(m.a[i][j].re-(i==j ? shift : 0))*up;
        Wide im=Wide(m.a[i][j].im)*up;
        for (int k=0;k<j;++k) {
            Pair x=L[i][k], y=L[j][k];
            re -= Wide(x.re)*y.re + Wide(x.im)*y.im;
            im -= Wide(x.im)*y.re - Wide(x.re)*y.im;
        }
        if (i==j) {
            if (im!=0 || re<=0 || re>=Wide(residual)*residual) return false;
            I a=root(re);
            if (a<=0 || !small(re-Wide(a)*a)) return false;
            L[i][j]={a,0};
        } else {
            I d=L[j][j].re;
            Wide a=re/d, b=im/d;
            if (!small(a) || !small(b)) return false;
            if (!small(re-a*d) || !small(im-b*d)) return false;
            L[i][j]={I(a),I(b)};
        }
    }
    return true;
}

struct Stats {
    I leaves=0, attempts=0, passed=0, depth=0, mass=0;
    void add(const Stats& w) {
        leaves+=w.leaves; attempts+=w.attempts; passed+=w.passed;
        depth=std::max(depth,w.depth); mass+=w.mass;
    }
    void print() const {
        std::cout << " leaves " << leaves << " pairs " << attempts
                  << " certified " << passed << " depth " << depth
                  << " mass " << mass << "/262144\n";
    }
};
struct Cover {
    Node n;
    Stats stats;
    std::map<Edge,bool> seen;
    Cover(int row,int col) : n(row,col) {}
    bool test(Point x, Point y) {
        if (x>y) std::swap(x,y);
        auto it=seen.try_emplace({x,y}, false);
        if (it.second) {
            Matrix m;
            assemble(m,n,x,y);
            it.first->second=certify(m);
            ++stats.attempts;
            if (it.first->second) ++stats.passed;
        }
        return it.first->second;
    }
    void visit(const Simplex& T,int depth) {
        require(depth<=18,"subdivision depth exceeded");
        I longest=0;
        int a=-1,b=-1;
        for (int i=0;i<4;++i) {
            require(test(T[i],T[i]),"vertex certificate failed");
            for (int j=0;j<i;++j) if (!test(T[i],T[j])) {
                I length=0;
                for (int k=0;k<4;++k) {
                    I h=T[i][k]-T[j][k]; length+=h*h;
                }
                require(length>0,"collapsed edge");
                if (length>longest) { longest=length; a=i; b=j; }
            }
        }
        if (a<0) {
            ++stats.leaves;
            stats.depth=std::max<I>(stats.depth,depth);
            stats.mass+=I(1)<<(18-depth);
            return;
        }
        Point mid{};
        for (int k=0;k<4;++k) {
            I sum=T[a][k]+T[b][k];
            require(sum%2==0,"nonintegral midpoint");
            mid[k]=sum/2;
        }
        for (int i : {a,b}) {
            Simplex half=T; half[i]=mid; visit(half,depth+1);
        }
    }
    Stats finish() {
        visit(start,0);
        require(stats.mass==(1<<18),"simplex coverage");
        return stats;
    }
};
void self_test() {
    Matrix m{};
    for (int i=0;i<N;++i) m.a[i][i].re=D;
    require(certify(m),"identity rejected");
    m.a[1][0].im=D;
    require(!certify(m),"singular complex matrix accepted");
    m.a[1][0].im=D/2;
    require(certify(m),"positive complex matrix rejected");
    m.a[N-1][N-1].re=shift;
    require(!certify(m),"zero shifted pivot accepted");
    require(moment(0,start[0],start[0])==2*S*S,"identity moment");
    require(moment(63,start[0],start[0])==2*S*S,"Y sector sign");
    require(root(123456789012345LL)==11111111,"integer square root");
    std::cout<<"Self-test passed.\n";
}
} // namespace

int main(int argc,char** argv) try {
    if (argc==2 && std::string(argv[1])=="--self-test") {
        self_test(); return 0;
    }
    require(argc==1, "usage: cover [--self-test]");
    require(polar[0]==10 && polar[rows-1]==100 && azimuth[0]==0 &&
            azimuth[cols]==100, "angle endpoints");
    Stats total;
    for (int i=0;i<rows;++i) {
        Stats band;
        for (int j=0;j<cols;++j) band.add(Cover(i,j).finish());
        std::cout << (i==0?"Cap ":"Band ") << i;
        band.print(); std::cout.flush();
        total.add(band);
    }
    require(total.mass==I(rows)*cols*(1<<18),"incomplete cover");
    std::cout<<rows*cols<<" nodes.";
    total.print();
    return 0;
} catch(const std::exception& e) {
    std::cerr << "Certificate failed: " << e.what() << '\n';
    return 1;
}
