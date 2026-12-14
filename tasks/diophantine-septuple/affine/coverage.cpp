// Second check of grid coverage only. Rank and torsion are verified separately.
// Certificates are matched by exact common square division, with either sign.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

constexpr int D = 80;
constexpr int B = D*D;
using Row = std::bitset<2*B+1>;
static Row table[2*B+1], certified[2*B+1];
static int chosen[7], products[21];
static std::uint64_t total = 0, live = 0;

static std::uint64_t binom(int n,int k) {
    std::uint64_t c = 1;
    for (int j=1; j<=k; ++j) c=c*(n-j+1)/j;
    return c;
}

static void visit(int r,int used,const std::vector<int>& tail,int start) {
    if (r==7) {++total; ++live; return;}
    for (int i=start; i<=int(tail.size())-(7-r); ++i) {
        int x=tail[i], n=used;
        bool reject=false;
        for (int j=0; j<r && !reject; ++j) {
            const int a=B+x*chosen[j];
            for (int k=0; k<n; ++k)
                if (table[a].test(products[k])) {reject=true; break;}
            products[n++]=a;
        }
        if (reject) total+=binom(int(tail.size())-i-1,6-r);
        else {chosen[r]=x; visit(r+1,n,tail,i+1);}
    }
}

int main(int argc,char** argv) {
    if (argc!=2) throw std::runtime_error("Specify pairs.csv");
    std::ifstream src(argv[1]);
    std::string header;
    std::getline(src,header);
    if (header!="a,b") throw std::runtime_error("header");
    char sep;
    int a,b,count=0;
    while (src>>a>>sep>>b) {
        if (sep!=',' || !a || !b || a>=b || a < -B || b>B)
            throw std::runtime_error("pair");
        certified[B+a].set(B+b);
        ++count;
    }
    if (!src.eof() || count!=22338) throw std::runtime_error("row count");
    std::vector<int> possible;
    for (int t=-B; t<=B; ++t) if (t) {
        for (int i=1; i<=D; ++i) if (t%i==0 && std::abs(t/i)<=D) {
            possible.push_back(t); break;
        }
    }
    for (int x:possible) for (int y:possible) if (x<y) {
        for (int i=1; i*i<=std::min(std::abs(x),std::abs(y)); ++i) {
            int k=i*i;
            if (x%k==0 && y%k==0 && certified[B+x/k].test(B+y/k)) {
                table[B+x].set(B+y);
                table[B+y].set(B+x);
                break;
            }
        }
    }
    // Partition by maximum positive entry, with zero used when all are negative.
    // These are disjoint families. No symmetry factor is applied.
    for (int m=0; m<=D; ++m) {
        std::vector<int> tail;
        for (int t=m-D; t<m; ++t) if (t) tail.push_back(t);
        std::sort(tail.begin(),tail.end(),[](int u,int v){
            return std::make_pair(std::abs(u),u)<std::make_pair(std::abs(v),v);
        });
        chosen[0]=m;
        visit(m?1:0,0,tail,0);
    }
    std::cout << total << " signed sets, " << live << " surviving sets\n";
    return (live || total!=8*binom(80,7)) ? 1 : 0;
}
