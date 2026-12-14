// Gaussian enumeration of h=m/n with m^2+n^2=D*k^2 followed by B^2/h testing.
// Output contains only the orientations for which the second membership holds.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using Int = std::int64_t;
using Wide = __uint128_t;
using Pair = std::pair<Int,Int>;
using Store = std::vector<Pair>;

Int sqfree(Int n) {
    for (Int p=2;p*p<=n;++p)
        while(n%(p*p)==0)n/=p*p;
    return n;
}
Int floorroot(Int n) {
    Int v=std::sqrt((long double)n);
    while (v*v>n) --v;
    while ((v+1)*(v+1)<=n)++v;
    return v;
}
Store slopes(Int D, Int cap){
    // Every primitive Gaussian integer of norm D*k^2 is a unit times a
    // Gaussian integer of norm D times a square. Moduli ignore conjugation.
    Store out;
    Int bound=floorroot(2*cap*cap/D);
    for(Int r=0;2*r*r<=D;++r) {
        Int s=floorroot(D-r*r);
        if(s*s+r*r!=D)continue;
        for(Int u=1;u*u<=bound;++u) for(Int v=0;v*v+u*u<=bound;++v) {
            if(((u+v)&1)==0 || std::gcd(u,v)!=1)continue;
            Int re=u*u-v*v,im=2*u*v;
            Int m=std::abs(s*re-r*im),n=std::abs(r*re+s*im);
            if(!m || !n || m>cap || n>cap || std::gcd(m,n)!=1)continue;
            out.emplace_back(m,n);
            out.emplace_back(n,m);
        }
    }
    std::sort(out.begin(),out.end());
    out.erase(std::unique(out.begin(),out.end()),out.end());
    return out;
}
bool square(Wide n) {
    if(n==0)return true;
    // Keep an exact final decision even if the floating seed rounded.
    Wide r=(Wide)std::sqrt((long double)n);
    while(r*r>n)--r;
    while((r+1)*(r+1)<=n)++r;
    return r*r==n;
}
int main(int argc,char**argv){
    if(argc!=4 && argc!=5){std::cerr<<"usage: bucket height_B height_h one_D_or_zero [exclude_B_through]\n";return 2;}
    Int B=std::stoll(argv[1]),H=std::stoll(argv[2]),only=std::stoll(argv[3]);
    Int lower=(argc==5 ? std::stoll(argv[4]) : 1);
    if(B<2 || B>2500 || H<B || H>10000000 || only<0 || only>12500000 || lower<1 || lower>=B)return 2;
    std::map<Int,Store> starts;
    // B>1. Simultaneous reciprocation accounts for 0<B<1.
    for(Int p=lower+1;p<=B;++p)for(Int q=1;q<p;++q)if(std::gcd(p,q)==1){
        Int D=sqfree(p*p+q*q);
        if(!only || D==only)starts[D].emplace_back(p,q);
    }
    if(starts.empty()) return 3;
    // Reject residues that cannot be squares. All accepted products are exact.
    constexpr int mod=64*3*5*7;
    bool ok[mod]={};
    for (int i=0;i<mod;i++)ok[i*i%mod]=true;
    Int count=0,pairs=0,passed=0;
    for(const auto &[D,bs]:starts) {
        auto vec=slopes(D,H);
        count+=vec.size();
        Store residue;
        for(auto [m,n]:vec)residue.emplace_back(m*m%mod,n*n%mod);
        for(auto [p,q]:bs) {
            Wide A=Wide(D)*p*p*p*p,C=Wide(D)*q*q*q*q;
            Int a=A%mod,c=C%mod;
            pairs+=vec.size();
            std::cout<<"B "<<D<<" "<<p<<" "<<q<<" "<<vec.size()<<"\n";
            for(std::size_t j=0;j<vec.size();++j) {
                auto [x,y]=residue[j];
                if(!ok[(a*y+c*x)%mod])continue;
                auto [m,n]=vec[j];
                if(m==p && n==q)continue;
                Wide val=(Wide)A*n*n+(Wide)C*m*m;
                if(square(val)){
                    ++passed;
                    std::cout<<"h "<<m<<" "<<n<<"\n";
                }
            }
        }
    }
    std::cerr<<"classes "<<starts.size()<<", slopes "<<count<<", pairs "<<pairs
             <<", nonidentity matches "<<passed<<"\n";
}
