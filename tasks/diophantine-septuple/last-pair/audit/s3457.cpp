// Independent S3457 numerator audit. C++17 with unsigned __int128.
// The companion Python driver supplies exact numerator/denominator pairs.
// Only the check-prime order and the three prime sets follow the main run.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Enable assertions for this verification.
#endif

using namespace std;
using U = uint64_t;
using Wide = __uint128_t;
using Tuple = vector<pair<string,string>>;
const vector<int> mandatory{11,13,31,37,59,73,239};
const vector<int> choices{229,359,307,397,571,599};
const vector<int> checks{103,71,199,191,151,109,107,43,41,29,293,181,173,149,139,131,127,113};

string decimal(Wide n) {
    string s;
    do { s += char('0' + n % 10); n /= 10; } while (n);
    reverse(s.begin(),s.end());
    return s;
}

int reduce(const string& s, int p) {
    int a=0;
    for (size_t i=(s[0]=='-');i<s.size();++i) {
        assert('0'<=s[i] && s[i]<='9');
        a=(10*a+s[i]-'0')%p;
    }
    return s[0]=='-' ? (p-a)%p : a;
}

int inv(int t, int p) {
    for (int i=1;i<p;++i) if (t*i%p==1) return i;
    assert(false);
    return 0;
}

struct Local {
    int p;
    vector<int> slopes;
    vector<uint8_t> good;
    int a=0,b=0;
    U hits=0;
    Local(int q,const Tuple& base): p(q),good(q*q) {
        assert(p>5 && p<600);
        for (int i=2;i*i<=p;++i) assert(p%i);
        vector<uint8_t> squares(p);
        for(int i=0;i<p;++i) squares[i*i%p]=1;
        vector<pair<int,int>> coeff;
        for (const auto& entry:base) {
            // If 1 + (N/D) x is a square, so is
            // (5D)^2 (r-s)^2 + (5D)(36N) rs, an integer.
            int e=5*reduce(entry.second,p)%p, f=36*reduce(entry.first,p)%p;
            assert(e);
            coeff.emplace_back(e*e%p,e*f%p);
        }
        // Direct homogeneous evaluation on the whole affine grid.
        // Exclude the origin, which is not a primitive projective point.
        for(int r=0;r<p;++r) for(int s=0;s<p;++s) {
            if (!(r||s)) continue;
            bool ok=true;
            for (auto [u,v]:coeff)
                if(!squares[(u*(r-s)*(r-s)+v*r*s)%p]) { ok=false; break; }
            good[p*r+s]=ok;
        }
        for(int z=1;z<p;++z) {
            assert(good[z] && good[z*p]);
            if(good[p+z]) slopes.push_back(z);
        }
        for(int r=1;r<p;++r) for(int s=1;s<p;++s)
            assert(good[p*r+s]==good[p*s+r] && good[p*r+s]==good[p+(s*inv(r,p))%p]);
        cout<<"mod "<<p<<" nonaxis "<<slopes.size();
        for(int t:slopes) cout<<" "<<t;
        cout<<"\n";
    }
    bool check(U d,U h,bool negative) const {
        int x=a*int(d%p)%p;
        int y=b*int(h%p)%p;
        if(negative && y) y=p-y;
        return good[p*x+y];
    }
};

struct Search {
    vector<Local> construction,tests;
    Wide P=1,A=1,B=1;
    U R=1;
    vector<vector<U>> digits;
    map<pair<string,string>,U> survivors;
    U orientations=0,crt=0,endpoints=0,extra=0,shorts=0,passing=0;
    bool control;
    Search(const Tuple& base,bool ctl): control(ctl) {
        vector<int> mods;
        if(!control) mods=mandatory;
        mods.insert(mods.end(),choices.begin(),choices.begin()+(control?3:6));
        set<int> seen;
        U leaves=1;
        for (int p:mods) {
            assert(seen.insert(p).second);
            construction.emplace_back(p,base);
            if(!control && construction.size()<=mandatory.size())
                assert(construction.back().slopes.empty());
            leaves*=2+construction.back().slopes.size();
            P*=p;
        }
        if(!control) leaves/=2;
        for (int p:checks) {
            assert(seen.insert(p).second);
            tests.emplace_back(p,base);
        }
        assert(P<(Wide(1)<<90));
        cout<<"P "<<decimal(P)<<" bound "<<decimal(P/10)<<" expected "<<leaves<<endl;
        layouts(0,1,1,1,{});
        assert(crt==leaves);
        cout<<"layouts "<<orientations<<" crt "<<crt<<" endpoints "<<endpoints
            <<" euclidean "<<endpoints-extra<<" short "<<shorts<<"\n";
        for(const auto& t:tests) cout<<"after "<<t.p<<" "<<t.hits<<"\n";
        cout<<"survivors "<<passing<<" reduced_parameters "<<survivors.size()<<"\n";
        for(const auto& [v,n]:survivors) cout<<"parameter "<<v.first<<" "<<v.second<<" "<<n<<"\n";
    }

    // Decide which primes divide r, divide s or specify a unit slope.
    // Compute the CRT only at the end, using orthogonal idempotents.
    void layouts(size_t k,Wide a,Wide b,U m,vector<int> free) {
        if(k<construction.size()) {
            int p=construction[k].p;
            layouts(k+1,a*p,b,m,free);
            if(control || k>0) layouts(k+1,a,b*p,m,free);
            if(!construction[k].slopes.empty()) {
                free.push_back(int(k));
                layouts(k+1,a,b,m*p,free);
            }
            return;
        }
        ++orientations;
        A=a; B=b; R=m;
        assert(A*B*R==P && R<(U(1)<<52));
        for (auto& t:tests) { t.a=int(A%t.p); t.b=int(B%t.p); }
        digits.clear();
        for (int h:free) {
            const auto& c=construction[h];
            int p=c.p;
            U cofactor=R/p;
            U idempotent=cofactor*inv(int(cofactor%p),p);
            assert(idempotent%p==1 && idempotent%cofactor==0);
            int scale=int(A%p)*inv(int(B%p),p)%p;
            vector<U> parts;
            for(int t:c.slopes) parts.push_back(idempotent*(scale*t%p)%R);
            digits.push_back(parts);
        }
        combine(0,0);
    }

    void combine(size_t k,U sum) {
        if(k<digits.size()) {
            for(U term:digits[k]) combine(k+1,sum+term);
            return;
        }
        ++crt;
        if(R>1) farey(sum%R);
    }

    // The target has i=d>0 and j=+h or -h. Work with the endpoints
    // of the Stern-Brocot interval containing w/R. Each accelerated
    // step skips only mediants with 2*d*h >= R. See the audit note.
    void farey(U w) {
        assert(0<w && w<R);
        U l=1,u=1,L=w,H=R-w;
        endpoint(l,L,false);
        endpoint(u,H,true);
        extra+=(L<H);  // the rejected initial 1/1 when w/R < 1/2
        while(L!=H) {
            if(L>H) {
                U k=L/H;
                l+=k*u;
                L-=k*H;
                if(!L) break;
                endpoint(l,L,false);
            } else {
                U k=H/L;
                u+=k*l;
                H-=k*L;
                if(!H) break;
                endpoint(u,H,true);
            }
        }
        assert((L==H && L==1 && l+u==R) ||
               (!L && H==1 && l==R) || (!H && L==1 && u==R));
    }

    void endpoint(U d,U h,bool negative) {
        ++endpoints;
        if(2*Wide(d)*h>=R) return;
        ++shorts;
        if(!negative && A*d==B*h) return;
        for(auto& test:tests) {
            if(!test.check(d,h,negative)) return;
            ++test.hits;
        }
        ++passing;
        Wide r=A*d,s=B*h;
        Wide x=r,y=s;
        while(y) { Wide z=x%y; x=y; y=z; }
        ++survivors[{(negative?"-":"")+decimal(r/x),decimal(s/x)}];
    }
};

int main(int argc,char** argv) {
    assert(argc==1 || (argc==2 && string(argv[1])=="control"));
    Tuple t;
    for(int i=0;i<6;++i) {
        string x,y;
        if(!(cin>>x>>y)) return 1;
        if(argc==2 && x=="-27" && y=="20") continue;
        t.emplace_back(x,y);
    }
    assert(t.size()==(argc==1?6:5));
    Search run(t,argc==2);
}
