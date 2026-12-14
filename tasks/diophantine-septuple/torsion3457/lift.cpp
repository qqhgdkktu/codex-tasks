// S3457. Verify or generate a residue certificate for h additional squares.
// Standard C++17. Test primes are at most 2,000,000. No big integer library.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
using Z = int64_t;
using Row = pair<int,int>;
const int cap = 2000000;
void check(bool b) { if (!b) throw runtime_error("invalid input or failed check"); }
bool prime(int p){
    if (p<2) return false;
    for(int i=2;i<=p/i;++i) if(p%i==0) return false;
    return true;
}
struct Point { int x=-1,y=0; };
struct Fiber {
    int p;
    Point P, S;
    array<Point,3> D;
    int mod(Z n) const { int a=int(n%p);return a<0?a+p:a; }
    int power(int a,int n) const {
        int b=1;
        for(;n;n>>=1,a=int(Z(a)*a%p)) if(n&1)b=int(Z(a)*b%p);
        return b;
    }
    Point add(Point u,Point v) const {
        if(u.x<0)return v;
        if(v.x<0)return u;
        int n,d;
        if(u.x==v.x){
            if(mod(u.y+v.y)==0)return {};
            n=mod(3LL*u.x*u.x+1202LL*u.x-4469256);
            d=mod(2*u.y);
        } else {
            n=mod(u.y-v.y);
            d=mod(u.x-v.x);
        }
        check(d!=0);
        int m=mod(Z(n)*power(d,p-2));
        int x=mod(Z(m)*m-601-u.x-v.x);
        return {x,mod(Z(m)*(u.x-x)-u.y)};
    }
    Point mul(int n,Point a)const{
        Point b;
        while(n){
            if(n&1)b=add(a,b);
            n>>=1;
            if(n)a=add(a,a);
        }
        return b;
    }
    explicit Fiber(int q,int r):p(q){
        check(13<=p && p<=cap && prime(p) && r>0 && r<=2*cap);
        P={0,53460%p};
        S={1296%p,15876%p};
        check(mul(r,P).x<0 && mul(3,S).x<0);
        D[0]=mul(5,P);
        D[1]=add(D[0],S);
        D[2]=add(D[1],S);
    }
    bool edge(Point a,Point b) const {
        int v;
        if(a.x<0 || b.x<0) v=a.x<0 ? (b.x<0 ? 1 : b.x) : a.x;
        else v=mod(1485LL*1485+Z(a.x)*b.x);
        return power(v,(p-1)/2)!=p-1;
    }
    int keep(Point t,int bits)const{
        for(int k=0;k<3;++k) if((bits>>k&1) && !edge(t,D[k]))bits^=1<<k;
        return bits;
    }
};
int countbits(int bits) { return (bits&1)+((bits>>1)&1)+((bits>>2)&1); }
const vector<Row> seed={{13,6},{17,4},{19,12},{23,12},{73,12},{103,4},{199,3},{211,12},{337,6}};
void base(){
    for(int m=1;m<12;m+=2)for(int j=0;j<3;++j){
        int bits=7;
        for(auto [p,r]:seed){
            check(12%r==0);
            Fiber E(p,r);
            bits=E.keep(E.add(E.mul(m,E.P),E.mul(j,E.S)),bits);
        }
        int expected=0;
        if((m==1 || m==11) && j==0)expected=7;
        if(m==5)expected=7^(1<<j);
        if(m==7)expected=7^(1<<((3-j)%3));
        check(bits==expected);
    }
}
struct Lift {
    int h,q;
    vector<array<int,4>> left;
    vector<int> active;
    Lift(int h_,int q_):h(h_),q(q_),left(q){
        check(1<=h && h<=3 && prime(q) && q<=100000);
        for(int i=1;i<q;++i) {
            left[i]={7,h<3?6:0,h<3?5:0,h<3?3:0};
            active.push_back(i);
        }
    }
    // M is the modulus already proved. Only its residue modulo r is needed.
    bool apply(int p,int r,int M){
        check(Z(M)*q%r==0);
        Fiber E(p,r);
        Point step=E.mul(M,E.P),offset;
        int prev=0;
        bool useful=false;
        size_t size=0;
        for(int i:active){
            offset=E.add(offset,i-prev==1?step:E.mul(i-prev,step));
            prev=i;
            bool remains=false;
            for(int j=0;j<4;++j){
                int& bits=left[i][j];
                if(!bits)continue;
                int now=E.keep(E.add(offset,j?E.D[j-1]:E.P),bits);
                if(countbits(now)<h)now=0;
                if(now!=bits)useful=true;
                bits=now;
                if(bits)remains=true;
            }
            if(remains)active[size++]=i;
        }
        active.resize(size);
        return useful;
    }
};
void replay(istream& in){
    int h,steps;
    check(bool(in>>h>>steps) && steps>0 && steps<=10000 && 1<=h && h<=3);
    vector<int> factors={12};
    set<int> primes;
    int tests=0;
    for(int z=0;z<steps;++z){
        int q,n;
        check(bool(in>>q>>n) && q>=2 && q<=100000 && n>0 && n<=2000);
        Lift lift(h,q);
        for(int k=0;k<n;++k){
            int p,r;
            check(bool(in>>p>>r) && r>0 && r<=2*cap);
            int M=1;
            for(int f:factors)M=int(Z(M)*f%r);
            check(lift.apply(p,r,M));
            primes.insert(p);
            ++tests;
        }
        check(lift.active.empty());
        factors.push_back(q);
    }
    string extra;
    check(!(in>>extra));
    cout<<"h="<<h<<" steps="<<steps<<" tests="<<tests<<" test_primes="<<primes.size()
        <<" largest_test_prime="<<*primes.rbegin()<<"\n";
}
void generate(int h,int bound,int maxq,istream& in){
    struct Record {int p,r,M;};
    vector<Record> data;
    int p,r;
    while(in>>p>>r){
        check(r>=1 && r<=2*cap && p>=13 && p<=cap);
        if(p<=bound)data.push_back({p,r,12%r});
    }
    vector<pair<int,vector<Row>>> rows;
    set<int> blocked;
    for(;;) {
        map<int,vector<int>> candidates;
        for(int i=0;i<int(data.size());++i){
            auto a=data[i];
            int q=a.r/gcd(a.r,a.M);
            if(q>1 && q<=maxq && !blocked.count(q)) candidates[q].push_back(i);
        }
        vector<int> factors;
        for(auto& [q,indices]:candidates){
            if(!prime(q))continue;
            Lift lift(h,q);
            vector<Row> tests;
            for(int i:indices){
                auto a=data[i];
                if(lift.apply(a.p,a.r,a.M))tests.emplace_back(a.p,a.r);
                if(lift.active.empty())break;
            }
            if(lift.active.empty()){
                rows.emplace_back(q,tests);
                factors.push_back(q);
            } else blocked.insert(q);
        }
        if(factors.empty())break;
        for(auto& a:data)for(int q:factors)a.M=int(Z(a.M)*q%a.r);
        // Distinct primes successful for the old modulus are simultaneous.
        // On replay, i runs through a permutation of the same nonzero residues.
        blocked.clear();
    }
    cout<<h<<" "<<rows.size()<<"\n";
    for(auto& [q,row]:rows){
        cout<<q<<" "<<row.size();
        for(auto [a,b]:row)cout<<" "<<a<<" "<<b;
        cout<<"\n";
    }
}
int main(int argc,char** argv){
    try{
        base();
        if(argc==5 && string(argv[1])=="generate"){
            generate(stoi(argv[2]),stoi(argv[3]),stoi(argv[4]),cin);
        }else{
            check(argc==2);
            ifstream f(argv[1]);
            replay(f);
        }
    }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
