// Independent reconstruction of every edge, followed by clique recursion.
// Input from pairs.py. Uses GMP C library. No reliance on the Python sieve.
// A rational n/d is a square iff n*d is a nonnegative integer square, d>0.
#include <gmp.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using u64=uint64_t;
struct Value {
    mpz_t a,b; // positive magnitude
    unsigned ac[3],bc[3];
    Value(){mpz_inits(a,b,nullptr);}
    ~Value(){mpz_clears(a,b,nullptr);}
};
constexpr unsigned mod[3]={64*3*5*7*11,13*17*19*23,29*31*37};
array<vector<uint8_t>,3> ok;
bool test(const Value &x,const Value &y,bool neg,mpz_t z,mpz_t d) {
    for(int k=0;k<3;k++){
        unsigned m=mod[k];
        unsigned u=u64(x.ac[k])*y.ac[k]%m;
        unsigned v=u64(x.bc[k])*y.bc[k]%m;
        if(!ok[k][(v+(neg?m-u:u))*u64(v)%m])return false;
    }
    mpz_mul(d,x.b,y.b);
    mpz_set(z,d);
    if(neg)mpz_submul(z,x.a,y.a);else mpz_addmul(z,x.a,y.a);
    if(mpz_sgn(z)<0)return false;
    mpz_mul(z,z,d);
    return mpz_perfect_square_p(z);
}
vector<vector<int>> edges;
u64 counts[8]={};
void visit(const vector<int>& possible,int k) {
    counts[k]+=possible.size();
    if(k==7)return;
    for(size_t t=0;t<possible.size();++t){
        const auto &adj=edges[possible[t]];
        vector<int> common;
        set_intersection(possible.begin(),possible.begin()+t,adj.begin(),adj.end(),back_inserter(common));
        if(!common.empty())visit(common,k+1);
    }
}
int main(){
    for(int k=0;k<3;k++){
        ok[k].resize(mod[k]);
        for(u64 i=0;i<mod[k];i++)ok[k][i*i%mod[k]]=1;
    }
    ifstream vf("vertices.txt"); vector<string> rows; string s;
    while(getline(vf,s))rows.push_back(s);
    if(rows.empty()||rows.size()%2)throw runtime_error("invalid signed universe");
    int n=int(rows.size()/2); vector<Value> v(n);edges.resize(2*n);
    mpz_t z,d;mpz_inits(z,d,nullptr);
    for(int i=0;i<n;++i){
        auto &x=v[i];
        if(gmp_sscanf(rows[2*i].c_str(),"%Zd %Zd",x.a,x.b)!=2 ||
            gmp_sscanf(rows[2*i+1].c_str(),"%Zd %Zd",z,d)!=2 ||
            mpz_sgn(x.a)<=0 || mpz_sgn(x.b)<=0 || mpz_cmp(x.b,d) ||
            mpz_cmpabs(x.a,z)||mpz_sgn(z)>=0)throw runtime_error("bad pair");
        mpz_gcd(z,x.a,x.b);
        if(mpz_cmp_ui(z,1))throw runtime_error("not reduced");
        if(i){mpz_mul(z,x.a,v[i-1].b);mpz_mul(d,x.b,v[i-1].a);
              if(mpz_cmp(z,d)<=0)throw runtime_error("not sorted");}
        for(int k=0;k<3;k++){
            x.ac[k]=mpz_fdiv_ui(x.a,mod[k]);x.bc[k]=mpz_fdiv_ui(x.b,mod[k]);
        }
    }
    ifstream ef("edges.txt");
    for(int i=0;i<n;i++){
        for(int j=0;j<=i;j++)for(int sgn=(i==j);sgn<=1;sgn++){
            if(!test(v[i],v[j],sgn,z,d))continue;
            if(i==j)edges[2*i+1].push_back(2*i);
            else for(int t=0;t<2;t++)edges[2*i+t].push_back(2*j+(sgn^t));
        }
        for(int t=2*i;t<=2*i+1;t++){
            auto &a=edges[t];sort(a.begin(),a.end());
            for(int r:a){
                int f,g;
                if(!(ef>>f>>g)||f!=t||g!=r)throw runtime_error("edge mismatch");
            }
        }
    }
    if(ef>>s)throw runtime_error("excess data");
    mpz_clears(z,d,nullptr);
    cout<<"edge lists agree, signed pairs "<<u64(n)*(2*n-1)<<endl;
    counts[1]=2*n;
    for(auto &a:edges)visit(a,2);
    for(int k=1;k<=7;k++)cout<<k<<" "<<counts[k]<<endl;
}
