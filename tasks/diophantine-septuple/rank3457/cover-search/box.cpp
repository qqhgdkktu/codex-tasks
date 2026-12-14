// Homogeneous quartic box search. C++17 and GMP C++ interface.
// Input: number of terms, then four exponents, F and six diagonal coefficients.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Run with assertions enabled.
#endif
using namespace std;
using U=uint64_t;
struct Term {array<int,4> e;array<mpz_class,7> c;};
vector<Term> form;
int H,K;
bool lifts;
int mod(int x,int p){int r=x%p;return r<0?r+p:r;}
struct Table{
    int p;
    double density;
    vector<int> inverse;
    vector<unsigned char> ok;
    vector<U> words;
    // index and normalizing unit for the pair (a,b)
    vector<int> index,factor;
    int tab(int j,int c,int d)const{return (j*p+c)*p+d;}
    int pairno(int a,int b)const{return a%p*p+mod(b,p);}
    Table(int q):p(q),inverse(p),ok((p+2)*p*p),index(p*p),factor(p*p){
        vector<int> sq(p);
        for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inverse[i]=j;
        for(int i=0;i<p;i++)sq[i*i%p]=1;
        vector<array<int,7>> coef(form.size());
        for(size_t t=0;t<form.size();++t)for(int i=0;i<7;i++)
            coef[t][i]=mpz_fdiv_ui(form[t].c[i].get_mpz_t(),p);
        int score=0;
        for(int j=0;j<p+2;j++){
            // (1,j), then (0,1), then (0,0)
            int a=j<p,b=j<p?j:j==p;
            for(int c=0;c<p;c++){
                int x[3]={a,b,c},powr[3][5];
                for(int l=0;l<3;l++){powr[l][0]=1;for(int e=1;e<=4;e++)powr[l][e]=powr[l][e-1]*x[l]%p;}
                int B[7][5]={};
                for(size_t t=0;t<form.size();t++){
                    auto e=form[t].e;
                    int val=powr[0][e[0]]*powr[1][e[1]]*powr[2][e[2]]%p;
                    for(int i=0;i<=(lifts?6:0);i++)B[i][e[3]]+=val*coef[t][i];
                }
                bool has=false;
                for(int d=0;d<p;d++){
                    auto value=[&](int i){
                        U w=B[i][4];for(int t=3;t>=0;t--)w=w*d+B[i][t];return w%p;
                    };
                    if(value(0))continue;
                    bool good=true;
                    if(lifts)for(int i=1;i<=6;++i)if(!sq[value(i)]){good=false;break;}
                    ok[tab(j,c,d)]=good;has|=good;
                }
                if(has)score+=j==p+1?1:p-1;
            }
        }
        density=double(score)/(p*p*p);
        for(int a=0;a<p;a++)for(int b=0;b<p;b++){
            int pair=a*p+b;
            index[pair]=a?b*inverse[a]%p:b?p:p+1;
            factor[pair]=a?inverse[a]:b?inverse[b]:1;
        }
    }
    void masks(){
        words.resize(size_t(p)*p*K);
        for(int z=0;z<p*p;z++){
            int row=index[z],scale=factor[z];
            vector<U> phase(p);
            for(int i=0;i<p;i++){
                int c=i*scale%p;
                for(int d=0;d<p;d++)if(ok[tab(row,c,d)]){phase[i]=1;break;}
            }
            // For a fixed starting c, place all 64 consecutive residues in a word.
            for(int k=1;k<64;k*=2){
                vector<U> v=phase;
                for(int i=0;i<p;i++)phase[i]|=v[(i+k)%p]<<k;
            }
            for(int k=0;k<K;k++)words[z*K+k]=phase[mod(64*k-H,p)];
        }
    }
};
vector<Table> primes;
U triples=0,checks=0,exact=0,solutions=0,diagpass=0;
void verify(int a,int b,int c,int d){
    if(!a&&!b&&(!c?d<=0:c<0))return;
    if(gcd(gcd(a,b),gcd(c,d))!=1)return;
    ++exact;
    array<mpz_class,7> vals{};
    array<int,4> x={a,b,c,d};
    for(const auto& t:form){
        mpz_class y=1;
        for(int i=0;i<4;i++)for(int j=0;j<t.e[i];j++)y*=x[i];
        for(int i=0;i<7;i++)vals[i]+=y*t.c[i];
    }
    if(vals[0]!=0)return;
    ++solutions;
    bool pass=true;
    for(int i=1;i<7;i++)pass&=mpz_perfect_square_p(vals[i].get_mpz_t())!=0;
    diagpass+=pass;
    cout<<"point "<<a<<" "<<b<<" "<<c<<" "<<d<<" diagonal "<<pass<<endl;
}
void fourth(int a,int b,int c){
    ++triples;
    const unsigned char* lookup[64];
    int scale[64];
    for(size_t i=0;i<primes.size();i++){
        auto& t=primes[i];int z=t.pairno(a,b);
        scale[i]=t.factor[z];
        lookup[i]=t.ok.data()+t.tab(t.index[z],mod(c*scale[i],t.p),0);
    }
    int p=primes[0].p;
    for(int y=0;y<p;y++)if(lookup[0][y]){
        int residue=y*primes[0].inverse[scale[0]]%p;
        for(int d=mod(H+residue,p)-H;d<=H;d+=p){
            ++checks;
            size_t i=1;
            for(;i<primes.size();i++)if(!lookup[i][mod(d*scale[i],primes[i].p)])break;
            if(i==primes.size())verify(a,b,c,d);
        }
    }
}
int main(int argc,char** argv){
    assert(argc==3);
    H=stoi(argv[1]);assert(H>0&&H<=100000);
    K=(2*H+64)/64;
    assert(string(argv[2])=="raw"||string(argv[2])=="lift");
    lifts=string(argv[2])=="lift";
    int n;cin>>n;assert(n>0&&n<=35);
    form.resize(n);
    for(auto& t:form){
        for(int& i:t.e){cin>>i;assert(i>=0&&i<=4);}
        assert(accumulate(t.e.begin(),t.e.end(),0)==4);
        for(auto& x:t.c)cin>>x;
        assert(cin);
    }
    for(int p:{3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131})
        primes.emplace_back(p);
    sort(primes.begin(),primes.end(),[](auto& a,auto& b){return a.density<b.density;});
    const int count=lifts?16:26;
    primes.erase(primes.begin()+count,primes.end());
    cout<<"height "<<H<<" mode "<<argv[2]<<" primes";
    for(auto& t:primes){cout<<" "<<t.p<<"/"<<int(t.density*1000);t.masks();}
    cout<<endl;
    int cap=2*H+1;
    U lastmask=cap%64?((U(1)<<(cap%64))-1):~U(0);
    for(int a=0;a<=H;++a)for(int b=a?-H:0;b<=H;++b){
        const U* w[32];
        for(int i=0;i<count;++i){
            auto& t=primes[i];w[i]=t.words.data()+t.pairno(a,b)*K;
        }
        for(int k=0;k<K;k++){
            U x=w[0][k]&w[1][k]&w[2][k]&w[3][k];
            if(!x)continue;
            x&=w[4][k]&w[5][k]&w[6][k]&w[7][k];
            if(!x)continue;
            x&=w[8][k]&w[9][k]&w[10][k]&w[11][k];
            if(!x)continue;
            x&=w[12][k]&w[13][k]&w[14][k]&w[15][k];
            for(int i=16;x && i<count;++i)x&=w[i][k];
            if(k==K-1)x&=lastmask;
            while(x){
                int c=64*k+__builtin_ctzll(x)-H;
                fourth(a,b,c);
                x&=x-1;
            }
        }
    }
    cout<<"prefixes "<<triples<<" fourth_tests "<<checks<<" exact "<<exact<<" quartic_zeros "<<solutions<<" diagonal_pass "<<diagpass<<endl;
    return 0;
}
