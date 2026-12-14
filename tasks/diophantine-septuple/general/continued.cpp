// Independent replay using incremental lattice updates and continued fractions.
// Compile as C++17. Inputs: number of slopes (4/5), number of main primes.
#include <cstdint>
#include <numeric>
#include <iostream>
#include <vector>
#include <string>
#include <stdexcept>
using Z=std::int64_t;
using Wide=__int128_t;
Z red(Z x,Z p){x%=p;return x<0?x+p:x;}
Z powmod(Z n,Z k,Z p){
    n=red(n,p); Z v=1;
    for(;k;k/=2,n=n*n%p)if(k%2)v=v*n%p;
    return v;
}
struct Local{
    int p;
    std::vector<int> lines,inv;
    std::vector<bool> valid;
    Local(int p,int a,int b,int count):p(p),inv(p),valid(p+1,false){
        const Z D=38081;
        const Z num[]={1,8099,3040,8099LL*3040,79744LL*184};
        const Z den[]={1,4370,667,4370LL*667,3335LL*65};
        for(int i=1;i<p;++i)inv[i]=powmod(i,p-2,p);
        for(Z t=0;t<=p;++t){
            Z h=t==p?1:t*t-1,k=t==p?0:2*t;
            Z m=(a*h-b*k)%p,n=(a*k+b*h)%p;
            bool ok=true;
            for(int j=0;j<count;++j){
                Z r=m*den[j]%p,s=n*num[j]%p;
                if(powmod(D*(r*r+s*s),(p-1)/2,p)==p-1){ok=false;break;}
            }
            if(ok){lines.push_back(int(t));valid[t]=true;}
        }
    }
    bool test(Z u,Z v)const{
        int x=red(u,p),y=red(v,p);
        if(y==0)return x==0||valid[p];
        return valid[x*inv[y]%p];
    }
};
struct Run{
    Z a,b,L=1,total=0,under=0,finals=0;
    std::vector<Local> main,sieve;
    void consider(Z u,Z v){
        ++under;
        if(!((u^v)&1))return;
        for(auto& q:sieve)if(!q.test(u,v))return;
        if(std::gcd(u,v)!=1)return;
        ++finals;
        if(u<0||(u==0 && v<0)){u=-u;v=-v;}
        std::cout<<"w "<<a<<" "<<b<<" "<<u<<" "<<v<<"\n";
    }
    // Search a line represented by (Q z + R k, P k), with Q P = L.
    void check(Z P,Z Q,Z R){
        ++total;
        if(Wide(Q)*Q<L){consider(Q,0);return;}
        Z prev=Q,r=R,v0=0,v=P;
        while(Wide(v)*v<L){
            if(Wide(r)*r+Wide(v)*v<L){consider(r,v);return;}
            if(!r)return;
            Z m=prev/r;
            Z next=prev%r;
            // Consecutive denominators have opposite signs until termination.
            Z w=v0-m*v;
            prev=r;r=next;v0=v;v=w;
        }
    }
    void visit(size_t i,Z P,Z Q,Z R){
        if(i==main.size()){check(P,Q,R);return;}
        auto& f=main[i];
        Z p=f.p,inv=f.inv[Q%p],x=P%p,y=R%p;
        if(!inv)throw std::logic_error("inconsistent product");
        for(Z t:f.lines){
            if(t==p)visit(i+1,P*p,Q,(R*p)%Q);
            else visit(i+1,P,Q*p,R+Q*red((t*x-y)*inv,p));
        }
    }
    Run(int a,int b,int count,const std::vector<int>& primes):a(a),b(b){
        for(int p:primes){main.emplace_back(p,a,b,count);L*=p;}
        for(int p:{631,601,557,461,457,449,439,379,359,283,269,227,199,193,191,179,157,139,137,131,127,109,107,103,83,31})
            if(L%p)sieve.emplace_back(p,a,b,count);
        visit(0,1,1,0);
        std::cout<<"result "<<a<<" "<<b<<" "<<L<<" "<<total<<" "<<under<<" "<<finals<<std::endl;
    }
};
int main(int argc,char**argv){
    if(argc!=3)return 2;
    int c=std::stoi(argv[1]),d=std::stoi(argv[2]);
    std::vector<int> ps=c==4?std::vector<int>{157,83,179,103,139,137,199}:std::vector<int>{31,157,139,359,137,131,601,557};
    if((c!=4&&c!=5)||d<1||d>int(ps.size()))return 2;
    ps.resize(d);
    for(int a:{184,65,191,40})for(int b=1;b<=195;++b)
        if(a*a+b*b==38081)Run(a,b,c,ps);
}
