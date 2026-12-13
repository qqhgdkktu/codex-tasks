// Necessary local conditions for the two extensions of the 38081 example.
// Enumerate CRT projective lines and reduce their index-M lattices exactly.
// The outputs are candidates. No arithmetic conclusion rests on floating point.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <string>
using I = std::int64_t;
using W = __int128_t;
struct Vec { I u,v; };
W dot(Vec a,Vec b){return W(a.u)*b.u+W(a.v)*b.v;}
I narrow(W x){
    if (x < -(W(1)<<62) || x >= (W(1)<<62)) throw std::overflow_error("coordinate");
    return I(x);
}
Vec shortest(Vec a, Vec b){
    // Lagrange reduction. Each step strictly shortens the longer vector.
    W aa=dot(a,a), bb=dot(b,b);
    for(;;) {
        if(aa>bb){std::swap(a,b);std::swap(aa,bb);}
        W d=dot(a,b);
        if(2*d<=aa && -2*d<=aa)return a;
        W m=(d>=0 ? (d+aa/2)/aa : -((-d+aa/2)/aa));
        b={narrow(b.u-m*a.u),narrow(b.v-m*a.v)};
        W next=dot(b,b);
        if(next>=bb || next==0) throw std::logic_error("descent");
        bb=next;
    }
}
const std::array<Vec,5> F={{{1,1},{8099,4370},{3040,667},{129584,15341},{637952,9425}}};
const std::array<Vec,4> beta={{{184,65},{65,184},{191,40},{40,191}}};
struct Test {
    I p;
    std::vector<unsigned char> pass;
    std::vector<Vec> choices;
    Test(I prime,Vec g,int count,I M):p(prime),pass(p*p,0){
        std::vector<unsigned char> sq(p,0),allow(p+1,1);
        for(I x=0;x<p;++x)sq[x*x%p]=1;
        for(I t=0;t<=p;++t){
            I x=t==p?1:t,y=t==p?0:1;
            I m=(g.u*(x*x-y*y)-2*g.v*x*y)%p;
            I n=(g.v*(x*x-y*y)+2*g.u*x*y)%p;
            for(int j=0;j<count;++j){
                I A=m*F[j].v%p, B=n*F[j].u%p;
                if(!sq[38081*(A*A+B*B)%p]){allow[t]=0;break;}
            }
        }
        // (u:v)=(t:1), or (1:0) for t=p. For an extra test only,
        // zero-zero is left in: physical primitivity is checked separately.
        pass[0]=1;
        for(I t=0;t<=p;++t)if(allow[t]){
            for(I k=1;k<p;++k){
                I u=t==p?k:t*k%p,v=t==p?0:k;
                pass[u*p+v]=1;
            }
            if(M!=0){
                I coef=M/p,inv=1;
                while(inv<p && inv*(coef%p)%p!=1)++inv;
                if(inv==p)throw std::logic_error("CRT");
                choices.push_back(t==p?Vec{0,p}:Vec{coef*((t*inv)%p),1});
            }
        }
    }
    bool accepts(Vec w) const{
        I x=w.u%p,y=w.v%p;
        if(x<0)x+=p;
        if(y<0)y+=p;
        return pass[x*p+y];
    }
};
struct Scan {
    Vec g;
    I M=1,total=0,under=0,other=0,keep=0;
    std::vector<Test> main,extra;
    Scan(Vec base,int count,const std::vector<I>& moduli):g(base) {
        for(I p:moduli) M=narrow(W(M)*p);
        if(M>1600000000000000000LL)throw std::overflow_error("modulus");
        for(I p:moduli)main.emplace_back(p,g,count,M);
        for(I q:{31,83,103,107,109,127,131,137,139,157,179,191,193,199,227,269,283,359,379,439,449,457,461,557,601,631})
            if(M%q)extra.emplace_back(q,g,count,0);
    }
    void visit(std::size_t level,I r,I P){
        if(level!=main.size()){
            for(Vec c:main[level].choices){
                I x=r+c.u;
                visit(level+1,x>=M?x-M:x,P*c.v);
            }
            return;
        }
        ++total;
        I Q=M/P;
        Vec w=shortest({Q,0},{I((W(r)*P)%Q),P});
        if(dot(w,w)>=M)return;
        ++under;
        for(const auto& f:extra)if(!f.accepts(w))return;
        ++other;
        if(std::gcd(w.u,w.v)!=1 || ((w.u+w.v)%2==0))return;
        for(const auto& f:main)if(!f.accepts(w))throw std::logic_error("bad lift");
        ++keep;
        std::cout<<"point "<<g.u<<" "<<g.v<<" "<<w.u<<" "<<w.v<<"\n";
    }
    void run(){
        I expected=1;
        std::cout<<"chart "<<g.u<<" "<<g.v<<" "<<M;
        for(auto& f:main){expected*=f.choices.size();std::cout<<" "<<f.p<<":"<<f.choices.size();}
        std::cout<<std::endl;
        visit(0,0,1);
        if(expected!=total)throw std::logic_error("incomplete product");
        std::cout<<"counts "<<total<<" "<<under<<" "<<other<<" "<<keep<<std::endl;
    }
};
int main(int argc,char**argv){
    if(argc!=3)return 2;
    int count=std::stoi(argv[1]),depth=std::stoi(argv[2]);
    std::vector<I> mod=count==4 ? std::vector<I>{157,83,179,103,139,137,199}
                               : std::vector<I>{31,157,139,359,137,131,601,557};
    if((count!=4 && count!=5)||depth<1||depth>int(mod.size()))return 2;
    mod.resize(depth);
    for(Vec g:beta)Scan(g,count,mod).run();
}
