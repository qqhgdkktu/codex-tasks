#include <limits>
#include <cstdio>
#include <cmath>
#include <complex>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <cfenv>
#include <chrono>
#include <cstring>
using z=std::complex<double>;
using std::conj;
using std::array;
using V=array<z,8>;
using M=array<V,8>;
using T=array<M,8>;
extern "C" void zheev_(char*, char*,int *, z*, int*, double*, z*, int*, double*, int*);
constexpr double alpha=.8, h=.14759481438474972, eta=1e-8, shift=.0001;
using R=array<double,8>;
int worstDepth=0;
long long splits=0,passed=0,tests=0;
double minrho=1000,max_norm=0;
auto start=std::chrono::steady_clock::now();
double timer(){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
#define rep(i) for(int i=0;i<8;i++)
void req(bool b,const char*s){if(!b){printf("FAIL %s\n",s);fflush(stdout);std::abort();}}
M adj(const M&A){
    M B;
    rep(i)rep(j)B[i][j]=conj(A[j][i]);
    return B;
}
M mul(const M&A,const M&B){
    M C{};
    rep(i)rep(k)rep(j) C[i][j]+=A[i][k]*B[k][j];
    return C;
}
double n2(const M&A){double s=0;rep(i)rep(j)s+=norm(A[i][j]);return s;}
double n2(const T&A){double s=0;rep(i)s+=n2(A[i]);return s;}
void eig(const M&A, R&d, M&P, bool audit){
    M W;
    rep(i)rep(j)W[i][j]=A[j][i];
    z work[512];double rw[32];int n=8,l=512,k;
    char v='V',a='U';
    zheev_(&v,&a,&n,&W[0][0],&n,d.data(),work,&l,rw,&k);
    req(!k,"eig");
    rep(i)rep(j)P[i][j]=W[j][i];
    if(!audit)return;
    req(n2(P)<9.,"norm of eigensystem");
    M D=mul(adj(P),P),E=mul(A,P);
    rep(i){D[i][i]-=1.;rep(j)E[i][j]-=P[i][j]*d[j];}
    req(n2(D)<1e-24&&n2(E)<1e-24,"eigen residual");
}
M phi(M A){
    for(int k: {1,2,4}){
        M B;
        rep(i)rep(j)B[i][j]=((i^j)&k)?((1.-2*h)*A[i][j]):((1.-h)*A[i][j]+h*A[i^k][j^k]);
        A=B;
    }
    return A;
}
M rho(const V&u,const V&v){
    M A;
    rep(i)rep(j)A[i][j]=.5*(u[i]*conj(v[j])+v[i]*conj(u[j]));
    return A;
}
void Ct(const V&u,const V&v,M&g,int k){
    M B{};
    rep(j)B[k][j]=.5*conj(u[j]+v[j]);
    g=phi(B);
}
struct Trial{T X,Z;};
void center(const V&u,Trial&trial){
    R r; M P;
    eig(phi(rho(u,u)),r,P,false);
    M Q=adj(P);
    rep(k){
        M A;Ct(u,u,A,k);
        M Z=mul(mul(Q,A),P),X;
        rep(i)rep(j){
            Z[i][j]/=r[i]+r[j];
            X[i][j]=Z[i][j]*(1.+2.*alpha*r[i]/(r[i]+r[j]));
        }
        trial.X[k]=mul(mul(P,X),Q);
        trial.Z[k]=mul(mul(P,Z),Q);
    }
    double v=std::max(n2(trial.X),n2(trial.Z));
    max_norm=std::max(max_norm,v);
    req(n2(trial.X)<=200&&n2(trial.Z)<=200,"trial bound");
}
bool accept(const V&u,const V&v,const Trial&t){
    tests++;
    R r;M P;
    M B=rho(u,v);
    req(n2(B)<40.,"polarization norm");
    eig(phi(B),r,P,true);
    for(double x : r) if(!(x>.0001 && x<7.))return false;
    minrho=std::min(minrho,r[0]);
    M Q=adj(P);
    T X,Z,C;
    rep(k){
        M g;Ct(u,v,g,k);
        X[k]=mul(mul(Q,t.X[k]),P);Z[k]=mul(mul(Q,t.Z[k]),P); C[k]=mul(mul(Q,g),P);
    }
    rep(i)rep(j){
        double a=2*(r[i]+r[j]), b=4*alpha*r[i],d=b+8*alpha*alpha*r[i]*r[i]/(r[i]+r[j]);
        double e=(1.+alpha)/(r[j]-eta);
        V x,y,g,f;
        rep(k){
            x[k]=X[k][i][j]; y[k]=Z[k][i][j];g[k]=C[k][i][j];f[k]=2.*g[k]+b*y[k];
        }
        rep(k)for(int l=k;l<8;l++){
            B[k][l]+=conj(x[k])*(f[l]-a*x[l])+conj(f[k])*x[l]-d*conj(y[k])*y[l]-e*conj(g[k])*g[l];
        }
    }
    rep(k){
        B[k][k]=B[k][k].real();
        for(int l=0;l<k;l++)B[k][l]=conj(B[l][k]);
    }
    // Cholesky is a proposal. Only the reconstruction residual counts.
    M L{};
    rep(k){
        z a=B[k][k]-shift;
        for(int j=0;j<k;j++)a-=norm(L[k][j]);
        if(!(a.real()>1.e-10))return false;
        L[k][k]=std::sqrt(a.real());
        for(int i=k+1;i<8;i++){
            z b=B[i][k];
            for(int j=0;j<k;j++)b-=L[i][j]*conj(L[k][j]);
            L[i][k]=b/L[k][k].real();
        }
    }
    if(!(n2(L)<500.))return false;
    M D=mul(L,adj(L));
    rep(i){D[i][i]+=shift;rep(j)D[i][j]-=B[i][j];}
    req(n2(D)<1.e-20,"chol residual");
    return true;
}
using Pt=array<double,5>;
using Tet=array<Pt,4>;
using Tri=array<Pt,3>;
template<int n>
void diameter(const array<Pt,n>&T,int&a,int&b,double&d){
    d=-1.;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        double x=0;for(int k=0;k<5;k++)x+=(T[i][k]-T[j][k])*(T[i][k]-T[j][k]);
        if(x>d)d=x,a=i,b=j;
    }
}
V vec(const Pt&x,const Pt&y){
    V u={0.,1.,x[0],0.,x[1],0.,0.,x[2]};
    V v;
    rep(k)v[k]=u[k]+z(y[3],y[4])*u[7-k];
    return v;
}
bool trycell(const Tet&v,const Tri&w){
    array<V,12> p;V m{};
    int t=0;for(auto&x:v)for(auto&y:w){
        V u=vec(x,y);p[t++]=u;rep(k)m[k]+=u[k]/12.;
    }
    Trial trial;center(m,trial);
    for(auto&u:p)if(!accept(u,u,trial))return false;
    for(int i=0;i<12;i++)for(int j=0;j<i;j++)if(!accept(p[i],p[j],trial))return false;
    return true;
}
unsigned long long coverage=0;
void walk(Tet v,Tri w,int depth){
    req(depth<=46,"depth");
    if(trycell(v,w)){
        worstDepth=std::max(worstDepth,depth);
        if(++passed%1000==0|| (passed<1000&&passed%100==0)){
            printf("leaves %lld splits %lld checked %lld depth %d norm2 %.5g rmin %.5g time %.1f\n",passed,splits,tests,worstDepth,max_norm,minrho,timer());
            fflush(stdout);
        }
        coverage += 1ULL << (46-depth);
        return;
    }
    splits++;
    if(depth>45){for(auto x:v)printf("x %.8f %.8f %.8f\n",x[0],x[1],x[2]);for(auto y:w)printf("y %.8f %.8f\n",y[3],y[4]);req(false,"unresolved");}
    double d,e;int a,b,c,f;
    diameter<4>(v,a,b,d);diameter<3>(w,c,f,e);
    if(d>e){
        auto v2=v;
        for(int k=0;k<3;k++)v[a][k]=v2[b][k]=(v[a][k]+v[b][k])*.5;
        walk(v,w,depth+1);walk(v2,w,depth+1);
    }else{
        auto w2=w;
        for(int k=3;k<5;k++)w[c][k]=w2[f][k]=(w[c][k]+w[f][k])*.5;
        walk(v,w,depth+1);walk(v,w2,depth+1);
    }
}
int main(int argc,char**argv){
    req(std::fegetround()==FE_TONEAREST,"rounding");
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
    req(argc==1,"full runs only");
    Tet v{{{0,0,0,0,0},{1,0,0,0,0},{.5,.5,0,0,0},{1./3,1./3,1./3,0,0}}};
    Pt p00{},p10{0,0,0,1,0},p01{0,0,0,0,1},p11{0,0,0,1,1};
    walk(v,{p00,p10,p01},0);walk(v,{p11,p10,p01},0);
    req(passed==splits+2 && coverage==(1ULL<<47),"coverage");
    printf("PASS %lld leaves %lld tests depth %d norm2 %.5g min rho %.6g time %.1f\n",passed,tests,worstDepth,max_norm,minrho,timer());
}
