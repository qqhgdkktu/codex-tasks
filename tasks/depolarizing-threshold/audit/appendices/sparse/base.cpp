#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <cfenv>
#include <algorithm>
#include <array>
#include <vector>
#include <unordered_map>
#include <chrono>
using namespace std;
extern "C" void dsyev_(char*,char*,int*,double*,int*,double*,double*,int*,int*);
using V=array<double,5>;
using A=array<V,5>;
using B=array<int,5>;
constexpr double h=2.*.22139222/3.,t=1-2*h;
void req(bool c,const char* s){if(!c){fprintf(stderr,"ERROR %s\n",s);abort();}}
#define FOR(i,n) for(int i=0;i<n;++i)
using Mat=array<array<double,32>,32>;
double T[32][32][32]; // T[a,b,i]=<i|Phi(Eab)|i xor a xor b>
int p[32],sz[32],off[32];B support;
void init(){
    FOR(i,32){
        p[i]= i<8?i:(i<16?i+16:i-8);
        sz[i]=i<16?16:8;
        off[i]=i<16?0:i&24;
        FOR(j,32)FOR(k,32){
            double v=1;
            for(int bit=1;bit<32;bit*=2){
                if((i^j)&bit)v*=((i^k)&bit)?0:t;
                else v*=((i^k)&bit)?h:1-h;
            }
            T[i][j][k]=v;
        }
    }
}
struct Eig{
    Mat U{};
    array<double,32> r{};
    template<int n> bool eig(int start,const Mat&rho){
        double M[n][n],v[n],work[2048];
        FOR(i,n)FOR(j,n)M[i][j]=rho[p[start+i]][p[start+j]];
        char vec='V',tri='U';int N=n,l=2048,info;
        dsyev_(&vec,&tri,&N,&M[0][0],&N,v,work,&l,&info);
        req(!info,"eigensolver status");
        if(!(v[0]>2.e-8 && v[n-1]<1.1))return false;
        FOR(i,n){
            if(!(v[i]>2.e-8 && v[i]<1.1))return false;
            r[start+i]=v[i];
            FOR(j,n)U[p[start+j]][start+i]=M[i][j];
        }
        // Check the proposed diagonalization and orthogonality using elementary arithmetic.
        double X[n][n]={}; // X_i = rho M_i
        FOR(i,n)FOR(j,n)FOR(k,n)X[i][k]+=rho[p[start+j]][p[start+k]]*M[i][j];
        double orth=0,res=0;
        FOR(i,n)FOR(j,n){
            double a=0;
            FOR(k,n)a+=M[i][k]*M[j][k];
            a-=int(i==j);orth+=a*a;
            double b=X[i][j]-v[i]*M[i][j];res+=b*b;
        }
        req(orth<1.e-25 && res<1.e-25,"eig residual");
        return true;
    }
    bool make(V x,V y){
        Mat rho{};
        FOR(i,5)FOR(j,5){
            int a=support[i],b=support[j];
            double d=(x[i]*y[j]+x[j]*y[i])*.5;
            FOR(k,32)rho[k][k^a^b]+=T[a][b][k]*d;
        }
        if(!eig<16>(0,rho)||!eig<8>(16,rho))return false;
        FOR(i,8){r[i+24]=r[i+16];FOR(j,8)U[p[j+24]][i+24]=U[p[j+16]][i+16];}
        return true;
    }
    template<int n, int m> bool check(const V& xx,const V& yy){
        constexpr int len=(m==0?384:256);
        double Z[n][n]{},D[n][n]{},G[n][n]{};
        double W[len][n]{},Y[len][n]{};
        int index[32][32]{};double weight[len];
        int cnt=0;
        FOR(i,32)FOR(j,32){
            auto diff=[](int a){return (a>=16)-(a>=24)*2;};
            if(diff(i)-diff(j)==m){
                index[i][j]=cnt;
                weight[cnt++]=1./sqrt(r[i]+r[j]-4e-10);
            }
        }
        req(cnt==len,"sector");
        double pp[n]={};
        FOR(k,n){
            int a=p[k+(m?16:0)];
            Mat P{},R{},A{},B{};
            FOR(s,5){
                int b=support[s];
                double u=(xx[s]+yy[s])*.5,v=(xx[s]-yy[s])*.5;
                if(!m&&b==a)pp[k]=u;
                FOR(i,32){
                    double w=T[a][b][p[i]];
                    if(!w)continue;
                    int j=p[i]^a^b;
                    int l=off[i];
                    FOR(z,sz[i]){
                        P[j][z+l]+=w*u*U[p[i]][z+l];
                        R[j][z+l]+=w*v*U[p[i]][z+l];
                    }
                }
            }
            FOR(j,32){
                int j0=off[j],j1=j0+sz[j];
                int i0=m==0?j0:(j<16?16:0);
                if(m==1 && j>=16 && j<24)continue;
                int i1=i0+sz[i0];
                for(int l=j0;l<j1;l++){
                    double w=U[p[j]][l];
                    for(int i=i0;i<i1;i++){
                        A[l][i]+=w*P[p[j]][i];
                        B[l][i]+=w*R[p[j]][i];
                    }
                }
            }
            FOR(i,32)FOR(j,32){
                auto diff=[](int a){return (a>=16)-(a>=24)*2;};
                if(diff(i)-diff(j)==m){
                    int ix=index[i][j];
                    W[ix][k]=A[j][i]*weight[ix];
                    Y[ix][k]=B[j][i]*weight[ix];
                }
            }
        }
        FOR(k,len)FOR(i,n){
            double b=Y[k][i];
            FOR(j,n)D[i][j]+=b*Y[k][j];
            FOR(j,n)Z[i][j]+=b*W[k][j];
        }
        FOR(i,n)D[i][i]+=.5;
        FOR(i,n){
            double a=1./sqrt(D[i][i]);
            FOR(j,n){Z[i][j]*=a;D[i][j]*=a;}
            for(int k=i+1;k<n;k++){
                double b=D[k][i]*a;
                FOR(j,n){D[k][j]-=b*D[i][j];Z[k][j]-=b*Z[i][j];}
            }
        }
        for(int i=n-1;i>=0;i--){
            for(int k=i+1;k<n;k++){
                double b=D[i][k];FOR(j,n)Z[i][j]-=b*Z[k][j];
            }
            FOR(j,n)Z[i][j]/=D[i][i];
        }
        double sum=0;
        FOR(i,n)FOR(j,n)sum+=Z[i][j]*Z[i][j];
        if(!(sum<18.))return false;
        FOR(i,n)FOR(j,n)G[i][j]=pp[i]*pp[j]+(i==j?(.5-1.e-8):0.);
        FOR(k,n)FOR(i,n)FOR(j,n)G[i][j]-=.5*Z[k][i]*Z[k][j];
        FOR(k,len){
            FOR(i,n)FOR(j,n)W[k][j]-=Y[k][i]*Z[i][j];
            FOR(i,n)FOR(j,n)G[i][j]-=W[k][i]*W[k][j];
        }
        FOR(i,n){
            double a=G[i][i];if(!(a>0 && a<2.))return false;
            double b=1./sqrt(a);
            for(int k=i+1;k<n;k++){
                G[i][k]*=b;if(!(abs(G[i][k])<2))return false;
            }
            for(int k=i+1;k<n;k++)for(int j=k;j<n;j++)G[k][j]-=G[i][k]*G[i][j];
        }
        return true;
    }
};
bool test(V a,V b){
    Eig E;
    if(!E.make(a,b))return false;
    return E.check<16,0>(a,b)&&E.check<8,1>(a,b);
}
