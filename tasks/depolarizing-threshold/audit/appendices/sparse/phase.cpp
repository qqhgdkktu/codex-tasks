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
struct C{
    double x,y;
    C(double a=0,double b=0):x(a),y(b){}
    C operator+(C a)const{return {x+a.x,y+a.y};}
    C operator-(C a)const{return {x-a.x,y-a.y};}
    C operator*(C a)const{return {x*a.x-y*a.y,y*a.x+x*a.y};}
    C operator*(double a)const{return {x*a,y*a};}
    C& operator+=(C a){x+=a.x;y+=a.y;return *this;}
    C& operator-=(C a){x-=a.x;y-=a.y;return *this;}
};
inline C cj(C x){return {x.x,-x.y};}
inline double sq(C x){return x.x*x.x+x.y*x.y;}
extern "C" void zheev_(char*,char*,int*,C*,int*,double*,C*,int*,double*,int*);
using V=array<C,5>;
constexpr double h=2.*.22139222/3.,t=1-2*h;
void req(bool c,const char* s){if(!c){fprintf(stderr,"ERROR %s\n",s);abort();}}
#define FOR(i,n) for(int i=0;i<n;++i)
using Mat=array<array<C,32>,32>;
double T[32][32][32];
int p[32],sz[32],off[32],support[]={0,1,2,3,28};
int order[]={0,7,1,2,4,3,5,6};
void init(){
    FOR(i,32){
        p[i]=4*order[i/4]+(i%4);
        sz[i]=i<8?8:4;
        off[i]=i<8?0:i&28;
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
        C M[n][n],work[1024];double v[n],rw[100];
        FOR(i,n)FOR(j,n)M[i][j]=rho[p[start+j]][p[start+i]];
        char vec='V',tri='U';int N=n,l=1024,info;
        zheev_(&vec,&tri,&N,&M[0][0],&N,v,work,&l,rw,&info);
        req(!info,"eigensolver status");
        FOR(i,n){
            if(!(v[i]>2.e-8 && v[i]<1.1))return false;
            r[start+i]=v[i];
            FOR(j,n)U[p[start+j]][start+i]=M[i][j];
        }
        C X[n][n]={};
        FOR(i,n)FOR(j,n)FOR(k,n)X[i][k]+=rho[p[start+k]][p[start+j]]*M[i][j];
        double orth=0,res=0;
        FOR(i,n)FOR(j,n){
            C a;
            FOR(k,n)a+=cj(M[i][k])*M[j][k];
            a-=int(i==j);orth+=sq(a);
            C b=X[i][j]-M[i][j]*v[i];res+=sq(b);
        }
        req(orth<1.e-25 && res<1.e-25,"eig residual");
        return true;
    }
    bool make(V x,V y){
        Mat rho{};
        FOR(i,5)FOR(j,5){
            int a=support[i],b=support[j];
            C d=(x[i]*cj(y[j])+y[i]*cj(x[j]))*.5;
            FOR(k,32)rho[k][k^a^b]+=d*T[a][b][k];
        }
        if(!eig<8>(0,rho)||!eig<4>(8,rho)||!eig<4>(20,rho))return false;
        for(int b:{8,20})for(int l:{4,8})FOR(i,4){
            r[b+l+i]=r[b+i];FOR(j,4)U[p[b+l+j]][b+l+i]=U[p[b+j]][b+i];
        }
        return true;
    }
    template<int n,int m> bool check(const V& xx,const V& yy){
        constexpr int len=(m==0?160:96);
        C Z[n][n]{},D[n][n]{},G[n][n]{};
        C W[len][n]{},Y[len][n]{};
        struct Block{int i,j;};
        Block blocks[10];double weight[len];int nb=0,cnt=0;
        for(int i=0;i<32;i+=sz[i])for(int j=0;j<32;j+=sz[j]){
            int a=p[i]>>2,b=p[j]>>2;
            if((a==(m|b)&&!(b&m)) || (b==((7^m)|a)&&!(a&(7^m)))){
                blocks[nb++]={i,j};
                for(int l=j;l<j+sz[j];++l)for(int z=i;z<i+sz[i];++z)
                    weight[cnt++]=1./sqrt(r[z]+r[l]-4e-10);
            }
        }
        req(cnt==len,"sector");
        C pp[n]={};
        FOR(k,n){
            int a=p[k+(m==0?0:m==1?8:20)];
            Mat P{},R{};
            FOR(s,5){
                int b=support[s];
                C u=cj(xx[s]+yy[s])*.5,v=cj(xx[s]-yy[s])*.5;
                if(!m&&b==a)pp[k]=cj(u);
                FOR(i,32){
                    double w=T[a][b][p[i]];
                    if(!w)continue;
                    int j=p[i]^a^b;
                    int l=off[i];
                    FOR(z,sz[i]){
                        C f=cj(U[p[i]][z+l])*w;
                        P[j][z+l]+=f*u;
                        R[j][z+l]+=f*v;
                    }
                }
            }
            int q=0;
            FOR(z,nb){
                auto [i,j]=blocks[z];
                for(int l=j;l<j+sz[j];l++){
                    C av[8]{},bv[8]{};
                    for(int e=j;e<j+sz[j];e++){
                        C c=U[p[e]][l];
                        FOR(g,sz[i]){
                            av[g]+=c*P[p[e]][i+g];
                            bv[g]+=c*R[p[e]][i+g];
                        }
                    }
                    FOR(g,sz[i]){
                        W[q][k]=av[g]*weight[q];
                        Y[q][k]=bv[g]*weight[q];
                        ++q;
                    }
                }
            }
        }
        FOR(k,len)FOR(i,n){
            C b=cj(Y[k][i]);
            FOR(j,n)D[i][j]+=b*Y[k][j];
            FOR(j,n)Z[i][j]+=b*W[k][j];
        }
        FOR(i,n)D[i][i]+=.5;
        FOR(i,n){
            double a=1./sqrt(D[i][i].x);
            FOR(j,n){Z[i][j]=Z[i][j]*a;D[i][j]=D[i][j]*a;}
            for(int k=i+1;k<n;k++){
                C b=D[k][i]*a;
                FOR(j,n){D[k][j]-=b*D[i][j];Z[k][j]-=b*Z[i][j];}
            }
        }
        for(int i=n-1;i>=0;i--){
            for(int k=i+1;k<n;k++){
                C b=D[i][k];FOR(j,n)Z[i][j]-=b*Z[k][j];
            }
            FOR(j,n)Z[i][j]=Z[i][j]*(1./D[i][i].x);
        }
        double sum=0;
        FOR(i,n)FOR(j,n)sum+=sq(Z[i][j]);
        if(!(sum<18.))return false;
        FOR(i,n)FOR(j,n)G[i][j]=pp[i]*cj(pp[j])+(i==j?(.5-1.e-8):0.);
        FOR(k,n)FOR(i,n)FOR(j,n)G[i][j]-=cj(Z[k][i])*.5*Z[k][j];
        FOR(k,len){
            FOR(i,n)FOR(j,n)W[k][j]-=Y[k][i]*Z[i][j];
            FOR(i,n)for(int j=i;j<n;j++)G[i][j]-=cj(W[k][i])*W[k][j];
        }
        FOR(i,n){
            double a=G[i][i].x;if(!(a>0 && a<2.))return false;
            double b=1./sqrt(a);
            for(int k=i+1;k<n;k++){
                G[i][k]=G[i][k]*b;if(!(sq(G[i][k])<4))return false;
            }
            for(int k=i+1;k<n;k++)for(int j=k;j<n;j++)G[k][j]-=cj(G[i][k])*G[i][j];
        }
        return true;
    }
};
bool test(V a,V b){
    Eig E;
    if(!E.make(a,b))return false;
    return E.check<8,0>(a,b)&&E.check<4,1>(a,b)&&E.check<4,3>(a,b);
}
