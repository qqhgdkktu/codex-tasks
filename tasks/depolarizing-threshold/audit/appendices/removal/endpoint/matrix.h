#include <Accelerate/Accelerate.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <complex>
#include <chrono>
#include <cstring>
#include <stdexcept>
#include <cmath>
#include <cstdint>
using namespace std;
using Z=complex<double>;
using P=array<double,4>;
using Tet=array<P,4>;
using Node=array<double,3>;
using M=array<Z,64>;
const Tet start={P{1,0,0,0},P{1,1,0,0},P{1,.5,.5,0},P{1,1./3,1./3,1./3}};
void require(bool x,const char* s){if(!x)throw runtime_error(s);}
struct Frame{
  Z z[64][64];
};
struct Grid{
  double t=1-4*.2213922215771245806174/3,h=(1-t)/2;
  double T[64][8];
  Grid(){
    for(int u=0;u<64;u++)for(int k=0;k<8;k++){
      int i=u/8,j=u%8; double y=1;
      for(int m:{1,2,4})y*=((i^j)&m)?(((i^k)&m)?0:t):(((i^k)&m)?h:1-h);
      T[u][k]=y;
    }
  }
  M rho(const M& a){
    M R={};
    for(int i=0;i<64;i++)for(int k=0;k<8;k++)R[i]+=T[i][k]*a[8*k+(k^(i/8)^(i%8))];
    return R;
  }
  M input(P x,P y, Node r){
    int L[]={1,2,4,7};
    M A;
    for(int i=0;i<4;i++)for(int j=0;j<4;j++){
      int a=L[i]*8+L[j];
      double d=.25*(x[i]*y[j]+x[j]*y[i]);
      A[a]=d*(1+r[2]);A[63-a]=d*(1-r[2]);
      A[a^7]=d*Z(r[0],-r[1]); A[a^56]=d*Z(r[0],r[1]);
    }
    return A;
  }
  void set(Frame& f,M r,int mode){
    Z work[256];double w[8],rw[32];
    int N=8,L=256,info;
    char vec='V',lo='L';
    zheev_(&vec,&lo,&N,(__CLPK_doublecomplex*)r.data(),&N,w,(__CLPK_doublecomplex*)work,&L,rw,&info);
    require(!info && w[0]>0,"frame");
    Z B[64][64],C[64][64];
    for(int k=0;k<64;k++)for(int i=0;i<64;i++){
      B[k][i]=r[k/8*8+i/8]*conj(r[k%8*8+i%8]);
      C[k][i]=B[k][i]*(w[k%8]/(w[k/8]+(mode?3:2)*w[k%8]));
    }
    Z one(1),zero(0);
    cblas_zgemm(CblasRowMajor,CblasConjTrans,CblasNoTrans,64,64,64,&one,B,64,C,64,&zero,f.z,64);
    // only the candidate entries matter
    for(auto &row:f.z){
      double p=0;for(auto u:row)p+=norm(u);
      require(p<.26,"row norm");
    }
    for(int k=0;k<64;k++){
      double p=0;for(int j=0;j<64;j++)p+=norm(f.z[j][k]);
      require(p<.26,"column norm");
    }
  }
};
Grid gr;
struct Matrix{
  alignas(64) double r[128][128],i[128][128];
  void operator()(int a,int b,Z z){
    r[a][b]=z.real();i[a][b]=z.imag();
  }
  bool pd(){
    for(int k=0;k<128;k++){
      double d=r[k][k]-2e-6;
      if(!(d>0 && d<16))return false;
      d=1/sqrt(d);
      for(int j=k+1;j<128;j++){r[k][j]*=d;i[k][j]*=d;}
      for(int j=k+1;j<128;j++){
        double x=r[k][j],y=i[k][j];
        if(!(x*x+y*y<16))return false;
        double *__restrict a=r[j],*__restrict b=i[j],*__restrict c=r[k],*__restrict e=i[k];
        for(int p=j;p<128;p++){
          a[p]-=c[p]*x+e[p]*y;
          b[p]-=e[p]*x-c[p]*y;
        }
      }
    }
    return true;
  }
};
struct Work{
  Matrix A;
  alignas(64) double yr[64][64],yi[64][64],dr[64][64],di[64][64],zr[64][64],zi[64][64],wr[64][64],wi[64][64];
  bool ratio(M r){
    Z work[256];double w[8],rw[32];int n=8,len=256,info;
    char v='N',lo='L';M b=r;
    zheev_(&v,&lo,&n,(__CLPK_doublecomplex*)r.data(),&n,w,(__CLPK_doublecomplex*)work,&len,rw,&info);
    double p=(w[0]+3*w[7]/197)*.5;
    if(info||!(p>0 && p<1 && p<w[0]))return false;
    for(int s:{1,-1}){
      M m;
      for(int i=0;i<64;i++)m[i]=double(s)*b[i];
      for(int i=0;i<8;i++){
        double d=m[i*9].real()+(s==1?-p:p*197/3)-2.e-8;
        if(!(d>0. && d<100))return false;
        for(int j=i+1;j<8;j++){
          m[i*8+j]/=sqrt(d);
          if(!(norm(m[i*8+j])<100))return false;
        }
        for(int j=i+1;j<8;j++)for(int k=j;k<8;k++)m[j*8+k]-=conj(m[i*8+j])*m[i*8+k];
      }
    }
    return true;
  }
  bool test(const Frame& f, M a,int mode){
    M r=gr.rho(a);if(!mode && !ratio(r))return false;
    for(int k=0;k<64;k++)for(int j=0;j<64;j++){
      zr[k][j]=f.z[k][j].real();zi[k][j]=f.z[k][j].imag();
      yr[k][j]=yi[k][j]=dr[k][j]=di[k][j]=wr[k][j]=wi[k][j]=0;
    }
    for(int s=0;s<64;s++){
      int b=s/8,c=s%8;
      for(int k=0;k<8;k++){
        auto times=[&](Z z,int row,double *__restrict ar,double *__restrict ai){
          const double *__restrict x=zr[row],*__restrict y=zi[row];
          double u=z.real(),v=z.imag();
          for(int j=0;j<64;j++){ar[j]+=u*x[j]-v*y[j];ai[j]+=u*y[j]+v*x[j];}
        };
        times(r[8*k+c],8*b+k,yr[s],yi[s]);times(r[8*b+k],8*k+c,dr[s],di[s]);
      }
      for(int j=0;j<64;j++){
        dr[s][j]+=(mode?3.:2.)*yr[s][j];di[s][j]+=(mode?3.:2.)*yi[s][j];
      }
    }
    for(int k=0;k<64;k++)for(int s=0;s<64;s++){
      double u=zr[k][s],v=zi[k][s];
      const double *__restrict x=dr[k],*__restrict y=di[k];
      double *__restrict a=wr[s],*__restrict b=wi[s];
      for(int j=s;j<64;j++){a[j]+=u*x[j]+v*y[j];b[j]+=u*y[j]-v*x[j];}
    }
    for(int s=0;s<64;s++){
      int b=s/8,c=s%8;
      for(int j=0;j<64;j++){
        int d=j/8,e=j%8;
        Z l=c==e?r[8*b+d]:0.,v=b==d?r[8*e+c]:0.;
        A(s,j+64,l-v);
        if(j<s)continue;
        Z B=0;
        for(int k=0;k<8;k++)B+=(gr.T[s][k]*gr.T[j][k])*a[8*(k^d^e)+(k^b^c)];
        A(s,j,l+(mode?5.:3.)*v-(mode?6.:4.)*B+double(b==c&&d==e)*.125);
        Z z(wr[s][j],wi[s][j]);
        A(s+64,j+64,l-(mode?2.5:1.)*v+(mode?9.:4.)*(Z(yr[s][j],yi[s][j])+Z(yr[j][s],-yi[j][s])-z));
      }
    }
    return A.pd();
  }
};
double dist(P x,P y){double r=0;for(int j=0;j<4;j++)r+=pow(x[j]-y[j],2);return r;}
