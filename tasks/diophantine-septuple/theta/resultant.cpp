#include <flint/fmpz.h>
// Resultant in P by interpolation in h,u on an integer grid.
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <cstdio>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <map>
#include <vector>
#include <stdexcept>
using namespace std;
struct Vec {
    const int n;
    fmpz *a;
    explicit Vec(int n):n(n),a(_fmpz_vec_init(n)){}
    Vec(const Vec&)=delete;
    ~Vec(){_fmpz_vec_clear(a,n);}
};
struct Poly{
    fmpz_poly_t p;
    Poly(){fmpz_poly_init(p);}
    ~Poly(){fmpz_poly_clear(p);}
    Poly(const Poly&)=delete;
};
struct Input {
    int m=0,h=0,u=0;
    map<pair<int,int>,Poly> table;
    vector<Poly> in_u;
    explicit Input(string name){
        ifstream s(name); int i,j,k; string v;
        if(!s) throw runtime_error("missing input");
        fmpz_t c; fmpz_init(c);
        while(s>>i>>j>>k>>v){
            if (i<0||j<0||k<0||fmpz_set_str(c,v.c_str(),10)!=0) throw runtime_error("bad record");
            fmpz_poly_set_coeff_fmpz(table[{i,k}].p,j,c);
            m=max(m,i);h=max(h,j);u=max(u,k);
        }
        fmpz_clear(c);
        if(m==0) throw runtime_error("constant in P");
        in_u=vector<Poly>(m+1);
    }
    void at_h(const fmpz_t x){
        fmpz_t v; fmpz_init(v);
        for(auto& [key,pol]:table){
            fmpz_poly_evaluate_fmpz(v,pol.p,x);
            fmpz_poly_set_coeff_fmpz(in_u[key.first].p,key.second,v);
        }
        fmpz_clear(v);
    }
    void at_u(Poly& out, const fmpz_t y)const{
        fmpz_t v;fmpz_init(v);
        for(int i=0;i<=m;i++){
            fmpz_poly_evaluate_fmpz(v,in_u[i].p,y);
            fmpz_poly_set_coeff_fmpz(out.p,i,v);
        }
        fmpz_clear(v);
    }
};
static void result(fmpz_t val,const Poly& a,const Poly& b,int m,int n){
    long i=fmpz_poly_degree(a.p),j=fmpz_poly_degree(b.p);
    if(i<0||j<0||(i<m && j<n)){ fmpz_zero(val);return; }
    fmpz_poly_resultant(val,a.p,b.p);
    if(i==m && j==n) return;
    fmpz_t t;fmpz_init(t);
    if(i<m){
        fmpz_pow_ui(t,fmpz_poly_lead(b.p),m-i);
        if(((m-i)*n)%2) fmpz_neg(t,t);
    }else{
        fmpz_pow_ui(t,fmpz_poly_lead(a.p),n-j);
    }
    fmpz_mul(val,val,t);
    fmpz_clear(t);
}
static void grid(Vec& v){for(int i=0;i<v.n;i++)fmpz_set_si(v.a+i,i-v.n/2);}
int main(int argc,char** argv){
    if(argc!=3)return 1;
    Input a(argv[1]), b(argv[2]);
    int H=a.m*b.h+b.m*a.h, U=a.m*b.u+b.m*a.u;
    Vec xs(H+1),ys(U+1),row(U+1),col(H+1),C((H+1)*(U+1));
    grid(xs);grid(ys);
    cerr<<"degrees "<<a.m<<","<<b.m<<" grid "<<H+1<<" x "<<U+1<<endl;
    Poly f,g,w;
    for(int i=0;i<=H;i++){
        a.at_h(xs.a+i);b.at_h(xs.a+i);
        for(int j=0;j<=U;j++){
            a.at_u(f,ys.a+j);b.at_u(g,ys.a+j);
            result(row.a+j,f,g,a.m,b.m);
        }
        fmpz_poly_interpolate_fmpz_vec(w.p,ys.a,row.a,U+1);
        for(int j=0;j<=U;j++) fmpz_poly_get_coeff_fmpz(C.a+j*(H+1)+i,w.p,j);
    }
    for(int j=0;j<=U;j++){
        fmpz_poly_interpolate_fmpz_vec(w.p,xs.a,C.a+j*(H+1),H+1);
        for(int i=0;i<=fmpz_poly_degree(w.p);i++){
            const fmpz *c=fmpz_poly_get_coeff_ptr(w.p,i);
            if(!fmpz_is_zero(c)){
                printf("%d %d ",i,j);fmpz_print(c);putchar('\n');
            }
        }
    }
}
