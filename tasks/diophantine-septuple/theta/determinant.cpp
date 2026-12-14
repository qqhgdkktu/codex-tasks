#include <flint/fmpz.h>
// Check a resultant by fixed-size Sylvester determinants, including at
// specializations for which one or both leading coefficients vanish.
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_mat.h>
#include <algorithm>
#include <fstream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>

struct Poly {
    fmpz_poly_t p;
    Poly() { fmpz_poly_init(p); }
    ~Poly() { fmpz_poly_clear(p); }
    Poly(const Poly&) = delete;
};
struct Table {
    int d=0, H=0, U=0;
    std::map<std::pair<int,int>,Poly> rows;
    Table(const char *path, bool projected) {
        int i=0, j, k;
        std::string value;
        std::ifstream in(path);
        if (!in) throw std::runtime_error(path);
        fmpz_t c;
        fmpz_init(c);
        while ((in>>std::ws).peek()!=EOF) {
            if ((!projected && !(in>>i)) || !(in>>j>>k>>value)
                || i<0 || j<0 || k<0 || fmpz_set_str(c,value.c_str(),10))
                throw std::runtime_error("invalid coefficient");
            fmpz_poly_set_coeff_fmpz(rows[{i,k}].p,j,c);
            d=std::max(d,i); H=std::max(H,j); U=std::max(U,k);
        }
        fmpz_clear(c);
    }
    void eval(Poly *a,int x) const {
        fmpz_t c,v;
        fmpz_init(c); fmpz_init_set_si(v,x);
        for (const auto &[idx,row]:rows) {
            fmpz_poly_evaluate_fmpz(c,row.p,v);
            fmpz_poly_set_coeff_fmpz(a[idx.first].p,idx.second,c);
        }
        fmpz_clear(v); fmpz_clear(c);
    }
};

int main(int argc,char** argv) {
    if(argc!=4) return 1;
    Table a(argv[1],false), b(argv[2],false), r(argv[3],true);
    int n=a.d, m=b.d, D=std::max(n*b.H+m*a.H,r.H);
    if(!n || !m) return 2;
    std::unique_ptr<Poly[]> x(new Poly[n+1]), y(new Poly[m+1]);
    for(int k=0;k<=D;k++) {
        int h=k%2==0 ? k/2 : -(k+1)/2;
        Poly expected,actual;
        a.eval(x.get(),h); b.eval(y.get(),h); r.eval(&expected,h);
        auto fill=[&](auto put) {
            for(int i=0;i<m;i++) for(int j=0;j<=n;j++)
                put(i,i+j,x[n-j].p);
            for(int i=0;i<n;i++) for(int j=0;j<=m;j++)
                put(i+m,i+j,y[m-j].p);
        };
        if(!a.U && !b.U) {
            fmpz_mat_t mat;
            fmpz_mat_init(mat,n+m,n+m);
            fill([&](int i,int j,const fmpz_poly_t v) {
                fmpz_poly_get_coeff_fmpz(fmpz_mat_entry(mat,i,j),v,0);
            });
            fmpz_t c;
            fmpz_init(c);
            fmpz_mat_det(c,mat);
            fmpz_poly_set_coeff_fmpz(actual.p,0,c);
            fmpz_clear(c);
            fmpz_mat_clear(mat);
        } else {
            fmpz_poly_mat_t mat;
            fmpz_poly_mat_init(mat,n+m,n+m);
            fill([&](int i,int j,const fmpz_poly_t v) {
                fmpz_poly_set(fmpz_poly_mat_entry(mat,i,j),v);
            });
            fmpz_poly_mat_det_fflu(actual.p,mat);
            fmpz_poly_mat_clear(mat);
        }
        if(!fmpz_poly_equal(expected.p,actual.p)) return 3;
    }
    return 0;
}
