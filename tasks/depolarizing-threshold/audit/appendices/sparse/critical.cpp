#include "base.cpp"
using Key=array<unsigned,5>;
struct Node{
    V v;
    int id;
};
using Cell=array<Node,5>;
using U=unsigned long long;
double elapsed(){
    static auto t0=chrono::steady_clock::now();
    return chrono::duration<double>(chrono::steady_clock::now()-t0).count();
}
struct Cover{
    unordered_map<U,int> cut;
    vector<Node> nodes;
    U leaves=0,passed=0,failed=0,splits=0,mass=0;
    int depth=0;
    Node add(V v){nodes.push_back({v,int(nodes.size())});return nodes.back();}
    int edge(Node x,Node y){
        U key=(U(min(x.id,y.id))<<32)+max(x.id,y.id);
        auto it=cut.find(key);if(it!=cut.end())return it->second;
        if(test(x.v,y.v)){++passed;cut[key]=-1;return -1;}
        if(x.id==y.id){
            fprintf(stderr,"REJECTED vertex ");for(auto a:x.v)fprintf(stderr,"%.15g ",a);
            fprintf(stderr,"\n");abort();
        }
        ++failed;V v;
        FOR(k,5)v[k]=.5*(x.v[k]+y.v[k]);
        return cut[key]=add(v).id;
    }
    bool near(const V& x,int k,double eps=0){
        double a=x[(k+1)%4];
        if(!(a>.2 && x[4]<a*.09999999))return false;
        FOR(j,4)if(abs(x[j]-a*(j==k?.096:1.))>=(.01999999+eps)*a)return false;
        return true;
    }
    U special=0;
    void visit(Cell C,int d){
        req(d<56,"depth");depth=max(depth,d);
        bool force=false;
        for(int k:{0,3}){
            bool all=true;
            FOR(i,5){all&=near(C[i].v,k);force|=near(C[i].v,k,-.017);}
            if(all){++special;++leaves;mass+=1ULL<<(55-d);return;}
        }
        double best=-1;int from=0,to=0,k0=-1;
        FOR(i,5)for(int j=0;j<=i;j++){
            if(force&&i==j)continue; int k=force?0:edge(C[i],C[j]);if(k<0)continue;
            double v=0;
            FOR(b,5){double x=C[i].v[b]-C[j].v[b];v+=x*x;}
            if(v>best)best=v,from=i,to=j,k0=k;
        }
        if(k0<0){
            ++leaves;mass+=1ULL<<(55-d);
            if(leaves%10000==0)printf("progress %llu pairs %llu bad %llu depth %d fraction %.4f time %.2f\n",leaves,passed,failed,depth,double(mass)/(1ULL<<55),elapsed()),fflush(stdout);
            return;
        }
        if(force){V v; FOR(k,5)v[k]=.5*(C[from].v[k]+C[to].v[k]); k0=add(v).id;}
        ++splits;
        for(int i:{from,to}){Cell next=C;next[i]=nodes[k0];visit(next,d+1);}
    }
};
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
    req(fegetround()==FE_TONEAREST && argc>=6,"arguments");
    init();
    elapsed(); Cover b;Cell basis{};
    FOR(i,5){support[i]=atoi(argv[i+1]);V x{};x[i]=1;basis[i]=b.add(x);}
    // Sorting spectators with matching low-bit signs.
    auto triangle=[&](int i,int j,int k){
        V x{};x[i]=x[j]=.5;basis[j]=b.add(x);
        if(k>=0){x[i]=x[j]=x[k]=1./3;basis[k]=b.add(x);}
    };
    triangle(1,2,3);
    b.visit(basis,0);
    req(b.leaves==b.splits+1 && b.mass==1ULL<<55,"coverage");
    printf("box %llu\n",b.special);
    printf("PASS %llu pairs %llu bad %llu depth %d time %.2f\n",b.leaves,b.passed,b.failed,b.depth,elapsed());
}
