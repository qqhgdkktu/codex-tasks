#include "phase.cpp"
using Key=array<unsigned,5>;
struct Node{
    V v;
    int id;
};
using Cell=array<Node,6>;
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
            fprintf(stderr,"REJECTED vertex ");for(auto a:x.v)fprintf(stderr,"%.15g+i%.15g ",a.x,a.y);
            fprintf(stderr,"\n");abort();
        }
        ++failed;V v;
        FOR(k,5)v[k]=(x.v[k]+y.v[k])*.5;
        return cut[key]=add(v).id;
    }
    void visit(Cell C,int d){
        req(d<56,"depth");depth=max(depth,d);
        double best=-1;int from=0,to=0,k0=-1;
        FOR(i,6)for(int j=0;j<=i;j++){
            int k=edge(C[i],C[j]);if(k<0)continue;
            double v=0;
            FOR(b,5){v+=sq(C[i].v[b]-C[j].v[b]);}
            if(v>best)best=v,from=i,to=j,k0=k;
        }
        if(k0<0){
            ++leaves;mass+=1ULL<<(55-d);
            if(leaves%10000==0)printf("progress %llu pairs %llu bad %llu depth %d fraction %.4f time %.2f\n",leaves,passed,failed,depth,double(mass)/(1ULL<<55),elapsed()),fflush(stdout);
            return;
        }
        ++splits;
        for(int i:{from,to}){Cell next=C;next[i]=nodes[k0];visit(next,d+1);}
    }
};
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
    req(fegetround()==FE_TONEAREST && argc>=3,"arguments");
    init();
    elapsed(); Cover b;Cell basis{};
    int m=atoi(argv[1]),s=atoi(argv[2]);
    req((m==-1||m==0||m==1||m==3)&&(s==1||s==-1),"parameters");
    FOR(i,5){V x{};x[i]=1;basis[i]=b.add(x);}
    if(m!=1){V x{};x[1]=x[2]=.5;basis[2]=b.add(x);}
    int j=m<0?3:m;
    V x{};
    if(m>=0)FOR(i,4)x[i]=7./31.;
    x[j]=s*(m<0?1.:10./31.);
    basis[j]=b.add(x);
    x[j]=C(0.,m<0?1.:10./31.);
    basis[5]=b.add(x);
    b.visit(basis,0);
    req(b.leaves==b.splits+1 && b.mass==1ULL<<55,"coverage");
    printf("PASS %llu pairs %llu bad %llu depth %d time %.2f\n",b.leaves,b.passed,b.failed,b.depth,elapsed());
}
