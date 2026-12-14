#define main search_program
#include "box.cpp"
#undef main
int main(int argc,char** argv){
    int n;cin>>n;assert(n>0&&n<=35);
    form.resize(n);lifts=true;
    for(auto& t:form){
        for(int& i:t.e){cin>>i;assert(i>=0&&i<=4);}
        assert(accumulate(t.e.begin(),t.e.end(),0)==4);
        for(auto& x:t.c)cin>>x;
        assert(cin);
    }
    for(int idx=1;idx<argc;idx++){
        int p=stoi(argv[idx]);assert(p<=200&&p>=2);
        Table t(p);
        array<array<int,4>,4> rows{};
        int r=0,total=0;
        for(int j=0;j<p+2 && r<4;j++)for(int c=0;c<p&&r<4;c++)for(int d=0;d<p&&r<4;d++){
            if(!t.ok[t.tab(j,c,d)])continue;
            int a=j<p,b=j<p?j:j==p;
            if(!a&&!b&&c!=1&&!(c==0&&d==1))continue;
            total++;
            array<int,4> v{a,b,c,d};
            for(int i=0;i<4;i++)if(v[i]){
                if(rows[i][i]){
                    int k=v[i];
                    for(int l=i;l<4;l++)v[l]=mod(v[l]-k*rows[i][l],p);
                }else{
                    int scale=t.inverse[v[i]];
                    for(int l=0;l<4;l++)rows[i][l]=v[l]*scale%p;
                    ++r;
                    break;
                }
            }
        }
        if(r<4){
            cout<<p<<" "<<total<<" "<<r;
            for(int i=0;i<4;i++)if(rows[i][i])for(int j=0;j<4;j++)cout<<" "<<rows[i][j];
            cout<<"\n";
        }
    }
    return 0;
}
