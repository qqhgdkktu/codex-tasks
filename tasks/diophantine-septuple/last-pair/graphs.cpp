// Check the profile lemma for every labelled graph, independently of the proof.
#include <algorithm>
#include <array>
#include <iostream>
using namespace std;
int main(){
    array<int,22> dist{};
    for(int mask=0;mask<(1<<21);++mask){
        int G[7]={},e=0;
        for(int i=0;i<7;i++)for(int j=0;j<i;j++)
            if((mask>>e++)&1){G[i]|=1<<j;G[j]|=1<<i;}
        int outside=0;
        for(int i=0;i<7;i++)for(int j=0;j<i;j++){
            int b=(G[i]>>j)&1;
            int x=__builtin_popcount(G[i])-b,y=__builtin_popcount(G[j])-b;
            if(x>y)swap(x,y);
            bool seen=!(G[i]&G[j]) && (b?(x==0&&y==1):((x==0||x==1)&&(y==1||y==2)));
            outside+=!seen;
        }
        dist[outside]++;
    }
    for(int b=0;b<=21;b++)cout<<b<<" "<<dist[b]<<"\n";
    return (dist[0]||dist[1]||dist[2]||dist[3]!=1680)?1:0;
}
