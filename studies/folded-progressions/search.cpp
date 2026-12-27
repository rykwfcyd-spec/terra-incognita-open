#include <cstdlib>
#include <bit>
#include <iostream>
#include <algorithm>
using namespace std;
using U=unsigned long long;
U bit(int i){return U(1)<<i;}
int d,base,local,exact;
#include <set>
#include <tuple>
set<tuple<int,int,int,int,int,int>> stats;
int tri;
bool triangle(U S){
    U same[32]={},diff[32]={};
    for(U a=S;a;a&=a-1){
        int x=countr_zero(a);
        for(U b=S;b;b&=b-1){
            int z=countr_zero(b);
            if(x==z||(x+z)%2)continue;
            int y=(x+z)/2;
            if(S&bit(y))diff[x]|=bit(z);
            if(S&bit((y+d/2)%d))same[x]|=bit(z);
        }
    }
    for(U a=S;a;a&=a-1){
        int x=countr_zero(a);
        for(U b=diff[x];b;b&=b-1){
            int z=countr_zero(b);
            if((diff[x]&diff[z])||(same[x]&same[z]))return true;
        }
    }
    return false;
}

int parent_[32],label[32];
int root(int x){
    int p=parent_[x];
    if(p==x)return x;
    parent_[x]=root(p);
    label[x]^=label[p];
    return parent_[x];
}
bool consistent(U S,U R){
    for(int i=0;i<d;i++){parent_[i]=i;label[i]=0;}
    for(U a=S;a;a&=a-1){
        int y=countr_zero(a),t=2*y%d;
        U paired=S&((R|(R<<d))>>(d-1-t));
        for(U b=paired;b;b&=b-1){
            int x=countr_zero(b),z=(2*y+d-x)%d;
            if(x>=z)continue;
            int i=root(x),j=root(z);
            int l=label[x]^label[z]^(x+z==2*y);
            if(i==j){if(l)return false;}
            else {parent_[i]=j;label[i]=l;}
        }
    }
    return true;
}
// S holds the support. R reverses its d bits. Rotating R reflects S about y.
void visit(U S,U R,int next){
    int edges=0; U opposite=S&((S<<d/2)|(S>>d/2)),forced=opposite;
    for(U a=S;a;a&=a-1){
        int y=countr_zero(a),t=2*y%d;
        U endpoints=S&((R|(R<<d))>>(d-1-t))&~(bit(y)|bit((y+d/2)%d));
        if(endpoints && (opposite&bit(y)))return;
        edges+=popcount(endpoints)/2;forced|=endpoints;
    }
    int k=2*popcount(S)-popcount(forced);
    if(k>base){
        local=max(local,k);
        if(!triangle(S))tri=max(tri,k);
        if(consistent(S,R)){
            for(U a=forced;a;a&=a-1){
                int x=countr_zero(a), deg=0;
                for(U b=forced;b;b&=b-1){
                    int z=countr_zero(b);
                    if(x==z)continue;
                    bool adj=abs(x-z)==d/2;
                    if((x+z)%2==0){
                        int y=(x+z)/2;
                        adj|=bool(S&(bit(y)|bit((y+d/2)%d)));
                    }
                    deg+=adj;
                }
                int type=(opposite&bit(x)) ? 1 : 0;
                stats.emplace(k,popcount(forced),popcount(opposite)/2,edges,type,deg);
            }
            exact=max(exact,k);
        }
    }
    // Each additional residue contributes at most two. Existing constraints persist.
    for(int i=next;i<d && k+2*(d-i)>base;i++)
        visit(S|bit(i),R|bit(d-1-i),i+1);
}
void classify(int half,int copy){
    d=half;
    stats.clear();
    tri=base=local=exact=copy;
    visit(1,bit(d-1),1);
    cout<<"bounds "<<d<<" "<<base<<" "<<local<<" "<<tri<<" "<<exact<<endl;
    for(auto [v,f,o,e,t,g]:stats)
        cout<<"shape "<<d<<" "<<v<<" "<<f<<" "<<o<<" "<<e<<" "<<t<<" "<<g<<endl;
}

// Independent direct search in the original circle.
U ban[64][64],best;
void visit(U taken,U pool){
    int count=popcount(taken);
    if(count>popcount(best))best=taken;
    while(count+popcount(pool)>popcount(best)){
        int i=countr_zero(pool);pool&=pool-1;
        U next=pool&~ban[i][i];
        for(U a=taken;a;a&=a-1)next&=~ban[i][countr_zero(a)];
        visit(taken|bit(i),next);
    }
}
int solve(int n,bool extra){
    best=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        U &b=ban[i][j];b=0;
        if(i==j){
            if(extra&&n%2==0)b=bit((i+n/2)%n);
            continue;
        }
        for(int k=0;k<n;k++)if(i!=k&&j!=k){
            bool ap=false;
            for(int m:{i,j,k})if((3*m-i-j-k)%n==0)ap=true;
            if(ap)b|=bit(k);
        }
    }
    U all=~U(0)>>(64-n);
    visit(1,all&~(1|ban[0][0]));
    return popcount(best);
}
int main(){
    for(int n=3;n<=32;n++){
        int copy=2*solve(n,true),full=solve(2*n,false);
        cout<<"direct "<<n<<" "<<copy<<" "<<full<<endl;
        if(n%2==0)classify(n,copy);
    }
}
