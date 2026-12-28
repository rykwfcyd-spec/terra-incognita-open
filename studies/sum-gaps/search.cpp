#include <bit>
#include <iostream>
#include <algorithm>
#include <vector>
#include <array>
using namespace std;
using U=unsigned long long;
U bit(int i){return U(1)<<i;}
int first[6], numberAtFirst[6],cyc[32];
// A contains zero. R is the reflection in 31. D stores positive differences.
void extend(int d,U A,U R,U S,U D,int period){
    if(period){
        U mask=bit(period)-1;
        int gap=popcount((S|(S>>period))&mask)-popcount((D|(D>>period))&mask);
        cyc[period]=max(cyc[period],gap);
    }else{
        int g=popcount(S)-2*popcount(D)+1;
        if(g>5)throw g;
        if(g>0){
            if(!first[g]||d<first[g]){first[g]=d;numberAtFirst[g]=0;}
            if(first[g]==d)numberAtFirst[g]++;
        }
    }
    for(int i=d+1;i<=(period?period-2:31);i++){
        U a=A|bit(i),r=R|bit(31-i);
        U dif=R>>(31-i);
        if(period){
            // offset period encodes both signs without negative shifts
            U plus=A<<i;
            U minus=A<<(period-i);
            U forward=r>>(31-i);
            extend(i,a,r,S|plus|bit(2*i),D|minus|forward,period);
        }else extend(i,a,r,S|(a<<i),D|dif,0);
    }
}
using Row=array<int,4>;
void group(int n,int kind){
    // cyclic, dihedral, direct product, elementary, dicyclic, alternating
    vector<Row> perm;
    Row t={0,1,2,3};
    do{
        int count=0;
        for(int i=0;i<4;i++)for(int j=0;j<i;j++)count+=t[j]>t[i];
        if(count%2==0)perm.push_back(t);
    }while(next_permutation(t.begin(),t.end()));
    int m=n/2, size=1<<n;
    vector<int> inv(n),rev(size),un(size);
    int op[18][18];
    for(int a=0;a<n;a++)for(int b=0;b<n;b++){
        int c=(a+b)%n;
        if(kind==1||kind==4)
            c=((a%m+(a/m?-1:1)*(b%m)+m+(kind==4&&a>=m&&b>=m?m/2:0))%m)+m*((a/m)^(b/m));
        if(kind==2)c=(a+b)%m+m*((a/m)^(b/m));
        if(kind==3)c=a^b;
        if(kind==5){
            Row p;
            for(int i=0;i<4;i++)p[i]=perm[a][perm[b][i]];
            c=find(perm.begin(),perm.end(),p)-perm.begin();
        }
        op[a][b]=c;
        if(!c)inv[a]=b;
    }
    for(int b=1;b<size;b++)rev[b]=rev[b&(b-1)]|(1<<inv[countr_zero(unsigned(b))]);
    int best=0,sub=0,ref=0,rot=0;
    for(int a=1;a<size;a+=2){
        // In a cyclic group, translating A preserves both cardinalities.
        if(kind==0){
            unsigned least=a;
            for(int i=1;i<n;i++)
                least=min(least,((unsigned(a)<<i)|(unsigned(a)>>(n-i)))&unsigned(size-1));
            if(least<unsigned(a))continue;
        }
        int col[18]={};
        for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(a>>i&1)col[j]|=1<<op[i][j];
        int top=0;
        for(int b=1;b<size;b++)un[b]=un[b&(b-1)]|col[countr_zero(unsigned(b))];
        for(int b=1;b<size;b++)top=max(top,popcount(unsigned(un[b]))-popcount(unsigned(un[rev[b]])));
        best=max(best,top);
        if(un[a]==a)sub=max(sub,top);
        if(kind==1&&popcount(unsigned(a))==2){
            if(a>>m)ref=max(ref,top);else rot=max(rot,top);
        }
    }
    cout<<"group "<<kind<<" "<<n<<" "<<best<<" "<<sub<<" "<<ref<<" "<<rot<<endl;
}
int main(){
    extend(0,1,bit(31),1,1,0);
    for(int i=1;i<=5;i++)cout<<"first "<<i<<" "<<first[i]<<" "<<numberAtFirst[i]<<endl;
    for(int n=3;n<=31;n++){
        extend(0,1,bit(31),1,1,n);
        cout<<"cycle "<<n<<" "<<cyc[n]<<endl;
    }
    for(int n=3;n<=17;n++)group(n,0);
    for(int n=4;n<=14;n+=2)group(n,1);
    for(int n:{8,12})for(int k:{2,4})group(n,k);
    group(8,3);group(12,5);
}
