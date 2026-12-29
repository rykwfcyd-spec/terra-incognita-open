#include <bit>
#include <iostream>
#include <algorithm>
using namespace std;
using U=unsigned long long;
U bit(int i){return U(1)<<i;}
U bad[64][64][64], best;
int n,N,dim,mode;
int coord(int i,int a){return a==0?i%n:a==1?i/n%n:i/n/n;}
int code(int i){return coord(i,0)+16*coord(i,1)+256*coord(i,2);}
bool line(int i,int j,int k){
    for(int a=0;a<dim;a++)for(int b=0;b<a;b++)
        if((coord(j,a)-coord(i,a))*(coord(k,b)-coord(i,b))!=
           (coord(k,a)-coord(i,a))*(coord(j,b)-coord(i,b)))return false;
    return true;
}
U project(U x){
    // Collapse each group of four adjacent z coordinates.
    x|=x>>2; x|=x>>1;
    return x&0x1111111111111111ULL;
}
void search(U chosen,U free){
    int s=popcount(chosen);
    if(s>popcount(best))best=chosen;
    while(s+popcount(free)>popcount(best)){
        if(N==64 && popcount(project(chosen|free))+3<=popcount(best))return;
        int i=countr_zero(free);
        free&=free-1;
        U next=free;
        for(U a=chosen;a;a&=a-1){
            int j=countr_zero(a);
            next&=~bad[i][j][j];
            if(mode>=2)for(U b=a&(a-1);b;b&=b-1)
                next&=~bad[i][j][countr_zero(b)];
        }
        search(chosen|bit(i),next);
    }
}
void solve(int side,int dimension,int type){
    n=side;dim=dimension;mode=type;N=n*n*(dim==3?n:1);best=0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++){
        U &out=bad[i][j][k];out=0;
        if(i==j||i==k)continue;
        for(int l=0;l<N;l++){
            if(l==i||l==j||l==k)continue;
            int a=code(i),b=code(j),c=code(k),d=code(l);
            if(mode<2){
                if(j==k && (mode==0?(a+b==2*d||a+d==2*b||b+d==2*a):line(i,j,l)))out|=bit(l);
            }else if(j!=k && (a+b==c+d||a+c==b+d||a+d==b+c)
                     && (mode==2||!line(i,j,k)))out|=bit(l);
        }
    }
    search(0,~U(0)>>(64-N));
    cout<<mode<<" "<<dim<<" "<<n<<" "<<popcount(best)<<" "<<best<<endl;
}
int main(){
    for(int n=2;n<=4;n++)solve(n,3,3);
    for(int n=2;n<=6;n++)solve(n,2,2);
    for(int n=3;n<=7;n++)for(int m=0;m<2;m++)solve(n,2,m);
}
