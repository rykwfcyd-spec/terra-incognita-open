// All divisions that can have negative dividends round toward minus infinity.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using I = long long;
constexpr I G=10000,P=1000000000,T=14*G,L=1000000,W=100000000,U=100000;
I dens[T+1],tail[T+1],rad[6371],logs[4097],stats[5],l1[5000],l2[5000];
using Weights=vector<array<I,3>>;
Weights coarse(45),fine(180);
I floorq(I x,I y){return x/y-(x%y<0);}
I Q(I x){return x<0?P-tail[min(-x,T)]:tail[min(x,T)];}
I phi(I x){return dens[min(abs(x),T)];}
I loglower(I n){
    I k=0;
    while(n>=8192){n/=2; ++k;}
    while(n<4096){n*=2; --k;}
    return logs[n-4096]+k*logs[4096]+min(2*k,0LL);
}
I odds(I p){
    if(p<=0)return -80*L;
    p=min(p,P-1);
    return loglower(p)-loglower(P-p)-320;
}
I band(I x,I y,I a,I b){
    if(b<=a)return 0;
    I center=x+y<=a+b?x:y;
    return Q(a-center)-Q(b-center);
}
using Box=array<I,8>;
I value(Box z){
    auto [a,A,b,B,c,C,d,D]=z;
    I m=phi(a)-phi(C)-phi(D)-phi(0)+phi(b)+6;
    if(m<=0)return 0;
    I p=max(P/20,Q(D)+P/2-Q(b)+Q(A)-Q(c)-5);
    I q=min(19*P/20,Q(d)+P/2-Q(B)+Q(a)-Q(C)+5);
    if(p>q)return 0;
    I mid=(p+q)/200,t=P/100;
    I gamma=clamp(floorq((m/100)*(t-2*mid)*G,2*mid*(t-mid)),-2*G,2*G);
    I ar=clamp(gamma,a,A),br=clamp(-gamma,b,B);
    I upper=G*phi(ar)-gamma*Q(ar)
        -min(G*phi(c)-gamma*Q(c),G*phi(C)-gamma*Q(C))
        +G*phi(br)+gamma*Q(br)
        -min(G*phi(d)+gamma*Q(d),G*phi(D)+gamma*Q(D))
        -G*phi(0)-gamma*(P/2)+20*G;
    I best=0,h0=P*P;
    for(I x:{p,q}){
        I h=(x/100)*((P-x)/100);
        I s=clamp(floorq(upper+gamma*x+100*G-1,100*G),0LL,t);
        best=max(best,(s*s*G+h-1)/h);
        h0=min(h0,h);
    }
    I u=(m+99)/100;
    return min({6370LL,best,(u*u*G+h0-1)/h0});
}
bool first(Box z,I R,I h){
    auto [a,A,b,B,c,C,d,D]=z;
    I r=(10*R+16)/17;
    for(I x=-r+h/2;x<A+r+h/2;x+=h){
        I last=min(phi(a-x),phi(A-x))+min(phi(b+x),phi(B+x))
             -phi(max({c-x,x-C,0LL}))-phi(max({d+x,-x-D,0LL}))-phi(x)-6;
        if(last<=P/G*h/4)return false;
    }
    return true;
}
bool second(Box z,I R,I h,const Weights& wt){
    auto [a,A,b,B,c,C,d,D]=z;
    I start=-((R+h-1)/h),end=(A+R+h-1)/h,n=wt.size();
    assert(end-start+n+1<5000);
    for(I i=start;i<end+n;i++){
        I x=i*h,y=x+2*h;
        l1[i-start]=odds(Q(D+y)+band(x,y,-b,0)+band(x,y,A,c)-6);
    }
    for(I i=start-n;i<end;i++){
        I x=i*h,y=x+2*h;
        l2[i-start+n]=odds(Q(C-x)+band(x,y,0,a)+band(x,y,-d,-B)-6);
    }
    for(I j=0;j<end-start;j++){
        I t=-W*L/500;
        for(I i=n-1;i>=0;i--){
            I w=l1[j+i]+l2[j+n-1-i];
            if(t>0)t=t/U*wt[i][2];
            t+=w*wt[i][w>=0?0:1];
        }
        if(t<=0)return false;
    }
    return true;
}
I score(I x,I y){
    I divisor=x>=8*G?600:x>=6*G?150:x>=5*G?35:x>=4*G?10:x>=3*G?4:x>=2*G?2:1;
    return (y-x)/divisor;
}
void visit(Box z){
    auto& [a,A,b,B,c,C,d,D]=z;
    assert(a<=C&&b<=D);
    c=max(a,c); d=max(b,d); A=min(A,C); B=min(B,D);
    ++stats[0];
    I g=value(z);
    if(g<=2450){++stats[1];return;}
    I R=rad[g];
    array<I,4> widths={A-a,B-b,score(c,C),score(d,D)};
    auto it=max_element(widths.begin(),widths.end());
    if(*it<=5000 && first(z,R,1000)){
        ++stats[2];
        if(second(z,R,1000,coarse)){++stats[3];return;}
    }
    if(*it<=300 && first(z,R,250) && second(z,R,250,fine)){++stats[4];return;}
    assert(*it>10);
    int k=2*int(it-widths.begin());
    Box other=z;
    other[k]=z[k+1]=(z[k]+z[k+1])/2;
    visit(z);
    visit(other);
}
int main(){
    for(auto& x:dens)cin>>x;
    for(auto& x:tail)cin>>x;
    for(auto& x:rad)cin>>x;
    for(auto& x:logs)cin>>x;
    for(auto table:{&coarse,&fine})
        for(auto& row:*table)for(auto& x:row)cin>>x;
    if(!cin)return 1;
    visit({0,16000,0,16000,0,240000,0,240000});
    for(auto x:stats)cout<<x<<" ";
    cout<<endl;
}
