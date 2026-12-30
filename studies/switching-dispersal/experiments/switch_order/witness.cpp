#include "partition.hpp"
#include <fstream>
#include <sstream>
#include <iomanip>
// s, w=b/(1-q), z=sqrt(q/(1+sqrt(1-q^2))), y
struct Check {
    vector<double> a;
    uint64_t boxes=0;
    bool proof(const Region& r,int depth=0){
        boxes++;
        auto S=r.z[0].ball(),W=r.z[1].ball(),Z=r.z[2].ball(),Y=r.z[3].ball();
        auto qbound=[](double z){Ball u=sq(Ball(z));return 2*u/(1+sq(u));};
        auto qb=range(qbound(r.z[2].lo).lo(),qbound(r.z[2].hi).hi());
        auto bb=W*(1-qb);
        if(bb.lo()>1|| (sq(S)*sq(bb)-2*qb).lo()>0)return true;
        auto s=Aff::var(S,0),w=Aff::var(W,1),z=Aff::var(Z,2),y=Aff::var(Y,3);
        Aff x=s*s,u=z*z,q=2*u/(1+u*u),b=w*(1-q);
        auto term=[&](Aff t){
            Aff h=(1-t)*(1+x*t)/(1+b*x*t);
            Aff f=t+b*h;
            // Horner divided difference (P(f)-P(t))/b.
            Aff P=0,R=0;
            for(int j=(int)a.size();j>=1;j--){
                P=P*t+a[j-1]*(j%2?w:Aff(1));
                R=R*f+h*P;
            }
            return R;
        };
        Aff odd=0;
        for(int j=(int)a.size()-1;j>=0;j--)odd=odd*y+(j%2?0.:a[j]);
        odd=odd*y;
        Aff h=y*y-Aff(root(2))*z*y/s-odd+((1+q)*term(y)+(1-q)*term(-y))*.5;
        Ball value=h.hull();
        if(value.ok()&&value.lo()>0)return true;
        if(depth>=65|| (value.ok()&&value.hi()<0)){
            std::cout<<"unresolved "<<r<<" "<<value<<std::endl;
            return false;
        }
        double weights[]={S.r*3,W.r*(.4+1-qb.m),Z.r*(1.5+2*W.m),Y.r};
        int i=int(std::max_element(weights,weights+4)-weights);
        return proof(r.half(i,false),depth+1)&&proof(r.half(i,true),depth+1);
    }
};
int main(int argc,char**argv){
    if(argc!=2)return 2;
    std::cout<<std::setprecision(14);
    std::ifstream input(argv[1]);
    constexpr int first[]={918,918,918,918,935,948,960,970,980,990};
    constexpr int cuts[]={31,150,400,650,760,840,1000,1220,1500,1940,2400};
    auto seg=[](int i,int j){return Segment{(Ball(i)/1000).lo(),(Ball(j)/1000).hi()};};
    uint64_t total=0;
    int count=0;
    for(int i=0;i<10;i++){
        int start=0;
        while(start<1000){
            int s,w0,w1,z0,z1,n;
            if(!(input>>s>>w0>>w1>>z0>>z1>>n)||s!=first[i]||w0!=cuts[i]||w1!=cuts[i+1]||z0!=start||z1<=z0||z1>1000||n<1||n>64)return 2;
            Check c;c.a.resize(n);
            for(auto& a:c.a){int k;if(!(input>>k))return 2;a=k/1.e7;}
            Region r;
            r.z[0]=seg(s,996);r.z[1]=seg(w0,w1);r.z[2]=seg(z0,z1);r.z[3]={-1,1};
            if(!c.proof(r)){std::cout<<"witness "<<count+1<<" not established\n";return 1;}
            total+=c.boxes;count++;start=z1;
        }
        std::cout<<cuts[i+1]<<" "<<total<<std::endl;
    }
    std::cout<<"COVERED with "<<count<<" polynomials, "<<total<<" boxes\n";
}
