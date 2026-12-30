#include "partition.hpp"
using std::cout;
struct Stats{
    long long n=0,calls=0,pass=0;int depth=0;
    std::chrono::steady_clock::time_point start=std::chrono::steady_clock::now();
    double dt()const{return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
    void say()const{
        cout<<" panels="<<n<<" systems="<<calls<<" leaves="<<pass<<" depth="<<depth<<" seconds="<<dt()<<std::endl;
    }
};
bool sheet(Stats& stats,Region r,int n,int deg,int level){
    auto p=r.box();double x=p.X.hi();
    auto bs=nodes(x+1e-9,n);
    auto b=bump(p.B.r*1.000001);
    auto a=bump(p.X.r*1.000001);

    Panel panel(bs,{p.X.m,a},{p.B.m,b},deg);
    Tail tail(bs,panel.X.hi());
    Work w{panel,tail};w.verbose=(level>=4);w.maxCalls=500000000;
    bool ok=panel.ok&&w.prove(r);
    stats.calls+=w.calls;stats.pass+=w.pass;stats.depth=max(stats.depth,w.depth);
    stats.n+=1;
    if(!ok){
        cout<<"refine "<<level<<" "<<r<<" n="<<n<<" tail="<<tail.u2<<" err="<<panel.err.back().v<<" db="<<panel.err.back().b<<std::endl;
        if(level>=4)return false;
        if(w.depth>=56&&tail.u2>1e-20&&level==0)
            return sheet(stats,r,n+6,deg+1,level+1);
        int i=panel.err.back().b*b>=panel.err.back().x*a;
        return sheet(stats,r.half(i,false),n,deg+1,level+1)&&sheet(stats,r.half(i,true),n,deg+1,level+1);
    }
    return true;
}
int main(int argc,char**argv){
    // Endpoints are integer multiples of 1/4096, except the optional full right endpoint.
    if(argc<8)return 2;
    int a=atoi(argv[1]),b=atoi(argv[2]),ax=atoi(argv[3]),ab=atoi(argv[4]),n1=atoi(argv[5]),n2=atoi(argv[6]),degree=atoi(argv[7]);
    int bottom=(argc>8?atoi(argv[8]):0),top=(argc>9?atoi(argv[9]):4096);
    if(a<0||a>=b||b>4056||ax<1||ab<1||n1<4||n2<4||n1>300||n2>300||degree<1||degree>20||bottom<0||top>4096||bottom>=top)return 2;
    cout.precision(12);
    Stats stats;
    try{
        for(int i=a;i<b;i+=ax){
            for(int j=bottom;j<top;){
                int step=(j<32?min(ab,32):ab);
                auto end=min(j+step,top);
                Region r;
                r.z[0]={i/4096.,min(i+ax,b)/4096.};
                r.z[1]={j/4096.,end/4096.};
                if(!sheet(stats,r,j<96?n2:n1,degree,0)){stats.say();return 1;}
                j=end;
            }
            cout<<"x1="<<min(i+ax,b)<<"/4096";stats.say();
        }
        cout<<"COVERED ["<<a<<","<<b<<"] x ["<<bottom<<","<<top<<"] /4096";stats.say();
    }catch(std::exception& e){cout<<e.what()<<std::endl;return 1;}
}
