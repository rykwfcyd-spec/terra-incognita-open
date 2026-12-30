// Independent exclusion for x >= 27/32, delta >= .01 by geometric holding times.
#include "bound.hpp"
#include <memory>
#include <map>
#include <iomanip>
// All transcendental bounds below use polynomials and binary rescaling.
Ball logSmall(Ball x){
    if(!(x.lo()>.49&&x.hi()<2.01))throw std::domain_error("logSmall");
    Ball u=(x-1)/(x+1),p=sq(u),v=0;
    if(!(u.mag()<.34))throw std::domain_error("log series");
    for(int i=39;i>0;i-=2)v=1/Ball(i)+p*v;
    return widen(2*u*v,1.e-19);
}
Ball logPos(Ball x){
    if(!(x.lo()>0&&x.ok()))throw std::domain_error("log domain");
    static const Ball log2=logSmall(2);
    int e=0;
    while(x.m<1){x=x*2;e--;}
    while(x.m>=2){x=x*.5;e++;}
    return e*log2+logSmall(x);
}
Ball exponential(Ball t){
    Ball u=t/16,v=1;
    if(!(u.mag()<.7))throw std::domain_error("exp domain");
    for(int i=20;i>0;i--)v=1+u*v/i;
    v=widen(v,1.e-19);
    for(int i=0;i<4;i++)v=sq(v);
    return v;
}
struct Lookup{
    static constexpr int per=16384,limit=per*16;
    vector<Ball> c;
    Lookup():c(limit+1){
        Ball y=exponential(-1./per),v=1;
        for(int i=0;i<=limit;i++){
            c[i]=1-v;
            v=v*y;
        }
    }
    double lower(double x)const{
        if(x<=0)return 0;
        return max(0.,c[x>=16?limit:int(x*per)].lo());
    }
    double upper(double x)const{
        if(x<=0)return 0;
        if(x>=16)return 1;
        return min(1.,c[int(x*per)+1].hi());
    }
};
struct Grid {
    int N;
    double c0,c1,H0,H1;
    // threshold in gap units and lower kernel
    Mat t0,t1,m;
    Grid(int n,double a,double b):
        N(n),c0(a),c1(b),t0(n+1,n+1),t1(n+1,n+1),m(n+1,n+1){
        H0=(-2*logPos(b)).lo();
        H1=(-2*logPos(a)).hi();
        vector<Ball> e0(n+1),e1(n+1);
        for(int h=0;h<2;h++){
            Ball H=h?H1:H0;
            auto& e=h?e1:e0;
            auto& t=h?t1:t0;
            vector<Ball> A(n+1),B(n+1);
            for(int i=0;i<=n;i++){
                Ball z=Ball(i*i)/(n*n);
                e[i]=exponential(H*z);
                if(i<n)A[i]=logPos(exponential(H*(1-z))-1);
                if(i>0)B[i]=logPos(e[i]-1);
            }
            for(int i=1;i<=n;i++)for(int j=0;j<=n;j++)if(i*i+j*j<n*n){
                Ball T=A[j]-B[i];
                t[i][j]=max(0.,h?T.hi():T.lo());
            }
        }
        for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
            bool pos=i*i+j*j<=n*n;
            auto& e=pos?e1:e0;
            auto& f=pos?e0:e1;
            Ball num=1-f[i]*f[j]/f[n],den=e[i]+e[j]-1-e[i]*e[j]/e[n];
            // For a negative numerator divide its lower endpoint by the lower denominator.
            Ball lo=Ball(num.lo())/den;
            if(!(den.lo()>0&&lo.ok()))throw std::domain_error("kernel");
            m[i][j]=max(-1.,lo.lo());
        }
    }
};
struct Gap {
    double u,v;   // lambda
    double p0,p1,d0,d1,alpha0,alpha1;
    Ball scale;   // upper bound on tanh(lambda/2)/lambda
    bool empty=false;
    Gap(double l0,double l1,double a,double b):u(a),v(b){
        auto zeta=[](double x){
            if(x==0)return Ball(0);
            Ball y=exponential(-x/2);
            return (1-sq(y))/(1+sq(y));
        };
        Ball z0=zeta(u),z1=zeta(v);
        p0=max(0.,(l0*z0).lo());
        p1=min(.5,(l1*z1).hi());
        if(p0>.5){empty=true;return;}
        if(!(p1>0&&p0<=p1))throw std::domain_error("probability");
        d0=max(0.,(-logPos(1-Ball(p0))).lo());
        d1=(-logPos(1-Ball(p1))).hi();
        scale=u==0?Ball(.5):z0/u;
        alpha0=(Ball(l0)*(z1/v)*(p0?Ball(d0)/p0:Ball(1))).lo();
        alpha1=(Ball(l1)*scale*(Ball(d1)/p1)).hi();
        if(!(alpha0>0&&alpha1>=alpha0&&std::isfinite(alpha1)))throw std::domain_error("rates");
    }
    double lower(const Lookup& c,double t)const{
        double f1=down(alpha0*down(t-v));
        double f2=down(d0*std::floor(down(t/v)));
        return c.lower(max(f1,f2));
    }
    double upper(const Lookup& c,double t)const{
        double f1=up(alpha1*t);
        if(u==0)return c.upper(f1);
        double f2=up(d1*std::floor(up(t/u)));
        return c.upper(min(f1,f2));
    }
};
struct Check {
    int n;
    std::map<std::pair<double,double>,std::unique_ptr<Grid>> storage;
    Lookup cdf;
    long long count=0,success=0,iterations=0;
    int depth=0;
    double margin=1;
    double closest=-2;
    Mat lo,hi;
    explicit Check(int N):n(N),lo(N+1,N+1),hi(N+1,N+1){}
    Grid& get(double a,double b){
        auto &g=storage[{a,b}];
        if(!g)g=std::make_unique<Grid>(n,a,b);
        return *g;
    }
    bool verify(Grid& g,double l0,double l1,Gap& gap){
        double H=g.H1;
        Ball c=g.c1;
        double beta=(2*sq(c)/(1-sq(c))*gap.scale).hi();
        // -f_L <= E [v (K-1)/(e^v+K-1)]. The unimodal integrand has
        // integral <= H^2/2 + 2 and maximum <= H-2.
        double b1=min(up(H-2),(Ball(l1)*gap.scale*(sq(H)/2+2)+Ball(gap.p1)*(Ball(H)-2)).hi());
        double target=(Ball(min(.5,(c/((1+c)*l0)).hi()))+Ball(beta)*b1).hi();
        for(int i=1;i<=n;i++)for(int j=0;j<=n;j++){
            lo[i][j]=gap.lower(cdf,g.t0[i][j]);
            hi[i][j]=(i==1?(j<n?1.:0.):gap.upper(cdf,g.t1[i-1][j]));
        }
        // Iterate certified stochastic lower and upper bounds on U/H.
        vector<double> a(n+1),b(n+1),x(n+2),y(n+2);
        a[0]=b[n]=1;x[0]=y[0]=1;
        for(int k=1;k<=26;k++){
            iterations++;
            for(int i=1;i<=n;i++){
                double w=0,z=0;
                for(int j=0;j<=n;j++){
                    w+=b[j]*lo[i][j];
                    z+=a[j]*hi[i][j];
                }
                x[i]=max(0.,w-1.e-10);
                y[i]=min(y[i-1],z+1.e-10);
            }
            for(int i=n;i>=1;i--)x[i]=max(x[i],x[i+1]);
            for(int i=0;i<=n;i++){
                a[i]=x[i]-x[i+1];
                b[i]=y[i]-y[i+1];
            }
            if(k%2==0&&k<26)continue;
            double s=0;
            for(int i=0;i<=n;i++){
                double z=0;
                for(int j=0;j<=n;j++)z+=b[j]*g.m[i][j];
                s+=z*b[i];
            }
            closest=down(down(s-1.e-10)-target);
            if(closest>0){margin=min(margin,closest);return true;}
            if(k==5&&closest<-.15)return false;
            if(k==11&&closest<-.025)return false;
        }
        return false;
    }
    bool run(double c0,double c1,double l0,double l1,double u=0,double v=16,int k=0){
        count++;
        depth=max(k,depth);
        l0=max(l0,(2*Ball(c0)/(1+Ball(c0))).lo());
        if(l0>l1)return true;
        double w[3]={(c1-c0)/c1, (l1-l0)/l1, (v-u)/(.35+v)*.55};
        int j=int(std::max_element(w,w+3)-w);
        if(w[j]<.42||k>28){
            Gap gap(l0,l1,u,v);
            if(gap.empty)return true;
            if(verify(get(c0,c1),l0,l1,gap)){success++;return true;}
            if(k>=42){
                std::cout<<"unresolved c "<<c0<<" "<<c1<<" l "<<l0<<" "<<l1<<" lambda "<<u<<" "<<v<<" margin "<<closest<<std::endl;
                return false;
            }
        }
        if(j==0){double h=(c0+c1)/2;return run(h,c1,l0,l1,u,v,k+1)&&run(c0,h,l0,l1,u,v,k+1);}
        if(j==1){double h=(l0+l1)/2;return run(c0,c1,h,l1,u,v,k+1)&&run(c0,c1,l0,h,u,v,k+1);}
        double h=(u+v)/2;
        return run(c0,c1,l0,l1,u,h,k+1)&&run(c0,c1,l0,l1,h,v,k+1);
    }
};
int main(int argc,char**argv){
    const int n=argc>1?atoi(argv[1]):96;
    if(n<8||n>512)return 2;
    std::cout<<std::setprecision(12);
    Check ck(n);
    constexpr int cuts[]={935,948,960,970,980,990};
    constexpr int w[]={760,840,1000,1220,1500,1940,2400};
    auto start=std::chrono::steady_clock::now();
    Ball upper=Ball(5)/59;
    for(int i=0;i<7;i++){
        Ball a=Ball(i==6?996:cuts[i])/1000;
        Ball lower=i==6?Ball(1)/root(40001):(1-sq(a))/(1+sq(a));
        double lmax=((1+upper)*500/w[i]).hi();
        bool ok=ck.run(lower.lo(),upper.hi(),0,lmax);
        std::cout<<"band "<<i+1<<" boxes "<<ck.count<<" success "<<ck.success<<" grids "<<ck.storage.size()
                 <<" iterations "<<ck.iterations<<" depth "<<ck.depth<<" margin "<<ck.margin
                 <<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
        if(!ok)return 1;
        upper=lower;
    }
    std::cout<<"COVERED, grid "<<n<<std::endl;
}
