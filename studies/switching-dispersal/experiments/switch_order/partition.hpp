#pragma once
#include "affine.hpp"
struct Segment {
    double lo=0,hi=1;
    double length()const{return hi-lo;}
    Ball ball()const{return range(lo,hi);}
    bool cut(Ball u){
        lo=max(lo,u.lo());hi=min(hi,u.hi());return lo<=hi;
    }
};
struct Region {
    // x,b,q,v, intersected with v*(1-q+b)=b
    Segment z[4];
    bool trim(){
        auto& b=z[1];auto& q=z[2];auto& v=z[3];
        for(int i=0;i<3;i++){
            if(b.hi>0)v.hi=min(v.hi,up(b.hi/down(b.hi+(1-q.hi))));
            else if(q.hi<1)v.hi=0;
            if(b.lo>0)v.lo=max(v.lo,down(b.lo/up(b.lo+(1-q.lo))));
            if(v.lo>0)q.lo=max(q.lo,down(1-up(b.hi*up(1-v.lo)/v.lo)));
            if(v.hi>0)q.hi=min(q.hi,up(1-down(b.lo*down(1-v.hi)/v.hi)));
            if(v.lo<1)b.lo=max(b.lo,down(v.lo*down(1-q.hi)/up(1-v.lo)));
            if(v.hi<1)b.hi=min(b.hi,up(v.hi*up(1-q.lo)/down(1-v.hi)));
            if(b.hi<b.lo||q.hi<q.lo||v.hi<v.lo)return false;
        }
        return true;
    }
    Box box()const{
        auto x=z[0].ball(),b=z[1].ball(),q=z[2].ball(),v=z[3].ball();
        return {x,b,v,q,1-q+b};
    }
    Region half(int i,bool right)const{
        auto r=*this;
        double y=std::midpoint(z[i].lo,z[i].hi);
        (right?r.z[i].lo:r.z[i].hi)=y;
        return r;
    }
};
inline std::ostream& operator<<(std::ostream& out, const Region& r){
    for(auto z:r.z)out<<" ["<<z.lo<<","<<z.hi<<"]";
    return out;
}
inline bool impossible(const Box& z){
    Ball x=z.X,b=z.B,v=z.V,q=z.Q,w=z.W,r=z.r.v;
    Ball rat=root(2*q/(1+root(1-q*q))/x);
    if(x.lo()<=0||!rat.ok())return false;
    // At stationarity E Y^2 / E Y <= rat.
    double l=1;
    if(q.hi()<1&&v.hi()<1)l=min(l,(2*v/(1-v)).hi());
    Ball u=range(0.,max(0.,l));
    Ball max2=range(0.,min(1.,max(0.,(rat*u).hi())));
    Ball lower=1-r*x*max2-b*x*q*u;
    if((1-q*r).lo()<0)lower=range(lower.lo(),max(1.,lower.hi()));
    if(v.hi()>=1)return false;
    Ball lhs=2*r*q+(1-r*q)*lower;
    Ball rhs=rat*((1-x)*(1+r)+2*r*x*(6*q*v/(1-v)+2*b));
    if(lhs.lo()>rhs.hi())return true;
    // At stationarity x E Y^2 <= q.  E Y^2 >= b^2/2 by stochastic order.
    return (x*b*b).lo()>2*q.hi();
}
struct Work {
    const Panel& p;
    const Tail& tail;
    long long calls=0,pass=0;
    int depth=0;
    bool verbose=false;
    SavedProjection cache;
    long long maxCalls=1000000;
    bool prove(Region region,int lvl=0){
        if(!region.trim())return true;
        depth=max(depth,lvl);
        auto u=region.box();
        if(impossible(u))return true;
        double x=region.z[0].length(),b=region.z[1].length(),q=region.z[2].length(),v=region.z[3].length();
        double weight[4]={x/(1-u.X.m),b/(.12+u.B.m*(1-u.B.m)),q, v*1.6};
        int i=int(std::max_element(weight,weight+4)-weight);
        Verdict s;
        if(weight[i]<.18||lvl>16){
            ++calls;
            s=u.V.lo()<.02?decide(p,tail,u,true):advanced(p,tail,u,cache);
            if(s.ok){pass++;return true;}
            if(lvl>=56||calls>=maxCalls){
                if(verbose)std::cout<<"undecided "<<s.status<<" "<<region<<" K="<<s.K<<" D="<<s.D<<" T="<<s.T<<" U="<<s.U<<"\n";
                return false;
            }
        }
        return prove(region.half(i,false),lvl+1)&&prove(region.half(i,true),lvl+1);
    }
};
