#pragma once
#include "panel.hpp"
// All real choices of the nodes are admissible. The mesh is used only
// to bound the product and its derivative, not to decide a sign by sampling.
inline Basis nodes(double xmax,int n){
    vector<double>a(n);
    for(int j=3;j<n;j++){
        double t=(j-2.5)/(n-3);
        double f=0.5-0.5*std::cos(3.141592653589793*t);
        double blend=.20*std::pow(xmax,6);
        a[j]=std::tanh(std::atanh(xmax)*(f+blend*(t-f)));
    }
    return Basis(a);
}
struct Tail {
    double x,g,u0,u1,u2,l;
    Tail(const Basis& bs,double xmax){
        x=xmax;g=down(1-x);
        if(x>0.99011||bs.a[1]!=0||bs.a[2]!=0)throw std::invalid_argument("tail range");
        l=x<.5?1.3:x<.8?1.7:x<.9?2.0:3.1;
        double r0=0,r1=0;
        int intervals=32*bs.n;
        // In each interval use exact monotonicity of (z-a)/(1-a*z).
        double a=0;
        for(int k=1;k<=intervals;k++){
            double b=k==intervals?x:std::tanh(std::atanh(x)*k/intervals);
            if(b<a||b>x)throw std::invalid_argument("node order");
            double h=1,d=0;
            for(int i=3;i<bs.n;i++){
                double t=bs.a[i],den=(1-Ball(t)*b).lo();
                double f=bump(max(abs((a-t)/(1-Ball(t)*a).lo()),abs((b-t)/den)));
                double df=up((1-sq(Ball(t))).hi()/(den*den));
                d=bump(d*f+h*df);h=bump(h*f);
            }
            r0=max(r0,h);r1=max(r1,d);a=b;
        }
        u0=bump(r0/sqrt(g));
        u1=bump(((3*r0+r1)+2*r0/g)/sqrt(g));
        u2=bump(8*u0+2*u1);
    }
    // Triple of norm bounds (value, D, T).
    Error bound(double vl,double vh,int d)const{
        vl=max(0.,vl);
        vh=min(1.,vh);
        double m=up(725760/(g*g*g));
        double u=d==1?vh*vh:vh;
        double j=d==1?vh:1;
        double a0=bump(m*u),a1=bump(m*j*powi(1+2*Ball(l),6).hi());
        if(vl>1e-40){
            double b=d==1?1/vl:1/(vl*vl);
            a0=min(a0,bump(b));a1=min(a1,bump(b/vl));
        }
        double r=bump(a0*u0);
        return {r,bump(d*r+(2*u1+(1+2/(g*g))*u2)*a0),
                   bump(d*r+u2*l*a1/g)};
    }
};
struct Diff {
    Ball v,d,t;
    Diff()=default;
    Diff(double x):v(x){}
    Diff(Ball x,Ball y=0,Ball z=0):v(x),d(y),t(z){}
};
inline Diff operator+(Diff a,Diff b){return {a.v+b.v,a.d+b.d,a.t+b.t};}
inline Diff operator-(Diff a){return {-a.v,-a.d,-a.t};}
inline Diff operator-(Diff a,Diff b){return a+(-b);}
inline Diff operator*(Diff a,Diff b){return {a.v*b.v,a.v*b.d+a.d*b.v,a.v*b.t+a.t*b.v};}
inline Diff operator/(Diff a,Diff b){
    Ball q=a.v/b.v;
    return {q,(a.d-q*b.d)/b.v,(a.t-q*b.t)/b.v};
}
inline Diff square(Diff a){return a*a;}
inline Diff addError(Diff a,Error e){return {widen(a.v,e.v),widen(a.d,e.x),widen(a.t,e.b)};}
struct Box {
    Ball X,B,V,Q,W;
    Diff x,b,v,q,w,r;
    Box(Ball xx,Ball bb,Ball vv,Ball qq,Ball ww):X(xx),B(bb),V(vv),Q(qq),W(ww){
        x={xx,xx*(2-bb*(1-xx)),0};
        b={bb,-bb*(1-bb),0}; v={vv,-(1-bb)*vv*(1-vv),vv};
        q={qq,0,ww}; w={ww,b.d,-ww}; r=1-b*(1-x);
    }
    static Box left(Ball x,Ball v,Ball q){
        Ball w=(1-q)/(1-v);
        return {x,v*w,v,q,w};
    }
    static Box right(Ball x,Ball b,Ball p){
        return {x,b,1/(1+p),1-b*p,b*(1+p)};
    }
};
// Projection onto the complete orthonormal tail B_N(z) z^k.
inline vector<Error> tailRhs(const Basis& bs,const Box& u,Error R){
    double s=down(sqrt(max(u.X.lo(),.0625))),sm=up(sqrt(max(u.X.hi(),.0625)));
    double h=up(1/(1-Ball(sm)*u.B.hi()).lo()),sum=0;
    vector<Error> out(2*bs.n);
    for(int i=0;i<bs.n;i++){
        double a=bs.a[i],w=down(1-a);
        double h1=bump((2+2*sum+2*a/w)/w);
        double c=up(4*h1/s);
        if(u.B.lo()>1.e-30)c=min(c,up(2/(w*s*u.B.lo())));
        double dc=up(4*h*h1/s+2*c);
        Error e={bump(2*c*R.v),bump(2*(c*R.x+dc*R.v)),bump(2*c*(R.b+u.W.mag()*R.v))};
        out[2*i+1]=e;
        out[2*i]=Error{bump(u.V.mag()*e.v),bump(u.V.mag()*e.x+u.v.d.mag()*e.v),bump(u.V.mag()*(e.b+e.v))};
        sum=bump(sum+up((1+a)/w));
    }
    return out;
}
// RHS of the moment system, or the system for (M-M0)/v if reduced.
// Derivatives of R_j(z) and its divided difference are computed by products.
inline vector<Diff> rightSide(const Basis& bs,const Box& box,bool reduced){
    Diff x=box.x,b=box.b,w=box.w,q=box.q;
    Diff z=x*b*b,e=1-x+b*x,c=1-b*e,ell=(1+q)/(2*(1-x));
    Diff product=1,dp=0,d2p=0,delta=0;
    vector<Diff> out(2*bs.n);
    for(int i=0;i<bs.n;i++){
        Diff a=bs.a[i],h=1/(1-a*z),R0=double(i==0);
        Diff R=product*h,Rp=(dp+a*R)*h,Rpp=(d2p+2*a*Rp)*h;
        Diff rd=(delta+a*R0)*h;
        if(reduced){
            Diff a1=-e*R0+c*b*x*(rd+2*Rp);
            Diff a2=x*(c*c*(3*Rp+2*z*Rpp)-c*(R+2*z*Rp));
            Diff a3=-2*e*R0+2*c*b*x*(rd+Rp);
            Diff a4=(e*e-2*x)*R0+x*(c*c*(rd+5*Rp+2*z*Rpp)-2*c*(R+z*Rp));
            out[2*i]=b*w*x*rd+R0+q*a1+ell*a2;
            out[2*i+1]=w*(R0+w*b*x*rd+q*a3+ell*a4);
        }else{
            out[2*i]=R;out[2*i+1]=w*R;
        }
        d2p=2*Rp+(z-a)*Rpp; dp=R+(z-a)*Rp;
        product=(z-a)*R; delta=R-a*rd;
    }
    return out;
}
