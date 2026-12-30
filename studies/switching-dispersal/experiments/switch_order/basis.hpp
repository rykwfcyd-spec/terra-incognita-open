#pragma once
#include "bound.hpp"
// Basis: 1, y R_i(P), y^2 R_i(P), P=x y^2.
// Here R_i=B_i/(1-a_i P), without sqrt(1-a_i^2).  The energy uses this
// factor squared.  a_0=0, so the first two basis vectors are y and y^2.
struct Basis {
    int n,m;
    vector<double> a;
    explicit Basis(vector<double> nodes):n(int(nodes.size())),m(2*n+1),a(std::move(nodes)){
        if(n==0||a[0]!=0)throw std::invalid_argument("first node");
        for(double t:a)if(!(0<=t&&t<1))throw std::invalid_argument("node");
    }
};
// Projected multiplication by c + z*(xy) + p*(x y^2).
// zx and px are independent entries to allow Taylor expansion in x.
template<class T> struct Pencil {
    T c,z,zx,p,px;
    template<class U> auto operator-(const Pencil<U>& o)const{
        return Pencil<decltype(c-o.c)>{c-o.c,z-o.z,zx-o.zx,p-o.p,px-o.px};
    }
    template<class U> auto times(U u) const{
        return Pencil<decltype(c*u)>{c*u,z*u,zx*u,p*u,px*u};
    }
    template<class S> void mul(const Basis& bs,const S* in,S* out) const{
        S e=0,o=0;
        out[0]=c*in[0];
        for(int j=0,i=1;j<bs.n;j++,i+=2){
            const S t=bs.a[j], u=1-t*t, v=in[i], w=in[i+1];
            S so=t*v+u*o, se=t*w+u*e;
            out[i]=c*v+p*so+z*se;
            out[i+1]=c*w+p*se+zx*v;
            o=v-t*o;e=w-t*e;
        }
        out[1]=out[1]+zx*in[0];
        out[2]=out[2]+px*in[0];
    }
    // For computing candidates only. All approximations are certified
    // through the residual of the multiplication equation.
    void solve(const Basis& bs,const double* in,double* out)const{
        double v0=in[0]/c,o=0,e=0;
        out[0]=v0;
        for(int j=0,i=1;j<bs.n;j++,i+=2){
            double t=bs.a[j],u=1-t*t;
            double r=in[i]-u*(p*o+z*e)-(j==0?zx*v0:0);
            double s=in[i+1]-u*p*e-(j==0?px*v0:0);
            double d=c+p*t,inv=1/(d*d-z*zx*t);
            double v=(d*r-z*t*s)*inv,w=(d*s-zx*r)*inv;
            out[i]=v;out[i+1]=w;
            o=v-t*o;e=w-t*e;
        }
    }
};
inline Pencil<double> midpoint(Pencil<Ball> p){
    return {p.c.m,p.z.m,p.zx.m,p.p.m,p.px.m};
}
// Coefficients in X=(x-x0)/hx, B=(b-b0)/hb. Small exact polynomial
// operations with outward error, only for the pencils (degrees <= 4).
constexpr int DEG=5;
struct Poly {
    Ball a[DEG][DEG]{};
    Poly()=default;
    Poly(double c){a[0][0]=c;}
    Poly(Ball c){a[0][0]=c;}
};
inline bool zero(Ball u){return u.m==0&&u.r==0;}
inline Poly operator+(const Poly& x,const Poly& y){
    Poly out;
    for(int i=0;i<DEG;i++)for(int j=0;j<DEG;j++){
        Ball s=x.a[i][j],t=y.a[i][j];
        out.a[i][j]=zero(s)?t:zero(t)?s:s+t;
    }
    return out;
}
inline Poly operator-(Poly y){
    for(auto& row:y.a)for(auto& u:row)u=-u;
    return y;
}
inline Poly operator-(const Poly& x,const Poly& y){return x+(-y);}
inline Poly operator*(const Poly& x,const Poly& y){
    Poly out;
    for(int i=0;i<DEG;i++)for(int j=0;j<DEG;j++)if(!zero(x.a[i][j]))
    for(int k=0;k<DEG;k++)for(int l=0;l<DEG;l++)if(!zero(y.a[k][l])){
        if(i+k>=DEG||j+l>=DEG)throw std::logic_error("degree");
        Ball& u=out.a[i+k][j+l];
        Ball v=x.a[i][j]*y.a[k][l];
        u=zero(u)?v:u+v;
    }
    return out;
}
using PP=Pencil<Poly>;
inline Pencil<Ball> term(const PP& p,int i,int j){
    return {p.c.a[i][j],p.z.a[i][j],p.zx.a[i][j],p.p.a[i][j],p.px.a[i][j]};
}
struct Operators {
    Poly x,b,r;
    PP D,U,W1,W2;
    // D=(1+bxy)^2, U=x(b+ry)^2, (U-D P)/b=W1-W2*P
    Operators(Ball X,Ball B){
        x=X.m;b=B.m;x.a[1][0]=X.r;b.a[0][1]=B.r;
        r=1-b*(1-x);
        D=linear(1,2*b,b*b*x);
        U=linear(x*b*b,2*b*r,r*r);
        W1=linear(b*x,2*r,-(1-x)*(1+r));
        W2=linear(0,2,b*x);
    }
    PP linear(const Poly& c,const Poly& z,const Poly& p)const{
        return {c,z,z*x,p,p*x};
    }
    // D * (f^k-y^k)/b, k=1,2.
    vector<Poly> start(int k,const Basis& bs)const{
        vector<Poly> h(bs.m);
        Poly e=1-x+b*x,c=1-b*e;
        if(bs.n<2) throw std::logic_error("basis size");
        if(k==1){
            h[0]=1; h[1]=b*x-1+x; h[2]=-x*(1+b*(1-x));

        } else {
            h[0]=b; h[1]=2*b*b*x+2*c;
            h[2]=b*b*b*x*x+2*c*b*x-(1+c)*e;

        }
        return h;
    }
};
// In start(), P y = y B_1(P) has a full tail in a rational basis.
// Explicitly add all terms after the first occurrence.
inline vector<Poly> startfull(const Operators& a,int k,const Basis& bs){
    auto h=a.start(k,bs);
    Poly o=k==1?-a.b*a.x:Poly(-2);
    Poly e=k==1?Poly(0):-a.b*a.x;
    for(int i=1;i<bs.n;i++){
        Poly t=bs.a[i],z=1-t*t;
        h[2*i+1]=o*z;h[2*i+2]=e*z;
        o=-t*o;e=-t*e;
    }
    return h;
}
