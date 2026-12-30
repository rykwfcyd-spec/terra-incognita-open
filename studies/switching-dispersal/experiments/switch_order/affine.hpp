#pragma once
#include "solve.hpp"
#include <immintrin.h>
// An affine polynomial in four variables of modulus at most one,
// plus an interval remainder. The variables are the same throughout
// a cell. Sharing them prevents false differences between even and odd
// moments when the solution is close to the end of its support.
struct Aff {
    __m256d l;
    double c,e;
    Aff(double y=0):l(_mm256_setzero_pd()),c(y),e(0){}
    Aff(Ball y):l(_mm256_setzero_pd()),c(y.m),e(y.r){}
    Aff(double y,__m256d v,double r):l(v),c(y),e(r){}
    static Aff var(Ball y,int k){
        double a[4]{};a[k]=y.r;
        return Aff(y.m,_mm256_loadu_pd(a),0);
    }
    double rad0()const{
        double a[4];_mm256_storeu_pd(a,l);
        return abs(a[0])+abs(a[1])+abs(a[2])+abs(a[3]);
    }
    double norm()const{return abs(c)+e+rad0();}
    double rad()const{return bump(rad0()+e);}
    Ball hull()const{return {c,rad()};}
    Aff plusErr(double r)const{return {c,l,bump(e+r)};}
};
inline Aff operator-(Aff a){return {-a.c,_mm256_sub_pd(_mm256_setzero_pd(),a.l),a.e};}
inline Aff operator+(Aff a,Aff b){
    return {a.c+b.c,_mm256_add_pd(a.l,b.l),bump(a.e+b.e+2*unit*(abs(a.c)+abs(b.c)+a.rad0()+b.rad0()))};
}
inline Aff operator-(Aff a,Aff b){return a+(-b);}
inline Aff operator*(Aff a,Aff b){
    auto v=_mm256_add_pd(_mm256_mul_pd(_mm256_set1_pd(a.c),b.l),_mm256_mul_pd(_mm256_set1_pd(b.c),a.l));
    double x=a.rad0()+a.e,y=b.rad0()+b.e;
    double r=x*y+abs(a.c)*b.e+abs(b.c)*a.e+6*unit*(abs(a.c)+x)*(abs(b.c)+y);
    return {a.c*b.c,v,bump(r)};
}
inline Aff reciprocal(Aff a){
    double z=1/a.c,margin=down(abs(a.c)-a.rad());
    if(!(margin>0))return Aff(Ball(0,INFINITY));
    // 1/(c+w) = 1/c - w/c^2 + w^2/(c^2 (c+w))
    double e=z*z*(a.e+a.rad()*a.rad()/margin)+8*unit*(abs(z)+z*z*a.rad());
    return {z,_mm256_mul_pd(a.l,_mm256_set1_pd(-z*z)),bump(e)};
}
inline Aff operator/(Aff a,Aff b){return a*reciprocal(b);}
struct Jet {
    Aff v,d,t;
    Jet()=default;
    Jet(double a):v(a){}
    Jet(Aff a,Aff D=0,Aff T=0):v(a),d(D),t(T){}
    Jet add(Error r) const{return {v.plusErr(r.v),d.plusErr(r.x),t.plusErr(r.b)};}
};
inline Jet operator+(Jet a,Jet b){return {a.v+b.v,a.d+b.d,a.t+b.t};}
inline Jet operator-(Jet a){return {-a.v,-a.d,-a.t};}
inline Jet operator-(Jet a,Jet b){return a+(-b);}
inline Jet operator*(Jet a,Jet b){return {a.v*b.v,a.v*b.d+a.d*b.v,a.v*b.t+a.t*b.v};}
inline Jet operator/(Jet a,Jet b){
    Aff z=reciprocal(b.v),v=a.v*z;
    return {v,(a.d-v*b.d)*z,(a.t-v*b.t)*z};
}
inline Jet square(Jet a){return a*a;}
struct Vars {
    Jet x,b,q,v,w,r;
    explicit Vars(const Box& p){
        auto X=Aff::var(p.X,0),B=Aff::var(p.B,1),Q=Aff::var(p.Q,2),V=Aff::var(p.V,3);
        x={X,X*(2-B*(1-X)),0};b={B,-B*(1-B),0};
        q={Q,0,1-Q+B};v={V,-(1-B)*V*(1-V),V};
        w=1-q+b;r=1-b*(1-x);
    }
};
inline vector<Jet> affineRhs(const Basis& bs,const Vars& u){
    auto z=u.x*u.b*u.b;
    Jet product=1;
    vector<Jet> rhs(2*bs.n);
    for(int i=0;i<bs.n;i++){
        double a=bs.a[i];
        auto R=product/(1-a*z);
        rhs[2*i]=R;rhs[2*i+1]=u.w*R;
        product=(z-a)*R;
    }
    return rhs;
}
// Form a whole affine matrix from its coefficient matrices in one pass.
inline vector<Aff> combine(const Panel& p,const vector<Aff>& w){
    int size=int(p.coef.front().a.size());
    vector<Aff> z(size);
    const double guard=(4*p.nt+8)*unit;
    for(int base=0;base<size;base+=128){
        int end=min(size,base+128);
        for(int k=0;k<p.nt;k++){
            const Aff& u=w[k];
            double e=bump(u.e+2*guard*u.norm());
            const double* a=p.coef[k].a.data();
            for(int i=base;i<end;i++){
                double v=a[i];
                z[i].l=_mm256_add_pd(z[i].l,_mm256_mul_pd(_mm256_set1_pd(v),u.l));
                z[i].c+=u.c*v;
                z[i].e+=e*abs(v);
            }
        }
        for(int i=base;i<end;i++)z[i].e=z[i].e*1.0000000001+1e-258;
    }
    return z;
}
struct SavedProjection{
    double x=-1,b=-1,hx=-1,hb=-1;
    vector<Aff> val,der;
    bool same(const Box& r) const{return r.X.m==x&&r.B.m==b&&r.X.r==hx&&r.B.r==hb;}
};
struct System {
    int n;
    Array2<Aff> A,D,T;
    vector<Jet> g;
    Error R;
    Vars u;
    System(const Panel& p,const Tail& tail,const Box& box,SavedProjection& cache):
         n(p.m-1),A(n,n),D(n,n),T(n,n),g(n),u(box){
        R=tail.bound(box.V.lo(),box.V.hi(),1);
        auto e=tailRhs(p.bs,box,R);
        g=affineRhs(p.bs,u);
        if(!cache.same(box)){
        vector<Jet> X(p.degree+1),B(p.degree+1);
        X[0]=B[0]=1;
        X[1]=(u.x-p.X.m)/p.X.r;B[1]=(u.b-p.B.m)/p.B.r;
        if(X[1].v.hull().mag()>1||B[1].v.hull().mag()>1)throw std::domain_error("affine panel coverage");
        for(int i=2;i<=p.degree;i++){X[i]=X[1]*X[i-1];B[i]=B[1]*B[i-1];}
        vector<Aff> z(p.nt),dz(p.nt);
        for(int l=0;l<=p.degree;l++)for(int i=0;i<=l;i++){
            Jet h=X[i]*B[l-i];
            z[id(i,l-i)]=h.v;dz[id(i,l-i)]=h.d;
        }
        cache.val=combine(p,z);
        cache.der=combine(p,dz);
        cache.x=box.X.m;cache.b=box.B.m;cache.hx=box.X.r;cache.hb=box.B.r;
        }
        for(int i=0;i<n;i++){
            g[i]=g[i].add(e[i]);
            auto err=p.err[i];
            double ev=bump(err.v/p.slo),ed=bump((err.x*box.x.d.mag()+err.b*box.b.d.mag())/p.slo);
            for(int j=0;j<n;j++){
                Jet h(cache.val[i*(n+1)+j+1].plusErr(ev),
                      cache.der[i*(n+1)+j+1].plusErr(ed));
                h=-h;
                if(!(j%2))h=h*u.q;
                if(!(i%2))h=h*u.v;
                if(i==j&&!(i%2))h=h+(1-u.v);
                A[i][j]=h.v;D[i][j]=h.d;T[i][j]=h.t;
            }
        }
    }
};
// Affine matrix times affine vector.
inline Aff dot(const Aff* a,const Aff* b,int n){
    double v=0,e=0,sum=0;__m256d l=_mm256_setzero_pd();
    for(int j=0;j<n;j++){
        v+=a[j].c*b[j].c;
        l=_mm256_add_pd(l,_mm256_add_pd(_mm256_mul_pd(a[j].l,_mm256_set1_pd(b[j].c)),
                                      _mm256_mul_pd(b[j].l,_mm256_set1_pd(a[j].c))));
        double r=a[j].rad0()+a[j].e,s=b[j].rad0()+b[j].e;
        e+=r*s+abs(a[j].c)*b[j].e+abs(b[j].c)*a[j].e;
        sum+=(abs(a[j].c)+r)*(abs(b[j].c)+s);
    }
    return {v,l,(e+(4*n+8)*unit*sum)*1.0000000001+1e-260};
}
inline Aff realdot(const double* a,const Aff* b,int n){
    double v=0,e=0,sum=0;__m256d l=_mm256_setzero_pd();
    for(int j=0;j<n;j++){
        v+=a[j]*b[j].c;
        l=_mm256_add_pd(l,_mm256_mul_pd(b[j].l,_mm256_set1_pd(a[j])));
        e+=abs(a[j])*b[j].e;
        sum+=abs(a[j])*b[j].norm();
    }
    return {v,l,(e+(4*n+8)*unit*sum)*1.0000000001+1e-260};
}

struct FastSolver {
    const Array2<Aff>& A;
    int n;
    Mat Y,E;
    bool ok=true;
    FastSolver(const Array2<Aff>& a):A(a),n(a.nr),Y(n,n),E(n,n){
        Mat radii(n,n);
        for(int j=0;j<n;j++)for(int k=0;k<n;k++){
            Y[j][k]=A[j][k].c;
            radii[j][k]=A[j][k].rad()+1e-11*abs(Y[j][k]);
        }
        Y=inverse(Y);
        vector<double> center(n);
        for(int i=0;i<n;i++){
            std::fill(center.begin(),center.end(),0.);
            center[i]=1;
            for(int j=0;j<n;j++){
                double v=Y[i][j],w=abs(v);
                for(int k=0;k<n;k++){
                    center[k]-=v*A[j][k].c;
                    E[i][k]+=w*radii[j][k];
                }
            }
            for(int j=0;j<n;j++){
                E[i][j]=(abs(center[j])+E[i][j]+1e-260)*1.0000000001;
                if(!(E[i][j]<1e80))ok=false;
            }
        }
    }
    vector<Aff> solve(const vector<Aff>& b){
        vector<Aff> z(n),d(n);
        if(!ok)return z;
        for(int i=0;i<n;i++)z[i]=realdot(Y[i],b.data(),n).c;
        for(int i=0;i<n;i++)d[i]=b[i]-dot(A[i],z.data(),n);
        for(int i=0;i<n;i++)z[i].l=realdot(Y[i],d.data(),n).l;
        for(int i=0;i<n;i++)d[i]=b[i]-dot(A[i],z.data(),n);
        vector<double> g(n),r(n),t(n);
        for(int i=0;i<n;i++){
            g[i]=realdot(Y[i],d.data(),n).hull().mag();
            r[i]=g[i]*1.1+1e-23;
        }
        for(int l=0;l<20;l++){
            bool good=true;
            for(int i=0;i<n;i++){
                double a=g[i];
                for(int j=0;j<n;j++)a+=E[i][j]*r[j];
                t[i]=a*1.0000000001+1e-260;
                if(!(t[i]<r[i]))good=false;
            }
            if(good){for(int i=0;i<n;i++)z[i].e=t[i];return z;}
            for(int i=0;i<n;i++)r[i]=t[i]*(l<8?1.08:1.015)+1e-22;
        }
        ok=false;
        return z;
    }
};
inline Verdict advanced(const Panel& p,const Tail& tail,const Box& b,SavedProjection& cache){
    Verdict s;
    System a(p,tail,b,cache);
    FastSolver inv(a.A);
    int n=a.n;
    auto z=a.u;
    vector<Aff> g(n),h(n);
    for(int i=0;i<n;i++)g[i]=a.g[i].v;
    auto v=inv.solve(g);
    if(!inv.ok)return s;
    s.status=1;
    auto R=a.R;
    Error e2{bump(R.v*R.v),bump(2*R.v*R.x),bump(2*R.v*R.b)};
    Aff raw;
    for(int i=0;i<n;i+=2){
        Aff w=Ball(1)-sq(p.bs.a[i/2]);
        raw=raw+w*(z.q.v*v[i]*v[i]-z.x.v*v[i+1]*v[i+1]);
    }
    s.K=raw.plusErr(bump(2*e2.v)).hull();
    if(s.K.ok()&&(s.K.lo()>0||s.K.hi()<0)){s.ok=true;return s;}
    for(int i=0;i<n;i++){
        g[i]=a.g[i].d-dot(a.D[i],v.data(),n);
        h[i]=a.g[i].t-dot(a.T[i],v.data(),n);
    }
    auto d=inv.solve(g),t=inv.solve(h);
    if(!inv.ok)return s;
    s.status=2;
    Jet O,E;
    for(int i=0;i<n;i+=2){
        Jet w(Aff(Ball(1)-sq(p.bs.a[i/2])));
        O=O+w*square(Jet(v[i],d[i],t[i]));
        E=E+w*square(Jet(v[i+1],d[i+1],t[i+1]));
    }
    O=O.add(e2);E=E.add(e2);
    // Positive D and T are equivalent to the required signs at K=0.
    s.D=((1+z.r.v)*E.v*O.v+E.d*O.v-E.v*O.d).hull();
    s.T=(z.w.v*O.v*O.v-z.x.v*(E.t*O.v-E.v*O.t)).hull();
    if(!s.D.ok()||!s.T.ok())return s;
    s.status=3;
    if(s.D.lo()>0&&s.T.lo()>0)s.ok=true;
    return s;
}
