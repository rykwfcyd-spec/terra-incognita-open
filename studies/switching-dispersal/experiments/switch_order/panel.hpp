#pragma once
#include "basis.hpp"
// Total degree Taylor polynomials. The coefficients are not assumed
// accurate. Substitution in the original equations gives a posteriori
// enclosures of the function and its two derivatives on a whole panel.
constexpr int count(int d){return (d+1)*(d+2)/2;}
constexpr int id(int i,int j){return (i+j)*(i+j+1)/2+j;}
struct Error {
    double v=0,x=0,b=0;
};
inline Error operator+(Error a,Error b){return {bump(a.v+b.v),bump(a.x+b.x),bump(a.b+b.b)};}
inline Error operator*(Error a,Error b){
    return {bump(a.v*b.v),bump(a.v*b.x+a.x*b.v),bump(a.v*b.b+a.b*b.v)};
}
inline Error times(Error a,double t){return {bump(t*a.v),bump(t*a.x),bump(t*a.b)};}
struct MP {
    struct Item {int i,j; Pencil<Ball> op;};
    vector<Item> items;
    explicit MP(const PP& p){
        for(int i=0;i<DEG;i++)for(int j=0;j<DEG;j++){
            auto a=term(p,i,j);
            if(!zero(a.c)||!zero(a.z)||!zero(a.zx)||!zero(a.p)||!zero(a.px))items.push_back({i,j,a});
        }
    }
};
struct Panel {
    Basis bs;
    int degree,n,m,nt,nr;
    Ball X,B;
    Operators op;
    double mx,slo,shi,ell;
    vector<double> wt;
    vector<Mat> coef; // polynomial coefficient matrices, row x column
    vector<Error> err;
    Error dZ,invD;
    bool ok=true;
    Panel(const Basis& basis,Ball x,Ball b,int d)
        :bs(basis),degree(d),n(basis.n),m(2*n+1),nt(count(d)),nr(count(d+2*DEG-2)),
         X(x),B(b),op(x,b),wt(m),coef(nt,Mat(m-1,m)),err(m-1){
        mx=max(0.0625,X.hi());
        slo=down(sqrt(max(0.0625,X.lo())));
        shi=bump(sqrt(mx));
        if(shi>=1||B.hi()*shi>=1||X.r<=0||B.r<=0)throw std::domain_error("panel");
        double h=up(1/(1-Ball(B.hi())*shi).lo());
        // Bounds on the complex circle |x|=1/16 are also valid inside.
        dZ={1,bump(1/(slo*slo)+2*B.hi()*(1+1/slo)*h),bump(8*h)};
        invD={bump(h*h),bump(2*h*h*h*B.hi()/slo),bump(2*h*h*h*shi)};
        wt[0]=bump(mx*mx);
        for(int i=0;i<n;i++){
            double inv=bump(1/(1-sq(Ball(bs.a[i]))).lo());
            wt[2*i+1]=bump(mx*inv);wt[2*i+2]=inv;
        }
        build();
    }
    Error residual(const IMat& a) const {
        Error e;
        for(int l=0;l<=degree+2*DEG-2;l++)for(int i=0;i<=l;i++){
            int j=l-i;auto u=a[id(i,j)];
            double z=0;
            for(int k=0;k<m;k++){double v=u[k].mag();z+=v*v*wt[k];}
            double f=sqrt(z)*1.00000000001+1e-142;
            e.v+=f;e.x+=f*i;e.b+=f*j;
        }
        return times({e.v,e.x/X.r,e.b/B.r},1.00000000001);
    }
    // Add sign * L * h. h has point-valued coefficients.
    void add(IMat& out,const MP& L,const Mat& h,int sign) const {
        vector<Ball> v(m),w(m);
        for(int l=0;l<=degree;l++)for(int i=0;i<=l;i++){
            int j=l-i;
            for(int k=0;k<m;k++)v[k]=sign*h[id(i,j)][k];
            for(auto& t:L.items){
                t.op.mul(bs,v.data(),w.data());
                Ball* u=out[id(i+t.i,j+t.j)];
                for(int k=0;k<m;k++)u[k]=u[k]+w[k];
            }
        }
    }
    void fixedadd(IMat& out,const PP& L,const vector<Ball>& h,int sign) const {
        vector<Ball> w(m);
        MP p(L);
        for(auto& t:p.items){
            t.op.mul(bs,h.data(),w.data());
            Ball* u=out[id(t.i,t.j)];
            for(int k=0;k<m;k++)u[k]=u[k]+sign*w[k];
        }
    }
    Error solve(Mat& target,const PP& matrix,IMat& rhs) const {
        MP L(matrix);
        auto diag=midpoint(term(matrix,0,0));
        vector<double> r(m),w(m);
        for(int l=0;l<=degree;l++)for(int i=0;i<=l;i++){
            int j=l-i;
            for(int k=0;k<m;k++)r[k]=rhs[id(i,j)][k].m;
            for(auto& t:L.items){
                if(t.i+t.j==0||t.i>i||t.j>j)continue;
                midpoint(t.op).mul(bs,target[id(i-t.i,j-t.j)],w.data());
                for(int k=0;k<m;k++)r[k]-=w[k];
            }
            diag.solve(bs,r.data(),target[id(i,j)]);
        }
        add(rhs,L,target,-1);
        return residual(rhs);
    }
    void build(){
        MP U(op.U);
        for(int p=1;p<=2;p++){
            Mat c(nt,m),v(nt,m);
            IMat r(nr,m);
            auto f=startfull(op,p,bs);
            for(int k=0;k<m;k++)for(int i=0;i<DEG;i++)for(int j=0;j<DEG;j++)
                r[id(i,j)][k]=f[k].a[i][j];
            Error ec=invD*solve(c,op.D,r);
            for(int j=0;j<n;j++){
                const double a=bs.a[j];
                const int row=p+2*j-1;
                std::fill(r.a.begin(),r.a.end(),Ball());
                add(r,U,c,1);
                vector<Ball> h(m),ph(m);
                h[row+1]=1;
                Pencil<Ball>{0,0,0,1,0}.mul(bs,h.data(),ph.data());
                fixedadd(r,op.W1,h,1);fixedadd(r,op.W2,ph,-1);
                Error rv=solve(v,op.D-op.U.times(a),r);
                double k=bump(1/(1-a));
                Error resol{k,bump(a*k*k*dZ.x),bump(a*k*k*dZ.b)};
                Error chi{1,bump((1+a)*k*dZ.x),bump((1+a)*k*dZ.b)};
                Error inject=invD*resol*rv;
                // The stored values are point polynomials, verify the rounding
                // of the linear combinations as a further small residual.
                std::fill(r.a.begin(),r.a.end(),Ball());
                for(int l=0;l<nt;l++)for(int i=0;i<m;i++){
                    double u=c[l][i],w=v[l][i];
                    coef[l][row][i]=u+a*w;
                    c[l][i]=(1-a*a)*w-a*u;
                    r[l][i]=Ball(0,bump((abs(u)+abs(w))*10*unit));
                }
                Error round=residual(r);
                err[row]=resol*ec+times(inject,a)+round;
                ec=chi*ec+times(inject,bump(1-a*a))+round;
                if(!(err[row].v<1e100&&err[row].x<1e100&&err[row].b<1e100))ok=false;
            }
        }
    }
};
