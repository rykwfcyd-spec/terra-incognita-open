#pragma once
#include "tail.hpp"
inline vector<Ball> powers(Ball x,int n){
    vector<Ball> out(n+1);
    out[0]=1;for(int j=1;j<=n;j++)out[j]=out[j-1]*x;
    return out;
}
inline Array2<Diff> projected(const Panel& panel,const Box& p){
    int n=panel.m-1;
    Ball a=(p.X-panel.X.m)/panel.X.r,b=(p.B-panel.B.m)/panel.B.r;
    if(a.mag()>1.000001||b.mag()>1.000001) throw std::domain_error("panel coverage");
    // A Taylor panel may have been constructed using outward widths.
    // An actual subbox must be contained; padding is used by the caller.
    if(a.mag()>1||b.mag()>1)throw std::domain_error("outside");
    auto x=powers(a,panel.degree),y=powers(b,panel.degree);
    vector<Diff> basis;
    for(int l=0;l<=panel.degree;l++)for(int j=0;j<=l;j++){
        int i=l-j;
        Ball d=(i?i*x[i-1]*y[j]*p.x.d/panel.X.r:0)+(j?j*x[i]*y[j-1]*p.b.d/panel.B.r:0);
        basis.emplace_back(x[i]*y[j],d,0);
    }
    Array2<Diff> A(n,n);
    for(int i=0;i<n;i++){
        auto e=panel.err[i];
        auto scale=i%2?Diff(1):p.v;
        double err=bump((e.x*p.x.d.mag()+e.b*p.b.d.mag())/panel.slo);
        for(int j=0;j<n;j++){
            Ball c,d;
            for(int l=0;l<panel.nt;l++){
                double z=panel.coef[l][i][j+1];
                c=c+basis[l].v*z;d=d+basis[l].d*z;
            }
            Diff value(widen(c,bump(e.v/panel.slo)),widen(d,err),0);
            value= -value*scale;
            if(!(j%2))value=value*p.q;
            if(i==j&&!(i%2))value=value+(1-p.v);
            A[i][j]=value;
        }
    }
    return A;
}
// Upper bounds on |I-Y A| with arbitrary real preconditioner Y.
struct Solver {
    int n;
    const Array2<Diff>& A;
    Mat y,E;
    bool ok=true;
    Solver(const Array2<Diff>& a):n(a.nr),A(a),y(n,n),E(n,n){
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)y[i][j]=a[i][j].v.m;
        y=inverse(y);
        vector<double> mid(n),width(n);
        for(int i=0;i<n;i++){
            std::fill(mid.begin(),mid.end(),0.);
            std::fill(width.begin(),width.end(),0.);
            mid[i]=1;
            for(int j=0;j<n;j++){
                double v=y[i][j], w=abs(v);
                for(int l=0;l<n;l++){
                    auto z=a[j][l].v;
                    mid[l]-=v*z.m;
                    width[l]+=w*(z.r+abs(z.m)*1e-11);
                }
            }
            for(int j=0;j<n;j++){
                E[i][j]=(abs(mid[j])+width[j]+1e-280)*1.0000000001;
                if(!(E[i][j]<1e80))ok=false;
            }
        }
    }
    vector<Ball> solve(const vector<Ball>& b){
        vector<double> center(n),res(n),e(n),newE(n);
        vector<Ball> right(n),out(n);
        if(!ok)return out;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)center[i]+=y[i][j]*b[j].m;
        for(int i=0;i<n;i++){
            right[i]=b[i];
            for(int j=0;j<n;j++)right[i]=right[i]-A[i][j].v*center[j];
        }
        for(int i=0;i<n;i++){
            Ball z;
            for(int j=0;j<n;j++)z=z+y[i][j]*right[j];
            res[i]=z.mag();
            e[i]=res[i]*1.1+1e-29;
        }
        for(int l=0;l<24;l++){
            bool good=true;
            for(int i=0;i<n;i++){
                double r=res[i];
                for(int j=0;j<n;j++)r+=E[i][j]*e[j];
                r=r*1.0000000001+1e-270;
                if(!(r<e[i]))good=false;
                newE[i]=r;
            }
            if(good){
                for(int i=0;i<n;i++)out[i]={center[i],newE[i]};
                return out;
            }
            for(int i=0;i<n;i++)e[i]=newE[i]*(l<8?1.08:1.01)+1e-28;
        }
        ok=false;
        return out;
    }
};
struct Verdict {
    Ball K,D,T,U;
    bool ok=false;
    int status=0;
};
inline Verdict decide(const Panel& panel,const Tail& tail,const Box& p,bool reduced){
    Verdict a;
    const auto& bs=panel.bs;
    auto A=projected(panel,p);
    auto R=tail.bound(p.V.lo(),p.V.hi(),reduced?2:1);
    auto b=rightSide(bs,p,reduced);
    auto e=tailRhs(bs,p,R);
    int n=2*bs.n;
    vector<Ball> f(n),g(n),h(n);
    for(int i=0;i<n;i++){
        auto s=addError(b[i],e[i]);
        f[i]=s.v;g[i]=s.d;h[i]=s.t;
    }
    Solver inv(A);
    auto v=inv.solve(f);
    if(!inv.ok)return a;
    a.status=1;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        g[i]=g[i]-A[i][j].d*v[j];
        h[i]=h[i]-A[i][j].t*v[j];
    }
    auto d=inv.solve(g),t=inv.solve(h);
    if(!inv.ok)return a;
    a.status=2;
    Diff O,E;
    vector<Diff> M(n);
    for(int i=0;i<n;i++){
        M[i]={v[i],d[i],t[i]};
        Diff w=1-Ball(bs.a[i/2])*bs.a[i/2];
        auto& z=(i%2?E:O);
        z=z+w*square(M[i]);
    }
    Error e2={bump(R.v*R.v),bump(2*R.v*R.x),bump(2*R.v*R.b)};
    O=addError(O,e2);E=addError(E,e2);
    Diff L,V;
    if(reduced){
        auto u=(1+p.q)/(2*(1-p.x));
        Diff realO=1+p.v*(2*M[0]+p.v*O);
        if(!(realO.v.lo()>0))return a;
        V=(2*u*(M[1]-u*M[0])+p.v*(E-square(u)*O))/realO;
        L=square(u)+p.v*V;
        a.U=(1-2*p.w.v/(1+p.q.v))*V.v+V.t;
    }else{
        if(!(O.v.lo()>0))return a;
        L=E/O;
    }
    a.K=p.q.v-p.x.v*L.v;
    a.D=(1+p.r.v)*L.v+L.d;
    a.T=p.w.v-p.x.v*L.t;
    if(!a.K.ok()||!a.D.ok()||!a.T.ok())return a;
    a.status=3;
    if(a.K.lo()>0||a.K.hi()<0){a.ok=true;return a;}
    if(a.D.lo()>0&&(a.T.lo()>0||(reduced&&a.U.ok()&&a.U.hi()<0)))a.ok=true;
    return a;
}

