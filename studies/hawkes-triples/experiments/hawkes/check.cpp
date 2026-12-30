// Piecewise polynomial certificate for the ordered three-time contrast.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;

// Signed residues modulo 2^256. At most 1024 products of at most
// 27 linear forms of coefficient 1-norm <= 270 are added in any entry.
// 1024 * 270^27 < 2^230, so the high bit is the exact sign.
struct Z {
    uint32_t v[8]{};
    void operator+=(const Z& z){
        uint64_t carry=0;
        for(int j=0;j<8;++j){
            uint64_t u=uint64_t(v[j])+z.v[j]+carry;
            v[j]=uint32_t(u);carry=u>>32;
        }
    }
    void operator-=(const Z& z){
        uint64_t borrow=0;
        for(int j=0;j<8;++j){
            uint64_t u=uint64_t(v[j])-z.v[j]-borrow;
            v[j]=uint32_t(u);borrow=u>>63;
        }
    }
    void plus_times(const Z& z,uint32_t factor){
        uint64_t carry=0;
        for(int j=0;j<8;++j){
            uint64_t u=uint64_t(factor)*z.v[j]+v[j]+carry;
            v[j]=uint32_t(u);carry=u>>32;
        }
    }
    bool negative()const{return v[7]>>31;}
};
using Ray=array<int,6>;
using Cone=array<Ray,6>;
constexpr int maxdeg=27;
using Mask=uint32_t;
struct L : array<int,6> {
    L operator+(L q)const {for(int i=0;i<6;++i)q[i]+=(*this)[i];return q;}
    L operator-(L q)const {for(int i=0;i<6;++i)q[i]=(*this)[i]-q[i];return q;}
    L operator-()const {return L{}-*this;}
    int sign()const {
        bool p=false,m=false;
        for (int a:*this){p|=a>0;m|=a<0;}
        if(p&&m)throw runtime_error("cell crosses a break");
        return (int)p-(int)m;
    }
};
struct Powers{
    int sizes[maxdeg+1]={};
    vector<array<int,6>> next[maxdeg];
    vector<Ray> powers[maxdeg+1];
    void enumerate(Ray& r,int i,int n,int d){
        if(i==5){r[i]=n;powers[d].push_back(r);return;}
        for(int k=0;k<=n;++k){r[i]=k;enumerate(r,i+1,n-k,d);}
    }
    Powers(){
        for(int d=0;d<=maxdeg;++d){
            Ray r{};enumerate(r,0,d,d);sizes[d]=(int)powers[d].size();
            if(!d)continue;
            auto& a=next[d-1];a.resize(sizes[d-1]);
            for(int i=0;i<6;++i){
                int k=0;
                for(int j=0;j<sizes[d];++j)if(powers[d][j][i])a[k++][i]=j;
                if(k!=sizes[d-1])throw runtime_error("powers");
            }
        }
    }
} basis;

struct Poly{
    int d=0;
    vector<Z> c;
    Poly()=default;
    Poly(int deg):d(deg),c(basis.sizes[deg]){}
    static Poly one(){Poly p(0);p.c[0].v[0]=1;return p;}
    void add(const Poly& p,int s=1){
        if(p.c.empty())return;
        if(c.empty())*this=Poly(p.d);
        if(p.d!=d)throw runtime_error("degree");
        if(s>0)for(size_t j=0;j<c.size();++j)c[j]+=p.c[j];
        else for(size_t j=0;j<c.size();++j)c[j]-=p.c[j];
    }
    Poly times(L a)const{
        if(c.empty())return {};
        if(d>=maxdeg)throw runtime_error("too many factors");
        Poly p(d+1);
        auto& t=basis.next[d];
        for(int i=0;i<6;++i)if(a[i]){
            if(abs(a[i])>45)throw runtime_error("factor outside size bound");
            if(a[i]>0){
                for(size_t j=0;j<c.size();++j)p.c[t[j][i]].plus_times(c[j],uint32_t(a[i]));
            }else{
                for(size_t j=0;j<c.size();++j){
                    Z z;z.plus_times(c[j],uint32_t(-a[i]));
                    p.c[t[j][i]]-=z;
                }
            }
        }
        return p;
    }
    void scale(L a){*this=times(a);}
};
Poly product(initializer_list<L> factors){
    Poly p=Poly::one();
    for(L l:factors)p.scale(l);
    return p;
}
using Group=vector<pair<Mask,Poly>>;
struct Rational{
    vector<L> denom;
    map<Mask,Poly> terms;
    Mask id(const L& l){
        auto it=find(denom.begin(),denom.end(),l);
        int ix=(int)(it-denom.begin());
        if(it==denom.end()){
            if(ix>=22||l.sign()!=1)throw runtime_error("denominator");
            denom.push_back(l);
        }
        return 1u<<ix;
    }
    void put(const Poly& f,int sign,initializer_list<L> den){
        if(f.c.empty())return;
        Mask mask=0;
        for(L l:den){Mask b=id(l);if(mask&b)throw runtime_error("duplicate");mask|=b;}
        terms[mask].add(f,sign);
    }
    void scale(Poly& p,Mask mask)const{
        while(mask){
            int i=countr_zero(mask);
            p.scale(denom[i]);mask&=mask-1;
        }
    }
    // If the denominators split into two groups, both numerators need
    // only the factors that occur exclusively in the other group.
    pair<Mask,Poly> numerator(Group& g,int start,int end)const{
        if(end==start+1)return move(g[start]);
        Mask ma=0,mi=~0u;
        for(int i=start;i<end;++i){ma|=g[i].first;mi&=g[i].first;}
        int best=0;Mask bit=0;
        for(Mask m=ma&~mi;m;m&=m-1){
            Mask b=m&(~m+1);int k=0;
            for(int i=start;i<end;++i)k+=!!(g[i].first&b);
            if(k>best){best=k;bit=b;}
        }
        int mid=(int)(partition(g.begin()+start,g.begin()+end,[bit](auto& a){return (a.first&bit)!=0;})-g.begin());
        if(mid==start||mid==end)throw runtime_error("split");
        auto [s,p]=numerator(g,start,mid);
        auto [t,q]=numerator(g,mid,end);
        scale(p,t&~s);scale(q,s&~t);
        p.add(q);
        return {ma,move(p)};
    }
    Poly result(){
        Group g;
        for(auto& [m,p]:terms)g.emplace_back(m,move(p));
        return g.empty()?Poly():numerator(g,0,(int)g.size()).second;
    }
};

struct Cell : Rational {
    L rates[4],X,Y;
    explicit Cell(const Cone& rows){
        for(int i=0;i<6;++i){
            for(int j=0;j<4;++j)rates[j][i]=rows[i][j];
            X[i]=rows[i][4];Y[i]=rows[i][5];
        }
    }
    // K(u,r)=(X-u-r)_+^3 ((Y-r)_+^2-(Y-u)_+^2)
    Poly K(L u,L r){
        auto a=X-u-r,b=Y-r,c=Y-u;
        if(a.sign()<=0)return {};
        if(b.sign()>0 && c.sign()>0)return product({a,a,a,b-c,b+c});
        if(b.sign()>0)return product({a,a,a,b,b});
        if(c.sign()>0)return product({a,a,a,-c,c});
        return {};
    }
    // W3 and W4, optionally multiplied by a nonnegative linear factor.
    void append(L p,L q,L r,L s,bool fourth,L mult,int sign,bool multiply){
        auto t=q+r,S=p+t;
        Poly F=K(t,r),B=K(p,r);
        if(F.c.empty()&&B.c.empty())return;
        if(multiply){F.scale(mult);B.scale(mult);}
        if(fourth){
            put(F,sign,{S,p+s});put(F,sign,{S,q+s});put(F,sign,{S,r+s});
        }else{
            put(F,sign,{S});put(F,sign,{p+q});put(F,sign,{p+r});
            put(B,sign,{p+q});
        }
        L u=X-p-r,v=X-t-r,b=Y-r,c=Y-p,e=Y-t;
        if(u.sign()>0 && v.sign()>0 && c.sign()==e.sign()){
            // Divide K(p,r)-K(t,r) as polynomials if no knot intervenes.
            Poly V;
            if(b.sign()>0)V=product({b,b});
            if(c.sign()>0)V.add(product({c,c}),-1);
            Poly J=V.times(u).times(u);
            J.add(V.times(u).times(v));J.add(V.times(v).times(v));
            if(c.sign()>0)J.add(product({v,v,v,c+e}),-1);
            if(multiply)J.scale(mult);
            if(fourth)put(J,sign,{p+s});else put(J,sign,{});
        }else{
            auto z=t-p;int rev=z.sign();if(rev<0)z=-z;
            B.add(F,-1);
            if(fourth)put(B,sign*rev,{p+s,z});else put(B,sign*rev,{z});
        }
    }
    Poly compute(int target){
        array<int,4> idx{0,1,2,3};
        do{
            auto p=rates[idx[0]],q=rates[idx[1]],r=rates[idx[2]],s=rates[idx[3]];
            if(target==0)append(p,q,r,s,false,X-s,1,true);
            if(target==1)append(p,q,r,s,true,{},1,false);
            if(target==2){
                append(p,q,r,s,true,rates[3]+X,1,true);
                if(idx[3]==3)append(p,q,r,s,false,{},-1,false);
            }
        }while(next_permutation(idx.begin(),idx.end()));
        return result();
    }
};

int main(int argc,char** argv){
    if(argc<3 || argc>5)return 2;
    ifstream in(argv[1]);int target=stoi(argv[2]);
    if(!in || target<0 || target>2)return 2;
    const int count=target==2?572:10432;
    int start=argc>3?stoi(argv[3]):0,stop=argc>4?stoi(argv[4]):count;
    if(start<0 || start>=stop || stop>count)return 2;
    auto now=chrono::steady_clock::now();
    int fail=0,done=0;long long terms=0;
    int deg[maxdeg+1]={};
    for(int row=0;row<count;++row){
        Cone cone;if(!(in>>cone[0][0]))return 2;
        for(int i=1;i<36;++i)if(!(in>>cone[i/6][i%6]))throw runtime_error("input");
        for(auto &ray:cone)for(auto x:ray)if(x<0 || x>15)return 2;
        if(row<start || row>=stop)continue;
        auto p=Cell(cone).compute(target);
        ++done;++deg[p.d];terms+=(int)p.c.size();
        for(size_t j=0;j<p.c.size();++j)if(p.c[j].negative()){
            ++fail;
            if(fail<=12){
                cout<<"fail "<<row<<" d="<<p.d<<" exp";
                for(int x:basis.powers[p.d][j])cout<<" "<<x;
                cout<<endl;
            }
            break;
        }
    }
    for(int i=0;i<=maxdeg;++i)if(deg[i])cout<<" "<<i<<":"<<deg[i];
    cout<<"\ntarget="<<target<<" checked="<<done<<" failed="<<fail<<" terms="<<terms<<" seconds="<<chrono::duration<double>(chrono::steady_clock::now()-now).count()<<endl;
    in>>ws;
    if(!in.eof() || done!=stop-start)return 2;
    return fail!=0;
}
