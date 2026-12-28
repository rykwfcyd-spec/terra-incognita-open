// Ambiguous weight 2 against a normalized exceptional weight 1.
// D contains 1. Its basis is in binary reduced form. For each D we
// reconstruct all possible B up to GF(4)* from the first two moments.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>
using namespace std;
void check(bool ok) {
    if(!ok) throw runtime_error("invariant");
}
struct Field {
    int n, q, m, omega;
    vector<int> lg, pw, sq, rt, cb, recover;
    int mul(int x,int y) const {
        return x && y ? pw[lg[x]+lg[y]] : 0;
    }
    int divi(int x,int y) const {
        check(y!=0);
        return x ? pw[lg[x]+m-lg[y]] : 0;
    }
    int frob(int x,int j) const {
        return x ? pw[(lg[x] << j)%m] : 0;
    }
    int cube(int x) const { return mul(x,sq[x]); }
    int degree(int x) const {
        int j=1;
        while(frob(x,j)!=x) j++;
        return j;
    }
    int orbit(int x) const {
        int a=divi(1,x), b=divi(1,x^1);
        return min({x,x^1,a,a^1,b,b^1});
    }
    Field(int n0,int mod):n(n0),q(1<<n),m(q-1),
                    lg(q,-1),pw(2*m),sq(q),rt(q),cb(q),recover(q) {
        int x=1;
        for(int i=0;i<m;i++){
            check(x && lg[x]<0);
            lg[x]=i;
            pw[i]=pw[m+i]=x;
            x=(x<<1)^((x&(q/2))?mod:0);
        }
        check(x==1);
        omega=pw[m/3];
        for(int a=0;a<q;a++) rt[sq[a]=mul(a,a)]=a;
        for(int a=1;a<q;a++) cb[cube(a)]=a;
        for(int t=2;t<q;t++) {
            int u=t^sq[t], k=divi(t^frob(t,3),cube(u));
            if(recover[k]) check(recover[k]==orbit(t));
            recover[k]=orbit(t);
        }
    }

    int explicit_sum(int a,int b,int j) const {
        auto trace=[&](int x){
            int s=0;
            for(int i=0;i<n;i++) s=sq[s]^x;
            return s;
        };
        int z=0;
        for(int x=1;x<q;x++) if(!trace(x)&&!trace(mul(x,a))&&!trace(mul(x,b)))
            z^=divi(1,mul(x,frob(x,j)));
        return z;
    }

    void run() const {
        int all=0;
        map<tuple<int,int,int,bool>, int> count;
        set<array<int,7>> seen;
        for(int a=2;a<q;a+=2) for(int b=2;b<q;b+=2) {
            if(bit_width((unsigned)a)>=bit_width((unsigned)b)
               || (b & bit_floor((unsigned)a))) continue;
            all++;
            array<int,3> d={1,a,b};
            array<int,3> v={rt[mul(a,b)]^a,rt[b]^b,rt[a]^1};
            auto moment=[&](int j) {
                int z=0;
                for(int i=0;i<3;i++)
                    z^=mul(d[i],frob(v[i],j))^mul(v[i],frob(d[i],j));
                if(n<=6 || (all<=8 && j<=5)) check(z==explicit_sum(a,b,j));
                return z;
            };
            int h=moment(1), l=moment(3);
            if(!h) continue;
            // S_3=1 forces T_3!=0, and (t+t^8)/(t+t^2)^3=T_1^3/T_3.
            if(!l) continue;
            int t=recover[divi(cube(h),l)];
            if(!t) continue;
            int beta=cb[divi(1,mul(h,t^sq[t]))];
            if(!beta) continue;
            bool ok=true;
            for(int j=1;j<n;j+=2)
                if(mul(mul(beta,frob(beta,j)),mul(t^frob(t,j),moment(j)))!=1) ok=false;
            if(!ok) continue;
            array<int,8> el={0,1,a,b,a^1,b^1,a^b,a^b^1};
            bool line=false;
            for(int x:el) if(x && find(el.begin(),el.end(),mul(x,omega))!=el.end())
                line=true;
            if(!line) {
                for(int j=1;j<n;j+=2) check(moment(j)==explicit_sum(a,b,j));
                if(degree(t)==n) {
                    array<int,7> key{};
                    key.fill(q);
                    for(int x:el) if(x) for(int j=0;j<n;j++) {
                        array<int,7> tmp{};
                        for(int k=1;k<8;k++) tmp[k-1]=frob(divi(el[k],x),j);
                        sort(tmp.begin(),tmp.end());
                        key=min(key,tmp);
                    }
                    if(seen.insert(key).second)
                        printf("window %d %d %d %d %d\n",n,a,b,beta,t);
                }
            }
            auto key=make_tuple(degree(t),max(degree(a),degree(b)),degree(beta),line);
            if(count[key]++==0)
                printf("n %d first D (1,%d,%d) B %d*(1,%d) degrees %d %d %d line %d\n",
                  n,a,b,beta,t,get<0>(key),get<1>(key),get<2>(key),int(line));
        }
        check(all==(q/2-1)*(q/2-2)/6);
        printf("n %d D tested %d\n",n,all);
        for(auto [key,c]:count) {
            auto [dt,dd,db,line]=key;
            printf("degrees %d %d %d line %d count %d\n",dt,dd,db,int(line),c);
        }
    }
};
int main(){
    Field(4,19).run();
    Field(6,67).run();
    Field(8,285).run();
    Field(10,1033).run();
    Field(12,4179).run();
}
