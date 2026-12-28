// Verify the representatives without Gaussian elimination or the extension filter.
#include "recheck.hpp"
#include <cstdio>
#include <fstream>
using namespace std;
using namespace review;
using U=uint64_t;
constexpr int Q=order;
static vector<U> valid((Q*Q*Q+63)/64);
static int number(int c,int d,int e) { return (c*Q+d)*Q+e; }

static int enumerate() {
    int count=0;
    auto low=projective(81);
    for(int c=0;c<Q;c++) for(int d=0;d<Q;d++) {
        Five b={0,3,c,d,0};
        int f[81];
        for(int i=0;i<81;i++) f[i]=dot(i,b);
        int last[Q]={};
        bool ok=true;
        for(int x:low) {
            int a=prod[f[x]][recip[x]];
            if(last[a]) { ok=false; break; }
            last[a]=-1;
        }
        if(!ok) continue;
        // The remaining directions have coefficient of t^4 normalized to 1.
        for(int e=0;e<Q;e++) {
            int i=0;
            for(;i<81;i++) {
                int a=prod[sum[f[i]][e]][recip[i+81]];
                if(last[a]<0 || last[a]==e+1) break;
                last[a]=e+1;
            }
            if(i==81) {
                int k=number(c,d,e);
                valid[k>>6]|=U(1)<<(k&63);
                ++count;
            }
        }
    }
    return count;
}

static int square_product_to_scale[Q];
static vector<int> small;
static void scales() {
    small=projective(243);
    ensure(small.size()==121);
    for(int a:projective(Q)) {
        int z=1;
        for(int x:small) z=prod[z][prod[x][a]];
        z=prod[z][z];
        ensure(!square_product_to_scale[z]);
        square_product_to_scale[z]=a;
    }
}

static int orbit(const Rep& b) {
    int X[121],Y[121],vals[Q]={};
    for(int j=0;j<121;j++) {
        X[j]=small[j];
        Y[j]=dot(X[j],b.image());
    }
    vector<int> images;
    for(int t=0;t<6;t++) {
        bool absent[Q]={};
        for(int i=0;i<121;i++) {
            int s=prod[Y[i]][recip[X[i]]];
            ensure(!absent[s]);
            absent[s]=true;
        }
        for(int p=0;p<=Q;p++) if(p==Q || !absent[p]) {
            int z=1;
            for(int j=0;j<121;j++) {
                int x=p==Q?X[j]:diff[Y[j]][prod[p][X[j]]];
                int y=p==Q?Y[j]:X[j];
                z=prod[z][x];
                vals[x]=y;
                vals[diff[0][x]]=diff[0][y];
            }
            int a=square_product_to_scale[prod[z][z]];
            ensure(a);
            auto at=[&](int h) {
                int i=prod[a][h];
                return prod[vals[i]][recip[i]];
            };
            int u=at(1),w=recip[diff[at(3)][u]];
            ensure(w);
            auto v=[&](int h) {
                return prod[prod[h][w]][diff[at(h)][u]];
            };
            images.push_back(number(v(9),v(27),v(81)));
        }
        for(int j=0;j<121;j++) { X[j]=frob[X[j]]; Y[j]=frob[Y[j]]; }
    }
    sort(images.begin(),images.end());
    ensure(images.size()==3654 && images.front()==number(b.c,b.d,b.e));
    int count=0;
    for(int i=0;i<3654;i+=b.multiplicity) {
        int k=images[i];
        ensure(k==images[i+b.multiplicity-1]);
        U bit=U(1)<<(k&63);
        ensure((valid[k>>6]&bit)!=0);
        valid[k>>6]^=bit;
        ++count;
    }
    return count;
}

int main(int argc,char** argv) {
    ensure(argc==2);
    init(); scales();
    int count=enumerate();
    printf("directly enumerated %d\n",count); fflush(stdout);
    ifstream file(argv[1]);
    Rep b;
    int n,lines=0,covered=0;
    while(file>>b.id>>b.c>>b.d>>b.e>>n>>b.multiplicity) {
        ensure(b.id==lines++ && b.multiplicity>0 && b.multiplicity*n==3654);
        ensure(0<=b.c && b.c<Q && 0<=b.d && b.d<Q && 0<=b.e && b.e<Q);
        int size=orbit(b);
        ensure(n==size);
        covered+=size;
    }
    ensure(file.eof() && count==covered);
    for(U m:valid) ensure(m==0);
    printf("representatives %d, covered %d, left 0\n",lines,covered);
}
