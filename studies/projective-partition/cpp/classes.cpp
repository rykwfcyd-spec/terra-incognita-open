// Enumerate every normal form and reduce by the pole and the Frobenius power.
#include "field.hpp"
#include <cstdio>
#include <vector>
using namespace ternary;
using namespace std;

static vector<unsigned char> state(Q*Q*Q);
static int index3(int c,int d,int e) { return (c*Q+d)*Q+e; }

static long long normals() {
    long long n=0;
    for(int c=0;c<Q;c++) for(int d=0;d<Q;d++) {
        Map f=extend({0,3,c,d,0});
        int z[40], count=0;
        Mask seen;
        for(int i=1;i<81;i++) if(i<neg[i]) {
            int a=mul[inv[i]][f[i]];
            if(seen.has(a)) break;
            z[count++]=a;
            seen.set(a);
        }
        if(count!=40) continue;
        // An equality between two new slopes implies equality with an old
        // slope by subtracting the two vectors with leading coefficient 1.
        bool bad[Q]={};
        for(int j=0;j<81;j++) {
            const auto& shift=add[neg[f[j]]];
            const auto& factor=mul[j+81];
            for(int a:z) bad[shift[factor[a]]]=true;
        }
        for(int e=0;e<Q;e++) if(!bad[e]) {
            state[index3(c,d,e)]=1;
            ++n;
        }
    }
    return n;
}

using Six=array<Word,6>;
static Six orthogonal[Q];
static int scalars[(Q-1)/2];
static int trit[5][D];
static void setup() {
    int i=0;
    for(int a=1;a<Q;a++) if(a<neg[a]) {
        scalars[i]=a;
        for(int x=0;x<Q;x++) if(mul[a][x]<D)
            orthogonal[x][i/64]|=Word(1)<<(i%64);
        ++i;
    }
    check(2*i==Q-1);
    for(int j=0;j<5;j++) for(int x=0;x<D;x++) trit[j][x]=x/radix[j]%3;
}

static int canonical(Basis x,Basis y) {
    int a=0;
    for(int i=0;i<6;i++) {
        Word u=orthogonal[x[0]][i] & orthogonal[x[1]][i] & orthogonal[x[2]][i]
              & orthogonal[x[3]][i] & orthogonal[x[4]][i];
        if(u) {
            check(!a && has_single_bit(u));
            a=scalars[64*i+countr_zero(u)];
        }
    }
    check(a!=0);
    for(int j=0;j<5;j++) {
        x[j]=mul[a][x[j]];
        y[j]=mul[a][y[j]];
    }
    // Gaussian elimination on the first projection with the second carried along.
    for(int j=0;j<5;j++) {
        int k=j;
        while(k<5 && !trit[j][x[k]]) ++k;
        check(k<5);
        swap(x[j],x[k]); swap(y[j],y[k]);
        if(trit[j][x[j]]==2) {
            x[j]=neg[x[j]];
            y[j]=neg[y[j]];
        }
        const int dx[]={0,neg[x[j]],x[j]},dy[]={0,neg[y[j]],y[j]};
        for(int r=0;r<5;r++) if(r!=j) {
            int m=trit[j][x[r]];
            x[r]=add[x[r]][dx[m]];
            y[r]=add[y[r]][dy[m]];
        }
    }
    const int b=neg[y[0]], h=inv[add[mul[inv[3]][y[1]]][b]];
    check(h!=0);
    for(int k=2;k<5;k++) y[k]=mul[h][add[y[k]][mul[b][radix[k]]]];
    return index3(y[2],y[3],y[4]);
}

int main() {
    init(); setup();
    const long long n=normals();
    fprintf(stderr,"normal forms %lld\n",n);
    long long counted=0;
    int id=0;
    for(int idx=0;idx<Q*Q*Q;idx++) if(state[idx]) {
        int c=idx/(Q*Q),d=idx/Q%Q,e=idx%Q;
        Basis x={1,3,9,27,81},y={0,3,c,d,e};
        Mask L=slopes(y);
        vector<int> current;
        int stab=0;
        for(int j=0;j<6;j++) {
            for(int p=0;p<=Q;p++) if(!L.has(p)) {
                Basis X=x,Y=y;
                if(p!=Q) {
                    for(int k=0;k<5;k++) X[k]=add[y[k]][mul[neg[p]][x[k]]];
                    Y=x;
                }
                int dest=canonical(X,Y);
                check(state[dest]!=0);
                if(state[dest]==1) {
                    current.push_back(dest);
                    state[dest]=2;
                }
                stab+=(dest==idx);
            }
            Mask next;
            for(int z=0;z<Q;z++) if(L.has(z)) next.set(cube[z]);
            L=next;
            for(int k=0;k<5;k++) { x[k]=cube[x[k]]; y[k]=cube[y[k]]; }
        }
        check(stab && current.size()*stab==6*(Q+1-R));
        for(int v:current) state[v]=0;
        counted+=current.size();
        printf("%d %d %d %d %zu %d\n",id,c,d,e,current.size(),stab);
        ++id;
        if(id%1000==0) { fflush(stdout); fprintf(stderr,"classes %d\n",id); }
    }
    check(n==counted);
    fprintf(stderr,"classes %d, accounted for %lld\n",id,counted);
}
