// All finite neighbours of a block through infinity in PG(1,729).
// Plain C++20 by default. Define FAST512 for the AVX-512 set intersection.
#include "field.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>
#ifdef FAST512
#include <immintrin.h>
#endif
using namespace ternary;
using namespace std;
using U=uint32_t;
using Count=unsigned long long;
constexpr U low_mask=(U(1)<<27)-1;
constexpr int dirs[4]={27,81,108,135};   // t^3, t^4, t^4+t^3, t^4-t^3

struct alignas(64) Rows {
    // Entry h encodes h*27 + l by bit l.
    U w[32];
    bool has(int v) const { return ((w[v/27]>>(v%27))&1)!=0; }
    int list(int* output) const {
        int n=0;
#ifdef FAST512
        U occupied=_mm512_test_epi32_mask(load(0),load(0))
                   | (U(_mm512_test_epi32_mask(load(16),load(16)))<<16);
        for(;occupied;occupied&=occupied-1) {
            int j=countr_zero(occupied);
#else
        for(int j=0;j<27;j++) {
#endif
            for(U v=w[j];v;v&=v-1) output[n++]=27*j+countr_zero(v);
        }
        return n;
    }
#ifdef FAST512
    __m512i load(int i) const { return _mm512_load_si512(w+i); }
    void store(int i,__m512i x) { _mm512_store_si512(w+i,x); }
#endif
};

static Rows high_index[27];
static U zero_digit(int step) {
    U u=0;
    for(int j=0;j<27;j++) if(j/step%3==0) u|=U(1)<<j;
    return u;
}
static void setup() {
    init();
    for(int h=0;h<27;h++) for(int j=0;j<32;j++) high_index[h].w[j]=j<27?add[h][j]:31;
}

struct Translate {
    Rows low[27];
    // low[a].has(b) iff the original set contains b+a.
    template<int step> void rotate() {
        const U mask=zero_digit(step);
        for(int j=0;j<2*step;j++) {
            const Rows& a=low[j];
            Rows& b=low[j+step];
#ifdef FAST512
            const __m512i z=_mm512_set1_epi32(int(mask));
            for(int i:{0,16}) {
                __m512i v=a.load(i);
                b.store(i,_mm512_or_si512(
                    _mm512_srli_epi32(_mm512_andnot_si512(z,v),step),
                    _mm512_slli_epi32(_mm512_and_si512(z,v),2*step)));
            }
#else
            for(int i=0;i<32;i++) {
                U v=a.w[i];
                b.w[i]=((v&~mask)>>step)|((v&mask)<<(2*step));
            }
#endif
        }
    }
    void fill() { rotate<1>(); rotate<3>(); rotate<9>(); }
};

struct Triple {
    Rows zero;
    Translate plus,minus;

    // z must be admissible at d, z+c at d+t^2, z-c at d-t^2.
    void intersect(int c,Rows& out) const {
        const Rows& a=plus.low[c%27];
        const Rows& b=minus.low[neg[c%27]];
        const Rows& pi=high_index[c/27];
        const Rows& mi=high_index[neg[c/27]];
#ifdef FAST512
        for(int i:{0,16}) {
            __m512i u=_mm512_permutex2var_epi32(a.load(0),pi.load(i),a.load(16));
            __m512i v=_mm512_permutex2var_epi32(b.load(0),mi.load(i),b.load(16));
            out.store(i,_mm512_ternarylogic_epi32(u,v,zero.load(i),0x80));
        }
#else
        for(int j=0;j<32;j++) out.w[j]=zero.w[j]&a.w[pi.w[j]]&b.w[mi.w[j]];
#endif
    }
};

struct Block {
    Mask z;
    Basis f;
};

struct Search {
    // For each of 13 directions d in X/span(1,t) and u in span(1,t),
    // tab[d+u][r] contains all h such that (h+r)/(d+u) misses the anchor.
    Rows tab[D][Q];
    bool barred[Q];
    vector<Block> blocks;
    Count pairs=0, prefixes=0, raw=0;
    void prepare(const Basis& b) {
        Mask base=slopes(b);
        check(base.has(0));
        for(int i=0;i<Q;i++) barred[i]=i && base.has(inv[i]);
        check(count(barred,barred+Q,true)==R-1);
        for(int d=9;d<D;d+=9) {
            int top=d<27?9:(d<81?27:81);
            if(d/top!=1) continue;
            for(int x=d;x<d+9;x++) {
                U allowed[Q];
                for(int a=0;a<Q;a++) allowed[a]=!barred[mul[inv[x]][a]];
                for(int r=0;r<Q;r++) {
                    Rows& t=tab[x][r];
                    for(int i=0;i<27;i++) {
                        U v=0;
                        for(int j=0;j<27;j++) v|=allowed[add[r][27*i+j]]<<j;
                        t.w[i]=v;
                    }
                    for(int i=27;i<32;i++) t.w[i]=0;
                }
            }
        }
        blocks.clear();
        pairs=prefixes=raw=0;
    }

    void restrict9(Rows& out,int d,const int* f) const {
        const Rows& a=tab[d][0];
        const Rows& b=tab[d+1][f[1]];
        const Rows& c=tab[d+2][f[2]];
        const Rows& e=tab[d+3][f[3]];
        const Rows& g=tab[d+4][f[4]];
        const Rows& h=tab[d+5][f[5]];
        const Rows& j=tab[d+6][f[6]];
        const Rows& k=tab[d+7][f[7]];
        const Rows& m=tab[d+8][f[8]];
#ifdef FAST512
        for(int i:{0,16}) {
            auto x=_mm512_ternarylogic_epi32(a.load(i),b.load(i),c.load(i),0x80);
            auto y=_mm512_ternarylogic_epi32(e.load(i),g.load(i),h.load(i),0x80);
            auto z=_mm512_ternarylogic_epi32(j.load(i),k.load(i),m.load(i),0x80);
            out.store(i,_mm512_ternarylogic_epi32(x,y,z,0x80));
        }
#else
        for(int i=0;i<32;i++)
            out.w[i]=a.w[i]&b.w[i]&c.w[i]&e.w[i]&g.w[i]&h.w[i]&j.w[i]&k.w[i]&m.w[i];
#endif
    }

    void accept(Basis b) {
        ++raw;
        Map f=extend(b);
        Mask set;
        for(int x=1;x<D;x++) if(x<neg[x]) {
            int z=mul[inv[x]][f[x]];
            check(!barred[z]);
            if(set.has(z)) return;
            set.set(z);
        }
        blocks.push_back({set,b});
    }

    void neighbours(const Basis& b) {
        prepare(b);
        Triple test[4];
        Rows start,s[4];
        int cval[Q],dval[Q],evals[Q];
        for(int a=0;a<Q;a++) if(!barred[a]) for(int y=0;y<Q;y++) {
            int f[]={0,a,neg[a],y,add[y][a],add[y][neg[a]],neg[y],add[neg[y]][a],add[neg[y]][neg[a]]};
            if(a==mul[y][inv[3]] || barred[mul[y][inv[3]]] ||
               barred[mul[f[4]][inv[4]]] || barred[mul[f[5]][inv[5]]]) continue;
            ++pairs;
            restrict9(start,9,f);
            int nc=start.list(cval);
            prefixes+=nc;
            for(int i=0;i<4;i++) {
                Triple& v=test[i];
                restrict9(v.zero,dirs[i],f);
                restrict9(v.plus.low[0],dirs[i]+9,f);
                restrict9(v.minus.low[0],dirs[i]+18,f);
                v.plus.fill(); v.minus.fill();
            }
            for(int ic=0;ic<nc;ic++) {
                int c=cval[ic];
                for(int i=0;i<4;i++) test[i].intersect(c,s[i]);
                int nd=s[0].list(dval),ne=s[1].list(evals);
                for(int id=0;id<nd;id++) {
                    int d=dval[id];
                    const auto& plus=add[d];
                    const auto& minus=add[neg[d]];
                    for(int ie=0;ie<ne;ie++) {
                        int e=evals[ie];
                        if(s[2].has(plus[e]) && s[3].has(minus[e])) accept({a,y,c,d,e});
                    }
                }
            }
        }
    }
};

struct Result {
    Count edges=0,tri=0,four=0,five=0,good=0;
    vector<array<Basis,5>> certificates;
};

static Result count_cliques(const vector<Block>& a,const Basis& base) {
    int n=int(a.size());
    Result r;
    vector<int> next;
    for(int i=0;i<n;i++) {
        next.clear();
        for(int j=i+1;j<n;j++) if(a[i].z.disjoint(a[j].z)) next.push_back(j);
        r.edges+=next.size();
        for(int j:next) for(int k:next) if(k>j && a[j].z.disjoint(a[k].z)) {
            ++r.tri;
            for(int l:next) if(l>k && a[j].z.disjoint(a[l].z) && a[k].z.disjoint(a[l].z)) {
                ++r.four;
                for(int m:next) if(m>l && a[j].z.disjoint(a[m].z) &&
                      a[k].z.disjoint(a[m].z) && a[l].z.disjoint(a[m].z)) {
                    ++r.five;
                    Mask z=slopes(base);
                    vector<int> holes;
                    for(int p=0;p<Q;p++) {
                        if(p && z.has(inv[p])) continue;
                        bool covered=false;
                        for(int h:{i,j,k,l,m}) if(a[h].z.has(p)) covered=true;
                        if(!covered) holes.push_back(p);
                    }
                    check(holes.size()==4);
                    int u=holes[0],v=holes[1],w=holes[2],h=holes[3];
                    int x=mul[add[h][neg[u]]][add[w][neg[v]]];
                    int y=mul[add[h][neg[v]]][add[w][neg[u]]];
                    if(x==neg[y]) {
                        ++r.good;
                        if(r.certificates.empty()) r.certificates.push_back({a[i].f,a[j].f,a[k].f,a[l].f,a[m].f});
                    }
                }
            }
        }
    }
    return r;
}

int main(int argc,char** argv) {
    if(argc<2 || argc>6) {
        fprintf(stderr,"usage: neighbours classes.txt [start [end [threads [step]]]]\n");
        return 2;
    }
    setup();
    vector<Basis> reps;
    ifstream file(argv[1]);
    int id,c,d,e,num,stab;
    Count total=0;
    while(file>>id>>c>>d>>e>>num>>stab) {
        check(id==int(reps.size()) && num*stab==3654);
        check(0<=c && c<Q && 0<=d && d<Q && 0<=e && e<Q);
        total+=num;
        reps.push_back({0,3,c,d,e});
    }
    check(file.eof() && total==61920684 && reps.size()==16956);
    int start=argc>2?atoi(argv[2]):0;
    int end=argc>3?atoi(argv[3]):int(reps.size());
    int jobs=argc>4?atoi(argv[4]):1;
    int step=argc>5?atoi(argv[5]):1;
    check(0<=start && start<end && end<=int(reps.size()) && jobs>0 && step>0);
    atomic<int> next(start);
    mutex output;
    auto work=[&]() {
        unique_ptr<Search> s(new Search);
        for(;;) {
            int i=next.fetch_add(step);
            if(i>=end) break;
            auto before=chrono::steady_clock::now();
            s->neighbours(reps[i]);
            Result r=count_cliques(s->blocks,reps[i]);
            auto after=chrono::steady_clock::now();
            double elapsed=chrono::duration<double>(after-before).count();
            lock_guard<mutex> lock(output);
            printf("%d %llu %llu %llu %zu %llu %llu %llu %llu %llu\n",i,s->pairs,s->prefixes,
                   s->raw,s->blocks.size(),r.edges,r.tri,r.four,r.five,r.good);
            for(const auto& solution:r.certificates) {
                printf("solution %d",i);
                for(auto b:solution) for(int x:b) printf(" %d",x);
                puts("");
            }
            fflush(stdout);
            fprintf(stderr,"anchor %d %.3f seconds\n",i,elapsed);
        }
    };
    vector<thread> workers;
    for(int j=0;j<jobs;j++) workers.emplace_back(work);
    for(auto& w:workers) w.join();
}
