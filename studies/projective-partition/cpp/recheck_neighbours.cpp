// Second disjointness search. Switch pole, domain, basis, arithmetic, and
// the join: project the last two unknowns onto three trits, then lift.
#include "recheck.hpp"
#include <atomic>
#include <bit>
#include <bitset>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <mutex>
#include <thread>
#ifdef FAST512
#include <immintrin.h>
#endif

using namespace std;
using namespace review;
using Bits=bitset<order>;
using U=uint32_t;
constexpr U full=(U(1)<<27)-1;
static Five domain;
static int argument[243],divisor[243];
static vector<int> points;
static U perm9[9][512];

// Translate one set in GF(3)^3: bit x of the result equals bit x+a of w.
inline U translate(U w,int a) {
    const auto& p=perm9[a%9];
    U v=p[w&511] | (p[(w>>9)&511]<<9) | (p[w>>18]<<18);
    int n=9*(a/9);
    return (v>>n) | ((v<<(27-n))&full);
}

// Split each value as i + 27*j, and store j as the bit position.
struct alignas(64) Slice {
    U m[32];
    U support() const {
#ifdef FAST512
        return _mm512_cmpneq_epi32_mask(_mm512_load_si512(m),_mm512_setzero_si512())
             | (U(_mm512_cmpneq_epi32_mask(_mm512_load_si512(m+16),_mm512_setzero_si512()))<<16);
#else
        U z=0;
        for(int i=0;i<27;i++) if(m[i]) z|=U(1)<<i;
        return z;
#endif
    }
};
static Slice index_shift[27];
static void begin_check() {
    init();
    int a=1;
    for(int i=0;i<28;i++) a=prod[a][3]; // order 26, generates GF(27)*
    domain={1,a,prod[a][a],3,prod[a][3]};
    Bits distinct;
    for(int i=0;i<243;i++) {
        argument[i]=dot(i,domain);
        divisor[i]=recip[argument[i]];
        ensure(!distinct[argument[i]]);
        distinct.set(argument[i]);
    }
    points=projective(243);
    for(int r=0;r<9;r++) for(int b=0;b<512;b++) {
        U y=0;
        for(int j=0;j<9;j++) if(b&(1<<sum[r][j])) y|=U(1)<<j;
        perm9[r][b]=y;
    }
    for(int r=0;r<27;r++) for(int i=0;i<32;i++) {
        index_shift[r].m[i]=(i<27?sum[r][i]:31);
        if(i<27) ensure(translate(U(1)<<i,r)==(U(1)<<diff[i][r]));
    }
}

struct Lists {
    Slice centre,moves[2][27];

    void shift() {
        // Fixed translations of the high 3 trits, generated one digit at a time.
        for(int pos=1;pos<27;pos*=3) {
            U first=0;
            for(int i=0;i<27;i++) if(i/pos%3==0) first|=U(1)<<i;
            for(auto& group:moves) for(int k=0;k<pos;k++) {
                const Slice& a=group[k];
                Slice& b=group[k+pos];
                Slice& c=group[k+2*pos];
                for(int j=0;j<32;j++) {
                    U u=a.m[j];
                    b.m[j]=((u&first)<<(2*pos))|((u&~first)>>pos);
                    c.m[j]=((u&(first<<(2*pos)))>>(2*pos))|((u&~(first<<(2*pos)))<<pos);
                }
            }
        }
    }

    // Require compatibility with the entire three-dimensional subspace.
    inline void select(int u,int v,Slice& z) const {
        auto& r=moves[0][v];
        auto& s=moves[1][diff[0][v]];
        auto& a=index_shift[u];
        auto& b=index_shift[diff[0][u]];
#ifdef FAST512
        for(int i=0;i<32;i+=16) {
            __m512i x=_mm512_permutex2var_epi32(_mm512_load_si512(r.m),_mm512_load_si512(a.m+i),
                                                _mm512_load_si512(r.m+16));
            __m512i y=_mm512_permutex2var_epi32(_mm512_load_si512(s.m),_mm512_load_si512(b.m+i),
                                                _mm512_load_si512(s.m+16));
            _mm512_store_si512(z.m+i,_mm512_ternarylogic_epi32(_mm512_load_si512(centre.m+i),x,y,128));
        }
#else
        for(int i=0;i<32;i++) z.m[i]=centre.m[i]&r.m[a.m[i]]&s.m[b.m[i]];
#endif
    }
};

struct Choice { Bits occupied; Five values; };
using Count=unsigned long long;
struct Independent {
    // Directions of the quotient by GF(27). Points of the subfield itself
    // get a separate slice. Position d+u is a projective coefficient vector.
    static constexpr int offsets[4]={27,81,108,135};
    struct SliceTable {
        Slice at[9][order];
        void fill(int d,const Bits& C) {
            for(int i=0;i<9;i++) {
                int x=argument[d+i];
                int taken[120],n=0;
                for(int z=0;z<order;z++) if(C[z]) taken[n++]=prod[x][z];
                ensure(n==120);
                for(int r=0;r<order;r++) {
                    Slice& t=at[i][r];
                    fill_n(t.m,27,full);
                    fill_n(t.m+27,5,U(0));
                    for(int w:taken) {
                        int h=diff[w][r];
                        t.m[h%27]&=~(U(1)<<(h/27));
                    }
                }
            }
        }
        void read(const int* y,Slice& t) const {
            t=at[0][0];
            for(int i=1;i<9;i++) {
                const auto& s=at[i][y[i]];
                for(int r=0;r<32;r++) t.m[r]&=s.m[r];
            }
        }
    };
    SliceTable third,side[4][3];
    Bits exclude;
    vector<Choice> solutions;
    Count complete,matched;
    void reset(const Rep& base) {
        complete=matched=0;
        solutions.clear();
        exclude.reset();
        // Send 1, not 0, to infinity. All 120 other points go to 1/(z-1).
        for(int i:points) {
            int z=prod[dot(i,base.image())][recip[i]];
            if(z!=1) exclude.set(recip[diff[z][1]]);
        }
        ensure(exclude.count()==120);
        third.fill(9,exclude);
        for(int k=0;k<4;k++) for(int r=0;r<3;r++) side[k][r].fill(offsets[k]+9*r,exclude);
    }
    void verify(const Five& b) {
        ++complete;
        Bits hit;
        for(int j:points) {
            int z=prod[divisor[j]][dot(j,b)];
            ensure(!exclude[z]);
            if(hit[z]) return;
            hit.set(z);
        }
        ensure(hit.count()==121);
        solutions.push_back({hit,b});
    }

    void join(int a,int b,int c,const Slice* u) {
        U A=u[0].support(),B=u[1].support(),C=u[2].support(),D=u[3].support();
        // Low trits: r, s, s+r and s-r must all have a lift.
        for(;A;A&=A-1) {
            int r=countr_zero(A);
            U lifted=B&translate(C,r)&translate(D,diff[0][r]);
            for(;lifted;lifted&=lifted-1) {
                int s=countr_zero(lifted);
                ++matched;
                U e=u[1].m[s],p=u[2].m[sum[s][r]],m=u[3].m[diff[s][r]];
                // High trits: use the same four equations on these fibres.
                for(U h=u[0].m[r];h;h&=h-1) {
                    int i=countr_zero(h);
                    U last=e&translate(p,i)&translate(m,diff[0][i]);
                    for(;last;last&=last-1) {
                        int j=countr_zero(last);
                        verify({a,b,c,r+27*i,s+27*j});
                    }
                }
            }
        }
    }
    void run(const Rep& base) {
        reset(base);
        Lists value[4];
        Slice u[4],range;
        for(int a=0;a<order;a++) if(!exclude[a]) for(int b=0;b<order;b++) {
            int y[9]={0,a,diff[0][a]};
            for(int i=0;i<3;i++) {
                y[i+3]=sum[y[i]][b];
                y[i+6]=diff[y[i]][b];
            }
            bool ok=true;
            int h[4]={1,3,4,7};
            Bits initial;
            for(int j:h) {
                int z=prod[divisor[j]][y[j]];
                if(exclude[z] || initial[z]) { ok=false; break; }
                initial.set(z);
            }
            if(!ok) continue;
            third.read(y,range);
            for(int j=0;j<4;j++) {
                side[j][0].read(y,value[j].centre);
                side[j][1].read(y,value[j].moves[0][0]);
                side[j][2].read(y,value[j].moves[1][0]);
                value[j].shift();
            }
            for(int i=0;i<27;i++) for(U mask=range.m[i];mask;mask&=mask-1) {
                int j=countr_zero(mask);
                for(int k=0;k<4;k++) value[k].select(i,j,u[k]);
                join(a,b,i+27*j,u);
            }
        }
    }
};

struct CheckPacks {
    const vector<Choice>& choices;
    Count sizes[6]={};
    void visit(int depth,const Bits& covered,const vector<int>& live) {
        ++sizes[depth];
        if(depth==5 || live.empty()) return;
        vector<int> more;
        for(size_t j=0;j<live.size();j++) {
            int x=live[j];
            Bits next=covered|choices[x].occupied;
            ensure(next.count()==size_t(121*(depth+1)));
            more.clear();
            for(size_t k=j+1;k<live.size();k++)
                if((next&choices[live[k]].occupied).none()) more.push_back(live[k]);
            visit(depth+1,next,more);
        }
    }
    void run() {
        vector<int> ids;
        for(int j=0;j<int(choices.size());j++) ids.push_back(j);
        visit(0,Bits(),ids);
    }
};

int main(int argc,char** argv) {
    if(argc<2 || argc>6) {
        fprintf(stderr,"usage: recheck_neighbours classes.txt [start [end [threads [step]]]]\n");
        return 2;
    }
    begin_check();
    ifstream input(argv[1]);
    Rep b;
    int n;
    vector<Rep> reps;
    while(input>>b.id>>b.c>>b.d>>b.e>>n>>b.multiplicity) {
        ensure(b.id==int(reps.size()) && n*b.multiplicity==3654);
        reps.push_back(b);
    }
    ensure(input.eof() && reps.size()==16956);
    int start=argc>2?atoi(argv[2]):0;
    int end=argc>3?atoi(argv[3]):int(reps.size());
    int jobs=argc>4?atoi(argv[4]):1;
    int step=argc>5?atoi(argv[5]):1;
    ensure(0<=start && start<end && end<=int(reps.size()) && jobs>0 && step>0);
    atomic<int> task(end-1-((end-1-start)%step));
    mutex output;
    auto work=[&]() {
        unique_ptr<Independent> p(new Independent);
        for(;;) {
            int i=task.fetch_sub(step);
            if(i<start) return;
            auto before=chrono::steady_clock::now();
            p->run(reps[i]);
            CheckPacks cnt{p->solutions};
            cnt.run();
            double t=chrono::duration<double>(chrono::steady_clock::now()-before).count();
            lock_guard<mutex> l(output);
            printf("%d %llu %llu",i,p->matched,p->complete);
            for(int j=1;j<=5;j++) printf(" %llu",cnt.sizes[j]);
            puts(""); fflush(stdout);
            fprintf(stderr,"anchor %d %.3f seconds\n",i,t);
        }
    };
    vector<thread> workers;
    for(int j=0;j<jobs;j++) workers.emplace_back(work);
    for(auto& w:workers) w.join();
}
