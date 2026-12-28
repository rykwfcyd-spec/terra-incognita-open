// GF(3^6) = GF(3)[t] / (t^6-t-1), least significant trit first.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <stdexcept>

namespace ternary {
using Word=std::uint64_t;
using Elem=std::uint16_t;
constexpr int Q=729, D=243, R=121, radix[]={1,3,9,27,81,243};
using Basis=std::array<int,5>;
using Map=std::array<int,D>;
inline Elem add[Q][Q],mul[Q][Q],neg[Q],inv[Q],cube[Q];

inline void check(bool b) {
    if (!b) throw std::runtime_error("invariant failed");
}
inline void init() {
    for(int a=0;a<Q;a++) for(int b=0;b<Q;b++) {
        int z=0;
        for(int p:radix) z+=p*((a/p+b/p)%3);
        add[a][b]=Elem(z);
        if(!z) neg[a]=Elem(b);
    }
    int pw[Q-1],lg[Q]={},v=1;
    for(int i=0;i<Q-1;i++) {
        check(v!=0 && !lg[v]);
        pw[i]=v; lg[v]=i+1;
        v=add[3*(v%D)][4*(v/D)];
    }
    check(v==1);
    for(int a=1;a<Q;a++) {
        inv[a]=Elem(pw[(Q-lg[a])%(Q-1)]);
        cube[a]=Elem(pw[(3*(lg[a]-1))%(Q-1)]);
        for(int b=1;b<Q;b++) mul[a][b]=Elem(pw[(lg[a]+lg[b]-2)%(Q-1)]);
        check(mul[a][inv[a]]==1);
    }
}

inline Map extend(const Basis& b) {
    Map out{};
    for(int j=0;j<5;j++) {
        int x=radix[j];
        for(int u=0;u<x;u++) {
            out[x+u]=add[b[j]][out[u]];
            out[2*x+u]=add[neg[b[j]]][out[u]];
        }
    }
    return out;
}

struct Mask {
    Word w[12]={};
    inline void set(int i) { w[i/64]|=Word(1)<<(i%64); }
    inline bool has(int i) const { return ((w[i/64]>>(i%64))&1)!=0; }
    inline bool disjoint(const Mask& b) const {
        for(int i=0;i<12;i++) if(w[i]&b.w[i]) return false;
        return true;
    }
};

inline Mask slopes(const Basis& b) {
    Map f=extend(b);
    Mask z;
    for(int i=1;i<D;i++) if(i<neg[i]) {
        int a=mul[inv[i]][f[i]];
        check(!z.has(a));
        z.set(a);
    }
    return z;
}
}  // namespace ternary
