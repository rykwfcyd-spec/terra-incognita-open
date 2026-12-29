// Independent arithmetic and direct evaluation of a projected subspace.
// No inclusion of field.hpp or the orbit and neighbour-search routines.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace review {
using Small=std::uint16_t;
using Five=std::array<int,5>;
constexpr int order=729;
inline Small sum[order][order],diff[order][order],prod[order][order],recip[order],frob[order];
inline void ensure(bool b) {
    if (!b) throw std::runtime_error("independent check failed");
}

inline void init() {
    for(int x=0;x<order;x++) for(int y=0;y<order;y++) {
        int a=x,b=y,s=0;
        for(int j=1;j<order;j*=3) {
            s+=j*((a+b)%3);
            a/=3; b/=3;
        }
        sum[x][y]=Small(s);
        diff[s][x]=Small(y);
    }
    for(int x=0;x<order;x++) for(int y=0;y<order;y++) {
        int z=0;
        for(int b=243;b>0;b/=3) {
            z=sum[3*(z%243)][4*(z/243)];
            int u=y/b%3;
            while(u--) z=sum[z][x];
        }
        prod[x][y]=Small(z);
        if(z==1) recip[x]=Small(y);
    }
    for(int x=1;x<order;x++) {
        ensure(recip[x] && prod[x][recip[x]]==1);
        frob[x]=prod[x][prod[x][x]];
    }
}

inline int dot(int v, const Five& y) {
    int a=0;
    for(int b:y) {
        int r=v%3;
        if(r==1) a=sum[a][b];
        if(r==2) a=diff[a][b];
        v/=3;
    }
    return a;
}

// Use representatives with first non-zero trit 1.
inline std::vector<int> projective(int bound) {
    std::vector<int> result;
    for(int v=1;v<bound;v++) {
        int z=v;
        while(z%3==0) z/=3;
        if(z%3==1) result.push_back(v);
    }
    return result;
}

struct Rep {
    int id;
    int c,d,e;
    int multiplicity;
    Five image() const { return {0,3,c,d,e}; }
};
} // namespace review
