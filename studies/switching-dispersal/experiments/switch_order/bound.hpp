#pragma once
// Binary64, round-to-nearest, no fast-math, no reassociation or FTZ.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <limits>
#include <stdexcept>
#include <array>
#include <chrono>
#include <numeric>
#include <iostream>
#include <string>
using std::vector;
using std::max;
using std::min;
using std::abs;
using std::sqrt;
using std::size_t;
static_assert(std::numeric_limits<double>::is_iec559);
constexpr double unit=0x1p-53, tiny=1e-290;
inline double bump(double x){return x*(1+0x1p-47)+tiny;}
inline double down(double x){return x-abs(x)*0x1p-47-tiny;}
inline double up(double x){return x+abs(x)*0x1p-47+tiny;}
struct Ball {
    double m,r;
    Ball(double x=0,double d=0):m(x),r(d){}
    double lo() const {return r==0?m:down(m-r);}
    double hi() const {return r==0?m:up(m+r);}
    bool ok() const {return r>=0 && std::isfinite(m) && std::isfinite(r);}
    double mag() const {return r==0?abs(m):bump(abs(m)+r);}
};
inline Ball range(double a,double b){
    double c=(a+b)*0.5;
    return {c,bump(max(b-c,c-a))};
}
inline Ball operator+(Ball x,Ball y){
    double z=x.m+y.m;
    return {z,bump((x.r+y.r)+2*unit*abs(z))};
}
inline Ball operator-(Ball x){return {-x.m,x.r};}
inline Ball operator-(Ball x,Ball y){return x+(-y);}
inline Ball operator*(Ball x,Ball y){
    double z=x.m*y.m;
    return {z,bump(abs(x.m)*y.r+x.r*(abs(y.m)+y.r)+2*unit*abs(z))};
}
inline Ball operator/(Ball x,Ball y){
    double l=down(abs(y.m)-y.r);
    if(!(l>0)) return {0,INFINITY};
    double z=x.m/y.m;
    return {z,bump((x.r+abs(z)*y.r)/l+3*unit*abs(z))};
}
inline Ball sq(Ball x){return x*x;}
inline Ball root(Ball x){
    double a=std::sqrt(max(0.,x.lo())), b=std::sqrt(max(0.,x.hi()));
    return range(down(a),up(b));
}
inline Ball powi(Ball x,int n){
    Ball s=1;
    for(;n;n>>=1,x=x*x) if(n&1)s=s*x;
    return s;
}
inline Ball widen(Ball a,double e){return {a.m,bump(a.r+e)};}
inline std::ostream& operator<<(std::ostream& o,Ball x){return o<<"["<<x.lo()<<","<<x.hi()<<"]";}
inline double mag(double x){return abs(x);}
inline double mag(Ball x){return x.mag();}
inline double mid(double x){return x;}
inline double mid(Ball x){return x.m;}
inline double sigma(double){return 0;}
inline double sigma(Ball x){return x.r;}
template<class T> struct Array2 {
    int nr,nc;
    vector<T> a;
    Array2(int n=0,int m=0):nr(n),nc(m),a(n*m){}
    T* operator[](int i){return a.data()+i*nc;}
    const T* operator[](int i)const{return a.data()+i*nc;}
};
using Mat=Array2<double>;
using IMat=Array2<Ball>;
inline Mat inverse(Mat a){
    const int n=a.nr;
    Mat b(n,n);
    for(int i=0;i<n;i++)b[i][i]=1;
    for(int j=0;j<n;j++){
        int k=j;
        for(int i=j+1;i<n;i++) if(abs(a[i][j])>abs(a[k][j])) k=i;
        if(k!=j) for(int l=0;l<n;l++){std::swap(a[j][l],a[k][l]);std::swap(b[j][l],b[k][l]);}
        double inv=1/a[j][j];
        for(int l=j+1;l<n;l++) a[j][l]*=inv;
        for(int l=0;l<n;l++) b[j][l]*=inv;
        for(int i=0;i<n;i++) if(i!=j){
            double u=a[i][j];
            for(int l=j+1;l<n;l++) a[i][l]-=u*a[j][l];
            for(int l=0;l<n;l++) b[i][l]-=u*b[j][l];
        }
    }
    return b;
}

