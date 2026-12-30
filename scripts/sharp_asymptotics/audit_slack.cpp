// M153F negative residuals. Direct budget enumeration with interpolation.
// This check deliberately has no window minimizer or monotone-pointer search.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
using I = long long;
void check(int m,int k,int g,int a,int price,I target) {
    constexpr I u=1000000;
    const I fee=price*u;
    int cap=k*g;
    std::vector<I> v(cap+1),w(cap+1);
    for(int y=0;y<=cap;++y) v[y]=(a-std::min(y,g))*u;
    for(int t=2;t<=m;++t) {
        for(int y=0;y<=cap;++y) {
            I val=v[y]+u*a;
            for(int x=1;x<=std::min(g,y);++x) {
                I marked=v[y-x]-fee;
                I clear=v[y-std::max(0,x-a)];
                val=std::min(val,(a-x)*u+std::max(marked,clear));
                if(x<=a && marked>clear && v[y-x+1]-fee<=clear) {
                    I den=v[y-x]-v[y-x+1];
                    I left=(marked-clear)*u;
                    I correction=left/den+(left%den!=0);
                    val=std::min(val,(a-x)*u+clear+correction);
                }
            }
            w[y]=val;
        }
        for(int y=1;y<=cap;++y) w[y]=std::min(w[y],w[y-1]);
        w.swap(v);
    }
    I slack=v[cap]+k*fee-u*std::min(price,a);
    std::cout<<m<<" "<<slack<<std::endl;
    assert(slack==target);
}
int main() {
    check(200,100,500,250,250,-25000000000LL);
    check(300,100,600,448,455,-499774697LL);
}
