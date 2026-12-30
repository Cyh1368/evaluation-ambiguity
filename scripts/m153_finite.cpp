// M153F. A distribution-free finite upper via a causal fractional policy.
// Integer arithmetic, units 1/g for budget, 1/(g*scale) for loss.
// In the speedup every minimum is over an interval with monotone ends.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using std::min;
using std::max;
using std::vector;
using std::cout;
using Int = int64_t;
constexpr Int scale=1000000;

struct MinWindow {
    vector<int> pos;
    int l=0, r=0, cur=0;
    explicit MinWindow(int size) : pos(size+1) {}
    template<typename Func> int get(int from, int to, Func val) {
        while (cur<=to) {
            const Int t=val(cur);
            while (r>l && val(pos[r-1])>=t) --r;
            pos[r++]=cur++;
        }
        while (l<r && pos[l]<from) ++l;
        assert(l<r && pos[l]>=from && pos[l]<=to);
        return pos[l];
    }
};

Int value(int m,int k,int g,int a,int price,bool check,bool interp,int tail=0) {
    // Fractional check x/g for a mark, (x-a)_+/g otherwise.
    // y is current capacity in units of 1/g. Alpha=a/g, lambda=price/g.
    assert(m>=k && k>=1 && a>=0 && a<=g && price>=0);
    assert(4LL*(m+k)*g+2LL*price<std::numeric_limits<int>::max());
    const int cap=k*g;
    vector<Int> v(cap+1,0),w(cap+1);
    const Int fee=price*scale;
    assert(m<=1000000);
    MinWindow win1(cap),win2(cap);
    assert(0<=tail && tail<=m);
    for(int y=0;y<=cap;++y) v[y]=scale*(tail*a-min(y,tail*g));
    for(int n=tail+1;n<=m;++n) {
        win1.l=win1.r=win1.cur=0;
        win2.l=win2.r=win2.cur=0;
        int h=0;
        auto early=[&](int t){return t*scale+v[t]-fee;};
        auto late=[&](int t){return t*scale+max(v[t+a],v[t]-fee);};
        for(int y=0;y<=cap;++y) {
            // t=y-x. For x<=a, max(v[y],v[t]-price) changes at h.
            while(v[h]-fee>v[y]) ++h;
            int lo=max(0,y-a);
            int chosen=max(h,lo);
            Int best=v[y]+scale*chosen;
            if(h>lo) {
                int ii=win1.get(lo,h-1,early);
                if(early(ii)<best) {chosen=ii;best=early(ii);}
            }
            // x>=a. Both arguments depend only on t.
            if(y>=a) {
                int ii=win2.get(max(0,y-g),y-a,late);
                if(late(ii)<best) {chosen=ii;best=late(ii);}
            }
            if(check) {
                Int naive=std::numeric_limits<Int>::max();
                for(int x=0;x<=min(y,g);++x)
                    naive=min(naive,scale*(y-x)+max(v[y-max(0,x-a)],v[y-x]-fee));
                assert(best==naive);
            }
            // Also try the off-grid crossing v[t]=v[y]+fee. A convex
            // mixture of the two continuation plans realizes interpolation
            // at this budget. Round residual t up for the loss bound.
            // Validate the displayed grid policy directly, irrespective of
            // whether the interval minimization found the best candidate.
            int x=y-chosen;
            int u=max(0,x-a);
            assert(x>=0 && x<=min(y,g) && u<=x);
            assert(best+scale*(a-y)==scale*max(-u,a-x)+
                   max(v[y-u],v[y-x]-fee));
            if(interp && h>lo) {
                Int num=v[h-1]-v[y]-fee, den=v[h-1]-v[h];
                assert(0<num && num<=den && den<=m*scale);
                Int t=(h-1)*scale+(num*scale+den-1)/den;
                assert(t>=scale*(y-a) && t<=scale*y);
                assert((t-(h-1)*scale)*den>=num*scale);
                best=min(best,v[y]+t);
            }
            w[y]=best+scale*(a-y);
            // Any smaller budget remains feasible. Enforce monotonicity.
            if(y) w[y]=min(w[y],w[y-1]);
            assert(w[y]>=-scale*n*g && w[y]<=scale*n*g);
        }
        v.swap(w);
    }
    return v[cap];
}

int main(int argc, char** argv) {
    for(int g:{1,2,5,12,21}) for(int a=0;a<=g;++a)
        for(int price:{0,1,g,3*g,27*g})
            for(int k:{1,3,7}) for(bool interp:{false,true})
                (void)value(17,k,g,a,price,true,interp);
    if(argc>1) {
        assert((argc-1)%7==0);
        cout<<"m,k,g,a,price,interpolate,tail,units,value,slack\n";
        for(int i=1;i<argc;i+=7) {
            int m=std::stoi(argv[i]),k=std::stoi(argv[i+1]);
            int g=std::stoi(argv[i+2]),a=std::stoi(argv[i+3]),p=std::stoi(argv[i+4]);
            bool interp=std::stoi(argv[i+5])!=0;
            int tail=std::stoi(argv[i+6]);
            Int v=value(m,k,g,a,p,false,interp,tail);
            cout<<m<<","<<k<<","<<g<<","<<a<<","<<p<<","<<interp<<","<<tail
                <<","<<g*scale<<","<<v<<","<<(v+scale*(Int(p)*k-min(p,tail*a)))<<"\n";
        }
    } else cout<<"Small grid checks passed.\n";
}
