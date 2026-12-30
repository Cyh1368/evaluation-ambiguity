// Directed bounds on the linked one-audit conjugate. See linked.md.
#include <algorithm>
#include <cassert>
#include <deque>
#include <iostream>
#include <vector>
using namespace std;
using I=long long;
using W=__int128_t;
constexpr I D=1000000, step=500, last=16*D/step;
struct Line {
    I b,w;
    W num(I t) const {return W(t+b)*w;}
    I den() const {return w+D;}
    bool beats(Line y,I t) const {return num(t)*y.den()>=y.num(t)*den();}
};
// Intersection of i,j at (j.b*j.w*i.den-i.b*i.w*j.den)/(D*(i.w-j.w)).
W cross(Line i, Line j){return j.num(0)*i.den()-i.num(0)*j.den();}
I update(vector<I>& g,bool up,int n){
    vector<I> z(g.size());
    deque<Line> h;
    for(I i=0;i<=last;i++){
        I a=i*step,t=D-a+g[i];
        if(i)assert(g[i-1]>=g[i]);
        assert(g[i]<=n*D);
        Line l{a+(up?step:0),g[i]};
        if(!h.empty() && h.back().w==l.w)h.pop_back();
        while(h.size()>1){
            Line p=h[h.size()-2],q=h.back();
            if(cross(p,q)*(q.w-l.w)>cross(q,l)*(p.w-q.w))break;
            h.pop_back();
        }
        h.push_back(l);
        while(h.size()>1 && h[1].beats(h[0],t))h.pop_front();
        auto j=h.front();
        z[i]=max({g[i],t,I((j.num(t)+(up?j.den()-1:0))/j.den())});
        if(n<=6 && i%211==0)
            for(int u=0;u<=i;u++)assert(j.beats({u*step+(up?step:0),g[u]},t));
    }
    g.swap(z);
    assert(g.back()<last*step-D);
    I i=D/step;
    while(g[i]>i*step-D)i++;
    return (up?i:i-1)*step;
}
int main(){
    vector<I> lo(last+1),hi(last+1);
    cout<<"m,lo_ticks,hi_ticks\n";
    for(int n=2;n<=1024;n++){
        I a=update(lo,false,n), b=update(hi,true,n);
        cout<<n<<","<<a<<","<<b<<"\n";
    }
}
