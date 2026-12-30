// Independently verify the best M153F price bound for every (m,k).
// Usage: ./audit_prices < data/processed/tightened-bounds/prices.csv
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
using namespace std;
using I=long long;
constexpr I U=1000000, inf=1LL<<60;

// Two-stack queue. No heap or monotone pruning. The left block stores
// suffix minima and the right block stores all pushes and a running minimum.
struct Range {
    int front=0, mid=0, next=0;
    I right=inf;
    vector<I> block;
    explicit Range(int cap):block(cap+1){}
    void reset(){front=mid=next=0; right=inf;}
    void push(I x){block[next++]=x; right=min(right,x);}
    I least(int left){
        assert(left>=front && left<next);
        front=left;
        if(front>=mid) {
            for(int i=next-2;i>=front;--i) block[i]=min(block[i],block[i+1]);
            mid=next;
            right=inf;
        }
        return min(block[front],right);
    }
};

struct Entry {
    int m,k,g,a,p,interpolate,tail;
    I units,value,slack;
    bool better(const Entry& other) const {
        auto numerator=[](const Entry& e){return e.k*e.units+max(I(0),e.slack);};
        return __int128_t(numerator(*this))*other.a < __int128_t(numerator(other))*a;
    }
    void check() const {
        assert(1<=k && k<=m && m<=1000000 && 1<=a && a<=g && g<=10000);
        assert(p>=0 && p<=100000 && tail>=0 && tail<=m && units==g*U);
        assert(slack==value+U*(I(p)*k-min(I(p),I(tail)*a)));
        int cap=g*k;
        vector<I> old(cap+1), fresh(cap+1);
        Range large(cap),small(cap);
        for(int i=0;i<=cap;i++) old[i]=U*(I(tail)*a-min(I(i),I(tail)*g));
        for(int n=tail+1;n<=m;n++){
            large.reset();
            small.reset();
            int crossing=0;
            for(int i=0;i<=cap;i++){
                // At a mark the unspent budget is t=i-action. For action
                // <=a the other continuation has constant budget i. Split
                // t according to which continuation is more expensive.
                I level=old[i]+p*U;
                while(old[crossing]>level){
                    small.push(old[crossing]+U*(crossing-p));
                    ++crossing;
                }
                int left=max(i-a,0);
                I partial=old[i]+U*max(crossing,left);
                if(crossing>left){
                    partial=min(partial,small.least(left));
                    if(interpolate) {
                        I diff=old[crossing-1]-old[crossing];
                        I excess=level-old[crossing];
                        assert(diff>0 && excess>=0 && excess<diff && diff<=U*m);
                        I gain=U*excess/diff;
                        partial=min(partial,old[i]+crossing*U-gain);
                    }
                }
                // For larger actions, both continuations vary with t.
                if(i>=a){
                    int t=i-a;
                    large.push(t*U+max(old[t]-p*U,old[i]));
                    partial=min(partial,large.least(max(0,i-g)));
                }
                fresh[i]=partial+U*(a-i);
                if(i) fresh[i]=min(fresh[i],fresh[i-1]);
            }
            fresh.swap(old);
        }
        assert(old.back()==value);
    }
};

int main(){
    string s;
    getline(cin,s);
    assert(s=="m,k,g,a,price,interpolate,tail,units,value,slack");
    map<pair<int,int>,Entry> best;
    while(getline(cin,s)){
        replace(s.begin(),s.end(),',',' ');
        istringstream row(s);
        Entry e;
        if(!(row>>e.m>>e.k>>e.g>>e.a>>e.p>>e.interpolate>>e.tail>>e.units>>e.value>>e.slack))return 1;
        auto key=make_pair(e.m,e.k);
        if(!best.count(key) || e.better(best[key])) best[key]=e;
    }
    assert(!best.empty());
    for(auto& pair:best){
        auto& e=pair.second;
        e.check();
        cout<<"Price verified "<<e.m<<' '<<e.k<<' '<<e.value<<endl;
    }
}
