// Independent row maxima by monotone divide and conquer. No hull or intersections.
// Usage: ./audit_linked < data/processed/tightened-bounds/linked.csv
#include <algorithm>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>

namespace {
using Int = long long;
using Wide = __int128_t;
constexpr int units = 1000000, step = 500, end = 16 * units / step;

struct Audit {
    int high;
    std::vector<Int> before, after;
    explicit Audit(int h) : high(h), before(end+1), after(end+1) {}

    // In row i the last maximizing column is nondecreasing in i. Earlier
    // columns have larger slope and the query decreases with i. New columns
    // enter at the right. Recurse only on the indicated interval of columns.
    void rows(int first, int last, int left, int right) {
        if (first > last) return;
        const int i = (first + last) / 2;
        Int carry = before[i] + units - i*step;
        int best = left;
        Int num = (carry + (left+high)*step)*before[left], den = units+before[left];
        for (int j=left+1; j<=std::min(right,i); ++j) {
            Int a = (carry + (j+high)*step)*before[j], b=units+before[j];
            if (Wide(a)*den >= Wide(num)*b) {
                best = j;
                num = a;
                den = b;
            }
        }
        after[i] = std::max({before[i],carry,(std::max(0LL,num)+high*(den-1))/den});
        rows(first,i-1,left,best);
        rows(i+1,last,best,right);
    }
    int advance(int n) {
        rows(0,end,0,end);
        before.swap(after);
        assert(before[0] <= n*Int(units) && before.back()<15*units);
        assert(std::is_sorted(before.rbegin(),before.rend()));
        int crossing = 0;
        while (before[crossing]+units>crossing*step) ++crossing;
        return (crossing-1+high)*step;
    }
};
}

int main() {
    std::string head;
    std::getline(std::cin,head);
    assert(head=="m,lo_ticks,hi_ticks");
    Audit lower(0), upper(1);
    int n,x,y,count=0;
    char a,b;
    while (std::cin >> n >> a >> x >> b >> y) {
        assert(n==count+2 && a==',' && b==',');
        int lo=lower.advance(n), hi=upper.advance(n);
        assert(lo==x && hi==y);
        if (n==3) {
            // Exact linked ratio 2-sqrt(3)/2.
            assert(4LL*(2*units-lo)*(2*units-lo)>=3LL*units*units);
            assert(4LL*(2*units-hi)*(2*units-hi)<=3LL*units*units);
        }
        ++count;
    }
    assert(count==1023 && std::cin.eof());
    std::cout << "Checked both linked endpoints for " << count << " horizons.\n";
}
