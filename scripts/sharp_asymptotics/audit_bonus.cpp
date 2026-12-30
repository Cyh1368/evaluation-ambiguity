// Direct enumeration of all predecessor indices for the linked price DP.
#include <algorithm>
#include <iostream>
#include <vector>
int main() {
    constexpr int G=20,n=9000;
    constexpr long long S=1000000000000LL;
    std::vector<long long> value(n+1);
    for(int i=1;i<=n;++i) {
        for(int j=1;j<i;++j)
            value[i]=std::max(value[i],value[j]+S-S*G/j-S*(j-1)/i);
        std::cout<<i<<" "<<value[i]<<"\n";
    }
}
