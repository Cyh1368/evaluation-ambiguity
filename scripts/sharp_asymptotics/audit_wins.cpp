// Independent forward mass by number of wins, ignoring deactivation.
// g++ -O3 scripts/sharp_asymptotics/audit_wins.cpp -o /tmp/audit_wins
// /tmp/audit_wins < data/processed/sharp-asymptotics/win.csv
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using I = long long;
using W = __int128_t;
constexpr W ticks = W(1000000000000LL)*1000000000000LL;
constexpr I d = 10000;

int main() {
    std::string line;
    std::getline(std::cin,line);
    int count=0;
    while(std::getline(std::cin,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::replace(line.begin(),line.end(),'"',' ');
        std::istringstream input(line);
        I m,k,z;
        std::string ratio;
        input>>m>>k>>ratio;
        W num=0, den=0;
        bool div=false;
        for(char c:ratio) {
            if(c=='/') {div=true;continue;}
            assert(c>='0' && c<='9');
            W& term=div?den:num;
            term=10*term+(c-'0');
            assert(term<ticks);
        }
        if(!div) den=1;
        assert(den>0);
        long double reported=(long double)num/den;
        std::vector<I> prices;
        while(input>>z) {
            assert(0<z && z<10000000000000LL);
            prices.push_back(z);
        }
        const I h=prices.size();
        assert(m>=k && k>0 && h>0 && m<=10000000 && h<=100000);
        assert(std::is_sorted(prices.begin(),prices.end()));
        assert(h>=k && prices[k-1]==prices[0]);
        std::vector<W> state(h+1);
        state[0]=ticks;
        for(I t=0;t<m;++t) {
            for(I i=std::min(t,h-1);i>=0;--i) {
                // Descending update. Incoming gains are still to arrive.
                W a=state[i];
                state[i+1]+=a*d/(d+prices[i]);
                state[i]=a*prices[i]/(d+prices[i]);
            }
        }
        // For each win index, sum over terminal levels retaining it.
        W income=0, tail=0;
        for(I i=h-1;i>=0;--i) {
            tail+=state[i+1];
            assert(tail<=ticks);
            W credit=tail*prices[0]/prices[i];
            if(i+k<h)
                credit=credit*(prices[i+k]-prices[i])/prices[i+k];
            income+=credit*(prices[i]+d)/(prices[0]+d);
        }
        const long double lower=(long double)income/ticks/k;
        std::cout.precision(20);
        std::cout<<m<<" "<<lower<<" "<<reported<<std::endl;
        W root=1000000000000LL;
        W target=(num*root/den)*root+((num*root%den)*root+den-1)/den;
        assert(income/k>=target && lower-reported<1e-4L);
        ++count;
    }
    assert(count==11);
}
