// Exhaustive audit of monotone Boolean functions on 1..6 labelled variables.
// Build with: c++ -O3 -std=c++17 check.cpp -o check && ./check
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using Word = uint64_t;
using List = vector<int>;
int C[7][7];
int choose(int n, int t) { return t<0 || t>n ? 0 : C[n][t]; }
void require(bool ok) {
    if (!ok) { cerr << "verification failed\n"; exit(1); }
}
List mul(const List& a, const List& b) {
    List r(a.size()+b.size()-1);
    for(size_t i=0;i<a.size();i++) for(size_t j=0;j<b.size();j++)
        r[i+j]+=a[i]*b[j];
    return r;
}
List block(int d) {
    List v(d+1);
    for(int j=1;j<=d;j++) v[j]=choose(d,j);
    return v;
}
struct Range {
    int D=0;
    List low, high, observedMin, observedMax, gap;
    int lowerEq=0, upperEq=0;
    Range(int n, List d): low(n+1), high(n+1,-1), observedMin(n+1,100),
            observedMax(n+1,-1), gap(n+1) {
        int r=d.size();
        List g{1};
        for(int a:d) { D+=a; g=mul(g,List(a,1)); }
        for(int j=0;j<=n;j++){
            int t=upper_bound(d.begin(),d.end(),n-j)-d.begin();
            low[j]=choose(n-t,j-t);
            for(int s=0;s<(int)g.size() && s<=n-r;s++)
                gap[j]+=g[s]*choose(n-r-s,j-r);
        }
        if(D<=n) high=gap;
        if(D==n+1){
            auto u=find_if(d.begin(),d.end(),[](int a){return a>1;});
            require(u!=d.end() && u!=d.end()-1);
            int a=*u, b=d.back(), m=a+b-1;
            List pair(m+1);
            for(int j=0;j<=m;j++) pair[j]=choose(m,j)-choose(m-a,j)
                -2*choose(m-b,j)+choose(m-b-1,j)+choose(0,j);
            d.erase(u); d.pop_back();
            for(int z:d) pair=mul(pair,block(z));
            high=pair;
        }
    }
};
int main(){
    for(int n=0;n<=6;n++){
        C[n][0]=1;
        for(int i=1;i<=n;i++) C[n][i]=C[n-1][i-1]+C[n-1][i];
    }
    const int dedekind[]={2,3,6,20,168,7581,7828354};
    vector<Word> prev{0,1};
    cout<<"n  nonconstant_functions  profiles  profiles_D_eq_n_plus_1  profiles_D_gt_n_plus_1\n";
    for(int n=1;n<=6;n++){
        int N=1<<n, count=0;
        vector<Word> next;
        map<List,Range> ranges;
        int weight[64]={};
        Word layer[7]={};
        for(int s=0;s<N;s++){
            weight[s]=__builtin_popcount(s);
            layer[weight[s]]|=Word(1)<<s;
        }
        Word all=n==6?~Word(0):(Word(1)<<N)-1;
        for(Word lo:prev) for(Word hi:prev) if((lo&hi)==lo){
            Word f=lo|(hi<<(N/2)); // truth table indexed by retained set
            if(n<6) next.push_back(f);
            if(f==0 || f==all) continue;
            count++;
            int r=n+1;
            List losses(n+1);
            for(int j=0;j<=n;j++) {
                losses[j]=__builtin_popcountll(layer[n-j]&~f);
                if(losses[j]) r=min(r,j);
            }
            List d(r,0);
            Word covered=0;
            for(int a=1;a<=n && !d.back();a++){
                covered|=layer[a]&f;
                for(int bit=0;bit<n;bit++){
                    int step=1<<bit;
                    // Bit positions having this coordinate zero.
                    Word zero=~Word(0)/((Word(1)<<step)+1);
                    covered|=(covered & zero)<<step;
                }
                for(int i=0;i<r;i++)
                    if(!d[i] && !(layer[n-i]&~covered)) d[i]=a;
            }
            require(is_sorted(d.begin(),d.end()) && d[0]>=1 && d.back()<=n-r+1);
            auto it=ranges.try_emplace(d,n,d).first;
            Range& v=it->second;
            for(int j=0;j<=n;j++) {
                require(v.low[j]<=losses[j] && losses[j]<=v.gap[j]);
                if(v.D<=n+1) require(losses[j]<=v.high[j]);
                v.observedMin[j]=min(v.observedMin[j],losses[j]);
                v.observedMax[j]=max(v.observedMax[j],losses[j]);
            }
            v.lowerEq+=losses==v.low;
            v.upperEq+=losses==v.high;
            if(v.D<=n && losses==v.high) {
                Word used=0;
                List widths;
                for(int s=1;s<N;s++) if((f>>s)&1){
                    bool minimal=true;
                    for(int t=s;t;t&=t-1) if((f>>(s^(t&-t)))&1) minimal=false;
                    if(minimal) {
                        require((used&s)==0);
                        used|=s;
                        widths.push_back(weight[s]);
                    }
                }
                sort(widths.begin(),widths.end());
                require(widths==d);
            }
        }
        require(count+2==dedekind[n]);
        require(int(ranges.size())==(1<<n)-1);
        int near=0,dense=0;
        for(auto& kv:ranges) {
            Range& v=kv.second;
            require(v.observedMin==v.low && v.lowerEq>0);
            if(v.D<=n+1) require(v.observedMax==v.high && v.upperEq>0);
            near+=v.D==n+1;
            dense+=v.D>n+1;
        }
        cout<<n<<"  "<<count<<"  "<<ranges.size()<<"  "<<near<<"  "<<dense<<endl;
        prev.swap(next);
    }
    cout<<"All layer bounds and specified equality cases verified.\n";
}
