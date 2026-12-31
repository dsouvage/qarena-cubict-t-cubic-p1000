// Independent checker for the marked support list.
// Count automorphisms by extending a basis of small-code words and
// matching the resulting partitions of physical coordinates exactly.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
#ifdef NDEBUG
#error Compile without -DNDEBUG
#endif
using namespace std;
using Bin=vector<int>;
using Count=long long;
int wt(int x){return popcount(unsigned(x));}
Count fac(int n){return n? n*fac(n-1):1;}
Bin all_words(const Bin& basis) {
    Bin W{0};
    for(int v:basis){
        int s=int(W.size());
        for(int j=0;j<s;++j)W.push_back(W[j]^v);
    }
    sort(W.begin(),W.end());
    assert(adjacent_find(W.begin(),W.end())==W.end());
    return W;
}
bool perpendicular(int v,const Bin &rows) {
    for(int w:rows)if(wt(v&w)&1)return false;
    return true;
}
int column(int bit,const Bin &rows) {
    int x=0;
    for(int w:rows)x=2*x+((bit&w)!=0);
    return x;
}
struct Code {
    int n,k,h,o,r;
    Bin E,key;
    array<Bin,32> bucket;
    bool read(){
        if(scanf("%d%d%d%d",&n,&k,&h,&o)!=4)return false;
        assert(n>=6 && n<=15 && k>=3 && k<=n-3 && h>=3 && o>=0 && o<n);
        Bin rows(k);
        for(int &x:rows){
            assert(scanf("%d",&x)==1 && 0<x && x<(1<<n));
            assert(!(wt(x)&1));
        }
        // Quotienting out the mark allows exactly one simple nonzero
        // input point per coset of its span.
        int mark=column(1<<o,rows);
        assert(mark);
        Bin occupied{0};
        for(int i=0;i<n;++i)if(i!=o){
            int x=column(1<<i,rows);
            occupied.push_back(min(x,x^mark));
        }
        sort(occupied.begin(),occupied.end());
        assert(adjacent_find(occupied.begin(),occupied.end())==occupied.end());
        Bin C=all_words(rows);
        int hullWords=0;
        for(int x:C)hullWords+=perpendicular(x,rows);
        assert(h<=k && hullWords==(1<<h));
        r=min(k,n-k);
        if(k<=n-k) E=C;
        else for(int x=0;x<(1<<n);++x)if(perpendicular(x,rows))E.push_back(x);
        assert(int(E.size())==1<<r);
        key={n,k,h};
        for(int word:E)bucket[tag(word)].push_back(word);
        for(const auto &b:bucket)key.push_back(int(b.size()));
        return true;
    }
    int tag(int w)const{return 2*wt(w)+((w>>o)&1);}
};

// A basis of the source is fixed once. For every possible corresponding
// target basis, compare the full partitions by checking each split. At
// the end, every free bijection inside matching blocks is an isomorphism.
struct Compare {
    const Code &A;
    int r;
    int split[8][16]={},counts[8]={};
    int src[8]={};
    Count factor=1;
    explicit Compare(const Code& source):A(source),r(A.r){
        Bin W=A.E;
        sort(W.begin(),W.end(),[&](int a,int b){
            auto sa=A.bucket[A.tag(a)].size(),sb=A.bucket[A.tag(b)].size();
            return sa==sb?a<b:sa<sb;
        });
        Bin basis(r?A.n:0), blocks={1<<A.o,((1<<A.n)-1)^(1<<A.o)};
        int depth=0;
        for(int v:W){
            int x=v;
            while(x && basis[countr_zero(unsigned(x))])
                x^=basis[countr_zero(unsigned(x))];
            if(!x)continue;
            basis[countr_zero(unsigned(x))]=x;
            src[depth]=v;
            counts[depth]=int(blocks.size());
            Bin next;
            for(int j=0;j<counts[depth];++j){
                int t=blocks[j];
                split[depth][j]=wt(t&v);
                if(t&v)next.push_back(t&v);
                if(t&~v)next.push_back(t&~v);
            }
            blocks=std::move(next);
            if(++depth==r)break;
        }
        assert(depth==r);
        for(int set:blocks)factor*=fac(wt(set));
    }
    Count extend(const Code &B,int depth,int *blocks)const{
        if(depth==r)return factor;
        Count total=0;
        int out[16];
        for(int v:B.bucket[A.tag(src[depth])]){
            int m=0; bool ok=true;
            for(int j=0;j<counts[depth];++j){
                int t=blocks[j];
                if(wt(t&v)!=split[depth][j]){ok=false;break;}
                if(t&v)out[m++]=t&v;
                if(t&~v)out[m++]=t&~v;
            }
            if(ok)total+=extend(B,depth+1,out);
        }
        return total;
    }
    Count count(const Code &B)const{
        assert(A.key==B.key);
        int start[2]={1<<B.o,((1<<B.n)-1)^(1<<B.o)};
        return extend(B,0,start);
    }
};
int main(){
    map<Bin,vector<Code>> earlier;
    int serial=0;Count pairs=0;
    while(true){
        Code a;
        if(!a.read())break;
        Compare test(a);
        Count aut=test.count(a);
        assert(aut>0 && fac(a.n-1)%aut==0);
        auto &bucket=earlier[a.key];
        for(const Code &b:bucket){assert(!test.count(b));++pairs;}
        printf("%d %d %d %d %lld %lld\n",++serial,a.n-1,a.k,a.h,aut,fac(a.n-1)/aut);
        bucket.push_back(std::move(a));
    }
    fprintf(stderr,"Validated %d inequivalent marked codes, %lld tied pairs separated exactly.\n",serial,pairs);
}
