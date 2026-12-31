// Census of even binary spaces C on at most 15 coordinates with distinct,
// nonzero columns, hull dimension at least three.  The output includes
// one representative per admissible marked-coordinate orbit.
// Build with a C++20 compiler, assertions enabled.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error Compile without -DNDEBUG
#endif

using namespace std;
using Bin = vector<int>;
using U = uint64_t;
int weight(int x) { return popcount(unsigned(x)); }
int parity(int x) { return weight(x) & 1; }

Bin echelon(Bin words, int n) {
    int k=0;
    for (int b=1;b<(1<<n);b*=2) {
        int j=k;
        while (j<int(words.size()) && !(words[j]&b)) ++j;
        if (j==int(words.size())) continue;
        swap(words[k],words[j]);
        for (int i=0;i<int(words.size());++i)
            if (i!=k && (words[i]&b)) words[i]^=words[k];
        ++k;
    }
    words.resize(k);
    return words;
}
Bin dual(const Bin &gen, int n) {
    Bin R=echelon(gen,n), C;
    int pivots=0;
    for (int x:R) pivots|=x&-x;
    for (int b=1;b<(1<<n);b*=2) if (!(pivots & b)) {
        int x=b;
        for (int g:R) if (g&b) x|=g&-g;
        C.push_back(x);
    }
    assert(int(C.size()+R.size())==n);
    return C;
}
int hull(const Bin &gen) {
    int r=int(gen.size());
    Bin gram(r);
    for (int i=0;i<r;++i) for (int j=0;j<r;++j)
        gram[i]|=parity(gen[i]&gen[j])<<j;
    return r-int(echelon(gram,r).size());
}
Bin columns(const Bin &R,int n) {
    Bin col(n);
    for (int j=0;j<int(R.size());++j)
        for (int i=0;i<n;++i) col[i]|=((R[j]>>i)&1)<<j;
    return col;
}

// The integer hashes only partition the search. A collision never
// authorizes deletion. Equivalence requires a checked invertible map
// preserving every column multiplicity on the entire vector space.
U mix(U x) {
    x^=x>>30; x*=0xbf58476d1ce4e5b9ULL; x^=x>>27;
    x*=0x94d049bb133111ebULL; return x^(x>>31);
}
template<class T> void walsh(T *v,int size) {
    for(int b=1;b<size;b*=2) for(int i=0;i<size;i+=2*b)
        for(int j=i;j<i+b;++j) {
            T x=v[j], y=v[j+b];
            v[j]=x+y; v[j+b]=x-y;
        }
}
struct Geometry {
    int dim,size,nt;
    array<int,15> points{};
    array<int,128> multiplicity{};
    array<U,128> color{};
    U invariant;
    Geometry(const Bin &R,int n,int mark=-1) {
        dim=int(R.size()); assert(dim<=7); size=1<<dim; nt=0;
        int f[128]={};
        for(int i=0;i<n;++i) {
            int x=0;
            for(int r=0;r<dim;++r) x|=((R[r]>>i)&1)<<r;
            assert(x); // D contains 1 and D-perp is simple.
            if (!multiplicity[x]) points[nt++]=x;
            multiplicity[x]+=1+(i==mark ? 16:0);
            ++f[x];
        }
        // A column map permutes the dual characters. Transport the
        // codeword weights back to the column space by Walsh transform.
        walsh(f,size);
        for(int i=0;i<size;++i) color[i]=mix(1+((n-f[i])/2));
        walsh(color.data(),size);
        invariant=0;
        for(int i=0;i<size;++i) {
            color[i]=mix(color[i]+mix(multiplicity[i]));
            invariant+=color[i];
        }
    }
    bool same(int x,const Geometry &other,int y) const {
        return multiplicity[x]==other.multiplicity[y] && color[x]==other.color[y];
    }
};

struct Iso {
    const Geometry &a,&b;
    int src[128]={},dst[128]={};
    bool used[128]={};
    bool match(int count) {
        if(count==a.size) return true;
        int x=src[count];
        for (int j=0;j<b.nt;++j) {
            int y=b.points[j];
            if (used[y] || !a.same(x,b,y)) continue;
            bool ok=true;
            for(int i=0;i<count;++i) {
                dst[count+i]=dst[i]^y;
                if (!a.same(src[count+i],b,dst[count+i])) {ok=false;break;}
            }
            if(!ok) continue;
            for(int i=count;i<2*count;++i) used[dst[i]]=true;
            if(match(count*2)) return true;
            for(int i=count;i<2*count;++i) used[dst[i]]=false;
        }
        return false;
    }
    bool test() {
        if(a.invariant!=b.invariant || a.nt!=b.nt || a.dim!=b.dim) return false;
        bool added[128]={};
        added[0]=true;
        used[0]=true;
        for(int count=1;count<a.size;count*=2) {
            int best=100, x=-1;
            for(int k=0;k<a.nt;++k) {
                int trial=a.points[k];
                if(added[trial]) continue;
                int options=0;
                for(int j=0;j<b.nt;++j) if(a.same(trial,b,b.points[j])) ++options;
                if(!options) return false;
                if(options<best) {best=options;x=trial;}
            }
            assert(x>=0);
            for(int i=0;i<count;++i) {
                src[i+count]=src[i]^x;
                added[src[i+count]]=true;
            }
        }
        return match(1);
    }
};

struct Candidate {
    Bin D;
    Geometry g;
    Candidate(const Bin& rows, const Geometry &G):D(rows),g(G){}
};
struct Set {
    int n;
    vector<Candidate> records;
    unordered_map<U,vector<int>> buckets;
    long long tested=0;
    explicit Set(int N):n(N) {}
    void offer(const Bin& D) {
        ++tested;
        Geometry g(int(D.size())<=n/2 ? D:dual(D,n),n);
        auto &bucket=buckets[g.invariant];
        for(int i:bucket) if(Iso{g,records[i].g}.test()) return;
        bucket.push_back(int(records.size()));
        records.emplace_back(D,g);
    }
};

void extend(Set& next, const Bin &D, int maxr) {
    const int n=next.n, r=int(D.size());
    Bin labels=columns(D,n), types;
    int one[32768]={};
    for(int i=0;i<n;++i) {
        int t=labels[i];
        if(!one[t]) types.push_back(t);
        one[t]|=1<<i;
    }
    sort(types.begin(),types.end(),[&](int a,int b){
        return weight(one[a])<weight(one[b]) ||
                (weight(one[a])==weight(one[b]) && a<b);
    });
    Bin piv(r), options={0};
    // An old row combination can toggle any chosen subset of pivot
    // types. Normalize each of those counts to at most half.
    for(int t:types) {
        int x=t;
        while(x && piv[countr_zero(unsigned(x))]) x^=piv[countr_zero(unsigned(x))];
        int m=weight(one[t]);
        if(x) { piv[countr_zero(unsigned(x))]=x; m/=2; }
        int rest=one[t], bits=0, before=int(options.size());
        for(int k=1;k<=m;++k) {
            bits|=rest&-rest;
            rest&=rest-1;
            for(int i=0;i<before;++i) options.push_back(options[i]|bits);
        }
    }
    Bin C=dual(D,n);
    Bin col=columns(C,n);
    bool forbidden[32768]={};
    forbidden[0]=true;
    for(int i=0;i<n;++i) {
        forbidden[col[i]]=true;
        for(int j=0;j<i;++j) forbidden[col[i]^col[j]]=true;
    }
    Bin child=D; child.push_back(0);
    for(int x:options) {
        int z=0;
        for(int y=x;y;y&=y-1) z^=col[countr_zero(unsigned(y))];
        if(forbidden[z]) continue; // New coset has a word of weight <=2.
        child[r]=x;
        if(r+1+3>maxr && hull(child)+(maxr-r-1)<3) continue;
        next.offer(child);
    }
}

void run(int n) {
    int maxr=n-bit_width(unsigned(n)); // At most 2^K-1 distinct nonzero columns.
    Set current(n);
    current.offer({(1<<n)-1});
    int totals[16]={}, unmarked=0, marked=0, orbits=0;
    for(int r=1;r<=maxr;++r) {
        int K=n-r;
        Set next(n);
        for (const auto &rec:current.records) {
            const Bin &D=rec.D;
            int h=hull(D);
            if(h>=3) {
                Bin C=dual(D,n), S=columns(C,n);
                assert(hull(C)==h);
                ++totals[K]; ++unmarked;
                bool exists[32768]={};
                for(int x:S) {assert(x && !exists[x]); exists[x]=true;}
                bool collision[32768]={};
                for(int i=0;i<n;++i)
                    for(int j=0;j<i;++j) collision[S[i]^S[j]]=true;
                vector<Geometry> reps;
                for(int i=0;i<n;++i) {
                    if(collision[S[i]]) continue;
                    ++marked;
                    Geometry g(r<=n/2?D:C,n,i);
                    bool found=false;
                    for(const auto &p:reps) if(Iso{g,p}.test()) { found=true; break; }
                    if(found) continue;
                    reps.push_back(g); ++orbits;
                    printf("%d %d %d %d",n,K,h,i);
                    for(int x:C) printf(" %d",x);
                    printf("\n");
                }
            }
            if(r<maxr) extend(next,D,maxr);
        }
        fprintf(stderr,"N=%d r=%d extensions=%lld equivalent classes=%zu eligible=%d\n",
                n,r,current.tested,current.records.size(),totals[K]);
        current=std::move(next);
    }
    fprintf(stderr,"N=%d unmarked=%d eligible marks=%d marked orbits=%d\n",n,unmarked,marked,orbits);
    const int expected[16]={0,0,0,0,0,0,0,1,2,2,4,16,50,121,478,2113};
    assert(unmarked==expected[n]);
    if(n==14) assert(marked==4163);
    if(n==15) assert(marked==18788);
}
int main(int argc,char**argv) {
    int lo=argc>1?atoi(argv[1]):6;
    int hi=argc>2?atoi(argv[2]):15;
    assert(6<=lo && lo<=hi && hi<=15);
    for(int n=lo;n<=hi;++n) run(n);
}
