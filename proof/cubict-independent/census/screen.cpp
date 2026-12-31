// Necessary Gaussian congruences for all signed quadratic phases.
// Input: the marked support representatives produced by supports.cpp.
// Output: each surviving low diagonal and an affine family of signs.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
#ifdef NDEBUG
#error Compile without -DNDEBUG
#endif
using namespace std;
using U=unsigned __int128;
using Word=unsigned long long;
using Bin=vector<int>;
int wt(int x){return popcount(unsigned(x));}
int par(int x){return wt(x)&1;}
int first(U x){return Word(x)?countr_zero(Word(x)):64+countr_zero(Word(x>>64));}
int indexQ(int i,int j){return j*(j+1)/2+i;}
void print128(U x){printf(" %llx:%llx",Word(x>>64),Word(x));}

struct Gaussian {
    int r,i;
    Gaussian operator+(Gaussian b)const{return {r+b.r,i+b.i};}
    Gaussian operator-(Gaussian b)const{return {r-b.r,i-b.i};}
};
// Return the residue after dividing by (1+i)^v or -1 if not divisible.
int residue(Gaussian a,int v) {
    const int j=v/2;
    if((a.r|a.i)&((1<<j)-1)) return -1;
    int bit=((a.r^a.i)>>j)&1;
    if(!(v&1)) return bit;
    if(bit) return -1;
    return (a.r>>j)&1;
}
struct System {
    int variables,rank=0;
    U rows[66]={};
    explicit System(int v):variables(v){}
    bool add(U r,int rhs) {
        U lim=U(1)<<variables;
        r|=U(rhs)<<variables;
        while(r&(lim-1)) {
            int p=first(r);
            if(rows[p])r^=rows[p];
            else {rows[p]=r; ++rank; return true;}
        }
        return r==0;
    }
    void emit() {
        for(int i=variables-1;i>=0;--i) if(rows[i])
            for(int j=0;j<i;++j) if(rows[j]>>i&1)rows[j]^=rows[i];
        int dim=variables-rank;
        printf(" %d",dim);
        for(int i=variables;i>=0;--i) if(i==variables || !rows[i]) {
            U v=i==variables?0:U(1)<<i;
            for(int j=0;j<variables;++j) if(rows[j]>>i&1)v|=U(1)<<j;
            print128(v);
        }
        printf("\n");
    }
};
struct Flat {
    int p;
    array<int,16> sites{};
    Gaussian sum(const Gaussian *W,int v=0)const{
        Gaussian a{0,0};
        for(int j=0;j<(1<<p);++j)a=a+W[sites[j]^v];
        return a;
    }
};

// Optional independent arithmetic route, selected with -DDIRECT_FACES.
// Compute the signed sums by direct intersections of the physical faces.
// Both builds must return byte-identical affine families.
#ifdef DIRECT_FACES
using Mask=array<Word,32>;
Mask character[2048];
int directResidue(int a,int b,int exponent){
    for(int j=0;j<exponent;++j){
        if((a+b)%2)return -1;
        int c=(a+b)/2;
        b=(b-a)/2;
        a=c;
    }
    return (a+b)&1;
}
struct Direct {
    Mask phases[4]={};
    int k,N,blocks;
    Direct(int dim,const int *words,int diag):k(dim),N(1<<k),blocks((N+63)/64){
        for(int x=0;x<N;++x){
            int v=(wt(words[x])/2+wt(diag&x))%4;
            phases[v][x/64]|=Word(1)<<(x%64);
        }
    }
    bool equations(const vector<Flat> &test,System &s)const{
        for(const Flat &f:test){
            const int v=1+(k-f.p+1)/2;
            Mask restricted[4];
            int counts[4]={};
            for(int t=0;t<blocks;++t){
                Word flip=character[f.sites[0]][t],use=~Word(0);
                for(int j=0;j<f.p;++j)use&=~character[f.sites[0]^f.sites[1<<j]][t];
                for(int mode=0;mode<4;++mode){
                    Word z=use&((phases[mode][t]&~flip)|(phases[mode^2][t]&flip));
                    restricted[mode][t]=z;
                    counts[mode]+=popcount(z);
                }
            }
            int rhs=directResidue(counts[0]-counts[2],counts[1]-counts[3],v);
            if(rhs<0)return false;
            U relation=0;
            int index=0;
            for(int j=0;j<k;++j)for(int i=0;i<=j;++i){
                int result[4]={};
                for(int t=0;t<blocks;++t) {
                    Word mono=character[1<<i][t]&character[1<<j][t];
                    for(int mode=0;mode<4;++mode)result[mode]+=popcount(mono&restricted[mode][t]);
                }
                int value=directResidue(-2*(result[0]-result[2]),-2*(result[1]-result[3]),v);
                assert(value>=0);
                relation|=U(value)<<(index++);
            }
            if(!s.add(relation,rhs))return false;
        }
        return true;
    }
};
#endif

struct Problem {
    int n,k,h,o,N;
    int rows[16],col[16],physical[2048],gram[11];
    bool bad[2048]={};
    Bin B;
    vector<Flat> basic,extra;
    bool read(){
        if(scanf("%d%d%d%d",&n,&k,&h,&o)!=4) return false;
        assert(4<=k && k<=11 && n<=16 && n>k && h>=3 && o<n);
        N=1<<k;
        for(int i=0;i<k;++i)assert(scanf("%d",&rows[i])==1);
        for(int i=0;i<n;++i){
            col[i]=0;
            for(int j=0;j<k;++j)col[i]|=((rows[j]>>i)&1)<<j;
        }
        physical[0]=0;
        for(int i=0;i<k;++i){
            gram[i]=0;
            assert(!par(rows[i]));
            for(int j=0;j<k;++j)gram[i]|=par(rows[i]&rows[j])<<j;
            for(int x=0;x<(1<<i);++x)physical[x|(1<<i)]=physical[x]^rows[i];
        }
        bad[0]=true;
        basic.push_back({0,{0}});
        for(int i=0;i<n;++i)if(i!=o){
            int a=col[i];
            bad[a]=true;
            basic.push_back({1,{0,a}});
            for(int j=0;j<i;++j)if(j!=o){
                int b=col[j];
                bad[a^b]=true;
                basic.push_back({2,{0,a,b,a^b}});
            }
        }
        for(int x=0;x<N;++x) if(bad[x]) B.push_back(x);
        assert(!bad[col[o]]);
        return true;
    }
    Bin diagonals()const{
        // One element per coset modulo the Gram image. Translation of the
        // support variables changes the low diagonal by exactly that image.
        bool in[2048]={};
        Bin span{0};
        in[0]=true;
        for(int i=0;i<k;++i)if(!in[gram[i]]){
            int m=int(span.size());
            for(int j=0;j<m;++j){
                int x=span[j]^gram[i]; span.push_back(x); in[x]=true;
            }
        }
        assert(int(span.size())==(1<<(k-h)));
        Bin reps{0};
        for(int x=1;x<N;++x)if(!in[x]){
            reps.push_back(x);
            for(int v:span)in[x^v]=true;
        }
        assert(int(reps.size())==(1<<h));return reps;
    }
    void extraFlats(){
        // Additional affine subsets of the protected characters. Choosing
        // only some flats weakens this filter and cannot reject a witness.
        if(!extra.empty())return;
        for(unsigned i=0;i<B.size();++i) {
            int a=B[i];
            for(unsigned j=i+1;j<B.size();++j) {
                int b=B[j];
                extra.push_back({1,{a,b}});
                for(unsigned l=j+1;l<B.size();++l) {
                    int c=B[l],d=a^b^c;
                    if(d<c || !bad[d])continue;
                    extra.push_back({2,{a,b,c,d}});
                    for(int e:B)if(e>d){
                        int f=e^a^b,g=e^a^c,t=e^a^d;
                        if(!bad[f]||!bad[g]||!bad[t])continue;
                        extra.push_back({3,{a,b,c,d,e,f,g,t}});
                    }
                }
            }
        }
    }
    void walsh(int diag, Gaussian *W) const {
        constexpr Gaussian phase[]={{1,0},{0,1},{-1,0},{0,-1}};
        for(int x=0;x<N;++x) W[x]=phase[(wt(physical[x])/2+wt(diag&x))&3];
        for(int b=1;b<N;b*=2) for(int i=0;i<N;i+=2*b)
            for(int j=i;j<i+b;++j){
                auto a=W[j],c=W[j+b]; W[j]=a+c;W[j+b]=a-c;
            }
    }
    bool equations(const vector<Flat>& test,const Gaussian *W,System& system) const {
        // A flat character sum is 2^p times the physical face sum. On
        // an m=K-p dimensional even-weight face its leading valuation
        // is at least s=ceil(m/2) in the Gaussian prime 1+i. A sign
        // monomial gains at least one additional power, two gain two.
        for(const Flat &F:test){
            int v=(k-F.p+1)/2+1+2*F.p;
            if(residue(F.sum(W),v)<0)return false;
        }
        for(const Flat &F:test) {
            int v=(k-F.p+1)/2+1+2*F.p;
            Gaussian D=F.sum(W),L[11];
            U eq=0;
            for(int j=0;j<k;++j) {
                L[j]=F.sum(W,1<<j);
                int r=residue(D-L[j],v);
                assert(r>=0);
                eq|=U(r)<<indexQ(j,j);
                for(int i=0;i<j;++i) {
                    auto Q=D-L[i]-L[j]+F.sum(W,(1<<i)|(1<<j));
                    int q=residue(Q,v+2);
                    assert(q>=0);
                    eq|=U(q)<<indexQ(i,j);
                }
            }
            if(!system.add(eq,residue(D,v)))return false;
        }
        return true;
    }
};
int main(int argc,char**) {
    assert(argc==1);
    int minK=4, maxK=11;
#ifdef DIRECT_FACES
    for(int x=0;x<2048;++x)for(int v=0;v<2048;++v)
        if(par(x&v))character[v][x/64]|=Word(1)<<(x%64);
#endif
    int originals[12]={},systems[12]={},simple[12]={},survived[12]={};
    map<pair<int,int>,int> dims;
    int serial=0;
    while(true){
        Problem p;
        if(!p.read())break;
        ++serial;
        int k=p.k;
        if(k<minK || k>maxK)continue;
        ++originals[k];
        auto reps=p.diagonals();
        for(int diag:reps){
            ++systems[k];
            System s(k*(k+1)/2);
#ifdef DIRECT_FACES
            Direct direct(k,p.physical,diag);
            if(!direct.equations(p.basic,s))continue;
            ++simple[k];
            if(k>=8){
                p.extraFlats();
                if(!direct.equations(p.extra,s))continue;
            }
#else
            Gaussian W[2048];p.walsh(diag,W);
            if(!p.equations(p.basic,W,s))continue;
            ++simple[k];
            if(k>=8){
                p.extraFlats();
                if(!p.equations(p.extra,W,s))continue;
            }
#endif
            ++survived[k];
            ++dims[{k,s.variables-s.rank}];
            printf("%d %d %d %d %d %d",serial,p.n,k,p.h,p.o,diag);
            for(int i=0;i<k;++i)printf(" %d",p.rows[i]);
            s.emit();
        }
        if(serial%500==0)fprintf(stderr,"processed %d, survivors at K=%d: %d\n",serial,k,survived[k]);
    }
    for(int k=minK;k<=maxK;++k)
        fprintf(stderr,"K=%d marks=%d diagonal=%d basic=%d survivors=%d\n",k,originals[k],systems[k],simple[k],survived[k]);
    for(auto [kd,n]:dims)fprintf(stderr,"K=%d free=%d count=%d\n",kd.first,kd.second,n);
}
