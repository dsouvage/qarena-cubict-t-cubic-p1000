// Exact four-face Walsh test for every surviving Clifford phase family.
// Inputs from screen.cpp.  No floating-point criterion is used.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <utility>
#ifdef NDEBUG
#error Compile without -DNDEBUG
#endif
using namespace std;
using U=unsigned __int128;
using Word=unsigned long long;
using Bin=vector<int>;
int wt(int x){return popcount(unsigned(x));}
int par(int x){return wt(x)&1;}
int par128(U x){return (popcount(Word(x)) + popcount(Word(x>>64)))&1;}
int indexQ(int i,int j){return j*(j+1)/2+i;}
U read128(){Word a,b;assert(scanf("%llx:%llx",&a,&b)==2);return (U(a)<<64)|b;}
constexpr int MAX=512;
constexpr int MAXR=36;

struct Space {
    Word basis[MAXR]={};
    Word reduce(Word v)const{
        for(int j=MAXR-1;j>=0;--j)if((v>>j)&1)v^=basis[j];
        return v;
    }
    Word push(Word v){
        v=reduce(v);
        if(v)basis[bit_width(v)-1]=v;
        return v;
    }
};
struct Plan {
    int k,m,L,p0,p1,mark;
    int phy[4][MAX]={};
    int coord[4][MAX]={};
    int bad[2048]={};
    int rank=0;
    Word offset=0, direction[MAXR]={};
    Bin complete;
    vector<pair<int,int>> triple;
    Bin constraints;
    int quality()const{
        // Rank is the exact logarithm of the number of inner polynomials.
        // Break ties by preferring more complete filters, then more triples.
        return 100000*rank - 300*int(complete.size())-int(triple.size());
    }
};

struct Problem {
    int serial,n,k,h,o,diag;
    int row[11], col[16], phy[2048],R[11];
    Bin hull, protected_set;
    U offset,dirs[66];
    int dim;
    bool read(){
        if(scanf("%d%d%d%d%d%d",&serial,&n,&k,&h,&o,&diag)!=6)return false;
        assert(4<=k && k<=11 && n<=16 && o<n);
        for(int i=0;i<k;++i)assert(scanf("%d",&row[i])==1);
        assert(scanf("%d",&dim)==1);
        assert(dim>=0 && dim<=66);
        offset=read128();
        for(int j=0;j<dim;++j)dirs[j]=read128();
        for(int i=0;i<n;++i) {
            col[i]=0;
            for(int j=0;j<k;++j)col[i]|=((row[j]>>i)&1)<<j;
        }
        phy[0]=0;
        for(int i=0;i<k;++i) {
            R[i]=0;
            for(int j=0;j<k;++j)R[i]|=par(row[i]&row[j])<<j;
            for(int x=0;x<(1<<i);++x)phy[x|(1<<i)]=phy[x]^row[i];
        }
        Bin base(k);
        for(int x=1;x<(1<<k);++x){
            bool yes=true;
            for(int j=0;j<k;++j)if(par(x&R[j])){yes=false;break;}
            if(!yes)continue;
            int u=x;
            while(u && base[countr_zero(unsigned(u))])u^=base[countr_zero(unsigned(u))];
            if(u){base[countr_zero(unsigned(u))]=u;hull.push_back(phy[x]);}
        }
        assert(int(hull.size())==h);
        bool bad[2048]={};bad[0]=true;
        for(int i=0;i<n;++i)if(i!=o){
            bad[col[i]]=true;
            for(int j=0;j<i;++j)if(j!=o)bad[col[i]^col[j]]=true;
        }
        for(int j=0;j<(1<<k);++j)if(bad[j])protected_set.push_back(j);
        assert(!bad[col[o]]);
        return true;
    }

    Plan chart(int a,int b)const {
        Plan p;
        p.k=k;p.m=k-2;p.L=1<<p.m;p.p0=a;p.p1=b;
        int x1=0,x2=0;
        for(int t=1;t<(1<<k);++t){
            int y=par(col[a]&t)+2*par(col[b]&t);
            if(y==1 && !x1)x1=t;
            if(y==2 && !x2)x2=t;
            if(x1 && x2)break;
        }
        assert(x1 && x2);
        Bin inner,base(k);
        for(int i=0;i<k;++i) {
            int x=1<<i;
            if(par(x&col[a]))x^=x1;
            if(par(x&col[b]))x^=x2;
            int y=x;
            while(y && base[countr_zero(unsigned(y))])y^=base[countr_zero(unsigned(y))];
            if(y){base[countr_zero(unsigned(y))]=y;inner.push_back(x);}
        }
        assert(int(inner.size())==p.m);
        for(int z=0;z<4;++z) {
            int *v=p.coord[z];
            v[0]=((z&1)?x1:0)^((z&2)?x2:0);
            for(int j=0;j<p.m;++j)
                for(int i=0;i<(1<<j);++i)v[i|(1<<j)]=v[i]^inner[j];
            for(int i=0;i<p.L;++i)p.phy[z][i]=phy[v[i]];
        }
        auto encode=[&](int word){
            int u=par(word&x1)|(par(word&x2)<<1);
            for(int i=0;i<p.m;++i)u|=par(inner[i]&word)<<(2+i);
            return u;
        };
        p.mark=encode(col[o]);
        for(int c:protected_set){
            int f=encode(c);
            p.bad[f>>2]|=1<<(f&3);
            p.constraints.push_back(f);
        }
        for(int c=0;c<p.L;++c){
            int f=p.bad[c];
            if(f==15)p.complete.push_back(c);
            if(wt(f)==3)p.triple.emplace_back(c,countr_zero(unsigned(15^f)));
        }
        assert(p.bad[0]==15);
        // Pull back quadratic signs by evaluating their polar forms
        // on all pairs of distinct inner basis vectors.
        U polars[MAXR]={};
        int nr=0;
        for(int j=0;j<p.m;++j)for(int i=0;i<j;++i){
            int a0=inner[i],b0=inner[j];
            for(int v=0;v<k;++v)for(int u=0;u<v;++u)
                if((((a0>>u)&(b0>>v))^((a0>>v)&(b0>>u)))&1)
                    polars[nr]|=U(1)<<indexQ(u,v);
            ++nr;
        }
        auto image=[&](U q) {
            Word z=0;
            for(int j=0;j<nr;++j)z|=Word(par128(q&polars[j]))<<j;
            return z;
        };
        // Translation by an element of the hull leaves the low diagonal
        // invariant. Its contribution to the inner quadratic part is the
        // corresponding triple-overlap vector.
        Space translations;
        for(int u:hull){
            Word t=0;
            int bit=0;
            for(int j=0;j<p.m;++j)for(int i=0;i<j;++i)
                t|=Word(par(phy[inner[i]]&phy[inner[j]]&u))<<(bit++);
            translations.push(t);
        }
        p.offset=translations.reduce(image(offset));
        Space projected;
        for(int j=0;j<dim;++j){
            Word dir=projected.push(translations.reduce(image(dirs[j])));
            if(dir)p.direction[p.rank++]=dir;
        }
        return p;
    }
    Plan best()const {
        Plan winner;int best_score=2000000000;
        for(int a=0;a<n;++a)if(a!=o)
            for(int b=0;b<a;++b)if(b!=o){
                Plan p=chart(a,b);
                int score=p.quality();
                if(score<best_score){winner=std::move(p);best_score=score;}
            }
        assert(best_score<2000000000);
        return winner;
    }
};


// Four signed face contributions are packed as r + 8192 i in an integer.
// Each real and imaginary part in any final sum is bounded by 4*512.
// Thus zero, equality, addition and subtraction are exact for these tests.
constexpr int IM=8192;
constexpr int CAP=2048;
Word mix(Word x){
    x^=x>>30; x*=0xbf58476d1ce4e5b9ULL; x^=x>>27;
    x*=0x94d049bb133111ebULL; return x^(x>>31);
}
struct MatchTable {
    int head[CAP], next[2*MAX];
    Word keys[2*MAX];
    int slot(Word x)const{return int((x^(x>>37))&(CAP-1));}
    void clear(){std::fill_n(head,CAP,-1);}
    void add(Word key,int index){
        int u=slot(key);
        keys[index]=key;next[index]=head[u];head[u]=index;
    }
    bool has(Word key)const{
        for(int i=head[slot(key)];i!=-1;i=next[i])if(keys[i]==key)return true;
        return false;
    }
    int lookup(Word key,int *result)const{
        int sz=0;
        for(int i=head[slot(key)];i!=-1;i=next[i])
            if(keys[i]==key)result[sz++]=i;
        return sz;
    }
};
struct Test {
    const Problem& problem;
    const Plan& p;
    int L;
    alignas(64) int masks[MAXR][MAX];
    alignas(64) int signs[MAX];
    alignas(64) int known[4][MAX];
    alignas(64) int W[4][MAX];
    vector<pair<int,Word>> common[4],edge[4],edge0[4];
    Word wanted[4][MAX];
    int initial[MAX], matches[4][2*MAX], counts[4], allowed[2*MAX];
    MatchTable tables[4];
    Word joins=0,final_tests=0,passes=0;
    explicit Test(const Problem& source,const Plan& plan):problem(source),p(plan),L(p.L){
        constexpr int unit[4]={1,IM,-1,-IM};
        for(int y=0;y<L;++y) {
            Word mon=0;int l=0;
            for(int j=0;j<p.m;++j)for(int i=0;i<j;++i)
                mon|=Word((y>>j)&(y>>i)&1)<<(l++);
            signs[y]=-int(popcount(mon&p.offset)&1);
            for(int r=0;r<p.rank;++r)masks[r][y]=-int(popcount(mon&p.direction[r])&1);
            for(int z=0;z<4;++z)
                known[z][y]=unit[(wt(p.phy[z][y])/2+wt(p.coord[z][y]&source.diag))&3];
        }
        for(auto [c,r]:p.triple)for(int z=0;z<4;++z){
            Word t=mix(1+c);
            common[z].emplace_back(c,par(r&z)?-t:t);
        }
        // Two protected outer Fourier coefficients force a pairwise
        // cancellation on the halves orthogonal to their difference.
        for(int c=0;c<L;++c)if(wt(p.bad[c])==2){
            int u=countr_zero(unsigned(p.bad[c])),v=bit_width(unsigned(p.bad[c]))-1;
            for(int z=1;z<4;++z)if(!par((u^v)&z)){
                Word t=mix(1+c);
                edge0[z].emplace_back(c,t);
                edge[z].emplace_back(c,par(u&z)?t:-t);
            }
        }
    }
    void transform(int z){
        int *w=W[z];
        for(int i=0;i<L;++i)w[i]=(known[z][i]^signs[i])-signs[i];
        for(int b=1;b<L;b*=2)for(int i=0;i<L;i+=2*b)
            for(int j=i;j<i+b;++j) {
                int a=w[j],c=w[j+b];
                w[j]=a+c; w[j+b]=a-c;
            }
    }
    bool zeros(int z,int shift)const{
        for(int t:p.complete)if(W[z][shift^t])return false;
        return true;
    }
    Word signature(const vector<pair<int,Word>>&features,int z,int shift)const{
        Word val=0;
        for(auto [c,t]:features)val+=t*Word(W[z][c^shift]);
        return val;
    }
    int term(int z,int index,int f)const{
        int t=W[z][(index&(L-1))^(f>>2)];
        return par(z&f)^(index>=L) ? -t:t;
    }
    int sum(const int id[4],int f)const{
        return term(0,id[0],f)+term(1,id[1],f)+term(2,id[2],f)+term(3,id[3],f);
    }
    bool accept(int id[4]){
        if(!sum(id,p.mark))return false;
        ++final_tests;
        for(int f:p.constraints)if(sum(id,f))return false;
        fprintf(stderr,"HIT serial %d shifts %d %d %d %d\n",problem.serial,id[0],id[1],id[2],id[3]);
        return true;
    }
    bool join(int s0){
        int id[4]={s0};
        bool vary=false;
        int forced=term(0,s0,p.mark);
        for(int z=1;z<4;++z){
            int *out=matches[z];
            counts[z]=tables[z].lookup(wanted[z][s0],out);
            assert(counts[z]>0);
            int v=term(z,out[0],p.mark);
            for(int j=1;j<counts[z] && !vary;++j)if(term(z,out[j],p.mark)!=v)vary=true;
            forced+=v;
        }
        if(!vary && !forced)return false;
        ++joins;
        int a=1,b=2,c=3;
        if(counts[a]>counts[c])swap(a,c);
        if(counts[b]>counts[c])swap(b,c);
        fill_n(allowed,2*L,0);
        for(int i=0;i<counts[c];++i)allowed[matches[c][i]]=1;
        for(int i=0;i<counts[a];++i){
            id[a]=matches[a][i];
            for(int j=0;j<counts[b];++j){
                id[b]=matches[b][j];
                int u=(id[a]^id[b]^s0)&(L-1);
                for(id[c]=u;id[c]<2*L;id[c]+=L)
                    if(allowed[id[c]] && accept(id))return true;
            }
        }
        return false;
    }
    bool block(){
        transform(0);
        int sz=0;
        for(int s=0;s<L;++s)if(zeros(0,s)){
            initial[sz++]=s;
            Word t=signature(common[0],0,s);
            for(int z=1;z<4;++z)wanted[z][s]=t+signature(edge0[z],0,s);
        }
        if(!sz)return false;
        for(int z=1;z<4;++z){
            transform(z);
            MatchTable& table=tables[z];
            table.clear();
            for(int s=0;s<L;++s)if(zeros(z,s)){
                Word t=signature(common[z],z,s)+signature(edge[z],z,s);
                table.add(t,s);
                table.add(-t,s+L);
            }
            int next=0;
            for(int j=0;j<sz;++j) {
                int s=initial[j];
                if(table.has(wanted[z][s]))initial[next++]=s;
            }
            sz=next;
            if(!sz)return false;
        }
        ++passes;
        for(int j=0;j<sz;++j)if(join(initial[j]))return true;
        return false;
    }
    bool run(){
        Word end=1ULL<<p.rank;
        for(Word block_id=0;block_id<end;++block_id){
            if(block_id) {
                int r=countr_zero(block_id);
                for(int y=0;y<L;++y)signs[y]^=masks[r][y];
            }
            if(block()){
                fprintf(stderr,"Solution in block %llu\n",block_id);return true;
            }
        }
        return false;
    }
};

int main(int argc,char**argv) {
    assert(argc==1 || (argc==2 && !strcmp(argv[1],"--plan")));
    bool plan_only=argc==2;
    int count=0, charts=0;
    Word total=0,passed=0,joins=0,finals=0;
    while(true){
        Problem p;
        if(!p.read())break;
        ++count;
        ++charts;
        Plan w=p.best();
        if(plan_only) {
            printf("%d %d %d %d %d %d %d",count,p.serial,p.k,w.p0,w.p1,w.coord[1][0],w.coord[2][0]);
            for(int j=0;j<w.m;++j)printf(" %d",w.coord[0][1<<j]);
            printf(" %llu",w.offset);
            for(int j=0;j<w.rank;++j)printf(" %llu",w.direction[j]);
            printf("\n");
            continue;
        }
        Test t(p,w);
        Word blocks=1ULL<<w.rank;
        if(t.run())return 2;
        total+=blocks;
        passed+=t.passes;joins+=t.joins;finals+=t.final_tests;
        printf("%d %d %d %d %d %d %d %d %zu %zu %llu %llu %llu %llu\n",count,p.serial,p.n,p.k,p.h,w.p0,w.p1,w.rank,w.complete.size(),w.triple.size(),blocks,t.passes,t.joins,t.final_tests);
        fflush(stdout);
    }
    if(plan_only)return 0;
    fprintf(stderr,"Charts=%d blocks=%llu common=%llu joins=%llu final tests=%llu witnesses=0\n",charts,total,passed,joins,finals);
}