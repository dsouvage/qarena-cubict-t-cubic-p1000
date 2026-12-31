"""Positive controls for the exact phase search, including redundant
coordinate parametrizations of the known 15-input Reed-Muller witness.
"""
from pathlib import Path
from random import Random
from subprocess import run,PIPE
import sys

if not __debug__:
    raise RuntimeError("Use Python without optimization.")


def require_hit(binary, raw):
    answer=run([str(binary)],input=raw,stdout=PIPE,stderr=PIPE)
    assert answer.returncode==2 and b"Solution in block" in answer.stderr, answer.stderr


def synthetic(k, seed):
    # A tilted basis in K coordinates. Five independent combinations
    # select an affine truth table, the others are free hidden variables.
    rng=Random(seed)
    xform=[1<<i for i in range(k)]
    for _ in range(12*k):
        i,j=rng.sample(range(k),2)
        xform[i]^=xform[j]
    sites=list(range(16))
    rng.shuffle(sites)
    o=sites.index(0)
    def par(x):
        return x.bit_count()&1
    def point(x):
        y=sum(par(x&row)<<i for i,row in enumerate(xform))
        return sum((par(v&(y>>1))^(y&1))<<j for j,v in enumerate(sites))
    def exponent(x):
        # The hidden Gaussian factor is a product of sums equal to 2
        # for each paired bit pair and (1+i) for an unpaired bit.
        t=[par(x&m) for m in xform[5:]]
        value=2*par(x&xform[0])
        value+=sum(t[::2])
        value+=2*sum(a*b for a,b in zip(t[::2],t[1::2]))
        return value%4
    rows=[point(1<<i) for i in range(k)]
    b=sum((exponent(1<<i)&1)<<i for i in range(k))
    def sign(x):
        u=(exponent(x)-(b&x).bit_count())%4
        assert u%2==0
        return u//2
    q=0
    for j in range(k):
        for i in range(j+1):
            term=sign(1<<i) if i==j else sign((1<<i)^(1<<j))^sign(1<<i)^sign(1<<j)
            q|=term<<(j*(j+1)//2+i)
    # Check all physical sums in exact Gaussian arithmetic.
    totals={word:[0,0] for word in {point(x) for x in range(1<<k)}}
    assert len(totals)==32
    for x in range(1<<k):
        word=point(x)
        assert word.bit_count() in (0,8,16)
        mon=sum(((x>>i)&(x>>j)&1)<<(j*(j+1)//2+i) for j in range(k) for i in range(j+1))
        phase=((x&b).bit_count()+2*par(mon&q))%4
        assert phase==exponent(x)
        totals[word][phase&1]+=1 if phase<2 else -1
    assert totals[0]!=[0,0]
    for word,pair in totals.items():
        assert pair==[(-1)**((word>>o)&1)*c for c in totals[0]]
    line=[seed,16,k,k,o,b,*rows,0,f"{q>>64:x}:{q&((1<<64)-1):x}"]
    return (" ".join(map(str,line))+"\n").encode("ascii")


def main():
    screen,alt,search=[Path(v).resolve() for v in sys.argv[1:]]
    # Independent, full-rank genuine marked examples, one per physical mark.
    for o in range(16):
        line=f"16 5 5 {o} 65535 43690 52428 61680 65280\n".encode("ascii")
        tables=[run([str(binary)],input=line,stdout=PIPE,stderr=PIPE,check=True).stdout
                for binary in [screen,alt]]
        assert tables[0]==tables[1]
        require_hit(search,tables[0])
    print("All 16 genuine marked positive controls survived both screens and the phase search.")
    for k in range(5,12):
        for i in range(4):
            require_hit(search,synthetic(k,100*k+i))
    print("All 28 redundant-coordinate phase controls succeeded at K=5 through K=11.")


if __name__=="__main__":
    main()
