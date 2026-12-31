"""Check the completeness of each inner quadratic projection.

The audit evaluates the actual binary signs and differences on basis
vectors. It does not use the C++ polar-vector implementation.
"""
from itertools import combinations
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Use unoptimized Python.")


def space(values):
    pivots = {}
    for value in values:
        while value and value.bit_length() in pivots:
            value ^= pivots[value.bit_length()]
        if value:
            pivots[value.bit_length()] = value
    return pivots


def contains(pivots, v):
    while v and v.bit_length() in pivots:
        v ^= pivots[v.bit_length()]
    return not v


def combine(rows, x):
    word = 0
    for i,r in enumerate(rows):
        if x >> i & 1:
            word ^= r
    return word


def unhex(v):
    hi,lo = v.split(":")
    return (int(hi,16)<<64) | int(lo,16)


def check_family(s, p, audit):
    s = s.split()
    serial,n,k,h,o,b = map(int,s[:6])
    rows = list(map(int,s[6:6+k]))
    dim = int(s[6+k])
    offset,*directions = [unhex(v) for v in s[7+k:]]
    assert len(space(directions)) == dim == len(directions)
    nums = list(map(int,p.split()))
    number,part,K,a,c,z1,z2 = nums[:7]
    inner = nums[7:7+k-2]
    origin,*moves = nums[7+k-2:]
    assert len(space([z1,z2,*inner])) == k and (part,K) == (serial,k)
    assert len({o,a,c}) == 3
    bit = lambda x,j:(combine(rows,x)>>j)&1
    assert (bit(z1,a),bit(z1,c),bit(z2,a),bit(z2,c)) == (1,0,0,1)
    assert all(bit(x,a)==bit(x,c)==0 for x in inner)
    # Recheck that the projected directions cover every actual inner
    # quadratic up to translations by physical hull words.
    H = []
    for t in range(1<<k):
        v = combine(rows,t)
        if all((v&r).bit_count()%2==0 for r in rows):
            H.append(v)
    assert len(H) == 1<<h
    pairs = [(inner[i],inner[j]) for j in range(len(inner)) for i in range(j)]
    def polar(fn):
        return sum((fn(x)^fn(y)^fn(x^y)^fn(0)) << j for j,(x,y) in enumerate(pairs))
    def monomials(x):
        return sum(((x>>i)&(x>>j)&1) << (j*(j+1)//2+i)
                    for j in range(k) for i in range(j+1))
    samples = {v for x,y in pairs for v in (0,x,y,x^y)}
    masks = {x:monomials(x) for x in samples}
    def image(q):
        return polar(lambda x:(q&masks[x]).bit_count()&1)
    def shifted(v):
        return polar(lambda x:((combine(rows,x)&v).bit_count()//2)&1)
    translations = [shifted(v) for v in H]
    checked = space([*moves,*translations])
    given = space([*(image(q) for q in directions), *translations])
    assert len(checked) == len(given) == len(moves) + len(space(translations))
    assert all(contains(checked,v) for v in given.values())
    assert contains(checked,image(offset)^origin)
    # Project the full physical protected set two ways.
    labels = [sum(((r>>i)&1)<<j for j,r in enumerate(rows)) for i in range(n)]
    inputs = [v for j,v in enumerate(labels) if j!=o]
    protected = {0,*inputs,*(x^y for x,y in combinations(inputs,2))}
    assert labels[o] not in protected
    fibers = {}
    for label in protected:
        lo = sum(((label&v).bit_count()&1)<<j for j,v in enumerate(inner))
        hi = ((label&z1).bit_count()&1) | (((label&z2).bit_count()&1)<<1)
        fibers.setdefault(lo,set()).add(hi)
    complete = sum(len(v)==4 for v in fibers.values())
    triple = sum(len(v)==3 for v in fibers.values())
    assert fibers[0] == {0,1,2,3}
    vals = list(map(int,audit.split()))
    assert vals[:11] == [number,serial,n,k,h,a,c,len(moves),complete,triple,1<<len(moves)]
    assert len(vals)==14
    return vals[10]


def main():
    groups = [Path(path).read_text(encoding="ascii").splitlines() for path in sys.argv[1:]]
    assert len(groups)==3 and all(len(rows)==306 for rows in groups)
    total = sum(check_family(*lines) for lines in zip(*groups))
    assert total == 47750070
    print("Verified all 306 affine images, hull translations, basis changes, protected fibers and", total, "blocks.")


if __name__ == "__main__":
    main()
