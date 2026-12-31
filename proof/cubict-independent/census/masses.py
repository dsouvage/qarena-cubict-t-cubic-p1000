"""Count labelled marked supports without enumerating binary code generators.

Usage: python -I -B masses.py orbits.txt
"""
from collections import Counter
from functools import lru_cache
from math import factorial as fac
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Use unoptimized Python.")


def exact_div(a, b):
    q, r = divmod(a, b)
    assert not r
    return q


@lru_cache(None)
def ambient(D, r):
    """Counts by subspace dimension, hull dimension and intersection
    with the radical in an alternating binary space of dimension D,
    radical dimension r. Grow by a line in the quotient.
    """
    assert 0 <= r <= D and (D-r) % 2 == 0
    layer = {(0, 0): 1}
    result = {}
    for k in range(D+1):
        for (h, j), count in layer.items():
            result[k, h, j] = count
        if k == D:
            break
        extensions = Counter()
        for (h, j), count in layer.items():
            all_cosets = 1 << (D-k)
            orthogonal = 1 << (D-k-h+j)
            meets_radical = 1 << (r-j)
            assert 1 <= meets_radical <= orthogonal <= all_cosets
            extensions[h+1,j+1] += count*(meets_radical-1)
            extensions[h+1,j] += count*(orthogonal-meets_radical)
            extensions[h-1,j] += count*(all_cosets-orthogonal)
        layer = {key: exact_div(count, (1 << (k+1))-1) for key,count in extensions.items() if count}
    assert layer == {(r, r): 1}
    return result


def partitions(n, limit=1):
    if n == 0:
        yield ()
    for k in range(limit, n+1):
        for tail in partitions(n-k,k):
            yield (k, *tail)


def labelled_children(n):
    """Möbius inversion over partitions of n sites plus a dummy zero.
    Count all simple even codes and the subset containing the all-ones word.
    """
    total, with_ones = Counter(), Counter()
    for zero_block in range(n+1):
        for parts in partitions(n-zero_block):
            denom = 1
            for size, count in Counter(parts).items():
                denom *= size**count * fac(count)
            multiplier = (-1)**(n-len(parts))*exact_div(fac(n),denom)
            odd = sum(s%2 for s in parts)
            even = len(parts)-odd
            D = len(parts)-int(odd>0)
            r = even + int(odd>0 and odd%2==0)
            for (k,h,j), count in ambient(D,r).items():
                total[k,h] += multiplier*count
                if not zero_block and n%2==0:
                    assert r > 0
                    with_ones[k,h] += multiplier*exact_div(count*((1 << j)-1), (1 << r)-1)
    assert all(0 <= with_ones[p] <= count for p,count in total.items())
    return total,with_ones


def labelled_parents(n):
    # First n sites are inputs. Add a last (marked) coordinate.
    children, all_ones = labelled_children(n)
    parents = Counter()
    for (l,h), count in children.items():
        if not count:
            continue
        all_extensions = count * (1 << (n-1-l))
        off = count-all_ones[l,h]
        orthogonal = off * (1 << (n-1-l-h)) if off else 0
        assert orthogonal <= all_extensions
        if h+1 >= 3:
            parents[n,l+1,h+1] += orthogonal
        if h-1 >= 3:
            parents[n,l+1,h-1] += all_extensions-orthogonal
    return +parents


def main():
    calculated = Counter()
    for n in range(5,15):
        calculated.update(labelled_parents(n))
    observed = Counter()
    serial = 0
    for row in Path(sys.argv[1]).read_text(encoding="ascii").splitlines():
        i,n,k,h,aut,count = map(int,row.split())
        serial += 1
        assert i == serial and count > 0 and aut > 0 and count*aut == fac(n)
        observed[n,k,h] += count
    if observed != calculated:
        print("Excess", observed-calculated)
        print("Missing", calculated-observed)
        raise AssertionError("Orbit sum differs from labelled mass")
    for (n,k,h), count in sorted(observed.items()):
        print(n,k,h,count)
    print("Verified", serial, "orbits and", sum(observed.values()),
          "labelled codes in", len(observed), "nonempty sectors.")


if __name__ == "__main__":
    main()
