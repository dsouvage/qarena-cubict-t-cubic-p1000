"""QArena t-cubic-p1000. Direct state-vector verification of all 32,768 fault masks.

This is a check of attainment and the marked-state conventions. The independently
implemented lower bound is in exclusion.md and census/.
"""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run Python without optimization.")


def span(rows):
    values = {0}
    for r in rows:
        prior = len(values)
        values |= {v ^ r for v in values}
        assert len(values) == 2 * prior
    return values


def vector(line, target):
    assert line[0] == "+" and len(line) == 16 and set(line[1:]) <= {target, "I"}
    return sum((c == target) << i for i, c in enumerate(line[1:]))


def phase_sum(words, errors):
    # Return a+b*w+c*w^2+d*w^3 at w=exp(i*pi/4), reducing w^4=-1.
    result = [0]*4
    for x, phase in words:
        sign = (errors & x).bit_count() + phase//4
        result[phase % 4] += (-1)**sign
    return tuple(result)


def verify():
    raw = Path(__file__).with_name("t-cubic-p1000.json").read_bytes()
    assert sha256(raw).hexdigest() == "78999301de36e35c2019f1b4d94e41da771a35a7abcd7976a5eb993713b35afc"
    doc = json.loads(raw)
    assert set(doc) == {"n", "stabilizers", "logical_x", "logical_z"}
    n = doc["n"]
    assert n == 15 and len(doc["stabilizers"]) == 14
    X = [vector(s, "X") for s in doc["stabilizers"][:4]]
    Z = [vector(s, "Z") for s in doc["stabilizers"][4:]]
    assert doc["logical_x"] == "+" + "X"*n and doc["logical_z"] == "-" + "Z"*n
    assert all(row.bit_count() % 2 == 0 for row in X+Z)
    assert all((x & z).bit_count() % 2 == 0 for x in X for z in Z)
    assert [sum(((row >> i) & 1) << j for j, row in enumerate(X)) for i in range(n)] == list(range(1,16))
    H = span(X)
    assert len(H) == 16 and len(span(Z)) == 1024
    ones = (1 << n)-1
    # The sign of logical Z makes odd computational words logical zero.
    zero = {x ^ ones for x in H}
    one = H
    assert one.isdisjoint(zero)
    assert {x for x in range(1 << n) if all((x & z).bit_count()%2 == 0 for z in Z)} == one | zero
    assert {x.bit_count() for x in zero} == {7,15}
    assert {x.bit_count() for x in one} == {0,8}
    amplitudes = [[(x, x.bit_count()) for x in block] for block in (zero, one)]
    # Apply P=diag(1,i) on the references and Z on the output of the
    # vectorized decoder. Then use W=(X+Y)/sqrt(2) on the marked output.
    # This toggles the mark and contributes w^(1-2*logical).
    marked = []
    mark = 1 << n
    for logical, block in enumerate((zero, one)):
        for x in block:
            word = x | ((1-logical) << n)
            phase = 2*x.bit_count() + 4*logical + (1-2*logical)
            assert word.bit_count() in (0,8,16)
            assert phase % 8 == (3 + 4*(word >> n)) % 8
            marked.append((word, (phase - 3 - word.bit_count()) % 8))
    assert span([*X, (1 << 16)-1]) == {x for x, phase in marked}
    accepted = [0]*16
    bad = [0]*16
    for e in range(1 << n):
        wt = e.bit_count()
        a, b = [phase_sum(block, e) for block in amplitudes]
        syndrome = 0
        for bit in range(15):
            if e >> bit & 1:
                syndrome ^= bit+1
        retained = syndrome == 0
        harmful = retained and wt % 2 == 1
        # The decoded amplitudes share the divisor 4*sqrt(2^15).
        assert a == (0,0,0, -16*(-1)**wt if retained else 0)
        assert b == (16 if retained else 0, 0, 0, 0)
        assert phase_sum(marked, e) == (32 if harmful else 0, 0, 0, 0)
        assert phase_sum(marked, e | mark) == (32 if retained and not harmful else 0, 0, 0, 0)
        accepted[wt] += retained
        bad[wt] += harmful
    assert sum(accepted) == 2048
    assert bad[:4] == [0,0,0,35]
    assert accepted[0:3] == [1,0,0]
    # Verify the entire polynomials in z=1-2p via binomial expansion.
    # Coefficient of p^w (1-p)^(15-w) in z^r.
    def coeff(r, w):
        return sum((-1)**j * comb(r,j) * comb(15-r,w-j) for j in range(w+1))
    for w in range(16):
        assert 16*accepted[w] == coeff(0,w) + 15*coeff(8,w)
        assert 32*bad[w] == coeff(0,w) + 15*coeff(8,w) - coeff(15,w) - 15*coeff(7,w)
    clean = Q(16**2*2, 4**2 * 2**15)
    assert clean == Q(1,1024)
    A = clean * Q(sum(c*999**(15-w) for w,c in enumerate(accepted)), 1000**15)
    B = clean * Q(sum(c*999**(15-w) for w,c in enumerate(bad)), 1000**15)
    assert A == Q(0x29b8867807234374063, 0xa968163f0a57b40000000)
    assert B/A == Q(0x68115d614c5502ff4d0c567cc0605, 0xb0b1c8b32d9a28590ecc9b05bf705dd8000)
    print("32,768 masks, both logical amplitudes and both marked tests checked.")
    print("Accepted pattern counts by weight", accepted)
    print("Harmful pattern counts by weight", bad)
    print("Clean acceptance", clean, "leading conditional error coefficient", bad[3])
    print("At p=1/1000, exact acceptance", A, "conditional error", B/A)
    print("Attained score", n)


if __name__ == "__main__":
    verify()
