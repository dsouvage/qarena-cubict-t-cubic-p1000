# Fifteen inputs are optimal for QArena’s cubic T-state factory

**Application to the ranked instance `cubict / t-cubic-p1000` by @dsouvage, 30 December 2026**

The minimum score is **15 inputs**. The existing [Bravyi–Kitaev construction, QArena #4](https://qarena.ai/b/cubict/s/4), attains it. The lower bound follows from the [independent marked-state enumeration](exclusion.md) included here. It reproduces the noisy-input lower-bound result of **Jianshuo Gao, Xiao Yuan and Yuan Yao**, [Tight Bounds for Magic T-State Preparation, Theorem 3, arXiv:2612.10263v1, p. 4](https://arxiv.org/pdf/2612.10263v1#page=4), for the full range of the QArena verifier. The main mathematical reductions come from [Supplemental Section XIV](https://arxiv.org/pdf/2612.10263v1#page=37). This package claims no priority for either endpoint.

## 1. The exclusion needed for QArena

Let |T⟩ = (|0⟩ + ω|1⟩)/√2, where ω = exp(iπ/4). The [exclusion proof](exclusion.md) shows that if a pure stabilizer state on n inputs and one marked site has zero overlap with every Z-fault pattern of weight at most two on the inputs of |T⟩^⊗(n+1), and nonzero overlap with the pattern consisting of the marked site alone, then n ≥ 15. The proof derives the support and phase constraints, certifies coverage by an independent labelled count and tests all 47,750,070 remaining quadratic blocks. The [offline replay](README.md) requires no outside data.

## 2. Exact correspondence with the verifier

Fix any submitted JSON accepted by the [QArena verifier](https://qarena.ai/b/cubict/verifier). All signs are included in the following operators. Let Π be the projector onto the selected common eigenspace of the n−1 stabilizers. Commutation and independence give rank two. The submitted logical pair commutes with Π and anticommutes on its range. Choose the encoded |0⟩ as the +1 eigenstate of logical Z on that range and define the encoded |1⟩ by logical X. These are an orthonormal basis since logical X reverses the logical Z sign. The logical Y operator is i times logical X times logical Z as in the verifier.

This decoding is a stabilizer operation. One can extend the independent commuting stabilizers and anticommuting logical pair to a symplectic Pauli basis using binary elimination. Conjugating that basis to the standard Pauli basis gives a Clifford, with individual sign choices fixed by Paulis. Equivalently measure the submitted stabilizers, select the indicated syndrome, and use the Clifford decoder for that signed code. Let K denote the accepting map to the decoded qubit. Then K†K = Π, and pulling each decoded Pauli back by K gives Π times the corresponding logical Pauli.

For input density matrix ρ(p) put σ = Kρ(p)K†. The projector onto T equals (I + (X+Y)/√2)/2. Hence

    tr σ = A(p),
    tr[(I − |T⟩⟨T|)σ] = (A(p) − U(p))/2 = B(p).

The input noise is independent unreported Z faults at probability p. The submitted matrix and signs define a fixed protocol for every sufficiently small p. Their possible selection with the diagnostic value p = 1/1000 in mind does not introduce any runtime dependence on p.

The verifier checks A(0) > 0 and the first three coefficients of B are zero, including the constant term. These are polynomials from fixed finite sums, so A is positive in a neighborhood of zero and B/A = O(p³). In particular, if bⱼ sums the nonnegative accepted bad probabilities of individual weight-j patterns, the first coefficients of B are

    b₀,    b₁ − n b₀,    b₂ − (n−1)b₁ + binom(n,2)b₀.

Their vanishing forces b₀ = b₁ = b₂ = 0 and each individual bad probability at these weights vanishes. This implication also allows rejection of a faulty input with probability one. The ranked instance minimizes n alone. Clean acceptance and the output error at the diagnostic p never break a tie.

## 3. Direct link to the marked-state census

To apply the exclusion, fix the signs and complex conjugation in a marked-state representation of this decoder. With P = diag(1,i), form the normalized (n+1)-qubit vector

    |S⟩ = (P^⊗n ⊗ Z) ∑ᵤ |u⟩ ⊗ K|u⟩ / √2.

This is a stabilizer state. Applying the accepting Clifford map to one side of n Bell pairs prepares a vector proportional to the sum, and tr(K†K) = 2 gives its normalization. The last site o is the mark. Write |Tₑ⟩ = Zᵉ|T⟩^⊗n. Since ⟨T|P = (1,ω)/√2, the transpose convention is fixed even for complex encodings. The two overlaps are

    ⟨Tₑ,T|S⟩  = ⟨T|Z K|Tₑ⟩ / √2,
    ⟨Tₑ,ZT|S⟩ = ⟨T|  K|Tₑ⟩ / √2.

The first vanishes for every input mask of weight below three because its squared modulus is half the bad probability. The second is nonzero at e = 0 because clean acceptance is positive and the clean bad component vanishes. Taking their complex conjugates gives exactly the tests of [Lemma N1, p. 38](https://arxiv.org/pdf/2612.10263v1#page=38). Here N = n+1 includes the mark. The [exhaustive exclusion](exclusion.md) rules out every such state on at most 15 sites, so n ≥ 15. No restriction on CSS structure, transversality, signs, real amplitudes, symmetry or acceptance size was imposed.

## 4. Attainment from the bundled QArena example

For the [15-input construction](https://arxiv.org/abs/quant-ph/0403025), let H be the span of the four X-check masks. Their columns are the distinct nonzero four-bit labels 1 through 15. Each nonzero word of H has weight eight. The ten independent Z checks restrict computational strings to H and its complement 1+H, where 1 denotes the all-ones word. All four X checks act by translations within each set. The +1 code states are the uniform vectors of these two sets. Because logical Z is −Z^⊗15, the odd set 1+H is logical zero and H is logical one.

For input mask e, the two unnormalized decoded amplitudes have common divisor 4√(2¹⁵). Their numerators are sums of ω^|u| (−1)^(e·u) on the corresponding sets. A nonzero XOR of the labels in e annihilates both sums by character cancellation on H. Otherwise the numerators are

    16 ω⁻¹ (−1)^|e|,    16.

Thus accepted patterns have acceptance probability 1/1024 each, output T for even weight and ZT for odd weight. Every single or distinct pair has nonzero syndrome. Every unordered pair of distinct labels extends to exactly one zero-syndrome triple, with every triple counted three times. There are 35 harmful triples, so the error has exact order three. With z = 1−2p the complete polynomials are

    16384 A(p) = 1 + 15z⁸,
    32768 B(p) = 1 + 15z⁸ − z¹⁵ − 15z⁷.

The formulas also follow by averaging the zero-syndrome character sum over H and then adjoining the all-ones parity test. The included checker independently computes both logical amplitudes and both marked tests on all 32,768 fault patterns and verifies the polynomials coefficient by coefficient.

Combining the attained score 15 with the computer-assisted exclusion proves the full ordered optimum under this verifier. Construction credit belongs to Bravyi and Kitaev, and lower-bound credit to Gao, Yuan and Yao. OpenAI Codex assisted with the verifier reduction, independent implementations, arithmetic checks and writing.
