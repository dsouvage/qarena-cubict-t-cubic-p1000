# Excluding every marked stabilizer state on at most 15 sites

This is the computational lower-bound part of the [QArena proof](proof.md). The noisy-input result and key ideas, including the hull reduction, Gaussian congruences and four-slice method, are due to [Gao, Yuan and Yao, Theorem 3 and Supplemental Section XIV](https://arxiv.org/pdf/2612.10263v1#page=37). We give the argument for the marked-state problem here, with a fresh implementation and an independent counting certificate for support coverage. The computation needs neither a published classification table nor a companion archive.

**Claim.** On $N=t+1$ qubits, mark one coordinate $o$ and call the other $t$ coordinates inputs. Set $\omega=e^{i\pi/4}$ and $|T\rangle=(|0\rangle+\omega|1\rangle)/\sqrt2$. For a pure stabilizer state $|S\rangle$, put

$$
A(e)=\langle S| Z^e |T\rangle^{\otimes N},\qquad e\in\mathbb F_2^N.
$$

If $A(e)=0$ for all masks of at most two inputs, including the empty mask, and $A(e_o)\ne0$ for the single marked mask, then $t\ge15$.

## 1. Reduction to simple even supports

Any nonzero stabilizer vector has support an affine binary space $a+G^T x$, with $G$ of full row rank $K$ and $x\in\mathbb F_2^K$. The conjugates of its amplitudes on that space are a nonzero common constant times $i^{P(x)}$, where $P$ has arbitrary linear coefficients modulo four and even quadratic coefficients. Indeed the stabilizers with no X part impose independent affine Z equations. If the X projection has dimension $K$, there are $N-K$ such equations. The remaining independent stabilizers translate by a basis of that projection and act with a fourth root of unity times a binary linear sign on each computational word. Starting at one occupied word and applying these translations in a fixed order reaches all $2^K$ solutions. Multiplying the phases gives precisely the stated degree bound. Binary affine substitution preserves this form, since a parity expanded modulo four has only linear and doubled quadratic terms up to an additive constant.

Ignoring a fixed nonzero scalar, the tests are sums of $\omega^{|w|} i^{P(x)}(-1)^{e\cdot w}$ for $w=a+G^Tx$. The automorphism $\omega\mapsto-\omega$ of $\mathbb Q(\omega)$ fixes $i$. Taking the half-sum and half-difference with the image separates the even and odd support parts. Each retains all required zeros, and at least one retains the nonzero mark. The corresponding parity projection is a stabilizer projection. Choose an occupied word $w_0$ there and apply $(X+Y)/\sqrt2$ at each of its ones. This Clifford exchanges the two computational labels up to phase, and has $|T\rangle,Z|T\rangle$ as eigenstates with eigenvalues $+1,-1$. It translates the support by $w_0$ while preserving all tests up to signs. Thus we may work on an even linear code $C$.

Write $G$ for its new row basis, $f_j$ for column $j$, and $w(x)=G^Tx$. Exactly the following form of phase suffices, with $b_i\in\{0,1\}$ and binary $q$ of degree at most two with no constant. In the exponent of $i$ the sum is an ordinary integer.

$$
u(x)=i^{|w(x)|/2+\sum_i b_ix_i}(-1)^{q(x)},\qquad
W_u(s)=\sum_x u(x)(-1)^{s\cdot x}.
$$

Let $B$ contain $0$, all input columns, and all sums of two distinct input columns. Then $W_u$ must vanish everywhere in $B$ and be nonzero at $f_o$. In particular $f_o\notin B$.

Take a counterexample with the least possible number of inputs and normalize it as above. A zero input column can be removed by contracting that site in $|S\rangle$ with $\langle0|$. If two inputs have identical columns, contract those two sites with the stabilizer bra $(\langle00|-i\langle11|)/\sqrt2$. In the conjugate overlap this supplies exactly the missing phase $i^v=\omega^{2v}$ for their common bit $v$, up to a fixed scalar. Every remaining test is therefore proportional to the old test ignoring the removed sites. This also works when several words project to the same word, since contraction sums their contributions. A nonzero stabilizer contraction is proportional to a stabilizer state, by Clifford basis change and Pauli projection. The marked test ensures nonzero contraction. Either removal contradicts minimality. For zero inputs the even linear support would have $f_o=0$, also impossible.

Consequently all columns of the minimal support are nonzero and distinct, and the input columns remain nonzero and distinct in the quotient by the span of $f_o$. We call a code with distinct nonzero columns *simple*.

## 2. A valuation bound and the hull

Use $\rho=1-\omega$ in $\mathbb Z[\omega]$. The quotient modulo $\rho$ is $\mathbb F_2$, from $\omega^4+1=0$ and the irreducible cyclotomic polynomial $X^4+1$ (shift $X$ by 1 and apply Eisenstein). The product of $1-\omega^a$ over $a=1,3,5,7$ is 2, and each factor is associated to $\rho$ by the geometric sum in both directions using the inverse exponent modulo 8. Thus 2 has valuation four and $1+i$ has valuation two because $(1+i)^2=2i$. On Gaussian integers $v_\rho=2v_{1+i}$, since a Gaussian integer not divisible by $1+i$ is nonzero modulo $\rho$.

For any affine support $a+G^Tx$ of dimension $m$ with the allowed Clifford phase, define

$$
D=\sum_{x\in\mathbb F_2^m} \omega^{|a+G^Tx|} i^{P(x)}.
$$

Then $D$ is divisible by $\rho^m$ and

$$
D/\rho^m\bmod\rho=\det(GG^T)\quad\text{in }\mathbb F_2.
$$

To prove this, expand each physical coordinate as a unit times $1+(\omega^{\pm1}-1)L(x)$ with $L$ the integer-valued parity of the variables in that column. The coefficient of a nonempty square-free monomial of degree $r$ in this parity is $(-2)^{r-1}$. Its valuation after multiplication is $1+4(r-1)\ge r$, with equality only for singletons. The nonconstant terms from the Clifford factors have valuation at least two for a linear term and four for a quadratic sign. In a product using a set $U$ of variables, summation over all $x$ contributes $2^{m-|U|}$. Equality at valuation $m$ thus requires selecting every variable exactly once, from distinct physical columns, each by a singleton. All units reduce to 1. Modulo two these selections count the sum of the maximal minors, equal to the sum of their squares and hence to $\det(GG^T)$ by Cauchy–Binet. The statement includes $m=0$. In particular, on an even affine support the Gaussian sum has $v_{1+i}(D)\ge\lceil m/2\rceil$.

Let the hull be $H=C\cap C^\perp$, of dimension $h$. The input coordinate functionals separate $H$, since no even word is supported only at the mark except zero. Choose $h$ input coordinates restricting to a basis of $H^*$. Setting all of them to zero in $C$ leaves a complement to $H$ with nondegenerate dot product. Indeed any vector in that complement orthogonal to the complement is orthogonal to all of $C$, hence lies in $H$ and vanishes. Its phase sum is nonzero by the determinant formula. But the same sum is the average over the $2^h$ Walsh tests corresponding to subsets of those input coordinates. If $h<3$ all vanish. Therefore $h\ge3$.

It follows that $N\ge6$ and $3\le K\le N-3$. For odd $N$ the all-ones vector is in $C^\perp$ but cannot belong to the even hull, so $K\le N-4$. Thus $N\le15$ requires $K\le11$.

## 3. Certifying every marked support

The list [supports.txt](census/supports.txt) contains 8,892 representatives. A row gives $N,K,h,o$ followed by the $K$ integer bit masks of the basis rows of $G$, with coordinate 0 at the least significant bit. To verify completeness, we count the marked orbits in this list and independently count all labelled objects that satisfy the conditions just proved.

### 3.1. Disjoint orbits and exact orbit sizes

[orbits.cpp](census/orbits.cpp) checks the row rank, evenness, hull dimension, mark and simplicity in the quotient by the mark. It tests isomorphism by using whichever of $C,C^\perp$ has smaller dimension. Coordinate permutations commute with taking duals. The counts of words by weight and marked bit give an invariant. For the 49,835 cross-pairs that agree on the invariant and $(N,K,h)$, exact tests separate all pairs.

For the exact test, fix an ordered basis of the source. Begin with a partition separating the mark from the other sites. Each basis word splits every block into its ones and zeros. Recursively choose all target words having the same split sizes on matching blocks. At a complete choice any bijection within the corresponding final blocks sends the source basis to its selected images, so those images are automatically independent. This counts precisely the product of the block factorials for that choice. Each isomorphism determines a unique choice of images. Applying the test to each representative with itself gives $a=|\operatorname{Aut}(C,o)|$. With the mark fixed last, the number of labelled supports it represents is $t!/a$. [orbits.txt](census/orbits.txt) records serial number, $t,K,h,a,t!/a$.

### 3.2. A separate labelled count

[masses.py](census/masses.py) uses only integer arithmetic and the orbit sizes for comparison. First shorten $C$ at the mark by keeping the words with marked bit zero and deleting that coordinate. The result is an even simple code $L$ of length $t$ and dimension $\ell=K-1$. Its columns are exactly the input columns modulo $f_o$. Conversely every such $L$ extends to an allowed even parent before the hull test by adjoining $(w,1)$ to $L\times0$, where $w$ is odd, considered modulo $L$. There are $2^{t-1-\ell}$ choices. Let $g$ be the hull dimension of $L$. If $w$ annihilates that hull the parent hull dimension is $g+1$, otherwise $g-1$. To see this, subtract the unique component in a nondegenerate complement pairing identically with that complement. The new generator is even and either extends the radical or pairs nontrivially with one radical direction, creating a nondegenerate plane. The number of annihilating choices is zero if the all-ones vector belongs to $L$ (then it lies in its hull). Otherwise the parity equation is independent of the $g$ constraints, giving $2^{t-1-\ell-g}$ choices.

It remains to count the children by $(\ell,g)$ and membership of the all-ones vector. Add a dummy coordinate fixed at zero. Inclusion–exclusion over partitions of these $t+1$ coordinates enforces that the corresponding column functionals are all distinct. For each partition require equality within each block and give a block of size $s$ the weight $(-1)^{s-1}(s-1)!$. Indeed, for a fixed assignment of columns this sums the signs of permutations preserving the equal-column classes, by grouping cycles. It vanishes whenever any class has size greater than one. If the dummy block has $z$ other members and the ordinary block sizes have multiplicities $m_s$, grouping equal shapes gives total multiplier

$$
(-1)^{t-\sum_s m_s}\frac{t!}{\prod_s s^{m_s} m_s!}.
$$

Write $e,b$ for the counts of even and odd ordinary blocks. Each block carries a single bit. The ordinary even blocks contribute nothing to the dot product. On the odd blocks one imposes even parity. Hence the ambient even space has alternating dot product with dimension $D=e+b-[b>0]$ and radical dimension $r=e+[b>0\text{ and } b\text{ even}]$.

In this ambient space count subspaces by dimension $\ell$, hull dimension $g$ and dimension $j$ of the intersection with the ambient radical. Start with the zero subspace. For each such subspace, the counts of all quotient cosets, those orthogonal to its hull, and those meeting the ambient radical are respectively

$$
M=2^{D-\ell},\qquad E=2^{D-\ell-g+j},\qquad R=2^{r-j}.
$$

The hull imposes $g-j$ independent pairings. Every nonzero coset extends the subspace by one dimension. Using the same alternating-form argument as for the parent, the transitions are

| Count | New hull dimension | New radical intersection |
|---:|---:|---:|
| $R-1$ | $g+1$ | $j+1$ |
| $E-R$ | $g+1$ | $j$ |
| $M-E$ | $g-1$ | $j$ |

Divide the accumulated next layer by $2^{\ell+1}-1$, the number of hyperplanes per resulting subspace. If $z=0$ and $t$ is even, the all-ones vector is a specified nonzero vector in the ambient radical. A fraction $(2^j-1)/(2^r-1)$ of the counted objects contain it, by the transitive action of the invertible maps of that radical extended by the identity on a complement. In all other cases the fraction is zero.

The resulting counts agree with the orbit sum in every $(t,K,h)$ sector, including all empty sectors, for $5\le t\le14$ and $h\ge3$. The 41 nonempty sectors contain **72,338,773,089,450 labelled marked supports**. Thus the listed orbits are exhaustive.

### 3.3. Generating the list

For reproducibility [supports.cpp](census/supports.cpp) also constructs the list. It grows $C^\perp$ from the all-ones word and forbids weights one and two in every added coset, equivalent to simplicity of $C$. Within equal column types, permutations allow the new row to be chosen by its counts of ones. Adding old rows can independently complement these counts on a basis of column types. Equivalent spaces are merged by finding an invertible binary map matching all column multiplicities. The mark, when present, receives an extra multiplicity 16, larger than the length. Hashes group candidates for comparison. Only a checked invertible match permits merging. The disjointness and mass argument in 3.1–3.2 certifies the result independently of this generator.

## 4. Filtering Clifford phases by exact Gaussian congruences

Translation of $x$ by $\tau$ changes each Walsh value by a sign. Put $v=G^T\tau$. Apart from a constant, the change of the weight exponent $|w|/2$ modulo four is $-|w\cap v|$ by the binary weight identity. That intersection size is a sum of parity functions, hence has only linear and doubled quadratic terms modulo four. Its linear coefficients modulo two are $GG^T\tau$. The other factors under translation change only by a constant and a binary linear sign. Thus one need only try a representative $b$ per coset modulo $\operatorname{im}(GG^T)$, giving $2^h$ representatives.

Fix $b$ and write $u_0$ for the phase with $q=0$. If a frequency flat $s+D$ of dimension $p$ lies in $B$, averaging the protected Walsh values there implies

$$
\sum_{x\in F} u_0(x)(-1)^{s\cdot x}(-1)^{q(x)}=0,
\qquad F=D^\perp,\quad m=\dim F=K-p.
$$

Use $q=\sum_j y_j M_j$ with binary coefficients $y_j$ and the monomials $x_i x_l$ for $i\le l$, including $x_i^2=x_i$. Expand the last sign as $\prod_j(1-2y_j M_j)$. A term selecting $a$ monomials fixes at most $2a$ variables to one. Its restricted sum is empty or an even affine support of dimension at least $m-2a$ with an allowed Clifford phase, since the generator is injective and affine substitution preserves the phase class. With $\pi=1+i$, Section 2 gives valuation at least

$$
2a+\left\lceil(m-2a)/2\right\rceil=\lceil m/2\rceil+a
$$

including the factor $(-2)^a$. Set $v_0=\lceil m/2\rceil+1$. Let $D_F$ be the sum on $F$ with $q=0$ and $D_{F,j}$ the same sum restricted by $M_j=1$. Necessarily $\pi^{v_0}$ divides $D_F$, and

$$
D_F/\pi^{v_0}+\sum_j y_j(-2D_{F,j})/\pi^{v_0}=0\pmod\pi .
$$

This is a binary linear equation. All terms of order two or higher vanish after the displayed division and reduction.

[screen.cpp](census/screen.cpp) uses the origin, the lines from zero to each input column and the planes spanned by each pair. For $K\ge8$ it also takes affine lines, planes and three-flats contained in $B$. Any subset of such necessary tests is safe. One build uses Walsh sums and finite differences, accounting for the powers of two in the numerators. The other, built with `-DDIRECT_FACES`, intersects the faces explicitly with monomial supports and divides repeatedly in Gaussian integers. Both produce the same [screened.txt](census/screened.txt). Its rows give support serial, $N,K,h,o,b$, basis masks, number of free coefficients, then a particular solution and a list of spanning directions. Sign bit $l(l+1)/2+i$ corresponds to $x_i x_l$, and each mask is encoded as two hexadecimal halves.

## 5. Exhausting the remaining sign families

Choose two distinct input columns as coordinate functionals $z_1,z_2$. They are independent. Complete them to a binary coordinate system $x=x(y,z)$ with $m=K-2$ inner bits $y$ and two outer bits $z$. A quadratic sign then has the form

$$
q(x(y,z))=Q(y)+\ell_z\cdot y+\delta_z,
\qquad \ell_0+\ell_1+\ell_2+\ell_3=0,\qquad \delta_0=0.
$$

Here $Q$ contains only off-diagonal quadratic terms and is common to all four slices. The linear coefficients are affine in $z$, and the three remaining constant signs may be tried independently. We deliberately allow all such linear coefficients and signs, even those excluded by Section 4. This enlarges the final search.

Project the Section 4 affine family to the coefficients of $Q$ by evaluating its polar form on pairs of inner basis vectors. We may quotient this image by another space of translations. If $v\in H$, translating by the corresponding $\tau$ preserves $b$. Its effect on the inner quadratic coefficients is

$$
T(v)_{ij}=|g_i\cap g_j\cap v|\bmod 2,
$$

where $g_i$ are the physical inner basis words. Indeed $|w\cap v|$ is even on $C$ and the extra sign is $(-1)^{-|w\cap v|/2}$. Taking a polar difference gives exactly the displayed triple overlap. The change in the old quadratic sign under translation is at most linear. Consequently a witness can always be translated to one of the enumerated inner quadratics, even if the representative chosen after reduction no longer belongs to the screened affine family.

[phases.cpp](census/phases.cpp) selects a pair of pivots for each family, reduces its projected directions modulo the span of these translations and enumerates the resulting affine space by binary reflected Gray code. [projections.py](census/projections.py) checks the basis changes, the protected frequency fibers and the coverage of the projection modulo translations for every row of [projections.txt](census/projections.txt). It evaluates the actual polynomials and weight differences on basis sums, independently of the triple-overlap calculation.

For each $Q$ form the four integer Gaussian Walsh tables

$$
F_z(c)=\sum_y (-1)^{Q(y)+c\cdot y}u_0(x(y,z)).
$$

In the new dual coordinates $(c,r)$ the full value is

$$
W(c,r)=\sum_z(-1)^{r\cdot z}G_z(c),\qquad
G_z(c)=(-1)^{\delta_z} F_z(c+\ell_z).
$$

We group $B$ by $c$. The following restrictions speed up the exhaustive search.

* If all four $r$ are protected, inversion forces every $G_z(c)$ to vanish. In particular $c=0$ has this property by the choice of pivots.
* If three are protected with missing $r_*$, inversion gives $G_0(c)=(-1)^{r_*\cdot z}G_z(c)$ for every $z$.
* If two $r,r'$ are protected, add their equations. For the unique nonzero $z$ orthogonal to $r+r'$ this forces $G_0(c)=-(-1)^{r\cdot z}G_z(c)$.

The first condition is checked directly for every candidate shift of each slice. For each nonzero $z$, the equalities from the other two conditions imply equality of a weighted sum of the left and right sides modulo $2^{64}$. The code keeps **all** shifts and both signs with the matching signature. A collision can only retain extra cases. For each surviving $\ell_0$, if the marked contributions are constant within every matching list and add to zero, that list combination fails the mark. Otherwise choose two of the remaining shifts from their lists. The third shift is forced by the XOR identity, with both signs tested if present. Each surviving assignment must pass the exact marked nonzero test followed by every individual protected zero test.

For these additions and equality tests a Gaussian value $a+ib$ is represented by $a+8192b$. Each slice has at most 512 terms, and either component of a final sum is at most 2,048 in absolute value. This encoding preserves zero and equality throughout, and every signed sum fits in 32 bits. The separate unsigned signature arithmetic intentionally wraps modulo $2^{64}$. No approximate arithmetic is used.

## 6. Results and checks

| $K$ | Marked supports | Diagonal systems | Surviving sign families | Inner quadratics |
|---:|---:|---:|---:|---:|
| 4 | 1 | 16 | 0 | 0 |
| 5 | 10 | 80 | 1 | 2 |
| 6 | 75 | 1,296 | 12 | 28 |
| 7 | 3,189 | 29,760 | 31 | 216 |
| 8 | 1,753 | 30,256 | 58 | 8,384 |
| 9 | 3,559 | 32,240 | 154 | 227,840 |
| 10 | 194 | 3,104 | 47 | 38,862,848 |
| 11 | 111 | 888 | 3 | 8,650,752 |
| **Total** | **8,892** | **97,640** | **306** | **47,750,070** |

[search.txt](census/search.txt) records the family and support serials, $N,K,h$, the two input indices, the reduced dimension, the complete and three-element fiber counts, and four search counters. Summed over the families these counters give 47,750,070 inner quadratics, 1,123,248 with common signature matches, 652 initial shifts requiring list joins, and 13,472 assignments passing the marked nonzero test and reaching the exact protected tests. **No assignment passes all tests.**

As positive controls, [controls.py](census/controls.py) sends the known 16-site Reed–Muller support with each of its 16 mark positions through both screens and the phase search. It also uses 28 redundant-coordinate parametrizations with independently evaluated hidden Gaussian factors to exercise the phase engine across dimensions 5 through 11. These are implementation tests. They do not enter the exclusion count.

A minimal counterexample with $t\le14$ would have one of the certified supports, a representative diagonal, a surviving projected quadratic modulo hull translations and an allowed signed shift tuple. Every such possibility fails. This proves the claim, subject to the ordinary trust assumptions of the reproducible computer-assisted enumeration. The [replay instructions](README.md) rebuild the tables and compare each one byte for byte.
