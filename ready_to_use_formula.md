# Ready-to-use QUBO formula catalogue

This file is the durable index of direct constructions developed or recovered
in this research bundle.  It deliberately distinguishes four levels of
knowledge:

- **exact and globally minimal**: the QUBO is proved correct and no encoding
  with fewer auxiliary Boolean variables exists;
- **exact upper bound**: the QUBO is proved correct, but global minimality is
  open;
- **minimal in a stated family**: optimality is proved only within a named
  construction ansatz;
- **conjectural**: supported by exact finite data but not yet proved for the
  complete family.

Unless stated otherwise, an *ideal QUBO* is a nonnegative quadratic
pseudo-Boolean polynomial \(Q(x,z)\) satisfying

\[
f(x)=1\iff \min_{z\in\{0,1\}^m}Q(x,z)=0,
\qquad
f(x)=0\iff \min_zQ(x,z)\ge 1.
\]

All formulas use \(u^2=u\) for Boolean variables.

## Basic nonnegative atoms

### Fixed bits, equality, and complement

\[
\begin{aligned}
P_{x=0}(x)&=x,\\
P_{x=1}(x)&=1-x,\\
P_{x=y}(x,y)&=(x-y)^2=x+y-2xy,\\
P_{x=1-y}(x,y)&=(x+y-1)^2=1-x-y+2xy.
\end{aligned}
\]

These are exact, auxiliary-free, and termwise nonnegative on the Boolean
cube.

### AND, OR, and majority

\[
P_\land(a,b,z)=ab-2az-2bz+3z
\]

vanishes exactly when \(z=ab\).

\[
P_\lor(a,b,z)=a+b+z+ab-2az-2bz
\]

vanishes exactly when \(z=a\lor b\).

\[
P_{\rm maj}(a,b,c,z)
=ab+ac+bc-2z(a+b+c)+3z
\]

vanishes exactly when \(z=\operatorname{majority}(a,b,c)\).  All three
polynomials are globally nonnegative and exact.

### Consecutive integer roots

For any integer-valued affine form \(L\),

\[
P_{\{0,1\}}(L)=\frac{L(L-1)}2
\]

is nonnegative and vanishes exactly at \(L\in\{0,1\}\).  Multiply by two if
integer rather than integer-valued-rational coefficients are required.  This
atom is the basis of the direct binary-range formula.

## Linear equalities and congruences

### Affine equality

If

\[
L(x)=c+\sum_iw_ix_i,
\]

then

\[
Q=L(x)^2
\]

is an exact auxiliary-free QUBO for \(L=0\).  This is a formula, not a
minimality claim for arbitrary alternative representations.

### Linear modular equality

For a nonnegative affine integer \(A(x)\), fixed \(n>0\), and fixed target
\(k\),

\[
Q(x,q)=\bigl(A(x)-k-nq\bigr)^2.
\]

Represent \(q\) with the shortest limited subset-sum basis covering its
attainable interval.  This is an exact solver-free construction.  It applies
to the linear relation \(A\bmod n=k\), not to the bilinear relation
\(XY\bmod n=k\).

Implementation:
`sat_qubo.modular_qubo.direct_linear_congruence_qubo`.

## Binary integer ranges

Let

\[
X=\sum_{i=0}^{n-1}2^{n-1-i}x_i,
\qquad
\ell\le X\le u,
\qquad
d=u-\ell+1.
\]

### Minimum-label consecutive-root construction

Choose the shortest *two-complete* positive weight sequence
\((w_1,\ldots,w_m)\) whose subset sums start at zero, end at \(d-2\), and
have gaps at most two.  Put

\[
A(z)=\ell+\sum_{j=1}^m w_jz_j,
\qquad
Q=(X-A)(X-A-1).
\]

Then every integer in \([\ell,u]\) is \(A\) or \(A+1\) for some label and no
integer outside the interval is.  For \(2\le d<2^n\),

\[
m=\left\lceil\log_2d\right\rceil-1.
\]

This is exact and auxiliary-minimal **within the single
consecutive-product-atom family**.  It is not claimed globally minimal.
Singletons use \((X-\ell)^2\); the universal interval uses \(Q=0\).
Coefficient magnitudes grow roughly as \(4^n\).

Implementation:
`compiler.range_qubo.binary_range_consecutive_product_qubo`.

### Small-coefficient dyadic-block construction

Decompose \([\ell,u]\) into its canonical disjoint aligned dyadic blocks.
Each block is a fixed binary prefix.  Eliminating one selector from the
one-hot union formula gives \(t-1\) auxiliaries for \(t\) blocks, at maximum
coefficient at most \(n\).  Every \(n\)-bit interval therefore has the
solver-free upper bound

\[
m\le 2n-3\qquad(n\ge2).
\]

This is exact but not generally minimal.  It is the small-coefficient
counterpart of the consecutive-root formula.

Implementation: `compiler.range_qubo.binary_range_direct_qubo`.

### Exact sparse prefix formulas

For \(0\le X<c\), index input bits from the least-significant position.  If

\[
c=2^r+2^s,\qquad r>s,
\]

then

\[
Q=\sum_{i>r}x_i+x_r\sum_{s\le i<r}x_i.
\]

More generally, a prefix is auxiliary-free if and only if

\[
\operatorname{popcount}(c)\le2.
\]

For three set bits \(r>s>t\), introduce \(z=x_rx_s\):

\[
Q=\sum_{i>r}x_i
  +x_r\sum_{s<i<r}x_i
  +z\sum_{t\le i<s}x_i
  +P_\land(x_r,x_s,z).
\]

This one-auxiliary formula is globally minimal.  For four set bits, the
global auxiliary minimum is one exactly when the lowest three selected
positions are consecutive, and two otherwise.  The complete formulas and
trade proofs are in `docs/binary_range_closed_forms.md`.

## Boolean product sums and carry equations

For Boolean pairs \((a_r,b_r)\) and a binary integer \(Y\), impose

\[
\sum_{r=0}^{t-1}a_rb_r=Y.
\]

Witness the first \(t-1\) products with \(z_r=a_rb_r\), leave the last
product \(cd\) unwitnessed, and define

\[
L=\sum_{r=0}^{t-2}z_r-Y.
\]

The selector

\[
\Phi(L,c,d)=2L^2+(2c+2d-1)L+cd
\]

is nonnegative for every integer \(L\) and Boolean \(c,d\), and vanishes
exactly when \(L+cd=0\).  Hence

\[
Q=\Phi(L,c,d)+\sum_{r=0}^{t-2}P_\land(a_r,b_r,z_r)
\]

is an exact solver-free QUBO with

\[
m=t-1.
\]

This remains valid when \(L\) contains arbitrary integer linear carry and
output terms.

The auxiliary count \(t-1\) is globally minimal for \(1\le t\le6\):
Gaussian elimination proves the \(t=3\) lower bound, and exact
pair-syndrome cliques \(K_5,K_9,K_{17}\) prove the bounds for \(t=4,5,6\).
Global minimality for all \(t\) is **conjectural**; the unproved recurrence is
\(K_q\mapsto K_{2q-1}\).

Implementation: `compiler.product_sum_qubo.product_sum_qubo`.

## Unsigned integer multiplication

### Universal schoolbook upper bound

For an \(r\)-bit value \(A\), an \(s\)-bit value \(B\), product \(Y\), and
partial products \(p_{ij}=a_ib_j\), omit the least-significant partial-product
witness by identifying it with the least-significant output bit.  Then

\[
Q=
\left(
  \sum_{i,j}2^{i+j}p_{ij}-Y
\right)^2
+\sum_{(i,j)\ne(0,0)}P_\land(a_i,b_j,p_{ij})
+P_\land(a_0,b_0,y_0).
\]

After the identification cancels the duplicated unit term, this is an exact
solver-free construction using

\[
m=rs-1.
\]

This remains the smallest simple binary-coordinate formula at modest widths,
but it is not claimed globally minimal.

Implementation:
`compiler.multiplication_qubo.schoolbook_multiplication_qubo`.

### CRT-coordinate (O(n\log n)) upper bound

For an (n)-bit product, choose consecutive primes with product (P>2^n-1).
One CRT-idempotent equality binds all residue coordinates of each exposed
integer using only (O(n)) variables.  At each prime (p_i), expose the
(k_i^2) residue-bit cross-products and enforce the fixed or variable-output
modular product with one equality square.  Since

\[
\sum_i k_i=O(n),\qquad \max_i k_i=O(\log n),
\]

the complete exact solver-free construction has

\[
Q_{CRT}(n)=O(n\log n)
\]

variables.  The checked planner counts 63,039 variables for a fixed 4096-bit
product with two 2048-bit factors, and 71,477 for the corresponding exposed
product relation.  This is a variable-count theorem, not yet an
annealer-ready sparse construction: the global CRT squares are dense and
have exponentially large unscaled coefficients.  Balanced-tree reduction is
available as a higher-variable locality tradeoff.

Implementation: `compiler.crt_tree_multiplication_qubo`.

### Exposed partial-product output radix

If the product is allowed a redundant radix rather than a binary word, expose
one output coordinate $z_{ij}$ of weight $2^{i+j}$ per partial product and use

$$
Q=\sum_{i,j}
  \left(a_i b_j-2a_i z_{ij}-2b_j z_{ij}+3z_{ij}\right).
$$

Every summand is nonnegative and vanishes exactly at
$z_{ij}=a_i b_j$. Therefore the radix decodes to $AB$, with no hidden
auxiliaries. The exact parameters are

$$
V=r+s+rs,\qquad T=4rs,\qquad \lVert Q\rVert_\infty=3.
$$

For 3-by-3, the output basis is `(1,2,2,4,4,4,8,8,16)`, giving
15 total variables and 36 nonzero terms. For 3-by-4, it gives 19 variables
and 48 terms. This is an exact upper bound, not a subquadratic recurrence or
a minimality claim.

Implementation: `sat_qubo.multiplication_qubo.partial_product_radix_qubo`.

### Product/full-adder fusion

The exposed column relation

$$
p+q+ab=s+2c
$$

has a zero-auxiliary ideal QUBO with 19 nonzero terms and maximum coefficient
ten. It absorbs a fresh partial product without first materializing an AND
wire, and is intended as a local binary-output circuit rewrite.

Implementation: `sat_qubo.multiplication_qubo.product_full_adder_qubo`.

### Direct \(2\times k\) carry tile

For every \(k\ge2\), one fixed quadratic transition tile, summed over
multiplier columns, gives an exact QUBO with

\[
m=2k-3.
\]

Tile variables are

\[
(A_{\rm msb},A_{\rm lsb},B_j,
  C^{(0)}_{\rm in},C^{(1)}_{\rm in},Y_j,
  C^{(0)}_{\rm out},C^{(1)}_{\rm out}).
\]

In constant, linear, then lexicographic-pair order, the tile coefficients are

\[
\begin{aligned}
(&0;\\
 &0,0,0,0,5,9,9,20;\\
 &0,7,1,1,-6,-8,-7,\,
   1,2,0,-2,0,-4,\,
   3,8,-8,-8,-16,\,
   5,-4,-1,-7,\,
   -6,-7,-14,\,
   6,12,\,
   14).
\end{aligned}
\]

For multiplicands \(A=0,1,2,3\), the carry potentials on encoded states
\((0,1,2,3)\) are

\[
(0,1,1,12),\quad
(0,2,1,9),\quad
(0,0,1,5),\quad
(0,0,0,1).
\]

The reduced tile energy

\[
R=T+V_A(C_{\rm in})-V_A(C_{\rm out})
\]

is nonnegative on all local Boolean transitions.  Potentials telescope, and a
finite reachability proof excludes invalid zero-cost accepting paths.  Thus
the formula is proved for all \(k\), without SAT or LP.  Global minimality of
\(2k-3\) for all \(k\) is not yet proved.

Implementation:
`compiler.multiplication_qubo.two_by_k_direct_qubo_coefficients`.

### Fixed \(3\times3\)

The best checked-in direct certificate uses six auxiliaries.  Five are
partial products

\[
p_{00},p_{01},p_{02},p_{10},p_{20},
\]

and the sixth starts as \(p_{12}\) but is complemented on operand pairs
\((3,6)\) and \((6,3)\).  The integer QUBO is exhaustively verified on all
\(2^{18}\) lifted rows.

\[
3\le \mu(3\times3)\le6.
\]

This is a fixed solver-free upper-bound certificate, not a closed formula in
the width.  Implementation:
`compiler.multiplication_qubo.three_by_three_sparse_patch_qubo`.

### Fixed \(4\times4\)

The proved general schoolbook bound gives 15 auxiliaries.  Searches with 14
under several carry/partial-product/sparse-patch ansätze remain unknown; they
are not global lower bounds.

## Fixed modular multiplication

The relation in this section is

\[
XY\equiv k\pmod n
\]

for fixed \(n,k\).  Compact residue radices use **existential codebook
semantics**: each semantic residue pair needs at least one zero-energy Boolean
representative, while duplicate valid representatives need not all be zero.

### Universal one-hot construction

Let \(L_a,R_b\) be one-hot residue variables.  Then

\[
Q=
\left(\sum_aL_a-1\right)^2
+\left(\sum_bR_b-1\right)^2
+\sum_{ab\not\equiv k\;(\mathrm{mod}\;n)}L_aR_b.
\]

This is exact, solver-free, and uses \(2n\) semantic variables with no
additional auxiliaries.  It is a baseline, not a compact or minimal result.

### Target and gcd reduction

Targets are classified by \(d=\gcd(n,k)\).  Choose a unit \(u\) with
\(du\equiv k\pmod n\); multiplying one residue basis by \(u\) retargets the
target-\(d\) certificate without changing its QUBO coefficients.  For prime
\(n\), only target one and target zero are fundamental.

For prime \(n\), target zero has the direct existential QUBO

\[
Q=\left(\sum_i x_i\right)\left(\sum_j y_j\right).
\]

### Exposed-codebook coefficient recovery

Once selected zero witnesses \(Z\) are known, coefficients need no optimizer.
Let \(\phi(v)\) contain the constant, linear, and quadratic Boolean moments.
Compute the exact integer nullspace of

\[
\begin{bmatrix}\phi(z_1)\\ \vdots\\ \phi(z_{|Z|})\end{bmatrix}.
\]

Project all remaining rows into that nullspace and apply mistake-driven
integer corrections until valid rows are nonnegative and invalid rows have
energy at least one.  This is exact rational Gaussian elimination plus integer
updates, with no SAT, LP, MILP, or floating point.  Selecting an exposed
codebook remains the hard combinatorial problem.

Implementation:
`sat_qubo.modular_qubo.direct_codebook_modular_multiplication_qubo`.

### Verified compact prime radices

The following target-one instances have verified zero-conventional-auxiliary
QUBOs:

| \(n\) | bits/operand | left radix | right radix |
|---:|---:|---|---|
| 3 | 2 | \((1,1)\) | \((1,1)\) |
| 5 | 3 | \((1,2,1)\) | \((1,2,1)\) |
| 7 | 3 | \((1,2,3)\) | \((1,2,3)\) |
| 9 | 4 | \((1,1,2,4)\) | \((1,1,2,4)\) |
| 11 | 4 | \((1,2,4,3)\) | \((1,2,4,3)\) |
| 13 | 4 | \((1,2,3,6)\) | \((1,2,3,7)\) |
| 15 | 4 | \((1,2,4,7)\) | \((1,2,7,11)\) |
| 17 | 5 | \((1,1,2,4,8)\) | \((1,1,2,4,8)\) |
| 19 | 5 | \((1,2,3,4,8)\) | \((1,2,3,4,8)\) |
| 23 | 5 | \((1,1,3,6,12)\) | \((1,1,3,6,12)\) |
| 29 | 6 | \((1,1,1,4,7,14)\) | same |
| 31 | 6 | \((1,1,1,4,8,15)\) | \((1,2,2,4,6,15)\) |
| 43 | 7 | \((1,1,2,3,5,10,21)\) | same |
| 47 | 7 | \((1,1,1,3,6,12,23)\) | same |
| 53 | 8 | \((1,1,1,2,4,8,16,20)\) | same |

These are fixed verified certificates, not a known polynomial-time family of
radix-selection formulas.

### Multiplicative-exponent coordinate theorem

For odd prime \(p\), primitive root \(g\), and nonzero
\(k=g^t\), encode exponents \(E\in[0,p-2]\) with bounded binary bases and
decode

\[
X=g^{E_L},\qquad Y=g^{t-E_R}.
\]

Then

\[
Q=(E_L-E_R)^2
\]

is exact, uses \(\lceil\log_2(p-1)\rceil\) bits per operand, and has no
auxiliaries.  This theorem is **not directly CRT-compatible**: converting
shared affine residue bits into discrete-log coordinates requires a nonlinear
interface.

### Direct powers of two

For odd target \(k\), a solver-free inverse-polynomial/radix-lift construction
is verified for \(2^r\), \(2\le r\le12\).  Scaling the right radix by \(k\)
retargets the same QUBO.

| modulus | left bits | right bits | conventional aux | total variables | max \(|J|\) |
|---:|---:|---:|---:|---:|---:|
| 128 | 8 | 7 | 0 | 15 | 5 |
| 256 | 10 | 8 | 2 | 20 | 7 |
| 512 | 13 | 9 | 0 | 22 | 3 |
| 1024 | 16 | 10 | 0 | 26 | 4 |
| 2048 | 27 | 11 | 0 | 38 | 3 |
| 4096 | 31 | 12 | 0 | 43 | 5 |

For 128,

\[
\begin{aligned}
L&=(1,2,4,8,16,32,64,64),\\
R&=(42,52,56,16,32,64,29).
\end{aligned}
\]

For 256,

\[
\begin{aligned}
L&=(1,2,4,8,16,32,64,128,64,128),\\
R&=(86,52,56,16,32,64,128,7).
\end{aligned}
\]

The family is exact through 12 bits but not claimed minimal, and the current
direct API deliberately stops there because higher-degree inverse monomials
appear.

Implementation:
`sat_qubo.modular_qubo.direct_power_of_two_unit_product_qubo`.

## Carry-interface relation

For fixed multiplicand width \(r\) and block width \(b\), the exact transition
relation is

\[
A B_{\rm block}+c_{\rm in}
=Y_{\rm block}+2^bc_{\rm out}.
\]

`make_multiplication_carry_interface_relation(r, block_bits=b)` generates and
composes this relation, supports multiplicand-dependent nonlinear state codes,
and rejects unused state labels.  This is an exact relation generator, not a
general theorem that the resulting tile has a given auxiliary count.

The \(2\times k\) tile above is the currently proved stationary family.
Binary-state \(3\times b\) interfaces for \(b=1,2,3\) are zero-auxiliary
infeasible; compact nonlinear-state synthesis remains open.

## Multiplication and inversion in the AES tower fields

The field basis here is exactly the tower basis in the CryptoQUBO AES code,
with zero mapped to zero.

### Direct \(GF(2^4)\) multiplication

The semantic relation has twelve bits

\[
(x_0,x_1,x_2,x_3,\ y_0,y_1,y_2,y_3,\ z_0,z_1,z_2,z_3)
\]

and is true precisely when \(z=x\cdot y\) in the repository's
\(GF(2^4)\) tower basis.  It has 256 true rows and 34,988 obstructing
octahedral trade hyperedges.

There is an exact \(K_8\) pair-syndrome clique with vertices

\[
\begin{split}
&(0,573),\ (3432,3925),\ (2247,2810),\ (1455,1938),\\
&(1161,1716),\ (2529,3036),\ (3150,3699),\ (294,795).
\end{split}
\]

For every two vertices, the four-row union has an alternative side with the
same constant, linear, and quadratic integer moments but containing a false
semantic row.  The all-width octahedral identity forces the eight pair
syndromes to be distinct.  Since \(m\) auxiliary bits provide at most \(2^m\)
syndromes,

\[
\boxed{\mu(\operatorname{mul}_{GF(2^4)})\ge3}.
\]

This is a global lower bound over arbitrary real coefficients and arbitrary
Boolean auxiliary functions; it is not restricted to the local-atom or
Gaussian-facet ansatz.

The exact Karatsuba-style composition of three \(GF(2^2)\) multiplication
gadgets has now been flattened and coefficient-certified as a direct
20-auxiliary QUBO.  Its variables split as

\[
20=6\text{ atom outputs}+6\text{ private atom witnesses}
  +4\text{ input-XOR quotients}+4\text{ output-XOR quotients}.
\]

The generated integer polynomial has global minimum zero and invalid-semantic
minimum one.  Both minima were independently recovered by exact binary-QUBO
separation.  Consequently the current rigorous direct bound is

\[
\boxed{3\le\mu(\operatorname{mul}_{GF(2^4)})\le20}.
\]

Exhaustive GF(2) row-basis and pivot enumeration proves that the four output
XOR equations still need four distinct quotient truth columns within this
three-atom architecture; none can reuse an existing atom/interface function.
The analogous two-equation input systems retain two quotient bits per
operand.  Thus changing only the XOR schedule cannot beat 20: an improvement
must change or directly fuse the multiplication atoms.

A direct three-auxiliary QUBO would be globally optimal, and replacing each of
the three
`mul_gf2_4` calls in `modinv_gf2_8` would immediately reduce that tower
construction.  Direct LP-free searches at \(m=3\) and \(m=4\) remain open:
the bounded local-atom runs processed 8,972 and 12,315 SAT refinements,
respectively, without returning a certificate.  These timeouts are not upper
or lower bounds.

Implementation and exact certificates:
`compiler.gf2_multiplication_qubo`,
`compiler.gf2_circuit_qubo.mul_gf2_4_composed_qubo`, and
`compiler.xor_basis_qubo`.

### Direct \(GF(2^4)\) inverse

The inverse permutation is

\[
(0,4,12,8,1,10,14,13,3,11,5,9,2,7,6,15).
\]

One auxiliary bit \(s\) is sufficient.  On semantic bits
\((a,b,c,d,e,f,g,h)\),

\[
\begin{aligned}
s={}&\neg a\,\neg b\,\neg g\,\neg h\;\land\\
&\bigl(
 \neg c\,\neg d\,\neg e\,\neg f
 \;\lor\;cde\,\neg f
 \;\lor\;\neg c\,d\,\neg e\,f
\bigr).
\end{aligned}
\]

In constant, nine linear, then lexicographic-pair order, the direct QUBO is

\[
\begin{aligned}
(&10;\\
&-3,-9,36,35,-7,-3,32,-3,-10;\\
&35,-26,-22,38,8,-38,-3,\,
38,-12,-14,21,3,-27,2,\,
38,17,-38,-17,16,0,\,
-16,-31,-7,9,-6,\,
-34,19,-19,3,\,
38,-5,1,\,
9,5,\,
38,\,
38).
\end{aligned}
\]

It is exhaustively verified over all \(2^9\) lifted rows and has maximum
absolute coefficient 38, improving the earlier maximum 75.  Four exact
octahedral moment trades rule out zero auxiliaries.  Therefore

\[
\boxed{\mu(\operatorname{inv}_{GF(2^4)})=1}.
\]

Implementation:
`compiler.gf2_inversion_qubo.modinv_gf2_4_qubo`.

### Direct \(GF(2^8)\) inverse (`func256`)

The former label `func256` is deprecated; the relation is
`modinv_gf2_8`.

The current production implementation is the exact tower decomposition

\[
GF(2^8)\to GF(2^4)\to GF(2^2),
\]

using the direct \(GF(2^4)\) inverse and \(GF(2^2)\) multiplication gadgets.
It is a proved upper bound but is not believed minimal.

For the global 16-semantic-variable inverse graph:

- there are 78 exact octahedral trade hyperedges;
- zero auxiliaries are impossible;
- the one-auxiliary GF(2) syndrome system is satisfiable;
- degree-one ANF auxiliary functions cannot solve those syndrome equations;
- Gaussian elimination gives a 21-monomial quadratic ANF coloring, but its
  256 witness rows have full rank 154 and therefore force the zero
  polynomial, proving that this particular auxiliary cannot define a QUBO;
- the first unrestricted Gaussian coloring has rank 153 and a unique normal,
  but that normal has mixed signs, again proving that particular lift
  impossible;
- a 240-second SAT/Gaussian search rejected 46 rank-153 colorings by their
  exact unique normals and remains unknown;
- a three-minute LP-free local-atom search remained unknown after 18,603
  exact SAT compatibility refinements;
- the first two-bit trade coloring has witness rank 138 in a
  172-dimensional coefficient space, leaving a 34-dimensional normal cone;
  fixing that coloring makes the current local atom catalogue UNSAT in two
  SAT models, but this catalogue-relative result is not a lower bound.

Thus

\[
\boxed{1\le\mu(\operatorname{inv}_{GF(2^8)})\le63}.
\]

The current upper bound is a solver-free compilation of the exact public AES
tower construction.  It has 79 total QUBO variables: the 16 semantic
input/output variables and 63 auxiliaries.  The auxiliaries decompose as

\[
22\text{ atom-output wires}
+19\text{ checked-in atom witnesses}
+22\text{ parity quotient bits}.
\]

The reduction uses the identity

\[
u=\bigoplus_{i=1}^t x_i
\quad\Longleftrightarrow\quad
u=\sum_{i=1}^t x_i-2q,\qquad u(u-1)=0.
\]

The affine integer expression for \(u\) is substituted directly into every
downstream quadratic atom, eliminating all ten internal XOR-output wires.
The range polynomial \(u(u-1)\) is nonnegative on every integer value and
vanishes exactly at \(u\in\{0,1\}\).  A dominance weight strictly larger than
half the absolute atom-polynomial bound proves global nonnegativity even when
an invalid quotient makes an eliminated wire non-Boolean.  Hence the
construction is exact without SAT, LP, or ILP.

The generated QUBO has 799 nonzero sparse terms and maximum absolute
coefficient 191,056.  This is therefore a variable-count construction rather
than a coefficient-optimized annealing construction.  It is generated by
`compiler.gf2_circuit_qubo` and
`scripts/generate_modinv_gf2_8_circuit_qubo.py`.

For comparison, the earlier conservative flattening retained eight XNOR
comparison outputs, a final conjunction, and every XOR wire, giving 89
auxiliaries.  Directly aliasing the semantic outputs reduces that construction
to 73 auxiliaries; affine XOR-wire elimination gives the present 63.
One auxiliary remains permitted by the complete four-row trade layer, not a
proved construction.  Higher signed circuits or a global/telescoping
potential may still force a larger minimum.

Implementation and exact relation generator:
`compiler.gf2_inversion_qubo`.

### Standard AES S-box

The complete byte-for-byte AES S-box (including the `A2X` input basis map,
tower-field inversion, `X2S` output map, and affine constant \(0x63\)) now has
the exact solver-free upper bound

\[
\boxed{\mu(\operatorname{AES\_SBOX})\le 85}.
\]

This is a concrete reduction inside the recursive tower architecture.  The
untwisted isomorphism with its eight direct output equations uses 89
auxiliaries.  Exhausting all eight Frobenius-twisted field isomorphisms and
optimizing every invertible basis of the eight output equations gives:

\[
\begin{array}{c|rrrrrrrr}
\text{Frobenius power}&0&1&2&3&4&5&6&7\\ \hline
\text{internal auxiliaries}&73&72&69&72&73&72&69&72\\
\text{optimized output quotients}&13&16&16&16&13&16&16&16\\
\text{total}&86&88&85&88&86&88&85&88.
\end{array}
\]

Power two is checked in.  Its standard-to-tower and tower-to-S-box linear
maps, in the little-endian column convention of `aes_qubo.newbasis`, are

\[
\begin{aligned}
I_2={}&(15,74,07,9a,35,17,48,ff)_{16},\\
O_2={}&(2a,89,77,9f,b7,a6,f3,b6)_{16}.
\end{aligned}
\]

The chosen output-equation source masks are

\[
(08,09,14,22,29,40,46,a8)_{16}.
\]

Each equation needs two quotient bits, for 16 output quotients total.  The
remaining 69 auxiliaries are the tower atom outputs, checked-in local
witnesses, and eliminated-XOR quotients induced by \(I_2\).  The generator
uses no solver.  The offline optimizer uses a binary model only to select the
isomorphism and equivalent parity-equation basis.

Verification is independent of the discovery model: polynomial-field AES
inversion generates the canonical 256-entry table; all 256 intended lifted
traces have energy zero; all \(256^2=65{,}536\) semantic input/output pairs
are exhaustively checked against the eight output equations; and local atom
exactness plus the integer range/dominance lemma proves global
nonnegativity.  The inverse AES S-box follows from the same QUBO by swapping
the two eight-bit semantic blocks.

This is an exact upper bound, not a minimum proof.  It does not reduce the
bare tower-coordinate `modinv_gf2_8` upper bound of 63.

Implementation:
`compiler.gf2_circuit_qubo.aes_sbox_eliminated_xor_qubo` and
`scripts/optimize_aes_sbox_output_basis.py`.

#### Fused \(GF(2^2)\) product triangle

The possible six-to-five auxiliary fusion of the three local
\(GF(2^2)\) products

\[
(x,y,z)\longmapsto(xy,yz,zx)
\]

was tested directly.  Deleting any one of the six checked-in local witnesses
is coefficient-infeasible, and every one of the 63 nonzero linear
\(GF(2)\) quotients of those six witness functions is also exactly
coefficient-infeasible.  A nonlinear one-bit refinement of the correlated
witness pair remained unknown after 146 exact rational Farkas conflicts.
Therefore six remains the best known count for this fused triangle, but five
has not been ruled out globally.

#### General XOR--AND circuit compiler

Let an XAG have \(A\) AND registers.  Each AND input and each semantic output
is an affine XOR of primary inputs and earlier AND registers.  For every
distinct nontrivial affine support \(S\), define

\[
u_S=\sum_{i\in S}r_i-2q_S,\qquad
b(S)=\left\lceil\log_2(\lfloor |S|/2\rfloor+1)\right\rceil .
\]

The quotient \(q_S\) uses \(b(S)\) Boolean bits.  Add
\(u_S(u_S-1)\), substitute \(u_S\) into the standard AND penalty

\[
ab-2az-2bz+3z,
\]

and impose the output parity equations by squared integer equalities.  After
scaling the range penalties above half the absolute atom-polynomial bound,
the resulting QUBO is globally nonnegative and has exactly the XAG graph as
its projected zero set.  No SAT, LP, or ILP is used in compilation.

Without terminal-output alias savings, this gives the general bound

\[
m_{\rm QUBO}\le
A+
\sum_{\text{distinct AND-input supports }S} b(S)
+
\sum_{\text{output supports }T} b(T).
\]

In particular, because every support has size at most \(n+A\), an XAG gives
an \(O((A+o)\log(n+A))\)-auxiliary ideal QUBO for an \(n\)-input,
\(o\)-output Boolean function.  This is a bound in terms of the chosen
circuit; it is not a proved approximation ratio to the globally minimum
QUBO.  The reusable implementation is `compiler.xag_qubo`.

#### QUBO-aware circuit synthesis

Gate count is not the correct optimization objective.  A circuit should be
priced only after global QUBO compilation:

1. flatten every XOR/XNOR layer to linear equations over \(GF(2)\);
2. change each small equation system by an invertible Gaussian row basis;
3. represent each parity by an exact integer quotient;
4. canonicalize witness truth columns up to complementation and share
   identical columns across the complete circuit;
5. charge nonlinear atoms by their proved multi-output QUBO, not by a scalar
   AND expansion.

For a parity equation with support \(S\) and pivot \(p\in S\),

\[
  \sum_{i\in S\setminus\{p\}}x_i-x_p-2q=0
\]

is an exact integer identity.  `compiler.xor_basis_qubo` exhausts every
invertible row basis for systems of small rank and minimizes the number of
distinct quotient truth columns.  The search is exact for the supplied
equation system; it is not a claim that the resulting whole-circuit QUBO is
globally auxiliary-minimal.

`compiler.bilinear_xag_qubo` implements a coefficient-free circuit search for
bilinear maps.  For `mul_gf2_4`, SAT chooses rank-one products

\[
  \langle a,x\rangle\;\wedge\;\langle b,y\rangle
\]

and uses 64 Boolean XOR equations to match the complete multiplication tensor.
The model contains 828 Boolean variables for nine products.  A satisfying
decomposition is then compiled with integer identities only.  In the measured
sample:

- the recursive nine-product scalar XAG compiles to 29 auxiliaries;
- 20 unrestricted SAT decompositions compiled to 30--35 auxiliaries;
- quotient-guided SAT found a new scalar decomposition with 27 auxiliaries.

Thus multiplicative complexity alone is a poor proxy for QUBO width.

The stronger implementation is `compiler.mul2_network_qubo`.  It searches
networks of three exact two-output `MUL_GF2_2` atoms.  SAT chooses arbitrary
rank-two input projections and output embeddings, then matches the same
64-entry tensor.  The unbounded model has 780 Boolean variables, 1,758 CNF
clauses, and 196 native XOR clauses; the first network is normally found in
under one second.  No coefficient LP or ILP is present.

With the distinct input-quotient budget capped at four, ten networks were
found in 34.5 seconds.  Exact Gaussian output-basis optimization compiled
several independently discovered networks to 20 auxiliaries, matching the
recursive fused-atom construction.  One representative is

\[
\begin{array}{c|c|c}
L & R & \text{output masks}\\ \hline
(4,8)&(4,8)&(14,7)\\
(14,7)&(9,14)&(5,10)\\
(1,2)&(1,2)&(4,8).
\end{array}
\]

Its direct positive parity trace initially scores 21 columns, but exhaustive
Gaussian basis selection removes one output quotient and produces a verified
20-auxiliary integer QUBO.  A budget-three search remained unknown after the
bounded run.  Consequently the rigorous unrestricted bound is still

\[
  3\le \mu(\mathrm{MUL}_{GF(2^4)})\le20.
\]

This is nevertheless a practical constructive algorithm: SAT searches only
Boolean tensor/circuit structure, a cheap truth-column objective ranks
thousands of candidates, and coefficient generation is solver-free.  Beating
20 now has a sharply isolated target—find a three-atom network needing at most
three input quotient columns, share one of the twelve atom columns, or enlarge
the atom catalogue with a more efficient fused relation.

#### Tower-witness fusion experiment

Let \(p_0,\ldots,p_3\) be the first \(GF(2^4)\) product in the tower,
\(t_0,\ldots,t_3\) the input of the \(GF(2^4)\) inverse, and
\(v_0,\ldots,v_3\) its output.  These twelve Boolean functions are natural
candidate auxiliaries for fusing the recursive construction.

An exhaustive fixed-witness screen finds

\[
\boxed{\text{No subset of at most five literal tower signals exposes }
\operatorname{inv}_{GF(2^8)}.}
\]

For all
\[
\sum_{j=1}^{5}\binom{12}{j}=1585
\]
subsets, Gurobi reports that the 256 valid lifted moment rows force at least
one complete invalid semantic fiber to have zero energy.  These are completed
LP infeasibility results, not timeouts; exact rational Farkas reconstruction
is still required before treating the entire catalogue as a theorem.
At width six, 632 of 924 literal subsets survive that first fiber test; the
first eight lowest-\(GF(2)\)-nullity candidates were globally infeasible
after 512--1024 generated lifted-row cuts.

The known 21-monomial quadratic ANF bit that breaks all 78 octahedral trades
does not repair this family: every combination of that bit with one through
five tower signals also fails the invalid-fiber test.  A compact lift must
therefore use more global functions of the claimed input/output relation,
rather than merely retaining a few recursive circuit wires.

Implementation:
`scripts/search_modinv_gf2_8_tower_witnesses.py`.

The complete twelve-signal tower state also fails a stronger local exposure
system containing all 256 chosen witnesses, their one-bit auxiliary
neighborhoods, and one sampled false output per input.  The 19 hidden witness
functions from the nine \(GF(2^2)\) gadgets and the \(GF(2^4)\) inverse have
now been reconstructed explicitly.  Their union with the twelve state bits
gives a natural 31-auxiliary family, but that family is likewise LP
infeasible on the same local row system.  Adding the 21-monomial trade-ANF bit
as a fixed thirty-second function remains infeasible.

A stronger \(31+1\) experiment lets CaDiCaL choose the thirty-second truth
column freely on the 256 valid inverse pairs.  Exact rational Farkas rays are
compiled into partial clauses; a secondary normalized ray LP handles
multidimensional Farkas cones, after which every chosen extreme ray is
verified over rational moments.  The current checkpoint contains 42 such
clauses, typically involving 47--49 truth values, and remains unknown.  Thus
there is not yet a 32-auxiliary construction or a 32-auxiliary lower bound.

Implementation and checkpoint:
`compiler.scalable_permutation_exposure_qubo`,
`scripts/search_modinv_gf2_8_tower31_refinement.py`, and
`research_results/atom_qubo/modinv-gf2-8-tower31-plus-one-local-refinement.json`.

#### Unrestricted semantic refinement

A second direct search fixes five literal tower signals and lets SAT choose a
sixth auxiliary bit freely on all 256 valid input/output pairs.  All 78
octahedral constraints are compiled before coefficient checks.  Continuous
infeasibility is converted into exact rational Farkas clauses over only the
implicated phase choices.

The first ten-minute width-six calibration checked 68 labelings and learned
67 exact conflicts.  The clauses remain broad: their choice widths range from
103 to 122, with mean 111.5.  An ANF-seeded continuation learned 35 further
conflicts with essentially the same mean width, 111.3.  No construction or
UNSAT result was obtained.

At width seven, using six literal tower signals plus one unrestricted semantic
phase, a ten-minute calibration checked 46 labelings and learned 45 exact
conflicts.  Their widths range from 110 to 130, with mean 118.6.  Again the
result is unknown.  These runs show that unrestricted semantic synthesis is
practical at 16 semantic variables, but generic full-dimensional IIS
certificates are too wide to drive SAT rapidly.

A randomized rank-\(D-1\) Gaussian seed exposed a separate failure mechanism.
The seed retained the known one-bit trade solution \(s\); on every valid
witness it satisfies

\[
x_0s=x_1s.
\]

Consequently its unique quadratic normal is
\(x_1s-x_0s\), which has both positive and negative Boolean values.  Random
extra color coordinates cannot repair this inherited null direction.  Future
Gaussian seeds must distribute the 78 nonzero trade syndromes across
coordinates rather than placing the entire trade system in one coordinate.

A distributed seed generator now starts from random six-bit colors and repairs
the expected \(78/64\) zero-syndrome trades locally.  Its first coloring has
full rational witness rank 254.  Ten exact Gaussian/SAT iterations, using two
independent full-rank basis clauses per iteration, all remained at rank 254;
no rank-253 facet candidate was reached.  This removes the inherited-null
pathology but exposes the dual problem: ordinary basis blocking is too weak to
drive a generic full-rank coloring onto the determinant-zero hypersurface.
The next construction layer therefore needs a direct rank-deficiency encoding
or a sparse signed-circuit generator, rather than more whole-basis clauses.

#### Finite-field rank-deficiency SAT

The direct rank condition is now encoded explicitly over \(GF(2)\).  SAT
chooses both a six-bit color \(z(r)\) for every valid semantic row and a
nonzero modular quadratic normal \(q\), subject to

\[
W(z)q=0\pmod2.
\]

Conditional moment terms are Tseitin-encoded products, while every row
equation and trade syndrome is a native CryptoMiniSat XOR constraint.  A
rationally singular integer matrix must be singular modulo every prime, so
this is a sound necessary filter for rational facet synthesis.  It is not a
lower-bound proof by itself: modular singularity can be a false positive.

For `modinv_gf2_8` at six auxiliaries the resulting model has 24,698 SAT
variables and about 66,300 clauses.  Ten unanchored candidates took 58 seconds
and reached rational rank 241.  With eight distributed-seed anchors the search
reached rank 252.  With ten anchors it reached the target

\[
\operatorname{rank}_{\mathbb Q}W=253
\]

on iteration two.  The unique integer normal was checked exactly in both
orientations and rejected, producing a sound sign clause.  An independent
global exposure check rejected the retained coloring after 513 cuts.  The
30-candidate run completed in 229 seconds.

Thus no six-auxiliary construction has yet been found, but finite-field SAT
reaches the determinant boundary directly and dramatically faster than
whole-basis Gaussian blocking.  The next refinement is to learn modular
normal/sign information from rejected rank-253 candidates rather than merely
blocking their 253-row rational basis.

That refinement exposed two distinct modular artifacts.  The first
rank-253 normal factors as

\[
  (1-z_5)L(x,z_0,\ldots,z_4),
\]

so every one of the \(2^{16}\) semantic fibers has a spurious zero at
\(z_5=1\).  A targeted repair that froze \(z_0,\ldots,z_4\) and resynthesized
only \(z_5\) reached rank 253 again in 7.1 seconds, but its normal was

\[
  x_8(z_5-x_0),
\]

another product of affine forms.  Neither orientation is nonnegative.

These are now excluded as one algebraic class.  Over \(GF(2)\), the
alternating matrix \(A\) of the quadratic part of a product of two affine
forms has rank at most two.  The SAT model can require
\(\operatorname{rank}A\ge4\) without Gaussian elimination by asserting that
at least one four-index Pfaffian is nonzero:

\[
 A_{ij}A_{kl}\oplus A_{ik}A_{jl}\oplus A_{il}A_{jk}=1.
\]

All \(\binom{22}{4}=7{,}315\) tests are compiled as native XOR/Tseitin
constraints.  The strengthened model has 61,405 SAT variables and about
148,000 clauses.  It still generates candidates quickly, but the initial
candidates are rationally full rank, showing that characteristic-two
singularity alone has reached its information limit.

A dual-field layer is therefore available.  It introduces an independent
nonzero ternary normal and enforces

\[
  W(z)q_2=0\pmod2,\qquad W(z)q_3=0\pmod3
\]

on the same Boolean witness coloring.  The mod-3 equations are pure CNF
ternary accumulator networks, so coefficient generation remains SAT-only.
Rational rank and global nonnegativity are still exact acceptance checks;
dual-field singularity is a much stronger necessary filter, not a proof of
rational singularity.

On the \(z_4,z_5\)-repair neighborhood, the first dual-field candidate arrived
in 8.6 seconds at rational rank 253.  Its unique rational normal was the
nonnegative but useless atom \(z_4z_5\): all semantic fibers can set
\(z_4=0\).  Exact field ranks explain how it escaped the first filter:

\[
 \operatorname{rank}_{\mathbb Q}W=253,\qquad
 \operatorname{rank}_{GF(3)}W=253,\qquad
 \operatorname{rank}_{GF(2)}W=213.
\]

The selected \(GF(2)\) rank-four normal was therefore unrelated to the unique
rational normal.  The Pfaffian-rank condition is now available over \(GF(3)\)
as well.  Its ternary multiplication/addition network raises the direct model
to 225,511 SAT variables and about 1.47 million clauses.  The first candidate
took 18.3 seconds and had rational rank 214 rather than a trivial
rank-253 normal.

That rank-214 face has a remarkably sparse 40-dimensional \(GF(3)\)
nullspace: an RREF basis has supports only one through four.  These vectors
can be compiled back into SAT as exact modular-nullspace cuts requiring each
normal to evaluate nonzero on at least one witness.  The complete
support-one layer is simply the 254 clauses requiring every lifted moment
column to occur.  After that, sampled support-two column-alias cuts improved
the rational rank

\[
 214\longrightarrow216\longrightarrow221
\]

in roughly 20--27 seconds per candidate.  Rank is not monotone under arbitrary
additional cuts—SAT can move to a different face—but this is the first
coefficient-free CEGAR layer that demonstrably raises the rank of
`modinv_gf2_8` witness faces.  No six-auxiliary QUBO has yet passed exact
global exposure.

A branch-selectable refinement then tested all three remaining support-two
aliases of the rank-221 face independently.  Two descendants had ranks 219
and 218, while the third timed out, so rank 221 remains the incumbent.  A
literal counterexample row can destroy a chosen identity such as
\(x_1z_5=x_{12}z_5\) without compiling its global disjunction.  The first such
repair returned another rank-221 face, but with six replacement two-term
aliases; forcing five counterexample rows simultaneously timed out.  This
shows that the current plateau is an alias-replacement phenomenon rather than
failure to target individual null vectors.  The search driver now supports
deterministic per-source nullspace slices and fixed row/coordinate labels for
continued branching.

The replacement pattern admits a stronger bulk formulation.  For every
auxiliary coordinate \(z_j\) and semantic pair \(x_i,x_k\), the SAT model can
require a valid witness with \(z_j=1\) and \(x_i\ne x_k\); it similarly requires
\(z_j=1\) in both halves of every semantic coordinate.  These 816 long clauses
exclude the complete families

\[
 x_i z_j=x_k z_j,\qquad z_j=x_i z_j
\]

without enumerating nullspace vectors.  The first bulk-separated face again
had rank 221, but its shortest \(GF(3)\) null vector moved from several
semantic aliases to the single auxiliary absorption
\(z_5=z_1z_5\).  Adding all 30 ordered auxiliary-separation conditions
\(z_j=1,z_k=0\) removes that last support-two family in principle, but the
strengthened 235,257-variable SAT instance timed out after 150 seconds.  Thus
the family compiler is a structural advance, not yet a rank or construction
improvement.

Implementation:
`compiler.finite_field_rank_qubo` and
`scripts/search_modinv_gf2_8_finite_field_rank.py`.

Implementation:
`scripts/search_modinv_gf2_8_semantic_refinement.py` and
`scripts/search_modinv_gf2_8_gaussian.py`.

## General arbitrary-Boolean fallback

The certified SAT atom engine selects sums of globally nonnegative integer
quadratic atoms.  Every reported SAT result is already an exact QUBO and
requires no coefficient LP.  Its local catalogue is not complete beyond four
lifted variables, so catalogue-UNSAT is not a global lower bound there.

For arbitrary structured relations, a reduced BDD or finite-state transducer
gives a direct path/state QUBO whose size follows the BDD/state graph and may
be exponential for an unstructured truth table.  There is currently no honest
polynomial-size, globally minimal formula for every Boolean relation.

The practical order is:

1. use a formula in this catalogue;
2. use stationary or phase-refined potential tiles;
3. use the compact atom SAT compiler at a generous width;
4. descend in width with octahedral trades and exact signed-circuit clauses;
5. reserve coefficient LP/Farkas separation for candidates not decided by
   the LP-free layers.
