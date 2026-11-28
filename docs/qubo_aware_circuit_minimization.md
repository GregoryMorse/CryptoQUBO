# QUBO-aware Boolean circuit minimization

## The useful core of the idea

For an ideal relation QUBO, nonnegative penalties compose by addition:

\[
  Z(Q_1+\cdots+Q_t)=Z(Q_1)\cap\cdots\cap Z(Q_t).
\]

This makes the outer conjunction of a CNF genuinely free once each clause has
an exact nonnegative penalty.  A clause of width \(r\) is violated at one
Boolean-cube vertex, so its violation indicator is a positive monomial after
complementing literals.  The optimal auxiliary count for this monomial is

\[
  \left\lceil\log_2 r\right\rceil-1.
\]

This is a matching upper and lower bound, not only a construction.

The DNF statement needs a qualification.  If the product terms are disjoint,
their OR is their arithmetic sum, and

\[
  1-\sum_i T_i
\]

is an exact nonnegative penalty for the union.  Each negative monomial
\(-T_i\) has a one-auxiliary quadratization.  Ordinary minimized DNF terms may
overlap; then OR is not arithmetic addition and the outer OR is not free.
Disjoint-SOP synthesis, selectors, or inclusion-exclusion must account for
the overlap.

Parity has a related quotient construction.  After choosing a pivot, an XOR
equation of total support \(r\) can be written as a signed integer sum equal
to \(2q\).  Its direct binary quotient uses
\(\lfloor\log_2(r-1)\rfloor\) auxiliary bits.  Complements and XNOR change no
physical variable count.

Crucially, the quotient bits need not remain anonymous quadratization
variables. They are ordinary reusable circuit signals. For a full adder,

\[
  a+b+c = s + 2c_{\mathrm{out}},
\]

so one XOR atom exposes both parity and carry. If \(s\) and
\(c_{\mathrm{out}}\) are semantic outputs, the squared equation is already
an exact zero-auxiliary QUBO for the full-adder relation. If the carry is
internal, it costs one physical truth column, but there is no second local
XOR auxiliary. This avoids building a carry cone and then allocating a
duplicate parity-quotient bit.

## Why ordinary gate count is the wrong objective

A QUBO compiler should minimize physical truth columns, not the sum of local
gate prices.  Several effects make the local sum an overestimate:

- a terminal gate output can alias a semantic output;
- identical auxiliary truth columns, including complements, share one bit;
- two gates can share quotient bits or a Hamming-count state;
- an invertible GF(2) change of equation basis can reduce all parity costs;
- coefficients from separately compiled penalties can cancel;
- one fused nonnegative quadratic atom can replace several gates.

The appropriate lexicographic objective is therefore

1. number of distinct non-semantic truth columns;
2. maximum absolute coefficient after compilation;
3. number of nonzero quadratic terms.

The quick objective used while synthesizing a circuit can estimate the latter
two metrics, but every retained candidate must be compiled and scored exactly.

## Exact small-cone optimizer

For small Boolean cones, exact synthesis can be expressed as SAT, SMT, CP-SAT,
or MILP:

1. Allocate a bounded number of topologically ordered gate slots.
2. Let each slot choose an operation, fan-in, complemented inputs, and earlier
   results.
3. Evaluate candidate gates as truth-table bitsets, respecting don't-care
   rows of a relation.
4. Canonicalize a truth column with its complement.
5. Associate every gate implementation with the set of output and quotient
   columns required by its exact QUBO atom.
6. Minimize the cardinality of the union of these column sets.
7. Compile the selected network and use its exact QUBO metrics as the
   secondary objective.
8. Prove a local optimum by showing the next smaller auxiliary budget UNSAT.

For larger circuits, exact synthesis should be applied to small cones inside
an equivalence-preserving rewrite loop.  E-graph saturation, cut-based
technology mapping, resubstitution, affine-basis changes, and simulated
annealing can all use the same QUBO-aware cost.

## Seeded monomial-DAG rewriting

`compiler.monomial_dag_rewriting` implements the scalable upper-bound route
that complements exact small-cone synthesis:

1. Espresso supplies SOP covers and a Möbius transform supplies ANF covers.
2. Pairwise monomial intersections propose algebraic divisors.
3. Recursive distributive factoring constructs arbitrary-depth AND/OR/XOR
   DAGs.
4. Structural hashing shares identical sub-DAGs across all output bits.
5. Bit-packed truth signatures compare every implicit XOR quotient bit with
   every existing DAG signal, including complements. A match exposes the
   quotient, rewires its consumers, prunes the duplicate cone, and
   topologically rebuilds the circuit.
6. Every completed circuit is exhaustively checked on its care set and then
   compiled by `generalized_gate_qubo`.
7. Candidates are ordered lexicographically by physical auxiliaries, maximum
   coefficient, quadratic couplings, and gate count.

Power-of-two modular squaring also has an arithmetic seed. A Wallace carry-
save tree consumes diagonal bits and doubled off-diagonal products, followed
by one truncated ripple addition. This guarantees an `O(b**2)` circuit even
when SOP/ANF covers begin growing exponentially. Its half and full adders now
use exposed XOR quotients rather than separate carry logic. The selected
exact circuits currently give:

| modulus | input/output bits | auxiliaries | max coefficient | quadratic terms |
|---:|---:|---:|---:|---:|
| 64 | 6 | 12 | 7 | 49 |
| 128 | 7 | 22 | 7 | 96 |
| 256 | 8 | 30 | 7 | 131 |
| 512 | 9 | 41 | 7 | 179 |
| 1024 | 10 | 52 | 7 | 227 |

At 64 the monomial rewrite is two variables smaller than the arithmetic seed;
from 128 onward the quotient-aware arithmetic seed wins. These are complete
map QUBOs for \(x \mapsto x^2 \bmod 2^b\), not claims of global minimality.

## Arithmetic relation tile library

`compiler.arithmetic_relation_tiles` treats arithmetic relations as fused
technology-mapping atoms rather than Boolean gate networks. Four parameterized
families are immediately useful:

1. A population counter

   \[
     \sum_{i=1}^{r}x_i=\sum_j2^j s_j
   \]

   is one equality square with zero local auxiliaries. The full adder is only
   the \(3:2\) instance.

2. A weighted, multi-column compressor

   \[
     \sum_i w_i x_i=\sum_j2^j s_j
   \]

   is likewise one zero-auxiliary atom. Larger blocks trade fewer intermediate
   wires for larger coefficients and denser couplings.

3. If \(L\) is any integer affine form and \(c,d\) are Boolean, then

   \[
     2L^2+(2c+2d-1)L+cd
   \]

   is nonnegative and vanishes exactly when \(L+cd=0\). Consequently

   \[
     ab+\sum_i x_i=\sum_j2^j s_j
   \]

   fuses one partial product and an arbitrary population compressor with zero
   local auxiliaries. With \(t\) products, witness \(t-1\) of them and absorb
   the final product in the same atom; arbitrary additional input bits and
   binary counter outputs do not increase this local auxiliary count.

4. A modular counter can use a one-hot residue and binary quotient:

   \[
     \sum_i x_i=\sum_{r=0}^{m-1}rR_r+
       m\sum_j2^j q_j,\qquad \sum_rR_r=1.
   \]

   The sum of these two equality squares is exact and zero-auxiliary, although
   the one-hot residue wires make it most attractive for small moduli.

These atoms prove that a Boolean-gate network is often the wrong granularity.
The existing complete \(2\times k\) multiplication tile uses \(2k-3\)
auxiliaries instead of the schoolbook construction's \(2k-1\), while keeping
its maximum coefficient at 25 through at least \(k=32\). The exact
\(3\times3\) learned-codebook tile uses five auxiliaries instead of eight,
with maximum coefficient 312. This
beats schoolbook at those widths, but a general \(n\times n\) improvement
still requires a global mapper that accounts for tile output wires,
coefficient growth, and coupling density.

The generated compact inventory is
`research_results/arithmetic_relation_tiles/catalog.md`.

### Windowed arithmetic-circuit mapping

Multiplication and squaring can now be optimized as circuit-partition
problems before any QUBO search. A window spanning columns \([s,t)\) enforces
one weighted relation

\[
  C_s+\sum_{s\leq i+j<t}2^{i+j-s}a_i b_j
  =\sum_{s\leq k<t}2^{k-s}y_k+2^{t-s}C_t.
\]

One unit-weight product in each window is absorbed by the product-balance
atom. The only global state crossing a cut is the binary carry \(C_t\).
Consequently the mapper can enumerate cut positions, compute exact carry
widths, construct the QUBO directly, and rank the resulting circuits. It does
not solve for QUBO coefficients.

The current exact circuit search gives:

| relation | window starts | auxiliaries | schoolbook aux | max coefficient | quadratic terms |
|:---|:---|---:|---:|---:|---:|
| \(3\times3\) multiplication | 1, 2 | 7 | 8 | 192 | 94 |
| \(4\times4\) multiplication | 1, 2 | 14 | 15 | 3072 | 257 |
| 6-bit squaring | 2, 3, 4, 10 | 14 | 15 | 12291 | 293 |

For six-bit squaring, every one of the 256 possible column-window partitions
was scored. The selected circuit has the same 14-auxiliary count as the prior
window-composition witness, but its maximum coefficient is about ten times
smaller than that witness's 124061. The construction is algebraic and
solver-free; exhaustive projection tests cover the complete 3-by-3
multiplication relation, while constructive zero-energy witnesses cover all
4-by-4 products and all six-bit squares.

The reusable search is implemented in
`compiler.arithmetic_circuit_synthesis.py`; its generated Pareto frontiers
are in
`research_results/arithmetic_relation_circuits/window_search.json`.

### Greedy carry-aware macro mining

The next mapper layer treats an arbitrary subset of the partial-product
array as a local circuit relation:

\[
 C_s+\sum_{(i,j)\in S}2^{i+j-s}a_i b_j
 =Y_{s:t}+2^{t-s}C_t.
\]

`compiler.multiplication_window_qubo.py` constructs this finite relation for
any product subset \(S\), column interval, and binary carry interface. It
also enumerates structural candidate signals—partial products, internal
carry bits, and carry thresholds. This permits a cheap greedy loop:

1. enumerate and rank local circuit coordinates without coefficients;
2. reject codebooks using coefficient-free moment-trade obstructions;
3. run a small exact exposure only for the surviving local macro;
4. install every verified macro in the technology library;
5. cover a larger partial-product array with compatible macros and shared
   carry wires.

The first mined certificate is the low two-column corner

\[
 a_0b_0+2(a_0b_1+a_1b_0)=y_0+2y_1+4C_2.
\]

It uses one local witness, \(a_0b_1\), instead of the two witnesses required
by the generic product-balance construction. Its maximum coefficient is
eight, and its complete 8-variable lifted cube was checked exhaustively.
When substituted into the present complete 3-by-4 circuit it ties the generic
mapping on auxiliaries and maximum coefficient but adds two quadratic terms
(158 instead of 156), so the lexicographic mapper correctly retains the
generic version there. The macro remains useful as a library atom for covers
where its local coefficient or witness saving is not masked elsewhere.

The next successful macro covers the complete 3-by-3 low corner through
column two:

\[
 a_0b_0+2(a_0b_1+a_1b_0)
 +4(a_0b_2+a_1b_1+a_2b_0)
 =Y_{0:3}+8C_3.
\]

It uses the four signals \(a_0b_1,a_0b_2,a_1b_1,a_2b_0\), versus five
witnesses for a single generic product-balance atom, and has maximum
coefficient 256. Its complete \(2^{15}\)-row lifted cube is verified. This
does not yet lower the assembled 3-by-4 count: splitting off the least
significant product lets the existing window mapper absorb two products
across two atoms as well. It is nevertheless a certified additional rewrite
choice, and demonstrates that the miner can recover nontrivial multi-column
macros automatically.

For full 3-by-4 multiplication, the current constructive window circuit uses
10 auxiliaries rather than the schoolbook 11, with maximum coefficient 768.
The eight ordinary serial-carry bits alone are not exposable. They also miss
53 of the relation's 727 coefficient-free trade obstructions and require at
least five extra signals from the present cheap circuit library. In contrast,
the global obstruction cover has eight-signal alternatives using nonlinear
carry thresholds and partial products; the first twelve such minimum covers
were exactly excluded. Two bounded tranches of the nine-auxiliary search
(eight layered carry coordinates plus one unrestricted learned refinement)
accumulated 132 exact conflicts without finding a certificate; this remains
unknown rather than infeasible. For the middle two-column carry-aware macro,
all 256 subsets of up to four signals from its complete nine-signal structural
library are infeasible, so its generic five-witness construction cannot be
improved within that library.

### Coefficient-free circuit-codebook search

`compiler.trade_circuit_cover` keeps coefficient synthesis out of the inner
loop.  It enumerates cheap reusable Boolean signals (literal cubes, parity,
threshold, and exact-count gates), computes which octahedral trade
obstructions each truth column breaks, and solves only a weighted set-cover
problem.  Signal count is optimized exactly; a fast
cardinality-preserving replacement pass then reduces circuit rewrite cost.  A
surviving cover is a candidate auxiliary codebook; only that shortlist is
passed to an exact exposure compiler.

For 3-by-3 multiplication, the initial library proves a minimum four-column
cover of all 130 coefficient-free trades in about 2.5 seconds. The four
signals are small
literal/symmetric circuits.  This does **not** yet prove that a four-auxiliary
QUBO exists, because the trade layer is necessary rather than sufficient, but
it replaces broad fixed-QUBO enumeration with one sharply focused candidate.
The reproducible search is
`scripts/search_mul3_trade_circuit_cover.py`.

The same circuit library is even sharper for six-bit squaring: it proves that
three signals cover all 31 coefficient-free trades, selecting
`~x2 & ~x5`, `~x1 & ~x2`, and `x2 & ~x3 & x4` in under one second. This is
consistent with the weak trade lower bound, but the final global exposure
check rejects this particular three-signal codebook. Exact cover blocking now
generates eight distinct minimum three-signal alternatives for focused
certification. The compact shortlist is
`research_results/binary_square/width6-trade-circuit-cover.json`; the first
rejection certificate is
`research_results/binary_square/width6-trade-circuit-cover-certificate.json`.

Final exposure is deliberately applied only to these circuit-selected
shortlists. The four-signal 3-by-3 cover has now been proved infeasible as a
global quadratic exposure, demonstrating why trade coverage is a powerful
filter but not a sufficient certificate.

The rewrite search is deliberately seeded. Direct MaxSAT topology synthesis
must choose every gate, edge, polarity, and codeword simultaneously and has
already shown a sharp scaling cliff. Rewriting starts from a valid circuit
and searches only equivalence-preserving factorizations.

## CRT-scaled auxiliary budgets

For a global target of

`scale * B * log2(B)`

auxiliaries, a coprime modulus `p` contributing `log2(p)` CRT bits receives
the fractional local allowance

`scale * log2(B) * log2(p)`.

`sat_qubo.crt_budget` implements independent ceiling and balanced largest-
remainder allocation. With `b = Theta(log B)`-bit moduli, a quadratic local
construction costs `O(b**2)` and `B/b` such blocks cost `O(B log B)` in total.
Domain predicates and residue adapters must be reserved from the same local
allowance; the circuit-rewriting CLI reports those amounts separately.

## What can and cannot be globally optimal

The logarithmic construction is globally optimal for one positive monomial,
so an isolated CNF clause cannot be improved in auxiliary count.  A circuit
that is optimal under the generalized-gate compilation rules is also a valid
and valuable optimum *within that construction class*.

It is not automatically a globally minimum QUBO for the whole relation.
Existential QUBO auxiliaries are labels of satisfying rows and need not be
gate values on the rest of the Boolean cube.  A direct exposure can therefore
fuse a whole circuit or use a dense witness function that no cheap local gate
network computes.  Global optimality still requires a direct lower bound,
such as a moment-trade obstruction or an exhaustive auxiliary-width search.

Thus circuit synthesis supplies structured, scalable upper bounds; direct
QUBO synthesis supplies the final comparison and lower-bound certificate.

There is also no universal logarithmic theorem for every symmetric Boolean
function. Positive monomials and parity-like count predicates have unusually
compact encodings, whereas the best general symmetric-function results use
sublinear, rather than logarithmic, auxiliary counts. A tower of symmetric
gates is therefore an excellent search library, but is not by itself a
universal optimality proof.

## Relevance to binary squaring

For \(x^2=y\), the first structured experiment should use gates over:

- visible input and output bits;
- doubled off-diagonal partial products;
- column totals;
- carry bits and carry thresholds;
- exact-\(k\), threshold, parity, and complemented variants.

The width-four and width-five optimum codebooks are the calibration cases.
If a QUBO-aware circuit recovers their one- and two-auxiliary counts, the
selected gates give a plausible recurrence to test at width six.  If it
cannot, that is evidence that the direct witnesses exploit global exposure
rather than a local circuit trace.

## Relation to Lambert and Porumbel (2026)

“Polynomial Optimization by Quadratization and Convexification” formalizes
tree/DAG decompositions of polynomial monomials, shares repeated intermediate
monomials, and combines several quadratization schemes to strengthen an SDP
and convex branch-and-bound relaxation.  Its balanced two-by-two
decomposition and shared-submonomial bookkeeping are useful baselines for a
technology mapper.

It does not solve the QUBO-aware circuit problem above.  It retains explicit
QCQP equalities \(z_E=z_Az_B\), does not construct an unconstrained ideal
nonnegative QUBO, and deliberately adds multiple decompositions to improve
relaxation strength even when this increases formulation size.  Its main
value here is decomposition and relaxation machinery, not a minimum-
auxiliary theorem.

## Primary references

- E. Boros, Y. Crama, and E. Rodríguez-Heck, “Quadratizations of symmetric
  pseudo-Boolean functions: sub-linear bounds on the number of auxiliary
  variables,” ISAIM 2018.
- M. Soeken, “Determining the Multiplicative Complexity of Boolean Functions
  using SAT,” 2020.
- M. Anthony, E. Boros, Y. Crama, and A. Gruber, “Quadratization of Symmetric
  Pseudo-Boolean Functions,” 2016.
- A. Lambert and D. Porumbel, “Polynomial Optimization by Quadratization and
  Convexification,” 2026.
