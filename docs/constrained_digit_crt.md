# Constrained digit coordinates in CRT QUBOs

## Decoder model

A general operand encoding is a polynomial-time decoder

`D : {0,1}^m -> Z_n union {invalid}`.

For `xy=k mod n`, a standalone existential ideal QUBO must be nonnegative on
valid rows, have a zero in every required semantic fiber, and have a positive
gap on every invalid relation row—including illegal codewords.  If a global
automaton penalty is shared by all CRT leaves, a leaf may instead give illegal
codewords zero energy, provided the leaf remains globally nonnegative.  The
automaton then supplies the missing positive gap once rather than once per
leaf.

This formalizes the sense in which digit constraints can be “built in.”  They
are part of the total Hamiltonian, but need not be duplicated inside every
modular leaf.

## Which familiar encodings are already radices?

When digit bits are independent, the common signed-digit maps expand to
ordinary additive Boolean radices:

`Booth4(b0,b1,b2) = b0+b1-2*b2`

`Booth8(b0,b1,b2,b3) = b0+b1+2*b2-4*b3`

`NAF(positive,negative) = positive-negative`.

Carry-save is two or more repeated binary-weight streams.  Modulo `p`, a
negative weight is simply its residue `p-w`.  Hence arbitrary modular radix
enumeration already contains the unconstrained versions of Booth, NAF, and
carry-save.  Their value is as highly structured candidate families, not as a
larger decoder class.

Canonical Booth overlap, NAF adjacency, Zeckendorf no-adjacent-ones, digit
range restrictions, and genuinely nonlinear maps such as Gray decoding are
outside the free-radix model.  They are naturally represented by a weighted
finite-state transducer or a constrained codebook.

## Compatibility with the first CRT reduction

For a signed-digit expansion

`X = sum_i d_i B^i`,

the projection to every CRT modulus is immediate:

`X mod p = sum_i (B^i mod p) d_i mod p`.

Dual-rail or one-hot digit variables therefore feed each prime projection
without first converting back to binary.  Booth uses `B=4` or `8`, NAF uses
`B=2`, and carry-save contributes several streams with the same place weights.
Encoding and decoding the complete integer remain linear-time for fixed digit
alphabet and a constant-state automaton.

There are nevertheless three different composition costs:

1. A leaf written directly on all shared global digits needs no explicit
   residue adapter, but is a wide relation and may accumulate dense couplings
   or large fanout across primes.
2. A compact, independently chosen codebook at each prime needs a consistency
   adapter between the global digits and the leaf code.
3. A blocked/hierarchical reduction keeps both interfaces local.  The global
   digit automaton is enforced once, blocks are reduced through bounded-fanin
   modular adders, and compact catalog leaves terminate the tree.

The third route is the most plausible hardware construction.  Signed digits
can reduce carry range and permit balanced residues, while carry-save delays
propagation.  They do not alone prove bounded assembled coefficients: shared
variables can still collect fields/couplers from many leaves.  Fanout trees,
variable ports, or block duplication are still needed for a constant hardware
coefficient bound.

## p=23 discriminator results

The reproducible probes are in
`research_results/maxq2_tournament/p23_digit_coordinate_probes_20260813/`
and `p23_shared_automaton_leaf_20260813/`.

- Canonical binary, Gray, Booth-4, Booth-8, NAF, and corrected Zeckendorf
  charts are max-|Q|=2 infeasible even when legality is enforced globally.
- Redundant total Booth/NAF/carry-save models remain unresolved, but their
  decoders are exactly additive radices.
- Thirteen symmetric and 41 asymmetric fixed Booth-8 transversals were Q2
  relaxation-infeasible.  These restricted negatives do not decide its full
  redundant fibers.

The next useful abstraction is therefore a paired weighted-automaton search:
choose the accepted left/right languages and their additive weights jointly
with the quadratic separator, while charging automaton state only once at the
global CRT interface.  This is meaningfully broader than radix enumeration
and smaller than searching arbitrary nonlinear truth-table permutations.

## Bounded automaton-coordinate experiment

`scripts/search_dfa_constrained_radix_leaf.py` exhausts every distinct binary
DFA language through a requested state count.  `scripts/search_weighted_transducer_leaf.py`
exhausts signed weighted transducers and quotients syntactically different
machines by their complete residue-decoder table.  A shared legality machine
is paid once at the factor interface; it is not counted as a separate
auxiliary in every CRT leaf.

The small-prime controls found genuinely non-additive two-state coordinates
at `p=11`: four code bits on each side, max-|Q|=2, no leaf auxiliary, and
decoder tables that are not representable by additive radices.  The exact
`p=13` asymmetric census covered 160,000 decoder pairs and found 22 verified
max-|Q|=2 leaves.  Four of those pair one genuinely non-additive coordinate
with one additive coordinate.  Thus the search recovers both familiar and
genuinely state-dependent coordinates.

The most useful `p=13` winner has an unexpectedly simple closed form.  For a
`w`-bit unsigned code word, read as an integer, its two operand decoders are

```
A_w(x) = 0                    if x = 0
         3*x - 2^w (mod p)    otherwise,

B_w(y) = 2*(y mod 2) - y (mod p).
```

The first is a *punctured affine radix*: an affine decoder on every nonzero
word with only the zero word pinned back to residue zero.  The second is a
signed parity recoding with weights `(1,-2,-4,...)`.  Both are implemented by
constant-state transducers, cover every residue for the tested odd primes,
and have linear-time encode/decode interfaces.  Consequently this coordinate
family is directly usable by a CRT reduction; the unresolved question is the
existence of a uniform bounded quadratic separator, not decoder complexity.

Literal coefficient transfer does not suffice.  At `p=23`, both orientations
of the `p=13` machine are continuous-relaxation or bounded-integer infeasible.
For three fixed five-bit basis families (binary, the production `p=23`
radices, and the signed-recoding bases), every one of the 529 left/right
punctured-offset pairs is also exactly infeasible at max-|Q|=2.  These fast
negatives isolate the missing freedom in the basis/grammar jointly; they do
not refute punctured-affine coordinates at expanded width.

For `p=23`, recoding the production five-bit radices with every distinct
one- or two-state transducer having emissions in `{-2,-1,0,1,2}` produced 80
left and 90 right decoder tables.  All 7,200 pairs are now decided at
max-|Q|=2: 6,954 by continuous relaxation, 238 by the bounded integer model,
and the final eight by exact IIS-core Benders closure.  None is feasible.
This is an exact negative for that finite fixed-weight transducer family, not
for arbitrary automata, larger code widths, free positional weights, or one
shared state/auxiliary coordinate.  The current joint Logic-Benders search
therefore chooses the positional weights and quadratic separator together for
the asymmetric `A_w/B_w` grammar, while the finite census enumerates complete
expanded radices and punctured offsets.  A verified family at every width
would provide the desired `O(log p)`-variable leaf; the small-prime results
alone are not yet such a theorem.

## Compact additive leaf state and the doubling-band experiment

The auxiliary-allowed bounded catalog now contains an exhaustively verified
target-one leaf at modulus 23:

```
L = (1,6,12,1,1,1,1)
R = (1,2,3,6,11)
radix variables = 12, local state bits = 1, max |Q| = 2
```

Both radices sum to 23 and are ordinary additive coordinates, so the existing
CRT residue reducers can feed the leaf directly.  The final bit is an
existential leaf state, not a zero-weight radix coordinate.  The QUBO has the
unique form `A(z)+s*B(z)`, where `B` is affine with coefficients bounded by
two.  On the stored zero witnesses its sign strictly chooses the minimizing
state, giving a genuine two-chart hinge rather than an affine Boolean label.

The CRT compiler accepts an explicit alternate leaf catalog through
`get_crt_factoring_qubo(..., leaf_cache_path=...)`.  This keeps the default
variable-first catalog unchanged while permitting end-to-end compilation of
the max-Q2 auxiliary catalog.  Direct compilation of the modulus-23 leaf
introduces exactly one local substitution and retains leaf coefficients in
`[-2,2]`; adapter accumulation remains a separate hardware metric.

There is a falsifiable linear-width recurrence experiment.  If complete bases
sum to `p`, then for every `q` with `p < q <= 2p+1`, appending the single weight
`q-p` to each side preserves complete additive coverage.  Thus an entire
doubling band costs two new radix coordinates, not two coordinates per prime.
The stored witness sections give useful initial transversals, but fixing them
is too restrictive.  The productive solver alternates a full-field quadratic
LP with minimum-energy representative selection, allowing both the codebook
and every coefficient to reorganize.  Every emitted integer certificate is
then verified against the unrestricted relation.  Uniform closure with
bounded state growth would yield `O(log p)` total leaf variables.  The
additive coverage lemma alone does not prove the required quadratic
separator, so the asymptotic claim remains open.

Eight entries now form the measured compact-transfer ladder:

| modulus | radix variables | state | max `|Q|` after current polish |
|---:|---:|---:|---:|
| 23 | 12 | 1 | 2 |
| 25 | 14 | 0 | 8 |
| 27 | 14 | 0 | 4 |
| 29 | 16 | 0 | 71 |
| 31 | 16 | 0 | 512 |
| 47 | 18 | 0 | 134 |
| 53 | 20 | 0 | 37 |
| 59 | 20 | 0 | 480 |

They are stored separately in
`sat_qubo/data/qubo_mod_n_eq_k_compact_bounded.json`.  This is evidence for
the proposed width recurrence, not its proof: the quadratic chart reorganizes
between these moduli, and fixing the p=23 core while changing only terms
incident to the appended coordinates is already LP-infeasible.  The p=29
coefficient is an exact refit improvement from 1621 to 71.  The p=31 value
was reduced from 1667 to 512 by exactifying a fixed zero codebook; smaller
bounds on that codebook are not global negatives.  Coefficient polishing is
therefore not being conflated with existence.  The next inductive test
transfers the reorganized p=29 and p=31 charts to 47; both zero-state and
one-state variants are being tested.  The first such successive lift has now
closed: the p=29 chart plus weight 18 on each operand gives the 18-variable,
zero-state p=47 row above.  Its continuous separator closed in two codebook
iterations and was converted to an exact integer certificate by solving the
active rational face before exhaustive verification.  This is substantially
stronger transfer evidence than the small 23--31 band, but it remains an
empirical constructor rather than a proof of a uniform separator recurrence.
It is also not yet a production improvement: the variable-first catalog has
smaller p=29, p=31, and p=47 leaves with much smaller coefficients.  This
ladder is retained separately because it tests a transferable construction;
coefficient control is still an explicit unsolved part of that construction.

The same p=47 chart also closes p=53 and p=59 with one appended coordinate on
each side, giving 20-variable zero-state exact leaves.  Their first exact
rational reconstructions had enormous coefficients, but exact null-space
reconditioning reduced max-Q to 240 and 20928.  Smith-form integer-kernel
extraction followed by LLL and Babai rounding then improved them to
exhaustively verified max-Q 37 and 480 certificates without an optimization
solver.  Direct
p47-chart attempts at 61 and 67 did not close, while the
successive 53-to-61 and 59-to-67 attempts timed out before a complete first
separator decision.  Those cases remain unknown, not negative results.

There is now a solver-free separator backend for a projected codebook.  It
uses null-space and cyclic half-space projections, complete truth-table
separation, and exact rational reconstruction.  It reproduced p27-to-p29 in
287 over-relaxed iterations and, without changing the construction,
p29-to-p47 in 839 iterations, with no LP/MIP/SAT solver.  Both outputs were
reconstructed exactly and exhaustively verified; null-space reconditioning
gives max-Q 526 and 7922 respectively.  The method is constructive whenever
the projected half-space intersection is nonempty, but a uniform proof still
needs (i) target-codebook feasibility for every doubling step and (ii) an
iteration/conditioning bound.  Coefficient control, particularly max-Q2,
remains a separate and harder requirement.

Its `--append-gap` mode makes the entire measured band lift automatic: it
reads the source certificate, appends `q-p` to both bases, verifies subset-sum
coverage, projects the semantic representatives, constructs the separator,
exactifies it, and runs the exhaustive semantic audit.  No target radix is
supplied by hand and no optimization solver is invoked.

The same solver-free compiler has now crossed the next width as well:
p47-to-p53 converged in 56 iterations (116 seconds), was reconstructed
exactly, and passed exhaustive verification over `2^20` assignments.  Its
first solver-free rational reconditioning had max-Q 152716, but reducing the
full integer zero lattice by Smith form, LLL, and Babai rounding produced
max-Q 37.  Thus both construction and the best current conditioning step are
solver-free; max-Q2 and a uniform arithmetic-height bound remain open.

Coefficient conditioning must be posed over the integer zero lattice rather
than only over the real feasible face.  For p=53 the unit-margin cyclic point
already has smaller real max and L1 norms than the earlier max-Q 240 integer
certificate, despite exactifying extremely poorly.  Smith decomposition of
the selected-zero equations supplies the full integer kernel; LLL reduction
and Babai rounding at several deterministic scales then give the verified
max-Q 37 certificate.  This is a solver-free arithmetic-height constructor,
although neither Babai optimality nor a uniform height bound is claimed.
The same pipeline reduces the 18-variable p=47 transfer leaf from max-Q 6646
to 134, providing an independent cross-width control.

Checkpoint continuation distinguishes two neighboring frontier behaviors.
The p47-to-p59 cyclic residual fell from 0.0378 to 0.000284 and ultimately
9.41e-8.  Its generic exactifier failed, but full-Smith integer-lattice
conditioning produced a verified max-Q 480 certificate (211 nonzeros, L1
22538).  The earlier max-Q 9098 result came from a strict rational-kernel
sublattice fallback after SymPy converted an enormous exact rational to
floating point merely to round it.  Exact rational floor division removes
that implementation failure.  The corresponding p47-to-p61
chart did not converge under the same parameters.  Neither an iteration
limit nor a diverging projection trace is an infeasibility certificate.

## Bottom-up append-gap construction tree

The finite compiler in `scripts/construct_leaf_gap_tree.py` now starts from
the exact modulus-two relation instead of treating a modulus-23 leaf as an
arbitrary seed. Its current grammar appends the digit `q-p` to both operand
radices on an edge `p -> q`, restricted to `p < q <= 2p+1`. Actual modular
interface coverage is checked after every append, so repeated digits and
wrapped subset sums are allowed; interval coverage is not assumed.

For the positive append-gap subfamily there is also a direct interface
theorem. The `(1,1)` root sums to 2 and covers every integer from 0 through 2.
Inductively, if weights summing to `p` cover `[0,p]`, appending `q-p` covers
`[0,q]` whenever `q-p<=p+1`. Thus the same doubling-band condition used by
the compiler proves interface coverage without search. Choosing the parent
`floor(q/2)` recursively constructs every target modulus with `O(log q)`
digits. This proves the compact radix/interface layer; it does not prove that
every resulting inverse relation has a quadratic separator, much less a
max-Q2 separator.

The canonical path can be compiled directly, for example:

```text
python scripts/construct_leaf_gap_tree.py --balanced-target 41 \
  --root-left-width 2 --root-right-width 2 --benders-q2 \
  --output-dir research_results/maxq2_tournament/gap_tree_balanced_41
```

An inherited transversal is only a fast first chart, not part of the radix
theorem. If that chart fails, `--one-shot-fallback` invokes the grouped legacy
ILP to choose a fresh representative in every semantic fiber and a quadratic
separator simultaneously. This is the default practical feasibility route:
discover a valid leaf first inside a generous coefficient box, then run the
separate max-Q, nnz, and L1 polishers. Omitting this fallback can falsely make
a perfectly usable radix path appear blocked merely because its parent chart
does not transfer.

The later endpoint-DAG generalization is strictly broader than the `q-p`
subfamily. For a positive complete radix with total weight `S`, appending a
digit `a` preserves complete integer coverage iff `a<=S+1`. It covers every
residue modulo target `n` whenever `S+a>=n-1`. The compact search therefore
enumerates both target totals `n-1` and `n` independently on the left and
right:

```text
a = n-1-S  or  a = n-S,
subject to 1 <= a <= S+1.
```

This includes transitions the original rule omitted. For example, the
modulus-3 radix `(1,1)` extends at modulus 5 to both `(1,1,2)` and
`(1,1,3)`. With independent operand choices this produces four radix pairs;
all four passed the exact n=5 integration control in 0.095 seconds. Thus the
uniform radix theorem concerns a DAG of compact endpoint families, not only
one balanced path. The coefficient/transversal layer is still separate:
fixed-radix coefficient vectors are not enumerated merely by enumerating the
radix DAG.

There is also a strictly larger exhaustive one-digit grammar. For a complete
radix of span `S`, every nonzero-mod-`n` addition in

```text
max(1, n-1-S) <= a <= S+1
```

is a complete target radix. The CLI policy `--append-policy complete`
enumerates this whole interval independently on both operands. The endpoint
policy is the compact first pass; the complete policy is the controlled
fallback when endpoint children do not yield a separator. Neither policy
enumerates the exponentially many possible zero representatives of a
redundant radix: that remains the transversal/separator problem.

The exact base-case integration control follows `2 -> 3 -> 5` from only
`L=R=(1)`. The complete policy produced four verified child states at modulus
3 and 36 at modulus 5; all 40 edges were SAT and exhaustively verified in
0.315 seconds. This confirms the proposed bottom-up tree at the easy sizes and
also quantifies its early branching, which is why compact endpoints are tried
before the full interval at larger moduli.

An additional catalog-block grammar combines any two earlier max-Q2 radices.
For source modulus labels `x,y` and an optional appended target digit `d`
(`d=0` means no new coordinate), the compact generation condition is

```text
x + y + d >= n.
```

The two source coordinate blocks are concatenated and reinterpreted modulo
the target `n`. Because compact wrapped source radices need not have integer
span `x-1` or `x`, this inequality is a candidate-generation rule rather than
a proof of interface coverage; the target subset-residue cover is checked
exactly afterward. Symmetric `L=R` candidates are tested before asymmetric
pairs. At modulus 23 the rule leaves one width-5 basis (already covered by the
known 5-by-5 max-Q2 UNSAT theorem) and 160 width-6 symmetric bases, including
six no-append bases with `x+y>=23`.

Catalog selection makes that preference explicit, with equality understood
up to coordinate permutation:

```text
total variables -> auxiliary count -> max |Q| -> shared L/R radix
                -> nnz -> coefficient L1 -> maximum side width.
```

The shared-radix criterion precedes sparsity because it gives one reusable
decoder/compiler template for both interchangeable operands. It never
displaces a certificate with fewer variables, fewer auxiliaries, or smaller
peak coefficient. Asymmetric radices remain a necessary second-stage search
space rather than a defect: if no shared-radix certificate is known at the
same leading quality, the best verified asymmetric leaf is retained.

The invariant formulation is a cyclic sumset. If `A(W)` denotes all subset
sums of radix `W` in `Z_n`, concatenating two source blocks and optionally
adding digit `d` produces

```text
A(W1) + A(W2) + {0,d}.
```

Consequently the exact product-leaf interface condition is that this sumset
contain every unit of `Z_n` (or every residue when the surrounding adapter
requires full coverage). This is the group-theoretic generalization of the
integer interval inequality. It also explains why repeated/wrapped weights
can outperform ordinary binary spans: their useful property is the geometry
and multiplicity of a cyclic subset-sum cover, not their raw integer total.

A completed merge of six exhaustively verified campaigns covers every modulus
from 2 through 23. It contains max-Q2 leaves inside the append-gap tree for 20
of those 22 moduli; only 19 and 23 are absent. The separate max-Q2 catalog
already supplies modulus 19, leaving 23 as the first genuine gap. The clean
tower

```text
2 -> 5 -> 11 -> 23
(1,1) -> (1,1,3) -> (1,1,3,6) -> (1,1,3,6,12)
```

uses 4, 6, 8, and 10 radix variables and has observed max-Q values 2, 1, 2,
and 12. A second path `2 -> 5 -> 9 -> 19` has the same linear variable
profile and max-Q values 2, 1, 2, and 64. These are finite constructive data,
not yet an all-width theorem.

The experiment also identifies the correct tree state. Radices alone are
insufficient: the chosen zero representative in each inverse fiber (the
semantic transversal or chart) affects both present conditioning and future
transfer. A beam ordered only by present variable count and max-Q pruned the
charts that later reached 19 and 23. Future search therefore retains a
Pareto set over size, coefficient quality, and transfer behavior rather than
one locally best node per modulus.

The completed artifact is
`research_results/maxq2_tournament/gap_tree_n2_to_n23_20260814_complete_merge/`.
Its 510 nodes contain 715 verified SAT edges. It also improves the modulus-17
max-Q2 catalog row from `(nnz,L1)=(40,64)` to `(38,56)` at the same ten
variables and max-Q2.
