# Modulus-512 compact radix-basis frontier

Date: 2026-08-15

The search now varies the radix basis before synthesizing coefficients.  It
starts from the verified 18-variable modulus-256 leaf and permits every
coordinate its congruent target representative `w` or `w+256`, followed by
the minimum digit extension needed to cover every unit modulo 512.

## Exact candidate census

- The 10-coordinate left operand has 768 distinct congruent lifts; 384 cover
  every target unit without another coordinate.
- The 8-coordinate right operand has 256 distinct congruent lifts; their
  one-digit coverage repairs give 384 distinct 9-coordinate radices.
- Their Cartesian product is therefore **147,456 coverage-valid radix pairs**,
  every one using **19 variables, zero conventional auxiliaries**.

This is the compact `2r+1` frontier for `r=9`; it is much broader than the
frozen-weight one-digit family and is the direct implementation of the radix
basis strategy.  It is not an enumeration of every imaginable radix, but it
is exhaustive for all independent congruent lifts of the active modulus-256
parent at width 10+9.

The explicit operands are in
`dyadic512_radix_basis_lifted_all_20260815/{left,right}.json`.

## Completed probes

- A 64-pair, 32-chart diversified sample made 2,048 unrestricted
  fixed-transversal LP decisions.  After focused retries, all 2,048 charts
  are exactly infeasible.  This rejects those charts, not their radix pairs.
- A broader 256-pair, 16-chart sample made 4,096 decisions: 3,742 exact
  fixed-chart infeasibilities and 354 short-budget unknowns; no SAT chart.
- The two frozen-weight 19-variable radices each reject all 12 deterministic
  charts.  Their selector-bearing grouped solves timed out after about 970 s,
  so both radix-feasibility questions remain open.
- The unrestricted logic-Benders control on the first lifted radix processed
  570 transversals in 840 s.  Its IIS cuts contained 69--77 selected rows and
  were too weak to converge.  The run is an honest timeout, not UNSAT.

No new modulus-512 certificate has been admitted to either catalog.  In
particular, max-Q=2 polishing is deliberately postponed until unrestricted
radix feasibility is established.

## Active exhaustive chart layer

`dyadic512_radix_all_width19_four_chart_final_20260815/results.json`
reached its two-hour bound after 432,000 / 589,824 chart decisions covering
108,000 / 147,456 radix pairs.  It contains 400,596 exact fixed-chart LP
infeasibilities and 31,404 timeouts, with no SAT chart.  Exact resume support
was added rather than repeating that prefix.

`dyadic512_radix_all_width19_four_chart_resume_capped_20260816/results.json`
is scanning the remaining 157,824 chart decisions.  Numerical libraries are
hard-capped to one thread and the run uses 56 workers, keeping it below the
approved 50% CPU ceiling.  Together the two files scan all 147,456 radix pairs
under the four deterministic charts
(minimum/maximum Hamming and forward/reverse lexicographic), using batched
truth-row constraint generation on the server.  Equality-chart infeasibility
is exact; it is not whole-radix infeasibility.  Any SAT incumbent is
exhaustively verified before acceptance.

## Planned compact-width ladder

The 19-variable layer was deprioritized after 432,000 initial decisions and a
small exact-resume prefix.  The observed overhead sequence is `+1` at modulus
128 and `+2` at modulus 256, so the working monotone-overhead conjecture makes
`+2`/`+3` at modulus 512 (width 20/21) the serious targets.  Width 22 is the
conservative backstop and is still compatible with linear growth.

Feasibility-first generation therefore continues through total widths 20, 21
and 22 using congruent lifts and compositions of retained sub-leaf radices:

- width 20: allocations 11+9 and 10+10;
- width 21: allocations 12+9 and 11+10, modulo whole-side swap;
- width 22: allocations 13+9, 12+10 and 11+11, modulo whole-side swap.

At every width, candidate operands are coverage-filtered and canonicalized
before separator work.  Unrestricted separator feasibility comes first;
max-Q=2 and then `(nnz,L1)` polishing run only on verified feasible radices.
The working hypothesis is that a compact leaf should occur by width 22, but
there is no monotonicity theorem saying that redundant radix coordinates must
preserve or create a quadratic separator.  Failure through width 22 would be
evidence against this retained-sub-leaf grammar, not a global lower bound.

The completed width-20 breadth pass used eight evenly spread parents from each
side of the complete width-19 lifted frontier and exhausts every nonzero
single-digit extension of those parents:

- `dyadic512_width20_11x9_20260816`: 32,704 radix pairs;
- `dyadic512_width20_10x10_20260816`: 32,704 radix pairs.

Both jobs tested four deterministic transversals per radix with unrestricted
coefficients before any max-Q polishing.  They reached their two-hour limits
without SAT: `11+9` processed 67,008 / 130,816 charts (26,701 exact
fixed-chart infeasibilities and 40,307 unknowns), while `10+10` processed
94,000 / 130,816 (55,658 exact fixed-chart infeasibilities and 38,342
unknowns).  These incomplete chart portfolios do not rule out either width.
The resulting width-11 and width-10 operand families still define the
subsequent width-21 `11+10` Latin/orbit beam.

## Modulus-256 width-17 diagnostic

Width 17 is scientifically sharper than width 19 at modulus 512: a verified
17-variable leaf would keep the observed extra-coordinate overhead at one
from modulus 128 to 256.  Earlier work did not decide this question.  It only
proved 256 inherited parent charts infeasible and left three full existential
9+8 deletion models as 300-second timeouts.

The fixed-chart scanner is now modulus-parametric.  On the three deletion
radices, 1,536 unbounded-coefficient charts were all exactly infeasible in
9.21 seconds.  The complete direct one-digit-per-side 128 -> 256 grammar has
8,422 coverage-valid left operands and 192 right operands.  A profile-spread
64 x 64 beam tested 4,096 radix pairs under eight deterministic/signed-linear
charts: 26,959 charts were exactly infeasible and 5,809 timed out in 399.02
seconds; no SAT chart was found.  At pair level, 2,613 radices lost all eight
charts, while 1,483 retain at least one unknown chart.  A focused longer retry
of only those unknown charts is active.  None of these fixed-chart negatives
is a whole-radix UNSAT result.

The search implementation is:

- `scripts/generate_dyadic512_parent_radix_bases.py`
- `scripts/scan_dyadic512_random_charts.py`
- `scripts/search_fixed_radix_unrestricted_benders.py`
- `scripts/search_parent_grammar_feasibility_first.py`

## Width-21 balanced beam

The first actual width-21 campaign used a spread 32 x 32 subset of the
one-digit `11+10` child families, for 1,024 radix pairs.  All four
deterministic unrestricted-coefficient charts per pair completed in 523.37
seconds: 1,224 were exactly fixed-chart infeasible and 2,872 reached the
five-second timeout, with no SAT certificate.  The 70.1% unknown rate means
this is a throughput diagnostic, not evidence that width 21 is absent.

The balanced width-20 `10+10` layer is now the priority.  Its original pass
completed 94,000 / 130,816 charts; an exact skip-file resume is processing
only the remaining 36,816 tasks with all 56 permitted workers.  This will
close the four-chart breadth pass without repeating the completed prefix.
