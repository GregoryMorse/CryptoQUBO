# Compact modulus-512 frontier (2026-08-15)

The verified modulus-512 fallback has 27 radix variables, no auxiliaries,
max-|Q|=2, and 46 nonzero quadratic couplers.  It is useful but is not the
conjectured compact recurrence.

The information floor at modulus 512 is 18 variables (nine bits per unit
operand).  The empirical overhead sequence from the active cache is one at
128 (15 variables) and two at 256 (18 variables), so 20 or 21 variables is a
well-motivated target, not a proved lower or upper bound.

## Modulus-256 minimality status

The active modulus-256 certificate has 18 variables.  A 17-variable leaf has
not been globally ruled out.  Three distinct 9+8 deletion radices retain full
unit coverage, but their exact max-|Q|=2 searches timed out without an
incumbent or infeasibility proof.  All 256 affine matched-pair lifts of the
active 15-variable modulus-128 chart are continuously infeasible even without
a coefficient bound.  This is strong restricted evidence for 18 variables,
not a global minimality certificate.

## Exact restricted rejections at modulus 512

Two natural parent-preserving architectures have now been closed exactly on
the active modulus-256 zero chart:

1. All 1,024 affine shells of the 20-variable matched-high-bit lift are
   continuously infeasible without a coefficient bound.
2. All 2,048 affine shells of the 21-variable equality-pair plus one exposed
   state lift are continuously infeasible without a coefficient bound.

Every paired unit scaling and every Boolean complement gauge that preserves
max-|Q|=2 was also audited.  There are 32 safe complement masks and 128 unit
scales, hence 4,096 gauges.  They all lie in one carry coset modulo the 1,024
affine state shells.  Consequently these gauges cannot evade the preceding
state-shell rejection; genuinely different zero charts are required.  The
reproducible certificate is
`dyadic512_parent_gauge_cosets_20260815.json`.

A complete radius-one coefficient census around the active modulus-256 QUBO
tested 688 coefficient changes.  It found 344 relation-preserving neighbors,
but all retained exactly the same zero chart.  Local one-coefficient edits
therefore provide coefficient freedom, not parent-chart diversity.

## Current experiment

The active modulus-256 radix represents every unit four ways on the left and
once on the right.  Thus two Boolean selector functions choose its zero-chart
representative.  The catalog selector is nonlinear (ANF degrees five and
four), so constant selectors are not representative of the available chart
space.  A server campaign began testing the 4,225 ordered pairs
formed from 65 small functions: constants, seven input bits, all 21 pairwise
XORs, and all 35 three-input majorities.  Each chosen parent chart is tested
against every affine 21-variable Hensel shell by the exact continuous
necessary condition.  The checkpointed first 469 absolute-selector charts
contain 450 exact infeasible decisions, 14 numerical unknowns, and five
unbounded continuous survivors, proving that nonlinear representative choice
really can change the Hensel exposability class.  All five failed the
max-|Q|=2 shell box exactly.  That lane is checkpointed.  The active lane now
applies the same 4,225 function pairs as XOR perturbations of the verified
catalog selector, which is a stronger prior for preserving bounded parent
geometry.  Any bounded survivor must subsequently pass two independent
integer max-|Q|=2 exactifications: one for the parent and one for the child.

The correct current conclusion is therefore:

- 27 variables is the verified fallback, not the expected endpoint;
- global 20/21-variable feasibility remains open;
- the obvious recurrence on the current parent chart is exactly rejected;
- the next useful search variable is nonlinear representative-chart choice,
  not another symmetry or gauge of the same chart.
