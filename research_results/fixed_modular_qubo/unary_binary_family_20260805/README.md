# Quotient/remainder radix family (2026-08-05)

For a radix of the form

`(1 repeated u times, d, 2d, ..., terminal)`,

the high coordinates encode a binary quotient and the unit coordinates encode
a small unary remainder/state.  Keeping the radix sum equal to the modulus
makes global bit complementation implement additive negation.

The exact family for `p = d*2^m - 1` is

`(1 repeated d-1 times, d, 2d, ..., d*2^(m-1))`.

An `e`-digit defect repair adds `e` unit coordinates and subtracts `e` from
the terminal weight, preserving the radix sum and residue coverage.

## Exact results

- `p=23`, radix `(1,1,3,6,12)`: SAT, 10 variables, zero auxiliaries.
  Discovery at max `|Q| <= 32` took about five seconds.  Global fixed-basis
  polishing proves minimum max `|Q| = 6`; the certificate was exhaustively
  verified over all Boolean assignments.  This is structural evidence but
  does not replace the catalog's different 10-variable, max-`|Q|=4` leaf.
- `p=47`, radix `(1,1,3,6,12,24)`: exact UNSAT within max `|Q| <= 64`.
- `p=47`, one-digit repair `(1,1,1,3,6,12,23)`: the catalog contains an
  exhaustively verified 14-variable, zero-auxiliary, max-`|Q|=16` leaf.
- `p=41`, radix `(1,1,3,6,12,18)`: the continuous relaxation is UNSAT within
  max `|Q| <= 64`.
- The p=37 and p=43 Q32 probes timed out and therefore establish no
  infeasibility.

In the p=23 ground-state chart, the high three bits are exactly the binary
encoding of `floor(a/3)`, while two unit bits encode `a mod 3` in unary (with
the one-hot routing flipped across the complement boundary).  In the p=47
chart, the four high bits again encode the quotient, while the extra unit bit
absorbs the terminal `24 -> 23` defect.  The remaining open problem is a
uniform rule for routing the unary state coordinates that guarantees a
quadratic separator.
