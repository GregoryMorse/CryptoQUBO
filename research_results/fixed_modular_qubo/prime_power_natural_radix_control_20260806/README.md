# Prime-power natural-radix control (2026-08-06)

This control separates three claims that must not be conflated when reading
the compact modular-leaf catalog.

1. `direct_prime_power_top_gcd_product_qubo(p, e)` is a solver-free Hensel
   one-hot construction for the target `p**(e-1)` modulo `p**e`.  It uses
   `2*e*(p-1)` semantic variables, no auxiliaries, and `maxQ = 2`.
2. At exponent one this is a target-one construction for every prime, but it
   costs `2*(p-1)` variables.  It is therefore a bounded-coefficient affine
   baseline, not an `O(log p)` compact leaf.
3. For exponent greater than one, the same canonical p-adic digit codebook
   does not automatically expose the unit relation `x*y = 1 (mod p**e)` as a
   zero-auxiliary quadratic zero set.

The third statement was tested for the `p=3` ladder with the fixed canonical
one-hot word for every residue.  HiGHS was allowed unbounded coefficient
magnitude; all three models were infeasible:

| modulus | exponent | target | semantic variables | result |
|---:|---:|---:|---:|:---|
| 9 | 2 | 1 | 8 | UNSAT |
| 27 | 3 | 1 | 12 | UNSAT |
| 81 | 4 | 1 | 16 | UNSAT |

The machine-readable solver records are `n9_k1_aux0.json`,
`n27_k1_aux0.json`, and `n81_k1_aux0.json`.  They are regenerated with:

```text
python scripts/search_prime_power_canonical_codebook.py 3 2 1 --scipy-only --scipy-timeout 60 --output ...
python scripts/search_prime_power_canonical_codebook.py 3 3 1 --scipy-only --scipy-timeout 60 --output ...
python scripts/search_prime_power_canonical_codebook.py 3 4 1 --scipy-only --scipy-timeout 60 --output ...
```

## Interpretation

The catalog's especially cheap prime-power entries at `(25,5)`, `(27,9)`,
`(49,7)`, and `(81,27)` belong to the top nonzero valuation class handled by
the direct theorem.  They are not evidence that the unit target is equally
easy.  In coprime CRT factorization the required residue is a unit, so the
unit controls are the relevant comparison.

Likewise, the catalog's `maxQ = 2` unit entries for powers of two through 256
do not follow merely from using ordinary binary digits.  The implemented
constructor uses signed affine inverse radices and, from modulus 128 onward,
nonlinear expanded-radix correction coordinates.  At modulus 256, two
majority coordinates give an 18-variable auxiliary-free leaf and an exact
complement gauge reduces its full coefficient alphabet to `[-2,2]`.  Other
power-of-two target classes in the same catalog already have larger
coefficients.

The surviving generator problem is therefore precise: construct either

- an affine, covering residue radix with `O(log p)` variables whose inverse
  graph has a bounded/small-coefficient quadratic exposure; or
- an `O(log p)`-cost adapter between ordinary binary/CRT residues and compact
  multiplicative-log coordinates.

The canonical p-adic one-hot ladder does not supply that missing bridge.
