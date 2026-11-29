# Palomar submission

[The Comparator](../comparator.json) checks two results from the repository’s
formalization of Boolean and cryptographic QUBO encodings.

## Older paper

For a list of m clauses of common arity k with nonnegative weights, there is
a real quadratic encoding with m times Nat.log2 (k − 1) auxiliary variables.
For every primary assignment, its minimum over the auxiliary variables is
the total weight of the violated clauses.

The matching lower bound concerns encodings that give each signed clause
its own private auxiliary variables and encode its Boolean function on all
k inputs. It quantifies over arbitrary real quadratic matrices and offsets
for those individual clause encodings. The count applies to this separate-clause model.

## Newer paper

For every circuit in the paper's XOR–AND representation and every target
output, the fixed-output compiler yields a nonnegative QUBO. An input admits
a zero-energy auxiliary witness exactly when it produces the specified
output under the circuit's evaluation.

[The Challenge](../CryptoQUBO/Palomar/PapersChallenge.lean) states the exact
claims. [The manuscript ledger](../LEDGER.md) records the wider
formalization, including the AES and hash constructions.
