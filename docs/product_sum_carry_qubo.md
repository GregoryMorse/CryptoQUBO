# Product-sum carry QUBOs

Consider Boolean pairs \((a_r,b_r)\) and a binary integer \(Y\).  The
relation

\[
\sum_{r=0}^{t-1}a_rb_r=Y
\]

has a direct ideal QUBO with \(t-1\) auxiliary variables.  This construction
does not use SAT, LP, MILP, or floating-point arithmetic.

Introduce \(z_r=a_rb_r\) for \(0\le r<t-1\), leave the last product \(cd\)
unwitnessed, and set

\[
L=\sum_{r=0}^{t-2}z_r-Y.
\]

The selector

\[
\Phi(L,c,d)=2L^2+(2c+2d-1)L+cd
\]

is nonnegative for every integer \(L\) and Boolean \(c,d\).  Its three cases
are

\[
\begin{array}{c|c}
c+d&\Phi\\ \hline
0&L(2L-1)\\
1&L(2L+1)\\
2&(L+1)(2L+1).
\end{array}
\]

Therefore \(\Phi=0\) exactly when \(L=-cd\).  Adding the ordinary ideal AND
penalties

\[
P_\land(a,b,z)=ab-2az-2bz+3z
\]

for the first \(t-1\) products gives

\[
Q=\Phi(L,c,d)+
\sum_{r=0}^{t-2}P_\land(a_r,b_r,z_r).
\]

Every summand is nonnegative and \(Q=0\) exactly on the desired relation.
The same proof allows arbitrary integer linear terms inside \(L\), including
binary incoming carries, outgoing carries, and weighted output bits.  What is
special is the one unwitnessed product with unit coefficient.

The implementation is `compiler.product_sum_qubo.product_sum_qubo`.
It generates coefficients in polynomial time and can algebraically validate
large instances without materializing a truth table.

## Exact small-width auxiliary counts

The coefficient-free octahedral trade layer proves:

| product terms | construction | coefficient-free lower bound | exact status |
|---:|---:|---:|---|
| 1 | 0 | 0 | optimal |
| 2 | 1 | width 0 UNSAT | optimal |
| 3 | 2 | width 1 Gaussian-UNSAT | optimal |
| 4 | 3 | explicit pair-syndrome \(K_5\) | optimal |
| 5 | 4 | explicit pair-syndrome \(K_9\) | optimal |
| 6 | 5 | explicit pair-syndrome \(K_{17}\) | optimal |

These lower bounds quantify over arbitrary auxiliary Boolean functions.  They
are not restricted to partial-product witnesses.  For three products,
Gaussian elimination proves the lower bound.  For four products, a
five-vertex pair-syndrome clique forces five distinct syndrome colors; two
auxiliary bits supply only four colors, so at least three are necessary.  The
same construction search produced \(K_9\) and \(K_{17}\) certificates at five
and six terms.  The corresponding certificate functions contain the exact
quadratic-moment identities and share an independent verifier.

The \(t-1\) construction is not yet proved globally minimal for arbitrary
\(t\).  Extending the clique certificate to a family of size
\(2^{t-2}+1\) would prove the general lower bound, but that construction is
currently open.  The required clique sizes \(5,9,17\) have now been found
for \(t=4,5,6\), all inside the same differential component
`01,10,01,...,01` with unchanged output bits.  This is strong evidence for a
recursive \(q\mapsto2q-1\) clique construction, but it is not yet a symbolic
proof of that recurrence.

## Consequence for multiplication

Applied to one schoolbook column, the construction saves one product witness
in that column.  For a \(4\times4\) multiplier, the seven column term counts
are \(1,2,3,4,3,2,1\), so this accounts for nine product witnesses.  Explicit
internal binary carries add nine more bits, giving 18 auxiliaries.  This is
worse than the direct global schoolbook construction with 15 auxiliaries.

Applied once to the full weighted product identity, the selector leaves the
least-significant partial product unwitnessed and again gives 15 auxiliaries.
Thus the theorem explains the known \(rs-1\) schoolbook bound cleanly, but
does not by itself beat it.  A multiplication collapse still requires one of:

- a weighted selector that leaves more than one product unwitnessed;
- telescoping carry potentials that replace explicit boundary carry bits;
- auxiliary functions shared across several columns or macro blocks.

The product-sum family is nevertheless a useful exact calibration target:
it isolates the local carry difficulty, provides direct constructions, and
gives small instances where coefficient-free auxiliary lower bounds can be
tested against the true optimum.
