# A finite example for the strict upper bound

Use the ordinary model of [the theorem](../THEOREM.md). One label pays 1 surely. There are \(N=50\,000\,000\) other independent, identically distributed labels. Use the rational lists \(h_j,r_j\) (levels and rates in matching order) and c in [law.json](../certificates/law.json). Each such label X pays \(h_j\) with probability \(r_j/N\), \(H=10^{10}\) with probability \(c/(NH)\), and zero otherwise. The verifier checks the 192 sorted heights in \((1,H)\), nonnegative masses and positive residual probability. This is a finite instance with \(P\ge1\).

## Optimal online value

Let \(A_k\) and \(B_k\) denote optimal continuation values with k identical labels left, respectively without and with the sure label still pending. Conditional on any unselected history, remaining order is uniform and remaining marks have their original independent laws. Relabelling identical offers therefore preserves the continuation problem. After an observation, any randomized choice is bounded by the better of the current offer and optimal continuation. Taking the better action realizes that value, with either choice on ties. Starting at \(A_0=0,\ B_0=1\), define for \(v\ge0\)
\[
 T(v)=\mathbb E\max(X,v)
 =v+\sum_j r_j(h_j-v)_+/N+c(H-v)_+/(NH).
\]
Conditioning on the next identity gives
\[
 A_k=T(A_{k-1}),\qquad
 B_k=\frac{\max(1,A_k)+k T(B_{k-1})}{k+1}.
\]
The full optimal value is \(B_N\). This argument includes rejection of the sure offer and observations of zeros.

Use \(Q=10^{18}, D=10^7\). Scale values by Q and rates by D, checking integrality. At integer v representing \(v/Q\), the suffix of heights \(Qh_j>v\) gives the numerator \(\sum Dr_j(Qh_j-v)\) over ND. The jackpot numerator is \(Dc(HQ-v)\) over NDH. Add each quotient rounded up to v, then round the weighted recursion up. Since the exact T is nondecreasing, induction gives an upper bound at each step, regardless of monotonicity of the rounding errors. Both updated entries must be at most 5Q. The checks on scaled inputs ensure they fit signed 64 bits. Suffix sums and products fit signed 128 bits by the bounds \(6Q\sum Dr_j\) and \(Dc\,HQ\). The weighted numerator is at most \(6Q(N+1)\), using the preceding entry bound and the fact that the step at k on the pending state is also below 6Q (its increment is bounded by \((6Q\sum Dr_j+Dc\,Q)/(ND)+2\), below Q as checked by the verifier). All integer divisions use positive denominators.

## Prophet

On each successive interval from 1 through the sorted levels to H let p be the total single-label probability at or above its right endpoint. The maximum exceeds interior points with probability \(1-(1-p)^N\). Starting at 1, add each interval width times a lower bound on this probability. Round \(1-p\) upward on the \(10^{-45}\) mesh, then use binary exponentiation, rounding up after each multiplication and squaring. Nonnegative multiplication preserves the upper estimate for the power. All other arithmetic in this sum is rational.

The [verifier](../verification/upper.py) checks the online upper strictly below \(7226354/10^7\) times this positive prophet lower by exact comparison. Thus \(V/P<0.7226354\) here, and taking the infimum gives the claimed strict upper bound. No limit or decimal approximation enters the comparison.
