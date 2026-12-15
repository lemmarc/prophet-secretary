# Bounds for single-choice Prophet Secretary

**Computer-assisted theorem**

**Theorem.** For every integer \(n\ge1\) and every independent list \(X_1,\ldots,X_n\) of known nonnegative integrable labeled rewards, arriving in uniform order independently of their values, the optimal causal payoff V satisfies
\[
             V\ \ge\ \frac{7221}{10000}\,P,\qquad P=\mathbb E\max_i X_i .
\]
The chooser sees current and earlier labels and values, including failures, can use private independent randomness, and makes at most one irrevocable selection at its arrival. No value is earned on expiry. There are no fees, arrival-order choices, future observations or other payments. The case \(P=0\) is included. The infimum \(\alpha^\star\) of \(V/P\) on all these instances with positive benchmarks therefore satisfies \(\alpha^\star\ge .7221\).

For the upper bound, [a finite example](proofs/upper.md) has \(P>0\) and \(V<(7226354/10^7)P\). The combined claim is
\[
 \boxed{0.7221\le\alpha^\star<0.7226354}.
\]

## Lower bound

Here V denotes the supremum over all such rules. Label identities are visible even on zero rewards. The finite construction uses only the current reward and label and an independently simulated date. The input class is unrestricted. Set \(g=7221/10000\) throughout.

### 1. Calibration and the remaining-time budget

Take a finite table, omitting zero-probability atoms. Resolve positive maximum ties in increasing label order. When all offers are zero there is no winner. Let \(w_i(y)\) be the probability that i wins given its atom y, hence \(w_i(0)=0\), and put \(W_i=w_i(X_i)\). Set \(\epsilon=(1-g)/2\) and work initially on an **auxiliary** interval of length \(B=1+g\epsilon^{1-n}\). Starting from length zero, at each step form
\[
 s_i(r)=\max\{\epsilon,1-\mathbb E(L_i(X_i)-r)_+\},\quad
 S=\prod_i s_i,\qquad
 A_i(r)=\int_0^r S(t)/s_i(t)\,dt
\]
and replace all \(L_i(y)\) by \(A_i^{-1}(g w_i(y))\) simultaneously. The slopes of the primitives are at least \(\epsilon^{n-1}\). All new lengths are at most \(B-1\). Increasing the lengths decreases the own-excluded survivals weakly, so the iteration increases to a limit. On the finite table the primitives converge uniformly by the Lipschitz positive-part operation, giving the limiting equations.

At this limit,
\[
 1-S(0)\le\sum_i\mathbb E\int_0^{L_i(X_i)} S(t)/s_i(t)\,dt
       = g\sum_i\mathbb E W_i\le g.
\]
Indeed each \(s_i\) is nondecreasing with almost-everywhere derivative at most \(\Pr(L_i>r)\), and \(S(B)=1\). Thus every \(s_i\ge S\ge1-g>\epsilon\). The lower truncation is inactive. Introduce the mass coordinate \(z(r)=\int_0^r S/g\), whose range includes one because of the final untouched unit of the auxiliary interval. In this coordinate put
\[
 u_i=A_i/g,\qquad H=\sum_i\mathbb E(W_i-u_i)_+,\qquad G=g/S.
\]
Then \(u_i'=1/s_i\), \(s_i'=G\Pr(W_i>u_i)\), and \(S=1-gH\) by differentiating and using the endpoint. These hold across atom crossings in the absolutely continuous sense. Each \(u_i\) is increasing concave and at least z. Consequently H is convex nonincreasing, \(H(0)\le1,\ H(1)=0\), and \(G=1/(1/g-H)\) is convex nonincreasing with \(zG(z)\) increasing by \(H-zH'\le H(0)\). Every proposed window has length at most
\[
                         I=\int_0^1 G(z)dz.
\]
No part of this derivation has used physical fit. We will exclude \(I\ge1\).

### 2. One trajectory and a necessary inequality

Suppose \(I\ge1\). Begin with the fourth column of second.rows at the listed indices divided by 160 (ordinates in units of \(10^{-7}\)), and endpoints 1 and 0. The [row argument](proofs/rows.md) bounds this same H at these points. Its separate shape table supports the [increment lemma](proofs/increments.md).

Convex secants, left steps and upward division yield \(U\ge G\). Define \(E=1/g-1/U,\ \delta=U-G\) and round \(\int U-1\) up to \(\Delta\). Thus \(0\le\int\delta\le\Delta\). To bound G from below, a hypothetical low knot gives a reciprocal chord upper on each neighboring interval, by concavity of \(1/G\). For positive endpoints with sum s and difference d, its mean is at most
\[
 s/2-d^2/(3s)-d^4/(15s^3)-d^6/(35s^5).
\]
Indeed the reciprocal of an affine function integrates to a logarithm whose remaining even-power terms in this expression are subtracted. Strict loss greater than the unrounded budget \(\int U-1\) on two intervals of disjoint interiors excludes that knot. Monotonicity then propagates the lower estimate to the left. The rectangle argument details both checks.

Take the nonnegative step tariff W and a pulse \(A=h1_{[l,r)}\) (zero at the terminal step), \(C=WG+A,\ C_0=WU+A,\ F(x)=\int_0^x C_0\). For each require \(\int_0^x2zC(z)dz\ge x^2C(x)\) and its nominal counterpart. Off the pulse the W prefix and decreasing G suffice. At raised steps compare the earlier integrated lower against the current upper. Within a step the weight is nonincreasing. The tests use the mass coordinate.

Traverse positive atoms by descending value and designated priority, continuously filling the mass of each. Here R is the probability of missing all slots filled so far. Split an atom as needed with an independent uniform variable for this accounting only. For its label the missed mass is \(1-p\). For the other labels the probability of missing those slots is precisely the current winning probability w. With earlier own mass p, current winning score w and residual rank R, independence gives \(R=(1-p)w,\ -dR=w\,dp\). Earlier own scores are at least w. The used rank intervals are disjoint up to endpoints. In integrals over these intervals \(dR\) denotes positive Lebesgue measure. The density q below is local to this calculation, distinct from a row parameter or an adjoint flux. Zero scores use no rank. With C fixed on the actual trajectory, the increment lemma with the prefix condition coalesces the earlier own scores to w. In normalized variables use
\[
 d(x)=(w-R)G(wx),\quad h_c(x)=(1-\int_x^\ell d)^{-1},
 \quad\int_0^\ell h_c=1,\quad j=\int_0^\ell h_c^2,\quad \beta=(w-R)G(w\ell).
\]
Here β is a local endpoint parameter. For the primitive of \(C_0\) put \(f(x)=F(wx)\),
\[
 M=\int_0^\ell h_c^2(f(\ell)-f),\qquad
 Q=f(\ell)-\frac{1+\beta}{1+\beta j}M,\qquad
 q(z)=1-\frac{1+\beta}{1+\beta j}\int_0^{z/w}h_c^2 \quad(z<w\ell)
\]
with q zero above support. Q is the integral against \(C_0\) with signed density q. Retain both signs of the movement \(B_s=k(2R-w)(a-w)_+\), \(0\le k\le\operatorname{ess\,inf}C/12\). In particular its source is the earlier own-score loss before coalescence. Write \(D_*(w)=-k w^2(a-w)_+\). For \(s<p\), the pair inequality bounds \(D_*(w(s))-D_*(w(p))\) above by the loss kernel \(kw(p)^2(w(s)-w(p))\). Integrating over the triangle of own quantiles, extended by zero, gives an integrated lower bound on the loss of \(\int_0^1(1-2p)D_*(w(p))\,dp\). Subtract this loss and divide by w on changing to rank to obtain \(B_s\). Never keep just its favorable part.

To see the normalization, substitute \(z=wx\) in (2) of the increment lemma. Its L becomes \(w\ell\), its \(J_L\) becomes \(wj\), and \(pw=w-R\). Swapping the two integrations gives q. Summing the integrated derivatives from zero to each full label law gives \(\int CH\) on the left, by the definition of \(\mathcal J\). The charge at C is linear in the weight since the coalesced crossing uses only G, p and w.

Combining the increment upper at C with \(C_0-C=W\delta\), \(UE-GH=\delta/g\), and Jensen on the pulse gives the necessary inequality
\[
 \int WUE + h(r-l)H((r+l)/2)
 \le \int_{\rm used}(Q+B_s)\,dR+
        \int \delta(z)W(z)\left[1/g-\int_{\rm used}q(z)\,dR\right]dz.       \tag{1}
\]
All integrals in the time column term use one common deficit. Unused ranks incur their full charge \(W/g\). The actual signed q here must keep its entire possible support, even when the following impulse bound uses a shorter interval.

### 3. Finite comparison

The [rectangle argument](proofs/rectangles.md) and [direct remainder](proofs/remainder.md) give upper prices for (1). At each stage the price for a column bounds a nominal charge plus the effect of concentrating the entire deficit allowance in that column. Every rank uses the same distribution over columns. Thus we sum over rank strips before taking the column maximum. The unlifted charge on the left has a separate lower estimate called availability.

### 4. Certificate and contradiction

Every chosen comparison uses \(2^{17}\) clock steps, 8,192 rank strips and 16,384 score bins. The first ten use 512 columns and 288 panels, the last 1,024 and 352. There are 67,117,056 elementary units in each triangular grid. A simultaneous necessary bound from (1) is
\[
 h(r-l)H((r+l)/2)\le \text{upper bill}-\text{available lower}.
\]
The following values are computational obligations, in units of \(2^{-25}\) for bill and availability. For each positive pulse, divide the difference by the exact area to get a bound at the indicated midpoint. Insert its minimum with the old upper there. At each interior knot minimize over its own value and all chords spanning the knot, then round upward in units of \(10^{-7}\). Each chord remains an upper by convexity of H. The rounded sequence need not be convex. Proceed in order, including repeated midpoints.

| Step | Bill | Availability | Midpoint × 160 | Upper on H |
|---:|---:|---:|---:|---:|
| 1 | 18534869 | 18346881 | 70 | 6015616/28185723 |
| 2 | 18509566 | 18356823 | 80 | 2443888/15560867 |
| 3 | 18332124 | 17970718 | 60 | 23129984/79859549 |
| 4 | 18343943 | 18231058 | 90 | 3612320/30198987 |
| 5 | 18776924 | 18127486 | 20 | 5195504/7298089 |
| 6 | 18267128 | 18149810 | 70 | 625696/3131747 |
| 7 | 18381545 | 17955128 | 50 | 4548448/11911823 |
| 8 | 18780461 | 17980580 | 30 | 4266032/7214203 |
| 9 | 18166443 | 18102178 | 100 | 4112960/48318381 |
| 10 | 18239314 | 18138103 | 80 | 809688/5452595 |
| 11 | 18138621 | 18140633 | - | - |

The final pulse is zero. The required inequality would imply \(0\le -2012/2^{25}=-503/8388608\), a contradiction. This proves \(I<1\) using the [reproduced computational checks](REPRODUCE.md).

### 5. The actual policy and ordinary realization

Independently sample n uniform dates, sort them, assign them in order to the uniform permutation and expose only the current date to the action. Equivalently the label dates are independent uniform. Take the first offer whose remaining time is strictly below its own precomputed \(L_i(X_i)\). Equality has date measure zero. The chance of no earlier qualifying mark of label j at remaining time r is \(1-\mathbb E(L_j-r)_+\). Therefore, at any non-null own atom y, selection has conditional probability \(A_i(L_i(y))=g w_i(y)\), including zero scores. Multiplying by own atom probabilities and rewards and summing gives \(gP\), since on each realization the designated winner contributes the maximum, with zero contribution when there is no winner. This includes one label and all-zero tables.

For arbitrary integrable laws replace marks by \(2^{-k}\lfloor2^k\min(X_i,k)\rfloor\) with integer k increasing to infinity, and collect the original mark on acceptance. Each finite policy is implementable from the current observation alone. The rounded maximum increases to the true maximum. Monotone convergence gives the scalar assertion for V. No limit of the acceptance regions or conditional calibration for continuous laws is needed.
