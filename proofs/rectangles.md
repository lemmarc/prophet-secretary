# Pricing the common deficit

Use (1) in [the theorem](../THEOREM.md). Step functions are right continuous inside the domain, with the separately evaluated endpoint at 1. The solver uses \(S_*=2^{25}\), \(N=2^{17}\) clock cells. Each input gives pulse endpoints in units of 1/1024, height, pair coefficient and pair threshold in units of \(1/S_*\), integer radius m and one tariff per column in units of \(1/(2S_*)\). Reduce the first tariff by 4i integer units at clock index i in its column.

**Clock estimates.** Construct U by convex interpolation of upper heights, left steps and upward reciprocal rounding. Take the running minimum of the downward-rounded products of U and the adjusted tariff. This defines the base WU exactly, hence W by division. Floor each interpolated left height on the working scale. It is at most \(1/g-1/U\), so the floor of the integrated product of base and these heights is valid availability. To check lower estimates on G, the reciprocal chord mean in the theorem has series
\[
 \frac{s}{2}\,(1-t^2)\sum_{a\ge0}\frac{t^{2a}}{2a+1},
 \qquad t=d/s.
\]
Since the omitted coefficients after the constant are negative, keeping through \(d^6\) gives the stated upper. The integer calculations round those subtractions down. A successful raise needs strict combined forced loss on disjoint interiors exceeding the *unrounded* \( \int U-1 \). A rejected trial requires no claim of optimality or monotonicity of the rounded search. Actual lower bounds propagate left by monotonicity of G.

**Prefix and shape tests.** On each step with index i compare the preceding lower weighted sum with weights \(2k+1\) to \(i^2\) times the current upper. The first cell follows by cancellation. Off the pulse use W's prefix bound and decreasing G. Inside it use earlier actual lowers and the current nominal upper. The nominal prefix is checked separately. Inside a cell, decrease suffices.

For decreasing nonnegative drift the normalization integral through a trial endpoint increases at least at unit speed. A zero initial denominator would force logarithmic divergence by bounded drift. Thus the crossing exists uniquely, including the zero drift. For pointwise ordered drifts the larger crosses earlier. Before the earlier crossing the difference of their denominators is nondecreasing, so the difference of the reciprocals extended by zero has one positive-to-negative transition at most. Its integral is zero. Multiplying by the nonincreasing divided difference of a power of the reciprocals with exponent at least one orders the moments, including the square on a prefix or against a decreasing nonnegative weight. This also handles one profile crossing before the prefix ends.

At clock index i, each \(vU(vx)\) for \(x\) in that cell is bounded by the greater of the cell's U and the maximum of \((k+1)U_k/i\) over prior cells k, with the latter omitted at i=0. Indeed if vx lies in k then \(v\le(k+1)/i\) for \(i>0\). Decreasing majorization preserves this upper. For this dominating drift check first moment below 1 at \(3/5\) and above 1 at \(\lfloor .635 S_*\rfloor/S_*\), with initial denominator above 1/5 at the latter. The solver uses 4096 left and right rectangles and a dyadic floor for the first trial. The separate reader checks the exact first trial with 16384 rectangles using exact step integrals and reciprocal rounding on scale \(2^{46}\). Left squares at the upper trial bound the second moment at the crossing, since enlarging the endpoint increases the reciprocal. Require this bound no larger than the solver's cap \(\bar j\le1.9\). This proves the common crossing and moment hypotheses for every box.

## Inside one rectangle

Take a strip \([r_0,r_1]\), score interval \([v_0,v]\), \(R\le w\), \(w>0\), \(b=(v_0-r_1)_+\), \(b^+=v-r_0\). The actual drift is above \(bG(vx)\) by monotonicity of G and below \(b^+U(vx)\) by monotonicity of \(zG(z)\) and \((w-R)/w\le b^+/v\). At zero use the direct comparison of coefficients. These profiles and the interpolations are dominated by the preceding common profile. In what follows \(L_-\le L\le T\) bracket the crossing L for the nominal drift \(d_0=bU(vx)\). Write \(\ell\) for the crossing of the *lowered* drift \(d_1=bG(vx)\), which satisfies \(\ell\ge L\). The true coalesced crossing need not exceed L.

**Raising the endpoint.** An actual crossing lower \(l_*\) uses the maximum of the common floor and \(L_--\bar j(b^+-b)U(0)\), with outward operations. The movement bound follows by differentiating the first-moment equation, or bounding the unit-moment change by the added drift mass times the larger moment. The derivative along removal of density D is \(\int_0^\ell J_yD(y)dy/(1+cj)\), with \(J_y=\int_0^y h^2\), \(c=d(\ell)\). Consequently the true endpoint coefficient is at most \(b^+G(vl_*)\). Raise it to a common \(B\ge b^+U(x)\), \(x=vl_*\), before any drift or score change. We use the same clock cell after flooring x because the dyadic meshes nest the clock grid.

At fixed true drift and f, the derivative of Q in the endpoint coefficient is \((j-1)M/(1+\beta j)^2\). For a step probability \(\mu\) of mean at most x, \(G(x)\le\int G\,d\mu\). Thus the increase is at least \(a_0(\int\delta\,d\mu-r)\) for any \(0\le a_0\le b^+(j-1)M/(1+Bj)^2,\ r\ge\int U\,d\mu-U(x)\). A negative bracket is safe since the true increase is nonnegative. The downward estimate for M uses the smaller drift's square against \((F(v_0l_*)-F(vx'))_+\) in normalized coordinate \(x'\). Single crossing permits that replacement globally. Then restrict to \([0,L_-]\), use the lower reciprocal there and pay the displacement \(F(vL_-)-F(v_0l_*)\) with the whole upper moment. The triangle of radius m has column weights proportional to \(1,\ldots,m,m,\ldots,1\) about \(i/J\), \(i=\lfloor Jx\rfloor\), so it has unit mass and mean \(i/J\le x\). Only full admissible triangles are used. Here J denotes the number of equal columns. The column density of the triangle is \(J[m-\operatorname{dist}(j,\{i-1,i\})]_+/(m(m+1))\) in column j. Use zero saving when the triangle does not fit or \(b=0\).

**Fixed endpoint and score.** Keep the raised β fixed. The following formula uses \(h=h_c\) for the reciprocal and c for drift at its crossing. Here \(\ell\) denotes the crossing of the current interpolated drift.
At fixed β the directional derivative of Q along decreasing the drift is the integral of the removed density against
\[
 \frac{1+\beta}{1+\beta j}1_{y\le\ell}
 \int_0^y h_c^2[2h_c(f(\ell)-f-u)-e]\,dx,\quad
 u=\frac{\beta M}{1+\beta j},\quad
 e=\frac{2c(N-uK)-u+f'(\ell)(j-1)/(1+\beta)}{1+cj}
\]
where \(c=d(\ell), K=\int h_c^3,\ N=\int h_c^3(f(\ell)-f)\). To check this, remove density D infinitesimally. Then
\[
 \dot h(x)=h(x)^2(c\dot\ell-\int_x^\ell D),\quad
 (1+cj)\dot\ell=\int_0^\ell J_y D(y)dy.
\]
Use \(\dot j=\dot\ell+2\int h\dot h\) and
\(\dot M=f'(\ell)j\dot\ell+2\int h\dot h(f(\ell)-f)\) in Q. Here \(J_y=\int_0^y h^2\).

With \(K=\int h^3,\ N_f=\int h^3(f(\ell)-f),\ u=\beta M/(1+\beta j)\), covariance gives \(N_f\ge MK/j\), \(K\ge j^2\), and \(\ell j\ge1\). The scaled weighted prefix gives \(M=\int f'(y)J_y\,dy\ge f'(\ell)\ell j/2\), since \(J_y/y\) decreases. Thus \(2(N_f-uK)+uj\ge f'(\ell)j(j-1)/(1+\beta)\) by
\[
 (1+\beta/2)(1+\beta)-(j-1)(1+\beta j)
 \ \ge\ 1/10-21\beta/100+\beta^2/2\ \ge\ 1559/20000.
\]
In fact the bound on \(2(N_f-uK)+uj\) gives \(2(N_f-uK)\ge ej\) by multiplying through by \(1+cj\) in the definition of e. The corresponding prefix mean of \(h(f(\ell)-f-u)\) against \(h^2\) dominates the nonnegative full mean, because it decreases while positive and remains nonpositive thereafter. This establishes the sign on every prefix. Denominators are uniformly positive, the monotone crossing is Lipschitz, and fixed jumps are passed once or on intervals of constancy with zero velocity. One-sided slopes suffice. Hence lowering the drift at the fixed raised parameter increases the upper estimate. Replacing \(F(w\cdot)\) by \(F(v\cdot)\) next costs at most the slope upper from \(v_0l_*\), times \(v-v_0\) and \((j-1)/(1+\beta j)\) for the lowered drift. This last factor increases in j. It is legitimate to use the nominal upper j.

For the M inequality, integrate \(f'J_y\) using the prefix test with decreasing multiplier \(J_y/y\), then use \(J_y\ge yj/\ell\). This works for either one-sided slope. In moving the primitive, expand Q as a positive integral of f and a terminal evaluation with coefficient \(-(j-1)/(1+\beta j)\). This explains the displacement cost.

## Price calculation

Use [the direct remainder](remainder.md) to move from the lowered to the nominal drift. In this paragraph denote the nominal brackets by \(L_-,T\). For an endpoint t, integrate U exactly over the scaled segment from vx to vt, multiply by \(b/v\), subtract from one and invert, using outward endpoints at every step. At a trial t proposed by Simpson quadrature, the reciprocal and its powers are decreasing convex since the denominator is increasing concave. Midpoints give lower bounds and trapezoids give uppers. The first-moment derivative in t is \(1+bU(vt)\int h^2\ge1+bg\lfloor .6S_*\rfloor/S_*\) between the trial and crossing. Divide the positive integral discrepancies by this lower bound and round up to enclose L. Use the common floor and 1 as additional bounds. No approximate root decides an inequality. For nominal Q take the upper primitive at vT and subtract a lower product using the upper j and lower M. For the pair term use the upper rank and both score endpoints.


On a normalized interval [a,b] of width d, the only possible failure of concavity of f comes from positive jumps of \(f'\). For total positive jump size P in this interval subtract the sum of ramps \(\sum p_k(x-x_k)_+\) from f, making it concave there. Each ramp has mean at most its midpoint value plus \(p_k d/8\), and its chord exceeds it at every point by at most \(p_k d/4\). These follow by integrating the two linear pieces or evaluating at the corner. Consequently for any nonnegative decreasing \(D=F_*-f\), the cell mean of D is at least \(D_{\rm mid}-P d/8\) and D lies below its chord plus \(P d/4\).

For the lower M and N moments multiply the corrected nonnegative midpoint lower for D by the midpoint lower of the decreasing convex power of the reciprocal or the lower reciprocal proxy. This is valid by the mean product inequality for two decreasing nonnegative functions followed by Jensen for the reciprocal power. If the corrected D lower is negative, zero is valid. The same adjustment is used for every occurrence of the shared midpoint difference in the variation. The second moment and variance checks need no change.

For the positive upper integrand \(\psi=h^2[2h(f_+-u_--f)_+-e_*]_+\), replace the inner difference by its chord. Its positive part is then convex decreasing. Products of convex nonnegative decreasing functions are convex, so the trapezoid of the original endpoint values integrates this replacement from above. Reinstating the difference costs at most \(2h(a)^3 P d/4\) in the cell mean by the Lipschitz property of the positive part. This trapezoid argument uses the enlarged reciprocal at the upper nominal length and applies only on cells included in the positive prefix. Keep the signed deduction unchanged on its own complete cells because f is increasing. At a corner exactly on a mesh boundary no correction is necessary, and adding it is safe.


The base WU is nonincreasing, so only the left pulse boundary can cause an upward slope jump, of size at most v times the pulse height. Locate it separately on each mesh. To obtain lower moments for the lowered drift, add \(b\Delta/v\) to the nominal upper denominator on the shorter mesh and floor the reciprocal, taking its maximum with 1. This pointwise lower proxy is decreasing convex before rounding by the same denominator argument. Use midpoint lowers also for its square and squared excess above 1. If \(\ell_+\) bounds the lowered crossing, use \(j\ge 1/\ell_+\) and \(j\ge 2-\ell_++\int_0^{L_-}(h-1)^2\) as well. These lower bounds also apply to the actual moment by drift ordering.

**Signed density.** Keep q on the entire actual support. Bound the original β below by \(bG_-(v\ell_+)\) and j below as above. For upper prefix square mass \(J^+\), the subtracted fraction in q is at most
\[
 (1+\beta_-)J^+/(1+\beta_-\max(j_-,J^+)).
\]
Indeed it decreases in β and j at fixed prefix, and increases in prefix even where that prefix determines the denominator lower. Use the dominating \(b^+U(vx)\) reciprocal enlarged through T only if the initial denominator exceeds 1/5. Take trapezoids through the last complete panel and a left rectangle on the remainder, up to the smaller of T and the column right endpoint divided by \(v_0\). The dominating crossing is at most T, so zero extension is covered. The common moment cap always suffices, including \(v_0=0\). Use zero for q beyond \(v\ell_+\) and allow zero wherever support through the column is uncertain (right endpoint beyond \(v_0 l_*\)). For b zero take \(j_-=1,\ \ell_+=1,\ \beta_-=0\).

**Aggregation.** For a used rank and column take the nominal upper including displacement and pair term, add the impulse upper and \(\Delta W^+ (1/g-q^-)\), add the rounded upper on \(a_0(\int U\,d\mu-U(x))_+\) and subtract the rounded lower on \(\Delta a_0\) times triangle density. Here \(W^+\) is a column maximum of upward bounds. For unused rank take \(\Delta W^+/g\). The solver also maximizes with the nominal upper. The weights \(\int_{\rm column}\delta/\Delta\) sum to at most one. All actual allowances are positive. To complete missing mass in column zero without decreasing the bound, note
\[
 a_0\le(j-1)/(2g)\le 9/(20g)<5/8
\]
by \(M\le2j,\ B\ge b^+g,\ 4x\le(1+x)^2\). Triangle density there is at most \(J/[m(m+1)]\). The reader checks \(W_0^+(1/g-1)>5J/[8m(m+1)]\) for positive m. In detail, write \(\lambda_j=\int_{\text{column }j}\delta/\Delta\). For one used rank let B denote the nominal upper including displacement and pair adjustment, D the constant nonnegative triangle correction, and \(X_j\) the impulse and density fees less the triangle saving. Before completion the upper is
\[
 B+D+\sum_j\lambda_j X_j .
\]
Since \(q\le1\), the test just proved gives \(X_0\ge0\), also when no saving applies. Unused ranks have only nonnegative fees. Adding the common mass \(1-\sum_j\lambda_j\) to column zero therefore yields an upper that is a weighted mean of \(B+D+X_j\), retaining D exactly once. With zero allowance only the nominal estimate would be needed.

Strip i starts at \(i/8192\). Cover scores from there to 1 by an aligned seed bin and the intervals on both sides. Split each interval at an interior aligned midpoint until one bin remains or its entire column vector is dominated by prices already kept. All endpoints are included and the origin has no positive rank mass. This gives \(2(8192-i)\) elementary bins per strip. Workers write separate strips and join. For each column sum the strip maxima and round the average up. Take the maximum across columns only now, since the deficit weights are common. This gives the bill in the theorem.
