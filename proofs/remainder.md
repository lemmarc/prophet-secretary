# Direct remainder at a fixed raised parameter

Use the rank and score box of [the rectangle argument](rectangles.md). Take a common bounded nonincreasing step majorant U≥G with ∫(U−G)≤Δ under I≥1, and a fixed nonnegative nominal weight satisfying the prefix test. Put \(d_0(x)=bU(vx),\ d(x)=bG(vx),\ Z=d_0-d,\ f(x)=\int_0^{vx} C_0,\ \beta\ge0\) fixed. Use unscaled lengths L and l defined by \(\int_0^L h_0=\int_0^l h=1\) with \(h(x)=(1-\int_x^l d)^{-1}\) and its nominal analogue. Assume positive denominators, both lengths in [.60,1] and second moments j₀,j≤1.9 as verified by the common comparison. Define \(D(x)=f(L)-f(x),\ A=(1+\beta)/(1+\beta j),\ M_0=\int_0^L h_0^2 D,\ u_0=\beta M_0/(1+\beta j_0)\), \(r=\int_L^l d,\ B_x=\int_x^L Z,\ N_*=\int_0^L h_0^3(D-u_0)\). Interpret products with zero length by integration.

For any real e we have
\[
 (Q-Q_0)/A =
 \int_0^L h_0^2[2h_0(D-u_0)-e] B_x dx
 + \int_0^L h_0^2 h (B_x-r)^2 [e-(2h_0+h)(D-u_0)]dx
 + r(ej_0-2N_*) + \int_L^l \{e h+h^2(u_0+f(x)-f(L))\}dx
 - (j-1)(f(l)-f(L))/(1+\beta).
\]

Replace \(u_0\) by any certified \(0\le u\le u_0\), and replace \(N_*\) correspondingly by \(N=\int h_0^3(D-u)\). Choose e real with \(e j_0\le 2N\). Take \(0\le l-L\le h_m,\ 0\le c_-\le d(y)\le c_+\) a.e. on [L,l], \(r\le r_m<1,\ H_m=1/(1-r_m)\). Let \(j_-\le j,\ 0\le f_-\le f'\le f_+\) on this same tail. Require
\[
 I_+\ge\int_0^L h_0^2 h\,[e-(2h_0+h)(D-u)]_+\,dx ,
\quad
 c_-(e j_0-2N)+ e+(e)_+(H_m-1)+u H_m^2
 +h_m H_m^2 f_+/2-(j_- -1)f_-/(1+\beta)+ c_+ r_m I_+\le0.
\]
For \(1\le j_-\le j\) this gives
\[
 Q-Q_0\le A\int_0^L Z(y)\left(\int_0^y h_0^2[2h_0(D-u)-e]dx\right)dy.
\]

## 1. Exact difference

Use the definitions of the statements. L denotes the exact nominal normalized length here. Since \(d\le d_0\), the defining integral at L is at most one for d, hence \(l\ge L\). On their common interval \(1/h-1/h_0=B_x-r\) is nonincreasing. Extend both reciprocals by zero after their crossing, with values at a single endpoint immaterial. Thus \(h_0-h\) has at most one sign change, from plus to minus, and has zero integral. Both are nonincreasing. Integrating the difference times \(h_0+h\) gives \(j_0\ge j\). Write \(A_0=(1+\beta)/(1+\beta j_0)\). Since \((A_0/A-1)M_0=(j-j_0)u_0\), expanding \(Q=f(l)-A\int_0^l h^2(f(l)-f)\) yields
\[
 \frac{Q-Q_0}{A}
 = \int_0^L(h_0^2-h^2)(D-u_0)
 +\int_L^l h^2(u_0+f(x)-f(L))
 - \frac{j-1}{1+\beta}(f(l)-f(L)).
\]
Lowering \(u_0\) to any \(u\in[0,u_0]\) on the right is an upper bound, by the same sign of \(j-j_0\).

Set \(Y=B_x-r\). The two exact identities
\[
 h_0-h=h_0^2Y-h_0^2 h Y^2,\qquad
 h_0^2-h^2=2h_0^3Y-h_0^2 h(2h_0+h)Y^2
\]
follow by subtracting reciprocals. The integral of the first difference on [0,L] is \(\int_L^l h\). Thus we can replace the second difference in the last display for Q and subtract e times the first identity on [0,L], adding back \(e\int_L^l h\). Separating the constant r in the linear terms gives precisely the equality in the first display at \(u_0\) and the corresponding upper bound at u. No derivative of the discontinuous majorant is taken.

## 2. Signed quadratic control

Assume \(e j_0\le2N\) and let \(D=f(L)-f\), nonincreasing on [0,L]. The integral of \(D-u\) against \(h_0^2\) is nonnegative by the definition of \(u_0\). Its every prefix integral is therefore nonnegative. The same holds for \(h_0(D-u)\) since \(h_0\) is nonnegative nonincreasing. In particular \(N\ge0\). In what follows a function with nonnegative prefix integrals can be multiplied by a nonnegative nonincreasing weight while preserving those inequalities, by layer cake.

The prefix integrals of \(2h_0(D-u)-e\) against \(h_0^2\) are nonnegative too. If \(e\le0\) this follows from the preceding argument. For \(e>0\), the first term decreases while positive and remains nonpositive thereafter, and the full integral is nonnegative by assumption. This gives exactly the prefix sign needed in the displayed conclusion.

Put \(V=e-(2h_0+h)(D-u)\). For every nonnegative nonincreasing Y₁ on [0,L],
\[
 \int_0^L h_0^2 h V Y_1\le0 .
\]
Indeed apply the two prefix statements to \(2h_0(D-u)-e\) with multiplier \(hY_1\), and \(D-u\) with multiplier \(h^2Y_1\). Choose \(Y_1=(B_x-2r)_+ B_x\). This is nonincreasing because \(Z\ge0\). Now \(0\le(B_x-r)^2-Y_1\le r^2\) whether \(B_x\) is above or below \(2r\). Consequently the full signed quadratic term is bounded by \(r^2 I_+\), without paying for the larger square \(B_x^2\) a second time.

## 3. The endpoint and the resulting price

Write \(h_m\ge\eta=l-L\). Then \(c_-\eta\le r\le c_+\eta\) and \(r^2\le c_+ r_m\eta\). On the additional interval the reciprocal lies in \([1,H_m]\). Use \(0\le f(x)-f(L)\le f_+(x-L)\), \(f(l)-f(L)\ge f_-\eta\), \(j\ge1\), and bound \(e h\) above by \(e+e_+(H_m-1)\). The term \(r(e j_0-2N)\) is at most \(c_-\eta(e j_0-2N)\). The sum with the quadratic error and the terminal terms is therefore at most η times the second expression required nonpositive in the hypothesis. This includes η=0, a flat primitive segment or a zero drift. Exchanging the two integrals in the remaining linear term proves
\[
 Q-Q_0\le A\int_0^L Z(y)\int_0^y h_0(x)^2[2h_0(x)(D(x)-u)-e]\,dx\,dy .
\]
The only charged masses are on the original support. The argument is for a fixed raised β and a fixed nominal primitive, after the separate endpoint saving, score displacement and order comparisons. The signed density term from \(C_0-C=W\delta\) still needs the **whole** true support. Restricting its potentially adverse price to L is unjustified.


## Notation and invariants

Use normalized coordinates as in the argument above. To avoid conflicting letters, write \(l_0\) for L of that proof and \(l_1\) for its l. Let \(L\le l_0\le U\) now denote the code's crossing brackets. Use v for the box upper score, b for the lower nonnegative drift coefficient, \(\widehat G\) for the clock upper profile, \(\Delta\) for its excess over one rounded up and \(F\) for the nominal primitive in mass coordinates. Let \(j^+\ge j_0\), \(M^-\le M_0\) be the original trapezoid and midpoint enclosures. Use \(Z_{\max}=b\Delta/v\) (variable full). The b=0 branch needs no sensitivity comparison. Everywhere else use three refinements to compute
\[
 h_m=\min(1-L,Z_{\max}j^+/(1+c_-j^+)),\qquad
 l_1\le\min(1,U+Z_{\max}j^+/(1+c_-j^+)).
\]
The formula for each shift uses the **preceding** valid \(c_-\) and then updates that lower. Use the last lower at the final enlarged endpoint in the inequality itself. Use \(c_+=b\widehat G(vL)\). Set \(r_m=\min(Z_{\max},c_+h_m)\). Indeed \(r\le B_0\) as otherwise \(h>h_0\) on the whole original interval, impossible by first moments. The checked upper \(r_m<1/12\) ensures \(H_m\). The final crossing bound also gives the true-density support bound in the rectangle argument. Its earlier second-moment lower \(j_-\), final lower reciprocal and smaller-profile moment for the endpoint adjustment are unaltered, with the full perturbation budget. They need no intermediate derivative stages.

## Coefficient

Use \(u=\lfloor\beta M^-/(1+\beta j^+)\rfloor\) with additional products directed downward in the numerator and upward in the denominator. Here and below divisions refer to actual reals followed by the program's directed rescaling. Form \(N^-=[N_0^--u K^+]_+\). The upper \(K^+\) for \(\int h_0^3\) uses the enlarged-support trapezoid. The lower \(N_0^-\) for \(\int h_0^3 D\) uses the nominal midpoint lower on [0,L] with the midpoint correction for a pulse jump. The positive part is valid by §2 of the proof. Use \(f^-\) from the slope infimum over the whole crossing interval, \(f^+\) from its supremum including all later nominal points as needed. Compute a lower
\[
 G_* = 2c_- N^- + f^-(j_- -1)/(1+\beta) - H_m^2 u - h_m H_m^2 f^+/2 .
\]
Take an initial upper on the chosen nonnegative part of e,
\[
 e_+=\min\{1,2N^-/j^+,(G_*)_+/(H_m+c_-j^+)\},
\]
rounded downward. To enclose \(I_+\), group up to four consecutive cells of [0,L]. Upper-bound h₀ over each group by the reciprocal using endpoint U and the actual **lower** group edge for the integrand argument. Lower-bound its denominator by \(d_*>1/5\). Then \(1/(d_*-r_m)\) bounds h. For \(D-u\ge0\) certified by a lower endpoint difference at the right edge, subtract twice the lower h₀ at the right times this difference in an upper bracket, omitting the further h factor. Otherwise add the upper \((2h_0+h)\) times the opposite difference. Use \(e_+\) as the constant. Multiply its positive part by the upper \(h_0^2 h\). Pay the remaining interval [L,U] separately at the upper reciprocal from its left edge and \(D\ge0\), bounding only the part actually present. Every group term is rounded up.

Subtract the upper \(c_+ r_m I_+\) from \(G_*\), obtaining the code's adjusted. For nonnegative adjusted, use e at most the minimum of the preliminary \(e_+\) and adjusted divided by the upper \(H_m+c_-j^+\). For negative adjusted divide downward by the lower \(1+c_-j_-\). This gives precisely the two signs in the sufficient condition above. The construction avoids a circular choice since increasing e can only raise the required positive-part bound.

## Impulse and pricing

On the positive side of the signed prefix use the convex upper integrand from the rectangle argument, with the nominal primitive at vU, u and e just calculated. Use the enlarged nominal reciprocal and correct the doubled trapezoid for a possible pulse jump as in the rectangle argument. On full cells before the impulse and L use a lower negative deduction with nominal right reciprocal lower, left primitive lower, upper terminal primitive, and, on the uncertain sign branch, the upper initial reciprocal on [0,U]. Its upper multiplier is \(Z_{\max}(1+\beta)/(1+\beta j_-)\). Set the fee to zero when the impulse is certainly beyond vU. Use the actual density bound over the original larger interval, including \(b=0\), and the endpoint averaging described above. Subtract the clock upper at the exact downward-rounded endpoint when computing the triangle correction. It is a valid Jensen center upper. Keep the required common unused-budget test and the separate unused-rank charge.

## Arithmetic size

Use scale \(S=2^{25}\), signed 64-bit variables and 128-bit promotions as in the source. In particular \(j^+\le1.9,\ h_0<5,\ \int h_0^3\le9.5\). The explicitly enlarged K sum is checked ≤25. We have \(u\le M^-/j^+\le2\) since \(F(1)<2\), and \(H_m\le12/11\) up to a final ceiling. Group h upper is below 9 by the checked denominator and r bounds. The product in the positive part before averaging is bounded by \(25\cdot9\cdot(1+19\cdot2)<8800\) in a crude estimate. The wide grouped products and their final coefficient use signed 128 bits. The correction for [L,U] multiplies by at most .4 plus one scale unit, hence its 64-bit pre-rescaling product is bounded by 3521 S² plus S for the rounded crossing floor. SumR is below 10000·384 S. The final e is checked ≥−200. Even at this lower limit the positive-prefix product is below 5600 S². Use nonrecovering undefined-behavior checking. The denominator and positive slope guards are mandatory. The separate reader uses unbounded integers.


For the shift estimate, integration of the first reciprocal identity gives \((l-L)+rj_0\le Z_{\max} j_0\) in the exact length notation, since \(h\ge1\) on the added interval. Use \(r\ge c_-(l-L)\). For the impulse, \(Z(y)dy=(b/v)\delta(z)dz\) at \(z=vy\). For a column include every upper-mesh panel through the ceiling of its right endpoint in normalized time and deduct only complete lower-mesh panels before its left endpoint. Outside the upper nominal support the impulse vanishes. The positive prefix uses \(h^2[2h(f_+-u-f)_+-e]_+\), where here \(f_+\) means the upper terminal primitive value. The deduction bounds \(h^2[e+2h(u+f-f_+)]_+\) from below. The outer h in the deduction may be lowered, but a negative inner difference needs the upper h. These two parts together give an upper on the signed prefix. The panels for the two parts need not coincide. In prices.cpp the primitive lower Flow is sampled at the **left** endpoint, while the reciprocal lower qtail is sampled at the **right** endpoint. Here L bounds the nominal crossing from below. For the actual crossing the comparison with \(b^+U(vx)\) and the shift estimate in the rectangle argument give the lower bound cut, with U here denoting the clock upper. Domination of the lowered drift gives the upper bound trueUpper.
