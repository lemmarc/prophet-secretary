# Upper ordinates for the calibration path

Use the notation of [the theorem](../THEOREM.md). Here \(\gamma=g\) in the exact path equations, \(s_{-i}=S/s_i\), and \(g_i(r)=A_i(r)\). The three computations below all bound this one path. In estimating the right side of (3) we may decrease the explicit coefficient before binning, since this reduces the subtracted numerator and enlarges its positive denominator. In the bound with J in §2 the subtracted fraction is increasing in the coefficient as J is nonnegative. Use the decreased coefficient consistently in the subsequent relaxations, leaving all actual derivatives and subset inequalities unchanged.

| Table | Comparison coefficient | Mass bins | Use |
|---|---:|---:|---|
| shape | .7137 | 3072 | Shape estimate in the increment lemma |
| first | .7204 | 3072 | Secants below |
| second | .7205 | 4096 | Initial conditional calculation |

## 1. Path identities and slopes

Use \(z=\int_0^r S(t)dt/\gamma\) with final value Z, and \(u_i=g_i(r)/\gamma\). Regard survivals as functions of z. Put
\[
 p_i=\Pr(W_i>u_i),\quad v_i=E[W_i1_{\{W_i>u_i\}}],\quad
 h_i=E(W_i-u_i)_+=v_i-u_i p_i,\qquad H=\sum_i h_i.
\]
Active atoms are exactly those with \(L_i>r\). For every subset J of active labels,
\[
 \sum_{i\in J}v_i\le1-\prod_{i\in J}(1-p_i). \tag{1}
\]
Indeed the sum of active score masses counts disjoint winning events, contained in the union of the active events. These latter events are independent, since at each fixed z each uses only the corresponding value. Also \(0\le v_i\le p_i\).

Differentiating gives \(u_i'=1/s_i,\ s_i'=\gamma p_i/S,\ h_i'=-p_i/s_i,\ S'=-\gamma H'\). These identities hold almost everywhere and for right derivatives in the interior with the stated strict convention. All functions being differentiated are absolutely continuous. At Z all survivals are one and h vanish, hence
\[
 S=1-\gamma H,\qquad s_i\le1-\gamma h_i,\qquad s_{-i}\le1-\gamma(H-h_i).
\]
The last two inequalities follow by integrating \(s_i^\prime=-\gamma h_i^\prime/s_{-i}\) and \(s_{-i}^\prime=-\gamma(H-h_i)^\prime/s_i\) to Z. Each \(u_i\) is concave, nondecreasing and at least z. Thus h is convex, nonincreasing and vanishes by z=1 or at Z if earlier. Extend each h by zero to all larger z if needed, preserving convexity. In particular \(H(0)\le1,H(1)=0,H(z)\le1-z\).

Fix an interior z on this path, assume \(H(z)\ge a\) for a proposed \(0\le a\le1-z\), and take any active label. Suppress its subscript, writing
\[
 s=s_i,\ u=u_i,\ p=p_i,\ v=v_i,\ h=h_i,\ d=pu=v-h,\ x=d/v,\ T=zp/v,
 \quad y=H-h,\quad Y=\sum_{j\ne i}p_j/s_j .
\]
Then \(0<x<1,\ 0<u<1,\ T\ge z\). Since each \(s_j u_j\ge z\) by integrating \(u_j'\) and using monotonicity, and each \(h_j\le(1-z)p_j\), (1) gives
\[
 \frac{y}{1-z}\le Y\le\frac{1-a-d}{z}.                         \tag{2}
\]
In the label's own coordinate \(\eta=u_i(\cdot)\) from 0 to u, the varying competing product has derivative \(\gamma\sum_{j\ne i}p_j(\cdot)/s_j(\cdot)\ge\gamma Y\), since earlier active probabilities are larger and survivals smaller. Also \(ds_i/d\eta\ge\gamma p/s_{-i}(\eta)\). Integrate backward from u, then integrate once more using \(dz/d\eta=s_i\). The positive upper line \(s_{-i}(\eta)\le S/s-\gamma Y(u-\eta)\) and Jensen with density \(2\eta/u^2\) yield
\[
 z\le us-\gamma p\int_0^u\frac{\eta\,d\eta}{S/s-\gamma Y(u-\eta)}
 \le us-\frac{\gamma p u^2}{2(S/s-\gamma Yu/3)}.
\]
In particular
\[
 T/s\le x-\frac{\gamma v x^2}{2(S-\gamma s Yu/3)} .           \tag{3}
\]
The denominator is positive. Using only \(s_{-i}\le1\) and \(s\le1-\gamma h\) also gives \(z\le u(1-\gamma(v+h)/2)\), \(z\le x(1-\gamma v+\gamma v x/2)\). This last expression increases in x and decreases in v on [0,1].

## 2. A stronger survival estimate on the remaining arc

Let \(U\ge1-u\). For any \(\lambda\in[0,1]\) put
\[
 J=\frac1U\int_0^U(y-Yt)_+dt
 \ \ge\ \lambda y-\lambda^2 YU/2 .
\]
The lower bound integrates only over the first λ fraction and discards the positive part there. We claim \(s\le 1-\gamma h/(1-\gamma J)\). Indeed \(H-h_i\) is convex, nonnegative and has right derivative −Y at z. Its later values at z+t are at least \((y-Yt)_+\), including across extension by zero. Also \(h_i\) vanishes by z+U since \(u_i'\ge1\). Consequently
\[
 1-s=\gamma\int_z^Z\frac{-h_i'(\tau)}{s_{-i}(\tau)}d\tau
 \ge\gamma\int_0^U\frac{-h_i'(z+t)}{1-\gamma(y-Yt)_+}\,dt
 \ge\frac{\gamma h}{1-\gamma J}.
\]
Both nonnegative factors are nonincreasing, so the integral of their product is at least the product of their integrals divided by U (integrate paired differences). Apply convexity of the reciprocal. By (2) and \(y\ge a-h\) we obtain
\[
 s\le1-\frac{\gamma h}{r(v)+l h},\quad
 r(v)=1-\gamma\lambda a+\frac{\gamma\lambda^2 U}{2z}(1-a-v),
 \qquad l=\gamma(\lambda+\lambda^2U/(2z)).                    \tag{4}
\]
The denominator used on the actual path is at least \(1-\gamma J>0\). This keeps the dependence on the as-yet unknown h inside the comparison instead of freezing y and Y at separate coarser bounds.

For a whole mass bin \(0\le v_0\le v\le v_1\le1\), use the same U and λ. Choose \(r\ge r(v_0)\) with r strictly positive, \(L\ge l v_0,\ 0\le K\le\gamma v_0,\ K<r+L\). Since \(r(v)\le r\) and \(h/(r+l h)\) increases with h, replacing h by \(v_0(1-x)\) in the fraction, then increasing its denominator and decreasing its numerator, gives
\[
 s\le s^+(x)=1-\frac{K(1-x)}{r+L(1-x)}.                      \tag{5}
\]
This is positive, increasing and convex on [0,1]. At x=1 its derivative is K/r.

To obtain a tighter U, use (3) before dividing by u and weaken its denominator with \(G\ge1-\gamma a\). This gives
\[
 z/u\le(1-\gamma h)(1-\gamma(v-h)/(2G)).
\]
The product is positive on the path, and no larger than \((1+2G-\gamma v_0)^2/(8G)\) by the arithmetic-geometric mean inequality on \(1-\gamma h\) and \(2G-\gamma(v-h)\). Also \(z/u\le1-\gamma v_0/2\). For either certified upper \(R_0>0\), take \(U\ge(1-z/R_0)_+\). If no active label could occupy a bin, the numerical choices merely need to define valid extension functions for the partition comparison.

## 3. The charge for a label

Choose \(0\le\beta\le\gamma z/[3(1-z)]\) and a linear function \(R(x)=R_1-R_2 x\) majorizing \(1-\gamma a-\beta(a-v_1(1-x))\) on [0,1]. By (2) and \(su\ge z\) this dominates the positive denominator term \(S-\gamma sYu/3\) on the actual path. Alternatively one may take a constant upper bound \(1-\gamma a-\beta e\) if \(0\le e\le y\). A valid e uses a lower estimate X on x from §1, taking \(\max(0,a-v_1(1-X))\) or anything smaller and nonnegative.

In (3) replace γv by K before applying \(x^2/R(x)\ge2tx-t^2R(x)\), t≥0. Thus
\[
 T/s\le b x+c,\qquad
 1\ge b\ge1-K t-Kt^2R_2/2,\quad c\ge Kt^2R_1/2,\qquad b>0,\ c\ge0.
\]
Here b and c may round upward. With \(Q(x)=s^+(x)(b x+c)\), this gives \(T\le Q(x)\). Require \(Q(0)<z\). Q is convex strictly increasing on [0,1] by (5). Extend it after 1 by the line with slope \(b+(b+c)K/r\) through \(Q(1)=b+c\). The extension is convex strictly increasing and unbounded. Let \(X(T)\) denote its inverse for \(T\ge z\), which is increasing, positive and concave. Then \(x\ge X(T)\). The extension is only for artificial arguments. For \(0\le q<1\)
\[
 h_i-q z h'_{i,+}\le v\left[1+q c-(1-q b) X(zp/v)\right]. \tag{6}
\]
Indeed \( -z h'_{i,+}=v T/s\). Its right side is convex nonincreasing in p for fixed v. The bin fixes **all** parameters independently of p and of the other labels at that z.

## 4. From active labels to a continuous ordered partition

Let F(v,p) denote the right side of (6). To bound its sum, assume first \(\sum v_i<1\) and put \(y_i=-\log(1-p_i)\), replacing any infinity by \(-\log(1-\sum v_i)\). This replacement decreases an infinite log coordinate, so it can only increase the sum of the charges F. Every subset containing a replaced coordinate meets its lower bound even from that coordinate alone. Thus by (1) we still have all subset inequalities \(\sum_J y_i\ge-\log(1-\sum_J v_i)\). For an ordering define \(R_i=1-\sum_{j<i}v_j\) in that order and \(y_i^*=\log(R_i/(R_i-v_i))\). Then y lies in the convex hull of these vectors plus the nonnegative orthant. Otherwise strictly separate it from the closed convex sum with a linear functional taking a smaller value at y. Its coefficients must be nonnegative. Sort them in descending order and expand their dot product as a nonnegative combination of prefix sums. The vector from this ordering attains every prefix lower bound, a contradiction.

Since \(p=1-e^{-y}\) is concave increasing, the summed F is convex nonincreasing in y throughout this hull and orthant. Each p there is at least v as each priority vector has \(p_i^*=v_i/R_i\ge v_i\). Thus the sum is no larger than at some ordering. If \(\sum v_i=1\), some active \(p_i=1\) by (1). Put it last, and apply the strict-total argument to the rest. Its own p is unchanged since its final residual is v. No continuity across bins is assumed.

We therefore need only bound sums of \(F(v,v/R)\) over ordered positive lengths v of total ≤1, descending from residual R=1. The empty list is allowed. One uniform shift in [0,1) rounds each endpoint R to \(i=\lfloor NR+\text{shift}\rfloor\). For a positive rounded length k between i and i−k, the true v is in bin \(\min(N-1,\lfloor Nv\rfloor)\) equal to k−1 or k, and \(R\le\min(1,(i+1)/N)\). Take the larger nonnegative upper charge per unit from the two possible bins, evaluated at a lower bound on z/R, at least z. Multiply by k. Zero-length edges have zero charge. A dynamic program bounds every such rounded path, including arbitrary final residual. Expected rounded length is Nv on the single shared shift. Thus dividing the maximal integer-grid sum by N bounds the original sum without a label cutoff. Nonnegative truncation here only increases the signed comparison, after the convex reduction.

## 5. Closing all times

Use z=j/M for j=1,…,M−1 backward from \(H(1)=0\). For an upper bound E on the preceding sum and \(H(z)\ge a\), convexity of the actual path gives
\[
 H(z)\le\frac{E+qj H((j+1)/M)}{1+qj}.
\]
This follows by bounding the right derivative from above by the forward secant. Take the maximum with a and minimum with \(1-z\). Here \(M=160\).

## Directed coefficient construction

Here S denotes \(10^7\) in the code, not the survival. All lower-case variables in the following discussion refer to the mathematical units obtained by dividing scaled integers by S. Signed division is explicitly rounded toward negative or positive infinity. Integer arithmetic uses int64 and signed 128-bit extension. The row position z is exact because M divides S.

1. For bin i round \(v_0=i/N\) down to v and \(v_1=(i+1)/N\) up to w. These choices enlarge the bin. Take k rounded down from γv and G up from \(1-\gamma a\). Integer bisection checks \(X(1-k+kX/2)\le z\) for the returned lower X. The test at zero is automatic. The decreasing dependence of the left side on k gives a lower bound on the actual x. Thus rounding \(w(1-X)\) upward yields an admissible e in the proof, called y in code, even if decreased further by caps. The rounded upper bound on Y, called ytop, is used only to suggest λ.
2. Take an upward bound on \(1-k/2\) and optionally the minimum with the rounded-up square formula in §2. Here \(2G-\gamma v\) need not itself be positive outside the feasible state, but the sum \(1+2G-\gamma v\) is positive and replacing γv by k is an upper bound. On the actual path use \(2G-\gamma(v_{\rm actual}-h)>0\) before taking the arithmetic-geometric mean. The resulting U rounds upward. Select any λ in [0,1] by the bounded rule in the code. The test r≥1/20, enforced by decreasing λ if necessary, ensures the extension is nonsingular. For r the subtracted term γλa is rounded down. The term involving \(1-a-v\) is rounded **up**, including if negative. Round both summands of \(L=l v\) up. With the rounded k these are precisely the relaxations in (5). Require \(0\le k<r+L\).
3. For the denominator of (3), either use \(G-\beta e\) rounded up, or use the affine upper \(G-\beta(a-w)-\beta w x\), with the intercept R rounded up and the subtracted slope D rounded down. Both choices are valid with any β between zero and the stated bound. The choice is only for tightness. The selected β is rounded down, optionally capped at .6. In particular when \(a-w+wx<0\), the comparison still holds because y≥0. The bounds need hold only on actual states. The enlarged affine denominator may be used in the tangent *after* first lowering γv to k in the negative term involving \(x^2\).
4. Round \(1-kt-kt^2D/2\) and \(kt^2 R/2\) up. The chosen t is reduced by bisection if necessary. All that matters is the final test \(b>0,\ c\le2,\ (r+L-k)c<z(r+L)\). These checks also imply \(b\le1\) by construction and \(c\ge0\). The zero bin has k=L=c=0 and b=1. On x≥0 use the same coefficients at each occurrence of a fixed bin, regardless of the actual p.
5. For an endpoint i take the downward-rounded \(T=zN/\min(N,i+1)\ge z\), a lower bound on the priority argument. The proposed integer X corresponds to \(\xi=X/S\). For \(\xi\le1\) verify
\[
 [r+(L-k)(1-\xi)](b\xi+c)\le T[r+L(1-\xi)].
\]
Above one verify
\[
 (\xi-1)[br+(b+c)k]\le (T-b-c)r.
\]
The proposal can be wrong, including a nonfinite value. In every case an inverse lower estimate in [0,256] is used only after the relevant exact test succeeds. Zero passes. A truncated large root is safe. Neither the proposed square root nor any floating comparison decides correctness. The upper per-unit bound rounds \(1+qc\) upward and \(1-qb\) downward, then rounds the product of the latter with ξ downward. Replacing a negative bound by zero only increases it.
6. The program recomputes the complete prefix maximum for the ordered rounded grid, taking the larger possible charge from the two bins. Values are scaled by S per grid unit. Thus \(E\le\mathrm{dp}[N]/(NS)\) for the actual partition supremum in the proof. The recurrence of §5 uses this upper value, rounding the weighted quotient up, then taking the stated maximum with a and minimum with 1−z. The independent endpoints are H=1 for the upper bound at zero and H=0 at one.

## Integer safety and evidence

Here M is 160 and N is 3072 or 4096. The coefficient bounds use the three values listed above. Positive denominators and integer conversion bounds are enforced by explicit checks independent of assertion options. Products of five scaled unit inputs in coefficient construction have magnitude at most \(10^{35}\). With t≤2 and R≤2, the larger degree-four products are bounded by \(8\cdot10^{28}\). At z≥1/400, \(Y_+\le400\), \(U\le1\), \(r+L\le200\) as checked. For the inverse test at ξ≤1, scaled d≤\(200 S^2\) and the largest 128-bit comparison is bounded by \(200 N S^4<2\cdot10^{34}\). After 1 the tested inverse is at most 256 and the corresponding comparison stays below this bound as well. The evaluated products in signed 64 bits include \(U Y_+\) and slope times X in scaled integer units, each at most \(400 S^2\). The edge sum is at most \(3 N S\).

## Two secants

Use the first table E with endpoints 1 and 0. The input marker 7137000 is common to the shape and first files. The command line sets the actual row coefficient to .7137 for shape and .7204 for first. Each row input gives j and then \(a,t,q,\lambda_{\rm proposed}\) scaled by \(10^7\). The second file specifies .7205 in its own header. At an interior z suppose \(H(z)\ge a\). For any certified table entries to the left and right, convexity yields
\[
 B=\max_{t>z}\frac{a-E(t)}{t-z}\le -H'_+(z)
 \le Q=\min_{r<z}\frac{E(r)-a}{z-r}.
\]
The endpoints 0 and 1 participate. In particular the signs are \(0\le B\le Q\) on the path. For any active label, \(Y+p/s=-H'_+(z)\) and \(p/s\ge v/s\ge v(1+g h)\) by \(s\le1-gh\). Hence \(Y\le Q-v\) and \(Y\le Q-v(1+g h)\).

Let v denote the actual active winning mass, and let \(v_0,w\) bound it below and above in a fixed bin. Use G for the explicit lower test coefficient (.7205) in the following argument, distinct from the time function in the theorem. In the triangle survival estimate of §2 use \(Y\le(Q-v_0)_+\), \(H-h\ge a-h\). For any \(U\ge1-u\) and \(\lambda\in[0,1]\), this gives
\[
 s\le1-\frac{G h}{r+l h},\quad
 r=1-G\lambda a+ G\lambda^2 U(Q-v_0)_+/2,\qquad l=G\lambda.
\]
The denominator bounds \(1-GJ>0\) from above. Since \(r>0\), \(h/(r+l h)\) increases with h and the §2 relaxation to a fixed mass-bin function \(s^+(x)\) applies, with \(h=v(1-x)\). This supplies an alternative to the old survival bound. Only the simpler \(Q-v_0\) version is used here.

For the slope let \(d=T/s\), \(T=zp/v\). Then \(su\ge z\) and \(zY\ge zB-vd\), so
\[
 0<S-gsYu/3\le 1-G a-GzB/3+(G w/3)d = R+L d.
\]
For any \(K\in[0,Gv]\) and \(t\ge0\), (3) and \(x^2/(R+Ld)\ge2tx-t^2(R+Ld)\) give
\[
 d\le x-\frac{Kx^2}{2(R+Ld)}
 \le (1-Kt)x+\frac{Kt^2}2(R+Ld).
\]
Thus if \(R>0\), \(1-Kt^2L/2>0\) and \(1-Kt>0\), the line
\[
 d\le b x+c,\qquad
 b=\frac{1-Kt}{1-Kt^2L/2},\quad
 c=\frac{Kt^2R/2}{1-Kt^2L/2}
\]
is valid and both coefficients are positive except c may vanish. Nonnegative upward relaxations with \(b\le1\) are sufficient. The source may choose either survival upper function and either line independently for the whole bin. It requires all extension tests, in particular \(s^+(0)c<z\). These choices depend only on row and bin. They preserve the convex priority projection and all DP inequalities in the first table. Taking the minimum with the earlier certified E at the end of each row is safe.

## Integer details

The mesh follows the first table, except the second computation uses 4096 mass cells. The source reads E as a distinct prerequisite. Independent priority bins use the same arc.hpp helpers. The code computes \(zB\) as the nonnegative maximum of floors, capped at one, and Q as a nonnegative minimum of ceilings starting at 160, which is an upper bound since \(z\ge1/160\). If a trial a is infeasible, the \(H<a\) case already suffices. The alternative denominator uses an upward product with \((Q-v_0)_+\) and a rounded-down subtraction. The selected \(\lambda\) depends only on the proposal and bin. All inputs to the five-factor product are at most S except Q which can reach \(160S\), so its magnitude is at most \(160 S^5=1.6\cdot10^{37}<2^{127}-1\). The earlier upper \(U\) is obtained by the same arithmetic-geometric mean inequality as in §2. For the new line the subtracted part of R rounds down, L rounds up and the final common denominator rounds down. For the tested lower and upper products use signed quotients. In particular \(b\) is accepted only if its integer ceiling is strictly positive. Every accepted candidate has positive r, \(K<r+l v_0\), and all the inverse hypotheses. The original b,c may be used with a new valid survival upper and conversely. The fixed anchor is just a heuristic for choosing among valid bounds. It plays no part in the mathematics after the coefficients are fixed.
