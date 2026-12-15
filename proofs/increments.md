# Exact comparison of one label's score increment

## Claim and scope

Use the auxiliary path of the theorem for any finite table with the stated designated winner order and \(g=7221/10000\). Write \(G=g/(1-gH)\) for the **actual** path. Fix a bounded nonnegative nonincreasing weight C and \(F(x)=\int_0^x C\). Hold G and C fixed while assembling the scores of one label in descending order. Take any nonempty prior score sublaw f at scores at least the current score \(w>0\), contained in that label's total positive score law. Write \(p=\|f\|\). Consider the derivative in the direction of adding probability at w. It suffices to take the derivative along each atom interval almost everywhere. Define the functional \(\mathcal J(f;G)\) by the exact label dynamics below.

Then
\[
 \frac{1}{w}\frac{d}{d\varepsilon}\mathcal J(f+\varepsilon\delta_w;G)
 \bigg|_{\varepsilon=0}
 \ \le\
 Q(p,w;G):=\frac1w\frac{d}{dp}\mathcal J(p\delta_w;G).
 \tag{1}
\]
The zero-mass case holds by continuity or directly. The coalesced law on the right is an auxiliary functional at the **same G**. It need not itself generate G. For computation let \(T_0(z)=\int_0^zG\), and solve
\[
 s(z)=1-p[T_0(L)-T_0(z)]>0\quad(0\le z\le L),\qquad
 \int_0^L\frac{dz}{s(z)}=w.
\]
With \(J_z=\int_0^z s^{-2}\), the answer is
\[
 Q=F(L)-\frac{1+pG(L)w}{w(1+pG(L)J_L)}\int_0^L C(z)J_z\,dz. \tag{2}
\]

## 1. Exact trajectories and their derivatives

In this section G can be any positive nonincreasing Lipschitz function on [0,1]. For a finite subprobability law f on (0,1], let \(p_f\) be its strict tail. The boundary system
\[
 u'=1/s,\qquad s'=p_f(u)G,\qquad u(0)=0,\quad s(1)=1       \tag{3}
\]
has a unique positive solution. For initial \(s(0)=a>0\), integrate successively up to each distinct score. The inverse crossing of a score is unique whenever reached. A larger a makes s strictly larger by at least its initial difference and u smaller, by comparison until each crossing. Thus the terminal s increases strictly. It is continuous in a by the successive integral and inverse formulas, including when a knot crosses the terminal endpoint. At \(a=1\) the terminal value is at least one. If \(G\le D\), then \(s(z)\le a+Dz\). For small a, u reaches one by \(a(e^D-1)/D\) and the terminal s is at most \(ae^D\). This gives the required root. For a nonzero law, u(1)>1 and all knots occur strictly before 1. If f is decreased as a measure with G fixed, its required a can only increase by comparison at fixed a. For the actual full law (3) is its true trajectory, and its a is at least \(1-g\). Hence each prior sublaw used in (1) also starts at least at \(1-g\).

Define
\[
 \mathcal J(f;G)=\int_0^1 C(z)\int(w-u(z))_+\,df(w)\,dz .
\]
For distinct support scores \(w_j\) of masses \(f_j\), set \(L_j=u^{-1}(w_j)\), \(P(z)=p_f(u(z))\) and
\[
 \mathcal L v=-(s^2 v')'+\sum_j f_jG(L_j)s(L_j)v(L_j)\delta_{L_j},
 \qquad v(0)=0,\quad (s^2v')(1)=0.                         \tag{4}
\]
At a knot the flux \(s^2v'\) jumps up by the displayed point coefficient times v when the forcing has no atom. All solutions discussed here are continuous and satisfy this interval and jump convention. The inverse is symmetric by integration by parts, and positive in the order sense by testing the negative part. Uniqueness follows from the nonnegative quadratic form containing \(\int s^2(v')^2\) and the zero boundary value at 0. Existence also follows by solving the linear equation interval by interval with arbitrary initial flux, then imposing the terminal equation. The homogeneous initial-flux coefficient cannot vanish by uniqueness.

For completeness, a perturbation of knot height in z obeys \(\dot L_j=-s(L_j)\dot u(L_j)\). Thus \(\dot s=-s^2\dot u'\). Under addition of mass at w the explicit change of P away from moving knots is \(1_{\{z<L\}}\), \(L=u^{-1}(w)\). A knot shift contributes \(f_j\dot L_j\) times a point mass to the derivative of P. Consequently
\[
 \mathcal L\dot u=G1_{[0,L]},\qquad
 \frac{d\mathcal J}{d\varepsilon}
  =\int_0^L C(w-u)-\int_0^L Gv,\qquad \mathcal L v=P C.       \tag{5}
\]
For the second identity use symmetry to move \(\mathcal L^{-1}\) onto \(P C\).

The identities may equivalently be proved without distributions by differentiating the successive smooth integral formulas on either side of each crossing and using the stated jump conditions. The primitives of continuous G are continuously differentiable. Crossing derivatives exist by strictly positive \(u'\), and the shooting terminal derivative in a is at least one by the comparison above. The implicit function theorem therefore gives the required derivatives for fixed positive masses and distinct knots, combining ties first. A new score w can be inserted as a zero-mass knot, or one can work inside its mass interval. The boundary of zero total mass follows by continuity from (3), or by direct evaluation. On closed atom intervals, shooting and inverse integrals remain Lipschitz since the initial survival stays bounded away from zero. To see this directly, arrange all distinct scores as fixed knots in score time, extend G continuously a short distance if needed, and use \(dz/d\eta=s,\ ds/d\eta=P G(z)s\) there. On each interval P is constant in score time and Lipschitz in the mass parameter. Continuous dependence by the integral equations, then the terminal shooting comparison, gives the bound. This justifies integration over the whole atom. Step discontinuities of C cause no issue because C is evaluated at fixed z in this derivation.

## 2. Dropping the tail with a controlled boundary condition

Before the current crossing \(L\), one has \(P=p\) and \(s(z)=a+pT_0(z)\). Put \(\lambda=s(L)\in(0,1]\) and \(c=pG(L)\). The function v from (5) is nonnegative. In the tail \(z>L\) the comparison function \(\lambda v(L)/s(z)\) has the same value at L, zero terminal flux, and satisfies
\[
 \mathcal L(1/s)=P G'\le0 .
\]
Indeed the ordinary flux for \(1/s\) is \(-PG\), and the atomic terms cancel exactly. Comparison on the tail gives \(v(z)\ge\lambda v(L)/s(z)\). Its right derivative at L, followed by accounting for any mass at w itself in the left flux, yields
\[
 (s^2v')(L-)\ge-\lambda c\,v(L).
\]
On [0,L] one can therefore lower-bound v by the solution with equality in this boundary condition. Write \(J=J_L\),
\[
 M(z)=\int_0^L C(t)J_{\min(t,z)}\,dt,\qquad
 \rho=\frac{\lambda c}{1+\lambda cJ}.
\]
That solution is \(p[M(z)-\rho J_z M(L)]\). The difference has constant nonnegative flux, as follows by substituting the boundary inequality. Inserting into (5), integrating by parts with \(pG=s'\), and using \(M'=(F(L)-F(z))/s^2\) gives
\[
 \frac{d\mathcal J}{d\varepsilon}\le
 B(a):=\int_0^L C(z)(w-TJ_z)\,dz,\qquad
 T=\frac{\lambda(1+cw)}{1+c\lambda J}.                       \tag{7}
\]
Indeed \(\int C(w-u)=\int F/s\), \(\int_0^L pG M=\lambda M(L)-wF(L)+\int F/s\), and \(\int_0^L pG J_z=\lambda J-w\). Equality holds for the coalesced law with \(\lambda=1\).

Now keep p,w,G fixed and increase a until the first \(\lambda=1\). This endpoint is exactly the initial value for the coalesced law. It is no smaller than the starting a by the comparison with the coalesced tail \(p1_{[0,w)}\). Along this change the pre-crossing equations and the condition \(u(L)=w\) define every quantity in (7). The path is not assumed to be that of a new physical instance. In particular \(a\ge1-g\) and \(\lambda\le1\) throughout.

## 3. The derivative that remains

Use \(D=261/100\), which bounds \(g/(1-g)\) for the chosen g. The actual H is convex and \(H(0)\le1\). Thus wherever G is differentiable and \(z>0\),
\[
 0\le -zG'(z)/G(z)=-zG(z)H'(z)\le G(z)[1-H(z)]
   \le 1-G(z)/D .                                            \tag{8}
\]
In particular \(zG(z)\) is nondecreasing. Let \(K_z=\int_0^z s^{-3}\), \(K=K_L\), and take normalized score time \(x=u(z)/w\), writing \(z(x)\) for the inverse. Define
\[
 b(x)=s(z(x))/\lambda,\quad h(x)=1/b(x),\quad
 \ell=\int_0^1 b,\quad j=\int_0^1 h,\quad r=\int_0^1 h^2 .
\]
Here h and r are local to this proof. Then \(z'(x)=w\lambda b(x)\), \(L=w\lambda\ell\), \(J=wj/\lambda\), \(K=wr/\lambda^2\). The length ratio here is \(L/(w\lambda)\). At the coalesced endpoint \(\lambda=1\) this is the normalized crossing \(L/w\) in the theorem, and \(j=J/w\) there. The larger moment cap in the rectangle argument covers additional artificial drifts by a separate estimate. Also \((\log b)'=p w G(z(x))\in[0,D]\) is nonincreasing. Thus h is nonincreasing, log-convex and ends at 1. Section 5 below certifies
\[
 1\le j\le37/20,\qquad \ell\ge61/100.                       \tag{9}
\]

Write \(\tau=cw\) and \(A=-LG'(L)/G(L)\), so that \(0\le A\le1-\tau/D\) by (8). Derivatives below are in a, defined almost everywhere. From the crossing equation,
\[
 L'=\lambda J,\quad \lambda'=1+c\lambda J,\quad
 J'=J/\lambda-2K,\quad c'=-A c\lambda J/L.
\]
In particular L increases strictly, so a null set of exceptional L causes no derivative problem. Logarithmic differentiation of T gives
\[
 E:=\lambda T'/T
  =\frac{1+2\tau r+A\tau j(j-1)/[\ell(1+\tau)]}{1+\tau j}.
                                                               \tag{10}
\]
For clarity, before normalization the terms independent of \(c'\) are \(1/\lambda-c\lambda J'/(1+c\lambda J)\). The \(c'\) coefficient in \(T'/T\) is \((w-\lambda J)/[(1+cw)(1+c\lambda J)]\).

One has \(E\le2r/j\). After cancellation it suffices that \(1+j(j-1)/(61/100)\le 2j\), which holds at the endpoints of (9) and follows in between by concavity of the difference. We used \(r\ge j^2\). The ratio \(K_z/J_z\) is a weighted mean of the nonincreasing \(1/s\) on \([0,z]\). It is at least \(K/J=r/(\lambda j)\). Hence \(2K_z-EJ_z/\lambda\ge0\).

Differentiate (7). The interior contribution to \(B'/T\) is
\(\int_0^L C(z)(2K_z-EJ_z/\lambda)\,dz\), which is at least its value with C replaced by \(C(L)\). The endpoint term is \(C(L)\lambda J(w-TJ)/T\). Multiply by \(\lambda/w^2\). The result is
\[
 \frac{\lambda B'}{w^2T}\ \ge\
 C(L)\left(2N-EM-\frac{j(j-1)}{1+\tau}\right),             \tag{11}
\]
where, with \(U(y)=\int_y^1 b(x)\,dx\),
\[
 M=w^{-2}\int_0^L J_z\,dz=\int_0^1 h(y)U(y)\,dy,\qquad
 N=\lambda w^{-2}\int_0^L K_z\,dz=\int_0^1 h(y)^2U(y)\,dy .
\]
The letter M here denotes a scalar, distinct from \(M(z)\) in §2. The boundary term follows from \(w-TJ=(w-\lambda J)/(1+c\lambda J)\). All terms are absolutely continuous in a, including the integral with step weights, so positivity almost everywhere suffices.

## 4. Two moment comparisons

First \(2N\ge j^2\). For \(y\le x\le1\), log-convexity and \(h(1)=1\) imply \(h(x)h(1+y-x)\le h(y)\). Multiply \(h(y)/h(x)\ge h(1+y-x)\) by \(h(y)\) and integrate over this triangle, reflecting x at fixed y. The right side integrates to \(j^2/2\).

Second,
\[
 jN-rM =
 \int_{y<x}\! h(y)h(x)[h(y)-h(x)][U(y)-U(x)]\,dy\,dx
 \ge (r-j^2)/D .                                              \tag{12}
\]
Indeed \(b'\le D b\) gives \(U(y)-U(x)\ge[b(x)-b(y)]/D\). The integrand then dominates \([h(y)-h(x)]^2/D\). From (10), \(0<E\le2r/j\), and the two moment estimates imply
\[
 2N-EM \ge j^2-E M_0,\qquad
 M_0=\frac{j^3/2-(r-j^2)/D}{r}.                              \tag{13}
\]
Let \(k\ge0\) be defined by \(f(k)=j\), \(f(k)=(e^k-1)/k\), \(f(0)=1\). Then \(r\ge r_0=f(2k)=j(1+kj/2)\). To see this, compare h with \(h_0(y)=e^{k(1-y)}\). Their means agree. Their logarithmic difference is convex and vanishes at one. Thus \(h-h_0\) has at most a change from positive to negative in the interior, allowing intervals of equality. Since \(h+h_0\) decreases, multiplying by this sum preserves a nonnegative integral. This gives the asserted second moment inequality.

For \(0\le\tau\le D\), the product \(E M_0\) decreases with r at fixed \(j,\ell,\tau,A\). Indeed it is a positive constant times \((a_0+b_0r)(a_1/r-1/D)\), with \(a_0,a_1>0,\ b_0\ge0\). Replace r by \(r_0\) here, where \(M_0>0\) by the checked ranges below. Use (8)–(9) to upper-bound E. The bracket in (11) is nonnegative if
\[
 j(1+\tau j)^2-M_0(j,r_0)
 \left[(1+\tau)(1+2\tau r_0)
     +(1-\tau/D)\tau j(j-1)/(61/100)\right]\ \ge\ 0 .          \tag{14}
\]
The second arithmetic check below gives strict positivity even with conservative coefficients. Thus \(B'\ge0\). Evaluating (7) at its coalesced endpoint proves (1) and (2). The empty prior mass case is \(s=1,L=w,T=1\), giving the direct increment. Finally apply the descending winner order and \(-dR=w\,dp\) as in the theorem. This uses positive scores only and permits an unused terminal rank interval.

## 5. Exact arithmetic for (9) and (14)

**Shape bounds.** Write \(k_*=\log(\lambda/a)\), so \(0\le k_*\le\log(10000/2779)\) and \(\lambda\ge(2779/10000)e^{k_*}\). Divide the interval up to \(329/256\) into steps of \(1/256\) with endpoints \(k_-,k_+\). The upper limit exceeds \(\log(10000/2779)\) by direct lower exponential comparison. Within a step let \(\lambda_-\le(2779/10000)e^{k_-}\), clipped at one. By concavity of \(\log b\),
\[
 b(x)\ge e^{-k_+(1-x)} .
\]
On \(x_i=i/512\), \(0\le i<512\), take downward values \(b_i\) of this lower comparison. Each is valid on the full cell since b increases. Improve them using
\[
 v_i=\lambda_-\,\sum_{m<i}b_m/512,\qquad
 p w G(z(x_i))\le G(v_i)\le G_+(v_i).
\]
Indeed \(z(x_i)\ge w v_i\ge pw v_i\), and \(xG(x)\) increases by (8). At \(v_i=0\) the inequality holds directly. Here \(G_+\) denotes \(g_{\rm max}/(1-g_{\rm max}E_{\rm shape})\), with \(g_{\rm max}=7221/10000\) and \(E_{\rm shape}\) the continuous secant interpolation of the shape upper rows. Use the first calculation of [the row argument](rows.md). Round \(v_i\) down and \(G_+\) up. Because the logarithmic derivative of b decreases, one obtains the next valid lower estimate
\[
 b_i\ \leftarrow\ \max\left(b_i,
       \exp\left[-\sum_{m\ge i}G_+(v_m)/512\right]\right)
\]
with the exponential rounded down. Five passes suffice. Use lower sums of \(b_i\) and upper sums of their reciprocals to prove (9). Throughout, fixed-point values are multiples of \(2^{-36}\). Exponential arguments are rounded down to multiples of \(2^{-14}\), and \(e^x\ge(1+x/65536)^{65536}\) for the used positive bases. Sixteen downward-rounded squarings on scale \(2^{60}\) give the table. The output of shape.py is
\[
 \ell\ge42635475771/68719476736,\qquad
 j\le63228206733/34359738368.
\]

**Polynomial test.** Cover the exponential moment parameter k by 9225 intervals of length \(1/8192\), since the lower Taylor sum at the last endpoint exceeds \(37/20\). Bound \(f(k)\) by the degree-14 sum of \(\sum_{m\ge0}k^m/(m+1)!\) at the lower endpoint, and by that sum plus \(2k^{15}/16!\) at the upper endpoint. The ratio of successive omitted terms is at most \(k/17<1/2\). For each resulting \(j\in[\alpha,\beta]\), use the smaller \(r_*=\alpha(1+k_-\alpha/2)\le r_0\) in (13) by the same monotonicity. Here \(M_0(j,r_*)>0\) since \(r_*\le\alpha(1+1.1262\alpha/2)\), \(\alpha\ge1\), and \(D=2.61\). For \(r_0\) itself positivity follows by the identical argument with j. Set \(M_*=M_0(\beta,r_*)\). Lower coefficients of (14) are
\[
 \begin{aligned}
 c_0&=\alpha-M_*,\\
 c_1&=2\alpha^2-M_*[1+2r_*+\beta(\beta-1)/.61],\\
 c_2&=\alpha^3-M_*[2r_*-\alpha(\alpha-1)/(.61D)].
 \end{aligned}
\]
The bracket in the last expression is checked positive. Evaluate a concave polynomial at the endpoints \(0,D\), a convex one with negative linear term at its unconstrained minimum, and a nondecreasing one at zero. The smallest certified lower value across these 9225 checks exceeds or equals \(991/50000\). This proves (14) and completes the comparison.

## Extension to prefix weights

Admit a bounded measurable nonnegative function C provided that
\[
      A_C(x)=\frac{2}{x^2}\int_0^x zC(z)\,dz\ \ge C(x)
      \quad\text{a.e. on }(0,1].
\]
Then \(A_C\) is nonincreasing since \(A_C'=2(C-A_C)/x\) locally away from zero. Conversely this derivative argument implies the test from nonincrease. In particular \(A_C(t)\ge C(L)\) simultaneously for all \(0<t\le L\) at almost every L. Multiplication of C by any bounded nonnegative nonincreasing function preserves the test by taking the latter's minimum on the prefix.

We claim that (1)–(2) above continue to hold for this C. Retain all earlier-score, true-path and prior-sublaw assumptions. Up through (7) only positivity of C is used for the adjoint boundary comparison. The forcing \(P C\) is bounded measurable. On each interval the flux is absolutely continuous, determined by an integral of this forcing. The adjoint, integration by parts and nonnegative tail comparison work unchanged. The original differentiations with respect to atomic masses integrate a bounded weight against Lipschitz hinges. For a fixed artificial label the weight is held fixed.

In the notation of §3 define
\[
 D(z)=2K_z-E J_z/\lambda,\qquad
 J_z=\int_0^z s^{-2},\quad K_z=\int_0^z s^{-3},
\]
where \(E\) is (10). The shape and moment proof using the .7137 shape table gives \(D\ge0\), by \(E\le2r/j\) and the prefix mean there. Moreover \(D(z)/z\) is nonincreasing. Indeed \(D'=h^2(2h-E/\lambda)\) with decreasing \(h=1/s\). While nonnegative this derivative decreases, since the polynomial is increasing in h there. Subsequently it is nonpositive, so the quotient keeps decreasing by \(D\ge0\). This also covers constant intervals. The endpoint limit at zero is finite. For almost every L the running integrals of \(z(C(z)-C(L))\) are nonnegative throughout [0,L]. Integrate against the decreasing nonnegative multiplier \(D(z)/z\), by parts or by its positive superlevel sets. This gives
\[
    \int_0^L C(z)D(z)\,dz\ \ge C(L)\int_0^L D(z)\,dz.
\]
It is exactly the comparison needed in (11). The endpoint L moves with \(L'=\lambda J>0\) in the initial survival a, locally bounded away from zero at fixed positive w. Thus an exceptional null set of endpoints does not invalidate the derivative in a. Absolute continuity follows from bounded C and the same positive denominator and moving endpoint estimates. (12)–(14) are unchanged. The monotone movement of (7) to \(\lambda=1\) proves the claim. Empty prior is immediate.


## A loss before sensitivity

Use the prior f of a real increment, of mass p at earlier scores at least \(w>0\), along the actual finite path. Hold the common weight C and true G fixed. Assume the prefix condition above. For \(p>0\), let L be the current crossing, \(\lambda=s(L),\ c=pG(L)\) and \(J_z=\int_0^z s^{-2}\) in the pre-coalescence notation above. The adjoint v of (5) is nonnegative. The flux \(q=s^2v'\) jumps by the relevant point coefficient times v. Apply the Green identity on \(L<z<1\) against \(1/s\), whose flux is \(-P G\) and whose operator value there is \(P G'\) after cancellation of interior atoms. Both fluxes vanish at 1. At L the jump for the mass at w cancels the disappearance of that mass from the tail P. Consequently
\[
 D=q(L-)+\lambda c v(L)
 =\lambda\int_L^1(PC/s-vPG')dz
 \ge\lambda C_m\int(x-w)_+df(x).
\]
The inequality follows from \(G'\le0\) and \(du=dz/s\). This works for bounded measurable C with essential lower bound \(C_m\ge0\), as the integral is over fixed time and the coordinate change is bi-Lipschitz.

The adjoint exceeds the zero-boundary-excess comparison on the initial interval by \(D J_z/(1+\lambda cJ_L)\), since the difference has constant flux, is zero at 0 and has that boundary excess. Thus the derivative loses at least
\[
 \frac{D}{1+\lambda cJ_L}\int_0^L GJ_z dz
\]
before the remaining nonnegative movement to the coalesced endpoint above. Integration by parts using \(s'=pG\) gives \(\int_0^L GJ_z=(\lambda J_L-w)/p\). Write \(j=\lambda J_L/w,\ \tau=cw\). We need only the uniform lower estimate below, with the loss expressed per \(w^2\int (x-w)_+df(x)\) when positive.

For the uniform version concavity of u and Cauchy–Schwarz imply \(J_z\ge u(z)^2/z\ge w^2 z/L^2\), giving \(\int GJ_z\ge gw^2/2\). In own time \(\lambda\ge (1-g)e^\tau\). With the pre-coalescence bound \(j\le37/20\), the resulting coefficient is at least
\[
 C_m g(1-g)e^\tau/[2(1+37\tau/20)]\ge C_m/12 .
\]
Indeed \(1+\tau+\tau^2/2-5(1+37\tau/20)/6\) has positive leading coefficient and negative discriminant, and \(g(1-g)\ge1/5\). No positive loss is required at empty prior, at score zero or for tied earlier scores.


## Redistribution

Choose \(0\le k_*\le C_m/12\) and \(0\le a\le1\). Extend each decreasing own score quantile w by zero to all of [0,1]. For \(s<p\) the loss under integration against \(ds\,dp\) is at least \(k_* w(p)^2(w(s)-w(p))\). This dominates the potential difference \(D(w(s))-D(w(p))\) below. Its integral is \(\int_0^1(1-2p)D(w(p))\,dp\) by interchanging the integrations. Subtract this lower loss and divide by w when passing to rank, using \(R=(1-p)w\). For a later zero score the raw loss bound is zero, while the pair difference can be strictly negative. Keep those pairs when interchanging the integrals. The resulting single potential at a zero score vanishes, so the change to rank divides only at positive scores.

For \(D(x)=-k_*x^2(a-x)_+\) with a fixed \(0\le k_*\le C_m/12,\ 0\le a\le1\), and \(u\ge v\), its increase from v to u is at most \(k_*v^2[(a-v)_+-(a-u)_+]\le k_*v^2(u-v)\). The fixed choice yields an **addition** to Q per unit rank of
\[
             k_*(2R-w)(a-w)_+ .                           \tag{15}
\]
The addition may have either sign. It is affine in R with nonnegative slope. For fixed upper R it is convex on w≤a and zero beyond a, so its maximum on any score interval is at an endpoint. The price for unused rank has no such adjustment. On a complete own distribution with constant positive score the integrated correction sums to zero. Applying (15) only when it subtracts would be invalid.
