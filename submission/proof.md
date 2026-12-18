# A quadratic time scale at the mixed Yang–Mills mirror

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90264 / Partial result / 18 December 2026

## 1. Result and scope

On the unit round hemisphere $M=S^3_+$ with cylinder metric
$-dt^2+g$ take a smooth $SU(2)$ Yang–Mills field on the trivial
bundle with $\iota_n(F+*F)=0$ at the wall, as in [1].
Here $F=dA+A\wedge A$, $D^\mu F_{\mu\nu}=0$, and $*$ uses
$dt\wedge\mathrm{vol}_g$. Take the positive component norm on
spacetime two-forms counting each independent component once, and
the color metric $-2\operatorname{Tr}(XY)$. Write
$$
 J(t)^2=\int_M\big(|D_tF|^2+|D_xF|^2+2|F|^2\big)\,dV_g .
$$

**Theorem.** There are universal $c,C,j_*>0$ such that on any
smooth slab $[t_0,t_0+T]$, if $0<j=J(t_0)\le j_*$, then
$$
 \begin{aligned}
 |J(t_0+2\pi)^2-j^2|&\le C j^4 &&(T\ge 2\pi),\\
 |J(t_0+t)-j|&\le C(j^2+t j^3)
 &&(0\le t\le\min(T,cj^{-2})).
 \end{aligned}                                             \tag{1}
$$
Shrinking $j_*,c$ if necessary one has $j/2\le J(t_0+t)\le3j/2$
on the second interval. In particular a global orbit needs at
least time $cj^{-2}$ to double from sufficiently small $j$.
This estimate depends on no higher norms, and assumes no symmetry.

Our [1] gave an exponential estimate in terms of the conserved
curvature norm $K$ and exhibited positive instantaneous growth of
$J^2$ of cubic order. Here the entire cubic contribution cancels
over one linear period, giving relative stability for $t=o(j^{-2})$
as $j\to0$. For $K$ comparable to $j$, the exponential bound with
rate $O(K+K^2)$ only gives a time scale of order $j^{-1}$ for
control by a fixed multiple. Our estimate is complementary when
$K\ll j$. It neither constructs global solutions nor decides
unboundedness on a *single* orbit at arbitrarily late times.

The boundary family is motivated by [2]. The proof uses both
polarizations of Maxwell on the sphere [3, 4], not a magnetic
spherical ansatz. See also [5] on the role of isometries in AdS
selection rules for scalar modes. Here there is a separate
discontinuous coefficient, and we must estimate the replacement
of a nonlinear field by a free one in the energy regularity of
the problem.

## 2. A cubic identity without a boundary term

Translate the slab to start at time zero. As in [1], put
$$
 G=(F+*F)/\sqrt2=dt\wedge P+*_3 Q .
$$
Thus $P=(E+B)/\sqrt2$, $Q=(B-E)/\sqrt2$ when
$F=dt\wedge E+*_3B$. This is an orthogonal change for the
positive norm, parallel under $D$. The wall condition is
$P_n=0,\ Q_{\rm tan}=0$. The Yang–Mills and Bianchi equations
give $d_A G=0$, $D^\mu G_{\mu\nu}=0$.

For a curvature input $R$ define
$$
 H(R,U)_{\mu\nu}=[R^\lambda{}_\mu,U_{\nu\lambda}]
                  +[R^\lambda{}_\nu,U_{\lambda\mu}],
$$
raising indices here with the Lorentz metric. Applying $D^\lambda$
to the cyclic equation and commuting through the divergence gives
$$
 (D_t^2-D^iD_i+2)G=H(F,G).
$$
Indeed the two gauge commutators are those in $H$; the round
spatial Hodge curvature on degrees $p=1,2$ is $p(3-p)=2$, with
no mixed time curvature. For a derivative array $V$ write
$$
 \mathcal B(R,U,V)=\langle H(R,U),V_t\rangle+
                 \sum_{i=1}^3\langle [R_{ti},U],V_i\rangle,
$$
using positive contractions in an orthonormal frame. Then
$$
 \tfrac12 (J^2)'=\int_M\mathcal B(F,G,DG).                 \tag{2}
$$
To check it, differentiate the spatial derivative term, commuting
$D_t$ past $D_i$ to get the second term in $\mathcal B$, then
integrate by parts. The boundary term is
$\langle D_tG,D_nG\rangle=0$. In fact the tangential components
of $D_nG$ vanish by the cyclic identity since the wall is totally
geodesic and $G$ with a normal slot vanishes there. The components
of $D_tG$ with a normal slot vanish for the same boundary data.
This argument includes tangential slots in the time direction.

The scalar inequality $|\nabla|G||\le |D_xG|$ and Sobolev embedding
on $M$ give $\|G\|_6\le C J$. Thus $|(J^2)'|\le C J^3$ by Hölder.
In particular for $0\le t\le \min(T,2\pi)$ and small $j$,
$$
 J(t)\le 2j,\qquad |J(t)-j|\le C j^2.                       \tag{3}
$$
This follows by direct comparison, or a first crossing argument;
zero data stay zero. We use no long-time a priori estimate in
proving (1).

Reflect $G$ by spatial tensor pullback across the equator to
$S^3$. Because the normal slots vanish it matches continuously.
Write $\sigma=1$ on the original half, $-1$ on the other. With a
potential reflected by the same pullback, the curvature on the
two open halves is
$$
 R_\sigma(G)=\frac{G-\sigma *G}{\sqrt2}.                    \tag{4}
$$
Indeed $*^2=-1$ on spacetime two-forms and reflection reverses
orientation. The two halves give equal integrals in (2), so
$$
 (J^2)'=\int_{S^3}\mathcal B(R_\sigma(G),G,DG).             \tag{5}
$$
This equality holds also after any common gauge change of all the
arguments, whether or not the gauge is reflection symmetric.
We do not assert a source-free Yang–Mills equation across the
equator, or differentiate (4).

## 3. Comparison in one derivative

We prove on $0\le t\le 2\pi$ when this slab exists that in a
suitable gauge on the double there is an ordinary source-free,
color-valued Maxwell field $U$ on the round cylinder with
$$
 \begin{aligned}
 \|G\|_{H^1}+\|U\|_{H^1}+\|DG\|_2+\|\nabla U\|_2&\le Cj,\\
 \|G-U\|_{H^1}+\|DG-\nabla U\|_2&\le Cj^2 .
 \end{aligned}                                             \tag{6}
$$
Here $H^1$ is spatial using the background connection, $\nabla$
on the derivative arrays includes time but no gauge term, and
the bounds are uniform on the slab. All Sobolev estimates below
are on fixed smooth compact manifolds.

**Starting gauge.** On $M$ use temporal gauge, with initial spatial
radial gauge in stereographic ball coordinates based at the pole.
These are obtained by smooth parallel transport first at time zero
along straight radii and then along time lines. The chart metric
is uniformly equivalent to Euclidean. At zero the spatial potential
$a$ satisfies
$$
 a_i(x)=\int_0^1 s x^l F_{li}(sx)\,ds
$$
by differentiating $s a_i(sx)$ and using the radial condition.
Consequently $\|a(0)\|_6\le C\|F(0)\|_6$: the dilation cost is
at most $s^{-1/2}$ in $L^6$, integrable with the displayed weight.
Since $\partial_t a=E$, (3) bounds
$\|a\|_6+\|\partial_t a\|_6\le Cj$ throughout the period.

Reflect this potential. A normal jump is allowed: the spatial
exterior derivative has **no** surface measure because the jump
one-form is normal, so its wedge with the conormal vanishes.
Thus $d a+a\wedge a$ is the spatial part of (4) distributionally.
The reflected $a$ is $C^1$ in time into $L^6$. The reflected $G$
is continuous, piecewise smooth and has both first-order covariant
Maxwell equations weakly, by matching traces and the equations
on each side. In particular this construction does not need
simultaneous temporal and wall-normal gauges.

**Small Coulomb change.** We give the analytic details to specify
which smallness is used. Let $\delta$ be spatial codifferentiation
and let $\Delta_0=\delta d$ on mean-zero functions on the full
sphere. Use the standard $L^p$ elliptic estimates on a smooth closed
manifold:
$$
 \|\Delta_0^{-1}\delta b\|_{W^{1,p}}\le C_p\|b\|_p,\qquad
 \|b\|_{W^{1,p}}\le C_p(\|db\|_p+\|\delta b\|_p+\|b\|_p)
 \quad(1<p<\infty).
$$
The second also gives regularity for distributional $d,\delta$
in $L^p$. These are the negative-order Poisson and first-order
Hodge estimates; equivalently apply the order $-1$ operators
$\Delta_0^{-1}\delta$ and $(d+\delta)\Delta_{\rm Hodge}^{-1}$
on the complements of harmonic forms, with the harmonic part
controlled by $\|b\|_p$.

For $a\in L^6$ small solve for mean-zero $\mathfrak{su}(2)$-valued
$u\in W^{1,6}$ by setting $v=\exp u$ and requiring
$$
 \Delta_0^{-1}\delta\big(v^{-1} a v+v^{-1}dv\big)=0.
$$
This is a smooth Banach-space map into mean-zero $W^{1,6}$ since
$W^{1,6}$ embeds in $L^\infty$ and is an algebra. Its $u$
derivative at $(0,0)$ is the identity. Thus the implicit function
theorem gives a smooth solution map with bounded first derivative
in a smaller ball. Uniformly on our time interval
$$
 \|u\|_{W^{1,6}}+\|\partial_t u\|_{W^{1,6}}\le Cj.
$$
In this gauge the spatial connection $b=v^{-1} a v+v^{-1}dv$
has $\delta b=0$ and $\|b\|_6\le Cj$. The temporal component
$b_0=v^{-1}\partial_t v$ is $O(j)$ in $W^{1,6}$.
Write $G$ also for the conjugated field. Curvature covariance and
the first-order equations hold weakly after this change. For
instance, the spatial curvature identity follows by the product
rule for $d(v^{-1}av)$ and $d(v^{-1}dv)$; one may approximate $v$
by smooth exponentials in $W^{1,6}$, using $da\in L^3$ and
uniform convergence. The first-order equations require just one
derivative of $v$.

Now
$$
 db=R_\sigma(G)_{\rm spatial}-b\wedge b
$$
is $O(j)$ in $L^3$, since the first term is $O(j)$ in $L^6$
and $j$ is small. The Hodge estimate for $p=3$ gives $W^{1,3}$,
hence $L^{12}$, control of $b$ by $Cj$. This improves $db$ to
$L^6$ and a second application gives
$$
 \|b\|_{W^{1,6}}+\|b_0\|_{W^{1,6}}\le Cj.                   \tag{7}
$$
Only one derivative of the potential was taken. In particular
a jump of the curvature itself does not violate the estimate.
From the covariant bounds, (7) and $G\in L^6$ we have
$\|G\|_{H^1}+\|\partial_t G\|_2\le Cj$.
Furthermore each product of a connection component with $G$
is $O(j^2)$ in spatial $H^1$, since
$W^{1,6}\cdot H^1\subset H^1$ by Hölder and Sobolev.

**Free evolution.** On one-forms put $\mathcal C=*_3 d$. In the
new gauge the first-order equations, with connection terms moved
to the right, give
$$
 \begin{aligned}
 \partial_t(P,Q)&=(-\mathcal C Q,\mathcal C P)+L,\quad
                      \|L\|_{H^1}\le Cj^2,\\
 \|\delta P\|_2+\|\delta Q\|_2&\le Cj^2.
 \end{aligned}                                             \tag{8}
$$
Indeed all errors are algebraic contractions of the products just
estimated. Project the initial pair onto coclosed one-forms with
$I-d\Delta_0^{-1}\delta$ in each slot. The correction is $O(j^2)$
in $H^1$ by scalar $H^2$ regularity and (8). Use these projected
data for $U$ under the free system, i.e. $L=0$.
Curl is self-adjoint and commutes with the Hodge Laplacian
(also zero on exact forms); on each finite Laplacian eigenspace
the pair evolution is orthogonal. Thus the free group on all
pairs is unitary in the Hodge $H^1$ norm, equivalent to the
ordinary one, and preserves coclosedness. Integrating (8)
by variation of constants costs at most $2\pi Cj^2$ in this
norm for the source, proving the spatial comparison in (6).
One can apply this argument on finite spectral projections and
pass to the limit. The equations then give the temporal derivative
comparison in $L^2$, and the products in (7) allow replacing
ordinary derivatives of $G$ by covariant ones. This proves (6).

## 4. Frequencies and two selection rules

We record the representation content of the free modes so that
the spatial cancellation, which does not follow from integer
spacing alone, can be checked. Work over $\mathbb C$ and use
$S^3=SU(2)$ with its unit round metric. Label irreducible
representations of the two rotation factors by their spins
$(p,q)$, using the double cover $SU(2)\times SU(2)$ of $SO(4)$.
The transverse modes at absolute frequency $k$ are of types
$$
 (k/2,k/2-1),\qquad(k/2-1,k/2),\qquad k=2,3,\ldots .       \tag{9}
$$
In particular their spin sum is $k-1$, and spatial antipodal
pullback acts as $(-1)^k$.

Here is a derivation in the conventions of [3, Section 3].
Take a left-invariant orthonormal frame $X_a$ with
$[X_a,X_b]=2\epsilon_{abc}X_c$. Scalar functions decompose into
$(p,p)$ with $2p=0,1,\ldots$ by the matrix coefficient
decomposition of $SU(2)$. One-form coefficients in the dual
frame acquire an extra spin one on the right. Thus $q$ ranges
from $|p-1|$ to $p+1$ in unit steps by spin addition. We recall
that the spin-$p$ weights run from $-p$ to $p$ in unit steps:
multiplying the two weight sums and peeling off successive
highest-weight sums gives precisely the spin addition rule.
The center $-1$ in the left factor is the antipodal map and
acts by $(-1)^{2p}$.

For completeness in this frame (choosing its orientation)
$$
 (\mathcal C f)_a=\epsilon_{abc}X_b f_c-2f_a .
$$
The first term differentiates coefficients and the second
comes from the brackets of the frame. The right infinitesimal
action on the coefficients is $X_b+S_b$ with
$(S_b f)_a=2\epsilon_{abc}f_c$, by Lie differentiation.
Define the Casimir $C(Z)=-\sum_b Z_b^2/4$. Then
$$
 \mathcal C=C(X)-C(X+S),\qquad
 \mathcal C|_{(p,q)}=p(p+1)-q(q+1)
$$
since $C(S)=2$. Reversing orientation changes only the overall
curl sign. Zero curl has no coclosed component by absence of
harmonic one-forms on $S^3$. Nonzero curl eigenforms are
coclosed and have $q=p+1$ or $p-1$, hence absolute curl
eigenvalue $2(p+1)$ or $2p$, respectively. By the paired free
equations this is the absolute time frequency, proving (9).
Equivalently the coexact vector harmonics in [4, (16)–(20)]
of degree $k-1$ have Hodge eigenvalue $k^2$ after adding Ricci
curvature two to the positive rough Laplacian.

**Period identity.** For every free field as in (6),
$$
 \int_0^{2\pi}\int_{S^3}
       \mathcal B(R_\sigma(U),U,\nabla U)\,dV\,dt=0.         \tag{10}
$$
It suffices first to use finite mode sums. For the term containing
$\sigma$, let $\mathcal A$ denote spatial antipodal pullback,
preserving orientation in dimension three. By (9),
$\mathcal A U(t)=U(t+\pi)$. The same holds under covariant
background differentiation or the star operation.
The spatial integral with $\sigma$ thus changes sign upon
$t\mapsto t+\pi$ because the antipodal map interchanges
hemispheres. Its time integral vanishes. This step needs no
smoothness of $\sigma$.

For the remaining term, time integration requires three signed
frequencies to sum to zero. After relabeling their absolute values
satisfy $k_3=k_1+k_2$. The spatial integral on the **full**
sphere is an $SO(4)$-invariant trilinear form on the input modes:
the metric contractions and background covariant derivative
commute with isometries, color indices carry trivial spatial
action, and a time derivative only multiplies by a scalar.
Use complex multilinear extension of the real contractions.
A nonzero invariant would require both
$p_3\le p_1+p_2$ and $q_3\le q_1+q_2$, by spin addition in
the two factors (the dual spins are the same). But
$$
 p_3+q_3=k_3-1>k_1-1+k_2-1
            =p_1+q_1+p_2+q_2 .
$$
Thus each resonant trilinear form vanishes. The derivative here
does not change this test: we apply the form to the *input*
representation with differentiation built into the equivariant
map. Both polarizations obey the same strict inequality.

Finite spectral sums converge to $U$ in spatial $H^1$ uniformly
in time and the derivative arrays converge in $L^2$ uniformly,
by the free evolution. The trilinear integral is continuous in
these norms by the spatial $L^4,L^4,L^2$ inequality and bounded
$\sigma$. This proves (10) without interchanging an uncontrolled
triple sum and an integral.

## 5. Accumulation on a single orbit

Equations (5) and (10) can now be subtracted over a full period.
Expand the difference of trilinear expressions one slot at a time.
The two undifferentiated inputs have $L^4$ norm $O(j)$ with
differences $O(j^2)$ by (6) and Sobolev embedding. Multiplication
by $\sigma$ preserves this estimate. The derivative inputs have
the same respective orders in $L^2$. Thus the difference of the
spatial integrals is $O(j^4)$ at every time in this period.
This proves the first estimate of (1).

For the iteration, put $j_n=J(2\pi n)$. All constructions may be
restarted since the equation, the wall condition and $J$ are
gauge invariant, and the constants in (3)–(10) are uniform.
While $j_n\le2j$ (take $2j$ below the one-period threshold),
each completed period costs at most $16C j^4$ in $J^2$.
If there were a first endpoint above $2j$ with $2\pi n\le
cj^{-2}$, summing these bounds *through* that endpoint would
give $|j_n^2-j^2|\le(16C c/(2\pi))j^2$, impossible for small
$c$. Thus for all these endpoints
$|j_n-j|\le 16C n j^3$ by division by $j_n+j\ge j$.
A final piece of length less than $2\pi$ costs $O(j^2)$
in $J$ by (3), also when no full period fits. This proves (1)
and the stated two-sided bound by a last choice of small constants.

The iteration does not say that the fourth-order change has
a favorable sign or that the resulting bounds can be summed to
infinite time. In particular the positive initial derivative
example of [1, growth.md] is compatible with (1).

## 6. Finite checks

The accompanying check.py checks both spin triangles for every
pair of incoming frequencies from 2 through 64, all three
polarization choices independently binary. All 31,752 exact
sum-frequency triples are excluded. Lowering the outgoing
frequency by two permits 23,562 triples by the triangle tests;
permission alone does not imply nonzero coupling.

A separate calculation uses ambient coordinates in $\mathbb R^4$.
Take $L=x_i+i x_j$ and $M=x_a\pm i x_b$ on distinct axes and
real or imaginary parts of
$$
 L^{k-2}(L\nabla M-M\nabla L).
$$
The script checks tangency, divergence and squared curl
$k^2$ by exact polynomial operations. Ambient divergence here
agrees with spherical divergence by tangency and homogeneity.
Curl uses the ambient alternating tensor and the radial unit
normal. At frequencies $m,n,m+n$ it integrates two representative
invariant trilinears, the oriented volume of three fields and
$\langle\nabla_U V,W\rangle$. The latter can use the ambient
derivative because $W$ is tangent. Full-sphere normalized
monomial integrals vanish with any odd power; for powers
$2a_i$ they are
$\prod_i(2a_i-1)!!/[2^{\sum a_i}(1+\sum a_i)!]$
by Gaussian polar coordinates.

For the fixed sample, 966 of 1,000 integrands are nonzero
polynomials, yet all the integrals vanish. Total degree is even,
also checking cancellation against the antipodally odd sign.
An anisotropic weight $x_4^2$ breaks 72 vanishings. A nonresonant
frequency triple $(2,2,2)$ also gives a nonzero spatial control.
These are checks of the selection mechanism only. They do not
simulate the nonlinear equation or certify the analytical estimates.

## Sources

1. X. Zhang and Z. Cui, Physics Commons [PC-90264, proposal #2575](https://github.com/OpenRSI-Foundation/physics-commons/issues/2575), [fixed materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/118079bb09866215ef32633c075c2e107fbce3b3/mirror), especially statement.md, double.md, cones.md, growth.md and sector.md.
2. R. M. Wald and X. Wang, [Alternative Boundary Conditions in Asymptotically Anti-de Sitter Spacetimes](https://arxiv.org/pdf/2609.10805v3), Section III C and Eqs. (73), (83).
3. O. Lechtenfeld and G. Zhilin, [A new construction of rational electromagnetic knots](https://arxiv.org/pdf/1711.11144v2), Section 3, especially Eqs. (3.1)–(3.7) and (3.18)–(3.20).
4. L. Lindblom, N. W. Taylor and F. Zhang, [Scalar, Vector and Tensor Harmonics on the Three-Sphere](https://arxiv.org/pdf/1709.08020v1), Eqs. (15)–(20).
5. O. Evnin and R. Nivesvivat, [AdS perturbations, isometries, selection rules and the Higgs oscillator](https://arxiv.org/pdf/1512.00349v4), introduction, for related selection rules in scalar problems.
