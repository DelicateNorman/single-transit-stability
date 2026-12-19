# Stability of a silhouette from one transit

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

19 December 2026 UTC. Equal contributions as problem proposers. Proof for review.

**Question.** Can the area of the error in a recovered opaque silhouette be bounded by **some positive power** of the maximum photometric error? We fix the geometry, stellar intensity and a class of small, smooth, uniformly convex silhouettes on one side of the track. We observe a single continuous transit in one band including ingress, full overlap and egress. The limb is an exact circle.

**Results for review.** For the class in section 1, let $\epsilon$ be the sup norm of the difference of the light losses, and $d$ the area of the symmetric difference in the sky plane. We give proofs of the following statements:

- Exact noiseless data determine the silhouette. For sufficiently small positive $\epsilon$,
$$
        d\le C\left(\frac{\log\log(1/\epsilon)}
                            {\log(1/\epsilon)}\right)^{1/6}.              \tag{1}
$$
- If the uniform and square-root brightness contributions are measured separately to accuracy $\epsilon$, then $d\le C\epsilon^{1/6}$.
- For a single band the bound $d\le C\epsilon^\alpha$ is impossible for $\alpha>4/7$. Our examples also give this obstruction with the contributions measured separately.

The existence of any uniform power bound for one band remains unresolved here. The instability of an intermediate continuation step would not alone rule out a different, more stable inversion using the entire transit.

![The stellar center moves along the horizontal track. Each point of the shadow has an entry and exit time. At right, schematic envelopes show the four patches with alternating signs under reflections. The high-frequency modulation and the small amplitude scale are suppressed.](contacts.png){width=98%}

\newpage

## 1. Observation model

In star-radius and crossing-speed units let the stellar center move as $(t,0)$ relative to a fixed opaque plane set $K$. Take intensity $1+\sqrt{1-r^2}$ at stellar radius $r\le1$ and zero outside. Up to the known factor of two at disk center this is the linear limb-darkening law with coefficient $1/2$. The light loss is
$$
  L_K(t)=\int_K \mathbf1_{(t-x)^2+y^2\le1}
             \left(1+\sqrt{[1-(t-x)^2-y^2]_+}\right)\,dx\,dy .
$$
This uses the forward setting of [1, Sec. 2.1], with a specific brightness profile; see also [2–4]. No local straight-edge approximation, rotation, emission, exposure averaging or time rescaling is used. The known total stellar flux can be divided out without changing any exponent.

**Class.** Use the entry and exit times
$$
 u=x-\sqrt{1-y^2},\quad v=x+\sqrt{1-y^2},\qquad
 Q=I\times J=[-0.85,-0.75]\times[0.75,0.85].
$$
Let $D\subset Q$ be a compact convex body containing the disk of radius $0.01$ centered at $o=(-0.8,0.8)$, with $C^2$ boundary of curvature between 20 and 80 in $(u,v)$ coordinates. Define $K=\Phi(D)$ where
$$
 \Phi(u,v)=((u+v)/2,\sqrt{1-z^2}),\qquad z=(v-u)/2,\qquad
 w(u,v)=|\det D\Phi|=z/(2\sqrt{1-z^2}).
$$
We choose the positive square root throughout. The weight $w$ is smooth and bounded above and below by positive constants on $Q$. This fixes a single side of the track, excluding the usual reflection ambiguity.

These are also strictly convex bodies in sky coordinates. In fact $\|D\Phi\|<1.15$, $\|D^2\Phi\|<3.5$, $|\det D\Phi|>0.56$, by $0.75\le z\le0.85$. Along a unit-speed parametrization of the boundary of $D$, the curvature numerator of the image has a term of magnitude at least $20\cdot0.56$ from the original curvature and a possible opposing term of magnitude at most $1.15\cdot3.5$. This follows by taking the determinant of the first and second derivatives. Thus the simple closed image boundary has nonvanishing curvature of constant sign. The contact coordinates realize the exact identity
$$
                         1-(t-x)^2-y^2=(t-u)(v-t).
$$
A disk of radius $1/40$ about $o$ in contact coordinates is an interior example of the class.

For two such bodies use the signed density $g=w(\mathbf1_{D_1}-\mathbf1_{D_2})$ and $d=\int_Q|g|=|K_1\mathbin\triangle K_2|$. Write the signed light difference as $F=M+S$, where
$$
  M(t)=\int_{u\le t\le v}g,\qquad
  S(t)=\int_{u\le t\le v}\sqrt{(t-u)(v-t)}\,g .                            \tag{2}
$$
Here and below the domains of the double integrals are restricted to $Q$ and the area element is $du\,dv$. All constants are uniform over the class.

\newpage

## 2. Separating the signals by continuation

For $\operatorname{Im}\zeta>0$, use principal square roots and set
$$
  H(\zeta)=A+\int_Q\sqrt{\zeta-u}\sqrt{v-\zeta}\,g,\qquad A=\int_Q g .
$$
This function is holomorphic and extends continuously to the real line, with
$$
       \operatorname{Re}H(t)=A+S(t),\qquad H(t)=F(t)\quad(-0.75<t<0.75).
$$
Outside a point's transit interval exactly one square root is imaginary. On the common interval of full overlap both are real and $M=A$. The function extends holomorphically across that interval, so $F=0$ there implies $H=0$ everywhere in the upper half-plane. Taking real parts at $t=1$ first gives $A=0$. If $F$ vanishes for the whole transit then $M=S=0$ separately.

For a quantitative version put $\epsilon=\|F\|_\infty$. The analytic function $H(\zeta)/(\zeta+i)^2$ is uniformly bounded on the closed upper half-plane and on $[-1/2,1/2]$ is bounded by $\epsilon$. The two-constants inequality gives, for $|t|\le1$ and $0<\eta<1$,
$$
                       |H(t+i\eta)|\le C\epsilon^{c\eta}.                 \tag{3}
$$
Indeed the harmonic measure of that interval at $t+i\eta$ is
$\pi^{-1}\int_{-1/2}^{1/2}\eta/((s-t)^2+\eta^2)\,ds\ge c\eta$. Apply the subharmonic maximum principle to the logarithm of the bounded function's modulus, majorizing with the harmonic interpolation of the two log bounds. One may first shrink the interval or smooth its endpoints and truncate to a large half-disk; the divided function tends uniformly to zero at infinity. Compare [5] for the role of the a priori bound in analytic continuation.

Also $|H(t+i\eta)-H(t)|\le C\eta$ on the same real interval. Differentiate under the integral at positive height. The singular factors are bounded in absolute value by $|t-u|^{-1/2}$ or $|v-t|^{-1/2}$ times constants, integrable uniformly in $t$ since $g$ is bounded. Integrate vertically and pass to the boundary.

For $T=\log(1/\epsilon)$ large, take $\eta=2\log T/(cT)$. By (3) the real trace of $H$ is bounded by $C\log T/T$. As in the exact case use $t=1$ to recover $A$, then $S$, then $M$ using $F$. Since $M,S$ vanish outside $[-1,1]$ we get
$$
              \Delta:=\max(\|M\|_\infty,\|S\|_\infty)
                    \le C\,\log T/T .                                     \tag{4}
$$
This is a conditional estimate; no numerical continuation from noisy samples is proposed.

## 3. Two measurements of a vertical interval

For each $u\in I$ put
$$
 m(u)=\int_J g(u,v)\,dv,\qquad
 n(u)=\int_J\sqrt{v-u}\,g(u,v)\,dv .
$$
The symbols denote signed differences of column integrals. For every $C^1$ function $f$ on $J$,
$$
 \begin{aligned}
 \int_J |g(u,v)|\,dv&\le C\sqrt{|m(u)|+|n(u)|},\\
 \left|\int_J f(v) g(u,v)\,dv\right|
          &\le C\|f\|_{C^1} (|m(u)|+|n(u)|).
 \end{aligned}                                                            \tag{5}
$$

Each vertical section is an interval or empty. If one contains the other the difference has one sign and the estimates follow from $|m|$ and bounded mass. Otherwise its positive and negative parts are ordered in $v$ with just one change of sign. Choose $v_0$ separating them. Since $v\mapsto\sqrt{v-u}$ has derivative bounded below on $J$ uniformly in $u$,
$$
  \int_J |v-v_0||g(u,v)|\,dv\le C|n(u)-\sqrt{v_0-u}\,m(u)|.
$$
Testing with $f(v)-f(v_0)$ gives the second inequality. For the first, on $|v-v_0|\le r$ the mass is at most $Cr$ by bounded density. Outside it is at most $C(|m|+|n|)/r$. Optimize in $r$, or let $r\downarrow0$ for a vanishing right-hand side.

\newpage

## 4. Recovering these moments on ingress

Let $p=-0.85$, $q=-0.75$. On $p<t<q$ one has $M'=m$ and
$$
                  S(t)=\int_p^t\!\int_J (t-u)^{1/2}(v-t)^{1/2}g(u,v)\,dv\,du .
$$
Apply an Abel integral:
$$
 \begin{aligned}
 W(t)&=\int_p^t S(s)(t-s)^{-1/2}\,ds\\
 &=\int_p^t\!\int_J(t-u)B(t,u,v)g(u,v)\,dv\,du,\\
 B(t,u,v)&=\int_0^1\sqrt{\frac{r}{1-r}}\sqrt{v-u-r(t-u)}\,dr .
 \end{aligned}                                                           \tag{6}
$$
This follows by changing variables $s=u+r(t-u)$ and using Fubini. The second square root in $B$ has argument at least 1.5 throughout the domain. Thus $B$ has bounded derivatives of every fixed order there. As $B(u,u,v)=(\pi/2)\sqrt{v-u}$, differentiation twice yields, almost everywhere,
$$
 W''(t)=\frac\pi2 n(t)+\int_p^t\!\int_J
          [2B_t+(t-u)B_{tt}](t,u,v)\,g(u,v)\,dv\,du .                     \tag{7}
$$
The same formula follows by weak differentiation, so no moving endpoint of an individual vertical section has been differentiated.

Using (5) in the last integral gives
$$
 |n(t)|\le C|W''(t)|+C\int_p^t(|m(u)|+|n(u)|)\,du .
$$
By integrating this scalar differential inequality for the accumulated absolute moments (or Grönwall),
$$
                  \|m\|_1+\|n\|_1\le C(\|M'\|_1+\|W''\|_1)                 \tag{8}
$$
on $I$. In particular $\Delta=0$ forces $d=0$ by (5). Convex bodies here are closures of their interiors, and $\Phi$ is a diffeomorphism, so equality almost everywhere gives equality as closed sets.

**Uniform differentiation estimates.** The functions $m,n$ are bounded in sup norm and total variation. Indeed one can integrate in $v$ the uniform variation in $u$ of each weighted indicator: the weights are smooth and each horizontal section is an interval, hence has at most two jumps. The integral term in (7) is uniformly Lipschitz by bounded density and smooth kernel. Thus $M'$ and $W''$ enjoy uniform sup and variation bounds.

If $f^{(j)}$ has these bounds, $j=1,2$, the forward difference of order $j$ divided by $h^j$ equals the average of $f^{(j)}$ shifted by the sum of $j$ independent uniform $[0,h]$ offsets. On the truncated interval this differs from $f^{(j)}$ in $L^1$ by at most $jh$ times the variation, by the translation inequality (integrate the variation measure between the two arguments). The missing right strip also costs $O(h)$. Hence
$$
                     \|f^{(j)}\|_1\le C(h^{-j}\|f\|_\infty+h).
$$
In our applications $M,W$ have the required absolutely continuous lower derivatives by (2) and (6), and $\|M\|_\infty+\|W\|_\infty\le C\Delta$. Choosing $h=\Delta^{1/(j+1)}$ for sufficiently small positive $\Delta$ gives
$$
                 \|M'\|_1\lesssim\Delta^{1/2},\qquad
                 \|W''\|_1\lesssim\Delta^{1/3}.
$$
Thus (5), Cauchy–Schwarz in $u$ and (8) give
$$
                             d\le C\Delta^{1/6}.                          \tag{9}
$$
This proves the separate-contributions estimate, as well as (1) by (4). All constants depend only on the fixed geometry and intensity convention. Only the ingress and full-overlap portions were needed for uniqueness (with the continuation carried out mathematically); the question gives the solver the entire signal.

\newpage

## 5. Smooth examples hiding high frequencies

We construct two admissible silhouettes for each large positive integer $l$ such that
$$
                   d_l\gtrsim l^{-2},\qquad
                   \Delta_l\lesssim l^{-7/2}.                             \tag{10}
$$
This implies the obstruction for a single band as well since $\epsilon_l\le2\Delta_l$. In particular a uniform power bound with exponent $\alpha$ would require $2\ge7\alpha/2$.

Take a circle $p(\theta)=o+R e(\theta)$ in contact coordinates, with $R=1/40$, $e(\theta)=(\cos\theta,\sin\theta)$. Here $p$ denotes a point rather than an endpoint of $I$. Choose a nonzero smooth nonnegative cutoff $\chi(\theta)$ invariant under reflection in either coordinate axis through $o$, supported strictly away from the axes, for example a smooth bump near $\pi/4$ and its three reflections.

Put
$$
 a_l(\theta)=\frac{\chi(\theta)\sin(2l\theta)}{R\, w(p(\theta))},
 \qquad D(\tau)=\{o+r e(\theta):0\le r\le R+\tau a_l(\theta)\}.
$$
The two bodies are the images of $D(\pm h_l)$ where $h_l=c l^{-2}$ and $c>0$ is a sufficiently small fixed constant. Indeed $\|a_l^{(j)}\|_\infty=O_j(l^j)$, so for $|\tau|\le h_l$ the radial graphs are uniformly close in $C^2$ to the circle by choosing $c$ small. Positive curvature and the strict margins of the reference disk give all class conditions, with a single $c$ for every $l$. As the Jacobian and radii are bounded below, the symmetric difference has area at least a constant times $h_l\int\chi|\sin(2l\theta)|d\theta\gtrsim h_l$. For the last inequality one may integrate over a fixed interval with $\chi$ bounded below.

### The linear terms

Let $T_t(u,v)$ denote either point response in (2), including the time gate but not $w$. Write $P_t(\tau)=\int_{D(\tau)}w T_t$. At zero,
$$
                   P_t'(0)=\int_0^{2\pi}
                 \chi(\theta)\sin(2l\theta)\,T_t(p(\theta))\,d\theta .      \tag{11}
$$
The moving-boundary formula follows by radial integration and dominated convergence since for each $t$ the possible jump points on the reference circle have angular measure zero. The weight in $a_l$ cancels the polar area factor and $w$.

For the uniform part, the derivative vanishes for all $t$. Before midtransit ($t\le0$) the gate depends only on $u$, so reflection keeping $u$ fixed cancels the integral. After midtransit it depends only on $v$, and the other reflection cancels it. The sine changes sign under both reflections.

For the square-root part,
$$
                          \sup_t |P_t'(0)|\lesssim l^{-3/2}.              \tag{12}
$$
To see this, for $-1\le t\le0$ the only nonsmooth factor is $\sqrt{(t-u(\theta))_+}$. On each supporting arc change variables to $u$, since $|u'(\theta)|$ is bounded below there. The amplitude apart from this factor is smooth with two uniformly bounded derivatives and compact support away from the ends of the coordinate chart. The phase $2\theta(u)$ has derivative bounded away from zero and bounded higher derivatives. The contribution within $1/l$ of $t$ is $O(l^{-3/2})$ by absolute value. On $u<t-1/l$, integrate by parts twice using the phase derivative. The boundary terms are $O(l^{-1}l^{-1/2}+l^{-2}l^{1/2})$ and the integral is bounded by
$$
                C l^{-2}\left(1+\int_{1/l}^2 z^{-3/2}\,dz\right).
$$
The amplitude can be extended by zero off its compact supporting arc, or the estimates applied on that arc with vanishing endpoint terms. For $0\le t\le1$ use $v$ instead. Outside those times there is no response.

\newpage

### Uniform control of the nonlinear remainder

It would not be valid to differentiate a moving jump three times pointwise in the original polar integral. We instead use a graph at fixed $u$ when $t\le0$. Enclose each supporting arc in a slightly larger compact subarc of an open quadrant. On it set
$$
 U(\theta,\tau)=o_1+(R+\tau a_l(\theta))\cos\theta,\qquad
 V(\theta,\tau)=o_2+(R+\tau a_l(\theta))\sin\theta .
$$
The map $U$ has a fixed image interval and $|U_\theta|$ uniformly bounded below, using the cutoff near the endpoints. Write $\theta=\theta(u,\tau)$ for its inverse and $V_*(u,\tau)=V(\theta(u,\tau),\tau)$. For $|\tau|\le h_l$,
$$
        |\partial_\tau V_*|\le C,\qquad
        |\partial_\tau^2 V_*|\le Cl,\qquad
        |\partial_\tau^3 V_*|\le Cl^2 .                                   \tag{13}
$$

Indeed the first and second angular derivatives of $U,V$ are $O(1)$ and their third angular derivatives $O(l)$. They are affine in $\tau$ at fixed angle, with mixed derivatives $\partial_\theta^j\partial_\tau$ of size $O(l^j)$ for $j=0,1,2$. The first two implicit derivatives of $\theta(u,\tau)$ have sizes $O(1),O(l)$. For the third, writing dots for derivatives at fixed $u$,
$$
 U_\theta\dddot\theta=-U_{\theta\theta\theta}\dot\theta^3
       -3U_{\theta\theta}\dot\theta\ddot\theta
       -3U_{\theta\theta\tau}\dot\theta^2-3U_{\theta\tau}\ddot\theta .
$$
This gives $O(l^2)$, and composition with $V$ gives (13).

On each arc the change in $P_t$ from zero parameter is, with a fixed sign for the upper or lower endpoint, the integral in $u$ of
$$
                  \int_{V_*(u,0)}^{V_*(u,\tau)}
                                w(u,v)T_t(u,v)\,dv .
$$
The $\tau$-independent factor in $u$ is a bounded step or truncated square root. In $v$ the integrand has two uniformly bounded derivatives since $v-t\ge0.75$. Thus (13) gives a bound $Cl^2$ for the third parameter derivative of the integrated signal. There are only four supporting patches in our construction. At $t\ge0$ exchange the coordinate roles. Hence for either signal
$$
 P_t(h_l)-P_t(-h_l)=2h_lP_t'(0)+O(h_l^3 l^2)=2h_lP_t'(0)+O(l^{-4})
$$
uniformly, proving (10) with (11)–(12). In particular these pairs are not just null directions of the derivative.

## 6. What is still missing

The separate-contributions estimate uses only ingress. Analytic continuation gives one way to extract these contributions from a single light curve, but it ignores possible joint constraints from egress. Conversely the four-arc construction cancels the entire linear response of the uniform term while giving only a power estimate, not a superalgebraically close pair for the mixed signal. Thus it does not disprove all positive exponents.

A useful equivalent negative certificate is a sequence of distinct pairs with $d_j\to0$ and $\epsilon_j=o(d_j^m)$ for every fixed $m>0$. Such a sequence contradicts every power bound. Conversely, if no such bound holds, for each integer $j$ choose a pair with $d_j> j\epsilon_j^{1/j}$. Boundedness of $d_j$ gives $\epsilon_j\to0$ and (1) then gives $d_j\to0$, so $\epsilon_j<(d_j/j)^j$ gives the claim.

\newpage

## 7. A numerical stress test

For reproducibility use $\chi=(-\cos 4\theta)_+^6$ on the four patches and $c=10^{-6}$ in section 5. This $C^5$ cutoff has more than the three derivatives needed. The examples use $\ell=8,16,32,64,128$ (the index $l$ above). The class margins can be checked directly. On the reference circle $1/(R w)$ and its first two angular derivatives are bounded in absolute value by 72, 6 and 8 respectively: differentiate $2\sqrt{1-z^2}/(Rz)$ using $0.78<z<0.82$, $|z'|,|z''|\le0.018$. For the cutoff the bounds are 1, 24 and 576. The product rule then gives
$$
       |r-R|<2\cdot10^{-6},\qquad |r'|<5\cdot10^{-5},\qquad |r''|<0.002
$$
for all the interpolating radial graphs and $\ell\ge8$. In the polar curvature formula
$(r^2+2(r')^2-rr'')/(r^2+(r')^2)^{3/2}$ this leaves strict margins to both class limits. The contact coordinates are monotone on each patch since the unperturbed coordinate slopes there have magnitude at least $R\sin(\pi/8)$.

The computation integrates only the signed strips between the two boundaries, to avoid subtracting two whole transit curves. The sample grid includes both contact intervals and midtransit. A maximum on this grid is a **lower** bound on the true peak in exact arithmetic, not an upper bound. The uniform upper bounds in section 5 are analytic. The computation is a check of scale and cancellations only.

For the runs in check_output.txt the sky-plane areas differ by approximately $1.95\cdot10^{-8}$ at $\ell=8$ and $7.63\cdot10^{-11}$ at $\ell=128$. The corresponding sampled peaks of $|F|$ in the unnormalized units of section 1 are approximately $1.26\cdot10^{-12}$ and $4.89\cdot10^{-17}$. A second integration, clipping the signed radial strips at each fixed angle rather than solving for contact angles on each intermediate curve, checks all five peak samples in reverse.txt.

## References and scope

1. S. Tada, [A Radon Transform Perspective on Exoplanet Transits](https://doi.org/10.3847/1538-3881/ae9947), 2026. [Preprint](https://arxiv.org/abs/2608.13163v2), Secs. 2–4 and Appendices B–C. The two Fourier slices are a straight-edge limit. We keep the circular limb exactly.
2. E. Sandford, D. Kipping, [Shadow Imaging of Transiting Objects](https://doi.org/10.3847/1538-3881/aaf565), 2019. [Preprint](https://arxiv.org/abs/1812.01618v1), Sec. 2, in particular the qualification on limb darkening for the arc degeneracy. The model here does not permit arbitrary opacity redistribution.
3. G. Nachmani, T. Mazeh, N. Sochen, [COD: An Algorithm for Shape Reconstruction of Transiting Celestial Bodies through Topological Optimization](https://arxiv.org/abs/2202.02604v1), 2022. The discrete approximate convexity constraints are different from the continuum contact-coordinate class above.
4. G. Shukla et al., [Deep-learning recovery of the projected shapes of transiting objects from light curves](https://arxiv.org/abs/2612.19266v1), December 2026. Eq. (1) includes our brightness law after normalization. Their experiments use central transits. See Sec. 7.2 on degeneracies and limitations.
5. L. N. Trefethen, [Quantifying the ill-conditioning of analytic continuation](https://arxiv.org/abs/1908.11097v1), 2019. Context for the continuation step, not a result on the transit inverse problem.
