# Two shifted sinusoidal Navier walls

## Domain and objective

Take viscosity one in $0\le x<2\pi$, $-h<y<h$, with $h>0$. The velocity $(u,v)$ and the residual pressure $p$ are periodic in $x$, with the pressure normalized to mean zero. Solve
$$
 -\Delta(u,v)+\nabla p=(1,0),\qquad u_x+v_y=0.
$$
At $y=h,-h$ respectively let $b_+(x)=b(1-\varepsilon\cos(x+\theta))$ and $b_-(x)=b(1-\varepsilon\cos x)$, $b>0$, $0<\varepsilon<1$. Impose $v=0$ and $u=-b_\pm\partial_\nu u$ with outward normal $\nu$. This is the transverse configuration. The variations run along the pressure gradient. Write $\langle\cdot\rangle$ for the average over $x$.

The flow rate $Q=\int_{-h}^h u\,dy$ is independent of $x$ by incompressibility. We ask if it increases strictly with $\theta$ from 0 to $\pi$.

We establish a unique minimum at zero and strict increase throughout the interval whenever
$$
 \varepsilon^2\le(1-\varepsilon^2)^{3/2}\quad\text{or}\quad h\ge9/5 .
$$
Both statements are uniform in $b$.

## 1. Boundary reduction

The weak problem on periodic, divergence-free velocities with vanishing normal trace has energy form $\int|\nabla U|^2+\sum_\pm\int |u|^2/b_\pm$. It is coercive by the trace Poincaré inequality since the positive slip lengths are bounded above. This gives existence and uniqueness, with smooth traces by elliptic regularity. Equivalently, the convergent Fourier construction below gives smooth traces and a solution.

Reflection in the midplane combined with $x\mapsto -x-\theta$ and reversal of the forcing maps the solution to one with the same forcing. More explicitly $U'(x,y)=U(-x-\theta,-y)$, $p'(x,y)=-p(-x-\theta,-y)$ solve the original problem. Hence the mean wall velocities coincide. Since $-\partial_{yy}\langle u\rangle=1$, the mean of $-\partial_\nu u$ at either wall is $h$. Denote the common mean wall speed divided by $bh$ by $W$. Then
$$
 Q=2h^3/3+2bh^2 W .
$$

Let $q_n$ be the two-component coefficient of $e^{inx}$ in $-\partial_\nu u/h$ at the walls, upper wall first. In particular $q_0={\bf1}$. For $n\ge1$, the outward derivative at the walls of this Fourier mode is $\Lambda_n$ times its tangential boundary velocity. Its eigenvalues at symmetric and antisymmetric wall velocities are
$$
 L_n=\frac{2n\sinh^2 t}{\sinh t\cosh t-t},
 \qquad H_n=\frac{2n\cosh^2 t}{\sinh t\cosh t+t},\qquad t=nh .
$$
Indeed with stream function $\psi$ the velocity mode is $(\psi',-in\psi)$, $(\partial_{yy}-n^2)^2\psi=0$, $\psi(\pm h)=0$. Use $\psi=y\cosh(ny)-h\coth(t)\sinh(ny)$ for the symmetric trace and $\psi=y\sinh(ny)-h\tanh(t)\cosh(ny)$ for the antisymmetric one. Taking $\psi''(h)/\psi'(h)$ gives the displayed eigenvalues.

Both are increasing with $n$. For either fixed trace, the boundary quadratic form is the minimum of
$$
 \int_{-h}^h (|\psi''|^2+2n^2|\psi'|^2+n^4|\psi|^2)\,dy
$$
with those derivative data and zero boundary values. The Euler equation and two integrations by parts give the claim about the minimum. The comparison uses the same admissible space for both frequencies.

Put $z=\varepsilon/2$, $U=\operatorname{diag}(e^{i\theta},1)$ and
$$
 D_n=(I+\Lambda_n^{-1}/b)^{-1}
 =\begin{pmatrix}s_n-d_n&d_n\\d_n&s_n-d_n\end{pmatrix},
 \quad s_n=\frac{bL_n}{1+bL_n},\quad
 d_n=\frac{b(L_n-H_n)}{2(1+bL_n)(1+bH_n)}.
$$
Here $e^{i\theta}$ denotes the complex exponential. With $x=2nh$,
$$
 h(L_n-H_n)/2=f(x)=
 \frac{x(x\cosh x-\sinh x)}{\sinh^2 x-x^2}.
$$
This function is positive and decreasing. In the numerator and denominator power series the ratios of coefficients of $x^{2j}$, $j\ge2$, are $(2j)(2j-2)/2^{2j-1}$. They decrease strictly. Cross-multiplication in the derivative, pairing indices in opposite orders, proves the claim. In particular
$$
 0<d_n<s_n/2,\qquad 0<s_n<1,\qquad
 d_n/d_1\le f(2nh)/f(2h)\le1 .
$$

The boundary law and the derivative map now give
$$
 q_n=zD_n(Uq_{n-1}+U^* q_{n+1}),\qquad
 W=1-2z\operatorname{Re}\left({\bf1}^{\mathsf T}U^*q_1/2\right).
$$
For example, the boundary speed of mode $n>0$ is both $-h\Lambda_n^{-1}q_n$ and $bh(q_n-zUq_{n-1}-zU^*q_{n+1})$. The mean uses conjugate symmetry for negative frequencies. On the positive half-line of modes the map for $q$ is a contraction of factor at most $2z=\varepsilon$ in supremum norm. The inhomogeneous term is supported at one, so iteration gives exponentially decaying Fourier coefficients.

## 2. Walk expansion of wall-speed loss

Let $P$ range over nearest-neighbor excursions of length $2l$ from height zero back to zero with all interior heights $n_j>0$. Write $\Delta_j=n_j-n_{j-1}$. On its steps choose labels $\sigma_j$ in $\{0,1\}$ for the two walls. Start uniformly and switch label between steps $j,j+1$ with probability $p_j=d_{n_j}/s_{n_j}$. The transition matrices are $D_{n_j}/s_{n_j}$. Put
$$
 K=\sum_{j=1}^{2l}\Delta_j\sigma_j
 =\sum_{j=1}^{2l-1}n_j(\sigma_j-\sigma_{j+1}),\qquad
 S(P)=\prod_{j=1}^{2l-1}s_{n_j}.
$$
Expanding the contraction in paths yields
$$
 1-W=2\sum_{l\ge1} z^{2l}\sum_P S(P)\,\mathbb E_P\cos(K\theta).
$$
Each upward edge contributes the factor $U$ and each downward edge $U^*$. An interior visit contributes its $D$ matrix. Starting at mode zero uses the vector of ones and ending there averages the wall labels, producing the uniform initial law by symmetry. There are $C_{l-1}$ such excursions for Catalan numbers $C_j$. Since $|K|\le l$ and $2z<1$, all fixed-order derivatives converge absolutely and uniformly for real $\theta$.

All cosine weights are nonnegative. The length-two path contributes $2z^2 d_1\cos\theta$ plus a constant to $1-W$, proving the strict global minimum of $W$ at zero on the specified interval.

For the derivative in $0<\theta<\pi$, terms with $|K|=1$ are favorable and terms with $K=0$ vanish. Since $|\sin(k\theta)|\le |k|\sin\theta$ for integer $k$, we have
$$
 \frac{W'(\theta)}{2\sin\theta}\ \ge\
 z^2d_1-\sum_{l\ge2}z^{2l}\sum_P S(P)
 \mathbb E_P[K^2{\bf1}_{|K|\ge2}].
 \tag{1}
$$

## 3. A uniform bound for weaker modulation

Write $X_j=\sigma_j-\sigma_{j+1}$. Then $\mathbb E X_j^2=p_j$ and for $i<j$,
$$
 \mathbb E X_i X_j=-p_i p_j\prod_{i<a<j}(1-2p_a)\le0 .
$$
This follows by expanding the product of differences and using $\mathbb E[(2\sigma_i-1)(2\sigma_j-1)]=\prod_{i\le a<j}(1-2p_a)$. Thus for nonnegative $c_j$,
$$
 S(P)\,\mathbb E_P[(\sum_j c_j X_j)^2]
 \le \sum_j c_j^2 d_{n_j}.
 \tag{2}
$$
The inequality is strict if some $c_j>0$ and the path has more than one interior visit, since the omitted factors $s_{n_i}$ are below one.

Sum over paths with a distinguished visit at height $n\ge1$. The generating function of a positive path from 0 to $n$, avoiding zero after the start, is $r^n$, where
$$
 r=\frac{1-\sqrt{1-4z^2}}{2z},\qquad z=\frac{r}{1+r^2}.
$$
Reversing such a path gives a first hit of zero from $n$. Its successive first descents factor into $n$ copies of the first descent from one, with generating function $r=z(1+r^2)$ vanishing at zero. Splitting the distinguished path at the visit gives $r^{2n}$, counting every occurrence separately.

With $c_j=n_j$ in (2) and $d_n\le d_1$, the sum subtracted in (1) is strictly less than
$$
 d_1\left(\sum_{n\ge1} n^2 r^{2n}-z^2\right)
 =d_1 z^2\left((1-\varepsilon^2)^{-3/2}-1\right).
$$
Here $z^2$ removes the length-two path. This gives strict increase even at equality in $\varepsilon\le\sqrt{1-2^{-2/3}}$.

## 4. Large separation at every modulation below one

The identity $\sum_j X_j=\sigma_1-\sigma_{2l}$ gives
$$
 K^2{\bf1}_{|K|\ge2}\le4\left(\sum_j(n_j-1)X_j\right)^2.
$$
Indeed if $|K|\ge2$ the difference from a number of modulus at most one has modulus at least $|K|/2$. Apply (2) with $c_j=n_j-1$. Since $r^{2n}/z^2\le4$ for $n\ge1$, the ratio of the loss term in (1) to $z^2d_1$ is bounded above by
$$
 16\sum_{n\ge2}(n-1)^2 f(2nh)/f(2h).
$$
For $x\ge5$,
$$
 1.6 x^2\exp(-x) \le f(x)\le3.2x^2\exp(-x).
$$
For the lower bound use $x\cosh x-\sinh x\ge(x-1)\exp(x)/2$ and $\sinh^2x-x^2\le\exp(2x)/4$. For the upper bound use $\cosh x\le0.51\exp(x)$ and $\sinh^2 x-x^2\ge0.24\exp(2x)$, since $(x^2+1/2)\exp(-2x)$ decreases there. The exponential series through degree 12 gives $\exp(5)>148$. For $2h\ge5$ the ratio of loss to gain is therefore at most
$$
 32\sum_{n\ge2}(n-1)^2 n^2/148^{n-1}\le 128/(148-9)<1 ,
$$
using a consecutive ratio at most $9/148$. This proves the simpler large-separation criterion $h\ge5/2$.

## 5. Sharper bounds from the first Fourier mode

Let $A$ denote the sum subtracted in (1). Retaining all favorable harmonics of order one gives $W'/(2\sin\theta)\ge G-A$ with
$$
 G=\sum_{l\ge1} z^{2l}\sum_P S(P)\Pr_P(|K|=1)\ge z^2d_1 .
$$
In the shifted-height estimate of §4, each marked visit to height $n\ge2$ has a visit to height one before it and another after it. Thus $S(P)p_j\le s_1^2d_{n_j}$ for that visit. Retaining these two factors gives
$$
 A\le 4 s_1^2\sum_{n\ge2}(n-1)^2d_n r^{2n}.
 \tag{3}
$$
For a first improvement in the weak-modulation range, discard $s_1^2$ and use $d_n\le d_1$. Then $A/(z^2d_1)<4r^2(1-\varepsilon^2)^{-3/2}$ by §3, already sufficient through $\varepsilon=31/50$.

### 5.1. Counting single switches

For all $n$, $L_n/H_n\le3$. After clearing positive factors, this is equivalent, with $x=2nh$, to
$$
 (\cosh x+2)\sinh x-(2\cosh x+1)x\ge0 .
$$
The linear coefficient vanishes and those of $x^{2j+1}$ for $j\ge1$ are $(4^j-4j)/(2j+1)!\ge0$. Write $s=s_1$. Since both boundary eigenvalues increase with $n$,
$$
 s_n-d_n\ge s_1-d_1
 \ge \tfrac12\left(s+\frac{s}{3-2s}\right)
 =\frac{s(2-s)}{3-2s}\ge s^2 ,
$$
where the last comparison uses $2(1-s)^2\ge0$.

For each visit to height one, the event that the wall switches exactly there and nowhere else has $|K|=1$. These events are disjoint on each path. After multiplication by $S(P)$ each has weight at least $d_1(s^2)^{2l-2}$, since every other visit contributes $s_n-d_n$. With $r(u)$ denoting the root in §3 evaluated at $u$ and $r=r(z)$, counting marked visits now gives
$$
 G\ge d_1\,r(zs^2)^2/s^4 =d_1 z^2(1+r(zs^2)^2)^2 .
$$
Suppose $\varepsilon^2\le(1-\varepsilon^2)^{3/2}$. This implies $\varepsilon^2<1/2$. For $0<s\le1$,
$$
 \frac{d}{d\log s}\log\frac{1+r(zs^2)^2}{s}
 =\frac{2}{\sqrt{1-\varepsilon^2s^4}}-3<0.
$$
Comparing to $s=1$ yields $G\ge d_1s^2r^2$. By (3), using the strict inequality $d_n<d_1$ for $n\ge2$,
$$
 \frac{A}{G}<4r^2\frac{1+r^2}{(1-r^2)^3}
 =\frac{\varepsilon^2}{(1-\varepsilon^2)^{3/2}}\le1 .
$$
This proves strict increase up to and including the new threshold.

### 5.2. A smaller sufficient half-height

Set $x=2h\ge18/5$. The definitions, $H_1\le L_1$ and $L_nH_n>4n^2$ imply
$$
 s_1^2\frac{d_n}{d_1}
 =\frac{f(nx)}{f(x)}
 \frac{b^2 L_1^2(1+bH_1)}{(1+bL_1)(1+bL_n)(1+bH_n)}
 \le \frac{f(nx)}{f(x)}\frac{(L_1/2)^2}{n^2}.
$$
Here $L_1/2=(\cosh x-1)/(\sinh x-x)$ decreases since the numerator of its derivative is $2(\cosh x-1)-x\sinh x<0$. At $x=18/5$ this ratio is below $6/5$ by $\exp(18/5)>36$ from the exponential series through degree eight. Explicitly, with $u=\exp(-18/5)<1/36$, the comparison reduces to $1-(12\cdot18/5-10)u-11u^2>0$.

As in §4, $f(x)\ge(13/9)x^2\exp(-x)$ here. For $y=nx\ge7$,
$$
 \frac{f(y)}{2y^2\exp(-y)}
 =\frac{1-1/y+(1+1/y)\exp(-2y)}{1-(4y^2+2)\exp(-2y)+\exp(-4y)}
 \le 1 .
$$
Indeed $(4y^3+3y+1)\exp(-2y)$ decreases on this range and is below one at seven, for example by the exponential series through degree four at 14. Using (3), $G\ge z^2d_1$ and $r^{2n}/z^2\le4$,
$$
 \frac{A}{G}\le
 16\cdot\frac{36}{25}\cdot\frac{18}{13}
 \sum_{k\ge1}\frac{k^2}{36^k}
 =16\cdot\frac{36}{25}\cdot\frac{18}{13}\cdot\frac{36\cdot37}{35^3}<1 .
$$
This proves the second sufficient condition.

## 6. Checking candidate reversals by integer intervals

The code uses the normalized mean wall speed $W$. The body-force part of $Q$ and its positive multiplier do not affect comparisons for the same $h,b,\varepsilon$.

Set $q_{N+1}=0$. Downward elimination with $G_{N+1}=0$ gives
$$
 G_n=(D_n^{-1}-z^2U^*G_{n+1}U)^{-1},\qquad
 q_n=zG_n U q_{n-1}.
$$
The finite block system is positive definite since $D_n^{-1}\succeq I$ and the off-diagonal terms have total norm at most $2z<1$ in its quadratic form. In $D_n^{-1}$ the diagonal is $1+(a+c)/2$ and off-diagonal $-(c-a)/2$, where
$$
 a=\frac{1}{bL_n}=\frac{1-R^2-4tR}{2nb(1-R)^2},\qquad
 c=\frac{1}{bH_n}=\frac{1-R^2+4tR}{2nb(1+R)^2},\qquad R=\exp(-2t).
$$
If $G_1$ has diagonal $V$ and upper-right entry $Y$, then
$$
 W_N=1-2z^2\big(V+\operatorname{Re}(\exp(-i\theta)Y)\big).
$$
This is the real recurrence implemented by check.py. Diagonal entries remain equal and the two off-diagonal entries are conjugates.

The omitted paths visit height $N+1$ or higher, so necessarily $l\ge N+1$. Use $S(P)\le1$, $C_{l-1}\le4^{l-1}$ to obtain
$$
 |W-W_N|\le2\sum_{l\ge N+1}z^{2l}4^{l-1}
 =\frac{\varepsilon^{2N+2}}{2(1-\varepsilon^2)} ,
$$
where the powers in this bound use the modulation parameter. The code encloses the exponential of minus twice the half-height by halving the argument, using two consecutive alternating series partial sums at an argument of magnitude at most one and squaring back. It uses integer intervals with denominator $10^{48}$ and outward rounding. A divisor interval containing zero prevents certification.

To reject monotonicity it suffices to exhibit two ordered phases with reversed strict inequality. Conversely, any failure of strict increase would have such a witness. The excursion expansion is real analytic in the phase by uniform convergence for a sufficiently narrow complex strip, using $|K|\le l$ and $\varepsilon^2<1$. A nondecreasing function equal at two distinct points would be constant between them, hence everywhere by analyticity, contrary to the strict minimum. A strict reversal persists under small parameter changes by continuity, using the locally uniform tail bound. Rational heights, rational mean slips, rational modulations and rational points of the unit semicircle are dense. The fixed computational precision can still prevent the supplied program from resolving a given witness.

## Limits

The derivative comparison discards most favorable first-harmonic terms. It gives no global answer in the remaining narrow-channel, large-modulation region. The checks in output.txt certify only the four listed phase values and the analytic results above have their own proofs. This model assumes a spatially varying Navier slip length on flat impermeable walls, with no inertia, meniscus or pressure-dependent slip.
