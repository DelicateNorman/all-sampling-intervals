# A longer sampling interval strictly increases the loss

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## Result

In [Physics Commons #14205](https://github.com/OpenRSI-Foundation/physics-commons/issues/14205), consider a particle in a harmonic trap with Brownian noise and a propulsion sign flipping at rate one. Only position is observed. The question concerns the difference between continuous and sampled relative entropy rates under time reversal. The spacing is $h\delta$ where $\delta$ is the noise variance rate. After multiplication by $\delta\log^3(1/\delta)$, the limit at fixed $h$ as $\delta\downarrow0$ is $C(h)$.

**Theorem.** For every $h>0$, $C'(h)>0$. In particular $C(h_1)<C(h_2)$ whenever $0<h_1<h_2$.

This answers the question without any relation between the two sampling grids. It gives no ordering at fixed positive noise. We use the following previous work on this question.

* [Original analysis](https://github.com/DelicateNorman/sampled-active-irreversibility/blob/5b014a985f5edaae74c0d16f7865587d4f9b3452/proof.pdf), Sections 7–11, deriving the limit.
* [First supplement](https://github.com/DelicateNorman/sampling-loss-spacing/blob/2f966b604d327e088ab5d374a01fb501b3e22c5c/proof.pdf), Sections 1–5, deriving the transfer equation, its boundary identity and differentiability. We recall these inputs below.

Our proof uses different bounds on the two sides of $h=7/4$. For smaller spacings we compare an endpoint derivative to a Brownian bridge variance. For larger spacings we bound the entire adverse part of a dilation derivative by integrating explicit functions. The two bounds overlap at $7/4$. The verification uses ball arithmetic. It never discretizes an unknown stationary law.

\newpage

# 1. Inputs and notation

Let $G_t(x,y)$ be the Gaussian transition density with variance $4t$. For a standard Brownian bridge $B$ on $[0,1]$, put
$$
\begin{aligned}
 A_t^*&=t\int_0^1 e^{(1-q)x+qy+2\sqrt t B(q)}\,dq,\\
 V_t&=\mathbb E A_t^*
       =t\int_0^1 e^{(1-q)x+qy+2tq(1-q)}\,dq,\\
 K_t&=G_t e^{-V_t},\qquad S_t=G_t\mathbb E e^{-A_t^*}.
\end{aligned}
$$
These are pointwise products of kernels. The operators $S_t$ form the symmetric heat semigroup with killing, with generator $-H$, $H=-2\partial_x^2+e^x$.

Here are the inputs from the first supplement. There is a positive function $u_h$ fixed by $K_h$ with
$$
 u_h(x)=-x-b_h+o(1)\quad (x\to-\infty),\qquad
 C(h)=\frac{\pi^2}8(b_h-b_0).
$$
The error and its derivatives decay rapidly. At $+\infty$ the function and its derivatives decay faster than any exponential. It is a Laplace mixture
$$
         u_h(x)=\int e^{-\lambda e^x}\,\nu_h(d\lambda),
          \qquad \lambda>0 ,
$$
using the image of the positive measure $\mu_h$ there by exponentiation. Also $0<u_h\le u_0$, $b_h\ge b_0$, with
$$
   u_0(x)=\int_0^\infty e^{-p-e^x/(2p)}\,\frac{dp}p .
$$
The functions depend continuously on the parameter locally uniformly for $h>0$, and $b_h$ is continuously differentiable.

\newpage

## Two differential identities

Fix $h>0$ and write $u=u_h$, $V=V_h$, $K=K_h$. By the boundary formula in Sections 2–3 of the first supplement,
$$
             2h b_h'=-\langle u,(\partial_h K_h)u\rangle . \tag{1}
$$
Indeed take a difference quotient in
$2h(b_k-b_h)=\langle u_h,(K_h-K_k)u_k\rangle$.
When taking the limit the free Gaussian derivative must act on the inner function first. More explicitly, the derivative of $(G_t-K_t)$ has an extra factor bounded at the negative end by a constant times $e^{(x+y)/2+C|x-y|}$ times a Gaussian in the difference, locally in $t$. This follows from $1-e^{-V_t}\le V_t$ and the formula for $V_t$. It is integrable against $u_0(x)u_0(y)$, with the positive end controlled by the rapid decay. For the Gaussian term use $\partial_tG_t=2G_t\partial_x^2$. To move the two derivatives to the fixed outer function after convolution, the boundary term at the left end is the difference of intercepts times a constant, tending to zero as $k\to h$. The Gaussian convolution of $u_h''$ decays rapidly at both ends. These arguments give (1).

A second identity is
$$
              \iint u(x)K(x,y)V(x,y)u(y)\,dx\,dy=2h . \tag{2}
$$
Translate both kernel arguments by $c$. The potential becomes $e^c V$ and the fixed function becomes $u(x+c)$ with intercept $b_h+c$. The same boundary formula, applied to the original kernel and the translated function, gives $2hc$ as the pairing of the kernel difference with the two functions. Divide by $c$ and take the limit using the same integrable bounds. This proves (2).

\newpage

# 2. Spacings through seven quarters

By the heat equation,
$$
       (\partial_h+H_x)K=-2 V_x^2 K . \tag{3}
$$
Indeed $G_h V_h$ is the integral over intermediate time and position of the product of two Gaussian transition densities with the intermediate factor $e^z$ at position $z$. Applying $\partial_h-2\partial_x^2$ leaves $e^xG_h$ at the endpoint. The product rule now gives (3). Thus (1) and symmetry, using $V_x+V_y=V$, give
$$
     2h b_h'\ge \langle u,Hu\rangle
               +\tfrac12\iint u(x)u(y) V^2 K\,dx\,dy . \tag{4}
$$
The first pairing here also acts on the inner function first.

We have the useful lower bound
$$
      \langle u,Hu\rangle\ge -\frac1h\langle u,(S_h-K)u\rangle .
$$
In fact $Ku=u$. The difference of the two sides equals
$$
 \frac1h\int_0^h(h-t)\langle Hu,S_t Hu\rangle\,dt\ge0
$$
since $S_t=S_{t/2}^2$. This follows by using $(I-S_t)u=\int_0^t S_s Hu\,ds$ twice, moving $S_s$ by symmetry. This use of the heat identity for $u$ with a linear left tail is justified in Section 3 of the first supplement. In particular $Hu$ is rapidly decaying, so the integrals against it converge absolutely.

We will prove
$$
 \langle u,(S_h-K)u\rangle
      <\frac h2\iint u(x)u(y)V^2K\,dx\,dy \qquad(0<h\le 7/4).
                                                              \tag{5}
$$

\newpage

## Integrating a common translation

Expand $u(x)u(y)$ by the two positive Laplace measures. Fix the two parameters $\lambda,\mu>0$ and $y-x$. As the midpoint changes, each of
$$
             L=\lambda e^x+\mu e^y,\qquad V,\qquad A_h^*
$$
scales by the same exponential. Put $p=V/(L+V)\in(0,1)$ and $X=A_h^*/V$. These are unchanged by the common translation. With $w=L+V$, the midpoint differential becomes $dw/w$. The two integrals in (5), before the multiplier $h/2$ and omitting the common Gaussian and measures, become respectively
$$
             f(p)=-\mathbb E\log(1-p+pX),\qquad p^2 .
$$
Indeed use the integral of the difference of exponentials against $dw/w$ for the first, and $\int_0^\infty w e^{-w}\,dw=1$ for the second. The difference after bridge expectation is nonnegative by Jensen. For fixed parameters the absolute integral before expectation is the absolute log ratio, integrable since the bridge maximum has Gaussian tails. Thus these operations are justified also for the possibly infinite mixing measures by Tonelli.

Since $X>0$ and $\mathbb E X=1$, Taylor's formula gives
$$
 \frac{f(p)}{p^2}=\mathbb E\int_0^1
        \frac{(1-t)(X-1)^2}{(1+tp(X-1))^2}\,dt .
$$
This is convex in $p$ on $[0,1]$ including its endpoint values. Those values are $\operatorname{Var}(X)/2$ and $-\mathbb E\log X$. To bound the second, write $X$ as the average of $e^{2\sqrt h B(q)-2hq(1-q)}$ under the probability density proportional to $e^{(y-x)q+2hq(1-q)}$. Jensen gives $-\mathbb E\log X\le h/2$.

\newpage

## Uniform bridge variance

We show $\operatorname{Var}(X)<h$. Let $q_1,q_2$ be independent with the preceding density. The Gaussian moment formula gives
$$
 \operatorname{Var}(X)=\mathbb E\big(e^{4h(\min(q_1,q_2)-q_1q_2)}-1\big).
$$
Condition on their mean $v$. With $l=\min(v,1-v)$ and $z=|q_1-q_2|/(2l)$, the conditional density on $[0,1]$ is proportional to $e^{-4hl^2 z^2}$, independently of the spatial tilt. Furthermore
$$
 4(\min(q_1,q_2)-q_1q_2)
 =4l(1-z)(1-l(1+z))\le\frac{1-z}{1+z}
$$
by maximizing the quadratic in $l$.

Put $a=7/4$. The function $(e^{hc}-1)/h$ increases with $h$ for $c\ge0$. A decreasing test of $z$ has largest mean under density proportional to $e^{-a z^2}$ among the tilts here, since $4hl^2\le a$. This follows by the nonnegative covariance of two decreasing functions, the test and the likelihood ratio. Therefore
$$
 \frac{\operatorname{Var}(X)}h
 \le\frac{\int_0^1 e^{-a z^2}\left(e^{a(1-z)/(1+z)}-1\right)\,dz}
           {a\int_0^1 e^{-a z^2}\,dz}<0.98 .
$$
Both integrands are decreasing. The last inequality uses left sums in the numerator and right sums in the denominator with 256 equal cells, checked in **verify.py**. Thus $f(p)<hp^2/2$ by convexity since $p<1$. This proves (5), and hence $b_h'>0$ throughout the first range.

\newpage
# 3. Dilating the sampling interval

For $h\ge7/4$ we use a different formula. Let $\mathcal P$ be the probability measure on the plane given by the integrand in (2) divided by $2h$. Define
$$
 m=(x+y)/2,\qquad r=|x-y|/2,\qquad
 A_h(r)=\int_0^1 e^{h(1-q^2)/2}\cosh(rq)\,dq .
$$
Then $V=h e^m A_h(r)$. We claim
$$
          2h b_h'=b_h+\mathbb E_{\mathcal P}
               \left[m+1+h+\frac{\cosh r}{A_h(r)}\right].       \tag{6}
$$

To see this put $s=\sqrt h$, $a(s)=s^2/2+\log(s\sqrt{\pi/2})$, $x=sX-a(s)$, $y=sY-a(s)$. Sections 4–5 of the first supplement give
$$
\begin{aligned}
 b_{s^2}&=a(s)+s\beta_s,\\
 \beta_s'&=\tfrac12\iint p_s(X)G_1(X,Y)e^{-W_s}
                     p_s(Y)\,\partial_s W_s\,dX\,dY,\\
 p_s(X)&=u_{s^2}(x)/s,\qquad
 W_s=e^{s(X+Y)/2}\int_{-s}^s
          e^{z(Y-X)/2-z^2/2}\frac{dz}{\sqrt{2\pi}}=V .
\end{aligned}
$$
Hence $s^2\beta_s'=\mathbb E_{\mathcal P}[s\partial_s\log W_s]$. At fixed $X,Y$ the derivative times $s$ of the log of the integral in $W_s$ is $\cosh r/A_h(r)$ by evaluation at both endpoints. Thus $s^2\beta_s'$ is the expectation of $m+a(s)+\cosh r/A_h(r)$. Differentiating $b_{s^2}$ and using $sa'(s)=1+h$ proves (6).

\newpage

## Eliminating the unknown fixed function

Write $U=u_0$. We use
$$
   U(x)=2K_0(z)=2\int_0^\infty e^{-z\cosh t}\,dt,
          \qquad z=\sqrt{2e^x},\quad b_0=2\gamma_{\rm E}-\log 2 ,
$$
where $K_0$ is the modified Bessel function and $\gamma_{\rm E}$ is Euler's constant. The integral follows by $p=ze^t/2$ in Section 1. For the intercept, replacing $z\cosh t$ by $ze^t/2$ costs $O(z)$ in the integral. Then use $\int_v^\infty e^{-w}\,dw/w=-\log v-\gamma_{\rm E}+o(1)$ as $v\downarrow0$, also obtained by integration by parts and $\Gamma'(1)=-\gamma_{\rm E}$.

We have $U''=e^xU/2$ by the heat equation at zero killing energy, or directly by integration by parts. In particular $U$ is convex. Moreover $-U'/U\ge z/2$ by the integral, so $(\log U)''\le0$. Using $\cosh t\ge1+t^2/2$ gives
$$
     U(x)\le e^{-z}\sqrt{2\pi/z},\qquad U(0)<1 .
$$
The slope at $-\infty$ is $-1$. Therefore for $m\le0$,
$$
                 U(m-r)U(m+r)\le U(m)^2\le(1-m)^2.           \tag{7}
$$

Set $T=23/10$. For any random variable $Z$, $\mathbb E Z\ge T-\mathbb E(T-Z)_+$. Apply this to (6) with $b_h$ inside the expectation replaced by $b_0$. In the subtracted part replace each $u$ by $U$ using $0<u\le U$. In $(r,m)$ the two orientations together contribute Jacobian four. This gives the explicit estimate on the next page.

\newpage

## A strip of spacings

Fix $7/4\le a\le h\le b$ and put
$$
        B=T-1-b_0-a<0,\quad F=e^{(b-a)/2},\quad t=B-m .
$$
Only $t\ge0$ can contribute. Use
$A_a\le A_h\le F A_a$. Then
$$
                 2h b_h'\ge T-J(a,b),                           \tag{8}
$$
where the integral $J$ on $r,t\ge0$ has the five nonnegative factors
$$
\begin{aligned}
    &U(m-r),\qquad U(m+r),\\
    &[tF A_a(r)-\cosh r]_+,\\
    &\frac{\exp(m-r^2/(2b))}{\sqrt{2\pi a}},\qquad
        \exp(-a e^m A_a(r)).
\end{aligned}                                                    \tag{9}
$$
In particular the positive part before taking this upper bound contained $(t+a-h)A_h(r)-\cosh r$. Bounding the Gaussian and the killing exponential separately gives the displayed factors.

For $L\ge0$ write $D=1-B$ and
$$
\begin{aligned}
 D_L&=\int_L^\infty t e^{-t}(D+t)^2\,dt\\
 &=e^{-L}\big[L^3+3L^2+6L+6\\
 &\hspace{25mm}+2D(L^2+2L+2)+D^2(L+1)\big].
\end{aligned}
$$
By (7), dropping the last factor of (9) and the subtraction inside the positive part gives
$$
         J(a,b)\le \frac F2 e^{B+b/2}\sqrt{b/a}\, D_0 .          \tag{10}
$$
Indeed the integral of $A_a$ against the centered Gaussian of variance $b$ on the positive half-line is at most $e^{b/2}/2$, by integrating each hyperbolic cosine.

\newpage

For $a=b=h\ge10$, (10) gives
$$
 J(h,h)\le \tfrac12 e^{1-h/2}\big[(h+1)^2+4(h+1)+6\big]
                  <1.57 .
$$
Here $0<b_0<1$ and $1.3-b_0<1$ from the displayed value of $b_0$. The bound decreases by differentiation and is checked at ten.

For $7/4\le h\le10$ use (9) on a finite rectangle. The part outside $0\le t\le L$, $0\le r\le R$ with $R>b$ is bounded by
$$
    \frac F2 e^{B+b/2}\sqrt{b/a}\left[
               D_L+2 e^{-(R-b)^2/(2b)}D_0\right].                \tag{11}
$$
For the $r$ tail complete the square in the Gaussian times each of the two exponentials forming the hyperbolic cosine. This shifts the Gaussian mean by at most $b$ in absolute value. Apply the usual exponential Gaussian tail bound on each side, obtained by optimizing the exponential moment. The $t$ tail follows as in (10).

# 4. A finite certificate on the remaining interval

Here are details of the rigorous integration in **verify.py**. Each row of **bounds.json** is
$$
                [100a,100b,N,R,\text{cap in millionths}] .
$$
The first four entries specify the interval and mesh, the last an upper bound to check for $J(a,b)$. Take $L=20$ and squares of side $\delta=1/N$. We majorize each of the five factors separately by bilinear interpolation of adjusted values at the four corners. All node values described below are nonnegative.

\newpage

## Interpolation bounds

Let $c=e^{-\delta^2/8}$. On any interval of length $\delta$, the chord of $e^{kx}$ for $|k|\le1$ lies between the function and $1/c$ times the function. For the upper estimate let $X$ take the two endpoint values with mean $x$. The log moment generating function of $X-x$ has value and derivative zero at zero. Its second derivative is a tilted variance bounded by $\delta^2/4$. Taylor's formula gives the estimate. It holds for positive mixtures such as $A_a$ and $\cosh$ as well.

Use the following node choices, interpolating in both coordinates.

1. Use the values of each $U$ factor, or its Gaussian upper bound from Section 3 for argument greater than five. Separate convexity proves the majorization.
2. Use $[tF A_a(r)-c\cosh r]_+$. Interpolation overestimates $tF A_a(r)$ and underestimates $\cosh r$ with the factor $c$. Taking positive parts at the nodes can only increase the upper bound.
3. Multiply the fourth factor by $e^{\delta^2/(8b)}$. In $r$ the error between the log of the factor and its chord is at most $\delta^2/(8b)$ by the quadratic formula. The arithmetic mean with interpolation weights dominates the geometric one. In $t$ the function is convex.
4. Use $\exp(-a c^2 e^m A_a(r))$. The bilinear interpolant of $c^2 e^m A_a(r)$ is at most $e^m A_a(r)$ by the two chord estimates for exponentials. Composing with the decreasing convex exponential gives the desired upper bound by Jensen.

The product of the five interpolants has degree at most five in each variable. Thus three-point Gauss integration in each coordinate integrates it exactly. On the unit interval the nodes are $1/2$ and $(1\pm\sqrt{3/5})/2$, with weights $4/9$ and $5/18$ respectively, as can be verified on powers zero through five.

\newpage

## Reproduction and checks

At the nodes the program uses
$$
 A_a(r)=
 \frac12\sqrt{\frac{\pi}{2a}}
 e^{(a+r^2/a)/2}
 \left[
  \operatorname{erf}\frac{a+r}{\sqrt{2a}}
 +\operatorname{erf}\frac{a-r}{\sqrt{2a}}
 \right]
$$
by completing the square. All required strict inequalities, including positivity of $A_a$ after any cancellation, are checked with 96-bit Arb ball arithmetic. Adding (11) to the finite bound gives the comparison to each cap. The program checks that the strips join at their endpoints, cover $[7/4,10]$ and have caps strictly below $T$.

The 65 strips have largest cap $2.288633$, on $[1.75,1.77]$. Thus (8) gives $b_h'>0$ throughout the middle range. Together with the large-spacing estimate and Section 2 this proves the theorem.

### Checks outside the proof

An independent floating point calculation in **audit.py** evaluates the node products with a four-point rule in each coordinate and uses ordinary quadrature for $A_a$ and the tail moments. It also integrates (9) directly by moving the $t$ origin to $\cosh r/(F A_a(r))$ and applying a Laguerre rule. The maximum estimated integral is about $2.27415$. This comparison tests the bounds and the coordinate changes. Only the upper bounds in **verify.py** are used in the proof.

The result resolves the comparison of fixed spacings in the small-noise limit specified in the original question. No exchange of that limit with differentiation of a finite-noise rate is made.
