# Chapter 10 — Differentiation

> A derivative is a local model of change. It tells us what a complicated function looks like when we examine a sufficiently small region around one point.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Define the derivative from a limit and interpret it geometrically, physically and computationally.
- Derive differentiation rules and apply them to polynomial, rational, exponential, logarithmic and trigonometric functions.
- Distinguish differentiability from continuity and identify points where derivatives fail to exist.
- Use the chain rule, implicit differentiation and inverse-function differentiation to analyze composed models.
- Apply Rolle's theorem, the mean value theorem and Taylor's theorem with quantified remainder bounds.
- Analyze monotonicity, curvature, critical points, sensitivity and scalar optimization problems.
- Derive Newton's root-finding method and explain its local convergence assumptions and failure modes.
- Compute derivatives using finite differences and forward-mode automatic differentiation, and distinguish these techniques from symbolic differentiation.
- Translate derivative information into numerical algorithms and examine their limitations in adaptive systems.

**Prerequisites:** Chapter 3 (functions and their composition), Chapters 5–8 (linear algebra and numerical systems), and Chapter 9 (limits, continuity, convergence, asymptotic notation and the contraction principle).

**Scope:** This is primarily a chapter on single-variable real differentiation. A final bridge introduces partial derivatives, gradients and Jacobians; systematic multivariable calculus, constrained optimization and the general machinery of automatic differentiation are developed later. We use radians for all trigonometric differentiation.

---

## 10.1 Why differentiation exists

Suppose a computing subsystem consumes energy $E(t)$ joules over the time interval from 0 to $t$ seconds. For a small interval of duration $\Delta t$, its average power is

$$
\frac{E(t+\Delta t)-E(t)}{\Delta t}.
$$

The numerator is a change in energy and the denominator is elapsed time; the unit is joules per second, or watts.

This average does not necessarily reveal the instantaneous power at time $t$. If power varies during the interval, the average includes behavior from elsewhere. To describe the instantaneous rate, take the limit of this quotient as the interval shrinks:

$$
P(t)=\lim_{h\to0}\frac{E(t+h)-E(t)}{h},
$$

provided the limit exists.

The same operation appears in many domains:

| Quantity | Derivative | Interpretation |
|---|---|---|
| Position $s(t)$ | $s'(t)$ | Velocity |
| Velocity $v(t)$ | $v'(t)$ | Acceleration |
| Energy $E(t)$ | $E'(t)$ | Power |
| Cost $C(q)$ | $C'(q)$ | Marginal cost per unit of quantity |
| Objective $J(\theta)$ | $J'(\theta)$ | Local sensitivity to a parameter |
| State update $g(x)$ | $g'(x)$ | Local amplification or attenuation of perturbations |

If the independent variable is a discrete count, a derivative requires a continuous model or relaxation. There is no ordinary real derivative of a function defined only on integers at an isolated count. A finite difference between neighboring counts may be more appropriate.

### 10.1.1 A numerical example

Let the position of an object be described by $s(t)=2t^2$ meters, with $t$ in seconds and coefficient 2 carrying the appropriate units. At $t=3$, the position is 18 meters.

For nonzero $h$,

$$
\frac{s(3+h)-s(3)}h
=\frac{2(3+h)^2-18}h=12+2h.
$$

| $h$ (seconds) | Average velocity (m/s) |
|---:|---:|
| 1 | 14 |
| 0.1 | 12.2 |
| 0.01 | 12.02 |
| -0.1 | 11.8 |
| -0.01 | 11.98 |

As $h$ approaches zero from either direction, the quotient approaches 12 m/s. The instantaneous velocity at $t=3$ is 12 m/s.

We have not divided by zero: the quotient is evaluated only for $h\ne0$, and its limit is then taken.

### 10.1.2 The geometric interpretation

For a graph $y=f(x)$, the slope of the line through $(a,f(a))$ and $(a+h,f(a+h))$ is

$$
m_h=\frac{f(a+h)-f(a)}h.
$$

This is a secant slope. If it converges as $h\to0$, its finite limit determines the slope of the tangent line at $a$.

~~~text
y
│                         ● (a+h, f(a+h))
│                       ╱ ╱
│              curve  ╱ ╱  secant
│                 ●──╱
│       (a,f(a)) ╱
│               ╱ tangent
└──────────────────────────────────────── x
                a          a+h
~~~

The tangent line is a local linear approximation, not necessarily a line that touches the curve at only one point. A tangent can cross the curve, as it does for $f(x)=x^3$ at zero.

---

## 10.2 Definition of the derivative

Let $f:D\subseteq\mathbb R\to\mathbb R$, with $a$ an interior point of $D$. The derivative at $a$ is the finite limit

$$
\boxed{f'(a)=\lim_{h\to0}\frac{f(a+h)-f(a)}h}
$$

if it exists. In that case, $f$ is differentiable at $a$.

The same expression can be written

$$
f'(a)=\lim_{x\to a}\frac{f(x)-f(a)}{x-a}.
$$

By setting $x=a+h$, we see that the two definitions are identical.

Common notations include $f'(x)$, $\frac{df}{dx}$, $\frac{dy}{dx}$ for $y=f(x)$, and $Df(x)$. For a quantity depending on time, $\dot x(t)$ frequently denotes its first time derivative and $\ddot x(t)$ its second derivative.

The Leibniz notation $\frac{dy}{dx}$ is useful for tracking composition and units, but the derivative is defined by a limit, not an ordinary ratio of two infinitesimal real numbers.

### 10.2.1 Epsilon–delta formulation

To prove that $f'(a)=L$, one must establish

$$
\forall\varepsilon>0\ \exists\delta>0\
\forall h:\ 0<|h|<\delta
\Rightarrow
\left|\frac{f(a+h)-f(a)}h-L\right|<\varepsilon,
$$

with inputs restricted to the function domain.

This explicitly connects differentiation to Chapter 9. Derivatives are limits of difference quotients.

### 10.2.2 Derive a polynomial derivative

Let $f(x)=x^2$. At any $a\in\mathbb R$,

$$
\begin{aligned}
\frac{f(a+h)-f(a)}h
&=\frac{(a+h)^2-a^2}h\\
&=\frac{2ah+h^2}h\\
&=2a+h.
\end{aligned}
$$

Taking $h\to0$ gives $\boxed{f'(a)=2a}$.

For a direct epsilon–delta proof, the difference between the quotient and $2a$ is $|h|$. Choose $\delta=\varepsilon$.

Likewise for $f(x)=x^3$,

$$
\frac{(a+h)^3-a^3}h=3a^2+3ah+h^2\to3a^2.
$$

These simple expansions explain the power rule rather than requiring us to memorize it without justification.

### 10.2.3 Derivative as a function

The derivative can be viewed as a new function $f'$ defined wherever the original function is differentiable. For example, $f(x)=x^2$ has derivative $f'(x)=2x$.

The value $f'(3)=6$ is a scalar. The expression $f'$ is a function describing the slope at every point of its domain.

Differentiating a function changes both its interpretation and, in some cases, its units. If $f$ represents milliseconds and $x$ represents a batch size measured in tokens, $f'$ has units milliseconds per token in a continuous model.

### 10.2.4 One-sided derivatives

At an interior point, the ordinary derivative exists if the left and right difference quotients have the same finite limit.

At a domain endpoint, such as $a$ in $[a,b]$, a right derivative may be defined using $h\to0^+$. Similarly at $b$, a left derivative may be defined using $h\to0^-$. These are useful for boundary-constrained optimization, though a two-sided derivative at an isolated endpoint is not assumed.

For $f(x)=|x|$, the right derivative at zero is 1 and the left derivative is $-1$. Therefore $f$ is not differentiable at zero.

### 10.2.5 Differentiability implies continuity

Suppose $f'(a)$ exists. For $h\ne0$,

$$
f(a+h)-f(a)
=h\frac{f(a+h)-f(a)}h.
$$

As $h\to0$, the first factor tends to 0 and the second tends to the finite number $f'(a)$. The product tends to zero. Thus $f(a+h)\to f(a)$, proving continuity.

The converse does not hold. The absolute-value function is continuous everywhere but nondifferentiable at zero.

A continuous function need not have a finite slope even if it has no jump: $f(x)=x^{1/3}$ at zero has quotient $h^{1/3}/h=1/|h|^{2/3}$, tending to positive infinity. This does not meet the finite real derivative definition.

---

## 10.3 Differentiability as local linear approximation

A more structural definition of differentiability comes from writing a small change as a linear part and an error.

A function differentiable at $a$ satisfies

$$
\boxed{f(a+h)=f(a)+f'(a)h+r(h),\qquad r(h)=o(|h|)}
$$

as $h\to0$. By Chapter 9's little-o notation, $r(h)/|h|\to0$.

**Proof.** Define $r(h)=f(a+h)-f(a)-f'(a)h$. For nonzero $h$,

$$
\frac{r(h)}h=\frac{f(a+h)-f(a)}h-f'(a)\to0.
$$

Since $|r(h)|/|h|=|r(h)/h|\to0$, the result follows.

Conversely, if $f(a+h)=f(a)+Lh+r(h)$ with $r(h)=o(|h|)$, division by $h$ and passage to the limit shows $f'(a)=L$.

This formulation says that the derivative is the coefficient of the best first-order linear model. It is a linear transformation from an input perturbation $h$ to the leading output perturbation $f'(a)h$. This will generalize naturally to derivatives represented by matrices.

### 10.3.1 Worked approximation

Let $f(x)=x^2$ and expand around $a=10$:

$$
f(10+h)=100+20h+h^2.
$$

For $h=0.01$,

$$
f(10.01)\approx100+0.2=100.2,
$$

while the exact value is $100.2001$. The linear approximation discards an error of $0.0001=h^2$.

If $h$ is halved, the discarded squared term becomes one quarter as large. The output perturbation may still be substantial even when the input is relatively small. The derivative captures the leading sensitivity, while curvature governs how quickly the local approximation deteriorates.

### 10.3.2 Tangent line and linearization

The tangent-line approximation to $f(x)$ at $a$ is

$$
L_a(x)=f(a)+f'(a)(x-a).
$$

For $f(x)=x^3$ near $a=2$,

$$
L_2(x)=8+12(x-2).
$$

At $x=2.05$, the approximation gives 8.6. The exact value is $2.05^3=8.615125$. The difference is $0.015125$.

This is the central numerical strategy behind solving nonlinear equations iteratively: replace an inconvenient nonlinear model by a nearby linear one, solve that approximation, and update the point at which the model is formed.

### 10.3.3 Differential notation

The differential of $f$ at $a$ is the linear map

$$
df_a(h)=f'(a)h.
$$

In traditional notation $dy=f'(x)\,dx$, where $dx$ specifies an input perturbation and $dy$ is its first-order output approximation. The actual difference $\Delta y=f(x+\Delta x)-f(x)$ generally differs from $dy$ by higher-order terms.

For example, with $y=x^2$, $x=5$ and $dx=0.1$,

$$
dy=10(0.1)=1,
\qquad
\Delta y=5.1^2-25=1.01.
$$

The differential is exact for a linear or affine function, and approximate for a nonlinear function.

---

## 10.4 Algebraic differentiation rules

The following rules are consequences of the limit definition. Assume the functions are differentiable at the point in question.

### 10.4.1 Constants, sums and scalar multiplication

If $f(x)=c$, the difference quotient is always zero, so $f'(x)=0$.

For differentiable $f,g$ and constants $\alpha,\beta$,

$$
(\alpha f+\beta g)'=\alpha f'+\beta g'.
$$

Indeed the difference quotient of the sum equals the corresponding sum of difference quotients, and the limit laws of Chapter 9 apply.

Thus the differentiation operator is linear, even though the functions it differentiates may themselves be nonlinear.

### 10.4.2 Power rule for integer exponents

For positive integer $n$,

$$
\boxed{\frac{d}{dx}x^n=nx^{n-1}.}
$$

By the binomial theorem,

$$
(x+h)^n=x^n+nx^{n-1}h+\sum_{k=2}^n\binom nk x^{n-k}h^k.
$$

Subtract $x^n$ and divide by $h$. The first term is $nx^{n-1}$ and every remaining term contains a positive power of $h$, so tends to zero.

For a constant power $x^0=1$, its derivative is zero separately. Negative and noninteger exponents can be derived using later rules, with attention to their domains.

Example:

$$
\frac d{dx}(4x^5-3x^2+7x-9)=20x^4-6x+7.
$$

### 10.4.3 Product rule

For $p(x)=f(x)g(x)$, insert and subtract $f(x+h)g(x)$:

$$
\begin{aligned}
\frac{p(x+h)-p(x)}h
&=f(x+h)\frac{g(x+h)-g(x)}h\\
&\quad+g(x)\frac{f(x+h)-f(x)}h.
\end{aligned}
$$

Since differentiability implies continuity, $f(x+h)\to f(x)$. Taking limits yields

$$
\boxed{(fg)'=f'g+fg'.}
$$

It is not $f'g'$. Both factors can contribute to change, and each contribution is weighted by the present value of the other factor.

Example: $f(x)=(x^2+1)(3x-2)$. Then

$$
f'(x)=2x(3x-2)+3(x^2+1)=9x^2-4x+3.
$$

Expanding first gives the same result; product differentiation avoids unnecessary expansion for larger expressions.

### 10.4.4 Reciprocal and quotient rules

If $g(x)\ne0$, continuity ensures $g(x+h)$ remains nonzero for sufficiently small $h$. Compute

$$
\frac{1/g(x+h)-1/g(x)}h
=-\frac{(g(x+h)-g(x))/h}{g(x+h)g(x)}.
$$

Taking limits,

$$
(1/g)'=-g'/g^2.
$$

Combining with the product rule gives

$$
\boxed{\left(\frac fg\right)'=\frac{f'g-fg'}{g^2}.}
$$

For $f(x)=(x^2+1)/(x-1)$ with $x\ne1$,

$$
f'(x)=\frac{2x(x-1)-(x^2+1)}{(x-1)^2}
=\frac{x^2-2x-1}{(x-1)^2}.
$$

No algebraic simplification of the derivative restores differentiability at the excluded point $x=1$.

The negative-integer power rule follows by setting $g(x)=x^n$ in the reciprocal rule, with $x\ne0$.

### 10.4.5 Product of many factors

Repeated application gives

$$
\frac d{dx}\prod_{i=1}^n f_i(x)=
\sum_{i=1}^n f_i'(x)\prod_{j\ne i}f_j(x).
$$

The formula differentiates one factor at a time and adds the contributions. It holds even when some factors are zero. Dividing by the product to obtain a logarithmic differentiation formula requires all divided factors to be nonzero.

---

## 10.5 The chain rule

Many functions in engineering and mathematical modeling are compositions. For example, a control setting $u$ determines a throughput estimate $q(u)$, and a cost model $C(q)$ converts throughput into cost. The overall cost is $C(q(u))$.

If a small perturbation $\Delta u$ produces $\Delta q\approx q'(u)\Delta u$ and $\Delta C\approx C'(q)\Delta q$, then

$$
\Delta C\approx C'(q(u))q'(u)\Delta u.
$$

This intuition becomes the chain rule:

$$
\boxed{(f\circ g)'(x)=f'(g(x))g'(x).}
$$

### 10.5.1 Proof using local linearization

Suppose $g$ is differentiable at $a$ and $f$ is differentiable at $b=g(a)$. Write

$$
g(a+h)=b+g'(a)h+r_g(h),\qquad r_g(h)=o(|h|).
$$

Let $k=g(a+h)-b$. Then $k=O(|h|)$ and $k\to0$. Differentiability of $f$ gives

$$
f(b+k)=f(b)+f'(b)k+r_f(k),\quad r_f(k)=o(|k|).
$$

Substitute the expression for $k$:

$$
f(g(a+h))=f(b)+f'(b)g'(a)h+f'(b)r_g(h)+r_f(k).
$$

The first remainder is $o(|h|)$. The second is also $o(|h|)$ because $k=O(|h|)$; if $k=0$ the remainder is zero. Thus the composite has the stated derivative.

This proof handles the case where the inner function sometimes has zero increment, avoiding an invalid division by $g(a+h)-g(a)$.

### 10.5.2 Worked examples

Differentiate

$$
f(x)=(3x^2+2)^5.
$$

Set $u=3x^2+2$, so $du/dx=6x$. The outer derivative with respect to $u$ is $5u^4$. Hence

$$
f'(x)=30x(3x^2+2)^4.
$$

For a deeper composition,

$$
g(x)=\left(1+(2x-3)^2\right)^4,
$$

we obtain

$$
g'(x)=4\left(1+(2x-3)^2\right)^3
\cdot 2(2x-3)\cdot2
=16(2x-3)\left(1+(2x-3)^2\right)^3.
$$

Each layer contributes its own local derivative. Omitting the derivative of an inner layer is a common error.

### 10.5.3 Chain rule as a computational graph

For $F(x)=(x^2+1)^3$, create intermediate variables:

~~~text
x ── square ──► a = x² ── add 1 ──► b = a+1 ── cube ──► F = b³
    local 2x             local 1                    local 3b²
~~~

The derivative with respect to $x$ is $3b^2\cdot1\cdot2x=6x(x^2+1)^2$.

At $x=2$, the graph values are $a=4$, $b=5$, $F=125$. The derivative is $3(25)(4)=300$. The leading change for a sufficiently small increase $h$ in $x$ is approximately $300h$.

The computational graph interpretation allows differentiation of arbitrarily complicated programs composed of differentiable primitives. This is the foundation of automatic differentiation, which we will implement in a small example later.

### 10.5.4 Units and composition

If $q(u)$ gives tokens per second and $C(q)$ gives cost per hour, then $C'(q)$ has units cost per hour per unit of throughput. Multiplying by $q'(u)$ cancels the intermediate throughput unit, yielding cost per hour per unit of the control variable.

The chain rule is not just a formal symbol manipulation; it describes how sensitivity propagates through composed relationships.

---

## 10.6 Elementary transcendental derivatives

Some of the most important functions in mathematics are not finite polynomials. Exponentials express proportional growth and decay, logarithms express relative scales, and trigonometric functions describe oscillatory systems.

### 10.6.1 The exponential function

The natural exponential function $e^x$ satisfies $e^{x+h}=e^xe^h$. Using the standard defining exponential limit

$$
\lim_{h\to0}\frac{e^h-1}h=1,
$$

we obtain

$$
\frac d{dx}e^x
=e^x\lim_{h\to0}\frac{e^h-1}h
=\boxed{e^x}.
$$

For completeness, the limit can be established by defining the exponential via the convergent series

$$
e^h=\sum_{k=0}^\infty\frac{h^k}{k!}.
$$

For $|h|\le1$,

$$
|e^h-1-h|
\le |h|^2\sum_{k=2}^\infty\frac1{k!}.
$$

The numerical sum is finite by comparison with a geometric series; for $k\ge2$, $k!\ge 2^{k-1}$. Thus $(e^h-1)/h=1+O(|h|)$, establishing the limit. The identity $e^{x+h}=e^xe^h$ follows from the ordinary binomial theorem and the product of absolutely convergent series.

Apply the chain rule:

$$
\frac d{dx}e^{u(x)}=e^{u(x)}u'(x).
$$

For $a>0$, $a^x=e^{x\ln a}$, so $(a^x)'=a^x\ln a$.

Example: if a simplified decay model is $q(t)=10e^{-0.2t}$, then $q'(t)=-2e^{-0.2t}=-0.2q(t)$. The rate is proportional to the current magnitude.

### 10.6.2 Natural logarithm

For $x>0$, let $y=\ln x$, so $e^y=x$. The logarithm is the inverse of the strictly increasing natural exponential.

A direct derivative argument uses

$$
\frac{\ln(x+h)-\ln x}{h}=
\frac{k}{x(e^k-1)},\quad k=\ln(x+h)-\ln x.
$$

For sufficiently small $h$ we have $x+h>0$, and continuity of the logarithm gives $k\to0$. The exponential limit implies the quotient approaches $1/x$. Thus

$$
\boxed{\frac d{dx}\ln x=\frac1x,\quad x>0.}
$$

For $x\ne0$, the derivative of $\ln|x|$ is also $1/x$. On the negative half-line, this follows by differentiating $\ln(-x)$ with the chain rule.

For real $a$, define $x^a=e^{a\ln x}$ on $x>0$. Then

$$
\frac d{dx}x^a=a x^{a-1}.
$$

Domains outside the positive half-line depend on the exponent. For example, integer powers may be defined on negative inputs; many irrational real powers are not real there.

### 10.6.3 Logarithmic differentiation

If $y=f(x)>0$, differentiating $\ln y$ gives

$$
\frac{y'}y=\frac d{dx}\ln f(x).
$$

For products or variable exponents, logarithms can simplify the derivative.

Example: $y=x^x$ for $x>0$. Taking logarithms,

$$
\ln y=x\ln x.
$$

Differentiating gives $y'/y=\ln x+1$, hence

$$
\boxed{y'=x^x(\ln x+1).}
$$

The formula $nx^{n-1}$ would be wrong if applied with $n=x$, because that power rule assumes a constant exponent.

### 10.6.4 Sine and cosine

The standard small-angle limits in radians are

$$
\lim_{h\to0}\frac{\sin h}{h}=1,\qquad
\lim_{h\to0}\frac{\cos h-1}{h}=0.
$$

For the first, the unit-circle area comparison gives $\sin h<h<\tan h$ when $0<h<\pi/2$, so $\cos h<\sin h/h<1$. The squeeze theorem and symmetry yield the limit. The second follows from $\cos h-1=-2\sin^2(h/2)$ and the first limit.

Using the angle addition formula,

$$
\frac{\sin(x+h)-\sin x}{h}
=\sin x\,\frac{\cos h-1}h+\cos x\,\frac{\sin h}h.
$$

Therefore $(\sin x)'=\cos x$. Similarly,

$$
\boxed{(\cos x)'=-\sin x.}
$$

The quotient rule gives

$$
(\tan x)'=\sec^2x=\frac1{\cos^2x}
$$

where $\cos x\ne0$.

Example: $s(t)=A\sin(\omega t+\phi)$ models a sinusoidal displacement. Its derivative is $s'(t)=A\omega\cos(\omega t+\phi)$, and its second derivative is $s''(t)=-A\omega^2\sin(\omega t+\phi)=-\omega^2s(t)$.

This is a preview of how differential equations encode physical dynamics.

### 10.6.5 Reference table

| Function | Derivative | Domain condition |
|---|---|---|
| $c$ | $0$ | All real inputs |
| $x^n$, positive integer $n$ | $nx^{n-1}$ | All real inputs |
| $x^a$, real $a$ | $ax^{a-1}$ | $x>0$ sufficient |
| $\sqrt x$ | $1/(2\sqrt x)$ | $x>0$ |
| $e^x$ | $e^x$ | All real inputs |
| $\ln x$ | $1/x$ | $x>0$ |
| $\sin x$ | $\cos x$ | All real inputs |
| $\cos x$ | $-\sin x$ | All real inputs |
| $\tan x$ | $\sec^2x$ | $\cos x\ne0$ |

Use the table with the chain rule rather than memorizing a separate formula for every composition.

---

## 10.7 Implicit, inverse and parametric differentiation

Not every useful model provides its dependent variable explicitly as $y=f(x)$. Relationships may instead be specified by equations. Differentiation helps analyze these relationships without first solving them in closed form.

### 10.7.1 Implicit differentiation

Consider the circle

$$
x^2+y^2=25.
$$

Near a point with $y\ne0$, one may choose either the upper or lower local branch $y(x)=\pm\sqrt{25-x^2}$. Differentiating both sides with respect to $x$ along a differentiable branch,

$$
2x+2y\frac{dy}{dx}=0.
$$

Thus

$$
\boxed{\frac{dy}{dx}=-\frac xy,\quad y\ne0.}
$$

At $(3,4)$ the slope is $-3/4$, and the tangent line is $y-4=-(3/4)(x-3)$.

At $(5,0)$ the denominator vanishes. This is not simply a numerical inconvenience: the circle has a vertical tangent there, and no differentiable local branch $y(x)$ exists through that point on an open interval of $x$. One can instead describe $x$ as a local function of $y$.

More generally, if a differentiable curve is described by $F(x,y(x))=0$, the multivariable chain rule (previewed later) suggests

$$
F_x+F_y y'=0,\qquad y'=-F_x/F_y
$$

when $F_y\ne0$. The partial derivatives $F_x,F_y$ measure sensitivity in the corresponding coordinate while the other coordinate is fixed.

An implicit differentiation calculation assumes the relevant differentiable branch exists. The implicit function theorem supplies general conditions for that existence; this chapter does not prove the full theorem.

### 10.7.2 Derivative of an inverse function

Suppose $f$ is continuous and strictly monotone on an open interval $I$, differentiable at an interior point $a$, and $f'(a)\ne0$. Let $b=f(a)$ and $g=f^{-1}$ on $f(I)$.

A continuous strictly monotone function on an interval has a continuous inverse on its image. Therefore as $y\to b$, $x=g(y)\to a$. For $y\ne b$,

$$
\frac{g(y)-g(b)}{y-b}
=\frac{x-a}{f(x)-f(a)}.
$$

Since the reciprocal of the difference quotient tends to $1/f'(a)$,

$$
\boxed{(f^{-1})'(b)=\frac1{f'(a)}=\frac1{f'(f^{-1}(b))}.}
$$

The nonzero derivative condition is essential. For $f(x)=x^3$, the inverse is $x^{1/3}$, whose slope is not finite at zero.

An inverse problem whose forward function is nearly flat can be highly sensitive: a small $|f'(a)|$ corresponds to a large inverse derivative. This is the scalar counterpart of small singular values and large inverse norm from Chapter 8.

For $f(x)=\sin x$ on $(-\pi/2,\pi/2)$, $f$ is strictly increasing with $\cos x>0$. Its inverse is $\arcsin y$ for $-1<y<1$. Therefore

$$
\frac d{dy}\arcsin y=\frac1{\cos(\arcsin y)}
=\frac1{\sqrt{1-y^2}}.
$$

Likewise, $\frac d{dx}\arctan x=1/(1+x^2)$, since the derivative of tangent is $1+\tan^2x$.

### 10.7.3 Parametric curves

A trajectory may be described by two functions of a parameter:

$$
x=x(t),\qquad y=y(t).
$$

The tangent vector is $(x'(t),y'(t))^T$. When $x'(t)\ne0$ and the curve can be locally represented as $y(x)$,

$$
\frac{dy}{dx}=\frac{y'(t)}{x'(t)}.
$$

For $x=t^2+1$, $y=t^3$, at $t=2$,

$$
x=5,\quad y=8,\quad x'=4,\quad y'=12.
$$

Thus the tangent slope is 3. This is not the derivative with respect to time; it is the ratio of the two coordinate rates.

The speed along a planar trajectory is $\sqrt{(x'(t))^2+(y'(t))^2}$, the Euclidean norm of its velocity vector. Speed is not the same as slope.

---

## 10.8 Higher derivatives, smoothness and curvature

Differentiate $f'$ again when possible. The result is the second derivative,

$$
f''(x)=\frac{d^2f}{dx^2}.
$$

Repeated differentiation yields $f^{(k)}(x)$, the derivative of order $k$. By convention $f^{(0)}=f$.

For $f(x)=x^4-2x^2$,

$$
\begin{aligned}
f'(x)&=4x^3-4x,\\
f''(x)&=12x^2-4,\\
f^{(3)}(x)&=24x,\\
f^{(4)}(x)&=24,\\
f^{(5)}(x)&=0.
\end{aligned}
$$

A polynomial of degree $n$ has an $n$th derivative that is constant and all higher derivatives zero.

### 10.8.1 Smoothness classes

A function is of class $C^k$ on an open interval if its derivatives through order $k$ exist and are continuous there. A $C^0$ function is continuous; a $C^1$ function has a continuous first derivative; a $C^\infty$ function is differentiable to all orders with continuous derivatives.

Differentiability alone does not guarantee that the derivative is continuous. Define

$$
f(x)=
\begin{cases}x^2\sin(1/x)&x\ne0,\\0&x=0.\end{cases}
$$

At zero, the difference quotient is $h\sin(1/h)$, whose absolute value is at most $|h|$, so $f'(0)=0$. Away from zero,

$$
f'(x)=2x\sin(1/x)-\cos(1/x).
$$

The first term tends to zero, but the second oscillates without a limit near zero. Consequently $f$ is differentiable everywhere but not $C^1$.

This distinction matters in numerical convergence proofs. A theorem requiring continuous second derivatives cannot be applied merely because a first derivative can be calculated.

### 10.8.2 Piecewise differentiation

Let the hinge function be

$$
r(x)=\max(0,x)=
\begin{cases}0&x\le0,\\x&x>0.\end{cases}
$$

For negative $x$, the derivative is 0. For positive $x$, it is 1. At zero, the one-sided derivatives differ, so the ordinary derivative does not exist.

This function is continuous and 1-Lipschitz. It is a useful example of a nonsmooth operation common in neural networks and optimization. Some software assigns a chosen derivative-like value at zero, but that convention is not the ordinary mathematical derivative.

The absolute-value function has a similar kink at zero. By contrast the square $x^2$ is smooth even where its slope is zero. A zero derivative does not by itself indicate a nonsmooth point.

### 10.8.3 Interpreting the second derivative

The first derivative describes slope; the second describes how the slope changes.

- If $f''>0$ on an interval, the slope increases there.
- If $f''<0$, the slope decreases there.
- If $f''=0$ at a point, more analysis is needed before assigning any curvature classification.

For a time-dependent position $s(t)$, $s''(t)$ is acceleration. For a scalar objective $J(x)$, $J''(x)$ gives local curvature of the graph and controls how rapidly the marginal cost changes.

This second-derivative notion is distinct from the geometric curvature of a planar graph, whose magnitude at a smooth point is $|f''(x)|/[1+(f'(x))^2]^{3/2}$. In optimization, “curvature” often refers to the second derivative or Hessian rather than this geometric expression.

---

## 10.9 The mean value theorem and its consequences

Chapter 9 gave us existence results for continuous functions. Combining them with differentiability yields a powerful connection between derivatives and finite changes.

### 10.9.1 Fermat's stationary-point theorem

If a function has a local maximum or minimum at an interior point $c$ and is differentiable there, then

$$
\boxed{f'(c)=0.}
$$

For a local minimum, $f(c+h)-f(c)\ge0$ for sufficiently small positive and negative $h$. Dividing by positive $h$ gives a nonnegative quotient; dividing by negative $h$ gives a nonpositive one. If both one-sided limits agree, they must equal zero. The maximum proof is analogous.

This is only a necessary condition for differentiable interior extrema. The converse is false: $f(x)=x^3$ has $f'(0)=0$ but neither a local minimum nor maximum there.

### 10.9.2 Rolle's theorem

**Theorem.** If $f$ is continuous on $[a,b]$, differentiable on $(a,b)$, and $f(a)=f(b)$, then some $c\in(a,b)$ satisfies $f'(c)=0$.

**Proof.** By the extreme value theorem, $f$ attains both maximum and minimum on $[a,b]$. If it is constant, any interior point works. Otherwise at least one extreme value differs from the common endpoint value, so it is achieved at an interior point. Fermat's theorem gives derivative zero there.

Every hypothesis has a role. If a function jumps at an endpoint or has an interior corner, the conclusion may fail.

### 10.9.3 Lagrange mean value theorem (MVT)

**Theorem.** If $f$ is continuous on $[a,b]$ and differentiable on $(a,b)$, with $a<b$, then some $c\in(a,b)$ satisfies

$$
\boxed{f'(c)=\frac{f(b)-f(a)}{b-a}.}
$$

In words: some instantaneous rate equals the average rate.

**Proof.** Subtract the secant line's slope from the function:

$$
g(x)=f(x)-\frac{f(b)-f(a)}{b-a}(x-a).
$$

Then $g(a)=g(b)$ and $g$ inherits the continuity and differentiability hypotheses. Rolle's theorem gives a point $c$ where

$$
g'(c)=f'(c)-\frac{f(b)-f(a)}{b-a}=0.
$$

Therefore the desired equality holds.

### 10.9.4 Numerical example

For $f(x)=x^2$ on $[1,4]$, the average rate is

$$
\frac{16-1}{4-1}=5.
$$

The derivative $f'(x)=2x$ equals 5 at $c=2.5$. That point lies inside the interval, as guaranteed.

The theorem does not say $c$ is always the midpoint. For $f(x)=x^3$ on $[0,2]$, the average rate is 4 and $f'(c)=3c^2=4$, so $c=2/\sqrt3\approx1.155$.

### 10.9.5 Monotonicity from derivative signs

If $f'(x)\ge0$ throughout an interval, then $f$ is nondecreasing there. For any $a<b$ inside the interval, the MVT gives

$$
f(b)-f(a)=f'(c)(b-a)\ge0.
$$

If $f'(x)>0$ everywhere, then the function is strictly increasing. Similarly $f'\le0$ implies nonincreasing, and $f'<0$ implies strictly decreasing.

If $f'(x)=0$ everywhere on an interval, $f$ is constant there. Zero derivative at only one point does not imply constancy.

The strict sign condition is sufficient, not necessary, for strict monotonicity: $x^3$ is strictly increasing on $\mathbb R$ despite having derivative zero at zero.

### 10.9.6 Lipschitz continuity and sensitivity

If $|f'(x)|\le M$ on an interval, the mean value theorem gives

$$
|f(x)-f(y)|\le M|x-y|.
$$

A bounded derivative thus gives a Lipschitz constant. This strengthens the continuity theory of Chapter 9 by providing a mechanism for deriving numerical sensitivity bounds.

For $f(x)=\sin x$, $|f'(x)|=|\cos x|\le1$, so sine is globally 1-Lipschitz.

For $g(x)=1/(2+x)$ on $[0,1]$, $|g'(x)|=1/(2+x)^2\le1/4$. This recovers the contraction constant used in Chapter 9, now without directly manipulating difference quotients.

Conversely, if $f$ is Lipschitz with constant $L$ and is differentiable at a point, then $|f'|\le L$ there by taking the limit of the Lipschitz-bounded difference quotient. Lipschitz continuity itself does not guarantee differentiability everywhere.

### 10.9.7 Lower derivative bounds and inverse errors

If $f'(x)\ge m>0$ everywhere on an interval, the MVT gives

$$
|f(x)-f(y)|\ge m|x-y|.
$$

Thus the inverse function on its image is Lipschitz with constant at most $1/m$.

If $r$ is a root and an approximate solution $x$ lies in such an interval,

$$
|x-r|\le |f(x)|/m.
$$

The same conclusion holds when $f'(x)\le-m<0$. This connects residual and location error, filling in a condition we identified in Chapter 9. Without a lower slope bound, residual alone need not guarantee accuracy.

### 10.9.8 Cauchy's mean value theorem and l'Hôpital's rule

For continuous $f,g$ on $[a,b]$, differentiable on $(a,b)$, Rolle's theorem applied to

$$
H(x)=(f(b)-f(a))(g(x)-g(a))
-(g(b)-g(a))(f(x)-f(a))
$$

shows there exists $c\in(a,b)$ with

$$
(f(b)-f(a))g'(c)=(g(b)-g(a))f'(c).
$$

This is Cauchy's mean value theorem.

A useful special form of l'Hôpital's rule follows. Suppose as $x\to a$ both $f(x)$ and $g(x)$ tend to zero, and their extensions by zero at $a$ are continuous near $a$ and differentiable away from $a$. Suppose $g'(x)\ne0$ in a punctured neighborhood. If $f'(x)/g'(x)\to L$, then $f(x)/g(x)\to L$.

Apply Cauchy's theorem between $a$ and $x$ to write $f(x)/g(x)=f'(c)/g'(c)$ for a point $c$ between them (the ordinary MVT gives $g(x)\ne0$). As $x\to a$, $c\to a$, yielding the limit.

For example,

$$
\lim_{x\to0}\frac{e^x-1}{x}=1
$$

also follows because the ratio of derivatives is $e^x\to1$. But this argument relies on an independent proof of the derivative of $e^x$ (already given), so it cannot be used to derive that derivative circularly.

Other versions of l'Hôpital's rule cover certain infinite limits under additional hypotheses. It is not valid for arbitrary quotient limits or when those conditions fail. In particular, differentiating numerator and denominator is a limit theorem, not a general formula for differentiating quotients.

---

## 10.10 Derivatives and scalar optimization

Optimization asks for the best feasible decision under a specified objective. Differentiation tells us the local direction in which that objective improves.

### 10.10.1 Critical points and boundary points

For a continuous objective $f$ on a closed bounded interval $[a,b]$, the extreme value theorem guarantees global extrema.

To locate them, inspect:

1. Interior points with $f'(x)=0$ (stationary points).
2. Interior points where the ordinary derivative does not exist.
3. Endpoints $a,b$.

This is a necessary candidate classification, not a guarantee that the candidate set is finite. Some functions have infinitely many stationary points or flat intervals.

As a simple example, minimize $f(x)=x^2-6x+10$ over $[0,5]$. Then $f'(x)=2x-6$, so the sole interior stationary point is $x=3$. Evaluate:

$$
f(0)=10,\quad f(3)=1,\quad f(5)=5.
$$

Hence $x=3$ is the global minimizer and $x=0$ is the global maximizer.

If the feasible interval were $[0,2]$, the stationary point would not be feasible. The global minimum would instead be at $x=2$, with derivative $f'(2)=-2\ne0$. Fermat's theorem does not require a zero derivative at a constrained boundary.

### 10.10.2 First derivative test

Suppose $f$ is continuous at a candidate $c$ and differentiable on intervals just to its left and right.

- If $f'$ changes from negative to positive, $c$ is a strict local minimum.
- If $f'$ changes from positive to negative, $c$ is a strict local maximum.
- If the strict sign stays the same on both sides, $c$ is not a local extremum.

These conclusions follow from monotonicity via the mean value theorem.

For $f(x)=x^3-3x$, $f'(x)=3(x-1)(x+1)$:

| Interval | Sign of $f'$ | Behavior |
|---|---|---|
| $(-\infty,-1)$ | Positive | Increasing |
| $(-1,1)$ | Negative | Decreasing |
| $(1,\infty)$ | Positive | Increasing |

Thus $x=-1$ is a local maximum and $x=1$ a local minimum. Neither is a global extremum on all of $\mathbb R$, because the objective is unbounded above and below.

### 10.10.3 Second derivative test

Suppose $f'(c)=0$ and $f''(c)>0$, with $f$ twice differentiable in a neighborhood of $c$.

Since

$$
\lim_{h\to0}\frac{f'(c+h)-f'(c)}h=f''(c)>0,
$$

the quotient is positive for sufficiently small nonzero $h$. As $f'(c)=0$, this means $f'(c+h)<0$ to the left and $f'(c+h)>0$ to the right. Therefore $c$ is a strict local minimum.

If $f''(c)<0$, the reverse signs give a strict local maximum.

If $f''(c)=0$, the test is inconclusive. Compare $x^4$, $-x^4$ and $x^3$ at zero: all have first and second derivative zero, but the first has a strict minimum, the second a strict maximum, and the third neither.

### 10.10.4 Convexity preview

A scalar function is convex on an interval if for any $x,y$ in the interval and $t\in[0,1]$,

$$
f((1-t)x+ty)\le(1-t)f(x)+tf(y).
$$

Its graph lies no higher than the chord between any two points. For twice differentiable functions on intervals, $f''\ge0$ is equivalent to convexity.

To see one direction, $f''\ge0$ implies $f'$ is nondecreasing. For $x<z<y$, the mean value theorem gives

$$
\frac{f(z)-f(x)}{z-x}\le\frac{f(y)-f(z)}{y-z},
$$

because the two secant slopes equal derivatives at ordered points. Rearranging gives the chord inequality. Conversely, convexity implies ordered secant slopes; taking limits at their endpoints yields a nondecreasing derivative, which in turn implies nonnegative second derivative where it exists.

If $f''\ge0$ and $f'(c)=0$ on an interval, then $f'$ is nonpositive to the left and nonnegative to the right. Thus $c$ is a global minimum on that interval. Strictly positive curvature gives strict convexity and at most one minimizer.

These are stronger guarantees than ordinary local second-derivative tests. Volume II will develop convex sets, convex functions and optimality conditions systematically.

### 10.10.5 A marginal tradeoff example

Suppose a toy model of a continuous control setting $q>0$ produces the objective

$$
J(q)=\frac{12}{q}+3q.
$$

The first cost component decreases as $q$ grows, while the second increases. Differentiate:

$$
J'(q)=-\frac{12}{q^2}+3,\qquad
J''(q)=\frac{24}{q^3}>0.
$$

At the stationary point,

$$
\frac{12}{q^2}=3\Rightarrow q^*=2.
$$

As curvature is positive over the domain, this is the unique global minimum. The objective value is $J(2)=12$. The optimality equation balances the marginal decrease of the first term with the marginal increase of the second.

If the allowed setting is restricted to an interval excluding 2, the constrained solution lies at the appropriate boundary. If $q$ must be a discrete hardware setting, compare feasible settings; the continuous derivative condition only solves the relaxed model.

---

## 10.11 Taylor's theorem and local models

The tangent line is the first-order approximation of a differentiable function. Higher derivatives allow more accurate approximations.

### 10.11.1 Taylor polynomials

If $f$ has derivatives through order $n$ at $a$, define its degree-$n$ Taylor polynomial

$$
\boxed{T_n(x)=\sum_{k=0}^n\frac{f^{(k)}(a)}{k!}(x-a)^k.}
$$

This polynomial agrees with $f$ and its first $n$ derivatives at the expansion point. The factors $k!$ arise because differentiating $(x-a)^k$ exactly $k$ times gives $k!$.

The first few cases are

$$
T_0(a+h)=f(a),
$$

$$
T_1(a+h)=f(a)+f'(a)h,
$$

$$
T_2(a+h)=f(a)+f'(a)h+\frac12f''(a)h^2.
$$

The quadratic term captures curvature, which the tangent approximation ignores.

### 10.11.2 Taylor's theorem with Lagrange remainder

Suppose $f$ has continuous derivatives through order $n+1$ on an interval containing $a,x$. Then for some $\xi$ between $a$ and $x$,

$$
\boxed{f(x)=T_n(x)+\frac{f^{(n+1)}(\xi)}{(n+1)!}(x-a)^{n+1}.}
$$

A short proof uses repeated Rolle's theorem. For $x\ne a$, let $R=f(x)-T_n(x)$ and define

$$
G(t)=f(t)-T_n(t)-R\left(\frac{t-a}{x-a}\right)^{n+1}.
$$

Then $G(a)=G(x)=0$ and $G'(a)=\cdots=G^{(n)}(a)=0$. Rolle's theorem gives a zero of $G'$ between $a$ and $x$; applying Rolle repeatedly using the zeros at $a$ gives a point $\xi$ between $a,x$ with $G^{(n+1)}(\xi)=0$. Since the derivative of order $n+1$ of $T_n$ vanishes,

$$
0=f^{(n+1)}(\xi)-R\frac{(n+1)!}{(x-a)^{n+1}}.
$$

Solving for $R$ gives the formula. At $x=a$ the identity is immediate.

If $|f^{(n+1)}(t)|\le M$ on the relevant interval, the error obeys

$$
\boxed{|f(x)-T_n(x)|\le\frac{M|x-a|^{n+1}}{(n+1)!}.}
$$

This is an actual accuracy statement under a derivative bound, not merely an intuitive approximation.

### 10.11.3 Worked example: exponential approximation

Expand $e^x$ around zero:

$$
T_3(x)=1+x+\frac{x^2}{2}+\frac{x^3}{6}.
$$

For $x=0.2$,

$$
T_3(0.2)=1+0.2+0.02+0.001333333\ldots
=1.221333333\ldots.
$$

The true value is approximately $1.221402758$, so the error is about $0.000069425$.

The fourth derivative is $e^t$, bounded by $e^{0.2}$ on $[0,0.2]$. Hence

$$
|e^{0.2}-T_3(0.2)|\le e^{0.2}\frac{0.2^4}{24}
\approx0.000081427.
$$

The actual error lies below the bound. In practice a certified calculation would use a rigorously justified upper bound on $e^{0.2}$ (for instance 1.25), rather than treat a rounded numerical evaluation as exact.

### 10.11.4 Worked example: square-root sensitivity

Let $f(x)=\sqrt x$ and expand around $a=4$.

$$
f(4)=2,\qquad f'(4)=1/4,\qquad f''(4)=-1/32.
$$

Therefore

$$
\sqrt{4+h}\approx2+\frac h4-\frac{h^2}{64}.
$$

For $h=0.1$, the first-order model is 2.025, the second-order model is 2.02484375, and $\sqrt{4.1}\approx2.024845673$.

The quadratic model has a much smaller error here. Since $f^{(3)}(x)=3/(8x^{5/2})$ for $x>0$, on $[4,4.1]$ it is at most $3/256$. The quadratic approximation's error is at most $(3/256)(0.1)^3/6=1.953125\times10^{-6}$.

Approaching zero, however, the derivatives of the square root become unbounded. A Taylor model constructed far from zero may fail badly when used near that boundary.

### 10.11.5 Common Maclaurin expansions

Taylor polynomials centered at zero are called Maclaurin polynomials.

For sine, using alternating derivatives,

$$
\sin x=x-\frac{x^3}{3!}+\frac{x^5}{5!}-\cdots.
$$

For cosine,

$$
\cos x=1-\frac{x^2}{2!}+\frac{x^4}{4!}-\cdots.
$$

For the natural exponential,

$$
e^x=1+x+\frac{x^2}{2!}+\frac{x^3}{3!}+\cdots.
$$

For any fixed real $x$, these infinite expansions converge to the functions: the Taylor remainder bounds decay to zero as the factorial in the denominator dominates fixed powers of $|x|$. For the exponential, the derivative bound can be chosen as $e^{|x|}$; for sine and cosine the bound is 1.

The geometric identity from Chapter 9 also gives

$$
\frac1{1-x}=1+x+x^2+x^3+\cdots,\qquad |x|<1.
$$

The domain of a series matters. The same geometric expansion diverges at $x=2$ even though $1/(1-x)$ is defined there.

### 10.11.6 Smoothness is not the same as analyticity

A function is real analytic near a point if it equals a convergent power series in a neighborhood of that point. A $C^\infty$ function need not be analytic.

The classical example is

$$
f(x)=
\begin{cases}
e^{-1/x^2}&x\ne0,\\
0&x=0.
\end{cases}
$$

Every derivative at zero is zero. Indeed away from zero, repeated differentiation gives a polynomial in $1/x$ times $e^{-1/x^2}$. For every fixed nonnegative integer $m$, $|x|^{-m}e^{-1/x^2}\to0$ as $x\to0$, because the exponential dominates powers. Applying the difference quotient inductively gives every derivative at zero equal to zero and continuous there.

Thus the Taylor series centered at zero is identically zero, but $f(x)>0$ whenever $x\ne0$. A formal Taylor series does not necessarily reproduce its original function. Justify the remainder or analyticity before replacing a function with its infinite expansion.

---

## 10.12 Newton's method for nonlinear equations

Chapter 9 developed bisection: a reliable root-finding method based on continuity and sign-changing brackets. Differentiation permits a faster local strategy.

Suppose we want to solve

$$
f(x)=0.
$$

At the current approximation $x_k$, form its tangent model:

$$
f(x_k+h)\approx f(x_k)+f'(x_k)h.
$$

Set the linear model to zero and solve for $h$:

$$
h=-\frac{f(x_k)}{f'(x_k)}.
$$

This gives Newton's iteration,

$$
\boxed{x_{k+1}=x_k-\frac{f(x_k)}{f'(x_k)},}
$$

when the derivative is nonzero.

It is an iterative linearization procedure, analogous in spirit to solving linear systems in Chapter 7. The later chapter on multivariable calculus will make the matrix version more natural.

### 10.12.1 Worked root computation

Let $f(x)=x^2-2$, so $f'(x)=2x$. Starting from $x_0=1$, Newton becomes

$$
x_{k+1}=x_k-\frac{x_k^2-2}{2x_k}
=\frac12\left(x_k+\frac2{x_k}\right).
$$

| $k$ | $x_k$ (rounded) | $\lvert x_k^2-2\rvert$ (rounded) |
|---:|---:|---:|
| 0 | 1.000000000 | 1 |
| 1 | 1.500000000 | 0.25 |
| 2 | 1.416666667 | 0.00694444 |
| 3 | 1.414215686 | $6.0073\times10^{-6}$ |
| 4 | 1.414213562 | $4.51\times10^{-12}$ |

For this equation, the error relative to $r=\sqrt2$ has the exact identity

$$
x_{k+1}-r
=\frac{x_k^2+r^2-2rx_k}{2x_k}
=\frac{(x_k-r)^2}{2x_k}.
$$

For positive $x_k$ this is nonnegative. The identity explains why sufficiently accurate approximations rapidly improve.

### 10.12.2 Local quadratic convergence theorem

Suppose $f\in C^2$ near a root $r$, $f(r)=0$, and $f'(r)\ne0$.

By continuity of $f'$, choose a closed neighborhood of $r$ on which $|f'|\ge m>0$. Let $|f''|\le M$ there (continuous second derivatives on the compact neighborhood supply a finite bound).

For a current $x$ in that neighborhood, expand $f(r)$ around $x$:

$$
0=f(x)+f'(x)(r-x)+\frac12f''(\xi)(r-x)^2
$$

for some $\xi$ between $x$ and $r$.

Rearrange:

$$
x-\frac{f(x)}{f'(x)}-r
=\frac{f''(\xi)}{2f'(x)}(x-r)^2.
$$

Consequently

$$
\boxed{|e_{k+1}|\le\frac{M}{2m}|e_k|^2,\qquad e_k=x_k-r.}
$$

Choose the starting point sufficiently close to $r$ that the bound is at most a fixed fraction of $|e_k|$, for example $1/2$ times it. The iterates stay in the neighborhood and converge, with a quadratic error bound. If $M=0$, the function is locally affine and the next step reaches the root.

This is a local theorem. It requires a simple root (nonzero derivative), adequate smoothness and a sufficiently close starting point. It does not establish global convergence from an arbitrary $x_0$.

If additionally $f''(r)\ne0$, then for nonzero errors sufficiently close to the root,

$$
\frac{e_{k+1}}{e_k^2}\to\frac{f''(r)}{2f'(r)}.
$$

The sign may be negative; the magnitude gives the usual asymptotic quadratic constant.

### 10.12.3 Failure cases

**Zero derivative away from root.** For $f(x)=x^3-1$ at $x_0=0$, $f'(0)=0$ but $f(0)=-1$. The Newton step is undefined.

**Cycle.** For $f(x)=x^3-2x+2$, start at zero. Since $f(0)=2$, $f'(0)=-2$, the first iterate is 1. At 1, $f(1)=1$, $f'(1)=1$, so the next iterate is 0. The method repeats indefinitely.

**Repeated root.** For $f(x)=(x-r)^m$ and positive integer $m>1$, Newton from $x_k\ne r$ gives

$$
x_{k+1}=x_k-\frac{x_k-r}{m},
$$

hence $e_{k+1}=(1-1/m)e_k$. Convergence is linear, not quadratic. The simple-root assumption has failed. If the multiplicity $m$ is known for this example, multiplying the Newton correction by $m$ would reach the root in one step.

**Small derivative.** Even if a derivative is not exactly zero, dividing by a tiny derivative may produce an enormous step and carry the iterate outside the useful model region.

### 10.12.4 Secant and safeguarded methods

The secant method approximates the derivative with a slope obtained from two recent iterates:

$$
x_{k+1}=x_k-f(x_k)
\frac{x_k-x_{k-1}}{f(x_k)-f(x_{k-1})}.
$$

It avoids an explicit derivative but still requires a nonzero denominator and suitable starting values. It is not generally a certified bracketing method.

A safeguarded Newton method maintains a sign-changing interval, tries a Newton step, and falls back to bisection when the proposed step is unsuitable. Its purpose is to combine rapid local convergence with an interval-based safety mechanism. The exact acceptance conditions matter; simply accepting every Newton step that remains within the bracket does not by itself guarantee a useful contraction of bracket width.

The computational laboratory implements a simple conservative rule: accept a Newton proposal only inside the central half of the current bracket, otherwise evaluate the midpoint. Each accepted non-root step removes at least one quarter of the interval width. This may sacrifice some speed but preserves a clear geometric convergence guarantee.

### 10.12.5 Newton's method for stationary points

To optimize a differentiable scalar function $J(x)$, a candidate interior stationary point satisfies $J'(x)=0$. Applying Newton to this equation gives

$$
x_{k+1}=x_k-\frac{J'(x_k)}{J''(x_k)}
$$

when the second derivative is nonzero.

The update can also be derived by minimizing the local quadratic model when curvature is positive:

$$
J(x_k+h)\approx J(x_k)+J'(x_k)h+\tfrac12J''(x_k)h^2.
$$

Set its derivative with respect to $h$ to zero to obtain $h=-J'(x_k)/J''(x_k)$.

A Newton stationary point is not necessarily a minimum: the method may converge to a maximum or saddle-like stationary point in higher dimensions. Negative curvature makes the local quadratic model concave, and a full Newton step need not reduce the original objective.

Line searches, trust regions, curvature modifications and constraints will be developed in Volume II. For now, understand the mathematical distinction between solving an equation and minimizing an objective.

---

## 10.13 Numerical differentiation

A computer may have a callable function rather than a symbolic derivative. Finite differences estimate derivatives from sampled function values.

### 10.13.1 Forward and backward differences

For $h>0$ define

$$
D_h^+f(x)=\frac{f(x+h)-f(x)}h,\qquad
D_h^-f(x)=\frac{f(x)-f(x-h)}h.
$$

Under a bounded second derivative, Taylor's theorem gives

$$
D_h^+f(x)=f'(x)+\frac h2f''(\xi_+),
$$

where $\xi_+$ lies between $x$ and $x+h$. Hence the truncation error is $O(h)$. For the backward difference the leading correction has opposite sign:

$$
D_h^-f(x)=f'(x)-\frac h2f''(\xi_-).
$$

At a domain boundary, a one-sided difference may be necessary because the function cannot be evaluated on the other side.

### 10.13.2 Central difference

The symmetric formula is

$$
\boxed{D_h^0 f(x)=\frac{f(x+h)-f(x-h)}{2h}.}
$$

If the third derivative is bounded by $M_3$ near $x$, Taylor expansion through second order at $x\pm h$ gives

$$
f(x\pm h)=f(x)\pm hf'(x)+\frac{h^2}{2}f''(x)
\pm\frac{h^3}{6}f^{(3)}(\xi_\pm).
$$

Subtract the equations and divide by $2h$. The constant and second-order terms cancel:

$$
|D_h^0 f(x)-f'(x)|\le \frac{M_3 h^2}{6}.
$$

The central difference has second-order truncation error under these smoothness assumptions, while requiring two function evaluations like the forward formula when the baseline value is not already available.

For $f(x)=x^3$ at $x=2$, the true derivative is 12. Exact algebra gives

$$
D_h^+f(2)=12+6h+h^2,\qquad D_h^0f(2)=12+h^2.
$$

| Step $h$ | Forward error (exact arithmetic) | Central error (exact arithmetic) |
|---:|---:|---:|
| $10^{-1}$ | $0.61$ | $0.01$ |
| $10^{-2}$ | $0.0601$ | $0.0001$ |
| $10^{-3}$ | $0.006001$ | $0.000001$ |

Halving a sufficiently small step roughly halves first-order error and quarters second-order error.

### 10.13.3 Numerical second derivative

A useful symmetric estimate is

$$
f''(x)\approx\frac{f(x+h)-2f(x)+f(x-h)}{h^2}.
$$

Under bounded fourth derivative, Taylor expansions through third order show an error at most $M_4h^2/12$. The odd terms cancel and the second-order terms add.

For $f(x)=x^4$ at $x=1$, the exact expression is $12+2h^2$, while $f''(1)=12$. In floating point, the subtraction and division by $h^2$ can be much more sensitive to evaluation noise than first differences.

### 10.13.4 Truncation versus roundoff error

Why not choose $h$ arbitrarily small?

In finite precision, computed function values may contain errors. Suppose both evaluations in a forward difference differ from their exact values by at most $E$. Their difference can have error as large as $2E$. Dividing by $h$ amplifies that contribution to at most $2E/h$.

A simplified total-error model is therefore

$$
\text{error}(h)\lesssim C_1h+\frac{C_2u}{h}
$$

for forward differences, where $u$ represents the floating-point precision scale and constants depend on the function and point. For central differences,

$$
\text{error}(h)\lesssim C_3h^2+\frac{C_4u}{h}.
$$

The first term shrinks with $h$; the second grows. Their competition often produces a U-shaped error curve.

~~~text
error
  ^  truncation dominates
  | \                 /
  |  \               / roundoff dominates
  |   \_____________/
  +------------------------> smaller h
              useful region
~~~

Differentiating these simplified bounds as functions of $h$ gives characteristic scales $h\propto\sqrt u$ (forward) and $h\propto u^{1/3}$ (central), after constants and variable units are accounted for. These are starting heuristics, not universal step-size prescriptions. A noisy simulator, different magnitude of $x$, discontinuity or poorly evaluated function may require a very different step.

### 10.13.5 Finite differences of noisy observations

Suppose an observed function value is $\widetilde f(x)=f(x)+\eta(x)$ with noise bounded in magnitude by $\sigma$. For a central difference,

$$
\left|\frac{\eta(x+h)-\eta(x-h)}{2h}\right|\le\frac{\sigma}{h}.
$$

Even exact arithmetic cannot remove this noise amplification. Estimating a derivative from measured data is not the same problem as differentiating a known analytical function.

Possible approaches include smoothing, local polynomial fitting, averaging repeated evaluations and derivative-free optimization. Their appropriateness depends on data and noise assumptions. The later statistical and computational optimization volumes will address these issues.

For an adaptive runtime, directly estimating the derivative of a measured latency signal with respect to a control parameter can be misleading when the workload changes between evaluations; the observed difference may reflect both the parameter and the workload.

---

## 10.14 Automatic differentiation

There are three widely used ways to obtain derivatives of computational expressions:

| Approach | Main idea | Characteristic limitation |
|---|---|---|
| Symbolic differentiation | Derive a new algebraic expression for the derivative | Expressions may grow large |
| Numerical differentiation | Approximate derivatives with nearby evaluations | Truncation, roundoff and noise |
| Automatic differentiation (AD) | Propagate local derivative rules through executed operations | Needs differentiable primitives and may use extra compute/memory |

AD is not finite differencing, and it is not necessarily symbolic expression construction. It evaluates a program and its derivative together using the chain rule.

### 10.14.1 Dual numbers

A dual number is an expression $a+b\epsilon$, where $a,b$ are real and $\epsilon^2=0$. The symbol $\epsilon$ is a formal algebraic element, not a small nonzero floating-point number.

Addition is

$$
(a+b\epsilon)+(c+d\epsilon)=(a+c)+(b+d)\epsilon.
$$

Multiplication is

$$
(a+b\epsilon)(c+d\epsilon)=ac+(ad+bc)\epsilon.
$$

The coefficient of $\epsilon$ follows exactly the product rule. More generally, extending a differentiable primitive $f$ to dual inputs using

$$
f(a+b\epsilon)=f(a)+f'(a)b\epsilon
$$

encodes the chain rule.

To evaluate a scalar function and its derivative at $x$, initialize the input as $x+1\epsilon$. After propagating it through the expression, the result is $f(x)+f'(x)\epsilon$. A constant carries tangent coefficient zero.

The coefficients are often called the primal value and tangent. These calculations are exact at the level of the formal differentiation rules; in a real implementation the numeric values and tangents are themselves rounded according to the hardware arithmetic.

### 10.14.2 Worked forward-mode trace

Evaluate $F(x)=(x^2+1)^3$ at $x=2$. Represent each intermediate as a pair $(\text{value},\text{tangent})$.

| Operation | Value | Tangent |
|---|---:|---:|
| Seed input $x$ | 2 | 1 |
| Multiply $x\cdot x$ | 4 | $2(1)+2(1)=4$ |
| Add constant 1 | 5 | 4 |
| Cube | 125 | $3(5^2)(4)=300$ |

The result is $(125,300)$.

For $G(x)=\ln(1+x^2)+e^{-x}$, the same procedure would compute each primitive's value and tangent using the chain rule. No small difference step is required.

### 10.14.3 A programming interpretation

If a program implements a differentiable scalar expression using addition, multiplication, division and elementary functions, one can overload these operations for a dual-number type.

For example, given pairs $(a,b)$ and $(c,d)$, the quotient rule gives

$$
(a+b\epsilon)/(c+d\epsilon)
=\frac ac+\frac{bc-ad}{c^2}\epsilon,
$$

when $c\ne0$. The program substitutes the dual version of each operation without needing to construct a symbolic derivative of the entire expression.

Branching requires care. If the same differentiable branch remains valid in a neighborhood, AD propagates that branch's derivative. At a branch boundary where the mathematical function is nondifferentiable, the returned value may instead reflect a software convention. Integer operations, memory addresses and arbitrary discrete choices are not ordinary real differentiable primitives.

### 10.14.4 Forward and reverse accumulation

With a scalar input, forward-mode AD propagates one derivative alongside each value. For many inputs, seeding a tangent vector computes the directional derivative of the outputs along that vector.

Reverse-mode AD accumulates sensitivities backward through a computational graph. For a scalar output with many inputs, it can compute all partial derivatives with a backward sweep after evaluating the graph, rather than performing one forward sweep for each coordinate.

Consider $F(x,y)=(xy+\sin x)^2$. Write $a=xy$, $b=\sin x$, $c=a+b$, $F=c^2$. Starting from sensitivity $\partial F/\partial F=1$, reverse propagation gives $\partial F/\partial c=2c$, then sensitivities $2c$ for both $a$ and $b$. The input sensitivities are

$$
\frac{\partial F}{\partial x}=2c(y+\cos x),\qquad
\frac{\partial F}{\partial y}=2cx.
$$

Each input accumulates contributions along every path from that input to the output. This is the chain rule applied to a graph with branching and joining.

Reverse-mode AD often requires saving or recomputing intermediate values. Memory, checkpointing and execution scheduling become implementation concerns for large graphs. These ideas are central to neural-network training and differentiable scientific computing, but the general multivariable framework belongs in later chapters.

---

## 10.15 Bridge to multivariable differentiation

Most useful decisions involve several variables. This section establishes the notation needed for the transition, without attempting a full multivariable calculus treatment.

### 10.15.1 Partial derivatives

Let $f:\mathbb R^n\to\mathbb R$. The partial derivative with respect to coordinate $i$ is the ordinary derivative with all other coordinates fixed:

$$
\frac{\partial f}{\partial x_i}(a)=
\lim_{h\to0}\frac{f(a+he_i)-f(a)}h.
$$

For $f(x,y)=x^2+3xy+2y^2$,

$$
f_x=2x+3y,\qquad f_y=3x+4y.
$$

The gradient is the column vector

$$
\nabla f(x,y)=\begin{bmatrix}2x+3y\\3x+4y\end{bmatrix}.
$$

At $(1,2)$ it is $(8,11)^T$.

For a small perturbation $h=(h_x,h_y)^T$, the leading output change for a differentiable function is $\nabla f(a)^Th$. For this quadratic function, expanding directly verifies

$$
f(a+h)=f(a)+\nabla f(a)^Th+h_x^2+3h_xh_y+2h_y^2.
$$

The last three terms are $O(\|h\|_2^2)$, so the gradient defines the first-order model.

### 10.15.2 Total differentiability and the Jacobian

For $F:\mathbb R^n\to\mathbb R^m$, total differentiability at $a$ requires a linear map represented by a matrix $J_F(a)$ such that

$$
F(a+h)=F(a)+J_F(a)h+r(h),\qquad
\frac{\|r(h)\|}{\|h\|}\to0.
$$

The derivative is now a matrix, naturally combining Chapter 6's linear maps with Chapter 9's limits.

When $F$ is differentiable, its Jacobian matrix has entries

$$
(J_F)_{ij}=\frac{\partial F_i}{\partial x_j}.
$$

For example,

$$
F(x,y)=\begin{bmatrix}x^2+y\\xy\end{bmatrix},
\qquad
J_F(x,y)=\begin{bmatrix}2x&1\\y&x\end{bmatrix}.
$$

At $(2,3)$, the Jacobian is $\begin{bmatrix}4&1\\3&2\end{bmatrix}$. An input change $(0.01,-0.02)^T$ produces the first-order approximation

$$
J_F(2,3)\begin{bmatrix}0.01\\-0.02\end{bmatrix}
=\begin{bmatrix}0.02\\-0.01\end{bmatrix}.
$$

The exact changes are $(0.0201,-0.0102)^T$. The differences are second-order terms.

Existence of partial derivatives alone does not imply total differentiability. For instance, set $f(x,y)=xy/(x^2+y^2)$ away from the origin and $f(0,0)=0$. Its partial derivatives at zero are both zero, but along $x=y$ it approaches $1/2$. The function is not continuous at the origin, hence cannot be totally differentiable there.

Continuous partial derivatives on a neighborhood are a sufficient condition for total differentiability, which we will establish in the multivariable treatment.

### 10.15.3 The matrix chain rule

For differentiable maps $G:\mathbb R^n\to\mathbb R^p$ and $F:\mathbb R^p\to\mathbb R^m$,

$$
J_{F\circ G}(x)=J_F(G(x))J_G(x).
$$

The dimensions follow the composition rules of Chapter 6: an $m\times p$ matrix multiplies a $p\times n$ matrix. The proof uses the same local-linearization argument as the scalar chain rule, with linear operators replacing scalar derivatives.

For nonlinear equations $F(x)=0$, the first-order model gives a matrix Newton step

$$
J_F(x_k)h_k=-F(x_k),\qquad x_{k+1}=x_k+h_k.
$$

Instead of explicitly inverting the Jacobian, solve the linear system using suitable algorithms from Chapter 7.

The derivative of a scalar objective with several inputs, its gradient, and the second-derivative matrix (Hessian) will be the foundation of multivariable optimization.

---

## 10.16 Case study: tuning an inference execution parameter

This example is a synthetic continuous relaxation designed to illustrate differentiation in systems research. It does not describe measured Ola-RT performance or claim that real inference latency obeys the proposed model.

### 10.16.1 Model a tradeoff

Let $b>0$ be a normalized batch-control parameter. Suppose a simplified cost model combines a decreasing scheduling overhead term, an increasing latency penalty, and an increasing quadratic resource-pressure term:

$$
J(b)=\frac{8}{b}+b+\frac12 b^2.
$$

The coefficients are chosen to have compatible units of normalized cost. Assume initially the feasible continuous interval is $b\in[1,4]$.

Differentiate:

$$
J'(b)=-\frac8{b^2}+1+b,
\qquad J''(b)=\frac{16}{b^3}+1.
$$

Since $J''(b)>0$ for $b>0$, the function is strictly convex. Its unique unconstrained positive stationary point solves

$$
-\frac8{b^2}+1+b=0
\iff b^3+b^2-8=0.
$$

There is no need to obtain a cumbersome symbolic expression for the cubic root. The derivative is negative at $b=1$ (value $-6$) and positive at $b=4$ (value $4.5$). By continuity and strict convexity, exactly one minimizer lies in $[1,4]$.

### 10.16.2 Solve numerically

Apply Newton to the stationary-point equation:

$$
b_{k+1}=b_k-
\frac{-8/b_k^2+1+b_k}{16/b_k^3+1}.
$$

Starting from $b_0=2$, the first update is

$$
b_1=2-\frac{1}{3}=\frac53.
$$

Subsequent steps converge to a positive minimizer approximately $b^*=1.71619$. The laboratory below obtains a more precise value.

Its objective is approximately $7.85033$. Compare the integer settings permitted by a discrete implementation:

| $b$ | $J(b)$ |
|---:|---:|
| 1 | 9.5 |
| 2 | 8.0 |
| 3 | 10.166667 |
| 4 | 14.0 |

The best integer choice in this toy model is 2, not the fractional optimum. The derivative solved a continuous relaxation; discreteness must still be respected.

### 10.16.3 Sensitivity of the optimum

Suppose the overhead coefficient becomes a workload-dependent scalar $a>0$:

$$
J(b;a)=\frac a b+b+\frac12b^2.
$$

The stationary condition is $b^3+b^2-a=0$. If $b^*(a)$ is the positive solution, implicit differentiation gives

$$
(3(b^*)^2+2b^*)\frac{db^*}{da}=1,
$$

so

$$
\boxed{\frac{db^*}{da}=\frac1{3(b^*)^2+2b^*}.}
$$

Because the denominator is positive, increasing overhead raises the optimal batch-control setting in this model. Near $a=8$, the local sensitivity is about $0.0815$ parameter units per overhead-coefficient unit.

This derivative describes the interior relaxed optimum only. Once a feasibility boundary is active, or when the controller chooses integer settings, the actual decision may remain constant or jump. The derivative need not describe that policy's action-level sensitivity.

### 10.16.4 What a real systems experiment must establish

Before trusting a differentiable surrogate cost:

1. Specify exactly what the parameter controls (token budget, chunk size, batching threshold or another quantity).
2. Measure objective components under controlled comparable workload conditions.
3. Establish the domain of the model and constraints.
4. Estimate uncertainty and assess whether the derivatives remain meaningful under measurement noise.
5. Compare predicted improvement against held-out execution experiments.
6. Account for discrete decisions, switching overhead, memory limits and workload regime changes.

A smooth fitted curve is a modeling assumption. A derivative of that curve is mathematically well-defined but may not be a faithful derivative of real runtime behavior. Differentiation supplies a sensitivity tool, not evidence that the model is correct.

---

## 10.17 Computational laboratory — derivatives and local solvers

**Goal:** implement finite differences, forward-mode AD using dual numbers, and a bracketed Newton method. Verify the mathematical formulas against exact arithmetic and analytical derivatives. The script uses only Python's standard library.

The solvers below are pedagogical. They do not provide rigorous interval-arithmetic guarantees for floating-point function evaluations; their bracket guarantee depends on correct signs, continuity and meaningful comparisons.

### 10.17.1 Complete runnable program

~~~python
from dataclasses import dataclass
from fractions import Fraction as F
from math import sin, cos, exp, log, sqrt, isclose, isfinite
import random


def forward_difference(f, x, h):
    if h == 0:
        raise ValueError("nonzero step required")
    if x+h == x:
        raise ValueError("step indistinguishable in chosen arithmetic")
    return (f(x+h)-f(x))/h


def central_difference(f, x, h):
    if h == 0 or x+h == x or x-h == x:
        raise ValueError("invalid or indistinguishable step")
    return (f(x+h)-f(x-h))/(2*h)


def second_difference(f, x, h):
    if h == 0 or x+h == x or x-h == x:
        raise ValueError("invalid or indistinguishable step")
    return (f(x+h)-2*f(x)+f(x-h))/(h*h)


@dataclass(frozen=True)
class Dual:
    value: object
    tangent: object = 0

    @staticmethod
    def lift(x):
        return x if isinstance(x, Dual) else Dual(x, 0)

    def __add__(self, other):
        b = Dual.lift(other)
        return Dual(self.value+b.value, self.tangent+b.tangent)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.value, -self.tangent)

    def __sub__(self, other):
        return self + (-Dual.lift(other))

    def __rsub__(self, other):
        return Dual.lift(other) - self

    def __mul__(self, other):
        b = Dual.lift(other)
        return Dual(self.value*b.value,
                    self.tangent*b.value+self.value*b.tangent)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = Dual.lift(other)
        if b.value == 0:
            raise ZeroDivisionError("zero primal denominator")
        return Dual(self.value/b.value,
                    (self.tangent*b.value-self.value*b.tangent)
                    /(b.value*b.value))

    def __rtruediv__(self, other):
        return Dual.lift(other)/self

    def __pow__(self, n):
        # Integer exponents, with negative powers requiring nonzero base.
        if not isinstance(n, int):
            raise TypeError("this implementation accepts integer powers")
        if n == 0:
            return Dual(1, 0)
        return Dual(self.value**n,
                    n*self.value**(n-1)*self.tangent)


def dsin(x):
    x = Dual.lift(x)
    return Dual(sin(x.value), cos(x.value)*x.tangent)


def dcos(x):
    x = Dual.lift(x)
    return Dual(cos(x.value), -sin(x.value)*x.tangent)


def dexp(x):
    x = Dual.lift(x)
    v = exp(x.value)
    return Dual(v, v*x.tangent)


def dlog(x):
    x = Dual.lift(x)
    if x.value <= 0:
        raise ValueError("log requires positive primal")
    return Dual(log(x.value), x.tangent/x.value)


def value_and_derivative(f, x):
    out = Dual.lift(f(Dual(x, 1)))
    return out.value, out.tangent


def safeguarded_newton(f, df, lo, hi, tol=1e-12, max_steps=1000):
    """Return midpoint/root, bracket, reductions and termination reason.

    Assumes a continuous f and reliable endpoint signs.
    The acceptance rule shrinks each non-root bracket by at least 1/4.
    """
    lo, hi, tol = float(lo), float(hi), float(tol)
    if not all(map(isfinite, [lo, hi, tol])) or lo >= hi or tol <= 0:
        raise ValueError("invalid bracket or tolerance")
    fa, fb = f(lo), f(hi)
    if not all(map(isfinite, [fa, fb])):
        raise ValueError("nonfinite function value")
    if fa == 0:
        return lo, (lo, lo), 0, "computed zero"
    if fb == 0:
        return hi, (hi, hi), 0, "computed zero"
    if (fa < 0) == (fb < 0):
        raise ValueError("opposite endpoint signs required")

    for k in range(max_steps+1):
        width = hi-lo
        mid = lo+width/2
        if width <= 2*tol:
            return mid, (lo, hi), k, "bracket tolerance"
        if mid == lo or mid == hi:
            return mid, (lo, hi), k, "midpoint stagnation"
        if k == max_steps:
            return mid, (lo, hi), k, "budget exhausted"

        fm = f(mid)
        if not isfinite(fm):
            raise ValueError("nonfinite function value")
        if fm == 0:
            return mid, (mid, mid), k, "computed zero"
        slope = df(mid)
        candidate = mid
        if isfinite(slope) and slope != 0:
            proposal = mid-fm/slope
            if lo+width/4 <= proposal <= hi-width/4:
                candidate = proposal

        fc = fm if candidate == mid else f(candidate)
        if not isfinite(fc):
            raise ValueError("nonfinite function value")
        if fc == 0:
            return candidate, (candidate, candidate), k+1, "computed zero"
        if (fc < 0) == (fa < 0):
            lo, fa = candidate, fc
        else:
            hi, fb = candidate, fc

    raise AssertionError("unreachable")


def polynomial(coeffs, x):
    # Horner's rule; works on real or dual inputs.
    total = 0
    for c in reversed(coeffs):
        total = total*x+c
    return total


def tests():
    # Exact truncation formulas for x^3 at x=2.
    for h in (F(1,10), F(1,100), F(1,1000)):
        assert forward_difference(lambda x: x**3, F(2), h) == 12+6*h+h*h
        assert central_difference(lambda x: x**3, F(2), h) == 12+h*h
        assert second_difference(lambda x: x**4, F(1), h) == 12+2*h*h

    # Taylor examples: exact polynomial and certified upper error.
    x = F(1,5)
    t3 = 1+x+x*x/2+x**3/6
    assert t3 == F(458,375)
    assert abs(exp(float(x))-float(t3)) <= 1.25*float(x)**4/24
    t2 = F(2)+F(1,10)/4-F(1,10)**2/64
    assert abs(sqrt(4.1)-float(t2)) <= (3/256)*(0.1**3)/6

    # AD: derivatives of compositions, quotient and variable exponent.
    assert value_and_derivative(lambda x: (x*x+1)**3, 2) == (125, 300)
    v,d = value_and_derivative(lambda x: (x*x+1)/(x-1), F(3))
    assert v == 5 and d == F(1,2)
    v,d = value_and_derivative(lambda x: F(2)/x, F(4))
    assert v == F(1,2) and d == F(-1,8)
    assert value_and_derivative(lambda x: 7, 5) == (7, 0)
    assert value_and_derivative(lambda x: x**0, 0) == (1, 0)
    for x in (0.5, 1.0, 2.0):
        v,d = value_and_derivative(lambda z: dlog(1+z*z)+dexp(-z), x)
        assert isclose(v, log(1+x*x)+exp(-x), rel_tol=1e-12)
        assert isclose(d, 2*x/(1+x*x)-exp(-x), abs_tol=1e-12)
        v,d = value_and_derivative(lambda z: dexp(z*dlog(z)), x)
        assert isclose(d, x**x*(log(x)+1), rel_tol=1e-12, abs_tol=1e-12)
        v,d = value_and_derivative(lambda z: dsin(z)*dcos(z), x)
        assert isclose(d, cos(x)**2-sin(x)**2, abs_tol=1e-12)

    # Derivative tests using independently evaluated polynomial formulas.
    rng = random.Random(10)
    for _ in range(100):
        coeffs = [F(rng.randint(-5,5)) for _ in range(6)]
        x = F(rng.randint(-10,10), rng.randint(1,10))
        v,d = value_and_derivative(lambda z: polynomial(coeffs,z), x)
        assert v == sum(c*x**i for i,c in enumerate(coeffs))
        assert d == sum(i*c*x**(i-1) for i,c in enumerate(coeffs) if i)

    # Bracketed Newton and policy-tuning model.
    r, bracket, k, reason = safeguarded_newton(
        lambda x: x*x-2, lambda x: 2*x, 1, 2)
    assert reason in {"bracket tolerance", "computed zero"}
    assert abs(r-sqrt(2)) <= 2e-12
    b, bracket, k, reason = safeguarded_newton(
        lambda x: -8/x**2+1+x, lambda x: 16/x**3+1, 1, 4)
    assert reason in {"bracket tolerance", "computed zero"}
    assert abs(b**3+b*b-8) < 1e-10
    J = lambda x: 8/x+x+0.5*x*x
    assert J(b) < min(J(i) for i in range(1,5))
    print("relaxed optimum:", b, "cost:", J(b))

    # 100 known roots, monotonically increasing cubic functions.
    for _ in range(100):
        root = rng.uniform(-5,5)
        r, bracket, k, reason = safeguarded_newton(
            lambda x: (x-root)**3+(x-root),
            lambda x: 3*(x-root)**2+1, root-1.3, root+2.1)
        assert reason in {"bracket tolerance", "computed zero"}
        assert abs(r-root) < 2e-12

    # Illustrate truncation and rounding in binary64.
    true_derivative = cos(1.0)
    print("h, forward error, central error")
    for h in (1e-1,1e-3,1e-5,1e-7,1e-9,1e-12,1e-15):
        ef = abs(forward_difference(sin,1.0,h)-true_derivative)
        ec = abs(central_difference(sin,1.0,h)-true_derivative)
        print(f"{h:.0e}, {ef:.3e}, {ec:.3e}")
    try:
        central_difference(sin, 1.0, 1e-20)
    except ValueError:
        pass
    else:
        raise AssertionError("indistinguishable step not caught")
    print("All differentiation laboratory tests passed.")


if __name__ == "__main__":
    tests()
~~~

### 10.17.2 How to read the implementation

The dual type holds two numbers. Multiplication propagates the tangent by the product rule, implemented as the sum of each operand's tangent times the other operand's primal value. The trigonometric, logarithmic and exponential functions explicitly implement their local derivative rules.

The polynomial evaluator uses Horner's rule, repeatedly multiplying the accumulated value by the input and adding a coefficient. It accepts dual numbers without any symbolic rewrite of the polynomial. This illustrates how a generic numerical abstraction can obtain derivatives of ordinary arithmetic programs.

The fraction-based tests use exact rational arithmetic for polynomial operations. Transcendental functions use binary64 evaluations and numerical tolerances. This distinction is important: exact arithmetic proves the tested identities for those specific rational inputs, while analytical derivations establish their general validity.

The safeguarded Newton solver performs a derivative-based proposal only when it remains well within the bracket, falling back to midpoint otherwise. A result labeled “computed zero” means the evaluated floating-point function returned zero; that is not automatically a certificate of an exact mathematical root. A result labeled “budget exhausted” or “midpoint stagnation” must not be silently reported as meeting the target tolerance.

### 10.17.3 Further computational projects

1. Implement modified finite differences at the domain boundary and compare their truncation orders using polynomial test functions.
2. Plot forward and central difference errors for step sizes spanning many orders of magnitude. Compare measured minima with the heuristic precision scales and explain why they differ.
3. Extend Dual to support square root, tangent and noninteger powers with correct domains. Test against independent derivatives.
4. Implement a small computation graph and reverse-mode derivative accumulation for multiple inputs. Verify its gradient by comparing with forward-mode seeds.
5. Add automatic derivative evaluation to a Newton solver so the same expression provides its function and derivative.
6. Compare pure Newton, bisection, secant and safeguarded Newton on problems with simple roots, repeated roots and poor initial guesses. Report failures rather than omitting examples.
7. Port the dual type and finite-difference routines to Rust or C++. Separate generic numerical operations from scalar types. Consider whether a hardware design could propagate primal and tangent operations in parallel and identify the additional arithmetic, storage and data-dependency costs.
8. Fit a smooth synthetic objective to throughput or latency measurements, then compare predicted marginal changes against held-out finite perturbations. Document measurement noise and workload assumptions.

---

## 10.18 Exercises and mastery checks

Work through the exercises independently. For every derivative, state the domain; for every theorem, identify the hypotheses; for every numerical method, distinguish the theoretical error guarantee from observed numerical behavior. Complete solutions are intentionally withheld.

### A. Derivative definitions and algebraic rules

**10.1.** Let $f(x)=3x^2-2x+1$. Derive $f'(a)$ directly from the difference quotient and evaluate it at $a=2$.

**10.2.** Use an epsilon–delta argument to prove that the derivative of $x^2$ at $x=5$ is 10.

**10.3.** Starting from the definition, derive the derivative of $f(x)=1/x$ at any $a\ne0$.

**10.4.** Determine the left and right derivatives of $f(x)=|x-3|$ at $x=3$. Explain why continuity there is not enough to imply differentiability.

**10.5.** Prove that a differentiable function must be continuous at the point of differentiation. Construct a continuous function for which the derivative fails to exist.

**10.6.** Derive the power rule for positive integer exponents using the binomial theorem. Explain why the constant function $x^0$ should be handled separately.

**10.7.** Differentiate $f(x)=(2x^3-4x+1)(x^2+3)$ using the product rule, then independently by expanding the polynomial.

**10.8.** Differentiate $g(x)=(3x^2+2)/(x+4)$ and state its domain of differentiability.

**10.9.** Find the first three derivatives of $f(x)=x^5-4x^3+2x$. Identify every derivative order that gives the zero function.

**10.10.** Derive the tangent-line approximation to $f(x)=1/x$ at $x=2$ and use it to estimate $1/2.04$. Compare it with the exact value and explain the sign of the error.

### B. Composition and elementary functions

**10.11.** Differentiate $f(x)=(5x^3-2x+7)^4$ using the chain rule. Identify the inner and outer functions.

**10.12.** Differentiate $f(x)=\sqrt{1+x^2}$ and $g(x)=1/\sqrt{2-x}$ on their respective differentiability domains.

**10.13.** Derive the logarithmic derivative of $f(x)=e^{-3x}(1+x^2)^4$ and use it to obtain $f'(x)$.

**10.14.** Find the derivative of $x^{\sin x}$ for $x>0$ using logarithmic differentiation.

**10.15.** Derive the derivative of cosine using its angle-addition formula and the two standard small-angle limits.

**10.16.** If $s(t)=4\cos(2t+\pi/3)$ describes displacement, find velocity and acceleration. Evaluate both at $t=0$ and explain their physical units.

**10.17.** For the curve $x^2+xy+y^2=7$, implicitly differentiate with respect to $x$ at points admitting a differentiable branch $y(x)$. Calculate the slope at $(1,2)$.

**10.18.** Derive the inverse derivative formula, state its nonzero-slope hypothesis, and apply it to the inverse of $f(x)=2x+e^x$ at $f(0)$.

**10.19.** For the parametric curve $x(t)=t^3$, $y(t)=2t^2$, calculate the slope $dy/dx$ and the speed at $t=2$. Explain why they are different.

### C. Smoothness and mean value theorems

**10.20.** Prove that $f(x)=x^2\sin(1/x)$ for $x\ne0$, with $f(0)=0$, is differentiable at zero. Explain why its derivative is discontinuous there.

**10.21.** Show that the hinge function $\max(0,x-1)$ is Lipschitz but not differentiable at $x=1$.

**10.22.** State and prove Fermat's stationary-point theorem. Give examples showing that a zero derivative need not indicate a minimum.

**10.23.** Use Rolle's theorem on $f(x)=x^2-4x+3$ over $[1,3]$. Find the guaranteed point and verify the hypotheses.

**10.24.** Apply the mean value theorem to $f(x)=x^3$ on $[1,3]$ and find the value of the derivative at the guaranteed point. Locate that point.

**10.25.** Prove that a function with zero derivative at every point of an interval is constant. Why is a zero derivative at one point insufficient?

**10.26.** Find a Lipschitz constant for $f(x)=\ln(1+x)$ on $[0,4]$ and justify it using the mean value theorem.

**10.27.** Suppose $f$ is differentiable on an interval with $f'(x)\ge0.4$ throughout. If $f$ has a root $r$ in that interval and $|f(\widehat r)|=0.002$ for $\widehat r$ in the interval, bound $|\widehat r-r|$. State why a bound on $|f'|$ from above would not suffice.

**10.28.** Evaluate $\lim_{x\to0}(1-\cos x)/x^2$ using a valid application of l'Hôpital's rule. Independently obtain the same limit from a Taylor approximation.

### D. Scalar optimization and Taylor theory

**10.29.** Find and classify the stationary points of $f(x)=x^4-4x^2$ on $\mathbb R$. Identify the global minima and explain why no global maximum exists.

**10.30.** Find the global minimum and maximum of $f(x)=x^3-3x+2$ on $[-2,2]$, explicitly checking all endpoints and interior candidates.

**10.31.** Explain why the objective $|x-2|$ has a minimum where the derivative does not exist. What does this imply about searching only for zeros of derivatives?

**10.32.** For $J(q)=10/q+2q$ with $q>0$, derive the unique unconstrained minimum, then find the constrained minimum on $[1,2]$. Compare possible integer settings.

**10.33.** Prove that $f(x)=x^4$ is strictly convex on $\mathbb R$, despite $f''(0)=0$. Explain why positive second derivative at every point is sufficient but not necessary for strict convexity.

**10.34.** Construct the degree-three Taylor polynomial for $\ln x$ centered at $a=1$. Use it to approximate $\ln(1.1)$ and give a remainder bound.

**10.35.** Derive the degree-four Maclaurin polynomial of $\cos x$. Bound the error at $x=0.3$ by Taylor's theorem using a fifth-derivative bound.

**10.36.** Use the first- and second-order Taylor models to estimate $\sqrt{9.2}$ around $a=9$. Compare the actual errors and obtain a theoretical quadratic-model remainder bound.

**10.37.** Show by Taylor's theorem that if $f'(a)=0$ and $f''(a)>0$ with continuous second derivatives, then sufficiently small nonzero perturbations increase $f$. Contrast this with the case $f''(a)=0$.

### E. Newton's method and numerical differentiation

**10.38.** Derive Newton's update using the tangent line. Compute four iterations for $x^3-5=0$ starting at $x_0=2$.

**10.39.** For $f(x)=x^2-3$, derive an exact expression for the Newton error relative to the positive root and use it to explain quadratic convergence from sufficiently close positive starting points.

**10.40.** Analyze Newton iteration on $f(x)=(x-2)^4$ from a starting point different from 2. Derive the linear error reduction factor and explain the failure of the simple-root theorem.

**10.41.** For $f(x)=x^3-2x+2$, verify the two-cycle starting at zero. Explain how a solver that checks only whether function values are finite can fail to detect this behavior.

**10.42.** Derive the forward and central difference formulas from Taylor's theorem, including their leading truncation orders under stated derivative-bound assumptions.

**10.43.** For $f(x)=x^4$ at $x=1$, calculate exact forward and central difference estimates using $h=1/10$ and $h=1/100$. Compare actual errors with their expected asymptotic orders.

**10.44.** Derive the symmetric second-difference formula and its second-order truncation bound assuming a bounded fourth derivative. Verify on a quadratic polynomial.

**10.45.** Consider the error model $E(h)=Ah^2+B/h$ with $A,B>0$, $h>0$. Determine the optimal step $h$ analytically. Explain the interpretation when $B$ models floating-point or evaluation error.

### F. Automatic differentiation and modeling

**10.46.** Derive the dual-number division rule from the requirement that multiplying a quotient by its denominator recovers the numerator. Calculate the dual representation of $(x^2+1)/(x+2)$ at $x=1$ with tangent seed 1.

**10.47.** Trace by hand the primal and tangent of every intermediate operation for $f(x)=e^{x^2}\ln(1+x)$ at $x=1$. Compare with symbolic differentiation and implement a corresponding dual-number test.

**10.48.** Compute the gradient of $f(x,y)=x^2y+3y^2$ and the Jacobian of $F(x,y)=(x+y^2,xy)^T$. Evaluate both at $(2,1)^T$. Verify a first-order approximation using a small input perturbation.

**10.49.** Extend the laboratory with a reverse-mode computation graph that supports addition, multiplication and sine. Compare its gradient for a two-input scalar function against forward-mode derivative seeds. State the memory and arithmetic tradeoffs.

**10.50.** For a synthetic decision objective $J(b;a)=a/b+2b+0.25b^2$ with $b>0$, $a>0$, derive the stationarity equation, prove uniqueness of the positive stationary point, compute its implicit sensitivity to $a$, and solve numerically for $a=10$. Then impose integer constraints $b\in\{1,2,3,4,5\}$ and compare the chosen action. Explain why the derivative of the continuous relaxation need not predict discrete policy changes.

### Mastery interview

**Challenge 1 — Explain.** What is the difference between the difference quotient, the derivative and the tangent approximation? Derive the derivative of $x^2$ at an arbitrary point from the definition, and explain the discarded term when using its tangent line.

Proceed one challenge at a time after you can explain the first:

- **Recall:** derive the chain rule rather than simply reciting it.
- **Predict:** determine whether a stationary point is a maximum, minimum or neither using derivative signs and curvature.
- **Debug:** investigate why reducing a finite-difference step can increase numerical error.
- **Implement:** construct dual-number differentiation and a safeguarded Newton solver.
- **Design:** create a continuous optimization model for a systems parameter and validate its derivatives and feasible discrete decisions.
- **Teach:** explain why Newton's quadratic convergence is local and depends on a simple root.

---

## 10.19 Summary and connection to the next chapter

The derivative gives us a quantitative language of local change.

| Concept | Essential statement |
|---|---|
| Derivative | $f'(a)=\lim_{h\to0}(f(a+h)-f(a))/h$ |
| Local linearization | $f(a+h)=f(a)+f'(a)h+o(\lvert h\rvert)$ |
| Product rule | $(fg)'=f'g+fg'$ |
| Quotient rule | $(f/g)'=(f'g-fg')/g^2$ |
| Chain rule | $(f\circ g)'(x)=f'(g(x))g'(x)$ |
| Mean value theorem | $f(b)-f(a)=f'(c)(b-a)$ for some interior $c$ |
| Interior differentiable extremum | $f'(c)=0$ is necessary |
| Positive curvature at a stationary point | $f''(c)>0$ implies a strict local minimum under the stated hypotheses |
| Taylor model | $T_n(a+h)=\sum_{j=0}^n f^{(j)}(a)h^j/j!$ |
| Newton update | $x_{k+1}=x_k-f(x_k)/f'(x_k)$ |
| Central difference | $(f(x+h)-f(x-h))/(2h)$ |
| Forward-mode AD | Propagate primal values and tangents by local differentiation rules |
| Vector derivative | $F(a+h)=F(a)+J_F(a)h+o(\|h\|)$ |

The central lesson is that differentiation is a form of linear modeling. It tells us how a function responds to a local perturbation, lets us approximate nonlinear equations with linear ones, and helps determine where objectives improve or become stationary. Its power depends on the assumptions: differentiability, domain, smoothness, scale, curvature and numerical reliability.

The next calculus topics are integration (recovering accumulated quantities from rates), and multivariable differentiation (gradients, Jacobians and Hessians). Together these extend our tools from scalar local changes to accumulated costs, dynamical equations, and optimization over high-dimensional decisions.

> **Keynote:** Before you optimize the system, make sure you are differentiating the right function. A perfect gradient of the wrong objective is an excellent way to run in the wrong direction.

### References and further reading

This chapter's exposition, examples, exercise collection, synthetic systems model and laboratory are original. The following project references were consulted for the numerical and optimization perspectives:

- Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 2, §§2.1.2 and 2.2.1 (printed pp. 19–23): Taylor-based convergence reasoning and Newton's method for nonlinear equations.
- Nocedal, Jorge, and Stephen J. Wright. *Numerical Optimization*. Springer, 1999. Chapter 7, “Calculating Derivatives,” §7.1 (printed pp. 166–167) and opening of §7.2 (printed p. 176): finite-difference approximations, truncation and roundoff error, and the algorithmic principle of automatic differentiation.

