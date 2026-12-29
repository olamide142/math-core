# Chapter 11 — Integration

> Differentiation tells us how a system is changing at this instant. Integration tells us what all those changes amount to.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives
    
By the end of this chapter, you should be able to:

- Construct an integral from partitions and explain why a sum of instantaneous rates can recover a total quantity.
- Distinguish a definite integral, an indefinite integral, geometric area and a numerical approximation.
- Prove the integrability of continuous functions on closed bounded intervals and recognize where integrability can fail.
- Derive and apply both parts of the fundamental theorem of calculus.
- Evaluate integrals by substitution, integration by parts, partial fractions and elementary identities.
- Determine the convergence of improper integrals, including integrals with multiple singular endpoints.
- Use integration to model continuous-time cost, energy, throughput, trajectories, probability and average performance.
- Justify selected limit and derivative operations involving integrals.
- Derive numerical quadrature rules, estimate their errors and distinguish numerical error from measurement and modeling error.
- Implement, test and compare integration algorithms using Python.

**Prerequisites:** Chapters 2–3 (proofs and functions), Chapter 9 (limits, completeness, continuity and uniform continuity), Chapter 10 (derivatives, chain rule, Taylor's theorem and the mean value theorem).

**Scope:** We develop single-variable Riemann integration and elementary improper integration. Multiple integrals, Lebesgue integration, stochastic integrals, and the full theory of differential equations belong to later study. All numerical examples use synthetic data rather than measurements of a real runtime.

---

## 11.1 Why integration exists

Imagine an inference accelerator drawing electrical power. At every time $t$, its instantaneous power is $P(t)$ watts. A watt is a joule per second. Suppose you want to calculate the total energy consumed over ten seconds.

If the accelerator draws a constant 200 watts, the calculation needs no calculus:

$$
E=200\times10=2000\ \mathrm{J}.
$$

But if the accelerator is idle initially, becomes busy, then returns to idle, multiplying one reading by ten is unlikely to be accurate.

We can divide the interval into small time windows. In each window, we pretend that power is approximately constant, multiply a representative power by the window duration, and add the contributions.

For example:

| Time window (s) | Representative power (W) | Approximate energy (J) |
|---|---:|---:|
| 0–2 | 100 | 200 |
| 2–4 | 180 | 360 |
| 4–6 | 240 | 480 |
| 6–8 | 180 | 360 |
| 8–10 | 100 | 200 |
| Total | | 1600 |

As the windows become smaller, a continuous power curve can be represented more faithfully. The limiting operation is integration:

$$
E=\int_0^{10}P(t)\,dt.
$$

Here:

- The integral sign $\int$ represents accumulation.
- The lower and upper bounds, 0 and 10, identify the time interval.
- $P(t)$ is the **integrand**, the function being accumulated.
- $dt$ identifies the variable with respect to which accumulation occurs.

The notation does not mean that a computer literally multiplies by an infinitesimal floating-point number. The integral is a limit of ordinary finite sums. Differential notation is a concise way to express that limiting construction.

### 11.1.1 Quantity versus rate

A recurring mathematical pattern is

$$
\text{total change}=\int_{\text{start}}^{\text{end}}\text{instantaneous rate}.
$$

| Rate | Independent variable | Integrated quantity |
|---|---|---|
| Power (J/s) | Time (s) | Energy (J) |
| Throughput (tokens/s) | Time (s) | Tokens |
| Velocity (m/s) | Time (s) | Displacement (m) |
| Cost rate (currency/hour) | Time (hours) | Cost (currency) |
| Force (N), along a line | Position (m) | Work (J) |
| Probability density (inverse units) | Outcome | Probability |

In contrast, adding readings without multiplying by window widths usually produces the wrong units. Summing watts does not give joules. Summing throughput readings does not give tokens.

This dimensional check is one of the simplest ways to debug mathematical models.

### 11.1.2 Accumulation need not be positive

Consider a battery whose net charging rate is $p(t)$, positive during charging and negative during discharge. Then its idealized stored-energy change is

$$
E(b)-E(a)=\int_a^b p(t)\,dt.
$$

If the battery gained 400 J and subsequently lost 300 J, the net change is 100 J, whereas the total magnitude of energy transferred is 700 J.

The distinction is fundamental:

$$
\text{net change}=\int_a^b p(t)\,dt,
\qquad
\text{total magnitude}=\int_a^b |p(t)|\,dt.
$$

The same principle distinguishes displacement from distance traveled and net inventory flow from total inventory movement.

### 11.1.3 Continuous models and discrete systems

Individual requests and tokens occur at discrete events, but a fluid approximation may represent them with a continuous arrival or processing rate. If $\lambda(t)$ is an arrival intensity, the integral of $\lambda$ is an expected number of arrivals under a suitable stochastic model, not necessarily the observed count.

For exact accounting of discrete events, use the event log or a counting process. For analyzing smooth approximations, anticipated demand or average resource use, integration is often the right mathematical language.

---

## 11.2 From sums to integrals

Let $f:[a,b]\to\mathbb R$ be bounded, with $a<b$. A **partition** of $[a,b]$ is a finite increasing sequence

$$
P=\{x_0,x_1,\ldots,x_n\},
\qquad a=x_0<x_1<\cdots<x_n=b.
$$

The $i$th subinterval has width $\Delta x_i=x_i-x_{i-1}$. Choose a sample point $\xi_i\in[x_{i-1},x_i]$, called a tag. The associated **Riemann sum** is

$$
S(f,P,\xi)=\sum_{i=1}^n f(\xi_i)\Delta x_i.
$$

Each term is the area of a signed rectangle whose width is $\Delta x_i$ and height is $f(\xi_i)$.

The **mesh** of a partition measures its largest width:

$$
\|P\|=\max_{1\le i\le n}\Delta x_i.
$$

The function is Riemann integrable if there is a real number $I$ such that for every $\varepsilon>0$ there is a $\delta>0$ for which

$$
\|P\|<\delta
\quad\Longrightarrow\quad
|S(f,P,\xi)-I|<\varepsilon
$$

for every partition and every choice of tags. We then write

$$
I=\int_a^b f(x)\,dx.
$$

The word **every** matters. Finding one sequence of sums that converges is not sufficient to establish Riemann integrability. The limit must be independent of our sampling choices.

Also, having many subintervals does not guarantee a small mesh: we could divide the left half into a million pieces while leaving the right half untouched.

### 11.2.1 Worked example: integrating a line from first principles

Find

$$
\int_0^2 x\,dx
$$

using a uniform partition. Set $h=2/n$ and use right endpoints $x_i=2i/n$.

$$
R_n=\sum_{i=1}^n \frac{2i}{n}\frac{2}{n}
=\frac{4}{n^2}\frac{n(n+1)}2
=2+\frac2n.
$$

The left sum is similarly $L_n=2-2/n$. Both converge to 2.

In fact, because the function is increasing, every sum using this partition lies between the left and right sums. More generally, for any partition the difference between these endpoint sums is

$$
\sum_i (\Delta x_i)^2
\le \|P\|\sum_i\Delta x_i=2\|P\|.
$$

The area of the triangle under the line lies between them as well, so every sufficiently fine tagged sum approaches 2. Thus

$$
\int_0^2 x\,dx=2.
$$

The geometric result and the limiting construction agree.

### 11.2.2 Worked example: a quadratic

Compute $\int_0^1 x^2\,dx$. Using $x_i=i/n$ and $h=1/n$,

$$
R_n=\frac1{n^3}\sum_{i=1}^n i^2
=\frac{n(n+1)(2n+1)}{6n^3}
=\frac13+\frac1{2n}+\frac1{6n^2}.
$$

The left sum is

$$
L_n=R_n-\frac1n
=\frac13-\frac1{2n}+\frac1{6n^2}.
$$

The continuity theorem proved in the next section ensures that the integral exists, so the limit of the right sums identifies its value:

$$
\int_0^1 x^2\,dx=\frac13.
$$

| Number of intervals | Left sum | Right sum |
|---:|---:|---:|
| 2 | 0.125000 | 0.625000 |
| 4 | 0.218750 | 0.468750 |
| 10 | 0.285000 | 0.385000 |
| 100 | 0.328350 | 0.338350 |

Notice that the two approximations bracket the exact integral (because the quadratic is increasing on this interval). The gap shrinks as we refine the grid.

---

## 11.3 When does a definite integral exist?

Riemann sums provide a definition but checking every possible partition and tag directly can be cumbersome. An equivalent formulation uses upper and lower sums.

For each subinterval, define

$$
m_i=\inf_{x\in[x_{i-1},x_i]}f(x),
\qquad
M_i=\sup_{x\in[x_{i-1},x_i]}f(x).
$$

These are finite because $f$ is bounded. They need not be attained. Define the **Darboux sums**

$$
L(f,P)=\sum_{i=1}^n m_i\Delta x_i,
\qquad
U(f,P)=\sum_{i=1}^n M_i\Delta x_i.
$$

Every tagged sum for the same partition satisfies

$$
L(f,P)\le S(f,P,\xi)\le U(f,P).
$$

A refinement $P'$ adds partition points. Splitting an interval cannot decrease the lower sum or increase the upper sum:

$$
L(f,P)\le L(f,P')\le U(f,P')\le U(f,P).
$$

Given any two partitions, their union is a common refinement. Consequently every lower sum is at most every upper sum, even when they come from different partitions.

The lower integral is $\sup_P L(f,P)$, and the upper integral is $\inf_P U(f,P)$. Completeness of the real numbers guarantees these exist.

### 11.3.1 Darboux criterion

A bounded function is Riemann integrable precisely when its lower and upper integrals coincide; equivalently, for every $\varepsilon>0$ some partition satisfies

$$
U(f,P)-L(f,P)<\varepsilon.
$$

To understand equivalence, if there is an arbitrarily small upper-lower gap, the two integrals enclosed by that gap must be equal. Conversely, when their common value is $I$, choose partitions whose lower and upper sums are respectively within $\varepsilon/2$ of $I$. Refine both simultaneously. The combined gap is then less than $\varepsilon$.

Why does this imply convergence of arbitrary fine tagged sums? Fix a good partition $P$ with $k$ subintervals and refine an arbitrary fine partition $Q$ by adding the points of $P$. Only intervals of $Q$ containing newly inserted points in their interiors change. Their total length is at most $(k-1)\|Q\|$. If $|f|\le M$, the original and refined tagged sums differ by at most $2M(k-1)\|Q\|$. The refined sum is enclosed by the bounds of $P$. Thus the original sum approaches the same value as $\|Q\|\to0$.

Conversely, when all fine tagged sums approximate $I$, on any sufficiently fine partition choose tags arbitrarily close to the infimum and supremum of each interval. The resulting sums can approach its lower and upper sums as closely as we choose. Their gap must therefore be arbitrarily small. This establishes the equivalence.

### 11.3.2 Continuous functions are integrable

**Theorem.** If $f$ is continuous on $[a,b]$, it is Riemann integrable.

**Proof.** By compactness and the extreme value theorem, $f$ is bounded. By the uniform continuity theorem, for any $\varepsilon>0$ there is $\delta>0$ such that

$$
|x-y|<\delta\ \Longrightarrow\
|f(x)-f(y)|<\frac{\varepsilon}{b-a}
$$

for every $x,y\in[a,b]$. Choose a partition whose mesh is less than $\delta$. The maximum variation of $f$ within each subinterval is then less than $\varepsilon/(b-a)$, since the extrema are attained on that closed subinterval.

Hence

$$
U(f,P)-L(f,P)
=\sum_i(M_i-m_i)\Delta x_i
<\frac{\varepsilon}{b-a}\sum_i\Delta x_i
=\varepsilon.
$$

The Darboux criterion completes the proof. $\square$

This theorem links Chapter 9 to integration: the uniformity of continuity on compact intervals is exactly what lets us control the approximation simultaneously everywhere.

### 11.3.3 Monotone and piecewise continuous functions

Continuity is sufficient but not necessary.

If $f$ is bounded and increasing, a uniform partition with width $h=(b-a)/n$ gives

$$
U(f,P)-L(f,P)
=h\sum_{i=1}^n(f(x_i)-f(x_{i-1}))
=h(f(b)-f(a))\to0.
$$

The decreasing case follows by negating $f$. Therefore bounded monotone functions are Riemann integrable.

A bounded function that is continuous except at finitely many points is also Riemann integrable. To see this, cover those exceptional points with intervals of arbitrarily small total length. If $|f|\le M$, the contribution of these intervals to the upper-lower gap is bounded by $2M$ times their total length. On the remaining closed intervals, uniform continuity controls the gap as before.

For example, a step function modeling a power-state transition is integrable:

$$
P(t)=
\begin{cases}
100,&0\le t<2,\\
250,&2\le t\le5.
\end{cases}
$$

Its total energy over five seconds is $100(2)+250(3)=950$ J. The value assigned at the transition instant does not change the integral.

More generally, changing the value of a bounded integrable function at finitely many points leaves its integral unchanged. This follows by applying the same small-interval argument to the difference between the original and modified functions.

### 11.3.4 A bounded function that is not integrable

Define the Dirichlet function on $[0,1]$:

$$
d(x)=\begin{cases}
1,&x\in\mathbb Q,\\
0,&x\notin\mathbb Q.
\end{cases}
$$

Every nonempty interval of positive length contains both rational and irrational numbers. Therefore each subinterval has infimum 0 and supremum 1. For every partition,

$$
L(d,P)=0,\qquad U(d,P)=1.
$$

The gap never shrinks. It is not Riemann integrable.

On a uniform rational grid, tags can all be rational and the sum equals 1. But we could instead choose irrational tags and obtain 0. This is why a single sequence of successful-looking numerical evaluations cannot prove integrability.

The broader Lebesgue integral, developed in advanced analysis, can handle this particular function and assigns integral zero. It uses a different construction of accumulation; we do not need that construction for this chapter.

---

## 11.4 Properties of the definite integral

Assume $f$ and $g$ are Riemann integrable on $[a,b]$ and $c,d$ are real constants.

### 11.4.1 Linearity and interval addition

$$
\int_a^b(cf(x)+dg(x))\,dx
=c\int_a^bf(x)\,dx+d\int_a^bg(x)\,dx.
$$

The proof follows by taking limits of the corresponding linearity identity for tagged sums.

For $a\le z\le b$,

$$
\int_a^bf(x)\,dx=\int_a^zf(x)\,dx+\int_z^bf(x)\,dx.
$$

This follows by combining partitions of the two subintervals and letting the mesh approach zero. Restrictions of a Riemann integrable function to closed subintervals are integrable (insert the new endpoints in a Darboux partition; their subinterval gaps are bounded by the whole gap).

By convention, $\int_a^a f=0$ and $\int_b^a f=-\int_a^b f$. This orientation makes interval addition consistent even if the bounds are not increasing.

### 11.4.2 Order, bounds and magnitude

When $f\le g$ pointwise,

$$
\int_a^bf(x)\,dx\le\int_a^bg(x)\,dx.
$$

Indeed, the inequality holds for corresponding tagged sums. If $m\le f(x)\le M$,

$$
m(b-a)\le\int_a^bf(x)\,dx\le M(b-a).
$$

The absolute-value function preserves integrability: the inequality $||f(x)|-|f(y)||\le|f(x)-f(y)|$ bounds the oscillation of $|f|$ by that of $f$. Since $-|f|\le f\le |f|$,

$$
\left|\int_a^bf(x)\,dx\right|\le\int_a^b|f(x)|\,dx.
$$

An important corollary is

$$
\left|\int_a^b(f(x)-g(x))\,dx\right|
\le(b-a)\|f-g\|_\infty,
$$

where $\|f-g\|_\infty=\sup_{[a,b]}|f-g|$. A uniformly accurate function approximation implies an accurate integral approximation.

### 11.4.3 Symmetry

A function is even if $f(-x)=f(x)$ and odd if $f(-x)=-f(x)$ on a symmetric domain. Reflection of tagged sums gives

$$
\int_{-a}^a f(x)\,dx=
\begin{cases}
2\int_0^a f(x)\,dx,& f\text{ even},\\
0,&f\text{ odd}.
\end{cases}
$$

This can reduce computation, but it is not a license to cancel separately divergent improper integrals.

### 11.4.4 Average value

The average value of $f$ over an interval with positive length is

$$
\bar f=\frac1{b-a}\int_a^bf(x)\,dx.
$$

The units of $\bar f$ are the same as those of $f$. If $f$ is continuous, it attains its minimum and maximum, and the integral bounds imply $\min f\le\bar f\le\max f$. The intermediate value theorem then gives at least one point $c\in[a,b]$ with $f(c)=\bar f$. This is the integral mean value theorem.

If a processor draws $P(t)=100+20t$ watts for $0\le t\le5$ seconds, the integral is 750 J, and its average power is $750/5=150$ W. In this linear example the average equals the midpoint value, but this is not generally true for nonlinear functions.

---

## 11.5 The fundamental theorem of calculus

The definition of integration contains partitions, tags and limits. Must every integral be evaluated that way? No. The fundamental theorem of calculus connects integration with differentiation and provides an efficient analytical method.

### 11.5.1 Part I: the derivative of accumulated area

Let $f$ be continuous on $[a,b]$. Define its accumulation function

$$
A(x)=\int_a^x f(t)\,dt.
$$

The definition uses $t$ as a dummy variable: the upper endpoint $x$ is the argument of $A$.

For interior $x$, by interval addition,

$$
\frac{A(x+h)-A(x)}h=\frac1h\int_x^{x+h}f(t)\,dt.
$$

Subtract $f(x)$:

$$
\frac{A(x+h)-A(x)}h-f(x)
=\frac1h\int_x^{x+h}[f(t)-f(x)]\,dt.
$$

The absolute value of the right-hand side is bounded by

$$
\sup_{t\text{ between }x\text{ and }x+h}|f(t)-f(x)|,
$$

which tends to zero by continuity at $x$. Thus

$$
\boxed{A'(x)=f(x).}
$$

At the endpoints the corresponding one-sided derivatives exist. More generally the same reasoning works at any continuity point of a Riemann integrable function.

Even when $f$ is discontinuous, $A$ remains continuous: if $|f|\le M$, then $|A(x)-A(y)|\le M|x-y|$. This is stronger than ordinary continuity; it is a Lipschitz bound.

### 11.5.2 Part II: evaluating a definite integral

Suppose $F$ is an antiderivative of continuous $f$: $F'(x)=f(x)$ for all interior points, with $F$ continuous on $[a,b]$. Let $A(x)=\int_a^x f(t)\,dt$.

Part I gives $A'(x)=f(x)$. Hence $(F-A)'=0$. By the mean value theorem, $F-A$ is constant on the interval. Since $A(a)=0$,

$$
F(x)-A(x)=F(a).
$$

Evaluating at $b$ gives

$$
\boxed{\int_a^b f(x)\,dx=F(b)-F(a).}
$$

We write $[F(x)]_a^b=F(b)-F(a)$.

The theorem does not say that every continuous function possesses an elementary antiderivative. It says that every continuous function has an antiderivative, which can itself be defined as an integral. Elementary formulas are a separate matter.

### 11.5.3 Worked examples

**Polynomial.** The derivative of $x^3/3$ is $x^2$, so

$$
\int_0^1 x^2\,dx=\left[\frac{x^3}3\right]_0^1=\frac13.
$$

This reproduces our earlier Riemann-sum calculation with much less algebra.

**Accumulation from a moving bound.** Let

$$
F(x)=\int_2^{x^2}\frac{dt}{1+t^2}.
$$

Define $G(u)=\int_2^u(1+t^2)^{-1}\,dt$. By Part I, $G'(u)=1/(1+u^2)$. Since $F(x)=G(x^2)$, the chain rule gives

$$
F'(x)=\frac{2x}{1+x^4}.
$$

There was no need to evaluate the integral explicitly.

**Both endpoints moving.** If $f$ is continuous and $u,v$ are differentiable with values in its domain,

$$
\frac{d}{dx}\int_{u(x)}^{v(x)}f(t)\,dt
=f(v(x))v'(x)-f(u(x))u'(x).
$$

The minus sign comes from subtracting the contribution of the lower endpoint.

### 11.5.4 Initial conditions and accumulated state

Given a rate equation

$$
x'(t)=r(t),\qquad x(0)=x_0,
$$

with continuous $r$, the fundamental theorem constructs the unique solution

$$
x(t)=x_0+\int_0^t r(s)\,ds.
$$

For example, if a fluid backlog grows at net rate $r(t)=5-2t$ requests per second and starts at 8 requests, its modeled trajectory is $x(t)=8+5t-t^2$. This formula only describes the physical queue while the backlog is nonnegative and the stipulated rate remains applicable. Real queues need additional boundary rules to prevent negative populations.

This is the simplest bridge from calculus to differential equations. When $r$ itself depends on $x(t)$, the resulting integral equation can become substantially harder.

## 11.6 Antiderivatives and elementary integration

An **antiderivative** of $f$ on an interval is a differentiable function $F$ satisfying $F'=f$. If $F$ is an antiderivative, so is $F+C$ for every constant $C$. Conversely, any two antiderivatives differ by a constant on a connected interval, by the mean value theorem.

The **indefinite integral** denotes this family:

$$
\int f(x)\,dx=F(x)+C.
$$

This expression is not a number. A definite integral, on the other hand, is a scalar and has no arbitrary constant. The constants cancel when evaluating the difference of endpoint values.

On a disconnected domain, different components can have different constants. For example, an antiderivative of $1/x$ can be $\ln|x|+C_1$ on the negative real axis and $\ln|x|+C_2$ on the positive real axis.

### 11.6.1 A working library of elementary primitives

Each formula can be verified by differentiating its right-hand side. Constants of integration are suppressed in the table.

| Integrand | Antiderivative | Conditions |
|---|---|---|
| $1$ | $x$ | All real $x$ |
| $x^n$ | $x^{n+1}/(n+1)$ | $n\ne-1$, on intervals where the power rule applies |
| $1/x$ | $\ln|x|$ | $x\ne0$, separately on each component |
| $e^x$ | $e^x$ | All real $x$ |
| $e^{kx}$ | $e^{kx}/k$ | $k\ne0$ |
| $a^x$ | $a^x/\ln a$ | $a>0,\ a\ne1$ |
| $\cos x$ | $\sin x$ | All real $x$ |
| $\sin x$ | $-\cos x$ | All real $x$ |
| $\sec^2x$ | $\tan x$ | Where $\cos x\ne0$ |
| $1/(1+x^2)$ | $\arctan x$ | All real $x$ |
| $1/\sqrt{1-x^2}$ | $\arcsin x$ | $-1<x<1$ |

For a general real exponent, it is safest to use the power formula on $x>0$, where all such powers can be defined by $x^n=e^{n\ln x}$. Negative bases require care with the domain.

**Example.** Integrate $4x^3-6x+7$:

$$
\int (4x^3-6x+7)\,dx=x^4-3x^2+7x+C.
$$

For bounds 0 and 2, we obtain $16-12+14=18$.

### 11.6.2 Why integration is not just reversed differentiation

Differentiation has systematic rules that compute the derivative of any finite expression built from differentiable elementary functions. Integration lacks a comparably simple rule that always returns an elementary result.

For example, $\int e^{-x^2}\,dx$ has no elementary antiderivative (proving this requires mathematics beyond this chapter). Nevertheless,

$$
G(x)=\int_0^x e^{-t^2}\,dt
$$

is a perfectly legitimate differentiable function. Its values can be evaluated numerically. The related error function $\operatorname{erf}(x)=2G(x)/\sqrt\pi$ occurs throughout probability and diffusion models.

A solver failing to find a symbolic formula does not imply the integral does not exist.

---

## 11.7 Substitution: reversing the chain rule

The derivative of a composition is

$$
\frac{d}{dx}F(g(x))=F'(g(x))g'(x).
$$

If $F'=f$, then

$$
\int f(g(x))g'(x)\,dx=F(g(x))+C.
$$

Writing $u=g(x)$, we summarize the transformation as $du=g'(x)\,dx$. This is **substitution**, or change of variable. The differential notation expresses a chain-rule identity; it is not merely algebraic cancellation without hypotheses.

### 11.7.1 Recognizing the inner derivative

Consider

$$
\int 6x(3x^2+2)^4\,dx.
$$

The outer operation is the fourth power. The inner function is $3x^2+2$; its derivative is $6x$, which appears as a factor. Set $u=3x^2+2$:

$$
\int u^4\,du=\frac{u^5}{5}+C
=\frac{(3x^2+2)^5}{5}+C.
$$

Differentiating the final expression recovers the integrand. Always perform this cheap check when learning a technique.

For $\int x e^{x^2}\,dx$, the inner derivative is $2x$. We compensate for the missing factor of two:

$$
\int xe^{x^2}\,dx=\frac12\int 2xe^{x^2}\,dx
=\frac12e^{x^2}+C.
$$

A related pattern is

$$
\int\frac{g'(x)}{g(x)}\,dx=\ln|g(x)|+C
$$

on any interval where $g$ is differentiable and nonzero.

### 11.7.2 Definite substitution

Suppose $g$ is continuously differentiable on $[a,b]$ and $f$ is continuous on an interval containing the image of $g$. The chain rule and the fundamental theorem give

$$
\int_a^b f(g(x))g'(x)\,dx
=\int_{g(a)}^{g(b)} f(u)\,du.
$$

For example,

$$
\int_0^2 \frac{x}{1+x^2}\,dx
=\frac12\int_1^5\frac{du}u
=\frac12\ln5.
$$

There are two consistent workflows:

1. Perform the substitution, transform both bounds, and finish entirely in $u$.
2. Find an antiderivative in $u$, convert it back to $x$, and evaluate using the original bounds.

Never mix the transformed integrand with the original bounds.

If $g$ decreases, the transformed endpoints reverse naturally. For example,

$$
\int_0^1 -2e^{-2x}\,dx
=\int_0^{-2}e^u\,du=e^{-2}-1.
$$

Injectivity is not required for the definite formula above. A nonmonotone $g$ may retrace portions of its image, with signed contributions canceling. But a substitution requiring an actual inverse, such as solving $x$ from $u=x^2$, must respect branches; $x=\sqrt u$ is wrong on negative $x$.

### 11.7.3 Scaling and nondimensionalization

Consider an exponentially decaying power contribution $P(t)=P_0 e^{-t/\tau}$ where $P_0$ is measured in watts and $\tau>0$ in seconds. Its energy over a duration $T$ is

$$
\int_0^T P_0 e^{-t/\tau}\,dt
=P_0\tau\int_0^{T/\tau}e^{-u}\,du
=P_0\tau(1-e^{-T/\tau}).
$$

The transformed time $u=t/\tau$ is dimensionless. The result has dimensions watts times seconds, as required.

For very small $T/\tau$, evaluating $1-e^{-T/\tau}$ directly in floating point loses precision through cancellation. A stable alternative uses $-\operatorname{expm1}(-T/\tau)$, where the special function evaluates $e^z-1$ without that unnecessary loss. The mathematical expression and the computational expression need not look identical.

---

## 11.8 Integration by parts: reversing the product rule

Start with

$$
(uv)'=u'v+uv'.
$$

Integrate over $[a,b]$ and apply the fundamental theorem (assuming $u,v$ continuously differentiable):

$$
\int_a^b u(x)v'(x)\,dx
=[u(x)v(x)]_a^b-\int_a^b u'(x)v(x)\,dx.
$$

Indefinitely, the formula is often written

$$
\boxed{\int u\,dv=uv-\int v\,du.}
$$

The strategy is to differentiate one factor to make it simpler and integrate the other factor in a way we already understand. The method is useful only when the remaining integral becomes easier or leads to a solvable identity.

### 11.8.1 Worked example: polynomial times exponential

Evaluate $\int xe^x\,dx$.

Choose $u=x$, $dv=e^x\,dx$. Then $du=dx$ and $v=e^x$. Therefore

$$
\int xe^x\,dx=xe^x-\int e^x\,dx=(x-1)e^x+C.
$$

On the interval $[0,2]$, the integral equals $e^2+1$.

Choosing $u=e^x$ and $dv=x\,dx$ instead generates $\int x^2e^x\,dx$, which is harder. Factor choice matters.

### 11.8.2 Worked example: logarithm

We can integrate $\ln x$ by treating it as a product with 1:

$$
u=\ln x,\quad dv=dx,\quad du=\frac{dx}{x},\quad v=x.
$$

For $x>0$,

$$
\int\ln x\,dx=x\ln x-\int1\,dx=x\ln x-x+C.
$$

### 11.8.3 Repeated integration by parts

Let $I=\int x^2e^x\,dx$. Apply the previous method:

$$
I=x^2e^x-2\int xe^x\,dx
=(x^2-2x+2)e^x+C.
$$

A polynomial of degree $n$ becomes constant after $n$ differentiations, so this strategy terminates for a polynomial times an exponential.

### 11.8.4 When the original integral returns

To evaluate $\int e^x\cos x\,dx$, work first with definite integrals to avoid ambiguity about constants. Set

$$
I(x)=\int_0^x e^t\cos t\,dt,\qquad
J(x)=\int_0^x e^t\sin t\,dt.
$$

Integration by parts gives

$$
I(x)=e^x\cos x-1+J(x),
$$

and

$$
J(x)=e^x\sin x-I(x).
$$

Substitution yields $2I=e^x(\cos x+\sin x)-1$. The indefinite answer is therefore

$$
\int e^x\cos x\,dx=\frac{e^x}{2}(\cos x+\sin x)+C.
$$

Returning to the original problem is not always failure: sometimes it produces an equation for the unknown quantity.

### 11.8.5 A useful identity for accumulated quantities

If $F'=f$ and $w$ is a differentiable time-dependent weight,

$$
\int_0^T w(t)f(t)\,dt
=w(T)F(T)-w(0)F(0)-\int_0^T w'(t)F(t)\,dt.
$$

Rather than accumulate a weighted rate, one can express the accumulation in terms of the state $F$ and changes in the weight. This is useful in discounted objectives, mechanics and later variational reasoning.

---

## 11.9 Rational and trigonometric integrands

### 11.9.1 Partial fractions

A rational function is a ratio of polynomials $p(x)/q(x)$ on the set where $q(x)\ne0$. If the numerator degree is at least the denominator degree, perform polynomial division first. Then factor the denominator and express the remaining proper fraction as simpler terms.

Consider

$$
\frac{5x+1}{(x-1)(x+2)}
=\frac{A}{x-1}+\frac{B}{x+2}.
$$

Multiplying through by the denominator,

$$
5x+1=A(x+2)+B(x-1)
=(A+B)x+(2A-B).
$$

Matching coefficients gives $A+B=5$ and $2A-B=1$. Thus $A=2$ and $B=3$.

$$
\int\frac{5x+1}{(x-1)(x+2)}\,dx
=2\ln|x-1|+3\ln|x+2|+C.
$$

This formula applies separately on intervals avoiding the poles at $-2$ and 1.

For repeated factors, include every power up to the multiplicity. For instance,

$$
\frac{1}{x(x+1)^2}
=\frac1x-\frac1{x+1}-\frac1{(x+1)^2}.
$$

Integration gives

$$
\ln|x|-\ln|x+1|+\frac1{x+1}+C.
$$

An irreducible quadratic factor over the reals needs a linear numerator. Completing the square and separating the derivative of the denominator typically leads to logarithms and arctangents.

**Example.**

$$
\int\frac{2x+3}{x^2+2x+5}\,dx
=\int\frac{2x+2}{x^2+2x+5}\,dx
+\int\frac{dx}{(x+1)^2+4}.
$$

The first integral is a logarithm. In the second take $u=(x+1)/2$. Hence

$$
\ln(x^2+2x+5)+\frac12\arctan\left(\frac{x+1}{2}\right)+C.
$$

### 11.9.2 Trigonometric identities

Products and powers of sine and cosine often become simple after using identities.

$$
\sin^2x=\frac{1-\cos2x}{2},
\qquad
\cos^2x=\frac{1+\cos2x}{2}.
$$

Therefore

$$
\int\sin^2x\,dx=\frac x2-\frac{\sin2x}{4}+C.
$$

For an odd power of sine, separate one sine factor and use $\sin^2x=1-\cos^2x$:

$$
\int\sin^3x\,dx
=\int(1-\cos^2x)\sin x\,dx
=-\cos x+\frac{\cos^3x}{3}+C.
$$

Here substitution works because $d(\cos x)=-\sin x\,dx$.

### 11.9.3 Trigonometric substitution and square roots

For integrands containing $\sqrt{R^2-x^2}$, the substitution $x=R\sin\theta$ can be useful. Let $R>0$ and calculate

$$
\int_0^R\sqrt{R^2-x^2}\,dx.
$$

Choose $\theta\in[0,\pi/2]$ so $\cos\theta\ge0$. Then $dx=R\cos\theta\,d\theta$ and

$$
\sqrt{R^2-x^2}=R\sqrt{1-\sin^2\theta}=R\cos\theta.
$$

Consequently,

$$
\int_0^R\sqrt{R^2-x^2}\,dx
=R^2\int_0^{\pi/2}\cos^2\theta\,d\theta
=\frac{\pi R^2}{4}.
$$

This recovers the area of a quarter circle. The choice of angular range matters: $\sqrt{\cos^2\theta}=|\cos\theta|$, not always $\cos\theta$.

Other useful patterns include $x=R\tan\theta$ for $\sqrt{R^2+x^2}$ on $-\pi/2<\theta<\pi/2$ and suitable secant substitutions for $\sqrt{x^2-R^2}$, with sign branches chosen according to the original domain.

### 11.9.4 Choosing a technique

| Structure of integrand | First approach |
|---|---|
| Sum of standard primitives | Linearity and direct evaluation |
| Inner function and its derivative | Substitution |
| Product involving a polynomial and an exponential | Integration by parts |
| Logarithm alone | Integration by parts |
| Proper polynomial ratio | Partial fractions |
| Powers of sine and cosine | Identities and substitution |
| Radical of a quadratic | Completing the square or trigonometric substitution |
| No convenient elementary primitive | Numerical quadrature or special functions |

These are heuristics, not a complete decision procedure. Many integrals admit more than one approach. The final test of a proposed indefinite answer is differentiation on its stated domain.

---

## 11.10 Improper integrals

The ordinary integral in Section 11.2 requires a bounded integrand on a bounded interval. Improper integrals relax one or both of these conditions by using limits.

### 11.10.1 Infinite intervals

If $f$ is integrable on every finite interval $[a,R]$, define

$$
\int_a^\infty f(x)\,dx
=\lim_{R\to\infty}\int_a^R f(x)\,dx,
$$

provided the limit is finite. When it exists, the integral **converges**; otherwise it diverges.

For $k>0$,

$$
\int_0^\infty e^{-kx}\,dx
=\lim_{R\to\infty}\left[\frac{-e^{-kx}}k\right]_0^R
=\frac1k.
$$

Although the interval is infinitely long, the tail contribution decreases fast enough that its total is finite. The remaining integral after $R$ is exactly $e^{-kR}/k$, which also gives a truncation error.

One must not plug $\infty$ into a primitive as if it were a real number. The evaluation notation at infinity is shorthand for a limit.

### 11.10.2 The tail p-test

Consider $\int_1^\infty x^{-p}\,dx$.

If $p\ne1$,

$$
\int_1^R x^{-p}\,dx=\frac{R^{1-p}-1}{1-p}.
$$

For $p>1$, $R^{1-p}\to0$ and the result is $1/(p-1)$. For $p<1$, the integral tends to positive infinity. When $p=1$, it equals $\ln R$, which also diverges.

Thus

$$
\int_1^\infty\frac{dx}{x^p}\text{ converges exactly when }p>1.
$$

A function approaching zero is not enough for its integral over an infinite interval to converge. The convergence rate matters.

### 11.10.3 Unbounded integrands near a finite endpoint

If $f$ is unbounded near $a$ but integrable on $[a+\varepsilon,b]$ for every sufficiently small $\varepsilon>0$, define

$$
\int_a^b f(x)\,dx
=\lim_{\varepsilon\downarrow0}\int_{a+\varepsilon}^b f(x)\,dx
$$

when this limit exists finitely.

For example,

$$
\int_0^1\frac{dx}{\sqrt x}
=\lim_{\varepsilon\downarrow0}2(1-\sqrt\varepsilon)=2.
$$

Despite unbounded height near zero, the area is finite.

The endpoint p-test is

$$
\int_0^1\frac{dx}{x^p}\text{ converges exactly when }p<1.
$$

For $p<1$, the value is $1/(1-p)$; for $p=1$, the limit of $-\ln\varepsilon$ diverges; for $p>1$, the power term diverges.

These two p-tests face opposite directions. At infinity we need fast decay. Near zero we need a sufficiently mild singularity.

### 11.10.4 Split all problematic endpoints

For any finite interior point $c$ where the integrand has a singularity,

$$
\int_a^bf(x)\,dx
=\int_a^cf(x)\,dx+\int_c^bf(x)\,dx
$$

is defined only if each improper integral separately converges.

Similarly, $\int_{-\infty}^\infty f(x)\,dx$ requires the two one-sided tail integrals to converge independently, split at any finite point where ordinary local integrability holds.

Consider $\int_{-1}^1 dx/x$. The left contribution tends to $-\infty$ and the right to $+\infty$. The integral diverges. Yet the symmetric truncated sum

$$
\lim_{\varepsilon\downarrow0}
\left(\int_{-1}^{-\varepsilon}\frac{dx}x+
\int_\varepsilon^1\frac{dx}x\right)=0.
$$

This is a **Cauchy principal value**; it is not the ordinary improper integral. Symmetric cancellation can hide divergence.

### 11.10.5 Comparison and absolute convergence

Suppose $0\le f(x)\le g(x)$ for all $x\ge A$. If the improper integral of $g$ converges, that of $f$ converges. This follows because the integrals of $f$ over $[A,R]$ are nondecreasing and bounded above by the integral of $g$.

If the integral of $f$ diverges, the integral of $g$ must diverge. Finite initial intervals do not affect tail convergence if the functions are integrable there.

For positive $g$ and nonnegative $f$, if $f(x)/g(x)\to L$ with $0<L<\infty$, then the integrals have the same convergence behavior. Eventually $f$ lies between positive constant multiples of $g$.

**Example.** For $x\ge1$,

$$
0\le\frac1{1+x^2}\le\frac1{x^2}.
$$

The comparison proves convergence. In fact, $\int_1^\infty(1+x^2)^{-1}dx=\pi/4$ by the arctangent primitive.

For signed integrands, **absolute convergence** means $\int |f|$ converges. It implies convergence of $\int f$. The reason is the Cauchy criterion:

$$
\forall\varepsilon>0\ \exists R\ 
\forall v>u\ge R:\ 
\left|\int_u^v f(x)\,dx\right|<\varepsilon.
$$

This criterion is simply the Cauchy convergence criterion applied to the function $F(v)=\int_a^v f(x)\,dx$. If the integral of $|f|$ converges, its tail bound forces the signed integral to satisfy the criterion as well.

### 11.10.6 Conditional convergence

The integral $\int_1^\infty \sin x/x\,dx$ converges, but not absolutely. Integration by parts gives

$$
\int_1^R\frac{\sin x}x\,dx
=\left[-\frac{\cos x}x\right]_1^R-\int_1^R\frac{\cos x}{x^2}\,dx.
$$

The boundary term has a finite limit and the remaining integral converges absolutely by comparison with $1/x^2$.

To see why the original integral is not absolutely convergent, consider intervals $[k\pi+\pi/6,k\pi+5\pi/6]$ for positive integers $k$. On each interval $|\sin x|\ge1/2$ and $x\le(k+1)\pi$. Its absolute contribution is at least

$$
\frac12\frac{2\pi/3}{(k+1)\pi}=\frac1{3(k+1)}.
$$

The harmonic series diverges, so the sum of these lower bounds diverges. Cancellation, not the absolute size of the integrand, produces convergence.

## 11.11 Integration, limits and parameters

Many models contain a sequence of approximations or a parameter to be optimized. Integrals then participate in other limiting operations. Interchanging those operations can be powerful, but must be justified.

### 11.11.1 Uniform convergence and integration

Let $(f_n)$ be a sequence of Riemann integrable functions on $[a,b]$, and suppose $f_n\to f$ uniformly:

$$
\sup_{x\in[a,b]}|f_n(x)-f(x)|\to0.
$$

Then $f$ is Riemann integrable, and

$$
\lim_{n\to\infty}\int_a^b f_n(x)\,dx
=\int_a^b f(x)\,dx.
$$

**Proof.** Uniform convergence gives $\|f-f_n\|_\infty\le\eta$ for sufficiently large $n$. Since $f_n$ is bounded, $f$ is bounded. On every subinterval, the oscillation of $f$ is at most that of $f_n$ plus $2\eta$. Choose a partition with $U(f_n,P)-L(f_n,P)<\varepsilon/2$ and choose $n$ such that $2\eta(b-a)<\varepsilon/2$. Then the upper-lower gap for $f$ is less than $\varepsilon$, establishing integrability. Finally,

$$
\left|\int_a^bf_n-\int_a^bf\right|
\le(b-a)\|f_n-f\|_\infty\to0.
$$

$\square$

A practical implication is that uniform function approximation errors become integral error bounds. If the predicted power curve everywhere differs from the true continuous power curve by at most 2 W over 10 seconds, the corresponding energy error is at most 20 J.

### 11.11.2 Pointwise convergence alone is insufficient

Define continuous functions $f_n$ on $[0,1]$ by a narrow triangular spike:

$$
f_n(x)=
\begin{cases}
n^2x,&0\le x\le1/n,\\
n(2-nx),&1/n<x\le 2/n,\\
0,&2/n<x\le1,
\end{cases}
\quad n\ge2.
$$

Each spike has base $2/n$, height $n$, and area 1. For every fixed $x>0$, eventually $2/n<x$ so $f_n(x)=0$; at $x=0$, $f_n(0)=0$ for all $n$. Thus $f_n\to0$ pointwise.

Yet

$$
\lim_n\int_0^1 f_n(x)\,dx=1
\ne0=\int_0^1\lim_n f_n(x)\,dx.
$$

The mass becomes concentrated in progressively narrower regions. This warning is practical: a numerical grid whose spacing is too coarse can miss narrow spikes altogether.

### 11.11.3 Termwise integration of series

If a series $\sum_{k=0}^\infty f_k(x)$ of integrable functions converges uniformly on $[a,b]$, apply the preceding theorem to its partial sums:

$$
\int_a^b\sum_{k=0}^\infty f_k(x)\,dx
=\sum_{k=0}^\infty\int_a^b f_k(x)\,dx.
$$

For $0<r<1$, the geometric expansion

$$
\frac1{1-x}=\sum_{k=0}^\infty x^k
$$

converges uniformly on $[-r,r]$, since its remainder is bounded by $r^{n+1}/(1-r)$. It follows by integration from 0 to $x$ that for $|x|<1$,

$$
-\ln(1-x)=\sum_{k=1}^\infty\frac{x^k}{k}.
$$

This illustrates how an analytical function can be constructed from easier integrals of polynomials. The uniform convergence argument on $[-r,r]$ does not establish what happens at the endpoints $x=\pm1$.

### 11.11.4 Differentiation under the integral sign

Suppose $f(x,\theta)$ and its partial derivative with respect to the scalar parameter $\theta$ are continuous jointly on $[a,b]\times[\theta_0-\eta,\theta_0+\eta]$, for some $\eta>0$. Set

$$
J(\theta)=\int_a^b f(x,\theta)\,dx.
$$

For interior $\theta$,

$$
\boxed{J'(\theta)=\int_a^b\frac{\partial f}{\partial\theta}(x,\theta)\,dx.}
$$

Here $\partial f/\partial\theta$ means differentiate as a function of $\theta$ while fixing $x$.

To justify the rule, subtract the proposed derivative from the difference quotient of $J$. Linearity puts the difference inside the integral. By the mean value theorem in $\theta$, the integrand of the difference is bounded by the maximum variation of $\partial f/\partial\theta$ over parameter displacements at most $|h|$. Joint continuity on the compact rectangle gives uniform continuity. The supremum tends to zero as $h\to0$, so the integral tends to zero.

**Example.** Let $J(\theta)=\int_0^1e^{-\theta x}\,dx$. Then

$$
J'(\theta)=-\int_0^1xe^{-\theta x}\,dx.
$$

At $\theta=0$, the latter integral equals $-1/2$. We obtain the sensitivity without needing to differentiate the quotient $(1-e^{-\theta})/\theta$ near its removable singularity.

For differentiable moving bounds $a(\theta),b(\theta)$, under the analogous continuity assumptions on a rectangle containing all relevant bounds, the Leibniz rule is

$$
\frac d{d\theta}\int_{a(\theta)}^{b(\theta)} f(x,\theta)\,dx
=f(b(\theta),\theta)b'(\theta)
-f(a(\theta),\theta)a'(\theta)
+\int_{a(\theta)}^{b(\theta)}\frac{\partial f}{\partial\theta}(x,\theta)\,dx.
$$

The first two terms capture changes in the integration region; the last captures changes in the integrand. For infinite domains or singular integrands, stronger hypotheses are needed; this compact-interval theorem does not automatically extend.

---

## 11.12 Geometry, dynamics and probability

### 11.12.1 Area between curves

If $f(x)\ge g(x)$ on $[a,b]$, then the cross-section between their graphs has thickness $f(x)-g(x)$. Summing thin rectangles gives

$$
A=\int_a^b[f(x)-g(x)]\,dx.
$$

When the curves cross, split where they intersect or integrate the absolute difference. Find the enclosed area between $y=x$ and $y=x^2$ over $[0,1]$:

$$
A=\int_0^1(x-x^2)\,dx=\frac12-\frac13=\frac16.
$$

In contrast, integrating the signed difference on an interval with crossings could cancel genuine geometric areas.

### 11.12.2 Volumes by cross-sectional area

If a solid perpendicular to the $x$-axis has cross-sectional area $A(x)$, the volume is

$$
V=\int_a^b A(x)\,dx.
$$

For a cone of height $H$ and base radius $R$, measured from apex to base its slice radius is $Rx/H$. Thus

$$
V=\int_0^H \pi\left(\frac{Rx}{H}\right)^2dx
=\frac{\pi R^2H}{3}.
$$

The quantity being integrated is an area, and the differential is a length, producing cubic units.

### 11.12.3 Arc length

A differentiable planar graph $y=f(x)$ with continuous derivative has arc length

$$
L=\int_a^b\sqrt{1+[f'(x)]^2}\,dx.
$$

To understand the expression, approximate the curve by straight line segments. The segment between nearby graph points has length

$$
\sqrt{(\Delta x)^2+(\Delta y)^2}
=\Delta x\sqrt{1+[\Delta y/\Delta x]^2}.
$$

The mean value theorem replaces the difference quotient by $f'(\xi)$ for some point in that segment. The limiting sum is a Riemann integral because the resulting integrand is continuous. Taking finer partitions recovers the curve length (defined as the supremum of all such polygonal lengths; refinement increases polygonal length by the triangle inequality).

For a straight line $f(x)=mx+c$, the integral is $(b-a)\sqrt{1+m^2}$, agreeing with the Pythagorean theorem.

### 11.12.4 Motion and work

A particle with velocity $v(t)=3-2t$ meters per second on $[0,3]$ changes direction at $t=1.5$.

$$
\text{displacement}=\int_0^3(3-2t)\,dt=0.
$$

But the total distance is

$$
\int_0^{1.5}(3-2t)\,dt+
\int_{1.5}^3(2t-3)\,dt
=2.25+2.25=4.5\ \mathrm m.
$$

For a spring obeying Hooke's law, the external force required for slow extension is $F(x)=kx$, with stiffness $k>0$ measured in newtons per meter. Work to extend it from 0 to $d$ is

$$
W=\int_0^d kx\,dx=\frac12kd^2.
$$

A force that varies with displacement cannot generally be replaced by its final value multiplied by the displacement.

### 11.12.5 Probability density preview

A continuous probability density $p(x)$ is nonnegative and integrates to one over its support. In the examples here it is piecewise continuous and all integrals have their usual Riemann or improper meaning. The general measure-theoretic definitions come later.

For a random variable $X$ with such a density,

$$
\Pr(a<X<b)=\int_a^bp(x)\,dx,
\qquad
\mathbb E[X]=\int_{-\infty}^\infty xp(x)\,dx
$$

when the expectation exists finitely (absolute integrability of $xp(x)$ suffices and is required for a finite expectation of a real random variable).

Consider a waiting-time density $p(t)=\lambda e^{-\lambda t}$ for $t\ge0$, zero otherwise, with $\lambda>0$. It is normalized because

$$
\int_0^\infty\lambda e^{-\lambda t}\,dt=1.
$$

The probability of waiting longer than $T\ge0$ is $e^{-\lambda T}$. Integration by parts, using $te^{-\lambda t}\to0$, gives

$$
\mathbb E[T]=\int_0^\infty t\lambda e^{-\lambda t}\,dt=\frac1\lambda.
$$

A density value need not be less than one; it is probability per unit of outcome, not probability at a point. For a continuous distribution with a density, singletons have probability zero.

A later volume will develop random variables, probability distributions and stochastic processes in detail.

---

## 11.13 Numerical quadrature: approximating integrals

An analytical antiderivative may be inaccessible, expensive, or irrelevant because only samples are available. Numerical quadrature estimates a definite integral using function evaluations:

$$
Q(f)=\sum_{i=1}^m w_i f(x_i).
$$

The $x_i$ are nodes, and $w_i$ are weights. The quadrature rule chooses them to approximate the integral well. One systematic method integrates an interpolating polynomial through the nodes, rather than the unknown function itself.

We measure the error as $I-Q$, where $I=\int_a^bf(x)\,dx$. In this section $a<b$ and $h=(b-a)/n$, with $n$ positive integer.

### 11.13.1 Rectangle rules

The left and right rules are

$$
L_n=h\sum_{i=0}^{n-1} f(a+ih),\qquad
R_n=h\sum_{i=1}^n f(a+ih).
$$

For increasing $f$, they provide lower and upper bounds. Their difference is $h(f(b)-f(a))$.

For continuously differentiable $f$ with $|f'|\le M_1$, the one-interval left rule error is bounded by

$$
\int_{x_i}^{x_{i+1}}M_1(x-x_i)\,dx=M_1h^2/2.
$$

Summing gives $|I-L_n|\le M_1(b-a)h/2$, and the right rule has the same bound. Both are first-order methods in $h$.

### 11.13.2 Composite midpoint rule

Evaluate at the center of each interval:

$$
M_n=h\sum_{i=0}^{n-1}f(a+(i+1/2)h).
$$

For each interval with center $m$, Taylor's theorem gives

$$
f(m+t)=f(m)+f'(m)t+r(t),
\qquad |r(t)|\le M_2 t^2/2
$$

when $|f''|\le M_2$. The linear term integrates to zero over $[-h/2,h/2]$, and

$$
\left|\int_{-h/2}^{h/2}r(t)\,dt\right|
\le \frac{M_2h^3}{24}.
$$

Summing $n$ intervals,

$$
\boxed{|I-M_n|\le \frac{(b-a)h^2}{24}M_2.}
$$

Midpoint integration is exact for affine functions and second-order accurate under the smoothness assumption.

### 11.13.3 Composite trapezoidal rule

Connect consecutive endpoint samples by straight lines. On $[x_i,x_{i+1}]$, the integral of that linear interpolant is $h(f(x_i)+f(x_{i+1}))/2$. Summing,

$$
T_n=h\left[\frac{f(a)+f(b)}{2}
+\sum_{i=1}^{n-1}f(a+ih)\right].
$$

Equivalently, $T_n=(L_n+R_n)/2$. For twice continuously differentiable $f$, the interpolation remainder at $x$ is

$$
f(x)-p_1(x)=\frac{f''(\xi_x)}{2}(x-x_i)(x-x_{i+1})
$$

for some point $\xi_x$ in the interval. It follows by applying Rolle's theorem twice to $f-p_1$ minus a multiple of the quadratic vanishing at the nodes and at $x$. Its absolute integral is bounded by $M_2h^3/12$. Thus

$$
\boxed{|I-T_n|\le\frac{(b-a)h^2}{12}M_2.}
$$

For convex functions, the chords lie above the function, so trapezoidal quadrature overestimates the integral. For concave functions the direction reverses.

For irregularly spaced samples $(x_i,y_i)$ with increasing timestamps, the corresponding formula is

$$
T=\sum_i \frac{x_{i+1}-x_i}{2}(y_i+y_{i+1}).
$$

Do not assume uniform spacing without checking timestamps.

### 11.13.4 Simpson's rule

Approximate the integrand by a quadratic over two consecutive equal subintervals. On a symmetric interval $[-h,h]$, seek a rule of the form

$$
Q(f)=A f(-h)+B f(0)+A f(h).
$$

Exactness for the constant function gives $2A+B=2h$. Exactness for $x^2$ gives $2Ah^2=2h^3/3$. Therefore $A=h/3$ and $B=4h/3$. Odd polynomials integrate to zero over the symmetric interval, and the symmetric rule also returns zero for them. The rule is thus exact for every polynomial of degree at most three:

$$
Q(f)=\frac h3[f(-h)+4f(0)+f(h)].
$$

For an even $n$ on $[a,b]$,

$$
S_n=\frac h3\left[
f(a)+f(b)+4\sum_{\substack{1\le i<n\\i\ \mathrm{odd}}}f(a+ih)
+2\sum_{\substack{2\le i<n\\i\ \mathrm{even}}}f(a+ih)
\right].
$$

The fourth-order error bound for $f\in C^4[a,b]$ is

$$
\boxed{|I-S_n|\le\frac{(b-a)h^4}{180}M_4,}
$$

where $M_4=\max_{[a,b]}|f^{(4)}|$. Here is one derivation of the constant. For a single symmetric panel, use the Taylor formula with integral remainder around its left endpoint. Since Simpson integrates cubics exactly, the error functional $E(f)=\int f-Q(f)$ can be written

$$
E(f)=\int_{-h}^{h}K(t) f^{(4)}(t)\,dt,
\quad K(t)=E_x\left(\frac{(x-t)_+^3}{6}\right),
$$

where $u_+=\max(u,0)$ and $E_x$ applies the error rule in the $x$ variable. For $0\le t\le h$,

$$
K(t)=\frac{(h-t)^4}{24}-\frac{h(h-t)^3}{18}
=-\frac{(h-t)^3(h+3t)}{72}\le0.
$$

The kernel is even: reflection preserves $E$, and the difference of the reflected positive-part cubic and its reflected-sign counterpart is a cubic polynomial annihilated by $E$. Consequently $K$ is nonpositive throughout. Integrating it (equivalently applying $E$ to $x^4/24$) gives $-h^5/90$. Each panel therefore contributes error at most $M_4h^5/90$, and multiplying by $n/2$ yields the bound above.

The exactness degree three, despite using a quadratic interpolant, results from symmetry.

### 11.13.5 Worked comparison

Integrate $x^4$ from 0 to 1, whose exact integral is $1/5$.

For two intervals, $h=1/2$:

$$
T_2=\tfrac12[\tfrac12+(\tfrac12)^4]=0.28125,
$$

$$
M_2=\tfrac12[(\tfrac14)^4+(\tfrac34)^4]=0.16015625,
$$

$$
S_2=\tfrac16[0+4(\tfrac12)^4+1]=0.208333333\ldots.
$$

The corresponding absolute errors are $0.08125$, $0.03984375$, and approximately $0.00833333$. The fourth derivative of $x^4$ is 24, so Simpson's error bound is $24(1/2)^4/180=1/120$, equal to its actual error here. The theoretical order is not magic: it is derived from which approximation errors cancel and which derivative remains.

| Rule | Exact polynomial degree | Typical smooth-function order |
|---|---:|---:|
| Left/right rectangle | 0 | 1 |
| Midpoint | 1 | 2 |
| Trapezoid | 1 | 2 |
| Simpson | 3 | 4 |

Order describes asymptotic error behavior or an upper bound with appropriate smoothness and fixed interval, not an unconditional accuracy ranking.

## 11.14 Gaussian and adaptive quadrature

### 11.14.1 Choosing nodes instead of fixing them

Newton–Cotes methods, including trapezoidal and Simpson rules, use equally spaced nodes. Gaussian quadrature allows the locations to be chosen strategically. For a symmetric two-node rule on $[-1,1]$, take nodes $-c,c$ and equal weights $w$. Exactness for constants requires $2w=2$, hence $w=1$. Exactness for $x^2$ requires $2c^2=2/3$, giving $c=1/\sqrt3$. Symmetry handles odd powers through degree three.

Thus

$$
\int_{-1}^1f(x)\,dx\approx f(-1/\sqrt3)+f(1/\sqrt3).
$$

On a general interval $[a,b]$, write $x=m+rt$, where $m=(a+b)/2$ and $r=(b-a)/2$. Then

$$
G_2(f)=r\left[f(m-r/\sqrt3)+f(m+r/\sqrt3)\right].
$$

With two evaluations this rule integrates all cubic polynomials exactly. Simpson's single panel uses three evaluations for the same degree of exactness, but its endpoints are convenient for reusing adjacent samples.

Gaussian quadrature generalizes: with an appropriate weight function and nodes selected from orthogonal polynomials, an $n$-node Gaussian rule can achieve exactness through degree $2n-1$. The construction and proof require further numerical linear algebra and approximation theory.

If measurements already exist on a fixed grid, we cannot move the sensors' past sampling times to Gaussian nodes. Interpolating measurements first introduces another layer of approximation.

### 11.14.2 Adaptive quadrature

Uniform subdivision spends equal computational effort in smooth and rapidly changing regions. Adaptive methods instead estimate local error and refine selected intervals.

For Simpson's rule, denote by $S_1$ the single-panel estimate and $S_2$ the sum from two half-panels. Assuming the leading error behaves like $Ch^4$ at the composite scale,

$$
I-S_1\approx Ch^4,\qquad I-S_2\approx C(h/2)^4.
$$

Subtracting gives $S_2-S_1\approx15(I-S_2)$. Therefore

$$
\text{estimated error of }S_2\approx \frac{|S_2-S_1|}{15}.
$$

A Richardson-corrected approximation is

$$
I\approx S_2+\frac{S_2-S_1}{15}.
$$

The adaptive algorithm:

1. Compute the coarse and refined panel estimates.
2. Accept the corrected estimate if the estimated error is below the assigned tolerance.
3. Otherwise split into two subintervals, divide the tolerance between them, and recurse.
4. Enforce a maximum depth or evaluation budget; report failure if refinement cannot meet the criterion.

The factor 15 assumes the leading error dominates and behaves smoothly under refinement. This is an estimator, not a rigorous universal bound. A function may be zero at every sampled point yet contain a narrow bump elsewhere. The two estimates then agree for the wrong reason.

For known discontinuities, split the interval at the discontinuities. For known singularities, use an analytical transformation when possible. For oscillatory functions, choose a method that resolves their characteristic scale. No finite sampling algorithm can guarantee integration of completely unrestricted functions.

### 11.14.3 Truncation and discretization are different

Consider $\int_0^\infty e^{-x}\,dx=1$. A standard quadrature routine supports a finite interval, so pick $R>0$ and compute $Q_R$ on $[0,R]$.

The total error obeys

$$
|1-Q_R|
\le \left|\int_R^\infty e^{-x}\,dx\right|
+\left|\int_0^R e^{-x}\,dx-Q_R\right|
=e^{-R}+E_{\mathrm{quad}}.
$$

To allocate half of an absolute tolerance $\varepsilon$ to the tail, choose $R\ge\ln(2/\varepsilon)$. Then allocate the remainder to numerical quadrature, using a valid error bound if a certified result is required.

A different approach maps infinity to a finite endpoint. For example, $x=u/(1-u)$ gives $dx=du/(1-u)^2$ and transforms $[0,\infty)$ to $[0,1)$. The resulting integrand may have challenging endpoint behavior, so such a transformation is not automatically a numerical improvement.

### 11.14.4 Observed convergence and floating-point behavior

If errors behave like $C h^p$, halving $h$ should divide the leading error by $2^p$. When an accurate reference integral $I$ is available, estimate the order via

$$
\widehat p=\log_2\left(\frac{|I-Q_h|}{|I-Q_{h/2}|}\right).
$$

Without a reference, three nested grids can yield an approximate order based on successive differences:

$$
\widehat p\approx\log_2\left(\frac{|Q_h-Q_{h/2}|}{|Q_{h/2}-Q_{h/4}|}\right).
$$

The denominator must be nonzero, and leading-order error behavior must hold. Exactness, cancellations, non-smoothness and rounding noise can invalidate the estimate.

Refining forever does not guarantee improvement. Very small increments may cease to change floating-point coordinates; large sums accumulate rounding errors; subtractions may lose significant digits. Use stable summation, sensible stopping criteria and independent checks. A precise quadrature of an inaccurate model still gives an inaccurate answer to the physical problem.

---

## 11.15 Case study: integrating inference-runtime performance

Consider two hypothetical runtime policies running for four seconds. Policy A has constant throughput and power. Policy B responds to available workload and varies throughout the run. Assume the following continuous rate models, entirely synthetic:

$$
q_A(t)=120,\qquad P_A(t)=200,
$$

$$
q_B(t)=100+20t,\qquad P_B(t)=140+15t^2,
\qquad 0\le t\le4.
$$

Throughput $q$ is measured in tokens per second and $P$ in watts. The models deliberately differ in total completed work.

### 11.15.1 Total work and energy

For policy A,

$$
N_A=\int_0^4q_A(t)\,dt=480\ \text{tokens},
\qquad E_A=\int_0^4P_A(t)\,dt=800\ \mathrm J.
$$

For B,

$$
N_B=\int_0^4(100+20t)\,dt=[100t+10t^2]_0^4=560,
$$

$$
E_B=\int_0^4(140+15t^2)\,dt=[140t+5t^3]_0^4=880\ \mathrm J.
$$

| Metric | Policy A | Policy B |
|---|---:|---:|
| Total modeled tokens | 480 | 560 |
| Total energy (J) | 800 | 880 |
| Average throughput (tokens/s) | 120 | 140 |
| Average power (W) | 200 | 220 |
| Energy per token (J/token) | 1.6667 | 1.5714 |

B consumes more total energy, but completes more work and uses less energy per token. Which policy is better depends on the actual objective and constraints. If a fixed number of requests must be served, comparing runs of unequal completed work may be misleading; we may need to compare equal workloads or impose completion requirements.

For electricity accounting, one watt-hour is 3600 joules. Energy in kWh is joules divided by $3.6\times10^6$. Mixing these units can produce errors of several orders of magnitude.

### 11.15.2 Ratio of totals versus average of instantaneous ratios

The energy per completed token is

$$
\frac{\int_0^TP(t)\,dt}{\int_0^Tq(t)\,dt}.
$$

When throughput is positive, we can write this as a token-weighted average of instantaneous energy per token:

$$
\frac{\int_0^T [P(t)/q(t)]q(t)\,dt}{\int_0^Tq(t)\,dt}.
$$

This is not generally the same as the time average

$$
\frac1T\int_0^T\frac{P(t)}{q(t)}\,dt.
$$

The former weights a time interval by how many tokens are completed in it. The latter gives the same weight to each equal-duration interval regardless of output. Idle periods create a further problem: when $q(t)=0$, the instantaneous ratio may be undefined even though total energy per token over the run is perfectly meaningful.

### 11.15.3 Nonlinear models and averaged inputs

Suppose $P_B(t)$ is expressed using a normalized activity signal $u(t)=t/4$:

$$
P_B(t)=140+240u(t)^2.
$$

The average $u$ is $1/2$. If we evaluate power at that average, we predict $140+240(1/2)^2=200$ W. But the true average power of this model is 220 W.

Why? The average of $u^2$ is $1/3$, not $(1/2)^2=1/4$. More generally,

$$
\frac1T\int_0^T u(t)^2\,dt-\bar u^2
=\frac1T\int_0^T(u(t)-\bar u)^2\,dt\ge0.
$$

This identity follows by expanding the square and using the definition of $\bar u$. Variability raises the average of a quadratic cost relative to its cost at the mean input. This is an elementary instance of the broader convexity principles that will be developed in Volume II.

### 11.15.4 Sampling the model

Suppose we only retain power samples at integer seconds. Policy B has readings $140,155,200,275,380$ W.

Linear interpolation and composite trapezoidal integration produce

$$
T_4=\frac{140+380}{2}+155+200+275=890\ \mathrm J.
$$

Simpson with $h=1$ gives

$$
S_4=\frac{140+4(155)+2(200)+4(275)+380}{3}=880\ \mathrm J.
$$

In this particular synthetic example Simpson is exact because the power model is a quadratic. That does not make it universally superior for event-driven measurements. If the device reports interval-average power, multiplying each average by its interval width can already give the correct interval energy. If the samples are instantaneous and the signal has abrupt transitions, a different reconstruction may be required.

Always ask what a telemetry sample means before choosing a quadrature method.

### 11.15.5 From accumulation to a continuous-time objective

Let $\theta$ denote a policy parameter and $q(t,\theta),P(t,\theta)$ describe modeled throughput and power. A simple scalar objective is

$$
J(\theta)=\int_0^T[c_E P(t,\theta)-c_Nq(t,\theta)]\,dt,
$$

where $c_E$ converts energy to a chosen cost unit and $c_N$ assigns a reward in the same unit per token. Minimize $J$ over feasible $\theta$.

With constant $T$ and continuously differentiable dependence satisfying Section 11.11's hypotheses,

$$
J'(\theta)=\int_0^T\left[c_E\frac{\partial P}{\partial\theta}
-c_N\frac{\partial q}{\partial\theta}\right]dt.
$$

If the policy switches discontinuously or $\theta$ changes the feasible service schedule, the differentiability assumption can fail. A discrete switch may also incur a one-time cost $K$. In that case an objective can combine running integrals and discrete terms:

$$
J(\pi)=\int_0^T c(t,\pi)\,dt+\sum_{j=1}^{m}K_j.
$$

Here $\pi$ is a policy, $c$ is a running cost rate and $m$ is the number of switches. The sum represents costs incurred at distinct events. This form previews sequential decision-making and switched systems, not a claim that any specific runtime obeys these simplified rate models.

---

## 11.16 Computational laboratory — building a small integration engine

We will implement a standard-library Python reference kernel. The purpose is to understand numerical integration, error estimates, and tests before using a mature scientific library. Each code block below is a standalone experiment.

### 11.16.1 Fixed-grid quadrature

This first experiment uses ordinary floating-point samples and math.fsum for careful summation. The methods integrate oriented intervals, including reversed endpoints, and reject invalid subdivision counts.

~~~python
from math import fsum, sqrt, exp, log2

def grid(a, b, n):
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
        raise ValueError("n must be a positive integer")
    return (b - a) / n

def midpoint(f, a, b, n):
    h = grid(a, b, n)
    if a == b:
        return 0.0
    return h * fsum(f(a + (i + 0.5) * h) for i in range(n))

def trapezoid(f, a, b, n):
    h = grid(a, b, n)
    if a == b:
        return 0.0
    return h * fsum([0.5 * f(a), 0.5 * f(b)] +
                    [f(a + i * h) for i in range(1, n)])

def simpson(f, a, b, n):
    h = grid(a, b, n)
    if n % 2:
        raise ValueError("Simpson requires an even n")
    if a == b:
        return 0.0
    return h / 3 * fsum([f(a), f(b)] +
                       [(4 if i % 2 else 2) * f(a + i * h)
                        for i in range(1, n)])

def gauss2(f, a, b):
    if a == b:
        return 0.0
    m = a + (b - a) / 2
    r = (b - a) / 2
    d = r / sqrt(3)
    return r * fsum([f(m - d), f(m + d)])

f = exp
exact = exp(1) - 1
for rule in (midpoint, trapezoid, simpson):
    print(rule.__name__)
    previous = None
    for n in (4, 8, 16, 32, 64):
        error = abs(rule(f, 0, 1, n) - exact)
        order = None if previous is None or error == 0 else log2(previous / error)
        print(n, f"{error:.9e}", None if order is None else round(order, 3))
        previous = error

for rule in (midpoint, trapezoid, simpson):
    assert abs(rule(lambda x: 2*x+3, 0, 2, 8) - 10) < 1e-12
    assert abs(rule(lambda x: 2*x+3, 2, 0, 8) + 10) < 1e-12
assert abs(gauss2(lambda x: x**3 - 2*x, -1, 2) - 0.75) < 1e-12
assert abs(simpson(lambda t: 140 + 15*t*t, 0, 4, 4) - 880) < 1e-12
~~~

Look at the convergence columns. Midpoint and trapezoid should approach order two, and Simpson should approach four until floating-point error becomes important.

The grid spacing $h$ encodes the orientation of the interval. Reversing bounds reverses the sign without requiring any special case for negative $h$. These simple implementations assume finite endpoints and ordinary finite function values; they are not production libraries and do not comprehensively validate floating-point ranges.

### 11.16.2 Adaptive Simpson with a failure path

A robust educational routine should not silently return success when its refinement budget is exhausted. This version reuses function values, imposes depth and evaluation limits, and returns an estimated absolute error. It rejects non-finite inputs and non-finite function evaluations.

~~~python
from math import isfinite, exp, sin, pi, sqrt

def adaptive_simpson(f, a, b, tol=1e-9, max_depth=25, max_evals=100000):
    if not all(isfinite(x) for x in (a, b, tol)) or tol <= 0:
        raise ValueError("finite bounds and positive tolerance required")
    if max_depth < 0 or max_evals < 3:
        raise ValueError("invalid resource budget")
    if a == b:
        return 0.0, 0.0, 0
    if a > b:
        value, error, count = adaptive_simpson(
            f, b, a, tol, max_depth, max_evals)
        return -value, error, count

    count = 0

    def evaluate(x):
        nonlocal count
        if count >= max_evals:
            raise RuntimeError("evaluation budget exhausted")
        count += 1
        y = f(x)
        if not isfinite(y):
            raise ValueError("non-finite integrand value")
        return y

    def panel(l, r, fl, fm, fr):
        value = (r-l) / 6 * (fl + 4*fm + fr)
        if not isfinite(value):
            raise ArithmeticError("non-finite panel estimate")
        return value

    def split(l, r, fl, fm, fr, coarse, eps, depth):
        m = l + (r-l)/2
        lm = l + (m-l)/2
        rm = m + (r-m)/2
        if not l < lm < m < rm < r:
            raise RuntimeError("grid cannot be refined in floating point")

        flm, frm = evaluate(lm), evaluate(rm)
        left = panel(l, m, fl, flm, fm)
        right = panel(m, r, fm, frm, fr)
        delta = left + right - coarse
        if not isfinite(delta):
            raise ArithmeticError("non-finite refinement difference")
        error = abs(delta) / 15

        if error <= eps:
            value = left + right + delta / 15
            if not isfinite(value):
                raise ArithmeticError("non-finite corrected estimate")
            return value, error
        if depth == 0 or eps/2 == 0:
            raise RuntimeError("refinement limit reached")

        vl, el = split(l, m, fl, flm, fm, left, eps/2, depth-1)
        vr, er = split(m, r, fm, frm, fr, right, eps/2, depth-1)
        if not isfinite(vl + vr):
            raise ArithmeticError("non-finite accumulated estimate")
        return vl+vr, el+er

    m = a + (b-a)/2
    if not a < m < b:
        raise RuntimeError("unrepresentable midpoint")
    fa, fm, fb = evaluate(a), evaluate(m), evaluate(b)
    value, error = split(a, b, fa, fm, fb,
                         panel(a, b, fa, fm, fb), tol, max_depth)
    return value, error, count

cases = [
    (exp, 0.0, 1.0, exp(1)-1),
    (sin, 0.0, pi, 2.0),
    (lambda x: 140+15*x*x, 0.0, 4.0, 880.0),
]
for f, a, b, exact in cases:
    value, est, evaluations = adaptive_simpson(f, a, b)
    print(value, est, evaluations)
    assert abs(value-exact) < 1e-8

# The substitution x=u^2 transforms dx/sqrt(x) into 2 du.
value, est, count = adaptive_simpson(lambda u: 2.0, 0, 1)
assert value == 2.0

try:
    adaptive_simpson(exp, 0, 1, tol=1e-15, max_evals=5)
except RuntimeError:
    print("Budget exhaustion correctly reported")
else:
    raise AssertionError("expected budget exhaustion")

try:
    adaptive_simpson(lambda x: float("inf"), 0, 1)
except ValueError:
    print("Non-finite value correctly rejected")
else:
    raise AssertionError("expected invalid integrand")
~~~

The same endpoint and midpoint values are reused between levels. Each refinement introduces just two new evaluations for its panel. The budget check prevents unlimited recursion on difficult integrands. Note that comparing local error estimates with the assigned tolerances is not a rigorous proof that the true global error meets the tolerance.

### 11.16.3 Exact arithmetic for property tests

Randomized polynomial tests verify algebraic properties independently of roundoff. Python's Fraction type represents rational numbers exactly.

~~~python
from fractions import Fraction as F
from random import Random

def poly(c, x):
    result = F(0)
    for coefficient in reversed(c):
        result = result*x + coefficient
    return result

def exact_integral(c, a, b):
    return sum((v*(b**(i+1)-a**(i+1))/F(i+1)
                for i, v in enumerate(c)), F(0))

def rule(c, a, b, n, kind):
    h = (b-a)/n
    if kind == "mid":
        return h * sum(poly(c, a+(F(i)+F(1,2))*h) for i in range(n))
    nodes = [poly(c, a+i*h) for i in range(n+1)]
    if kind == "trap":
        return h * ((nodes[0]+nodes[-1])/2 + sum(nodes[1:-1]))
    if kind == "simp":
        assert n % 2 == 0
        return h/3 * (nodes[0]+nodes[-1] +
                      sum((4 if i%2 else 2)*nodes[i] for i in range(1,n)))
    raise ValueError(kind)

rng = Random(2027)
for _ in range(200):
    a = F(rng.randint(-8, 3), rng.randint(1, 5))
    b = a + F(rng.randint(1, 10), rng.randint(1, 5))
    n = 2 * rng.randint(1, 6)
    affine = [F(rng.randint(-5, 5)) for _ in range(2)]
    cubic = [F(rng.randint(-5, 5)) for _ in range(4)]
    assert rule(affine, a, b, n, "mid") == exact_integral(affine, a, b)
    assert rule(affine, a, b, n, "trap") == exact_integral(affine, a, b)
    assert rule(cubic, a, b, n, "simp") == exact_integral(cubic, a, b)
    assert rule(cubic, b, a, n, "simp") == -exact_integral(cubic, a, b)
print("200 randomized polynomial trials passed")
~~~

Horner evaluation processes polynomial coefficients from highest degree to lowest, performing one multiply and add per coefficient. Exact arithmetic gives these tests strong diagnostic power against incorrect weights, bounds, or indexing. However, passing polynomial exactness tests does not prove the algorithm works for every non-polynomial function.

### 11.16.4 Suggested extensions

- Add a relative tolerance combined with absolute tolerance, and design tests for integrals near zero.
- Compare evaluation counts for adaptive and uniform methods on a narrow smooth peak.
- Implement the irregular timestamp trapezoidal formula without silently reordering malformed samples.
- Detect repeated floating-point grid points before applying a fixed-grid formula.
- Add known breakpoints to adaptive quadrature instead of searching for them by sampling.
- Implement compensated or pairwise summation and measure cancellation on signed integrands.
- Port the fixed-grid rules to Rust; support an arbitrary callable integrand and make invalid input explicit in the return type.

In a hardware implementation, weighted sums naturally map to multiply-accumulate and reduction circuits. However, adaptive node generation, branching, recursion and precision requirements may complicate acceleration. The suitability of a quadrature method depends on both the mathematics and the execution platform.

---

## 11.17 Common mistakes and debugging guide

| Symptom | Likely cause | What to check |
|---|---|---|
| Units of integrated energy are watts | Missing time widths | Multiply each rate by the duration |
| Definite integral contains $+C$ | Confusing integral with antiderivative | Evaluate the difference of endpoint values |
| Area is negative | Signed accumulation | Identify whether absolute magnitude is intended |
| Substitution gives surprising bound | Old and new variables mixed | Transform both endpoints or back-substitute |
| Logarithm undefined for negative input | Missing absolute value | Inspect the domain and connected components |
| Singular integral seems to cancel to zero | Using principal value accidentally | Split all singularities and test independently |
| Limit of integrands gives the wrong integral | Pointwise convergence mistaken for uniform convergence | Establish an appropriate interchange theorem |
| Simpson result is unexpectedly inaccurate | Odd interval count, incorrect weights or lack of smoothness | Check panel structure and integrand |
| Adaptive error estimate is zero but answer is wrong | Missed features or aliasing | Sample differently or use known breakpoints |
| More nodes eventually stop improving accuracy | Floating-point roundoff or grid collapse | Inspect spacing, summation and precision |
| Energy per token disagrees between analyses | Different averaging definitions | Compare ratios of totals and time-weighted ratios |
| Closed-form result and numerical result differ | Domain, singularity, or code error | Differentiate primitive; test on known integrands |

A disciplined workflow:

1. Identify what is being accumulated and choose units.
2. Define the integrand, domain and bounds.
3. Inspect continuity, singularities and infinite limits.
4. Decide if signed or unsigned accumulation is intended.
5. Seek a useful exact identity or analytical primitive.
6. When approximating, exploit smoothness and known breakpoints.
7. Quantify numerical error separately from uncertainty in the model and samples.
8. Verify against identities, special cases, independent implementations and physically reasonable bounds.

---

## 11.18 Exercises

Attempt these in order. The early problems test definitions; later problems ask you to design, implement and critique models. Record your reasoning, not merely the final answer. Solutions are deliberately not included.

### A. Foundations and proofs

**11.1.** Explain in your own words why the integral of power over time has units of energy, and why adding instantaneous watt readings without widths does not give energy.

**11.2.** Define a partition, a tag, the mesh and a Riemann sum. Give a partition of $[0,1]$ with many subintervals but mesh at least $1/2$.

**11.3.** Derive the right and left uniform Riemann sums for $\int_0^3 x\,dx$ and take their limits.

**11.4.** Derive the right uniform Riemann sum for $\int_0^2 x^2\,dx$ using the sum of squares identity.

**11.5.** For $f(x)=x^2$ on $[0,2]$, compute both Darboux sums using the partition $\{0,0.5,1.5,2\}$.

**11.6.** Prove that refinement cannot increase the upper sum. State the analogous result for lower sums.

**11.7.** Prove integrability of a bounded decreasing function directly, without negating it.

**11.8.** Explain why changing finitely many values of a bounded integrable function does not change its integral.

**11.9.** Prove that the Dirichlet function cannot be Riemann integrable using two different choices of tags.

**11.10.** Suppose $|f(x)-g(x)|\le0.03$ on an interval of length 12. Bound the difference between their integrals and explain why the same bound need not hold from a single pointwise measurement.

### B. Fundamental theorem and techniques

**11.11.** Starting from the difference quotient, prove that $A(x)=\int_a^x f(t)\,dt$ has derivative $f(x)$ at a continuity point of $f$.

**11.12.** Differentiate $\int_{1+x}^{x^2+3}\sqrt{1+t^2}\,dt$.

**11.13.** Evaluate $\int_1^3(2x^3-4x+6)\,dx$.

**11.14.** Find the general antiderivative of $3/x$ on $\mathbb R\setminus\{0\}$. Explain how constants differ across connected components.

**11.15.** Evaluate $\int_0^2 4x(1+x^2)^3\,dx$ by substitution.

**11.16.** Evaluate $\int_0^1 e^{-3x}\,dx$ by transforming the bounds.

**11.17.** Evaluate $\int x^2e^{2x}\,dx$ using repeated integration by parts and verify by differentiation.

**11.18.** Derive $\int x\ln x\,dx$ for $x>0$.

**11.19.** Find $\int e^x\sin x\,dx$ by establishing a pair of equations involving cosine and sine integrals.

**11.20.** Decompose $1/[x(x+2)]$ into partial fractions and integrate over $[1,3]$.

**11.21.** Evaluate $\int(3x+5)/(x^2+4x+8)\,dx$. Separate the denominator derivative and complete the square.

**11.22.** Evaluate $\int_0^{\pi/2}\cos^3x\,dx$ and verify that your result lies between 0 and $\pi/2$.

**11.23.** Derive the full area of a radius-$R$ circle by integrating $\sqrt{R^2-x^2}$ with appropriate symmetry.

**11.24.** Determine the signed integral and the geometric area between $y=x^2-1$ and the horizontal axis over $[-2,2]$.

### C. Improper integrals and interchanging operations

**11.25.** Determine the convergence and value (where finite) of $\int_2^\infty x^{-3}\,dx$.

**11.26.** For each $p\in\{1/3,1,3\}$, decide separately whether $\int_0^1x^{-p}\,dx$ and $\int_1^\infty x^{-p}\,dx$ converge.

**11.27.** Determine whether $\int_{-1}^1 x^{-2}\,dx$ converges. Explain why the usual endpoint primitive shortcut is invalid.

**11.28.** Evaluate $\int_0^1\ln x\,dx$ as an improper integral and justify the endpoint limit.

**11.29.** Use a comparison to show whether $\int_1^\infty (x^3+2)^{-1}\,dx$ converges.

**11.30.** Explain the distinction between absolute convergence, conditional convergence and a principal value. Give a mathematical example of each.

**11.31.** Let $f_n(x)=x^n$ on $[0,1]$. Find its pointwise limit and investigate uniform convergence. Compute the limit of its integrals and compare it with the integral of its pointwise limit.

**11.32.** Construct a sequence of continuous functions on $[0,1]$ whose pointwise limit is zero but whose integral remains two.

**11.33.** Derive the integrated geometric series for $\ln(1+x)$ on $|x|<1$ and justify term-by-term integration.

**11.34.** For $J(\theta)=\int_0^1\cos(\theta t)\,dt$, compute $J'(0)$ and $J''(0)$ by differentiating under the integral. State the hypotheses that justify each derivative.

**11.35.** Differentiate $H(\theta)=\int_0^\theta e^{-\theta t}\,dt$ for $\theta>0$ using the moving-bound formula, then verify using an explicit primitive.

### D. Applications and numerical integration

**11.36.** A particle has velocity $v(t)=t^2-4$ over $[0,3]$. Compute its displacement and total distance traveled.

**11.37.** A spring has stiffness $250$ N/m. Determine the work required to extend it from 0.1 m to 0.3 m.

**11.38.** Verify normalization of the density $p(x)=2x$ on $[0,1]$ (zero otherwise). Find $\Pr(X>1/2)$ and $\mathbb E[X]$.

**11.39.** Derive the midpoint rule's local error bound from Taylor's theorem, showing the cancellation of the linear term.

**11.40.** For $\int_0^1 e^x\,dx$, find a sufficient even $n$ for Simpson's theoretical error bound to be at most $10^{-6}$.

**11.41.** Derive the weights for the three-node Simpson panel by polynomial exactness and show why cubics are integrated exactly.

**11.42.** Derive the two-node Gaussian quadrature rule on $[-1,1]$. Test its result on $x^4$ and explain why exactness fails there.

**11.43.** Calculate the composite trapezoidal estimate for timestamps $(0,0.5,2,3)$ seconds and power readings $(100,180,200,150)$ watts. State your interpolation assumption.

**11.44.** Use the laboratory to measure observed convergence orders for $\sqrt x$ on $[0,1]$. Explain why the smooth-function bounds do not apply.

**11.45.** Design a continuous nonnegative function on $[0,1]$ whose integral is positive but which vanishes at every node sampled by the first coarse and refined adaptive Simpson panels. Explain what the algorithm will return.

### E. Systems modeling and implementation

**11.46.** A runtime consumes $P(t)=150+40t$ W for five seconds while generating $q(t)=100+10t$ tokens/s. Compute total energy, average power, modeled total tokens and energy per token.

**11.47.** Construct two time intervals with different positive throughput values for which the average of instantaneous J/token differs from total energy divided by total tokens. Explain which metric includes idle energy more naturally.

**11.48.** Write a function that integrates nonuniform power readings with the trapezoidal rule, rejecting duplicate or unordered timestamps. Test it on constant and affine power traces.

**11.49.** A parameter $\theta\in[0,1]$ controls the modeled activity level. Suppose $P(t,\theta)=100+20\theta^2t$ and $q(t,\theta)=40+30\theta t$ for $0\le t\le2$. For positive constants $c_E,c_N$, derive $J(\theta)=\int_0^2(c_EP-c_Nq)\,dt$ and find the minimizer subject to the interval constraint. Check endpoints and units.

**11.50.** Design an experiment comparing two inference scheduling policies over workload regime changes. Specify running costs, discrete switching costs, equal-work or deadline constraints, telemetry semantics, integration methods and numerical checks. Explain how you would separate model error from quadrature error and experimental variance.

---

## 11.19 Chapter summary

| Concept | Essential statement |
|---|---|
| Riemann sum | $\sum_i f(\xi_i)\Delta x_i$ |
| Integrability | Tagged sums converge to a common value as mesh tends to zero |
| Darboux criterion | For every $\varepsilon>0$ some partition has $U-L<\varepsilon$ |
| Continuity theorem | Continuous functions on closed bounded intervals are Riemann integrable |
| FTC Part I | $\frac d{dx}\int_a^x f(t)\,dt=f(x)$ at continuity points |
| FTC Part II | $\int_a^bf(x)\,dx=F(b)-F(a)$ if $F'=f$ with continuous $f$ |
| Substitution | $\int_a^b f(g(x))g'(x)\,dx=\int_{g(a)}^{g(b)}f(u)\,du$ under stated conditions |
| Integration by parts | $\int u\,dv=uv-\int v\,du$ |
| Improper tail p-test | $\int_1^\infty x^{-p}dx$ converges iff $p>1$ |
| Improper endpoint p-test | $\int_0^1x^{-p}dx$ converges iff $p<1$ |
| Average value | $(b-a)^{-1}\int_a^bf(x)\,dx$ |
| Uniform convergence | Allows the interchange of limit and Riemann integral on a compact interval |
| Midpoint/trapezoid | Second-order error for sufficiently smooth functions |
| Simpson | Fourth-order error for sufficiently smooth functions, with even subdivisions |
| Adaptive quadrature | Refines selectively using an error estimator and a resource budget |

Integration is the mathematical language of accumulation. Its importance extends far beyond computing areas: it expresses energy, work, continuous-time cost, total probability and time evolution. The power of integration depends as much on choosing the right integrand and interpretation as on evaluating the resulting expression.

The next calculus topic is multivariable differentiation. We will move from a single scalar independent variable to systems with many interacting decision variables, using partial derivatives, gradients, Jacobians and Hessians. These tools will eventually allow us to formulate and optimize objectives whose terms themselves contain integrals.

> **Keynote:** A dashboard that sums watts and calls the result joules is not doing calculus. It is doing accounting with the wrong units.

### References and further reading

This exposition, proofs, examples, exercises, synthetic runtime model and Python laboratory are original instructional material. The following project reference was consulted for the numerical-quadrature perspective:

- Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 13, “Numerical Quadrature,” opening of §13.1 and §13.1.1 (printed pp. 203–205): construction of quadrature from interpolation, approximation error and Newton–Cotes formulas. The remaining sections of Chapter 13 offer further reading on quadrature and its error analysis.
