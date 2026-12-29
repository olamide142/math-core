# Chapter 13 — Approximation, Norms and Convergence

> Exactness is a mathematical ideal. A useful approximation tells us how wrong it can be, how quickly it improves, and when we can afford to stop.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Distinguish exact mathematical representations, numerical approximations, surrogate models and the errors associated with each.
- Define norms on vectors, matrices and functions, and select an appropriate norm for the quantity being measured.
- Prove finite-dimensional norm equivalence and explain why equivalence does not imply identical numerical behavior.
- Use asymptotic notation, error bounds and convergence rates correctly.
- Analyze pointwise, uniform and norm convergence, including when limits and other operations can be interchanged.
- Prove the Banach fixed-point theorem and use a priori and a posteriori error certificates.
- Analyze linear and nonlinear iterations, inexact updates, and slowly changing fixed points.
- Explain why discounted Bellman operators are contractions under the maximum norm.
- Construct polynomial and piecewise-linear approximations, derive interpolation error bounds and distinguish interpolation from regression and best approximation.
- Implement numerical experiments that validate error bounds and investigate convergence.

**Prerequisites:** Chapter 5 (vector spaces), Chapter 6 (linear transformations), Chapter 7 (linear systems and conditioning), Chapter 8 (eigenvalues and decompositions), Chapter 9 (completeness, continuity, sequences and fixed points), Chapters 10–12 (derivatives, integration and multivariable calculus).

**Scope:** This chapter revisits some tools from Chapters 5–12 but develops them as a unified theory of approximation and algorithmic convergence. It prepares the reader for mathematical modeling, numerical optimization, dynamical systems and sequential decisions. Full approximation theory, implementation-level floating-point analysis, general stochastic approximation, and advanced iterative solver algorithms are deferred.

---

## 13.1 Why approximation exists

Imagine that you must design a control policy for an inference runtime operating under changing workload. A proposed mathematical model predicts the cost of a policy as a function of arrival intensity, request length, GPU memory pressure and several scheduling parameters.

You could attempt to calculate the cost exactly for every possible policy and workload. But the number of states may be enormous; the simulation may be expensive; future arrivals may be unknown; and the hardware cannot represent arbitrary real numbers exactly.

Even if the model were perfectly known, the exact optimum might have no convenient closed-form expression. We need approximations.

The mathematical question is therefore not merely, "What is the answer?" It is also:

- What quantity are we approximating?
- How do we measure the difference between approximation and target?
- How do we obtain an approximation within a specified tolerance?
- How much time, memory or data is required?
- What evidence establishes that the algorithm really converges?
- Is improving the numerical solution useful when the underlying model is inaccurate?

The importance of approximation extends across computational mathematics:

| Problem | Exact target | Practical approximation |
|---|---|---|
| Solve a linear system | $A^{-1}b$ when $A$ is invertible | Finite elimination or iterative solve |
| Integrate a continuous function | Definite integral | Quadrature |
| Optimize an objective | Minimizer over the specified feasible set | Finite optimization iterations |
| Simulate a differential equation | Continuous trajectory | Discrete time steps |
| Estimate unknown workload cost | Real-world response | Calibrated surrogate |
| Compute a value function | Bellman fixed point | Truncated value iteration |
| Represent a dense matrix | Full linear operator | Low-rank factors |
| Store a mathematical constant | Exact real value | Finite machine representation |

The first five situations introduce different error mechanisms. It is not enough to say that a solution is approximate: we need to identify which target and which notion of error are involved.

### 13.1.1 A simple approximation sequence

The geometric series gives

$$
\frac{1}{1-r}=\sum_{k=0}^{\infty}r^k,\qquad |r|<1.
$$

If $r=1/2$, the exact sum is 2. Its finite approximation after $n$ terms is

$$
s_n=\sum_{k=0}^{n-1}2^{-k}=2(1-2^{-n}).
$$

The exact error is

$$
2-s_n=2^{1-n}.
$$

| Number of terms $n$ | Approximation $s_n$ | Absolute error |
|---:|---:|---:|
| 1 | 1 | 1 |
| 2 | 1.5 | 0.5 |
| 4 | 1.875 | 0.125 |
| 8 | 1.9921875 | 0.0078125 |
| 12 | 1.99951171875 | 0.00048828125 |

If the required absolute error is at most $10^{-3}$, the smallest sufficient number is $n=11$, because $2^{1-11}=2^{-10}<10^{-3}$ whereas $2^{1-10}>10^{-3}$.

We did not merely compute a series. We used an exact error expression to design a stopping rule.

### 13.1.2 An approximation chain

Suppose the true phenomenon is denoted $y_{\mathrm{real}}$. A mathematical model predicts $y_{\mathrm{model}}$. Its discretized version produces $y_h$, and the numerical implementation returns $\widehat y_h$.

Then the triangle inequality gives

$$
\|y_{\mathrm{real}}-\widehat y_h\|
\le
\|y_{\mathrm{real}}-y_{\mathrm{model}}\|
+\|y_{\mathrm{model}}-y_h\|
+\|y_h-\widehat y_h\|.
$$

The first term is **model discrepancy**. The second is **discretization or approximation error**. The third includes incomplete numerical solution and arithmetic error.

For a model calibrated using noisy data, another contribution can be isolated by comparing the model with true parameters to the calibrated model. Such a decomposition does not assume the errors are statistically independent; the triangle inequality provides a conservative aggregate bound.

Making the third term extremely small does not remove the first. If an inference latency surrogate is wrong by 10 milliseconds, reducing the optimization tolerance from $10^{-8}$ to $10^{-12}$ may have no practical benefit.

The rest of this chapter develops the tools needed to measure these errors and control approximation sequences.

---

## 13.2 Norms: how large is an error?

A scalar error can be measured using absolute value. For multiple quantities, we need a definition of length or magnitude that behaves consistently under addition and scaling.

### 13.2.1 Normed vector spaces

Let $V$ be a real vector space. A norm is a function

$$
\|\cdot\|:V\to[0,\infty)
$$

such that for all $x,y\in V$ and $a\in\mathbb R$:

1. **Definiteness:** $\|x\|=0$ if and only if $x=0$.
2. **Homogeneity:** $\|ax\|=|a|\|x\|$.
3. **Triangle inequality:** $\|x+y\|\le\|x\|+\|y\|$.

Nonnegativity is part of the specified codomain. The pair $(V,\|\cdot\|)$ is a normed vector space.

A norm generates a metric by $d(x,y)=\|x-y\|$. Definiteness gives $d(x,y)=0$ exactly when $x=y$; homogeneity with $a=-1$ gives symmetry; and the norm triangle inequality gives the metric triangle inequality.

The reverse triangle inequality is also useful:

$$
|\|x\|-\|y\||\le\|x-y\|.
$$

To prove it, write $x=(x-y)+y$ and use the triangle inequality. Then $\|x\|-\|y\|\le\|x-y\|$. Swap $x,y$ to bound the opposite difference.

Every norm is therefore Lipschitz continuous with respect to its own metric.

### 13.2.2 The standard vector norms

For $x=(x_1,\ldots,x_n)^T\in\mathbb R^n$,

$$
\|x\|_1=\sum_{i=1}^n|x_i|,
\qquad
\|x\|_2=\sqrt{\sum_{i=1}^nx_i^2},
\qquad
\|x\|_\infty=\max_i|x_i|.
$$

These measure total absolute magnitude, Euclidean magnitude and largest component magnitude, respectively.

For $x=(3,-4,12)^T$,

$$
\|x\|_1=19,\quad\|x\|_2=13,\quad\|x\|_\infty=12.
$$

More generally, for $p\ge1$,

$$
\|x\|_p=\left(\sum_{i=1}^n|x_i|^p\right)^{1/p}.
$$

The triangle inequality for general $p$ is Minkowski's inequality. For $p=1$, it follows componentwise from $|x_i+y_i|\le|x_i|+|y_i|$. For $p=\infty$, each $|x_i+y_i|\le\|x\|_\infty+\|y\|_\infty$.

For $p=2$, expand the square and use Cauchy–Schwarz:

$$
\|x+y\|_2^2
=\|x\|_2^2+2x^Ty+\|y\|_2^2
\le(\|x\|_2+\|y\|_2)^2.
$$

Taking square roots proves the inequality.

For $0<p<1$, the formula does not generally define a norm. Choose $x=(1,0)$, $y=(0,1)$. Then each has magnitude one under the formula, while their sum has magnitude $2^{1/p}>2$. The triangle inequality fails.

The commonly used quantity $\|x\|_0$, counting nonzero entries, is also not a norm: scaling a nonzero vector by 2 does not double the number of nonzero entries. It is nevertheless a useful sparsity measure.

### 13.2.3 Norm geometry

The unit ball $\{x:\|x\|\le1\}$ determines the geometry of a norm. In two dimensions:

~~~text
L1: diamond           L2: circle          L∞: square
       y                    y                   y
       ^                    ^                   ^
       /\                  .--.               +---+
      /  \               .'    '.             |   |
-----<---->-- x        --(------)-- x       --|---|-- x
      \  /               '.    .'             |   |
       \/                  '--'               +---+
~~~

The diamond has vertices $(\pm1,0)$ and $(0,\pm1)$. The circle has radius 1. The square contains all points with $|x|,|y|\le1$.

The points inside each shape define the errors considered acceptable at tolerance 1. If componentwise error limits are important, $\ell_\infty$ has a direct interpretation. If total displacement under the ordinary Euclidean metric is important, $\ell_2$ is natural.

### 13.2.4 Norm selection changes the objective

Consider vectors of model prediction errors for two policies:

$$
e_A=(4,0,0,0),\qquad e_B=(2,2,2,2).
$$

| Metric | Policy A | Policy B | Preferred (smaller) |
|---|---:|---:|---|
| $\ell_1$ | 4 | 8 | A |
| $\ell_2$ | 4 | 4 | Tie |
| $\ell_\infty$ | 4 | 2 | B |

No arithmetic mistake has occurred. The metrics prioritize different properties.

The first criterion favors total error, the last favors avoiding the worst component, and the middle is indifferent for these particular values. A decision system that minimizes mean loss can therefore behave differently from one that minimizes worst-case loss.

A vector of four sampled latency errors is not itself a full latency distribution. Its maximum is only a maximum over those four samples. Do not confuse finite-sample worst-case error with a population tail probability or a guarantee across unseen workloads.

### 13.2.5 Weighted and scaled norms

Suppose $e=(\Delta t,\Delta m)$ where $\Delta t$ is latency error in milliseconds and $\Delta m$ is memory error in megabytes. Combining raw values is physically ambiguous.

Choose reference scales $s_1,s_2>0$ with the corresponding units, and use

$$
\|e\|_W=\sqrt{\left(\frac{\Delta t}{s_1}\right)^2+
\left(\frac{\Delta m}{s_2}\right)^2}.
$$

This is a norm in normalized coordinates. For $s_1=2$ ms, $s_2=100$ MB, and $e=(1,50)$ in those units, the normalized error is $\sqrt{0.25+0.25}\approx0.7071$.

More generally, for symmetric positive definite $W$,

$$
\|x\|_W=\sqrt{x^TWx}.
$$

Using the spectral theorem, $W^{1/2}$ exists and is invertible, and $\|x\|_W=\|W^{1/2}x\|_2$. All norm axioms follow from the corresponding Euclidean axioms. If $W$ is merely positive semidefinite and singular, this formula defines a seminorm: some nonzero directions have zero magnitude.

Weights should reflect the normalization, statistical variability, physical tolerances or desired tradeoffs underlying the problem. They are not arbitrary decoration.

---

## 13.3 Norm equivalence in finite dimensions

An algorithm may converge in one norm while we measure its accuracy in another. When can we transfer such conclusions?

### 13.3.1 Comparing the standard norms

For any $x\in\mathbb R^n$,

$$
\|x\|_\infty\le\|x\|_2\le\|x\|_1,
$$

and

$$
\|x\|_1\le\sqrt n\|x\|_2,\qquad
\|x\|_2\le\sqrt n\|x\|_\infty.
$$

The first inequality follows because the sum of squares contains the largest square. The second follows from

$$
\left(\sum_i|x_i|\right)^2
=\sum_i|x_i|^2+2\sum_{i<j}|x_i x_j|
\ge\sum_i|x_i|^2.
$$

By Cauchy–Schwarz,

$$
\sum_i|x_i|
\le\sqrt{\sum_i1^2}\sqrt{\sum_i|x_i|^2}
=\sqrt n\|x\|_2.
$$

Finally each $|x_i|^2\le\|x\|_\infty^2$, so summing gives the last inequality.

These constants are sharp: for the vector $(1,\ldots,1)^T$, $\|x\|_1=n$, $\|x\|_2=\sqrt n$, $\|x\|_\infty=1$.

### 13.3.2 The finite-dimensional equivalence theorem

**Theorem.** Let $V$ be a nonzero finite-dimensional real vector space, and let $\|\cdot\|_a$, $\|\cdot\|_b$ be two norms on $V$. There exist positive constants $c,C$ such that

$$
c\|x\|_a\le\|x\|_b\le C\|x\|_a
\qquad\text{for all }x\in V.
$$

**Proof.** Choose a basis and identify $V$ with $\mathbb R^n$. We first compare any norm $\|\cdot\|_b$ with the Euclidean norm. For $x=\sum_i x_i e_i$, the norm axioms imply

$$
\|x\|_b\le\sum_i|x_i|\|e_i\|_b
\le\|x\|_2\sqrt{\sum_i\|e_i\|_b^2}.
$$

Call the last constant $C_b$. The reverse triangle inequality then gives

$$
|\|x\|_b-\|y\|_b|\le C_b\|x-y\|_2.
$$

Thus the function $x\mapsto\|x\|_b$ is continuous in the Euclidean topology.

The Euclidean unit sphere is compact and contains no zero vector. The function attains a positive minimum $c_b$ there. For $x\ne0$, the vector $x/\|x\|_2$ belongs to the sphere. Homogeneity gives

$$
\|x\|_b=\|x\|_2\left\|\frac{x}{\|x\|_2}\right\|_b
\ge c_b\|x\|_2.
$$

The same arguments give positive constants $c_a,C_a$ for $\|\cdot\|_a$. Combining inequalities,

$$
\frac{c_b}{C_a}\|x\|_a\le\|x\|_b
\le\frac{C_b}{c_a}\|x\|_a.
$$

The result also holds for $x=0$. $\square$

### 13.3.3 Consequences and limitations

If $x_k\to x^*$ in norm $a$, then by the upper bound

$$
\|x_k-x^*\|_b\le C\|x_k-x^*\|_a\to0.
$$

The reverse direction follows from the lower bound. The same argument shows that Cauchy sequences are independent of the norm chosen in a fixed finite-dimensional space. Every finite-dimensional normed space is complete, using completeness of Euclidean space and norm equivalence.

The two norms need not agree numerically, however. For $n=10^6$, $\sqrt n=1000$. A coordinatewise error of $10^{-4}$ on every coordinate produces Euclidean error $0.1$. A tolerance chosen without reference to dimension can therefore misrepresent the size of a large computation.

Equivalence also does not guarantee that a map with contraction factor $q<1$ in one norm will have factor less than one in another. The transferred Lipschitz bound may become $Cq/c$, exceeding one.

Finally, the constants need not be independent of $n$. If the dimension increases as part of an approximation process (for example, refining a discretization), we cannot freely transfer uniform-in-resolution error estimates using constants that diverge with dimension.

### 13.3.4 Infinite-dimensional counterexample

On $C[0,1]$, the space of continuous real functions on $[0,1]$, define

$$
\|f\|_\infty=\max_{x\in[0,1]}|f(x)|,
\qquad
\|f\|_1=\int_0^1|f(x)|\,dx.
$$

Both are norms on continuous functions. Definiteness of the integral norm follows from continuity: if $|f|$ is positive at some point, it remains positive on a subinterval of positive length.

For $f_n(x)=x^n$,

$$
\|f_n\|_\infty=1,\qquad
\|f_n\|_1=\frac1{n+1}.
$$

If there existed a positive $c$ satisfying $c\|f\|_\infty\le\|f\|_1$ for all continuous $f$, we would require $c\le1/(n+1)$ for every $n$, impossible.

This infinite-dimensional example is why function approximation must specify its norm. Mean accuracy and uniform accuracy do not become interchangeable merely because all functions are continuous.

---

## 13.4 Matrix and operator norms

A vector norm measures the size of an error. An operator norm measures how much a linear transformation can amplify it.

### 13.4.1 Induced norms

For a matrix $A\in\mathbb R^{m\times n}$ and chosen norms on input and output, the induced operator norm is

$$
\|A\|=\sup_{x\ne0}\frac{\|Ax\|}{\|x\|}
=\sup_{\|x\|=1}\|Ax\|.
$$

In finite dimensions the supremum is attained because the unit sphere is compact and the transformation continuous.

By definition,

$$
\|Ax\|\le\|A\|\|x\|.
$$

For compatible operators,

$$
\|AB\|\le\|A\|\|B\|.
$$

Indeed, $\|ABx\|\le\|A\|\|Bx\|\le\|A\|\|B\|\|x\|$. Taking the supremum proves submultiplicativity for induced norms with compatible spaces and norms.

These bounds describe worst-case amplification, not necessarily amplification for a typical input.

### 13.4.2 Computing induced norms

For standard norms on both spaces,

$$
\|A\|_1=\max_j\sum_i|a_{ij}|
\qquad\text{(largest absolute column sum)},
$$

$$
\|A\|_\infty=\max_i\sum_j|a_{ij}|
\qquad\text{(largest absolute row sum)}.
$$

To derive the infinity formula, each output has magnitude bounded by its row's absolute sum times $\|x\|_\infty$. Choose a row with maximal absolute sum and choose $x_j$ to be the sign of that row's $j$th entry (zeros can receive any value between -1 and 1). This achieves the bound for a nonzero matrix. The zero case is trivial.

The column formula follows by bounding the sum of output magnitudes and then choosing a coordinate basis vector corresponding to the maximal column.

For the induced Euclidean norm,

$$
\|A\|_2=\sqrt{\lambda_{\max}(A^TA)}=\sigma_{\max}(A),
$$

as follows from the spectral theorem applied to $A^TA$. Here $\sigma_{\max}$ is the largest singular value. For symmetric $A$, $\|A\|_2$ is the largest absolute eigenvalue.

### 13.4.3 Frobenius norm

The Frobenius norm treats all matrix entries as one Euclidean vector:

$$
\|A\|_F=\sqrt{\sum_{i=1}^m\sum_{j=1}^n a_{ij}^2}.
$$

It satisfies $\|A\|_2\le\|A\|_F$. This follows from Cauchy–Schwarz applied to each row. Unlike induced norms, the Frobenius norm of the $n$-dimensional identity is $\sqrt n$, not 1. It is not an induced operator norm.

For

$$
A=\begin{bmatrix}1&-2\\3&4\end{bmatrix},
$$

the column sums are 4 and 6; row sums are 3 and 7. Hence $\|A\|_1=6$, $\|A\|_\infty=7$, $\|A\|_F=\sqrt{30}$.

Moreover

$$
A^TA=\begin{bmatrix}10&10\\10&20\end{bmatrix},
$$

with eigenvalues $15\pm5\sqrt5$. Therefore $\|A\|_2=\sqrt{15+5\sqrt5}\approx5.1167$.

### 13.4.4 Conditioning of linear systems

For invertible square $A$ and a chosen induced norm, define

$$
\kappa(A)=\|A\|\|A^{-1}\|.
$$

For the exact solutions of $Ax=b$ and $A(x+\delta x)=b+\delta b$, with nonzero $b$,

$$
\delta x=A^{-1}\delta b.
$$

Using $\|b\|\le\|A\|\|x\|$ gives

$$
\frac{\|\delta x\|}{\|x\|}
\le\kappa(A)\frac{\|\delta b\|}{\|b\|}.
$$

Thus a small relative data perturbation may cause large relative solution error if the condition number is large. This is a property of the problem and chosen norm, not necessarily the algorithm.

Take $A=\operatorname{diag}(1,10^{-6})$ and $b=(1,10^{-6})^T$. The exact solution is $(1,1)^T$. Perturb the second component of $b$ by $10^{-6}$: it becomes $2\cdot10^{-6}$ and the second solution component doubles. Under $\ell_\infty$, the relative data perturbation is $10^{-6}$ and relative solution change is 1. Here $\kappa_\infty(A)=10^6$ and the upper bound is attained.

A stable algorithm cannot remove intrinsic ill-conditioning. It may accurately solve a problem that is itself sensitive to its data.

---

## 13.5 Error measures, residuals and certificates

Consider a target $x^*$ and approximation $\widehat x$. The absolute error is $E=\|\widehat x-x^*\|$. When $\|x^*\|\ne0$, relative error is

$$
E_{\mathrm{rel}}=\frac{\|\widehat x-x^*\|}{\|x^*\|}.
$$

Relative error is useful for comparing scales, but undefined for a zero target and potentially misleading for quantities near zero.

### 13.5.1 Absolute and relative tolerance

A common practical criterion takes the form

$$
\|\widehat x-x^*\|\le \mathrm{atol}+\mathrm{rtol}\|x^*\|.
$$

The absolute tolerance covers small targets; the relative tolerance grows with target magnitude. Because $x^*$ is normally unknown, implementations may use an observed scale, such as $\|\widehat x\|$, in a stopping rule. This does not automatically certify the unobservable true error. A theorem relating residual or step size to true error is still needed.

### 13.5.2 Residual versus forward error

For a linear system $Ax=b$, $A$ invertible, define the residual

$$
r=b-A\widehat x.
$$

Then

$$
x^*-\widehat x=A^{-1}r,
\qquad
\|x^*-\widehat x\|\le\|A^{-1}\|\|r\|.
$$

A residual is computable; the forward error often is not. If we have a valid bound on $\|A^{-1}\|$, the residual gives an error certificate.

Revisit $A=\operatorname{diag}(1,10^{-6})$ and $b=(1,10^{-6})^T$. With $\widehat x=(1,0)^T$, the residual has infinity norm $10^{-6}$, while $\|\widehat x-x^*\|_\infty=1$. A small residual has not established a small solution error.

For nonlinear equations $F(x)=0$, a similar conversion may be possible locally under regularity and inverse bounds, but it is not a universal identity. A residual can even be tiny far away from all roots.

### 13.5.3 Forward and backward errors

A backward error asks how much the problem data would need to change for the computed solution to become exact.

For fixed $A$, $\widehat x$ is exactly the solution of $A\widehat x=b-r$. The required right-hand-side perturbation is $-r$. If $\|b\|>0$, the corresponding relative backward error is $\|r\|/\|b\|$.

A more general backward analysis permits perturbations to both $A$ and $b$, using an explicitly chosen perturbation model. We do not conflate the fixed-$A$ measure with a fully general backward error.

A method is backward stable when its computed result can be interpreted as the exact answer to a nearby input problem under the relevant error model, with a suitably small perturbation. Conditioning then controls how this backward error can affect forward error. Full floating-point analysis is developed later.

### 13.5.4 A bound is not the same as an estimate

A bound follows from verified assumptions and inequalities. An estimate may be informed by empirical behavior without guaranteeing a maximum.

For example, if $|f''(x)|\le M$ throughout an interval, a derived interpolation error bound can be certified. If we only evaluate the derivative at ten sample points and use their largest value as $M$, the resulting number is generally an estimate. There may be a larger derivative between sample points.

The same principle applies to contraction constants, Lipschitz bounds, numerical residuals and learned surrogates. A numerical test is evidence, not a proof that a condition holds over a continuous domain.

---

## 13.6 Asymptotic notation and convergence rates

A numerical algorithm may produce an approximation for each iteration $k$, or for each grid spacing $h$. We want to describe how its error behaves as $k\to\infty$ or $h\to0$.

### 13.6.1 Big-O, little-o and comparable magnitude

For sequences $a_k,b_k$ with $b_k>0$ eventually,

$$
a_k=O(b_k)
$$

means there exist $C>0$ and $k_0$ such that $|a_k|\le Cb_k$ for all $k\ge k_0$. This is an eventual upper bound; it does not say $a_k$ equals $Cb_k$.

We write

$$
a_k=o(b_k)
$$

if $|a_k|/b_k\to0$, and

$$
a_k=\Theta(b_k)
$$

if there exist constants $c,C>0$ such that $cb_k\le|a_k|\le Cb_k$ eventually. When $a_k/b_k\to1$, we write $a_k\sim b_k$.

The corresponding definitions as $h\to0$ use sufficiently small nonzero $|h|$ rather than sufficiently large $k$.

For instance,

$$
\frac{3}{k^2}+\frac{1}{k^3}=\Theta(k^{-2})
\quad\text{and}\quad o(k^{-1}).
$$

It is also $O(k^{-1})$, but that weaker bound fails to characterize its leading decay rate. When reporting numerical order, state the sharpest justified statement.

Asymptotic constants can depend on the underlying function, conditioning and problem parameters. If an error bound is $Ch^2$ and $C=10^8$, a second-order method may be poor at coarse resolution.

### 13.6.2 Iteration convergence versus discretization convergence

An iteration generates $x_0,x_1,\ldots$ and seeks a limit $x^*$. A discretization generates $u_h$ for progressively finer resolution $h$ and seeks a limiting solution $u$.

These axes are different. We might solve each discrete problem very accurately while the approximation to the continuous problem remains poor. Conversely, refining the grid while solving its algebraic equations inadequately wastes resolution.

A simple error budget separates

$$
\|u-\widehat u_{h,k}\|
\le\underbrace{\|u-u_h\|}_{\text{discretization}}
+\underbrace{\|u_h-\widehat u_{h,k}\|}_{\text{iterative solve}}.
$$

Sensible algorithms balance the two. There is little benefit in driving the iterative error several orders below the discretization uncertainty unless another requirement justifies doing so.

### 13.6.3 Q-order of iteration

Let $e_k=\|x_k-x^*\|$ be a positive error sequence tending to zero and not terminating exactly. If

$$
\lim_{k\to\infty}\frac{e_{k+1}}{e_k^p}=C,
\qquad 0<C<\infty,
$$

we say it has Q-order $p$ under this convention. For $p=1$, linear convergence requires $0<C<1$. Q-superlinear convergence means $e_{k+1}/e_k\to0$; quadratic convergence is the case $p=2$ with positive finite $C$. An eventual bound $e_{k+1}\le C e_k^2$ can justify at least quadratic convergence without proving a positive limiting ratio.

If $e_k=1/(k+1)$, convergence is sublinear: the ratio approaches 1. If $e_k=0.8^k$, it is linear with factor 0.8. If $e_{k+1}=e_k^2$ and $0<e_0<1$, then $e_k=e_0^{2^k}$, which is quadratic.

| Iteration $k$ | Linear: $e_k=(1/2)^k/2$ | Quadratic: $e_k=(1/2)^{2^k}$ |
|---:|---:|---:|
| 0 | 0.5 | 0.5 |
| 1 | 0.25 | 0.25 |
| 2 | 0.125 | 0.0625 |
| 3 | 0.0625 | 0.00390625 |
| 4 | 0.03125 | 0.0000152587890625 |

Quadratic convergence is extremely attractive near a solution, but its per-iteration cost and region of validity may be substantially different. Newton's method may converge rapidly only once the initial point is sufficiently close and appropriate derivatives are nonsingular.

An **R-linear** sequence can be bounded by $Cq^k$ for $0<q<1$ even when consecutive error ratios oscillate and do not satisfy a Q-linear rate. For example, let $e_k=0.5^k$ for even $k$ and $e_k=3(0.5^k)$ for odd $k$. The errors sometimes increase, but their envelope is geometric. This distinction matters when plotting actual iterative progress.

### 13.6.4 Observed discretization order

Suppose $E(h)\sim Ch^p$ for positive $C$. Halving $h$ gives

$$
\frac{E(h)}{E(h/2)}\to2^p.
$$

If a reference solution is available, estimate

$$
\widehat p=\frac{\ln(E(h)/E(h/2))}{\ln2}.
$$

When the exact target is unknown, suppose the *signed* scalar approximation error has leading expansion $u_h-u=c h^p+o(h^p)$ with $c\ne0$. Then

$$
u_h-u_{h/2}\sim c h^p(1-2^{-p}).
$$

Using three resolutions yields

$$
\widehat p=
\log_2\left|\frac{u_h-u_{h/2}}{u_{h/2}-u_{h/4}}\right|.
$$

The leading error model and sufficiently fine resolution are important assumptions. Roundoff, discontinuities, changes in solver tolerance, non-leading terms, or exact cancellations can invalidate the estimate. A measured slope is not proof of a formal convergence order.

### 13.6.5 Richardson extrapolation

If $u_h=u+c h^p+O(h^{p+r})$ with $p,r>0$, compute

$$
u_{\mathrm{ext}}
=\frac{2^p u_{h/2}-u_h}{2^p-1}.
$$

Substitute the assumed expansions; the leading $ch^p$ terms cancel, leaving $u_{\mathrm{ext}}=u+O(h^{p+r})$.

For the central difference derivative of $\sin x$ at zero, $D_h=\sin(h)/h=1-h^2/6+O(h^4)$. Thus

$$
D_{\mathrm{ext}}=\frac{4D_{h/2}-D_h}{3}
$$

is fourth-order accurate under this expansion. It combines two finite approximations to eliminate the dominant error term. The method is useful only when the expansion exists and arithmetic error remains controlled.

### 13.6.6 Choosing resolution by cost

Suppose a uniform $d$-dimensional discretization has $O(h^{-d})$ sample points, and its error is bounded by $C h^p$. To target $\varepsilon$, a sufficient spacing is $h\le(\varepsilon/C)^{1/p}$. Work proportional to sample count then scales approximately as

$$
O\left((C/\varepsilon)^{d/p}\right).
$$

This reveals why higher-order methods and adaptive sampling matter. In large dimension, even a moderate accuracy requirement can demand enormous work (one expression of the curse of dimensionality). The formula assumes a uniform grid and cost per sample roughly constant; different algorithms and sparse structures change this scaling.

---

## 13.7 Convergence of functions and completeness

In Chapter 9, limits of scalar and vector sequences were introduced. Function approximation makes the object being updated a function rather than a finite vector.

Let $f_n:D\to\mathbb R$ and $f:D\to\mathbb R$.

### 13.7.1 Pointwise versus uniform convergence

**Pointwise convergence** means

$$
\forall x\in D,\ \forall\varepsilon>0,\
\exists N=N(x,\varepsilon):\
n\ge N\Rightarrow|f_n(x)-f(x)|<\varepsilon.
$$

The required index can depend on the point.

**Uniform convergence** means

$$
\forall\varepsilon>0,\ \exists N=N(\varepsilon),\
\forall x\in D:\ n\ge N\Rightarrow|f_n(x)-f(x)|<\varepsilon.
$$

The same index works throughout the domain. For bounded functions this is exactly convergence in the maximum (supremum) norm:

$$
\|f_n-f\|_\infty=\sup_{x\in D}|f_n(x)-f(x)|\to0.
$$

On a noncompact domain or when functions are not continuous, the supremum need not be attained. Write $\sup$ unless there is a reason a maximum exists.

### 13.7.2 A pointwise limit that is discontinuous

For $f_n(x)=x^n$ on $[0,1]$,

$$
f(x)=\begin{cases}
0,&0\le x<1,\\
1,&x=1.
\end{cases}
$$

At every fixed $x<1$, the power tends to zero; at 1 it is always 1. The limit is pointwise but not uniform: for $x<1$ arbitrarily close to 1, $x^n$ is arbitrarily close to 1, so $\|f_n-f\|_\infty=1$ for all $n$.

On any smaller interval $[0,r]$ with $r<1$, the same sequence converges uniformly to zero because its norm equals $r^n$.

The convergence behavior depends on the chosen domain.

### 13.7.3 A uniform limit of continuous functions is continuous

**Theorem.** If each $f_n$ is continuous on $D$ and $f_n\to f$ uniformly, then $f$ is continuous on $D$.

**Proof.** Fix $a\in D$ and $\varepsilon>0$. Choose $N$ so that $\|f_N-f\|_\infty<\varepsilon/3$. By continuity of $f_N$ at $a$, choose $\delta>0$ so that $|f_N(x)-f_N(a)|<\varepsilon/3$ whenever $x\in D$ and $\|x-a\|<\delta$.

Then

$$
|f(x)-f(a)|\le
|f(x)-f_N(x)|+|f_N(x)-f_N(a)|+|f_N(a)-f(a)|
<\varepsilon.
$$

$\square$

The proof is an example of the useful three-term approximation argument: approximate the target by a known smooth or continuous object, analyze the known object, and add the two approximation errors.

### 13.7.4 Integral and mean-square convergence

For continuous functions on $[a,b]$ with $a<b$, define

$$
\|f\|_1=\int_a^b|f(x)|\,dx,\qquad
\|f\|_2=\left(\int_a^b|f(x)|^2\,dx\right)^{1/2}.
$$

Since $|f(x)|\le\|f\|_\infty$,

$$
\|f\|_1\le(b-a)\|f\|_\infty,
\qquad
\|f\|_2\le\sqrt{b-a}\|f\|_\infty.
$$

So uniform convergence implies both integral-norm convergences. The reverse does not hold generally, as the $x^n$ example in Section 13.3 shows when the target is the zero function.

In empirical regression, the root-mean-square error (RMSE) is a discrete weighted Euclidean norm when the weights are positive. For equally weighted $n$ data,

$$
\operatorname{RMSE}=\frac{\|e\|_2}{\sqrt n}.
$$

Even RMSE near zero does not imply that every individual error is near zero by an identical tolerance; the maximum error can reach $\sqrt n$ times the RMSE.

### 13.7.5 Uniform convergence and exchanging operations

Chapter 11 proved that uniform limits of Riemann-integrable functions on a compact interval are integrable and

$$
\int_a^b f(x)\,dx=\lim_n\int_a^b f_n(x)\,dx.
$$

The integral difference is bounded by $(b-a)\|f_n-f\|_\infty$.

Differentiation requires a stronger condition. For example,

$$
f_n(x)=\frac{\sin(nx)}{n}
$$

converges uniformly to zero on $\mathbb R$, but $f_n'(x)=\cos(nx)$ does not converge to zero even at $x=0$. Uniform approximation of function values alone does not control slopes.

A useful sufficient theorem on a compact interval $[a,b]$ is: if $f_n\in C^1[a,b]$, $f_n(a)$ converges, and $f_n'$ converges uniformly to a function $g$, then $f_n$ converges uniformly to a differentiable limit with derivative $g$. To derive it, write $f_n(x)=f_n(a)+\int_a^x f_n'(t)\,dt$ and take limits using uniform integral bounds. The uniform limit $g$ is continuous, so the fundamental theorem yields the derivative.

This matters in surrogate optimization. A function fit with small value error may still produce unusable gradients unless derivative accuracy is independently controlled.

### 13.7.6 Complete normed spaces

A sequence is Cauchy in a normed space when for every $\varepsilon>0$ there exists $N$ such that $\|x_m-x_n\|<\varepsilon$ for all $m,n\ge N$. A space is complete if every Cauchy sequence converges to an element of the space. A complete normed vector space is called a **Banach space**.

Finite-dimensional normed spaces are complete. Also, $C[a,b]$ with the maximum norm is complete:

- A uniform Cauchy sequence is Cauchy at every fixed point $x$, hence has a pointwise real limit $f(x)$.
- Given $\varepsilon>0$, for sufficiently large $n,m$ the maximum norm difference is at most $\varepsilon/2$. Letting $m\to\infty$ at each point gives $|f_n(x)-f(x)|\le\varepsilon/2$ uniformly.
- Thus convergence is uniform, and the preceding continuity theorem gives $f\in C[a,b]$.

By contrast, $C[0,1]$ under the integral $\ell_1$-type norm is not complete. For an example, choose continuous ramps $g_n$ that equal 0 for $x\le1/2-1/n$, equal 1 for $x\ge1/2+1/n$, and are linear in between ($n\ge3$). Their integral distance from the discontinuous step at $1/2$ tends to zero. They are Cauchy, but cannot converge in integral norm to a continuous function: any such limit would have to be zero on the entire open left half, one on the entire open right half, contradicting continuity at $1/2$.

Completeness is not an automatic property of every normed space. It supplies exactly the existence of limits needed in fixed-point arguments.

---

## 13.8 Fixed points and the Banach contraction theorem

Many mathematical and computational problems have the form

$$
x^*=T(x^*).
$$

The solution is a fixed point of the map $T$. For a root-finding problem $F(x)=0$, one may choose $T(x)=x-\alpha F(x)$ with $\alpha\ne0$ (in matched input/output space). For a model of a dynamic process, an equilibrium may satisfy its update law. In sequential decisions, optimal value can be a fixed point of a Bellman operator.

### 13.8.1 From an equation to an iteration

The existence of a fixed point does not by itself guarantee that iteration

$$
x_{k+1}=T(x_k)
$$

will converge to it.

For $T(x)=2x-1$, the fixed point is 1, but the error obeys $x_{k+1}-1=2(x_k-1)$, which grows from every initial point other than 1.

For $T(x)=1$, every initial point reaches the same fixed point in one step.

For $T(x)=1-x$, the fixed point is $1/2$, but from most initial points the sequence oscillates between two values.

We need conditions on how the map transforms distances.

### 13.8.2 Contractions

A self-map $T:X\to X$ on a metric space $(X,d)$ is a contraction if there exists $q\in[0,1)$ such that

$$
d(Tx,Ty)\le q\,d(x,y)
\quad\text{for all }x,y\in X.
$$

The factor $q$ must work globally on the specified set, not just along one trajectory. The self-map condition is also essential: applying $T$ must stay in the same space.

For differentiable $T$ on a convex subset of $\mathbb R^n$ (with differentiability in a neighborhood), a sufficient condition is $\sup_{x\in X}\|J_T(x)\|\le q<1$. The fundamental theorem along a line segment yields

$$
T(y)-T(x)=\int_0^1J_T(x+t(y-x))(y-x)\,dt,
$$

and taking norms bounds it by $q\|y-x\|$.

A sampled maximum Jacobian norm is not automatically a rigorous supremum.

### 13.8.3 Banach fixed-point theorem

**Theorem.** Let $(X,d)$ be a nonempty complete metric space and $T:X\to X$ a contraction with factor $q<1$. Then:

1. $T$ possesses exactly one fixed point $x^*\in X$.
2. For every initial $x_0\in X$, the sequence $x_{k+1}=T(x_k)$ converges to $x^*$.
3. The errors admit geometric bounds.

**Proof.** By induction,

$$
d(x_{k+1},x_k)\le q^k d(x_1,x_0).
$$

For $m>n$,

$$
d(x_m,x_n)
\le\sum_{k=n}^{m-1}d(x_{k+1},x_k)
\le\frac{q^n}{1-q}d(x_1,x_0).
$$

The right-hand side tends to zero as $n\to\infty$, so $(x_k)$ is Cauchy. Completeness gives $x_k\to x^*\in X$.

Since contractions are Lipschitz and therefore continuous,

$$
T(x^*)=\lim_k T(x_k)=\lim_k x_{k+1}=x^*.
$$

For uniqueness, suppose $y^*=Ty^*$. Then

$$
d(x^*,y^*)\le qd(x^*,y^*).
$$

Since $q<1$, this forces the distance to be zero, so $x^*=y^*$. Taking $m\to\infty$ in the Cauchy tail bound gives the a priori bound below. $\square$

The completeness condition cannot be omitted. On the incomplete space $(0,1)$ with its usual distance, $T(x)=x/2$ maps the space into itself and is a contraction. Its iterates approach zero, which is outside the space. No fixed point belongs to $(0,1)$.

### 13.8.4 A priori and a posteriori error bounds

The theorem gives the **a priori bound**

$$
\boxed{
d(x_k,x^*)\le \frac{q^k}{1-q}\,d(x_1,x_0).
}
$$

It uses the first update and a known contraction factor to plan the iteration count.

A useful **a posteriori bound** uses the current residual:

$$
\boxed{
d(x,x^*)\le\frac{d(x,Tx)}{1-q}.
}
$$

To derive it,

$$
d(x,x^*)\le d(x,Tx)+d(Tx,Tx^*)
\le d(x,Tx)+q d(x,x^*).
$$

Rearrange. For an exact iteration and $k\ge1$,

$$
d(x_k,x^*)\le\frac{q}{1-q}d(x_k,x_{k-1}),
$$

because $d(x_k,Tx_k)\le qd(x_{k-1},x_k)$.

These certificates are upper bounds, not exact errors. Their validity depends on the true contraction factor, the domain and exact mathematical update model. In floating-point implementations, one must also account for arithmetic error when claiming a certified bound.

### 13.8.5 Worked example: cosine iteration

Find a fixed point of $T(x)=\cos x$ on $X=[0,1]$. The map sends $[0,1]$ into $[\cos1,1]\subseteq[0,1]$. Its derivative is $-\sin x$, and on this interval $|\sin x|\le\sin1<1$. Thus Banach's theorem applies with $q=\sin1\approx0.84147$.

Starting at zero:

$$
x_0=0,\quad x_1=1,\quad x_2\approx0.540302,
\quad x_3\approx0.857553.
$$

The actual sequence oscillates around the solution ($x^*\approx0.739085$), but its distance to the fixed point decreases under the contraction guarantee.

With initial difference 1, to guarantee $|x_k-x^*|\le10^{-6}$, it suffices to require $q^k/(1-q)\le10^{-6}$, or

$$
k\ge\frac{\ln(10^{-6}(1-q))}{\ln q}.
$$

The denominator is negative, which reverses the inequality when dividing. The conservative prescribed count may exceed the actual iterations needed. A posteriori bounds allow early termination when the residual becomes sufficiently small.

### 13.8.6 Slow contraction and tolerance

Suppose $q=0.999$ and $d(x,Tx)=10^{-5}$. The certificate is $10^{-5}/0.001=0.01$. If we mistakenly terminate at a step tolerance of $10^{-5}$ while requiring true error $10^{-5}$, we could be three orders of magnitude too loose.

For a known error tolerance $\varepsilon$, a sufficient residual tolerance is $(1-q)\varepsilon$. The weaker the contraction, the more carefully we must choose termination thresholds.

---

## 13.9 Linear iteration, eigenvalues and local nonlinear convergence

### 13.9.1 Affine fixed-point systems

Consider

$$
x_{k+1}=Bx_k+c.
$$

If $I-B$ is invertible, the unique fixed point is $x^*=(I-B)^{-1}c$. Subtracting the fixed-point equation gives

$$
e_{k+1}=Be_k,\qquad e_k=B^k e_0.
$$

If an induced norm satisfies $\|B\|<1$, then $\|e_k\|\le\|B\|^k\|e_0\|$, proving convergence.

The stronger finite-dimensional characterization is

$$
B^k\to0\quad\Longleftrightarrow\quad \rho(B)<1,
$$

where $\rho(B)=\max_i|\lambda_i(B)|$ is the spectral radius (including complex eigenvalues if necessary).

For necessity, apply $B^k$ to an eigenvector. If $|\lambda|\ge1$, $\lambda^k$ cannot tend to zero. For sufficiency, use a Jordan form over the complex numbers. Each block with eigenvalue $\lambda$ has powers whose entries are combinations of terms $\binom{k}{j}\lambda^{k-j}$ for finitely many $j$. These tend to zero when $|\lambda|<1$ (nilpotent zero-eigenvalue blocks vanish eventually). A fixed change of basis preserves convergence.

An induced norm less than one is sufficient for contraction, but a norm larger than one does not necessarily mean the iteration diverges.

### 13.9.2 Transient growth

Take

$$
B=\begin{bmatrix}0.5&10\\0&0.5\end{bmatrix}.
$$

It has spectral radius 0.5 but $\|B\|_\infty=10.5>1$.

For $e_0=(0,1)^T$,

$$
e_k=\begin{bmatrix}10 k(0.5)^{k-1}\\(0.5)^k\end{bmatrix},
\quad k\ge1.
$$

The first step gives $(10,0.5)^T$, dramatically larger than $e_0$. Eventually $e_k\to0$ because exponential decay defeats the linear factor $k$.

The matrix is nonnormal: it does not commute with its transpose. Nonnormal iteration matrices can exhibit transient amplification even with all eigenvalues inside the unit disk. In systems where temporary overload or constraint violation matters, asymptotic convergence is not sufficient as a safety or performance guarantee.

### 13.9.3 Linear system splitting

Solve

$$
Ax=b,\qquad A=D+L+U,
$$

where $D$ is the diagonal, $L$ strictly lower triangular, and $U$ strictly upper triangular. If all diagonal entries are nonzero, Jacobi iteration is

$$
x_{k+1}=D^{-1}(b-(L+U)x_k).
$$

Its iteration matrix is $B=-D^{-1}(L+U)$. If $A$ is strictly row diagonally dominant,

$$
|a_{ii}|>\sum_{j\ne i}|a_{ij}|
$$

for all rows, then $\|B\|_\infty<1$, proving convergence in that norm.

Consider

$$
A=\begin{bmatrix}4&1\\2&3\end{bmatrix},
\quad b=\begin{bmatrix}1\\2\end{bmatrix}.
$$

Then $T(x,y)=((1-y)/4,(2-2x)/3)$, with $\|B\|_\infty=2/3$. The fixed point is $(0.1,0.6)$.

From $(0,0)$, the first iterates are

$$
(0.25,2/3),\quad(1/12,1/2),\quad(1/8,11/18).
$$

Their errors alternate in sign but converge under the contraction guarantee. A posteriori we can stop when the infinity norm of $T(x)-x$ is at most $(1-2/3)\varepsilon$.

Chapter 7 emphasized solving linear systems directly. This approach introduces iterative solvers, whose value is especially apparent for very large sparse matrices. Convergence and cost depend on matrix structure; not every system is a good candidate for Jacobi iteration.

### 13.9.4 Local nonlinear fixed-point convergence

Suppose $T$ is continuously differentiable near a fixed point $x^*$ and $\|J_T(x^*)\|<1$ for a chosen induced norm. By continuity, in a sufficiently small closed norm ball about $x^*$ we have $\|J_T\|\le q<1$.

The line-segment argument bounds $\|T(x)-T(x^*)\|\le q\|x-x^*\|$. Consequently the ball maps into itself. It is complete in finite dimensions, hence every initialization within this ball converges.

The result is local. If $T$ has multiple fixed points globally, separate neighborhoods can converge to different points.

In one dimension, the condition reduces to $|T'(x^*)|<1$. If $|T'(x^*)|>1$, nearby nonidentical points locally move away in distance. If it equals one in magnitude, first-order analysis is inconclusive.

### 13.9.5 Why Newton can be quadratic

For a scalar root $f(x^*)=0$ with $f'(x^*)\ne0$ and $f\in C^2$ nearby, Newton's iteration is

$$
x_{k+1}=x_k-\frac{f(x_k)}{f'(x_k)}.
$$

By Taylor's theorem expanded at $x_k$ toward $x^*$,

$$
0=f(x_k)+f'(x_k)(x^*-x_k)+\frac12 f''(\xi_k)(x^*-x_k)^2.
$$

Rearranging,

$$
x_{k+1}-x^*=\frac{f''(\xi_k)}{2f'(x_k)}(x_k-x^*)^2.
$$

If $|f''|$ is bounded and $|f'|$ bounded away from zero in a sufficiently small neighborhood, there is $C$ with $|e_{k+1}|\le C|e_k|^2$. Choosing a sufficiently small initial error ensures the sequence stays in that neighborhood and converges at least quadratically.

If $f'(x^*)=0$, the argument fails; for $f(x)=x^2$ with $x\ne0$, Newton gives $x_{k+1}=x_k/2$, only linear convergence. This illustrates the cost of neglecting root multiplicity and regularity.

---

## 13.10 Inexact iterations and changing targets

Real implementations introduce error into each update. A simulator may be approximate; a linear solve may be terminated early; finite arithmetic may perturb a result. Sometimes the map itself changes as the environment changes.

### 13.10.1 Bounded update errors

Let $T$ be a contraction on a normed space with factor $q<1$ and fixed point $x^*$. Consider inexact updates

$$
x_{k+1}=T(x_k)+\eta_k,
$$

with all iterates in the region of contraction. Here $\eta_k$ is an additive perturbation. Then

$$
\|x_{k+1}-x^*\|\le q\|x_k-x^*\|+\|\eta_k\|.
$$

Unrolling gives

$$
\boxed{
\|x_k-x^*\|\le q^k\|x_0-x^*\|
+\sum_{j=0}^{k-1}q^{k-1-j}\|\eta_j\|.
}
$$

If $\|\eta_j\|\le\delta$ uniformly, the sum is bounded by $\delta(1-q^k)/(1-q)$, so

$$
\limsup_{k\to\infty}\|x_k-x^*\|\le\frac{\delta}{1-q}.
$$

The sequence need not converge to a point when disturbances persist, but it remains asymptotically within a predictable error neighborhood.

If $\|\eta_j\|\to0$, the right-hand side tends to zero. To prove it, split the weighted sum into finitely many early terms (which decay geometrically) and a tail in which every perturbation is at most $(1-q)\varepsilon$. The latter is bounded by $\varepsilon$. Then send $\varepsilon$ to zero.

### 13.10.2 Approximating the operator itself

Suppose both $T$ and $\widetilde T$ have fixed points $x^*$ and $\widetilde x^*$ in a common metric space, $T$ is a contraction with factor $q$, and

$$
\sup_x d(Tx,\widetilde Tx)\le\delta.
$$

Then

$$
d(x^*,\widetilde x^*)=d(Tx^*,\widetilde T\widetilde x^*)
\le qd(x^*,\widetilde x^*)+\delta
$$

and hence

$$
d(x^*,\widetilde x^*)\le\frac{\delta}{1-q}.
$$

This bound says that a uniform one-step model error can be amplified across the fixed-point computation by $1/(1-q)$. It does not guarantee that $\widetilde T$ has a fixed point: existence must be ensured separately, for example by its own contraction property.

### 13.10.3 A changing fixed point

Let $T_k$ have fixed point $x_k^*$ and assume all maps are contractions with a common factor $q<1$. Define

$$
x_{k+1}=T_k(x_k),\qquad
e_k=\|x_k-x_k^*\|.
$$

If the targets change by $d_k=\|x_{k+1}^*-x_k^*\|$, then

$$
e_{k+1}\le q e_k+d_k.
$$

If $d_k\le D$, then $\limsup e_k\le D/(1-q)$. Adding an update error $\delta$ replaces $D$ by $D+\delta$.

This is a deterministic tracking bound under stipulated assumptions. It does not imply arbitrary nonstationary optimization problems have moving fixed points, or that their maps are contractions.

A numerical example: with target drift bounded by 0.02 per iteration and $q=0.8$, the asymptotic tracking bound is $0.02/0.2=0.1$. With $q=0.98$, it becomes 1. A policy that adapts too slowly can be consistently behind a changing target even when each individual stationary problem would eventually be solved.

### 13.10.4 Example: regularized smoothing of measurements

Suppose a scalar running estimate updates by

$$
x_{k+1}=(1-\alpha)x_k+\alpha y_k,\qquad 0<\alpha\le1.
$$

For a constant observation $y$, the fixed point is $y$ and the contraction factor is $1-\alpha$. Under a changing target $y_k$, the preceding tracking bound applies with $d_k=|y_{k+1}-y_k|$.

Increasing $\alpha$ makes the mathematical response to a shift faster, but can also pass more noise into the estimate. Without a model of the noise, the contraction bound alone cannot determine the best $\alpha$.

This simple update illustrates why the time scale of adaptation is a substantive decision variable, not just an implementation parameter.

---

## 13.11 Bellman operators: convergence in sequential decision systems

This section motivates later volumes by using a small finite decision problem. A full treatment of Markov decision processes belongs to Volume IV.

### 13.11.1 A discounted value equation

Let $S$ be a finite state set. For each state $s$, let $A(s)$ be a nonempty finite set of feasible actions. Let $c(s,a)$ be a bounded real one-step cost, $P(s'|s,a)\ge0$ transition probabilities summing to one, and $0\le\gamma<1$ a discount factor.

A value function $V:S\to\mathbb R$ assigns a cost to every state. Define the Bellman optimality operator

$$
(TV)(s)=\min_{a\in A(s)}
\left[c(s,a)+\gamma\sum_{s'\in S}P(s'|s,a)V(s')\right].
$$

This is a minimization convention. In a reward maximization convention, replace the minimum by maximum and costs by rewards. The contraction proof works in either case.

For finite states the space of all value vectors is a finite-dimensional Banach space under

$$
\|V\|_\infty=\max_s|V(s)|.
$$

### 13.11.2 Deriving the contraction

For finite collections $u_a,v_a$ indexed by a common nonempty set,

$$
|\min_a u_a-\min_a v_a|\le\max_a|u_a-v_a|.
$$

To prove one direction, let $a_v$ minimize $v$. Then $\min_a u_a-\min_a v_a\le u_{a_v}-v_{a_v}\le\max_a|u_a-v_a|$. Reverse the roles for the opposite difference.

Applying this inequality,

$$
\begin{aligned}
|(TV)(s)-(TW)(s)|
&\le\gamma\max_{a\in A(s)}
\left|\sum_{s'}P(s'|s,a)(V(s')-W(s'))\right|\\
&\le\gamma\|V-W\|_\infty.
\end{aligned}
$$

The second line uses nonnegativity of probabilities and their sum of one. Maximizing across $s$ gives

$$
\boxed{\|TV-TW\|_\infty\le\gamma\|V-W\|_\infty.}
$$

By Banach's theorem, $T$ has a unique fixed point and value iteration $V_{k+1}=TV_k$ converges from every initial vector. Identifying this fixed point with the optimal infinite-horizon discounted cost can be established using the optimality principle and bounded costs; the complete decision-theoretic development is deferred.

A computable Bellman residual yields

$$
\|V-V^*\|_\infty\le
\frac{\|TV-V\|_\infty}{1-\gamma}.
$$

If $\gamma=0.99$, a residual of $0.01$ gives a value error certificate of at most 1. For $\gamma=1$ this argument does not supply contraction or a discounted infinite-horizon solution; other assumptions and methods are necessary.

### 13.11.3 Small worked example

Use two states $S=\{0,1\}$, interpreted as low and high synthetic pressure. State 0 has two actions: stay at state 0 with cost 1, or move deterministically to state 1 with cost 0. State 1 has two actions: stay at state 1 with cost 3, or move to state 0 with cost 2. Take $\gamma=0.5$.

Then

$$
(TV)_0=\min(1+0.5V_0,\,0.5V_1),
$$

$$
(TV)_1=\min(3+0.5V_1,\,2+0.5V_0).
$$

Starting with $V^{(0)}=(0,0)$:

| Iteration | $V_0$ | $V_1$ |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | 0 | 2 |
| 2 | 1 | 2 |
| 3 | 1 | 2.5 |
| 4 | 1.25 | 2.5 |
| 5 | 1.25 | 2.625 |

The fixed point is $(4/3,8/3)$. Verify:

$$
\min(1+2/3,4/3)=4/3,\quad
\min(3+4/3,2+2/3)=8/3.
$$

The minimizing actions at this fixed point alternate states. This conclusion applies only to the completely specified toy problem, not to memory-pressure policy selection in an actual inference system.

At iteration 5, the residual is $\|(1.3125,2.625)-(1.25,2.625)\|_\infty=0.0625$. The error certificate is $0.0625/(1-0.5)=0.125$. The actual maximum error is $1/12\approx0.08333$, consistent with the certificate.

### 13.11.4 Approximate value iteration

In a large state space we may store an approximate value $\widehat V$ using a finite set of basis functions or features. An approximate update has the form $\widehat V_{k+1}=T\widehat V_k+\eta_k$. If the uniform error $\|\eta_k\|_\infty\le\delta$ can be guaranteed, Section 13.10 gives an asymptotic error bound of $\delta/(1-\gamma)$.

However, arbitrary projection or function-approximation operations do not preserve contraction in a chosen norm. For example, orthogonal projection in an integral or Euclidean norm need not be non-expansive in the maximum norm. Convergence of finite tabular value iteration cannot be transferred without checking the properties of the approximate operator.

This is a central mathematical issue in adaptive and approximate dynamic programming. We will revisit it after developing probability and sequential decisions.

---

## 13.12 Function approximation: choosing a representation

A function $f$ may be too costly to evaluate repeatedly or too complex to store. Instead of retaining its full representation, choose a family $S$ of simpler functions and find $p\in S$ that approximates $f$.

### 13.12.1 Approximation as an optimization problem

For a normed function space, define

$$
E_S(f)=\inf_{p\in S}\|f-p\|.
$$

If some $p^*\in S$ attains the infimum, it is a best approximation in that norm. Both the family $S$ and the choice of norm matter.

For a polynomial of degree at most $n$, write

$$
p(x)=\sum_{j=0}^{n}a_jx^j.
$$

The unknown coefficients form a finite vector. Depending on whether the error criterion is $\ell_2$, least absolute deviations or a uniform bound, fitting the same polynomial family leads to different optimization problems.

The family might also consist of piecewise polynomials, trigonometric polynomials, low-rank operators, or nonlinear models. Representation size, evaluation cost, regularity and error bounds are competing requirements.

### 13.12.2 Exact representation and approximation

A polynomial of degree at most $n$ can be represented exactly by its $n+1$ coefficients in mathematical real arithmetic. Given $n+1$ distinct nodes and exact function values at those nodes, it can be reconstructed uniquely by interpolation.

For a general function, finite samples are not enough to determine its exact values everywhere. Given a polynomial interpolant $p$ at nodes $x_0,\ldots,x_n$, every function

$$
f(x)=p(x)+g(x)\prod_{j=0}^n(x-x_j)
$$

has the same node values for arbitrary continuous $g$. Without assumptions on the unknown function, there is no unique continuation between samples.

Moreover, exact mathematical coefficients may be irrational or require unlimited precision. Numerical evaluation may introduce errors even when the representation family can express the target exactly.

### 13.12.3 Approximation spaces and projections

A linear approximation space $S=\operatorname{span}\{\phi_1,\ldots,\phi_m\}$ contains linear combinations of basis functions. For an inner-product space, an orthogonal projection $p\in S$ of $f$ satisfies

$$
\langle f-p,\phi_j\rangle=0
\quad\text{for }j=1,\ldots,m.
$$

This condition gives best approximation in the associated norm. Indeed, for every $q\in S$, $p-q\in S$, and orthogonality yields

$$
\|f-q\|^2=\|(f-p)+(p-q)\|^2
=\|f-p\|^2+\|p-q\|^2\ge\|f-p\|^2.
$$

If the basis is linearly independent, the Gram matrix $G_{ij}=\langle\phi_j,\phi_i\rangle$ is positive definite. The orthogonality conditions become

$$
Ga=b,\qquad b_i=\langle f,\phi_i\rangle.
$$

This provides a linear system for fitting the coefficients. A poorly conditioned basis can still make the numerical computation difficult, even when the approximating space is appropriate.

### 13.12.4 Worked example: best constant approximation

Approximate $f(x)=x^2$ on $[0,1]$ by a constant $c$.

For squared integral error,

$$
E(c)^2=\int_0^1(x^2-c)^2dx
=\frac15-\frac{2c}3+c^2.
$$

Differentiating, the unique minimizer is $c_2=1/3$. Equivalently the residual must be orthogonal to the constant function 1.

For uniform error,

$$
\|x^2-c\|_\infty=\max(|c|,|1-c|).
$$

The optimum is $c_\infty=1/2$, with worst error $1/2$. The mean-square optimum $1/3$ has worst error $2/3$.

Different norms produce different approximations even in the simplest possible model family.

---

## 13.13 Polynomial interpolation

Interpolation constructs a function that matches given node values. It is appropriate when samples are considered exact (or when matching them is an explicit requirement), but is not interchangeable with model fitting in noisy data.

### 13.13.1 Existence and uniqueness

Given $n+1$ distinct real nodes $x_0,\ldots,x_n$ and values $y_0,\ldots,y_n$, there exists a unique polynomial of degree at most $n$ satisfying

$$
p(x_i)=y_i\qquad i=0,\ldots,n.
$$

Construct the **Lagrange basis**

$$
\ell_i(x)=\prod_{\substack{0\le j\le n\\j\ne i}}
\frac{x-x_j}{x_i-x_j}.
$$

All denominators are nonzero because the nodes are distinct. At $x_i$, every factor equals one. At any other node, a numerator vanishes. Thus

$$
\ell_i(x_j)=
\begin{cases}
1,&i=j,\\0,&i\ne j.
\end{cases}
$$

The interpolant is

$$
\boxed{p(x)=\sum_{i=0}^n y_i\ell_i(x).}
$$

Uniqueness: if $p$ and $q$ both work, the polynomial $p-q$ has degree at most $n$ and at least $n+1$ distinct roots. A nonzero polynomial of degree at most $n$ cannot have more than $n$ roots, so $p=q$.

### 13.13.2 Worked example

Use samples $(0,1)$, $(1,3)$, $(2,9)$. The basis is

$$
\ell_0(x)=\frac{(x-1)(x-2)}{2},
\qquad
\ell_1(x)=-x(x-2),
\qquad
\ell_2(x)=\frac{x(x-1)}{2}.
$$

Therefore

$$
p(x)=\frac{(x-1)(x-2)}2-3x(x-2)+\frac92 x(x-1).
$$

Expanding yields $p(x)=2x^2+1$. For example, $p(1.5)=5.5$. The given data determine this degree-two polynomial, but do not guarantee that the unknown underlying physical function equals it.

### 13.13.3 Newton form and divided differences

An alternative representation is

$$
p_n(x)=d_0+d_1(x-x_0)+d_2(x-x_0)(x-x_1)+\cdots+
d_n\prod_{j=0}^{n-1}(x-x_j).
$$

Define divided differences recursively:

$$
f[x_i]=y_i,
\qquad
f[x_i,\ldots,x_j]=
\frac{f[x_{i+1},\ldots,x_j]-f[x_i,\ldots,x_{j-1}]}{x_j-x_i}.
$$

The coefficients are $d_k=f[x_0,\ldots,x_k]$. For the previous samples,

$$
f[0]=1,\quad f[0,1]=2,\quad f[1,2]=6,\quad
f[0,1,2]=(6-2)/(2-0)=2.
$$

Hence $p(x)=1+2x+2x(x-1)=1+2x^2$.

Newton form admits incremental construction: adding a new node introduces one additional product term that vanishes at every old node. It also supports nested evaluation, analogous to Horner's method. Both Newton and Lagrange forms represent the same exact polynomial, but may behave differently in finite precision.

### 13.13.4 Barycentric evaluation

Direct Lagrange evaluation costs $O(n^2)$ arithmetic per query. A widely useful equivalent form precomputes weights

$$
w_i=\frac1{\prod_{j\ne i}(x_i-x_j)}
$$

and evaluates

$$
p(x)=
\frac{\displaystyle\sum_i\frac{w_i y_i}{x-x_i}}
{\displaystyle\sum_i\frac{w_i}{x-x_i}}\qquad(x\ne x_i).
$$

At a node, return the specified $y_i$ directly to avoid division by zero.

To derive the formula, let $\omega(x)=\prod_j(x-x_j)$. Then $\ell_i(x)=\omega(x)w_i/(x-x_i)$. Since $\sum_i\ell_i(x)=1$ by uniqueness of the interpolant of the constant function, $\omega(x)\sum_iw_i/(x-x_i)=1$. Substituting this identity gives the quotient.

After $O(n^2)$ naïve weight preparation, evaluation costs $O(n)$ per query. Weight scaling and special node formulas are often used in practical implementations; the elementary implementation in our laboratory is suited only to moderate $n$ and well-scaled nodes.

---

## 13.14 Interpolation error, stability and node selection

### 13.14.1 Deriving the classical error formula

Let $f\in C^{n+1}[a,b]$, with $n+1$ distinct nodes inside $[a,b]$ and degree-$n$ interpolant $p$. For every $x\in[a,b]$ that is not a node, there exists some $\xi$ in the interval spanning the nodes and $x$ such that

$$
\boxed{
f(x)-p(x)=\frac{f^{(n+1)}(\xi)}{(n+1)!}
\prod_{j=0}^n(x-x_j).
}
$$

**Proof.** Fix a non-node $x$ and define $\omega(t)=\prod_j(t-x_j)$ and $K=(f(x)-p(x))/\omega(x)$. Construct

$$
g(t)=f(t)-p(t)-K\omega(t).
$$

The function $g$ vanishes at every node and at $x$, for $n+2$ distinct zeros. Repeated application of Rolle's theorem gives $g^{(n+1)}(\xi)=0$ between the extreme points. The $(n+1)$st derivative of $p$ is zero, and that of monic polynomial $\omega$ is $(n+1)!$. Therefore $f^{(n+1)}(\xi)-K(n+1)!=0$. Rearranging proves the formula. At nodes the error is zero by definition. $\square$

If $\max|f^{(n+1)}|\le M_{n+1}$, the absolute error is bounded by

$$
\|f-p\|_\infty
\le\frac{M_{n+1}}{(n+1)!}\|\omega\|_\infty.
$$

The bound separates target smoothness from the node placement.

### 13.14.2 Noise amplification

Suppose the measured node values change by $\delta_i$. By linearity of interpolation, the perturbation in the interpolant is

$$
\Delta p(x)=\sum_i\delta_i\ell_i(x).
$$

Thus

$$
|\Delta p(x)|\le\max_i|\delta_i|\sum_i|\ell_i(x)|.
$$

Define the Lebesgue constant on $[a,b]$ by

$$
\Lambda_n=\max_{x\in[a,b]}\sum_i|\ell_i(x)|.
$$

It bounds the amplification of node data error into uniform interpolant error. It also bounds the interpolation operator $I_n$ in the maximum norm: $\|I_n f\|_\infty\le\Lambda_n\|f\|_\infty$.

For any polynomial $q$ of degree at most $n$, $I_nq=q$. Consequently,

$$
\|f-I_nf\|_\infty
\le\|f-q\|_\infty+\|I_n(f-q)\|_\infty
\le(1+\Lambda_n)\|f-q\|_\infty.
$$

Taking the infimum over $q$ yields

$$
\|f-I_nf\|_\infty\le(1+\Lambda_n)E_{\mathcal P_n}(f).
$$

This links approximation power to numerical conditioning. Even if an excellent polynomial exists, a poorly chosen interpolation rule can produce a bad one.

### 13.14.3 Runge phenomenon and Chebyshev nodes

Increasing polynomial degree does not guarantee that equispaced-node interpolation converges uniformly. A classical example is the smooth function

$$
f(x)=\frac1{1+25x^2},\qquad x\in[-1,1].
$$

High-degree equispaced interpolation can exhibit pronounced oscillations near the endpoints.

Chebyshev nodes place more samples near the interval edges. One common choice for $n+1$ nodes is

$$
x_j=\cos\left(\frac{(2j+1)\pi}{2(n+1)}\right),\qquad j=0,\ldots,n.
$$

They are roots of the Chebyshev polynomial $T_{n+1}$, defined by $T_m(\cos\theta)=\cos(m\theta)$. The polynomial $T_m$ has leading coefficient $2^{m-1}$ for $m\ge1$, as follows by induction from $T_{m+1}=2xT_m-T_{m-1}$ with $T_0=1,T_1=x$.

Since $|T_m(x)|\le1$ on $[-1,1]$, the monic node product for these roots is $2^{-n}T_{n+1}(x)$, giving $\|\omega\|_\infty=2^{-n}$. The monic Chebyshev polynomial minimizes the maximum norm among monic polynomials of that degree: if another had smaller maximum magnitude, its difference from the Chebyshev polynomial would have alternating signs at the latter's $n+2$ extrema, forcing at least $n+1$ roots despite degree at most $n$. Thus these nodes minimize the worst node-product factor in the classical smooth-function error bound.

This argument concerns the node product, not a guarantee that interpolation always provides the exact minimax approximation or that all functions have small high derivatives.

For arbitrary intervals use the affine node transformation

$$
x=\frac{a+b}{2}+\frac{b-a}{2}t,\qquad t\in[-1,1].
$$

The laboratory compares equispaced and Chebyshev interpolation on Runge's function. We evaluate both on a fine finite grid, explicitly distinguishing observed grid error from a rigorous continuous supremum.

### 13.14.4 Global versus local approximation

A global high-degree polynomial uses all nodes to determine every predicted value. Adding a sample can change the entire approximation.

A piecewise method instead uses low-degree approximations on smaller intervals. It often handles rapidly varying functions better, supports local refinement and avoids some global oscillation issues.

The tradeoff is that smoothness across interval boundaries must be managed. Piecewise linear interpolation is continuous but its slope can jump at nodes; cubic splines can supply more derivative continuity with additional construction and boundary conditions.

---

## 13.15 Piecewise approximation and a constructive density theorem

### 13.15.1 Piecewise linear interpolation

Let $a=x_0<x_1<\cdots<x_n=b$. On $[x_i,x_{i+1}]$, define

$$
p(x)=f(x_i)+\frac{f(x_{i+1})-f(x_i)}{x_{i+1}-x_i}(x-x_i).
$$

This line reproduces both endpoint values. Neighboring pieces meet at the shared nodes; the global interpolant is continuous.

For $f\in C^2[a,b]$, the two-node error formula gives

$$
f(x)-p(x)=\frac{f''(\xi)}2(x-x_i)(x-x_{i+1}).
$$

With subinterval length $h_i$, the magnitude of the product is at most $h_i^2/4$ (attained at the midpoint). Thus if $\max|f''|\le M_2$,

$$
\boxed{
\|f-p\|_\infty\le\frac{M_2}{8}h_{\max}^2,
\quad h_{\max}=\max_i h_i.
}
$$

High-curvature regions benefit from smaller panels. For a locally valid bound $M_{2,i}$, choosing $h_i$ such that $M_{2,i}h_i^2/8\le\varepsilon$ controls each local interpolation error.

### 13.15.2 Example: a lookup table for exponential

Approximate $e^x$ on $[0,1]$ with a piecewise linear table using $n$ equal subintervals. The second derivative is $e^x\le e$, so

$$
\|e^x-p(x)\|_\infty\le\frac{e}{8n^2}.
$$

To guarantee interpolation error at most $10^{-4}$ in exact arithmetic, choose

$$
n\ge\sqrt{\frac{e}{8\cdot10^{-4}}}\approx58.29.
$$

Thus $n=59$ subintervals and 60 node values suffice under the theorem. We could use 64 subintervals for convenient indexing in a computing system; the conservative bound would be even smaller. The result is only the interpolation contribution, not finite-precision table or arithmetic error.

If every stored node value has absolute error at most $\delta$, piecewise linear interpolation introduces at most $\delta$ more value error from these stored data because its two basis weights are nonnegative and sum to one. Additional rounding during evaluation must still be considered.

### 13.15.3 Existence of uniformly good polynomial approximations

The Weierstrass approximation theorem states: for every continuous $f$ on a compact interval $[a,b]$ and $\varepsilon>0$, there is a polynomial $p$ such that $\|f-p\|_\infty<\varepsilon$.

This is an existence theorem. It does not claim that a chosen interpolation method converges, that a low polynomial degree suffices, or that the coefficients are well conditioned.

A constructive proof uses **Bernstein polynomials**. On $[0,1]$, set

$$
B_n f(x)=\sum_{k=0}^n f(k/n)\binom nk x^k(1-x)^{n-k}.
$$

Let the nonnegative weights be $w_{n,k}(x)=\binom nk x^k(1-x)^{n-k}$. From the binomial theorem they sum to 1. Their first and second centered moments satisfy

$$
\sum_k w_{n,k}(x)(k/n)=x,\qquad
\sum_k w_{n,k}(x)(k/n-x)^2=\frac{x(1-x)}n.
$$

These identities follow by differentiating the binomial expansion in an auxiliary variable, or by using the identities $k\binom nk=n\binom{n-1}{k-1}$ and $k(k-1)\binom nk=n(n-1)\binom{n-2}{k-2}$.

Because $f$ is continuous on a compact interval it is bounded by some $M$ and uniformly continuous. Given $\varepsilon>0$, choose $\delta>0$ so that $|f(u)-f(v)|<\varepsilon/2$ whenever $|u-v|<\delta$. Split the approximation error:

$$
|B_n f(x)-f(x)|
\le\sum_k w_{n,k}(x)|f(k/n)-f(x)|.
$$

The terms with $|k/n-x|<\delta$ contribute at most $\varepsilon/2$. For the remaining terms,

$$
\sum_{|k/n-x|\ge\delta}w_{n,k}(x)
\le\frac1{\delta^2}\sum_k w_{n,k}(x)(k/n-x)^2
\le\frac1{4n\delta^2}.
$$

Since each difference is at most $2M$, the total error is at most $\varepsilon/2+M/(2n\delta^2)$. Choose sufficiently large $n$ to make the second term less than $\varepsilon/2$. This proves uniform convergence and hence the approximation theorem on $[0,1]$. Rescaling extends it to any nondegenerate compact interval.

Bernstein approximation is not generally interpolation at interior nodes. It uses the sampled values in nonnegative polynomial weights. Its positivity helps control amplification: an error bound of $\delta$ at every node causes uniform output error at most $\delta$. It may converge slowly compared with specialized methods for smooth functions; the existence and stability insights are its purpose here.

---

## 13.16 Regression, low-rank approximation and practical error budgets

### 13.16.1 Interpolation versus regression

Suppose observational data are noisy:

$$
y_i=f(x_i)+\varepsilon_i.
$$

Exact interpolation reproduces every $y_i$, including the noise. This may describe the observations without accurately approximating the underlying response.

Regression instead chooses a function $p_\theta$ from a model family by minimizing a discrepancy criterion, commonly

$$
\min_{\theta}\sum_{i=1}^m (p_\theta(x_i)-y_i)^2.
$$

If $p_\theta=\sum_{j=1}^n\theta_j\phi_j(x)$, define the matrix $A\in\mathbb R^{m\times n}$ by $A_{ij}=\phi_j(x_i)$ and vector $y$ of observations. The loss is $\|A\theta-y\|_2^2$.

From Chapter 12, stationarity gives the normal equations

$$
A^TA\theta=A^Ty.
$$

This characterizes least-squares solutions because the quadratic is convex. If $A$ has full column rank, the solution is unique. In finite-precision computation, QR factorization or SVD is typically preferable to explicitly forming and solving normal equations when conditioning is a concern: $\kappa_2(A^TA)=\kappa_2(A)^2$ for full column-rank $A$.

**Example.** Fit $p(x)=a+bx$ to $(0,1),(1,2),(2,5)$. The matrix and right-hand side for the normal equations are

$$
\begin{bmatrix}3&3\\3&5\end{bmatrix}
\begin{bmatrix}a\\b\end{bmatrix}
=\begin{bmatrix}8\\12\end{bmatrix}.
$$

Solving gives $a=2/3$ and $b=2$. Predictions are $(2/3,8/3,14/3)$. The residual prediction minus observation is $(-1/3,2/3,-1/3)$; its squared magnitude sums to $2/3$. Neither the constant nor the linear basis has any inner product with the residual (the corresponding discrete dot products are zero).

A quadratic interpolant can fit all three samples exactly, but we cannot infer from zero training error alone which representation predicts unseen data more accurately.

### 13.16.2 Regularization and model error

A common penalized objective is

$$
\min_\theta \|A\theta-y\|_2^2+\lambda\|\theta\|_2^2,\qquad\lambda>0.
$$

The stationary equation is $(A^TA+\lambda I)\theta=A^Ty$. The coefficient matrix is positive definite even when $A$ lacks full column rank, because $v^T(A^TA+\lambda I)v=\|Av\|^2+\lambda\|v\|^2>0$ for nonzero $v$.

Regularization changes the target optimization problem. It is not merely a numerical trick that leaves the original answer unchanged. It can reduce sensitivity or complexity but introduces a bias relative to unregularized least squares. The choice of parameter involves the data model and objective and will be treated more fully later.

### 13.16.3 Low-rank matrix approximation

Let $A$ have singular value decomposition

$$
A=\sum_{i=1}^r\sigma_i u_i v_i^T,\qquad
\sigma_1\ge\cdots\ge\sigma_r>0.
$$

The truncated approximation

$$
A_k=\sum_{i=1}^k\sigma_i u_i v_i^T,\quad 0\le k<r
$$

has rank at most $k$. Orthogonality of singular vectors gives the exact errors

$$
\|A-A_k\|_2=\sigma_{k+1},
\qquad
\|A-A_k\|_F=\sqrt{\sum_{i=k+1}^r\sigma_i^2}.
$$

The Eckart–Young–Mirsky theorem states that this truncation attains the best rank-at-most-$k$ approximation in both of these norms. We state the theorem rather than prove its optimality part here; the displayed error formulas follow directly from the remaining singular components.

For a matrix with singular values $(10,3,0.5,0.1)$, rank-two truncation has operator error $0.5$ and Frobenius error $\sqrt{0.26}\approx0.5099$. Storing factors costs $O(k(m+n))$ rather than $O(mn)$ numbers; multiplying by the low-rank factors takes a corresponding number of operations. Actual speedups depend on structure, memory access and hardware.

This example is relevant to compression, model surrogates and efficient computing. The singular-value tail provides a mathematical compression certificate, not a guarantee about end-to-end prediction accuracy on a downstream task.

### 13.16.4 Choosing an approximation strategy

| Problem structure | Candidate approach | Key consideration |
|---|---|---|
| Smooth function near one point | Taylor approximation | Derivative bounds and local validity |
| Exact low-degree polynomial samples | Interpolation | Distinct nodes and numerical stability |
| Smooth lookup function over an interval | Chebyshev or piecewise interpolation | Node placement, tolerance and cost |
| Noisy observations | Regression or regularization | Generalization, scaling and uncertainty |
| Large operator with rapidly decaying singular values | Low-rank approximation | Tail errors in chosen norm |
| Large repeated fixed-point computation | Approximate iterative map | Contraction, projection and error amplification |
| Nonsmooth function | Local or piecewise representation | Breakpoints and derivative behavior |

A higher-order or larger model is not always superior: computational overhead, noise amplification, overfitting and poor conditioning can outweigh approximation potential. The correct approximation problem includes a fidelity requirement and an execution constraint.

---

## 13.17 Case study: a bounded-error runtime cost surrogate

Consider a fictional service with a normalized workload intensity $x\in[0,1]$. We compare two policies using synthetic cost functions:

$$
C_A(x)=10+4x+x^2,\qquad
C_B(x)=11+x+2x^2.
$$

Costs are in arbitrary normalized cost units. These curves are instructional, not measurements of an existing runtime.

### 13.17.1 Exact switching boundary

The difference is

$$
D(x)=C_A(x)-C_B(x)=-1+3x-x^2.
$$

For minimization, A is preferred for $D(x)<0$, B for $D(x)>0$, and they tie when $D(x)=0$.

The roots are $(3\pm\sqrt5)/2$. Only

$$
x^*=\frac{3-\sqrt5}{2}\approx0.381966
$$

belongs to $[0,1]$. At low intensity A is cheaper; after this threshold B is cheaper.

### 13.17.2 Approximation using sampled costs

Suppose we store each cost at nodes $0,0.25,0.5,0.75,1$ and evaluate intermediate points with linear interpolation. We know $|C_A''|=2$, $|C_B''|=4$. With $h=1/4$,

$$
\|C_A-\widehat C_A\|_\infty\le 2h^2/8=0.015625,
$$

$$
\|C_B-\widehat C_B\|_\infty\le 4h^2/8=0.03125.
$$

Consequently the difference approximation obeys

$$
\|D-\widehat D\|_\infty\le0.046875.
$$

This generic bound adds the two error magnitudes. Because the difference itself is a quadratic with $|D''|=2$ and both policies use the same linear interpolation grid, linearity gives the sharper bound $\|D-\widehat D\|_\infty\le0.015625$.

The interpolated difference on $[0.25,0.5]$ uses values $D(0.25)=-0.3125$ and $D(0.5)=0.25$. Its zero is

$$
\widehat x=0.25+0.25\frac{0.3125}{0.5625}
=\frac7{18}\approx0.388889,
$$

which differs from the exact boundary by about 0.00692.

### 13.17.3 From value error to threshold error

On $[0,1]$, $D'(x)=3-2x\ge1$. Since $D(x^*)=0$ and $\widehat D(\widehat x)=0$, we have $|D(\widehat x)|\le0.015625$. By the mean value theorem,

$$
|D(\widehat x)-D(x^*)|\ge|\widehat x-x^*|.
$$

Hence $|\widehat x-x^*|\le0.015625$. The lower derivative bound is critical. A nearly flat cost difference can have a very uncertain switching threshold even when value errors are small.

### 13.17.4 A robust decision rule

Suppose we have a valid uniform difference-error bound $\eta$. If $\widehat D(x)>\eta$, then $D(x)>0$, so B is cheaper. If $\widehat D(x)<-\eta$, A is cheaper. For $|\widehat D(x)|\le\eta$, the approximation alone does not certify either policy as strictly better.

This suggests a deliberate uncertainty band around the switching boundary. A system might retain the current action, gather more evidence, or refine the model when inside the band, according to its actual objectives and constraints. It is not mathematically justified to treat every tiny predicted advantage as a reliable difference.

If an actual policy change incurs cost, the comparison must also account for its switching cost and the horizon over which benefits accumulate. Our static example omits those quantities and is not an optimal switching policy.

### 13.17.5 A general finite-action guarantee

For a finite feasible action set $A$, assume each action cost $C(a)$ is approximated with uniform absolute error at most $\varepsilon$:

$$
|\widehat C(a)-C(a)|\le\varepsilon.
$$

Let $\widehat a$ minimize the approximate costs and $a^*$ minimize the true costs. Then

$$
C(\widehat a)
\le\widehat C(\widehat a)+\varepsilon
\le\widehat C(a^*)+\varepsilon
\le C(a^*)+2\varepsilon.
$$

Thus the true one-step suboptimality is at most $2\varepsilon$. If the gap between the best and second-best true actions exceeds $2\varepsilon$, the minimizing action is preserved.

This guarantee addresses cost approximation on a shared feasible action set. It does not allow approximate feasibility constraints to be ignored, and it does not automatically control future costs following a sequence of such actions.

---

## 13.18 Computational laboratory — tested approximation kernels

Every Python block below is standalone. These experiments validate mathematical relationships and illustrate numerical limitations. They require only the Python standard library.

### 13.18.1 Norm-based linear fixed-point solver

Implement the Jacobi example from Section 13.9 and terminate according to a contraction-derived bound rather than comparing successive values to an arbitrary tolerance.

~~~python
from math import isfinite
from random import Random

def norm_inf(x):
    return max(map(abs, x), default=0.0)

def sub(x, y):
    if len(x) != len(y):
        raise ValueError("dimension mismatch")
    return tuple(a-b for a,b in zip(x,y))

def matvec(A, x):
    if any(len(row) != len(x) for row in A):
        raise ValueError("dimension mismatch")
    return tuple(sum(a*b for a,b in zip(row,x)) for row in A)

def matrix_inf(A):
    return max((sum(map(abs,row)) for row in A), default=0.0)

def solve_fixed(T, x0, q, tol=1e-10, max_iter=10000):
    if not 0 <= q < 1 or not isfinite(tol) or tol <= 0:
        raise ValueError("invalid contraction certificate or tolerance")
    x = tuple(x0)
    if not x or not all(map(isfinite,x)):
        raise ValueError("invalid initial point")
    for k in range(max_iter+1):
        tx = tuple(T(x))
        if len(tx) != len(x) or not all(map(isfinite,tx)):
            raise ArithmeticError("invalid update")
        residual = norm_inf(sub(tx,x))
        bound = residual/(1-q)
        if bound <= tol:
            return x, k, bound
        if k == max_iter:
            break
        x = tx
    raise RuntimeError("iteration budget exhausted")

B = ((0.,-0.25),(-2/3,0.))
c = (0.25,2/3)
reference = (0.1,0.6)

def T(x):
    return tuple(a+b for a,b in zip(matvec(B,x),c))

q = matrix_inf(B)
result, steps, bound = solve_fixed(T, (0.,0.), q)
actual = norm_inf(sub(result,reference))
print("Jacobi", result, steps, "bound", bound, "actual", actual)
assert actual <= bound+1e-14
assert bound <= 1e-10

rng = Random(2027)
for _ in range(200):
    # Random affine contractions, chosen fixed points and query points.
    B0 = tuple(tuple(rng.uniform(-0.2,0.2) for _ in range(3))
               for _ in range(3))
    q0 = matrix_inf(B0)
    star = tuple(rng.uniform(-2,2) for _ in range(3))
    c0 = sub(star,matvec(B0,star))
    x = tuple(rng.uniform(-3,3) for _ in range(3))
    tx = tuple(a+b for a,b in zip(matvec(B0,x),c0))
    assert norm_inf(sub(x,star)) <= norm_inf(sub(tx,x))/(1-q0)+1e-12
print("200 randomized residual-certificate trials passed")

try:
    solve_fixed(T, (0.,0.), q, tol=1e-20, max_iter=1)
except RuntimeError:
    print("Budget exhaustion correctly reported")
else:
    raise AssertionError("expected exhausted budget")
~~~

The solver does not establish that an arbitrary supplied $q$ is valid; the caller must prove or certify it. Here the maximum row sum provides a mathematical contraction bound for the specified affine map. Floating-point results use a small allowance in test assertions to accommodate rounding.

### 13.18.2 Estimate order and extrapolate

Compare central finite-difference approximation of the sine derivative at zero with Richardson extrapolation. The analytical reference is 1.

~~~python
from math import sin, log2

def diff(h):
    return sin(h)/h

def extended(h):
    return (4*diff(h/2)-diff(h))/3

previous_base = None
previous_ext = None
for k in range(7):
    h = 0.5 / 2**k
    base_error = abs(diff(h)-1)
    ext_error = abs(extended(h)-1)
    p = None if previous_base is None or base_error == 0 else log2(previous_base/base_error)
    pe = None if previous_ext is None or ext_error == 0 else log2(previous_ext/ext_error)
    print(f"h={h:.6f} base={base_error:.3e} extrap={ext_error:.3e}",
          f"orders=({p},{pe})")
    assert ext_error < base_error
    previous_base, previous_ext = base_error, ext_error

assert 1.99 < log2(abs(diff(0.02)-1)/abs(diff(0.01)-1)) < 2.01
assert 3.9 < log2(abs(extended(0.1)-1)/abs(extended(0.05)-1)) < 4.1
~~~

On sufficiently fine grids, the observed orders approach two and four. At extremely small $h$, floating-point cancellation may invalidate the measured ratio or produce zero observed error. A program should not interpret a single exactly rounded result as proof of arbitrary precision.

### 13.18.3 Barycentric interpolation and node comparison

The implementation below rejects duplicate nodes and non-finite values. It precomputes weights by products, appropriate for the modest degree of this experiment, not arbitrary high degree or extreme node scales.

~~~python
from math import cos, pi, fsum, isfinite, prod
from random import Random

def interpolate(nodes, values):
    nodes = tuple(nodes)
    values = tuple(values)
    if not nodes or len(nodes) != len(values):
        raise ValueError("node/value size mismatch")
    if not all(map(isfinite,nodes+values)):
        raise ValueError("non-finite inputs")
    if len(set(nodes)) != len(nodes):
        raise ValueError("duplicate interpolation nodes")

    weights = []
    for i, x in enumerate(nodes):
        d = prod(x-y for j,y in enumerate(nodes) if j != i)
        if d == 0 or not isfinite(d):
            raise ArithmeticError("unrepresentable weight denominator")
        w = 1/d
        if not isfinite(w) or w == 0:
            raise ArithmeticError("unrepresentable weight")
        weights.append(w)
    scale = max(map(abs,weights))
    weights = tuple(w/scale for w in weights)
    if any(w == 0 for w in weights):
        raise ArithmeticError("weight scaling underflow")

    def at(x):
        if not isfinite(x):
            raise ValueError("non-finite query")
        for i,node in enumerate(nodes):
            if x == node:
                return values[i]
        terms = tuple(w/(x-node) for w,node in zip(weights,nodes))
        den = fsum(terms)
        if den == 0 or not isfinite(den):
            raise ArithmeticError("unstable evaluation")
        return fsum(t*y for t,y in zip(terms,values))/den

    return at

p = interpolate((0.,1.,2.),(1.,3.,9.))
assert abs(p(1.5)-5.5) < 1e-12

rng = Random(2027)
for _ in range(200):
    coeff = [rng.uniform(-2,2) for _ in range(4)]
    def cubic(x):
        return sum(c*x**k for k,c in enumerate(coeff))
    nodes = (-1.,-0.2,0.4,1.)
    p = interpolate(nodes,tuple(cubic(x) for x in nodes))
    x = rng.uniform(-1,1)
    assert abs(p(x)-cubic(x)) < 1e-11
print("200 polynomial reproduction trials passed")

def runge(x):
    return 1/(1+25*x*x)

grid = tuple(-1+2*i/2000 for i in range(2001))
for degree in (4,8,12,16,20):
    equi = tuple(-1+2*i/degree for i in range(degree+1))
    cheb = tuple(cos((2*i+1)*pi/(2*(degree+1))) for i in range(degree+1))
    pe = interpolate(equi,tuple(map(runge,equi)))
    pc = interpolate(cheb,tuple(map(runge,cheb)))
    error_e = max(abs(pe(x)-runge(x)) for x in grid)
    error_c = max(abs(pc(x)-runge(x)) for x in grid)
    print(degree, "equispaced:", error_e, "Chebyshev:", error_c)
assert error_c < error_e
~~~

Observe how increasing the degree can increase the sampled maximum error for equispaced nodes. This behavior is not a defect of the exact interpolation existence theorem: the theorem only guarantees a unique matching polynomial. Chebyshev node placement offers an improved approximation strategy in this particular experiment. Grid maxima are lower bounds on continuous maximum error, not certified upper bounds.

### 13.18.4 Piecewise linear approximation and robust policy selection

This block reproduces the synthetic case study and validates the theoretical interpolation bound on a dense grid. Linear interpolation uses binary search to locate the subinterval.

~~~python
from bisect import bisect_right
from math import isfinite

def piecewise_linear(xs, ys):
    xs,ys = tuple(xs),tuple(ys)
    if len(xs) != len(ys) or len(xs) < 2:
        raise ValueError("invalid table shape")
    if not all(map(isfinite,xs+ys)) or any(a >= b for a,b in zip(xs,xs[1:])):
        raise ValueError("invalid or unsorted table")
    def at(x):
        if not isfinite(x) or not xs[0] <= x <= xs[-1]:
            raise ValueError("query outside table")
        if x == xs[-1]:
            return ys[-1]
        i = bisect_right(xs,x)-1
        t = (x-xs[i])/(xs[i+1]-xs[i])
        return (1-t)*ys[i]+t*ys[i+1]
    return at

def ca(x):
    return 10+4*x+x*x

def cb(x):
    return 11+x+2*x*x

nodes = tuple(i/4 for i in range(5))
pa = piecewise_linear(nodes,tuple(map(ca,nodes)))
pb = piecewise_linear(nodes,tuple(map(cb,nodes)))
eta = 2*(0.25**2)/8

def decision(x):
    d = pa(x)-pb(x)
    if d > eta:
        return "B"
    if d < -eta:
        return "A"
    return "uncertain"

uncertain = 0
for i in range(10001):
    x = i/10000
    actual = ca(x)-cb(x)
    approx = pa(x)-pb(x)
    assert abs(actual-approx) <= eta+1e-12
    choice = decision(x)
    if choice == "A":
        assert actual < 0
    elif choice == "B":
        assert actual > 0
    else:
        uncertain += 1

print("grid points inside uncertainty band", uncertain)
assert decision(0.1) == "A" and decision(0.9) == "B"
assert decision(7/18) == "uncertain"
~~~

The analytical certificate stems from the exact quadratic model. The dense grid check provides regression testing against programming errors. Neither test demonstrates that real inference-runtime cost measurements follow these particular functions.

### 13.18.5 Bellman residual stopping rule

~~~python
def bellman(v):
    a,b = v
    return (min(1+0.5*a,0.5*b), min(3+0.5*b,2+0.5*a))

def distance(v,w):
    return max(abs(a-b) for a,b in zip(v,w))

gamma = 0.5
tolerance = 1e-9
exact = (4/3,8/3)
v = (0.,0.)

for i in range(100):
    tv = bellman(v)
    residual = distance(v,tv)
    certificate = residual/(1-gamma)
    assert distance(v,exact) <= certificate+1e-14
    if certificate <= tolerance:
        print("value iteration",i,v,"error bound",certificate)
        break
    v = tv
else:
    raise RuntimeError("failed to meet tolerance")

assert distance(v,exact) < tolerance
~~~

The maximum-norm contraction proof justifies the residual certificate. This is a finite deterministic transition example with discount factor 0.5; it is not a generalized solver for undiscounted or partially observed systems.

### 13.18.6 Extensions

- Measure how bound tightness changes when the iteration matrix is nonnormal.
- Compare $\ell_1$, $\ell_2$ and $\ell_\infty$ error curves for the same vector sequence.
- Implement Newton divided differences and compare their output with barycentric interpolation.
- Add adaptive subdivision using provable local curvature bounds.
- Store interpolation values in a simulated fixed-point format; separate quantization error from interpolation error.
- Use QR factorization to implement least-squares fitting of a polynomial basis.
- Port the table lookup, weighted sums and vector reductions to Rust or a hardware-description workflow. Define precision, overflow behavior and the expected throughput of the data path.

In a hardware implementation, maximum absolute value is a reduction tree, Euclidean squared error is a sum of squares, and piecewise interpolation combines table reads and multiply-accumulate operations. A contraction certificate supplies the mathematical part of a stopping rule; a controller must still enforce iteration budgets, valid inputs and overflow handling.

---

## 13.19 Debugging an approximation

| Symptom | Possible explanation | Check |
|---|---|---|
| Small residual but large solution error | Ill-conditioned problem | Bound inverse norm or local inverse sensitivity |
| Error in one norm appears tiny in another | Scaling or dimension difference | Compare using explicit equivalence constants |
| Iterates stop changing but target error is large | Slow contraction or numerical stagnation | Check factor $q$, residual and arithmetic |
| More iterations temporarily worsen error | Transient growth | Inspect iteration matrix and operator behavior |
| Observed rate disagrees with theory | Not in asymptotic regime | Refine, examine smoothness and solver tolerances |
| Function values fit but slopes are wrong | Value approximation does not control derivatives | Check derivative errors independently |
| High-degree interpolant oscillates | Poor node placement or data conditioning | Try Chebyshev nodes or local pieces |
| Training error exactly zero but prediction poor | Noise interpolation or overfitting | Validate on independent observations |
| Bound holds in experiments but fails operationally | Assumptions unverified over full domain | Establish domain-wide bounds or weaken claim |
| Decision changes on tiny cost difference | Uncertainty comparable to action gap | Include an error band and constraints |
| Increasing precision does not improve accuracy | Model discrepancy dominates | Reassess the mathematical model |

Before declaring a numerical method satisfactory:

1. Define the exact mathematical target and feasible domain.
2. Choose a norm and scale appropriate to the application.
3. Separate model, discretization, solver and representation errors.
4. Establish existence, uniqueness or the relevant approximation target.
5. Derive a valid bound wherever possible, otherwise label empirical estimates.
6. Verify convergence over multiple resolutions or iterations.
7. Examine conditioning and numerical precision.
8. Compare the achieved accuracy against the cost of computation and the application requirement.

---

## 13.20 Exercises and mastery checks

Attempt these without immediately consulting a solver. Give assumptions, units, steps and conclusions. Some problems require proofs and some require implementation. Solutions are intentionally withheld.

### A. Norms and equivalence

**13.1.** Explain the difference between modeling error, discretization error and numerical solver error using a computing-system example of your choice.

**13.2.** Compute the $\ell_1$, $\ell_2$, $\ell_\infty$ norms of $(2,-3,6,-1)^T$.

**13.3.** Prove the reverse triangle inequality using only the norm axioms. Explain why every norm is continuous under its own metric.

**13.4.** Show that $\|x\|=|x_1|+2|x_2|$ defines a norm on $\mathbb R^2$. Sketch its unit ball.

**13.5.** Determine whether $s(x,y)=|x-y|$ is a norm on $\mathbb R^2$. If not, identify exactly which axiom fails.

**13.6.** Prove that $\sqrt{x^TWx}$ defines a norm when $W$ is symmetric positive definite. Give a positive semidefinite example for which it is not a norm.

**13.7.** Prove $\|x\|_1\le\sqrt n\|x\|_2$ and exhibit a nonzero vector attaining equality.

**13.8.** Prove the finite-dimensional norm equivalence theorem by identifying a vector space with $\mathbb R^n$ and considering the Euclidean unit sphere.

**13.9.** For $f_n(x)=x^n$ on $[0,1]$, compute its uniform, integral absolute and integral squared norms. Explain how these demonstrate a failure of equivalent norms in infinite dimensions.

**13.10.** A control surrogate has latency error 3 ms and memory error 200 MB. Construct a normalized weighted norm using reference tolerances 5 ms and 100 MB. Explain which requirement dominates.

### B. Matrix norms and error certificates

**13.11.** Compute the induced 1-norm, infinity norm, and Frobenius norm of $A=\begin{bmatrix}2&-3\\1&4\end{bmatrix}$.

**13.12.** Derive the induced infinity matrix norm formula by maximizing $\|Ax\|_\infty$ over all $\|x\|_\infty=1$.

**13.13.** Prove the submultiplicative inequality for compatible induced operator norms. Explain how it bounds perturbations across three composed linear maps.

**13.14.** Compute $\kappa_2(A)$ for $A=\operatorname{diag}(3,0.001)$. Construct a right-hand-side perturbation demonstrating large relative solution change.

**13.15.** For an invertible $A$ with $\|A^{-1}\|_\infty\le12$ and residual $\|b-A\widehat x\|_\infty\le10^{-5}$, establish a rigorous forward error bound.

**13.16.** Give a linear system with a small residual and large solution error, distinct from the worked example. Explain why residual and error are different quantities.

**13.17.** A computation has certified model discrepancy 0.02, discretization error 0.005 and arithmetic plus solver error 0.0001 in the same norm. Bound the total discrepancy. Which contribution would you optimize first?

### C. Rates and limits

**13.18.** Classify $3/k^2+10/k^3$ using Big-O, little-o and Theta relative to $k^{-1}$ and $k^{-2}$.

**13.19.** Compare iteration counts for $e_k=0.9^k$ and $e_k=0.5^k$ to reach $e_k\le10^{-6}$.

**13.20.** Let $e_{k+1}=2e_k^2$ with $e_0=0.1$. Compute $e_1,e_2,e_3$ and identify the convergence order.

**13.21.** Measured absolute errors at grid spacings $h,h/2,h/4$ are $0.016,0.0042,0.00106$. Estimate the observed convergence orders and explain why they may differ.

**13.22.** Derive Richardson extrapolation for a leading error term proportional to $h^4$. State the assumptions required to improve the order.

**13.23.** A uniform three-dimensional grid method has error bounded by $Ch^2$ and cost proportional to $h^{-3}$. How does the sufficient sample count scale with the target error tolerance?

**13.24.** Determine the pointwise and uniform convergence behavior of $f_n(x)=1/(1+nx)$ on $[0,1]$ and on $[0.1,1]$.

**13.25.** Prove that a uniformly convergent sequence of continuous functions has a continuous limit using an explicit epsilon argument.

**13.26.** Construct a uniformly convergent sequence whose derivatives fail to converge to the derivative of the limit. Explain what this means for surrogate gradient accuracy.

**13.27.** Prove completeness of $C[a,b]$ equipped with the supremum norm.

### D. Fixed points and decision operators

**13.28.** For $T(x)=0.3x+2$, compute the fixed point, determine a contraction factor on $\mathbb R$, and find a sufficient iteration count from $x_0=0$ for absolute error at most $10^{-8}$.

**13.29.** Prove the Banach fixed-point theorem, including uniqueness and the geometric bound on the distance between nonconsecutive iterates.

**13.30.** Give a contraction on an incomplete metric space with no fixed point in that space. Identify the missing limit point.

**13.31.** Derive the a posteriori fixed-point residual bound. For $q=0.97$ and residual $2\cdot10^{-4}$, calculate the corresponding error certificate.

**13.32.** Determine whether $T(x)=x^2/4+1/2$ is a self-map and contraction of $[0,1]$. Use the derivative and interval endpoints to justify your result.

**13.33.** Solve $\begin{bmatrix}5&1\\2&4\end{bmatrix}x=(2,3)^T$ by Jacobi iteration. Derive the iteration matrix and a maximum-norm contraction certificate before computing iterates.

**13.34.** Construct a $2\times2$ matrix with spectral radius less than one but infinity norm greater than one. Demonstrate transient amplification for one initial error.

**13.35.** For scalar Newton iteration on $f(x)=x^3$, determine the iteration map for nonzero $x$ and its exact convergence rate. Explain why the simple-root quadratic convergence proof does not apply.

**13.36.** An inexact contraction has factor $q=0.95$ and per-step disturbances bounded by $0.001$. Bound the asymptotic error. How does the result change if the disturbances tend to zero?

**13.37.** A moving fixed point shifts by no more than 0.01 per update. Derive the tracking bound for a map with contraction factor 0.8, and compare it to a map with factor 0.98.

**13.38.** Prove that the finite-state discounted Bellman optimality operator is a contraction in the supremum norm. Explicitly justify the inequality involving minima.

**13.39.** Use the two-state Bellman example to calculate the first six iterations from $V_0=(10,-3)$, and compare its residual certificate with that of the zero initialization.

### E. Approximation and interpolation

**13.40.** Find the best constant approximation to $f(x)=x^3$ on $[0,1]$ in the uniform and integral squared-error norms. Explain why the answers differ.

**13.41.** Construct the unique degree-at-most-two polynomial interpolating $(-1,2),(0,1),(2,5)$ using Lagrange basis polynomials.

**13.42.** Solve the preceding interpolation problem using Newton divided differences, and verify equality of the two resulting polynomials.

**13.43.** Derive the polynomial interpolation error formula using Rolle's theorem. Explain why a derivative bound and node placement both matter.

**13.44.** For $f(x)=\cos x$ on $[0,\pi]$, determine a sufficient number of uniform linear-interpolation subintervals for a maximum error of at most $10^{-4}$.

**13.45.** Implement equispaced and Chebyshev-node interpolation of Runge's function for degrees 5, 10 and 15. Compare observed maximum and RMS error on a dense evaluation grid. Explain what those observations do and do not certify.

**13.46.** Prove that a Bernstein polynomial approximation of $f(x)=x$ is exactly $x$. For $f(x)=x^2$, derive its Bernstein approximation using the centered moment identity.

**13.47.** Fit a line to $(0,2),(1,1),(2,4),(3,5)$ using least squares. Check the residual orthogonality conditions, and explain why interpolating all four samples may not be appropriate when observations are noisy.

**13.48.** A matrix has singular values $20,5,1,0.1,0.01$. Find the smallest retained rank giving operator-norm error at most 0.2 and calculate the corresponding Frobenius error.

### F. Computational and systems design

**13.49.** Suppose a measured cost surrogate has error at most $0.03$ for each of four actions. The approximate costs are $2.02,2.05,2.3,2.7$. Which action comparisons can be certified from the bound? Derive a rule for when refinement could change the selected action.

**13.50.** Design an approximate decision system for synthetic inference-runtime scheduling. Specify the exact target, approximation representation, norm, model and solution error budgets, stopping certificate, resource budget, feasible action set, uncertainty band and evaluation protocol. Include a strategy for identifying nonstationary workloads and clearly state which guarantees rely on contraction and which require empirical evidence.

---

## 13.21 Chapter summary and connection to the next chapter

| Concept | Essential statement |
|---|---|
| Norm | Positive definite, homogeneous magnitude satisfying triangle inequality |
| Norm equivalence | All norms on a fixed finite-dimensional vector space define the same convergence topology |
| Induced matrix norm | Worst-case amplification $\sup_{\|x\|=1}\|Ax\|$ |
| Condition number | $\kappa(A)=\|A\|\|A^{-1}\|$ for invertible square $A$ |
| Linear residual | $r=b-A\widehat x$, with $x^*-\widehat x=A^{-1}r$ |
| Big-O | Eventual upper bound up to a constant |
| Uniform convergence | Supremum norm error tends to zero |
| Banach space | Complete normed vector space |
| Contraction | $d(Tx,Ty)\le qd(x,y)$ with $q<1$ on a specified domain |
| Fixed-point theorem | A contraction on a nonempty complete metric space has a unique attracting fixed point |
| A posteriori certificate | $d(x,x^*)\le d(x,Tx)/(1-q)$ |
| Inexact updates | Persistent bounded errors can cause an error floor of size $\delta/(1-q)$ |
| Bellman contraction | Finite discounted Bellman operator has factor $\gamma<1$ in supremum norm |
| Interpolation | Exact matching at distinct nodes in a chosen representation space |
| Interpolation error | Derivative factor multiplied by the product of distances from nodes |
| Piecewise linear error | At most $M_2 h_{\max}^2/8$ for a $C^2$ function with bounded second derivative |
| Least squares | Minimizes squared residual norm, not necessarily worst-case error |
| Low-rank approximation | Truncated singular-value expansion with error controlled by omitted singular values |
| Approximate decision quality | Uniform action-cost error $\varepsilon$ implies at most $2\varepsilon$ one-step suboptimality |

The key distinction is between computing a plausible approximation and establishing its quality. Norms define what quality means. Convergence arguments establish how a sequence improves. Error bounds tell us how much improvement is enough. Approximation theory supplies efficient representations when exact solutions are impractical.

Together, these tools prepare us for **Chapter 14 — The Art of Mathematical Modelling**, where we will focus on choosing variables, assumptions, physical relationships, objectives and constraints so that the mathematical problem captures the system we intend to study.

> **Keynote:** A solver saying "converged" is not a proof that it found the answer. Ask what converged, to what, under which norm, and how accurately.

### References and further reading

This chapter's explanations, derivations, examples, exercises, synthetic runtime model and computational laboratory are original instructional material. The following project reference was consulted for orientation on normed vector spaces, interpolation and approximation:

- Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 5, §5.1 (printed pp. 66–67): norm axioms and norm comparison; Chapter 10, opening of §10.2 (printed pp. 152–153): polynomial interpolation; Chapter 12, opening of §12.1 (printed pp. 183–184): best uniform polynomial approximation. Further related study includes Chapters 6–8 on operators and iterative methods, and Chapters 11–12 on Chebyshev and approximation theory.
