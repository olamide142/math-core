# Chapter 19 — Expectation and Probabilistic Convergence

> The average is a useful compression of uncertainty. It is not a promise about any individual outcome.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Define and compute expectations for discrete, absolutely continuous and mixed distributions.
- Establish when moments exist, derive linearity of expectation and use indicators to calculate expected counts.
- Calculate variances, covariances, correlations and covariance matrices; explain why independence is stronger than zero correlation.
- Derive and apply formulas for common distributions, including examples with infinite moments.
- Compute conditional expectations and variances, use the tower property, and interpret conditional expectation as a predictor.
- Derive moment-generating functions and use their factorization for independent sums, while recognizing their existence conditions.
- Prove and apply Markov's, Chebyshev's and Jensen's inequalities and understand exponential concentration bounds.
- Distinguish almost-sure convergence, convergence in probability, convergence in distribution and convergence in mean.
- Establish a weak law of large numbers, understand the strong law and apply the central limit theorem under appropriate assumptions.
- Connect Monte Carlo estimation, uncertainty quantification and aggregation to experimental design for adaptive systems.
- Extend the MathCore probability module with stable moment calculations and reproducible convergence experiments.

**Prerequisites:** Chapter 18 (probability laws, conditioning, independence and random variables); Chapters 5–8 (vectors, matrices and positive semidefinite forms); Chapters 9–13 (limits, derivatives, integrals, norms and convergence).

**Scope:** This chapter develops foundational probability theorems for random variables and sequences. Advanced statistical inference, concentration for dependent data, stochastic processes, stochastic control and policy optimization appear in later volumes. All engineering and computing examples are synthetic; none is claimed to measure an actual production system.

---

## 19.1 From probability laws to summaries and decisions

Imagine an inference runtime deciding whether to admit an incoming request. In Chapter 18, we represented uncertain input and output lengths with probability distributions. The runtime needs more than the probability of each length: it may want the average memory demand, variability, risk of many requests becoming large together, and confidence in measurements used to estimate those quantities.

A probability distribution is a complete description of a random variable's law. An expectation is a particular numerical summary of that law. Both are useful, but the summary necessarily discards information.

For example, two hypothetical execution policies produce the following latency laws:

| Policy | Possible completion times | Probabilities |
|---|---|---|
| A | 50 ms | 1 |
| B | 20 ms, 320 ms | 0.9, 0.1 |

Both have expected latency 50 ms:

$$
E[T_A]=50,\qquad E[T_B]=0.9(20)+0.1(320)=50.
$$

The policies are very different. Policy A meets a 100 ms deadline with probability one; Policy B fails it with probability 0.1. Conversely Policy B completes 90% of jobs in 20 ms. Deciding which to use requires a specified objective and constraints.

This chapter explains how to summarize laws without forgetting the uncertainty underneath them, then how to reason about large numbers of observations.

### 19.1.1 Two numerical worlds

In numerical analysis, Chapter 13 discussed sequences $x_n$ approaching a deterministic limit $x$. Probability adds a second layer. An estimator $\widehat\theta_n$ computed from $n$ observations is itself random before the observations are made.

We want to know:

- How close is its average to the target?
- How variable is it across repeated experiments?
- Will it approach the target as $n$ grows?
- In what precise sense does it approach the target?
- What distribution describes its remaining error?

These questions motivate expectation, variance, and probabilistic convergence. They explain why more samples can help, but also why an arbitrarily large biased or dependent sample may not answer the intended question.

---

## 19.2 Expectation: definition and existence

Let $(\Omega,\mathcal F,P)$ be a probability space and $X$ a real-valued random variable as in Chapter 18. Its expectation, when well-defined, is denoted $E[X]$ or $\mu_X$.

### 19.2.1 Discrete expectation

If $X$ has countable support $S$ and PMF $p_X$, then

$$
\boxed{E[X]=\sum_{x\in S}x p_X(x).}
$$

Each value is weighted by its probability. For a finite support this sum is always finite when every value is finite.

Take a synthetic batch with probability 0.2 of containing 1 task, 0.5 of containing 4 tasks, and 0.3 of containing 10 tasks. Its expected size is $0.2(1)+0.5(4)+0.3(10)=5.2$. No actual batch contains 5.2 tasks. An expectation need not be a possible realized value or the most probable value.

The mean has units of the variable: if $X$ is in tokens, $E[X]$ is in tokens; probabilities are dimensionless.

### 19.2.2 Continuous expectation

If $X$ has an absolutely continuous law with PDF $f_X$,

$$
\boxed{E[X]=\int_{-\infty}^{\infty}x f_X(x)\,dx.}
$$

For $X$ uniform on $[a,b]$, integrating gives

$$
E[X]=\frac{1}{b-a}\int_a^b x\,dx
=\frac{b^2-a^2}{2(b-a)}=\frac{a+b}{2}.
$$

The symmetry of a uniform distribution places its mean at the midpoint.

For the triangular law $f(x)=x/2$ on $[0,2]$ from Chapter 18,

$$
E[X]=\int_0^2\frac{x^2}{2}\,dx=\frac43.
$$

This exceeds the middle of the interval because the probability density is higher at large values.

### 19.2.3 One definition for all laws

More generally the expectation is the integral with respect to the probability measure:

$$
E[X]=\int_\Omega X(\omega)\,dP(\omega)=\int_\mathbb R x\,dP_X(x).
$$

The last expression uses the induced law of $X$. It is valid for discrete masses, densities, mixtures and singular laws. For an event $A$, $E[\mathbf1_A]=P(A)$.

For a mixed waiting-time law, suppose $W=0$ with probability 0.6, otherwise the waiting time has exponential density $2e^{-2w}$ for $w>0$. Its expectation is

$$
E[W]=0.6(0)+0.4\int_0^\infty w\,2e^{-2w}\,dw=0.2\text{ s}.
$$

The integral represents the conditional mean of positive waiting time (0.5 seconds). We multiply by the probability of reaching that component.

### 19.2.4 Finite and infinite expectations

If $X\ge0$ almost surely, $E[X]$ is defined as a nonnegative possibly infinite number. For signed variables put

$$
X^+=\max(X,0),\qquad X^-=\max(-X,0).
$$

Then $X=X^+-X^-$ and $|X|=X^++X^-$. We may write $E[X]=E[X^+]-E[X^-]$ provided the subtraction is defined. If both terms are infinite, the expectation is undefined. A finite expectation requires $E|X|<\infty$ (integrability).

Consider the discrete law

$$
P(X=k)=\frac{1}{k(k+1)},\quad k=1,2,\ldots.
$$

The normalization telescopes:
$\sum_{k=1}^n 1/[k(k+1)]=1-1/(n+1)\to1$.

But

$$
E[X]=\sum_{k=1}^\infty \frac1{k+1}=\infty.
$$

Every realization is finite almost surely, yet the mean is infinite. Very rare large values contribute enough to make the sum diverge.

Now let $C$ have the standard Cauchy density $1/[\pi(1+x^2)]$ on the real line. The integral of $x f(x)$ over any symmetric interval $[-a,a]$ is zero by odd symmetry. This **principal value** is not an expectation: the positive and negative integrals both diverge. $E[C]$ is undefined, despite the median and symmetry center being zero.

A simulation of an infinite-mean or undefined-mean law returns a finite sample average at every finite sample size. This does not establish that a population mean exists or that ordinary mean convergence applies.

---

## 19.3 Expectation of functions and indicator methods

### 19.3.1 The law of the unconscious statistician

Let $Y=g(X)$ for a measurable function $g$. You can find the law of $Y$ and then compute its expectation, but it is often simpler to integrate directly over $X$:

$$
\boxed{
E[g(X)]=
\begin{cases}
\sum_x g(x)p_X(x), &\text{discrete }X,\\
\int_\mathbb R g(x)f_X(x)\,dx,&\text{absolutely continuous }X.
\end{cases}
}
$$

This is commonly called LOTUS. The assumptions are that the expectation is well-defined; for signed $g$ a finite value requires absolute integrability.

For a finite discrete proof, group the original outcomes by the value of $g(x)$. The expectation of $Y$ is a sum over groups, each with probability equal to the sum of masses mapping to that value. Expanding the groups yields the same sum over $x$.

For a continuous example, $U\sim\operatorname{Uniform}[0,1]$ and $Y=U^2$. We could obtain the law of $Y$ as in Chapter 18. But directly,

$$
E[Y]=\int_0^1u^2\,du=\frac13.
$$

In general, $E[g(X)]\ne g(E[X])$. Here $g(E[U])=1/4$ rather than $1/3$.

### 19.3.2 Linearity of expectation

For integrable $X,Y$ and real constants $a,b,c$,

$$
\boxed{E[aX+bY+c]=aE[X]+bE[Y]+c.}
$$

This follows from linearity of integration. Crucially, independence is not required.

For example, let $X,Y$ be resource demand from two dependent requests with means 4 and 7 units. Then $E[X+Y]=11$ regardless of dependence. Whether their **combined variability** is small or large is a different question.

On a finite joint distribution, the proof can be written explicitly:

$$
\begin{aligned}
E[X+Y]
&=\sum_{x,y}(x+y)p_{X,Y}(x,y)\\
&=\sum_xx\sum_y p_{X,Y}(x,y)+\sum_yy\sum_xp_{X,Y}(x,y)\\
&=E[X]+E[Y].
\end{aligned}
$$

We integrate over the joint law and obtain the marginal expectations. No factorization step appears.

Linearity for a finite sum extends by induction. For countably many nonnegative variables, monotone convergence gives $E[\sum_i X_i]=\sum_iE[X_i]$ even when the common result is infinite. Signed infinite sums need additional integrability or interchange conditions.

### 19.3.3 Indicator method: expected counts

Suppose $A_i$ is the event that request $i$ misses its deadline. The total count is

$$
K=\sum_{i=1}^n I_i,\qquad I_i=\mathbf1_{A_i}.
$$

Because $E[I_i]=1P(A_i)+0P(A_i^c)=P(A_i)$,

$$
E[K]=\sum_{i=1}^n P(A_i).
$$

If 100 requests each have a 0.02 marginal miss probability, the expected miss count is 2 even if all misses are strongly correlated. Independence would matter when finding the chance of exactly two misses or of a burst of misses, but not when finding their mean count.

A useful more general example: $n$ keys are independently and uniformly assigned to $m$ buckets. Let $I_{ij}$ be one when keys $i,j$ collide. Every pair collides with probability $1/m$. The expected number of colliding unordered pairs is

$$
E[C]=\sum_{i<j}E[I_{ij}]=\binom n2\frac1m.
$$

If $n=100$, $m=10,000$, the expected colliding pair count is 0.495. It is not the collision probability: multiple pairs may collide in the same realization.

### 19.3.4 Tail integrals

For a nonnegative random variable $X$,

$$
\boxed{E[X]=\int_0^\infty P(X>t)\,dt.}
$$

The pointwise identity $X(\omega)=\int_0^\infty\mathbf1_{\{X(\omega)>t\}}\,dt$ shows that this integral measures the length below the realized value. Interchanging nonnegative integrals (Tonelli's theorem) gives the formula, valid even for infinite expectation.

For a nonnegative integer-valued $N$,

$$
E[N]=\sum_{k=0}^\infty P(N>k).
$$

To see why, if $N=3$, the indicators $I(N>k)$ are one for $k=0,1,2$ and zero afterwards. Sum and take expectation.

Tail formulas are useful when the survival function is easier to compute than a density. For an exponential variable with rate $\lambda>0$,

$$
E[T]=\int_0^\infty e^{-\lambda t}\,dt=\frac1\lambda.
$$

For a Pareto tail $P(X>t)=(x_m/t)^\alpha$ for $t\ge x_m$, the integral is $x_m+x_m^\alpha\int_{x_m}^\infty t^{-\alpha}\,dt$. It converges precisely when $\alpha>1$, giving $E[X]=\alpha x_m/(\alpha-1)$.

### 19.3.5 From model quantities to an objective

A policy $u$ generates a random loss $L(u,W)$, where $W$ represents uncertain workload. The expected-loss objective is

$$
J(u)=E[L(u,W)].
$$

For a finite scenario law with weights $p_i$, this is $J(u)=\sum_ip_iL(u,w_i)$. Each candidate decision has a defined model-weighted cost. For a continuous law, use integration or approximation.

This is not necessarily the only appropriate objective. If the loss is highly nonlinear in delay or failure, taking the mean of raw latency may conceal risk. A constrained decision might also enforce $P(L(u,W)>c)\le\epsilon$. Volume II will formalize objective functions and feasibility; later volumes will address uncertainty over scenarios and sequential policies.

---

## 19.4 Moments, variance and standard deviation

The $k$-th raw moment is $E[X^k]$ when finite. The $k$-th central moment is $E[(X-\mu)^k]$ where $\mu=E[X]$. Absolute moments $E|X|^k$ quantify integrability without cancellations.

The second central moment plays the central role in this chapter.

### 19.4.1 Variance definition

For a random variable with finite second moment, define

$$
\boxed{\operatorname{Var}(X)=E[(X-\mu)^2]},\qquad
\sigma_X=\sqrt{\operatorname{Var}(X)}.
$$

Variance is the expected squared distance from the mean. Standard deviation expresses that dispersion in the original units.

Squaring makes deviations nonnegative and penalizes larger deviations more strongly. For any finite second-moment variable,

$$
E[(X-\mu)^2]=E[X^2]-2\mu E[X]+\mu^2=E[X^2]-\mu^2.
$$

Therefore

$$
\boxed{\operatorname{Var}(X)=E[X^2]-(E[X])^2.}
$$

The formula is algebraically correct but can lose precision when computed from two numerically almost equal large numbers. We will implement a more stable estimator later.

Variance is zero exactly when $X=\mu$ almost surely: a nonnegative random variable has expectation zero only if it vanishes almost surely. For nonnegative squared deviations with positive probability of being at least some positive threshold, their mean would be strictly positive.

### 19.4.2 Worked example: same mean, different variance

Return to Policy B, with latency 20 ms (probability 0.9) or 320 ms (probability 0.1). Its mean is 50 ms.

$$
\begin{aligned}
\operatorname{Var}(T_B)
&=0.9(20-50)^2+0.1(320-50)^2\\
&=0.9(900)+0.1(72900)=8100\text{ ms}^2.
\end{aligned}
$$

The standard deviation is 90 ms. Policy A has zero variance. Identical expectations conceal dramatically different variability. Neither variance nor mean alone determines the full tail distribution, so explicit quantiles and deadline probabilities remain necessary.

### 19.4.3 Affine changes

For constants $a,b$,

$$
\operatorname{Var}(aX+b)=a^2\operatorname{Var}(X).
$$

Since $E[aX+b]=a\mu+b$, the centered variable equals $a(X-\mu)$. Translation does not change variance; scaling units multiplies variance by the square of the scale and standard deviation by its magnitude.

If a latency standard deviation is 0.02 seconds, expressed in milliseconds it is 20 ms, while the variance changes from 0.0004 s² to 400 ms². Always record the units of variance.

### 19.4.4 Standardization and squared loss

When $\sigma>0$, the random variable $Z=(X-\mu)/\sigma$ has mean zero and variance one. Standardization changes location and scale, not the shape of the law. It does not turn an arbitrary distribution into a Gaussian.

The mean minimizes expected squared loss among constant predictions. For a real number $a$,

$$
\begin{aligned}
E[(X-a)^2]
&=E[(X-\mu+\mu-a)^2]\\
&=\operatorname{Var}(X)+2(\mu-a)E[X-\mu]+(\mu-a)^2\\
&=\operatorname{Var}(X)+(\mu-a)^2.
\end{aligned}
$$

The second term vanishes. The unique minimizer is $a=\mu$ (for finite second moment), and the minimum loss is the variance.

This establishes a mathematical reason the mean is useful for prediction. Other loss functions choose other summaries: absolute loss is minimized by a median, and asymmetric quantile losses by corresponding quantiles. The summary should match the objective.

---

## 19.5 Covariance and correlation

### 19.5.1 Covariance definition

For square-integrable $X,Y$, define

$$
\boxed{\operatorname{Cov}(X,Y)=E[(X-E[X])(Y-E[Y])].}
$$

Equivalently,

$$
\operatorname{Cov}(X,Y)=E[XY]-E[X]E[Y].
$$

Positive covariance indicates that deviations from the means tend to have the same sign in a product-weighted sense; negative covariance indicates opposite signs. Covariance measures linear co-movement, not arbitrary dependence or causality.

It has units equal to the product of the two variables' units. If $X$ is in tokens and $Y$ in milliseconds, covariance has units token·ms, making absolute magnitude difficult to compare across scales.

### 19.5.2 Worked joint-table example

Two resource demands $X,Y$ each take values 1 or 4. Their joint law is:

| | $Y=1$ | $Y=4$ | Total |
|---|---:|---:|---:|
| $X=1$ | 0.60 | 0.10 | 0.70 |
| $X=4$ | 0.10 | 0.20 | 0.30 |
| Total | 0.70 | 0.30 | 1 |

Each mean is 1.9. Each second moment is $0.7(1)+0.3(16)=5.5$, so each variance is $5.5-1.9^2=1.89$.

Compute

$$
E[XY]=0.6(1)+0.1(4)+0.1(4)+0.2(16)=4.6,
$$

hence covariance $4.6-3.61=0.99$. The probability of both high values is 0.2, compared to 0.09 if the marginal laws were independent.

### 19.5.3 Correlation

For nonzero finite standard deviations define Pearson correlation

$$
\rho_{XY}=\frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}.
$$

The Cauchy–Schwarz inequality implies $|\rho_{XY}|\le1$. To see it using an elementary argument, standardize the variables to $U,V$ with mean zero and second moments one. For every $a\in\mathbb R$, $E[(U-aV)^2]=1-2a\rho+a^2\ge0$. At $a=\rho$ this gives $1-\rho^2\ge0$.

The above table yields correlation $0.99/1.89\approx0.52381$. A positive affine rescaling leaves correlation unchanged; a negative scaling reverses its sign. If either variable is constant almost surely, its variance is zero and correlation is undefined, not zero by definition.

Equality $|\rho|=1$ occurs exactly when the standardized variables are equal or negatives of each other almost surely, that is, an exact nonconstant affine relationship. Values of $\rho$ near zero do not exclude strong nonlinear relationships.

### 19.5.4 Independence implies zero covariance, not conversely

For independent integrable $X,Y$ with the necessary moments,

$$
E[XY]=E[X]E[Y],
$$

by integrating against the product law. Thus their covariance is zero.

Now let $X$ be uniformly distributed on $\{-2,-1,1,2\}$ and $Y=X^2$. The value of $Y$ is completely determined by $X$, so they are dependent. Since the distribution of $X$ is symmetric, $E[X]=E[X^3]=0$. Consequently $E[XY]=E[X^3]=0$ and covariance is zero.

Zero covariance is a statement about centered products. It is not a guarantee of independence. For jointly Gaussian variables, uncorrelated components are independent under the Gaussian joint-law assumption; normal marginals alone do not imply that assumption.

---

## 19.6 Variance of sums and covariance matrices

### 19.6.1 The variance identity

Expand the square of a sum of centered variables:

$$
\boxed{
\operatorname{Var}\left(\sum_{i=1}^n X_i\right)
=\sum_i\operatorname{Var}(X_i)
+2\sum_{i<j}\operatorname{Cov}(X_i,X_j).
}
$$

Independence, or just pairwise zero covariance, removes the cross terms. Expectation of a finite sum always adds, but variance adds only under suitable covariance conditions (or particular cancellations among cross terms).

In the two-demand example from Section 19.5,

$$
E[X+Y]=3.8,\qquad
\operatorname{Var}(X+Y)=1.89+1.89+2(0.99)=5.76.
$$

The sum's standard deviation is 2.4. With independent demands having the same marginals its variance would be 3.78 and standard deviation about 1.944. The mean alone cannot expose this difference.

### 19.6.2 Random vectors and covariance matrices

Let $\mathbf X=(X_1,\ldots,X_d)^T$ be a vector with finite second moments. The mean vector is $\boldsymbol\mu=E[\mathbf X]$, computed componentwise. The covariance matrix is

$$
\boxed{\Sigma=E[(\mathbf X-\boldsymbol\mu)(\mathbf X-\boldsymbol\mu)^T]}.
$$

Its $(i,j)$ entry is $\operatorname{Cov}(X_i,X_j)$, including variances on the diagonal. It is symmetric and positive semidefinite because for any deterministic vector $a$,

$$
a^T\Sigma a=E[(a^T(\mathbf X-\boldsymbol\mu))^2]\ge0.
$$

This is why arbitrary pairwise correlation values cannot always describe a valid multivariate distribution: the full matrix must satisfy positive-semidefiniteness, in addition to correct diagonals and symmetry.

For a deterministic matrix $A$ and vector $b$, let $\mathbf Y=A\mathbf X+b$. Linearity gives $E[\mathbf Y]=A\boldsymbol\mu+b$, and

$$
\operatorname{Cov}(\mathbf Y)=A\Sigma A^T.
$$

This identity is fundamental to uncertainty propagation in state-space models, filtering, scientific computation and optimization. If $\Sigma$ is singular, some linear combination has variance zero, expressing an exact affine constraint almost surely.

### 19.6.3 Weighted aggregation

If $Z=w^T\mathbf X$, then $E[Z]=w^T\boldsymbol\mu$ and $\operatorname{Var}(Z)=w^T\Sigma w$.

For

$$
\boldsymbol\mu=\begin{bmatrix}10\\20\end{bmatrix},\quad
\Sigma=\begin{bmatrix}4&3\\3&9\end{bmatrix},\quad
w=\begin{bmatrix}0.6\\0.4\end{bmatrix},
$$

the weighted mean is 14. Variance is $0.36(4)+2(0.24)(3)+0.16(9)=4.32$. Without the cross covariance it would be 2.88. All variables are assumed scaled to a common meaningful unit.

The same algebra describes aggregation of workloads, sensor readings, or hypothetical uncertain exposures. It supplies the quadratic form that appears in many risk and estimation formulations; it does not by itself determine an optimal allocation or policy.

### 19.6.4 Sample means with dependent observations

For a sequence with equal variance $\sigma^2$ and pairwise equal correlation $\rho$,

$$
\operatorname{Var}(\bar X_n)=\frac{\sigma^2}{n}\big[1+(n-1)\rho\big].
$$

This formula follows from summing $n$ variances and $n(n-1)$ ordered off-diagonal covariances. The specified correlation matrix must be valid (for finite $n$, $\rho\ge-1/(n-1)$).

If $\rho=0$, variance shrinks like $1/n$. With fixed positive correlation $\rho$, the limit is $\rho\sigma^2$, not zero. For $n=100$ and $\rho=0.1$, the variance is $0.109\sigma^2$, compared to $0.01\sigma^2$ under independence. Collecting more observations inside the same correlated environment need not give the expected gain in precision.

---

## 19.7 Moments of common distributions

Chapter 18 introduced distribution families through their mechanisms and laws. We now derive several of their moments.

### 19.7.1 Bernoulli and binomial

For $I\sim\operatorname{Bernoulli}(p)$, $I^2=I$, so

$$
E[I]=p,\qquad \operatorname{Var}(I)=p-p^2=p(1-p).
$$

If $K=\sum_{i=1}^nI_i$ for independent identically distributed Bernoulli variables, then

$$
E[K]=np,\qquad\operatorname{Var}(K)=np(1-p).
$$

When the trials are not independent the first formula may still hold for equal marginal probabilities, but the second generally changes.

For $n=100$ and $p=0.02$, mean count is 2 and variance 1.96. The standard deviation is 1.4 counts.

### 19.7.2 Geometric

Use the convention $T\in\{1,2,\ldots\}$ counting trials until first success, with success probability $p>0$. The tail-sum identity gives

$$
E[T]=\sum_{k=0}^\infty(1-p)^k=\frac1p.
$$

For second moment, use $T^2=\sum_{k=0}^{T-1}(2k+1)$ for integer $T$. Then

$$
E[T^2]=\sum_{k=0}^\infty (2k+1)(1-p)^k
=\frac{2(1-p)}{p^2}+\frac1p
=\frac{2-p}{p^2},
$$

using the derivative of the geometric series. Thus $\operatorname{Var}(T)=(1-p)/p^2$. At $p=1$, the result degenerates to one trial exactly, with zero variance.

### 19.7.3 Poisson

Let $N\sim\operatorname{Poisson}(\lambda)$, $\lambda>0$. From its PMF,

$$
\begin{aligned}
E[N]&=\sum_{k=1}^\infty k e^{-\lambda}\frac{\lambda^k}{k!}\\
&=\lambda e^{-\lambda}\sum_{j=0}^\infty\frac{\lambda^j}{j!}=\lambda.
\end{aligned}
$$

Similarly the second factorial moment is $E[N(N-1)]=\lambda^2$. Since $N^2=N(N-1)+N$,

$$
\operatorname{Var}(N)=\lambda^2+\lambda-\lambda^2=\lambda.
$$

Equality of mean and variance is characteristic of the Poisson family but is not sufficient by itself to prove that observed counts follow a Poisson law. Bursty mixed-rate counts can have substantially larger variance.

### 19.7.4 Uniform and exponential

For $U\sim\operatorname{Uniform}[a,b]$, $a<b$, let $V=(U-a)/(b-a)\sim\operatorname{Uniform}[0,1]$. Then $E[V]=1/2$, $E[V^2]=1/3$ and $\operatorname{Var}(V)=1/12$. Affine transformation gives

$$
E[U]=\frac{a+b}2,\quad
\operatorname{Var}(U)=\frac{(b-a)^2}{12}.
$$

For $T\sim\operatorname{Exponential}(\lambda)$, the tail formula and integration by parts yield $E[T]=1/\lambda$ and $E[T^2]=2/\lambda^2$. Hence $\operatorname{Var}(T)=1/\lambda^2$.

For an exponential service time with rate 0.1 per ms, the mean is 10 ms and variance 100 ms². A highly variable nonnegative duration can have standard deviation equal to the mean.

### 19.7.5 Gaussian and gamma

For $Z$ with standard normal density $\phi(z)=(2\pi)^{-1/2}e^{-z^2/2}$, symmetry gives $E[Z]=0$. Since $\phi'(z)=-z\phi(z)$,

$$
E[Z^2]=-\int_{\mathbb R} z\phi'(z)\,dz
=-[z\phi(z)]_{-\infty}^\infty+\int_{\mathbb R}\phi(z)\,dz=1.
$$

For $X=\mu+\sigma Z$, the mean is $\mu$ and variance is $\sigma^2$.

For $G\sim\operatorname{Gamma}(\alpha,\lambda)$ in **rate** convention, $\alpha,\lambda>0$, integration gives

$$
E[G^k]=\frac{\Gamma(\alpha+k)}{\lambda^k\Gamma(\alpha)}
$$

for nonnegative integer $k$. With $\Gamma(\alpha+1)=\alpha\Gamma(\alpha)$, the mean is $\alpha/\lambda$ and variance $\alpha/\lambda^2$. If using scale $\theta=1/\lambda$, they become $\alpha\theta$ and $\alpha\theta^2$.

### 19.7.6 Hypergeometric and the finite-population correction

Sample $n$ distinct items uniformly from $N>1$ items with $K$ marked successes. Let $p=K/N$. Each position in the ordered sample has success probability $p$; expectation of the count is $np$. For positions $i\ne j$,

$$
P(I_i=1,I_j=1)=\frac{K(K-1)}{N(N-1)}.
$$

The covariance equals $-p(1-p)/(N-1)$; once a success is drawn there is one fewer success remaining. Consequently

$$
\operatorname{Var}\left(\sum_i I_i\right)=np(1-p)\frac{N-n}{N-1}.
$$

The factor $(N-n)/(N-1)$ reduces uncertainty relative to independent draws with replacement. At $n=N$ the count is deterministically $K$, so variance zero is the correct limiting behavior.

### 19.7.7 Summary and moment existence

| Law and convention | Mean | Variance |
|---|---|---|
| Bernoulli$(p)$ | $p$ | $p(1-p)$ |
| Binomial$(n,p)$ | $np$ | $np(1-p)$ |
| Geometric (trials until success) | $1/p$ | $(1-p)/p^2$ |
| Poisson$(\lambda)$ | $\lambda$ | $\lambda$ |
| Uniform$(a,b)$ | $(a+b)/2$ | $(b-a)^2/12$ |
| Exponential (rate $\lambda$) | $1/\lambda$ | $1/\lambda^2$ |
| Normal$(\mu,\sigma^2)$ | $\mu$ | $\sigma^2$ |
| Gamma (shape $\alpha$, rate $\lambda$) | $\alpha/\lambda$ | $\alpha/\lambda^2$ |
| Pareto$(x_m,\alpha)$ | $\alpha x_m/(\alpha-1)$ if $\alpha>1$ | $\alpha x_m^2/[(\alpha-1)^2(\alpha-2)]$ if $\alpha>2$ |

For Pareto moments, integrate $x^k\alpha x_m^\alpha x^{-\alpha-1}$ over $[x_m,\infty)$: the result is $\alpha x_m^k/(\alpha-k)$ when $k<\alpha$ and infinity when $k\ge\alpha$. For $1<\alpha\le2$ the mean exists but the variance is infinite. For $\alpha\le1$ the mean is infinite and the ordinary finite-mean variance formula is not defined.

The mere presence of a finite mean does not justify finite-variance concentration or the classical central limit theorem.

---
## 19.8 Conditional expectation: predicting with information

Expectation describes average behavior before new information arrives. Conditional expectation changes that average to reflect the information available.

### 19.8.1 Conditioning on an event

For an event $A$ with $P(A)>0$ and integrable $X$,

$$
E[X\mid A]=\frac{E[X\mathbf1_A]}{P(A)}.
$$

The numerator restricts the integral to outcomes inside $A$, and the denominator renormalizes the probability measure.

If a variable $D$ takes values $1,4$ with probabilities $0.7,0.3$, its expectation is 1.9. Conditional on $D>1$, its expectation is 4. As the information reveals the value completely, no uncertain variation remains within that event.

### 19.8.2 Conditioning on a random variable

For jointly discrete $X,Y$ and $P(Y=y)>0$,

$$
m(y)=E[X\mid Y=y]=\sum_x xP(X=x\mid Y=y).
$$

For jointly absolutely continuous variables, use the conditional density from Chapter 18:

$$
m(y)=\int_\mathbb R x f_{X\mid Y}(x\mid y)\,dx
$$

at the appropriate almost-everywhere conditioning values, assuming the required integrability.

The expression $E[X\mid Y=y]$ is a number for a specified $y$, but

$$
\boxed{E[X\mid Y]=m(Y)}
$$

is itself a random variable. Before observing $Y$, its value is uncertain. Afterwards the realized value $y$ determines the prediction $m(y)$.

This distinction is essential for state estimation and adaptive policies. A predictor is a function of information, not merely a fixed constant calculated from historical data.

### 19.8.3 Worked example: workload-dependent latency

Let $R$ denote the regime, with probabilities 0.9 (normal) and 0.1 (overloaded). Conditional on normal operation, completion time $T$ is exponential with rate 0.1/ms. Conditional on overload it is exponential with rate 0.02/ms. This is the mixture model in Chapter 18.

$$
E[T\mid R=N]=10\text{ ms},\qquad E[T\mid R=O]=50\text{ ms}.
$$

The conditional expectation $m(R)$ takes values 10 and 50. Before knowing the regime, the expected latency is

$$
E[T]=0.9(10)+0.1(50)=14\text{ ms}.
$$

Predicting every request with the unconditional average 14 ms is different from using regime-specific predictions.

If the regime is unobserved but an alarm produces posterior overload probability $5/9$, and latency and alarm are conditionally independent given the regime, the posterior conditional mean is

$$
E[T\mid A]=\frac49(10)+\frac59(50)=\frac{290}{9}\approx32.222\text{ ms}.
$$

The conditional independence assumption says that once the regime is known, the alarm provides no further information about latency. If the alarm uses latency-related signals beyond the regime, this assumption can fail; the conditional law must then incorporate that relationship.

### 19.8.4 General definition using information sets

For advanced work, let $\mathcal G\subseteq\mathcal F$ be a sigma-algebra representing accessible information. For integrable $X$, the conditional expectation $Z=E[X\mid\mathcal G]$ is an integrable, $\mathcal G$-measurable random variable such that

$$
E[Z\mathbf1_A]=E[X\mathbf1_A]\quad \text{for every } A\in\mathcal G.
$$

Existence and almost-sure uniqueness follow from measure-theoretic results beyond this introductory chapter. The defining identity says that the predictor agrees with $X$ in average on every event distinguishable by the available information.

If $\mathcal G$ is generated by a finite partition, this reduces to one conditional mean on each partition element with positive probability. If $\mathcal G=\sigma(Y)$, then $E[X\mid Y]$ is shorthand for conditioning on the information generated by $Y$.

The conditional expectation is determined only up to changes on null sets. This is why conditioning on specific values with zero probability requires a carefully chosen version, rather than ordinary division by zero.

### 19.8.5 Conditional probability as conditional expectation

For an event $A$, its indicator has conditional expectation

$$
P(A\mid\mathcal G)=E[\mathbf1_A\mid\mathcal G].
$$

This is a random probability that depends on the information. If $A$ is a deadline miss, the scheduler's predicted probability of failure can be represented this way.

If $\mathcal G$ contains no information other than certain and impossible events, the conditional expectation is the constant $E[X]$. If $X$ is already $\mathcal G$-measurable, $E[X\mid\mathcal G]=X$ almost surely.

---

## 19.9 The law of total expectation and the tower property

### 19.9.1 Total expectation

For a discrete conditioning variable $Y$ and integrable $X$,

$$
\boxed{E[X]=E[E[X\mid Y]]}.
$$

Expand using the joint PMF:

$$
\begin{aligned}
E[E[X\mid Y]]
&=\sum_y P(Y=y)\sum_x xP(X=x\mid Y=y)\\
&=\sum_y\sum_x xp_{X,Y}(x,y)\\
&=E[X].
\end{aligned}
$$

For a jointly continuous pair the proof integrates over the analogous density factorization. In the general sigma-algebra definition, choose $A=\Omega$ to get the same identity.

The law allows a complex expectation to be decomposed into simpler conditional models.

Example: let $N$ be the random number of admitted jobs in a window. Given $N=n$, assume the $n$ jobs have conditional mean token cost $m$, independent of $n$. If the total token cost is $S$, then $E[S\mid N=n]=nm$ by linearity. Therefore $E[S]=m E[N]$ provided integrable. Full independence among job costs is unnecessary for the conditional mean formula, though it is relevant to conditional variance. More general versions of random-sum identities require careful conditions on the process and stopping rule.

### 19.9.2 Nested information and the tower property

If $\mathcal H\subseteq\mathcal G\subseteq\mathcal F$ are nested information sets, then

$$
\boxed{
E[E[X\mid\mathcal G]\mid\mathcal H]=E[X\mid\mathcal H].
}
$$

For any $A\in\mathcal H$, it also belongs to $\mathcal G$. The defining identity gives equal integrals of $X$ and its conditional expectation over $A$. Thus conditioning the finer prediction on $\mathcal H$ gives a version of the coarser prediction.

This is not an arbitrary rule for deleting any conditioning variable. The nesting matters. For unrelated sigma-algebras, the simplification need not hold.

For an inference runtime, let $\mathcal F_k$ be the information observed through decision epoch $k$. If $\mathcal F_k\subseteq\mathcal F_{k+1}$, a prediction of future cost from today's information is consistent with averaging tomorrow's prediction over tomorrow's possible observations. This is the algebraic foundation of many dynamic-programming and martingale arguments.

### 19.9.3 Taking out what is known

For suitable integrability, if $Z$ is $\mathcal G$-measurable,

$$
E[ZX\mid\mathcal G]=Z E[X\mid\mathcal G].
$$

For example, if a controller has already chosen $u$ based only on the available information, its realized value is known once $\mathcal G$ is fixed. In a conditional expectation over future uncertainty, it can be treated as known.

For any integrable $X$ independent of $\mathcal G$ (in the sense that its generated sigma-algebra is independent of $\mathcal G$), $E[X\mid\mathcal G]=E[X]$. But equality of conditional means does not establish independence; higher moments or other features of the law may still depend on the information.

---

## 19.10 Conditional variance and the best squared-error predictor

### 19.10.1 Conditional variance

For a square-integrable random variable $X$ and information $\mathcal G$, define

$$
\operatorname{Var}(X\mid\mathcal G)
=E[(X-E[X\mid\mathcal G])^2\mid\mathcal G].
$$

It is itself a nonnegative random variable. Equivalently,

$$
\operatorname{Var}(X\mid\mathcal G)
=E[X^2\mid\mathcal G]-(E[X\mid\mathcal G])^2.
$$

The conditional variance describes uncertainty that remains after observing available information.

### 19.10.2 Law of total variance

Set $M=E[X\mid\mathcal G]$ and $\mu=E[X]$. Decompose $X-\mu=(X-M)+(M-\mu)$. The cross term vanishes in expectation, since

$$
E[(X-M)(M-\mu)]
=E[(M-\mu)E[X-M\mid\mathcal G]]=0.
$$

The tower property and the two remaining squares produce

$$
\boxed{\operatorname{Var}(X)=E[\operatorname{Var}(X\mid\mathcal G)]
+\operatorname{Var}(E[X\mid\mathcal G]).}
$$

Interpretation:

- The first term is average **within-condition** variability.
- The second term is **between-condition** variability of conditional means.

The identity does not say that every specific condition reduces variance. Some conditions may have larger conditional variance than the unconditional one; on average conditional variance is no larger.

### 19.10.3 Worked example: the two-regime completion law

Return to the mixture with probabilities 0.9 and 0.1, means 10 and 50 ms, conditional variances 100 and 2500 ms².

$$
E[\operatorname{Var}(T\mid R)]=0.9(100)+0.1(2500)=340.
$$

Since the unconditional mean is 14,

$$
\operatorname{Var}(E[T\mid R])
=0.9(10-14)^2+0.1(50-14)^2=144.
$$

Total variance is $340+144=484$ ms² and standard deviation 22 ms.

| Source of variability | Variance contribution |
|---|---:|
| Within regime | 340 ms² |
| Between regimes | 144 ms² |
| Total | 484 ms² |

If all requests in a window share the same latent regime, this between-regime term creates dependence across requests. If they are conditionally independent given $R$, then for distinct requests $i,j$, $\operatorname{Cov}(T_i,T_j)=\operatorname{Var}(E[T_i\mid R])=144$ when the conditional means are the same. Thus the variance of their average is $340/n+144$, not $484/n$. This is the mathematical reason a long trace observed in one regime may reveal its local mean precisely while giving poor information about the global mixture.

### 19.10.4 Conditional covariance

Similarly, for square-integrable $X,Y$,

$$
\operatorname{Cov}(X,Y)=E[\operatorname{Cov}(X,Y\mid\mathcal G)]
+\operatorname{Cov}(E[X\mid\mathcal G],E[Y\mid\mathcal G]).
$$

Expand the two centered variables into conditional residuals and conditional-mean deviations. Both mixed cross terms vanish by the same argument as for total variance.

Conditional independence implies zero first term, but the second term can remain nonzero. Common latent information can induce marginal covariance even when local residuals are independent.

### 19.10.5 Optimal prediction as an orthogonal projection

For any $\mathcal G$-measurable square-integrable predictor $g$, put $M=E[X\mid\mathcal G]$. Then

$$
\boxed{E[(X-g)^2]=E[(X-M)^2]+E[(M-g)^2].}
$$

Expand $X-g=(X-M)+(M-g)$; the cross term has zero expectation because $M-g$ is known given $\mathcal G$ and $E[X-M\mid\mathcal G]=0$.

The first term is independent of $g$; the second is nonnegative and vanishes precisely when $g=M$ almost surely. So conditional expectation is the best predictor under squared-error loss among functions of the information.

This is the orthogonality principle. In the Hilbert space of square-integrable random variables with inner product $\langle U,V\rangle=E[UV]$, the residual $X-M$ is orthogonal to the subspace of square-integrable $\mathcal G$-measurable functions. The decomposition is the probabilistic analogue of least-squares projection from linear algebra.

For the regime latency model, constant prediction 14 ms has squared-error risk 484 ms². Observing the regime and predicting 10 or 50 reduces it to 340 ms²; the reduction is 144 ms². We are not claiming that such an observation is free or available in actual hardware. The result quantifies the value of information in the idealized model under this loss.

---

## 19.11 Moment-generating functions

Moments can be encoded using a transform. For a random variable $X$, its moment-generating function (MGF) is

$$
M_X(t)=E[e^{tX}].
$$

The transform is nonnegative, equals one at $t=0$, and may be infinite at other values. A conventional MGF existence condition is finiteness on an open interval containing zero.

If finite on such an interval, it can be differentiated at zero to compute moments:

$$
M_X'(0)=E[X],\qquad M_X''(0)=E[X^2],\qquad M_X^{(k)}(0)=E[X^k].
$$

Exponential integrability in an open neighborhood provides the domination needed to interchange differentiation and expectation. The moment derivatives also motivate the name "moment-generating function."

### 19.11.1 Example: Bernoulli and binomial

For a Bernoulli variable $B$,

$$
M_B(t)=(1-p)+pe^t.
$$

Differentiation gives $M_B'(0)=p$ and $M_B''(0)=p$, matching $B^2=B$.

For independent variables $X,Y$ with finite MGFs at $t$,

$$
M_{X+Y}(t)=E[e^{tX}e^{tY}]=M_X(t)M_Y(t).
$$

Consequently a sum of $n$ independent Bernoulli$(p)$ variables has MGF

$$
M_K(t)=[(1-p)+pe^t]^n,
$$

which agrees with the binomial law. Differentiating or expanding $M_K$ recovers its moments.

For a Poisson variable,

$$
M_N(t)=\sum_{k=0}^\infty e^{tk}e^{-\lambda}\frac{\lambda^k}{k!}
=\exp(\lambda(e^t-1)).
$$

Thus the sum of two independent Poisson variables of parameters $\lambda_1,\lambda_2$ has MGF $\exp((\lambda_1+\lambda_2)(e^t-1))$, the MGF of Poisson$(\lambda_1+\lambda_2)$. Equality of MGFs on a neighborhood of zero uniquely identifies the law (a transform uniqueness theorem, stated here without proof).

### 19.11.2 Exponential and normal

For $X\sim\operatorname{Exponential}(\lambda)$,

$$
M_X(t)=\int_0^\infty e^{tx}\lambda e^{-\lambda x}\,dx
=\frac{\lambda}{\lambda-t},\qquad t<\lambda.
$$

It is infinite for $t\ge\lambda$. Differentiating at zero gives $1/\lambda$ and $2/\lambda^2$.

For $Z\sim\mathcal N(0,1)$,

$$
\begin{aligned}
M_Z(t)
&=\frac1{\sqrt{2\pi}}\int_{\mathbb R}e^{tz-z^2/2}\,dz\\
&=e^{t^2/2}\frac1{\sqrt{2\pi}}\int_{\mathbb R}e^{-(z-t)^2/2}\,dz\\
&=e^{t^2/2}.
\end{aligned}
$$

Completing the square has converted the integral into a shifted normalized Gaussian density. For $X=\mu+\sigma Z$, $M_X(t)=e^{\mu t+\sigma^2t^2/2}$ for all real $t$.

### 19.11.3 Cumulants and log transforms

The cumulant-generating function is $K_X(t)=\log M_X(t)$ where finite. Differentiation yields

$$
K_X'(0)=\mu,\qquad K_X''(0)=\sigma^2.
$$

Indeed $K'=M'/M$ and $K''=M''/M-(M'/M)^2$; at zero $M=1$.

For independent sums, log MGFs add. Log transforms also avoid numerical overflow when multiplying many positive factors, so they are natural for computational calculations of tail bounds.

### 19.11.4 A limitation: moments and MGFs are not equivalent

A lognormal variable $X=e^Z$, where $Z$ is a standard Gaussian, has finite positive integer moments $E[X^k]=E[e^{kZ}]=e^{k^2/2}$. Yet its MGF $E[e^{tX}]$ diverges for every $t>0$. The exponent $te^z-z^2/2$ tends to positive infinity rapidly as $z\to\infty$, so the integrand is not integrable. Thus all finite moments do not guarantee an MGF finite near zero.

The **characteristic function**

$$
\varphi_X(t)=E[e^{itX}]
$$

always exists for real $t$ because $|e^{itX}|=1$. It uniquely determines the distribution and is useful for convergence theorems even when MGFs do not exist. Like MGFs, characteristic functions multiply for independent sums. Chapter 19 uses this fact to outline the classical central limit theorem without assuming exponential moments.

---

## 19.12 Markov, Chebyshev and one-sided bounds

Exact tail probabilities may be expensive or impossible to calculate when only moments are specified. Probability inequalities give guaranteed conservative bounds under their stated assumptions.

### 19.12.1 Markov's inequality

Let $X\ge0$ and $a>0$. Pointwise $X\ge a\mathbf1_{\{X\ge a\}}$. Taking expectations,

$$
E[X]\ge aP(X\ge a),
\quad\Rightarrow\quad
\boxed{P(X\ge a)\le E[X]/a.}
$$

If $E[X]=\infty$ this bound is vacuous. If the ratio exceeds one, the trivial upper bound one is stronger.

Example: suppose nonnegative resource demand has mean 20 units. The probability of demand at least 100 units is at most 0.2. This is a rigorous moment-based guarantee, but it may be loose. Without a distribution or further moments, sharper estimates need additional assumptions.

The inequality is tight in a simple two-point law: with $P(X=a)=p$ and $P(X=0)=1-p$, $E[X]/a=p=P(X\ge a)$.

### 19.12.2 Chebyshev's inequality

For finite mean $\mu$ and variance $\sigma^2$, apply Markov's inequality to $(X-\mu)^2$:

$$
\boxed{P(|X-\mu|\ge r)\le\frac{\sigma^2}{r^2}},\quad r>0.
$$

The event $|X-\mu|\ge r$ is precisely the event that the square is at least $r^2$.

In standardized units, $P(|X-\mu|\ge k\sigma)\le1/k^2$ when $\sigma>0$. Even without knowing the shape of the distribution, at least 75% of mass lies within fewer than two standard deviations (the strict interior probability is at least 0.75). At three standard deviations, the bound gives at least $8/9$ inside. These are not the approximate 95% and 99.7% Gaussian rules; those depend on the Gaussian law.

For the mixture of Section 19.10 ($\mu=14$, $\sigma^2=484$), the probability of latency at least 80 ms is bounded by $484/(80-14)^2\approx0.11111$. The actual mixture survival at 80 ms is $0.9e^{-8}+0.1e^{-1.6}\approx0.02049$. The bound is conservative, but it was obtained using only mean and variance.

### 19.12.3 Cantelli's inequality: one-sided deviations

When only upper-tail risk matters, a one-sided extension can be sharper. Let $Z=X-\mu$ and $r>0$. For $b\ge0$, on $Z\ge r$ we have $(Z+b)^2\ge(r+b)^2$. Markov gives

$$
P(Z\ge r)\le\frac{E[(Z+b)^2]}{(r+b)^2}
=\frac{\sigma^2+b^2}{(r+b)^2}.
$$

Choose $b=\sigma^2/r$ to obtain

$$
\boxed{P(X-\mu\ge r)\le\frac{\sigma^2}{\sigma^2+r^2}.}
$$

If $\sigma=0$ the variable is constant almost surely and the result holds directly. For the preceding example the bound is $484/(484+4356)=0.1$. It improves on Chebyshev but still exceeds the exact tail.

| Information available | Example method |
|---|---|
| Nonnegative variable and mean | Markov |
| Mean and finite variance | Chebyshev, Cantelli |
| Finite exponential moments | Chernoff |
| Full probability law | Exact integration/summation or validated numerical evaluation |

A conservative bound is particularly useful when a guarantee is required and the distribution family has not been justified. But failure of a bound to satisfy a target does not prove that the true probability exceeds the target.

---

## 19.13 Jensen's inequality and nonlinear costs

### 19.13.1 Convexity

A function $g$ on a convex domain is convex if

$$
g(\theta x+(1-\theta)y)\le\theta g(x)+(1-\theta)g(y),
\qquad0\le\theta\le1.
$$

Geometrically the graph lies below its chords. For differentiable convex functions on a suitable interval, the tangent line at $m$ lies below the graph:

$$
g(x)\ge g(m)+g'(m)(x-m).
$$

This is a consequence of convexity; Volume II develops equivalent formulations and first-order conditions.

### 19.13.2 Jensen's inequality

For an integrable random variable $X$ taking values in the domain of a convex $g$, under the conditions that the expectations are well-defined,

$$
\boxed{g(E[X])\le E[g(X)].}
$$

A proof for differentiable convex $g$ with mean in the interior uses the supporting line at $m=E[X]$:

$$
E[g(X)]\ge g(m)+g'(m)E[X-m]=g(m).
$$

For general convex functions, a supporting affine function under appropriate domain conditions gives the same reasoning; for a finite discrete case repeated application of the definition directly proves the inequality. Concave functions reverse the inequality (apply it to $-g$).

For strictly convex $g$ and integrable costs, Jensen's inequality is strict unless $X$ is constant almost surely (on the relevant interval). If $g$ has affine segments, equality can occur for a nonconstant $X$ supported on such a segment.

### 19.13.3 Worked examples

With $g(x)=x^2$, Jensen says $(E[X])^2\le E[X^2]$, precisely nonnegativity of variance.

For the two policies from Section 19.1, using squared latency as an illustrative nonlinear cost,

$$
E[T_A^2]=2500,\qquad
E[T_B^2]=0.9(400)+0.1(102400)=10600.
$$

Although both mean latencies are 50, their average squared losses differ by 8100 ms². Evaluating the cost only at the mean would understate Policy B's cost.

For positive integrable $X$ with integrable $\log X$, concavity of $\log$ gives $E[\log X]\le\log E[X]$. For a simple variable equal to 1 or 4 with equal probability, the left side is $\log2\approx0.6931$ while the right side is $\log2.5\approx0.9163$.

### 19.13.4 Capacity and nonlinear penalties

Let random resource demand $D$ have mean 8 and capacity 10. The overload penalty $g(d)=\max(0,d-10)$ is convex. Evaluating $g(E[D])$ yields zero. Yet if $D$ equals 4 or 12 with probability 1/2, the actual expected penalty is 1. This is a case of Jensen's inequality where a model based solely on the expected input produces a genuinely misleading objective.

This is a crucial modelling lesson for optimization under uncertainty:

$$
E[f(x,W)]\ne f(x,E[W])
$$

in general. If the cost is convex in $W$, replacing it by its mean can systematically understate expected cost. The converse direction holds for concave functions. Nonconvex costs have no universal Jensen direction.

---

## 19.14 Exponential concentration and Chernoff bounds

### 19.14.1 Exponentiate and apply Markov

For $s>0$, the event $X\ge a$ implies $e^{sX}\ge e^{sa}$. If the MGF is finite at $s$,

$$
P(X\ge a)\le e^{-sa}M_X(s).
$$

The right-hand side depends on a freely chosen positive $s$. Minimizing it gives the Chernoff bound:

$$
\boxed{P(X\ge a)\le \inf_{s>0}e^{-sa}M_X(s),}
$$

where infinite terms contribute no useful bound. A lower-tail counterpart follows by applying the upper-tail bound to $-X$.

The optimization is one-dimensional in many examples. In log space the objective is $K_X(s)-sa$, avoiding unnecessary exponentiation until the final step.

### 19.14.2 Poisson tail example

For Poisson$(\lambda)$, the log bound is $\lambda(e^s-1)-sa$. Differentiate: $\lambda e^s-a$. When $a>\lambda$, the stationary point $s^*=\log(a/\lambda)>0$ minimizes the convex expression. Substituting gives

$$
P(N\ge a)\le\exp[-a\log(a/\lambda)+a-\lambda].
$$

If $\lambda=5$ and $a=12$, the bound is $\exp[-12\log(12/5)+7]\approx0.03002$. An exact sum of Poisson masses gives a probability near 0.00545. The exponential inequality is conservative but considerably sharper here than Chebyshev's bound $5/49\approx0.10204$.

A larger deviation can make the improvement substantial. The MGF contains more information than just the first two moments, and exponential tilting exploits it.

### 19.14.3 Hoeffding's inequality (statement)

For independent random variables $X_i$ satisfying $a_i\le X_i\le b_i$ almost surely,

$$
P\left(\sum_{i=1}^n(X_i-E[X_i])\ge t\right)
\le\exp\left(-\frac{2t^2}{\sum_i(b_i-a_i)^2}\right)
$$

for $t>0$ when the denominator is positive. Applying the inequality to the negative sum and taking a union bound gives a two-sided bound.

For independent $X_i\in[0,1]$ with common mean $\mu$, the sample mean satisfies

$$
P(|\bar X_n-\mu|\ge\epsilon)\le2e^{-2n\epsilon^2}.
$$

The proof uses a bound on the log MGF of a bounded centered variable (Hoeffding's lemma), independence of terms, and the Chernoff optimization. We state the general inequality rather than derive the lemma here.

To guarantee a two-sided deviation probability at most $\delta$ under these assumptions, take

$$
n\ge\frac{\log(2/\delta)}{2\epsilon^2}.
$$

For absolute estimation error $\epsilon=0.02$ and failure probability $\delta=0.05$, the formula gives $\lceil\log(40)/0.0008\rceil=4612$ independent bounded observations. It is a sufficient bound, not the exact minimal sample size and not a guarantee for correlated or changing workload observations.

### 19.14.4 Bounds and assumptions

Concentration theorems may require boundedness, exponential moments, independence or another quantitative dependence condition. A heavy-tailed latency law may have neither a useful upper MGF nor a finite variance, and sequential measurements may be correlated. In such cases blindly applying a Chernoff or Gaussian bound can produce unjustified confidence.

Choose the theorem to match the mathematical model. If assumptions are unverified, state the result as conditional on those assumptions.

---
## 19.15 Modes of probabilistic convergence

Classical convergence concerns a deterministic sequence. Here each $X_n$ is a random variable. We distinguish convergence of individual sample paths, convergence of errors with high probability, convergence of expected errors and convergence of laws.

### 19.15.1 Almost-sure convergence

Let $X_1,X_2,\ldots,X$ be defined on a common probability space. Then

$$
X_n\xrightarrow{\mathrm{a.s.}}X
\quad\Longleftrightarrow\quad
P(\{\omega:\lim_{n\to\infty}X_n(\omega)=X(\omega)\})=1.
$$

For almost every outcome, the entire numerical sequence converges. The exceptional set can be nonempty but must have probability zero. The rate and index after which errors stay small may depend on the particular outcome.

Example: let $U$ be uniform on $(0,1)$ and $X_n=\mathbf1_{\{U\le1/n\}}$. For each $u>0$, there exists a sufficiently large $n$ such that $1/n<u$, after which $X_n=0$. Thus $X_n\to0$ almost surely. Yet $P(X_n=1)=1/n>0$ for every $n$. Almost-sure convergence does not mean exact equality with the limit at any fixed index.

### 19.15.2 Convergence in probability

On a common space,

$$
X_n\xrightarrow{P}X
\quad\Longleftrightarrow\quad
P(|X_n-X|>\epsilon)\to0
\qquad\text{for every }\epsilon>0.
$$

This says the probability of a nontrivial error at index $n$ vanishes. It does not directly require errors to stop occurring along every typical infinite realization.

Example: let independent $B_n$ have Bernoulli$(1/n)$ laws for $n\ge2$. Then $P(|B_n|>1/2)=1/n\to0$, so $B_n\to0$ in probability. But infinitely many ones occur almost surely, by the second Borel–Cantelli lemma, since $\sum_nP(B_n=1)=\infty$ and the events are independent. Therefore the sequence does not converge almost surely.

To see the infinitely-many-ones result directly in this special case, the probability of no ones from $m$ through $N$ equals

$$
\prod_{n=m}^N(1-1/n)=\frac{m-1}{N}\to0.
$$

For every integer $m\ge2$, the probability of no ones ever after $m$ is zero. A countable union of those zero-probability events remains null. This illustrates why almost-sure and in-probability convergence are genuinely different.

### 19.15.3 Convergence in mean ($L^p$)

For $p\ge1$ with the appropriate finite $p$-moments,

$$
X_n\xrightarrow{L^p}X
\quad\Longleftrightarrow\quad
E[|X_n-X|^p]\to0.
$$

For $p=1$, this is convergence in mean absolute error. For $p=2$, it is mean-square convergence; the root mean square error is the $L^2$ norm of the difference.

Markov gives

$$
P(|X_n-X|>\epsilon)\le \frac{E|X_n-X|^p}{\epsilon^p}\to0,
$$

so $L^p$ convergence implies convergence in probability. For $p\ge q\ge1$, Jensen's inequality applied to the convex power $p/q$ yields $\|Z\|_q\le\|Z\|_p$ (for finite norms on a probability space). Thus $L^2$ convergence implies $L^1$ convergence.

The reverse implications fail. Let $U$ be uniform on $(0,1)$ and $X_n=n\mathbf1_{\{U<1/n\}}$. As above $X_n\to0$ almost surely and in probability, but $E|X_n|=1$ for every $n$, and $E[X_n^2]=n$. The errors become rare but huge, preventing convergence in expected absolute error or mean square.

This example explains why convergence in probability does not guarantee convergence of expectations. Uniform integrability, suitable domination or $L^1$ convergence can justify taking limits inside expectations; small probabilities alone cannot.

### 19.15.4 Convergence in distribution

Let $F_n$ be the CDF of $X_n$ and $F$ be the CDF of $X$. Then

$$
X_n\xrightarrow{d}X
\quad\Longleftrightarrow\quad
F_n(x)\to F(x)
\quad\text{at each continuity point of }F.
$$

This concerns laws, not how individual variables are coupled. Variables may even be defined on different probability spaces.

Example: let $U$ take values $-1,1$ with equal probability and let $X_n=(-1)^nU$. Every $X_n$ has the same distribution as $U$, so $X_n\to U$ in distribution. The sequence alternates sign along each sample path and does not converge almost surely or in probability to $U$. The latter fails because for odd indices the absolute difference is 2 with probability one.

Convergence in distribution does not require CDF convergence at a discontinuity of the limiting CDF. If $X_n=1/n$ deterministically, then $X_n\to0$ in all the modes discussed here. Nevertheless $F_n(0)=0$ while $F(0)=1$. Zero is a discontinuity of the limiting point-mass CDF, so this is no contradiction.

### 19.15.5 Implications and proofs

~~~text
almost sure  ────────┐
                    ├──> in probability ───> in distribution
L² ───> L¹ ─────────┘
~~~

More generally $L^p$ implies $L^q$ for $p\ge q\ge1$. Almost-sure convergence and $L^p$ convergence do not imply each other in general. The independent Bernoulli example converges in every finite $L^p$ to zero but not almost surely.

Why does almost-sure convergence imply convergence in probability? For fixed $\epsilon>0$, the tail-union events

$$
A_m=\bigcup_{n\ge m}\{|X_n-X|>\epsilon\}
$$

decrease as $m$ grows. Their intersection is the event of infinitely many large errors, which is null by almost-sure convergence. Continuity of probability gives $P(A_m)\to0$. Since $P(|X_m-X|>\epsilon)\le P(A_m)$, convergence in probability follows.

To see why convergence in probability implies convergence in distribution, for any $x$ and $\epsilon>0$,

$$
P(X\le x-\epsilon)-P(|X_n-X|>\epsilon)
\le P(X_n\le x)
\le P(X\le x+\epsilon)+P(|X_n-X|>\epsilon).
$$

If $|X_n-X|\le\epsilon$, an outcome with $X\le x-\epsilon$ must have $X_n\le x$; an outcome with $X_n\le x$ must have $X\le x+\epsilon$. Take limits as $n\to\infty$ and then $\epsilon\downarrow0$ at a continuity point of the CDF.

A useful special case reverses the last implication: if $X_n\to c$ in distribution for a constant $c$, then $X_n\to c$ in probability. The CDF around $c-\epsilon,c+\epsilon$ makes the probability outside a neighborhood vanish.

### 19.15.6 Continuous mapping and interchange of limits

The continuous mapping theorem states that if $X_n\to X$ in distribution, then $g(X_n)\to g(X)$ in distribution when $g$ is continuous at $X$ almost surely. Analogous statements hold for almost-sure convergence and convergence in probability (with variables defined on a common space).

This theorem allows nonlinear functions of estimates to inherit convergence, provided the function is regular at the limit. For example if $\widehat p_n\to p>0$ in probability, then $1/\widehat p_n\to1/p$ in probability if the reciprocal is defined appropriately on the rare zero-estimate events. At $p=0$ the inverse is not continuous; no such finite conclusion follows.

The dominated convergence theorem gives a different result: if $X_n\to X$ almost surely and $|X_n|\le Y$ for an integrable random variable $Y$, then $E|X_n-X|\to0$ and $E[X_n]\to E[X]$. Domination prevents the rare-large-value problem demonstrated earlier. Monotone convergence handles increasing nonnegative variables without a finite dominating variable.

These theorems clarify which interchanges of limits and expectations are justified instead of assuming that every limit commutes with an integral.

---

## 19.16 The law of large numbers

### 19.16.1 A question about repeated measurements

Suppose $X_1,\ldots,X_n$ are observations drawn independently from a common law with finite mean $\mu$. Their average is

$$
\bar X_n=\frac1n\sum_{i=1}^n X_i.
$$

The law of large numbers describes why the sample average becomes a reliable estimator of the population mean. It does not say the individual observations become less variable, and it does not eliminate model misspecification.

If the common law has finite variance $\sigma^2$, linearity and independence give

$$
E[\bar X_n]=\mu,\qquad
\operatorname{Var}(\bar X_n)=\frac{\sigma^2}{n}.
$$

The standard deviation of the average is $\sigma/\sqrt n$. It is often called the standard error of the sample mean; it concerns variability of the mean across experiments, not variability of the underlying observations.

### 19.16.2 Weak law with a finite-variance proof

Assume independent identically distributed (i.i.d.) observations with finite variance. By Chebyshev,

$$
P(|\bar X_n-\mu|\ge\epsilon)\le
\frac{\sigma^2}{n\epsilon^2}.
$$

For any fixed $\epsilon>0$ the right side tends to zero. Hence

$$
\boxed{\bar X_n\xrightarrow{P}\mu.}
$$

The proof also yields $L^2$ convergence since $E[(\bar X_n-\mu)^2]=\sigma^2/n\to0$.

The classical weak law is more general: i.i.d. integrable variables (finite absolute first moment) also satisfy it, even without finite variance. That stronger statement requires another argument (e.g. truncation or the strong law below). Do not treat finite variance as necessary for the weak law merely because we used it in the elementary proof.

### 19.16.3 Strong law

The classical i.i.d. strong law of large numbers states that if $E|X_1|<\infty$, then

$$
\boxed{\bar X_n\xrightarrow{\mathrm{a.s.}}\mu.}
$$

Almost every infinite sequence of observations has a sample average converging to the population mean. The strong law implies the weak law; it is not obtained merely by observing convergence of the variance to zero.

To illustrate the extra argument needed, we prove a special version for i.i.d. nonnegative finite-variance observations. Let $S_n=\sum_iX_i$ and use the weak-law bound at indices $n=k^2$. For any $\epsilon>0$,

$$
\sum_{k=1}^\infty P(|\bar X_{k^2}-\mu|\ge\epsilon)
\le\frac{\sigma^2}{\epsilon^2}\sum_{k=1}^\infty\frac1{k^2}<\infty.
$$

The first Borel–Cantelli lemma (which does not require independence of these events) says only finitely many of these deviations occur almost surely. Apply the statement to the countable sequence $\epsilon=1/j$ to get $\bar X_{k^2}\to\mu$ almost surely.

Now if $k^2\le n\le(k+1)^2$, nonnegativity makes partial sums nondecreasing:

$$
\frac{S_{k^2}}{(k+1)^2}\le\frac{S_n}{n}\le\frac{S_{(k+1)^2}}{k^2}.
$$

The lower term equals $\bar X_{k^2}k^2/(k+1)^2$; the upper term equals $\bar X_{(k+1)^2}(k+1)^2/k^2$. Both approach $\mu$, so the squeeze theorem establishes convergence for all indices. Signed finite-variance variables can be split into nonnegative positive and negative parts. The full integrable version is stated here without its more general proof.

### 19.16.4 Relative frequencies as averages

If $A$ is an event with probability $p$ under the generating law, define $I_i$ as its indicator in the $i$-th independent replication. Then $\widehat p_n=\frac1n\sum I_i$ is the relative frequency and

$$
E[\widehat p_n]=p,\qquad
\operatorname{Var}(\widehat p_n)=\frac{p(1-p)}n.
$$

Under i.i.d. replication, the strong law gives $\widehat p_n\to p$ almost surely. This explains the connection between probability and long-run frequency without using observed frequency as the axiomatic definition of probability.

For $p=0.02$ and $n=10,000$, the standard error is $\sqrt{0.02(0.98)/10000}=0.0014$. The typical random scale of error is about 0.14 percentage points, not 1.4% of all outcomes or a universally guaranteed bound.

### 19.16.5 What happens when assumptions fail?

- **Shared regime:** draw a random $R$ once and then generate independent observations conditional on $R$. The conditional strong law can imply $\bar X_n\to E[X\mid R]$ almost surely rather than the unconditional mean. More samples in that regime do not explore other regimes.
- **Nonstationarity:** if $X_i$ have means $\mu_i$ that change over time, the expected average is $\frac1n\sum_i\mu_i$. It need not represent the current mean $\mu_n$.
- **Heavy tails:** if $E|X|<\infty$ but $\operatorname{Var}(X)=\infty$, the i.i.d. strong law still holds, but the finite-variance Chebyshev rate and classical CLT need not apply.
- **No mean:** the Cauchy law lacks an ordinary expectation; the classical i.i.d. LLN to a finite population mean does not apply.

This is why recording time, workload regime and dependence structure is essential for evaluating adaptive systems. More observations from the wrong distribution are not automatically better evidence about a target distribution.

---

## 19.17 The central limit theorem

The law of large numbers identifies the limiting value of the sample average. The central limit theorem describes the distribution of the remaining error after scaling.

### 19.17.1 Classical i.i.d. CLT

Let $X_1,X_2,\ldots$ be i.i.d. with finite mean $\mu$ and finite nonzero variance $\sigma^2$. Then

$$
\boxed{
Z_n=\frac{\sum_{i=1}^n X_i-n\mu}{\sigma\sqrt n}
=\frac{\sqrt n(\bar X_n-\mu)}{\sigma}
\xrightarrow{d}\mathcal N(0,1).
}
$$

This does not say that individual observations are Gaussian. It says the centered, scaled sum has a limiting standard normal distribution. The approximation often improves with sample size, but the necessary size depends on the generating law, especially skewness, heaviness of tails and the region of the distribution being approximated.

For large suitable $n$ one often writes, as an approximation,

$$
\bar X_n\approx \mathcal N\left(\mu,\frac{\sigma^2}{n}\right).
$$

The arrow in the theorem is a convergence statement for $Z_n$, not an exact identity for $\bar X_n$ at finite $n$.

### 19.17.2 Why the square-root scaling appears

The centered sum $S_n-n\mu$ has mean zero and variance $n\sigma^2$. Without rescaling, its random fluctuations grow in typical size proportional to $\sqrt n$. Dividing by $\sigma\sqrt n$ produces a variable of variance one.

The unscaled mean has variance $\sigma^2/n$ and converges toward $\mu$. Magnifying its error by $\sqrt n$ preserves nontrivial variability. The LLN and the CLT therefore describe complementary scales of the same process.

### 19.17.3 Characteristic-function proof outline

Standardize $Y_i=(X_i-\mu)/\sigma$, with mean zero and second moment one. Let $\varphi_Y(t)=E[e^{itY}]$.

The second-order expansion near zero is

$$
\varphi_Y(t)=1-\frac{t^2}{2}+o(t^2).
$$

Why is this valid with only a finite second moment? Write the exponential Taylor remainder after its quadratic term as $t^2Y^2r(tY)$, where $r(u)\to0$ as $u\to0$ and $r$ is bounded on the real line. The boundedness follows from the Taylor estimate near zero and the fact that $e^{iu}$ has modulus one for large $u$. Since $E[Y^2]<\infty$, dominated convergence gives a remainder $o(t^2)$. The linear term vanishes because $E[Y]=0$.

By independence,

$$
\varphi_{Z_n}(t)=[\varphi_Y(t/\sqrt n)]^n
=\left(1-\frac{t^2}{2n}+o(1/n)\right)^n\to e^{-t^2/2}.
$$

The limiting function is the characteristic function of the standard normal. Lévy's continuity theorem states that under the appropriate continuity-at-zero condition, pointwise convergence of characteristic functions to that characteristic function implies convergence in distribution. Applying it completes the proof outline. We use this transform theorem as an accepted result rather than proving its analytic details.

The MGF proof follows a parallel route when the MGF is finite near zero, but it would inadvertently impose an unnecessary additional assumption on the classical CLT. Characteristic functions handle the general finite-variance case.

### 19.17.4 Worked example: aggregate request count

For $K$ binomial$(n,p)$ with $n=1000$, $p=0.1$, mean is 100 and standard deviation $\sqrt{90}\approx9.4868$. To approximate $P(K\ge120)$, use a continuity correction because the integer event corresponds to the continuous region above 119.5:

$$
P(K\ge120)\approx1-\Phi\left(\frac{119.5-100}{\sqrt{90}}\right)
=1-\Phi(2.0555)\approx0.0199.
$$

The normal approximation is reasonably close for many central binomial events with large expected counts of successes and failures. For extreme tails, rare-event probabilities or small counts, compute the exact binomial or choose an appropriate approximation. The continuity correction is a finite-sample technique, not part of the asymptotic CLT theorem.

### 19.17.5 Worked example: estimating mean service time

Suppose $n=400$ independent replicated service times have known mean 20 ms and known standard deviation 8 ms in the synthetic model. The standard error of the mean is $8/\sqrt{400}=0.4$ ms.

Under the normal approximation,

$$
P(|\bar T_n-20|\le0.8)\approx P(|Z|\le2)\approx0.9545.
$$

Chebyshev gives the guaranteed lower bound $1-(0.4)^2/(0.8)^2=0.75$ for the strict interior event, hence at least 0.75 for the displayed closed interval. The two answers differ because one is an approximately distributional evaluation and the other uses only the variance.

If the population standard deviation is unknown, an estimated standard error substitutes the sample standard deviation. With suitable assumptions this is asymptotically valid; for exactly normal i.i.d. samples a Student-$t$ result is available. Confidence intervals, coverage and estimation of unknown parameters are statistical inference topics; we introduce the distinction without developing a full inference course here.

### 19.17.6 Rates and practical limits

For i.i.d. variables with positive finite variance and finite absolute third central moment, the Berry–Esseen theorem provides an error bound of order $1/\sqrt n$ for CDF approximation of the standardized mean:

$$
\sup_x|P(Z_n\le x)-\Phi(x)|
\le\frac{C E|X-\mu|^3}{\sigma^3\sqrt n},
$$

where $C$ is a universal constant. The result is stated without proof. A large standardized third absolute moment leads to weak finite-$n$ guarantees; a bound on absolute CDF error may also be inadequate for tiny relative tail errors.

Convergence can be slow for skewed distributions. Dependence or non-identical laws can sometimes satisfy generalized CLTs, but the conditions and long-run variance change. A finite-variance CLT is not automatically applicable to heavy-tailed variables with infinite variance or to changing policies generating observations from different laws.

### 19.17.7 Delta method preview

If $\sqrt n(\widehat\theta_n-\theta)\xrightarrow{d}\mathcal N(0,\sigma^2)$ and $g$ is differentiable at $\theta$, then under the standard assumptions,

$$
\sqrt n(g(\widehat\theta_n)-g(\theta))
\xrightarrow{d}\mathcal N(0,[g'(\theta)]^2\sigma^2).
$$

Taylor's theorem gives the leading approximation $g(\widehat\theta_n)-g(\theta)\approx g'(\theta)(\widehat\theta_n-\theta)$. With convergence of the estimator and appropriate control of the remainder, Slutsky's theorem justifies the limit. If $g'(\theta)=0$, the displayed limit is degenerate and higher-order scaling may be needed.

For an estimated positive service time mean $m$, throughput proxy $g(m)=1/m$ has derivative $-1/m^2$. This shows how uncertainty in a mean can be propagated through a smooth nonlinear function. It also illustrates why uncertainty grows near denominators that approach zero. The reciprocal of an average is not the average reciprocal, so define the quantity being estimated before applying the method.

---

## 19.18 Monte Carlo estimation, experimental precision and dependence

### 19.18.1 From an integral to a sample average

Monte Carlo methods estimate expectations using simulated observations. If $W_i$ are i.i.d. draws from a known model and $g(W)$ is integrable,

$$
J=E[g(W)],\qquad
\widehat J_n=\frac1n\sum_{i=1}^n g(W_i).
$$

The LLN gives consistency and the classical CLT describes error when the integrand has finite nonzero variance. Increasing sample count by a factor of four halves the standard error, all else equal. Achieving ten times smaller error requires approximately 100 times as many independent draws. This is why variance reduction matters.

For example, to estimate an overload probability under a simulated workload, take $g(W)=\mathbf1_{\{D(W)>C\}}$. The mean of indicators estimates the probability. Its variance follows from Bernoulli moments. Zero observed overloads in $n$ simulations does not prove zero risk: if each replication has actual event probability $p$, the chance of zero observations is $(1-p)^n$.

### 19.18.2 Bias, variance and mean squared error

Let $\widehat\theta$ estimate a deterministic target $\theta$. Define bias as $E[\widehat\theta]-\theta$. For a square-integrable estimator,

$$
\operatorname{MSE}(\widehat\theta)=E[(\widehat\theta-\theta)^2]
=\operatorname{Var}(\widehat\theta)+\operatorname{Bias}(\widehat\theta)^2.
$$

An estimator can be unbiased but noisy; it can be biased but have small total squared error. More observations reduce variance under suitable assumptions but may leave bias intact. A wrong simulator or unrepresentative trace can make a precise estimate of the wrong quantity.

Distinguish simulation error from parameter uncertainty, modelling error and numerical approximation. Reporting only Monte Carlo standard error gives incomplete uncertainty accounting when the generating law is itself estimated.

### 19.18.3 Sample variance and why $n-1$ appears

Given i.i.d. observations with finite variance and $n\ge2$, define

$$
s_n^2=\frac1{n-1}\sum_{i=1}^n(X_i-\bar X_n)^2.
$$

The expectation of the unnormalized sum can be found by expanding around the true mean:

$$
\sum_i(X_i-\bar X_n)^2
=\sum_i(X_i-\mu)^2-n(\bar X_n-\mu)^2.
$$

Take expectations to obtain $n\sigma^2-n(\sigma^2/n)=(n-1)\sigma^2$. Dividing by $n-1$ makes $s_n^2$ unbiased for the population variance under the assumptions. Dividing by $n$ instead describes the variance of the empirical distribution itself, or may be used in particular estimators. The divisor depends on the target and inference model.

The estimated standard error of the sample mean is $s_n/\sqrt n$ for appropriate independent observations. Notice that $s_n$ itself does not in general become exactly unbiased by taking a square root of the unbiased variance estimator.

### 19.18.4 Dependence over time

For a weakly stationary square-integrable sequence with common mean and autocovariance $\gamma_k=\operatorname{Cov}(X_t,X_{t+k})$, variance of the average is

$$
\operatorname{Var}(\bar X_n)=\frac1{n^2}\left[n\gamma_0+2\sum_{k=1}^{n-1}(n-k)\gamma_k\right].
$$

There are $n-k$ pairs at lag $k$. Positive autocovariances inflate the sampling variance. If the autocovariances are absolutely summable,

$$
n\operatorname{Var}(\bar X_n)\to\gamma_0+2\sum_{k=1}^{\infty}\gamma_k.
$$

This follows by rewriting the sum with weights $1-k/n$ and applying dominated convergence to the summable terms. It is a variance result, not a general dependent-data CLT. Establishing such a CLT requires more assumptions.

For an illustrative correlation model $\gamma_k=\sigma^2 r^k$ with $|r|<1$, the limiting variance factor is $\sigma^2(1+r)/(1-r)$. With $r=0.8$, it is $9\sigma^2$, so for long traces the standard error is roughly three times the independent-data standard error. An effective sample size approximation is $n/9$ under this specific model. It is not an all-purpose correction for every correlated trace.

### 19.18.5 Paired experiments and common random numbers

To compare two policies, use the same randomly generated workload in each replication if that represents the target comparison. Let costs be $C_A,C_B$. Estimate their mean difference by $D=C_A-C_B$. Then

$$
\operatorname{Var}(D)=\operatorname{Var}(C_A)+\operatorname{Var}(C_B)
-2\operatorname{Cov}(C_A,C_B).
$$

If both policies tend to experience higher costs on difficult workloads, pairing creates positive covariance and may reduce the variance of their difference. It may increase variance if the covariance is negative, so validate the design. Replications should remain independent across scenarios if using the simple i.i.d. analysis.

For example, with variances 16 and 25 and covariance 15, the paired difference variance is 11 rather than 41 for independent draws. With 100 independent pairs, standard errors are $\sqrt{11/100}\approx0.332$ versus $\sqrt{41/100}\approx0.640$ cost units.

Pairing is not an excuse to reuse the same noisy test trace as training or tuning data. The comparison still needs representative held-out workloads and a suitable target.

---

## 19.19 Applied project: evaluating a regime-adaptive execution policy

This project illustrates how the chapter's mathematics connects to engineering research. All values below are deliberately synthetic and do not represent measured Ola-RT behavior or a recommended implementation.

### 19.19.1 Scenario and loss model

Consider independent experimental workload windows. Each window has a regime $R$, normal with probability 0.8 and overloaded with probability 0.2. A fixed policy and an adaptive policy are evaluated on each *same* window. Their costs incorporate a hypothetical latency penalty and a charged switching cost.

| Regime | Probability | Fixed cost | Adaptive cost | Adaptive minus fixed |
|---|---:|---:|---:|---:|
| Normal | 0.8 | 10 | 12 | 2 |
| Overloaded | 0.2 | 35 | 20 | -15 |

The adaptive policy costs 2 more in normal conditions, but saves 15 in overload. Under this law,

$$
E[C_F]=0.8(10)+0.2(35)=15,\qquad
E[C_A]=0.8(12)+0.2(20)=13.6.
$$

The expected cost difference is -1.4 units per window (adaptive lower), not an improvement in every window.

Let $p$ be the overload probability. The expected cost difference is $2(1-p)-15p=2-17p$. The expected-cost break-even point is $p=2/17\approx0.11765$. A shift in workload distribution across that boundary changes the preferred policy under this toy one-step objective. This does not account for future-state consequences of choosing a policy, constraints or detection uncertainty.

### 19.19.2 Paired variability and uncertainty

The paired difference $D$ has mean -1.4 and

$$
E[D^2]=0.8(4)+0.2(225)=48.2,\qquad
\operatorname{Var}(D)=48.2-1.96=46.24.
$$

The standard deviation is 6.8. For 100 independent windows, the standard error of the mean difference is 0.68. The approximate normal error interval of width 1.96 standard errors on either side of the mean is about ±1.333. This scale is only an illustrative calculation under the assumed law, not an empirical interval for the runtime.

For the individual costs, the fixed variance is $0.8(10-15)^2+0.2(35-15)^2=100$. The adaptive variance is $0.8(12-13.6)^2+0.2(20-13.6)^2=10.24$. Their covariance is 32, yielding $100+10.24-64=46.24$ as expected. Independent comparisons would instead have variance 110.24.

### 19.19.3 Why the sampling unit matters

Suppose the regime is drawn once for each experiment and remains fixed through 100 requests. Those requests are not 100 independent regime draws. If there is negligible within-window variability, the mean cost difference converges to 2 or -15 depending on the initial regime even as number of requests tends to infinity. Repeating independent windows rather than requests within one window is needed to estimate the regime-weighted difference with the elementary i.i.d. analysis.

For an actual regime-adaptive system with workload transitions, switching costs and persistent queues, the cost of one window can depend on earlier policy choices. The correct experimental unit may be an independent trace with warm-up, initial state, and a fixed evaluation horizon. One should model the dependent structure before computing uncertainty.

### 19.19.4 Turning the toy example into a research experiment

1. Specify objective units, feasibility conditions and cost treatment for policy changes.
2. Generate or select independent traces representing the intended distribution of operating conditions, including rare regimes.
3. Apply both policies to each trace with identical exogenous arrivals while allowing each its own endogenous state evolution.
4. Record paired cost differences, latency percentiles, overload counts, memory feasibility, switching counts and relevant transitions.
5. Examine conditional metrics by regime and compare them with aggregate metrics using total expectation and total variance.
6. Quantify sample variability across experimental units; check dependence and outlier sensitivity before using normal approximations.
7. Report parameter sensitivity and model limitations. Do not treat a statistically precise result for one synthetic law as a persistent advantage across deployments.

The mathematical objective of an adaptive decision system must be defined in terms of costs over the relevant horizon and information available at decision time. Later volumes establish formal dynamic programming and stochastic optimization frameworks. This project supplies the measurement discipline needed to evaluate them.

---
## 19.20 Computational laboratory

All five standalone experiments use the Python standard library. They are constructed for conceptual clarity and reproducibility. Analytical formulas serve as test oracles where possible. Statistical checks in particular are illustrations under fixed seeds, not universal guarantees.

### Lab 1 — Exact finite moments and total variance

Use rational probabilities and exact arithmetic to compute moments of a discrete joint law. Verify linearity, covariance and total variance independently.

~~~python
from fractions import Fraction as F

joint = {
    (1,1): F(60,100),
    (1,4): F(10,100),
    (4,1): F(10,100),
    (4,4): F(20,100),
}
assert sum(joint.values()) == 1
assert all(p >= 0 for p in joint.values())

def expectation(g):
    return sum((g(x,y)*p for (x,y),p in joint.items()), F(0))

mx = expectation(lambda x,y: x)
my = expectation(lambda x,y: y)
vx = expectation(lambda x,y: (x-mx)**2)
vy = expectation(lambda x,y: (y-my)**2)
cov = expectation(lambda x,y: (x-mx)*(y-my))
assert mx == my == F(19,10)
assert vx == vy == F(189,100)
assert cov == F(99,100)

ms = expectation(lambda x,y: x+y)
vs = expectation(lambda x,y: (x+y-ms)**2)
assert ms == mx+my
assert vs == vx+vy+2*cov == F(576,100)

within = between = F(0)
for y in sorted({y for x,y in joint}):
    py = sum(p for (a,b),p in joint.items() if b==y)
    cond = {x:p/py for (x,b),p in joint.items() if b==y}
    assert sum(cond.values()) == 1
    cm = sum(x*p for x,p in cond.items())
    cv = sum((x-cm)**2*p for x,p in cond.items())
    within += py*cv
    between += py*(cm-mx)**2

assert within+between == vx
print("means:",mx,my,"covariance:",cov,"sum variance:",vs)
print("conditional variance decomposition:",within,between)
~~~

The exact arithmetic removes floating-point uncertainty from a tiny model. The conditional decomposition is a separate calculation, not merely verification by reusing the same variance identity.

### Lab 2 — Stable online mean and variance

Computing sample variance as a raw second moment minus the square of a mean can suffer catastrophic cancellation. Welford's recurrence updates a centered second-moment accumulator.

Suppose $n$ observations have mean $m_n$ and centered sum $M_{2,n}=\sum_{i=1}^n(x_i-m_n)^2$. Add value $x$ and set $\delta=x-m_n$:

$$
m_{n+1}=m_n+\frac{\delta}{n+1},
\qquad
M_{2,n+1}=M_{2,n}+\delta(x-m_{n+1}).
$$

To derive the second identity, expand each old deviation around $m_n$ plus the mean shift. The cross term for the old observations vanishes since $\sum_i(x_i-m_n)=0$. The old contribution gains $n(m_{n+1}-m_n)^2$, and the new deviation contributes $(x-m_{n+1})^2$. Their sum equals $\delta(x-m_{n+1})$. The resulting algorithm uses constant storage and is usually dramatically more stable than the raw-moment approach, though finite-precision error remains.

~~~python
import math
import statistics
from fractions import Fraction

class OnlineMoments:
    def __init__(self):
        self.n=0
        self.mean=0.0
        self.m2=0.0

    def add(self,x):
        x=float(x)
        if not math.isfinite(x):
            raise ValueError("nonfinite observation")
        self.n+=1
        delta=x-self.mean
        self.mean+=delta/self.n
        self.m2+=delta*(x-self.mean)

    def sample_variance(self):
        if self.n<2:
            raise ValueError("at least two observations required")
        return self.m2/(self.n-1)

xs=[10**12+i for i in [-2,-1,0,1,2]]*100
obj=OnlineMoments()
for x in xs:
    obj.add(x)

n=len(xs)
exact=sum(Fraction(x-10**12)**2 for x in xs)/(n-1)
naive=(math.fsum(float(x)*float(x) for x in xs)
       -math.fsum(xs)**2/n)/(n-1)
ref=statistics.variance(xs)
assert math.isclose(float(exact),ref,rel_tol=1e-15)
assert math.isclose(obj.sample_variance(),float(exact),rel_tol=1e-4)
assert not math.isclose(naive,float(exact),rel_tol=1e-3)
print("exact:",float(exact),"online:",obj.sample_variance(),"raw:",naive)
~~~

The example uses large offsets and very small variability. Even compensated summation of the raw moments cannot always rescue subtraction of nearly equal large quantities. A robust implementation may use a two-pass centered calculation when the full data are available or a carefully merged online accumulator for streaming data.

### Lab 3 — Probability inequalities and moment transforms

Compare exact Poisson tail probabilities and the Markov, Chebyshev, Cantelli and optimized Chernoff bounds. Also verify selected MGF identities numerically on moderate parameters.

~~~python
import math

def poisson_mass(rate,k):
    if k<0:
        return 0
    if rate==0:
        return float(k==0)
    return math.exp(-rate+k*math.log(rate)-math.lgamma(k+1))

rate, threshold = 5.0, 12
# For a moderate tail, sum positive terms directly.
# Terms beyond 150 are negligible here; not a general truncation bound.
tail=math.fsum(poisson_mass(rate,k) for k in range(threshold,151))
markov=rate/threshold
chebyshev=rate/(threshold-rate)**2
cantelli=rate/(rate+(threshold-rate)**2)
s=math.log(threshold/rate)
chernoff=math.exp(rate*math.expm1(s)-s*threshold)
bounds=[markov,chebyshev,cantelli,chernoff]
assert 0 < tail < min(bounds)
assert chernoff < cantelli < chebyshev < markov
print("Poisson exact to printed precision:",tail)
print("Markov, Chebyshev, Cantelli, Chernoff:",bounds)

for t in [-0.3,0.0,0.3]:
    numerical=math.fsum(math.exp(t*k)*poisson_mass(rate,k)
                         for k in range(151))
    theoretical=math.exp(rate*math.expm1(t))
    assert math.isclose(numerical,theoretical,rel_tol=1e-12)

eps,delta=.02,.05
required=math.ceil(math.log(2/delta)/(2*eps**2))
assert required==4612
assert 2*math.exp(-2*required*eps**2)<=delta
print("Hoeffding sufficient sample count:",required)
~~~

Notice that the exact tail is not calculated by subtracting rounded values near one. Directly summing the positive upper-tail terms is useful at these parameter values; more extreme cases require robust special-function algorithms and explicit control of truncation or round-off error.

### Lab 4 — LLN, CLT and rare errors

Compare repeated sample averages of exponential random variables with their known first and second moments. The experiment reports observed fluctuation scaling and CDF error at selected points, rather than declaring normality based on one sample.

~~~python
import math
import random
import statistics

rng=random.Random(19)
# Exponential(rate 1) has mean and variance 1.
replications=5000
sizes=[5,20,100]
cdf=lambda z: .5*math.erfc(-z/math.sqrt(2))
errors=[]
for n in sizes:
    averages=[math.fsum(rng.expovariate(1) for _ in range(n))/n
              for _ in range(replications)]
    mse=math.fsum((x-1)**2 for x in averages)/replications
    assert abs(n*mse-1)<.12
    standardized=[math.sqrt(n)*(x-1) for x in averages]
    max_error=max(abs(sum(x<=z for x in standardized)/replications-cdf(z))
                  for z in [-2,-1,0,1,2])
    errors.append(max_error)
    print(n,"n*MSE:",round(n*mse,4),
          "standardized mean:",round(statistics.mean(standardized),4),
          "grid CDF error:",round(max_error,4))
assert errors[-1]<errors[0]
assert errors[-1]<.06

# Rare, large errors: X_n=n with probability 1/n, else zero.
# These are exact moments, not Monte Carlo estimates of rare tails.
for n in [10,100,10000]:
    probability=1/n
    l1=probability*n
    l2_squared=probability*n*n
    assert math.isclose(l1,1)
    assert math.isclose(l2_squared,n)
    print("rare-error n:",n,"P(error>0.5):",probability,
          "mean absolute error:",l1)
~~~

The first part checks the LLN variance scaling on a known finite-variance law and illustrates the CLT. The last part demonstrates that a vanishing error probability can coexist with a nonvanishing expected error. A fixed finite simulation might miss the rare events entirely, which is why the analytically known moments are displayed.

**Extension:** compare lognormal, Pareto with shape 3, and Pareto with shape 1.5, using a consistent documented parameterization. In the last case the finite-variance CLT and finite variance-based standard error do not apply. Describe empirically observed differences without inferring a theorem from one seed.

### Lab 5 — Paired comparisons and shared regimes

Verify the expected policy difference and variance from paired observations; compare with independent sampling and with pseudo-replication inside a persistent regime.

~~~python
import math
import random
import statistics

rng=random.Random(119)

def fixed(overload):
    return 35.0 if overload else 10.0
def adaptive(overload):
    return 20.0 if overload else 12.0
def regime():
    return rng.random()<.2

replications=4000
n=80
paired_means=[]
independent_means=[]
for _ in range(replications):
    paired=[]
    separate=[]
    for _ in range(n):
        r=regime()
        paired.append(adaptive(r)-fixed(r))
        separate.append(adaptive(regime())-fixed(regime()))
    paired_means.append(math.fsum(paired)/n)
    independent_means.append(math.fsum(separate)/n)
pvar=statistics.variance(paired_means)
ivar=statistics.variance(independent_means)
assert abs(statistics.mean(paired_means)+1.4)<.06
assert abs(pvar*n-46.24)<5
assert abs(ivar*n-110.24)<9
print("paired average variance:",pvar,
      "independent average variance:",ivar)

# Sample a single regime per trace, then n requests all in that regime.
shared=[adaptive(r:=regime())-fixed(r) for _ in range(replications)]
shared_var=statistics.variance(shared)
assert abs(shared_var-46.24)<5
assert shared_var > n/2*pvar
print("shared-regime mean variance:",shared_var,
      "versus independent-window mean variance:",pvar)
~~~

The last calculation is equivalent to replicating the same deterministic regime cost $n$ times and averaging. Those copies do not decrease uncertainty across regimes. This intentionally extreme example exposes the experimental-unit error.

### Recorded verification results

All five Python examples were executed during preparation of the chapter. The results below serve as comparison points for reproducibility, not empirical claims about any production system.

| Laboratory | Observed result |
|---|---|
| Exact moments | Covariance 0.99; sum variance 5.76; total variance identity passed exactly |
| Stable online variance | Exact variance 2.004008; online 2.004024; raw subtraction returned 0 |
| Probability bounds | Poisson tail 0.005453; optimized Chernoff upper bound 0.030028 |
| LLN and CLT | Scaled MSE near 1 at all three sample sizes; selected-point CDF error fell from 0.0610 to 0.0178 |
| Paired evaluation | Paired mean variance 0.57273 versus independent 1.39804; shared-regime mean variance 46.42472 |

Small simulation differences across implementations and seeds are normal. Reproduce analytical identities separately from stochastic checks.

### MathCore implementation extension

Add the following components to the probability module developed in Chapter 18:

| Component | Required behavior |
|---|---|
| Exact discrete moments | Validate normalization, compute mean and central/raw moments |
| Conditional tables | Condition only on positive-probability groups; return mean and variance |
| Covariance | Compute centered cross products; validate symmetry and nonnegative quadratic forms within numerical tolerances |
| Streaming statistics | Explicit count, mean, second central accumulator, sample/population divisor conventions |
| Tail bounds | Validate moment existence assumptions, explicitly label bound versus estimated probability |
| Monte Carlo experiments | Record seed, generating law, replication unit, sample size and estimated errors |
| Convergence checks | Compare exact moments and simulation summaries; mark tests sensitive to finite sample variability |

Implement Python reference versions and consider Rust ports for streaming estimators and parallel scenario aggregation. Mathematical definitions are the specification, not whatever output happens to match one demonstration. Reject invalid parameters and distinguish missing variance, undefined moments and numerical nonfinite values.

---

## 19.21 Debugging and misconceptions

| Symptom or interpretation | What to check |
|---|---|
| Expected value must be a possible observation | Mean is a weighted average, not a support point |
| Mean plus standard deviation completely defines every law | Only specific families are identified by such summaries |
| Variance is negative after a raw-moment calculation | Cancellation or invalid probabilities; variance cannot be negative mathematically |
| Covariance equals zero, so variables are independent | Zero covariance detects only linear co-movement |
| Variance of a sum is just the sum of variances | Missing cross covariances |
| A conditional expectation is always a constant | Before observing information it is a random variable |
| A more detailed condition always lowers variance | Only average conditional variance is guaranteed not to exceed marginal variance |
| All moments finite imply finite MGF | Exponential integrability is stronger |
| Chebyshev gives exact tail probability | It gives an upper bound under moment assumptions |
| Cost evaluated at mean input equals expected cost | Nonlinear costs require expectation of the loss |
| Small mean-square error means every trajectory is accurate | It is a probabilistic average, not a deterministic pathwise bound |
| Convergence in distribution means paths converge | It concerns laws, potentially on distinct spaces |
| CLT says the data are normally distributed | It describes a standardized sum under assumptions |
| More samples always mean more certainty | Dependence, nonstationarity, bias and infinite moments may invalidate the analysis |
| No observed violations means impossibility | Rare events may be unobserved in finite samples |
| Standard deviation and standard error are interchangeable | They refer to different random quantities |

A disciplined quantitative workflow is to identify the target law and quantity, check moment existence, characterize dependence, derive or bound the relevant expectation, choose the sampling unit, verify numerical calculations, estimate remaining uncertainty, and validate the assumptions with data external to the model-fitting process.

When assessing practical policy effects, keep expected objective, risk metrics, hard feasibility constraints and evidence quality separate. A large mean improvement in a particular model does not excuse violation of a strict resource constraint, and a small estimated standard error is not proof the model covers actual workloads.

---

## 19.22 Exercises

The exercises are intentionally unsolved. Derive the results using the stated model and identify every assumption before implementing a numerical experiment.

### A. Recall and conceptual foundations

**19.1.** Explain the difference between a population mean, sample mean, median and most probable value. Give a distribution for which the mean is not in the support.

**19.2.** State the integrability condition for finite expectation of a signed random variable. Explain why symmetric principal-value integration is not sufficient.

**19.3.** Explain why independence is not required for linearity of expectation.

**19.4.** Distinguish variance from standard deviation and give their units for a latency variable measured in milliseconds.

**19.5.** Explain the meaning of positive covariance and why zero covariance does not generally imply independence.

**19.6.** Explain why conditional expectation is itself a random variable, whereas the mean conditioned on a specified positive-probability observation is a number.

**19.7.** Explain the within-condition and between-condition components of total variance using an example of a mixture.

**19.8.** Explain why finite moments of every order do not automatically imply a moment-generating function finite near zero.

**19.9.** State the difference between Markov's and Chebyshev's assumptions. Explain why a loose upper bound cannot prove a large actual failure probability.

**19.10.** Explain why the law of large numbers and central limit theorem do not establish that raw observations are normally distributed.

### B. Expectations, moments and covariance

**19.11.** For a variable supported on $-1,2,5$ with masses $0.2,0.5,0.3$, calculate its mean, second moment, variance and standard deviation.

**19.12.** Let $X$ have density $f(x)=3x^2$ on $[0,1]$, zero elsewhere. Derive $E[X]$ and $E[X^2]$ by integration.

**19.13.** Use indicators to compute the expected number of faulty devices in a sample of 40 when each has marginal fault probability 0.03. State whether independence is required.

**19.14.** For $N$ with PMF $P(N=k)=1/[k(k+1)]$, $k\ge1$, show the PMF normalizes and its expectation diverges.

**19.15.** Derive mean and variance of a binomial variable from sums of Bernoulli indicators.

**19.16.** Compute the first two moments of an exponential law with rate 0.25 per second and determine its variance.

**19.17.** Derive $E[N(N-1)]$ for a Poisson variable and use it to obtain the variance.

**19.18.** For a Pareto law with scale 2 and shape 1.8, determine which of the first, second and third moments are finite and evaluate the finite mean.

**19.19.** Let a joint distribution put masses $(0.4,0.1,0.2,0.3)$ on $(0,0),(0,1),(1,0),(1,1)$ respectively. Calculate both marginal means, variances, covariance and correlation.

**19.20.** Let $X$ be uniform on $\{-1,0,1\}$ and $Y=X^2$. Calculate covariance and explain whether the variables are independent.

**19.21.** Given covariance matrix $\begin{bmatrix}4&-1\\-1&9\end{bmatrix}$, compute variance of $2X+3Y$ and show that the matrix is positive definite.

**19.22.** Derive variance of an average of $n$ equal-variance variables with common off-diagonal covariance $c$. State when the variance need not approach zero.

### C. Conditional prediction and transforms

**19.23.** A regime is normal with probability 0.75 and congested otherwise. Conditional completion means are 8 and 40 ms, with variances 16 and 400 ms². Calculate unconditional mean and variance.

**19.24.** Use the regime data from Exercise 19.23 to compare the squared-error risk of predicting the unconditional mean versus predicting the conditional mean with observed regime.

**19.25.** Given a normalized three-by-two joint PMF of your choice, compute all conditional means of the first coordinate given the second. Verify the tower identity.

**19.26.** Starting from the conditional-expectation definition for a finite partition, derive the law of total variance.

**19.27.** Explain why a latent regime can cause two conditionally independent execution durations to have nonzero marginal covariance. Derive the relevant total covariance expression.

**19.28.** Derive the MGF of Bernoulli$(p)$ and its first two derivatives at zero.

**19.29.** Derive the MGF of Poisson$(\lambda)$ and show how independent Poisson counts add.

**19.30.** Compute the MGF of an exponential distribution with rate 3, state its domain of finiteness and derive its first two moments.

**19.31.** Derive the Gaussian MGF by completing the square and obtain its cumulant-generating function.

**19.32.** Prove the relation $\operatorname{Var}(X)=K_X''(0)$ under the neighborhood-finiteness assumption for the MGF.

### D. Inequalities, convergence and limit theorems

**19.33.** A nonnegative demand has mean 12. Find an upper bound on the probability of exceeding 60 using Markov's inequality. Explain the limits of the result.

**19.34.** A variable has mean 100 and variance 25. Bound $P(|X-100|\ge15)$ using Chebyshev, and $P(X\ge115)$ using Cantelli.

**19.35.** Prove Jensen's inequality for a differentiable convex function with the mean in the interior of its domain. Illustrate it with a squared penalty.

**19.36.** If a count is Poisson with parameter 3, derive the optimized Chernoff bound for $P(N\ge9)$ and compare with a direct tail calculation.

**19.37.** Use Hoeffding's inequality to find a sufficient i.i.d. bounded sample count for absolute mean error 0.01 and failure probability 0.02.

**19.38.** State the definitions of almost-sure, in-probability, $L^2$ and distributional convergence. Identify which pairs require a common probability space.

**19.39.** Let $U$ be uniform on $(0,1)$ and $X_n=n^2\mathbf1_{\{U<1/n\}}$. Determine convergence to zero in probability, almost surely, in $L^1$ and in $L^2$.

**19.40.** Construct an example converging in distribution but not in probability to a random variable on the same space.

**19.41.** Prove $L^2$ convergence implies convergence in probability by Markov's inequality.

**19.42.** Prove the finite-variance i.i.d. weak law using Chebyshev's inequality. Explain why the same calculation is not itself a proof of the strong law.

**19.43.** For i.i.d. Bernoulli$(0.1)$ observations, find the mean and variance of the empirical success rate for $n=500$. Give a Chebyshev bound on absolute error of 0.04.

**19.44.** A sum of 200 i.i.d. variables has individual mean 4 and standard deviation 3. State the CLT approximation for the sum and calculate approximately the probability it exceeds 850.

**19.45.** Use the normal approximation with continuity correction for $P(K\ge55)$ when $K\sim\operatorname{Binomial}(100,0.5)$. Compare with the exact binomial sum.

### E. Implementation and research

**19.46.** Implement Welford's online mean and variance in MathCore. Derive the update and test it against exact rational moments on large-offset integer data.

**19.47.** Design a Monte Carlo experiment estimating an exponential-law tail. Compare errors at three sample counts and explain why the relative error for very small probabilities may remain large.

**19.48.** Simulate a persistent two-regime workload and compare averages across requests within each regime versus independent regime windows. Check the conditional and unconditional means and total variance.

**19.49.** Design a paired evaluation of two admission policies, specifying independent replications, regime durations, identical exogenous workloads, switching cost, cost difference and uncertainty reporting. Explain which parts of the i.i.d. CLT require verification.

**19.50.** Create a small convergence notebook or executable for MathCore showing four distinct modes of convergence, a strong-law example, a CLT example and a counterexample with rare large errors. Define the mathematical target, numerical sampling protocol and limitations for every plot or table.

---

## 19.23 Chapter synthesis and onward reading

Probability laws describe uncertainty; expectations and moments turn those laws into useful summaries. The central lesson is to preserve the assumptions underneath each summary.

- Expectation is linear and can be evaluated through functions of random variables. Finite expectation requires appropriate integrability.
- Variance and covariance quantify squared deviations and linear co-movement. They determine uncertainty of linear combinations, while joint laws may encode much richer dependence.
- Conditional expectation represents the best squared-error prediction given information. The law of total expectation, tower property and total variance link conditional and unconditional descriptions.
- Moment transforms simplify independent sums and permit exponential tail bounds when they exist.
- Markov, Chebyshev, Cantelli, Jensen and exponential inequalities give provable statements under specific assumptions; they must not be confused with exact probabilities.
- Distinct convergence modes describe pathwise behavior, error probabilities, moments and laws. None should be substituted for another without a valid implication theorem.
- The laws of large numbers explain consistency of averages, while the central limit theorem describes their scaled error distributions. Dependence, regime changes, bias and heavy tails require special care.
- Monte Carlo methods are practical implementations of these ideas, but careful experimental units, stable arithmetic and validation are essential.

### Connection to the remaining volumes

| Volume | What this chapter contributes |
|---|---|
| II — The Mathematics of Optimization | Expected objectives, convexity inequalities, risk constraints and quadratic forms |
| III — Stochastic Systems | Conditional means, random-variable transformations, stationarity, long-run averaging and uncertainty propagation |
| IV — Sequential Decision-Making | Tower property, conditional rewards, value functions and prediction |
| V — Adaptive Decision Systems | Regime-conditioned costs, uncertainty-aware policy evaluation and sequential observations |
| VI — Computational Optimization | Monte Carlo approximation, numerically stable streaming statistics and stochastic solver analysis |

Chapter 20, **Mathematics on a Computer**, examines how these and earlier mathematical objects are actually represented and computed. We will consider finite precision, integer and floating-point arithmetic, fixed-point representations, rounding, overflow, cancellation, conditioning and numerical stability. The goal is to distinguish exact mathematical identities from the behavior of their implementations.

### Chapter keynote

> More data can make the wrong answer look impressively precise. First make sure you are averaging the right thing.

### Selected source reading

The available project sources were consulted for foundational definitions and theorem progression. Page numbers refer to printed pagination. The synthetic examples, exercises and computational implementations in this manuscript are independently developed teaching constructions.

- Larry Wasserman, *All of Statistics: A Concise Course in Statistical Inference* (2004), Chapter 3, §§3.1–3.6, especially pp. 47–48, 53–56 (expectation, moments, conditional expectation and transforms); Chapter 4, §4.1, p. 63 (probability inequalities); Chapter 5, §§5.1–5.2, pp. 71–72 (convergence).
- Sheldon M. Ross, *A First Course in Probability*, 8th edition (2010), Chapter 7, §§7.2, 7.4, 7.5.1 and 7.7, pp. 298, 323, 331, 354 (expectation, covariance, conditioning and moment-generating functions); Chapter 8, §8.2, p. 389 (Chebyshev's inequality and the weak law).

Recommended follow-up beyond those reference-anchor passages: Ross §§7.5.2–7.6 (conditional computation and prediction), §§8.2–8.5 (limit laws and inequalities), and §10.4 (variance reduction). Wasserman §§4.1–4.2, §§5.2–5.5 and §5.7 provide complementary concentration and asymptotic material. These are suggested further reading, not a claim to have consulted every listed page when drafting this chapter.

Revisit Volume I Chapters 8, 9, 11–13 and 18 for covariance matrices, convergence, integration, differentiation, norms and probability laws. Together they provide the mathematical infrastructure for uncertainty-aware decision systems.

---
