# Chapter 9 — Limits, Continuity and Real Analysis

> An algorithm producing numbers is not the same as an algorithm converging to the correct number. Analysis gives us the language to prove the difference.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Explain the completeness property of the real numbers and distinguish a supremum from a maximum.
- Define convergence of sequences and function limits using quantified inequalities.
- Construct epsilon–delta proofs and use equivalent sequential characterizations.
- Distinguish boundedness, monotonicity, convergence, the Cauchy property and divergence.
- Analyze continuity, uniform continuity and Lipschitz continuity.
- Apply the intermediate value theorem, extreme value theorem, Bolzano–Weierstrass theorem and Heine–Borel theorem.
- Reason about convergence and continuity in metric spaces and finite-dimensional vector spaces.
- Prove fixed-point existence, uniqueness and error bounds under contraction assumptions.
- Distinguish pointwise from uniform convergence and identify when a limiting operation preserves continuity.
- Translate analytical guarantees into measurable numerical stopping rules and modeling assumptions.

**Prerequisites:** Chapters 2–3 (logic, proofs, sets, functions and real numbers); Chapters 5–8 (vector spaces, norms, linear transformations, iterative systems and eigenvalues).

**Scope:** We focus on foundational real analysis useful for applied mathematics and optimization, not the entirety of a graduate real-analysis course. Differentiation, Taylor approximation, integration and measure-theoretic probability will be developed in their own chapters or volumes. Infinite series and asymptotic language are introduced here to support convergence reasoning.

---

## 9.1 Why do we need real analysis?

Imagine writing a program that solves an equation by iteration. It produces the following values:

| Iteration | Approximation |
|---:|---:|
| 0 | 1.000000 |
| 1 | 1.500000 |
| 2 | 1.416667 |
| 3 | 1.414216 |
| 4 | 1.414214 |

It appears to approach $\sqrt2$. But appearance is insufficient. We have not established:

- whether the sequence converges;
- whether its limit is the required solution;
- whether the limit exists within the mathematical space;
- how many iterations suffice to achieve a specified accuracy;
- whether the program remains reliable when rounding errors are introduced.

Linear algebra gave us sophisticated methods for manipulating finite-dimensional vectors and matrices. In Chapter 8, we even considered the limit of matrix powers. Real analysis makes the meaning of such statements precise and provides general tools that work beyond linear systems.

A limit is not the last element of an infinite computation. It is a property describing arbitrarily accurate eventual proximity.

### 9.1.1 Different meanings of “small”

Consider a sequence of errors $e_n=1/n$. For large $n$ the error gets small. But what does small mean?

If the error tolerance is $0.01$, then $n>100$ suffices. If the tolerance is $0.000001$, then $n>10^6$ suffices. For any positive tolerance, we can find an index beyond which **every** subsequent error is smaller than it.

That last statement is the essential idea of convergence. It is much stronger than saying that some error becomes small, or that a finite plot seems to approach zero.

Compare $e_n=1/n$ with the sequence

$$
f_n=\begin{cases}1/n&n\text{ even},\\1&n\text{ odd}.\end{cases}
$$

The latter has arbitrarily small values along its even terms. Nevertheless it does not converge to zero because arbitrarily late odd terms equal 1. A convergence argument must control an entire tail.

### 9.1.2 What analysis contributes to a decision system

A real-valued objective might have values arbitrarily close to an ideal minimum without ever attaining it. An optimization method might decrease its objective while its parameter vector diverges. A controller might repeatedly produce updates in a bounded region but oscillate indefinitely. A numerically tiny change in a state might conceal a large error from the desired fixed point.

Analysis supplies the distinctions needed to tell these cases apart.

~~~text
Existence:        Is there a solution in the specified mathematical space?
Uniqueness:       Is it the only solution?
Convergence:      Do approximations approach it?
Rate:             How rapidly do they approach it?
Stability:        How do perturbations change the answer or iteration?
Numerical check:  What can the program actually verify?
~~~

Each is a separate question. Proving one does not automatically settle the others.

---

## 9.2 Completeness of the real numbers

### 9.2.1 Upper bounds and lower bounds

Let $S\subseteq\mathbb R$ be nonempty. A number $u$ is an upper bound for $S$ if

$$
\forall x\in S,\quad x\le u.
$$

A lower bound $\ell$ satisfies $\ell\le x$ for every $x\in S$. The set is bounded above or below when it has a corresponding bound, and bounded when it has both.

For $S=(0,1)$, 1, 2 and 10 are upper bounds. So are all numbers greater than or equal to 1. Zero and negative numbers are lower bounds.

For $S=\{1,2,3,\ldots\}$, 1 is a lower bound but there is no real upper bound.

### 9.2.2 Supremum and infimum

The supremum of a nonempty set bounded above is its least upper bound, written $\sup S$. The infimum is its greatest lower bound, written $\inf S$.

A real number $s$ is $\sup S$ exactly when:

1. $x\le s$ for all $x\in S$;
2. for every $\varepsilon>0$, there exists $x\in S$ such that $x>s-\varepsilon$.

The first condition says $s$ is a bound. The second says no smaller number is an upper bound.

For $S=(0,1)$, $\sup S=1$ because every $x<1$, and for any $\varepsilon>0$, we can choose $x=1-\min(\varepsilon/2,1/2)\in S$ with $x>1-\varepsilon$.

A maximum is a supremum that belongs to the set. A minimum is an infimum that belongs to the set.

| Set | Infimum | Minimum | Supremum | Maximum |
|---|---:|---:|---:|---:|
| $(0,1)$ | 0 | Does not exist | 1 | Does not exist |
| $[0,1]$ | 0 | 0 | 1 | 1 |
| $\{1/n:n\ge1\}$ | 0 | Does not exist | 1 | 1 |
| $[-2,4)$ | -2 | -2 | 4 | Does not exist |

The distinction is crucial in optimization. A function may have a finite infimum but no minimizing point. For example, $\inf_{x>0}x=0$, but no feasible positive $x$ attains 0.

### 9.2.3 The completeness axiom

**Least upper bound property.** Every nonempty set of real numbers that is bounded above has a real supremum.

This is an axiom (or a theorem in constructions of $\mathbb R$) that differentiates the real numbers from the rational numbers. It guarantees that certain limiting processes do not fall through a gap in the space.

For example, in $\mathbb Q$, the set $S=\{q\in\mathbb Q:q\ge0,\ q^2<2\}$ is nonempty and bounded above by 2 but has no rational supremum. Its real supremum equals $\sqrt2$, which is irrational.

To establish the irrationality, suppose $\sqrt2=p/q$ with integers $p,q>0$ having no common factor. Then $p^2=2q^2$, so $p$ is even. Write $p=2r$. It follows that $q^2=2r^2$, so $q$ is even as well, contradicting coprimality.

Completeness provides a real number that a sequence of ever more accurate rational approximations can approach.

### 9.2.4 Constructing a square root using completeness

Let $a>0$ and define $S=\{x\ge0:x^2\le a\}$. It is nonempty because $0\in S$, and bounded above by $\max(1,a)$. Let $s=\sup S$.

We claim $s^2=a$.

If $s^2<a$, choose $h$ positive, smaller than both 1 and $(a-s^2)/(2s+1)$. Then

$$
(s+h)^2=s^2+2sh+h^2\le s^2+(2s+1)h<a.
$$

Thus $s+h\in S$, contradicting the upper-bound property of $s$.

If $s^2>a$, then $s>0$. Choose $h$ positive, smaller than both $s$ and $(s^2-a)/(2s)$. Now

$$
(s-h)^2=s^2-2sh+h^2>a.
$$

Because squaring is strictly increasing on nonnegative numbers, every $x\in S$ satisfies $x<s-h$. This contradicts the leastness of the upper bound $s$.

Therefore $s^2=a$. Uniqueness among nonnegative numbers follows from strict monotonicity of squaring there.

This proof illustrates existence without requiring us to display the exact number's digits. A numerical algorithm can subsequently approximate it.

### 9.2.5 The Archimedean property and density

The natural numbers are unbounded above in $\mathbb R$. To prove this from completeness, suppose they were bounded and let $s=\sup\mathbb N$. Since $s-1$ cannot be an upper bound, there is a natural number $n>s-1$. Then $n+1>s$, a contradiction.

Consequently, for every positive $\varepsilon$, there exists a positive integer $N$ such that $1/N<\varepsilon$.

A related property is the density of rational numbers: between any two distinct reals $a<b$ there exists a rational number. Choose $n$ so large that $n(b-a)>1$, and choose the smallest integer $m$ strictly larger than $na$. Then $na<m\le na+1<nb$, giving $a<m/n<b$.

Rationals are dense but not complete. Density allows arbitrarily close approximations; completeness ensures appropriate limits belong to the space. These are different concepts.

---

## 9.3 Sequences and convergence

A real sequence is a function $a:\mathbb N\to\mathbb R$. We write its values as $(a_n)_{n\ge1}$.

A sequence converges to $L\in\mathbb R$ when

$$
\boxed{\forall\varepsilon>0\ \exists N\in\mathbb N\
\forall n\ge N:\ |a_n-L|<\varepsilon.}
$$

We write $a_n\to L$ or $\lim_{n\to\infty}a_n=L$.

Read the quantifiers in their given order:

1. Someone chooses an arbitrary positive tolerance $\varepsilon$.
2. You provide a cutoff $N$, allowed to depend on $\varepsilon$.
3. Every $n\ge N$ must satisfy the inequality.

The cutoff need not be the smallest possible. It must be finite and work for the entire tail. This is called an epsilon–N definition.

### 9.3.1 A complete convergence proof

Claim: $a_n=(3n+2)/(n+4)$ converges to 3.

First isolate the error:

$$
\left|\frac{3n+2}{n+4}-3\right|
=\frac{10}{n+4}\le\frac{10}{n}.
$$

Given $\varepsilon>0$, choose $N=\lfloor10/\varepsilon\rfloor+1$. For $n\ge N$,

$$
|a_n-3|\le10/n\le10/N<\varepsilon.
$$

This proves the limit.

Observe the workflow: guess a candidate, express deviation from it, bound the deviation by something simple, then choose a cutoff that makes the bound smaller than the requested tolerance.

### 9.3.2 Uniqueness of limits

Suppose $a_n\to L$ and $a_n\to M$. If $L\ne M$, let $\varepsilon=|L-M|/3>0$. There are $N_1,N_2$ beyond which the distances from $L$ and $M$ are both less than $\varepsilon$.

For $n\ge\max(N_1,N_2)$,

$$
|L-M|\le|L-a_n|+|a_n-M|<2|L-M|/3,
$$

a contradiction. Thus a convergent sequence has exactly one limit.

This reasoning exemplifies how the triangle inequality turns precision guarantees into logical conclusions.

### 9.3.3 Convergence implies boundedness

If $a_n\to L$, take $\varepsilon=1$. For some $N$, all $n\ge N$ satisfy $|a_n|\le |L|+|a_n-L|<|L|+1$.

There are only finitely many earlier values, so their absolute values have a finite maximum. Combining it with $|L|+1$ gives a bound for the entire sequence.

The converse is false: $(-1)^n$ is bounded but does not converge. It has infinitely many terms equal to 1 and infinitely many equal to $-1$.

### 9.3.4 The negation of convergence

The claim that $a_n$ does not converge to a particular $L$ means

$$
\exists\varepsilon>0\ \forall N\in\mathbb N\
\exists n\ge N:\ |a_n-L|\ge\varepsilon.
$$

One fixed tolerance is violated arbitrarily late. This is obtained by negating the full quantified definition, not by informally saying “it seems not to converge”.

If $a_n=(-1)^n$ converged to $L$, then for $\varepsilon=1/2$ all sufficiently late terms would be within $1/2$ of $L$. Choose an even and an odd index beyond that cutoff; their distance is 2, but the triangle inequality gives less than 1. Contradiction.

A sequence might diverge to positive infinity, written $a_n\to+\infty$, meaning that for every real $M$ there exists $N$ such that $a_n>M$ whenever $n\ge N$. Infinity is not a real limit. The sequence $(-1)^n n$ neither converges in $\mathbb R$ nor tends to $+\infty$ or $-\infty$.

### 9.3.5 Limit laws

Suppose $a_n\to a$ and $b_n\to b$. Then

$$
\begin{aligned}
a_n+b_n&\to a+b,\\
ca_n&\to ca,\\
a_nb_n&\to ab,\\
a_n/b_n&\to a/b\quad \text{if }b\ne0.
\end{aligned}
$$

In the quotient case $b_n$ is nonzero eventually because $|b_n-b|<|b|/2$ eventually.

For sums, use

$$
|(a_n+b_n)-(a+b)|\le|a_n-a|+|b_n-b|.
$$

Make each term smaller than $\varepsilon/2$ and choose the larger cutoff.

For products, use

$$
|a_nb_n-ab|\le|a_n||b_n-b|+|b||a_n-a|.
$$

The sequence $(a_n)$ is bounded, so choose $M\ge1$ with $|a_n|\le M$. Make $|b_n-b|<\varepsilon/(2M)$ and $|a_n-a|<\varepsilon/[2(|b|+1)]$. The total is less than $\varepsilon$.

For reciprocals, once $|b_n|\ge|b|/2$,

$$
\left|\frac1{b_n}-\frac1b\right|=
\frac{|b_n-b|}{|b_n||b|}\le\frac{2|b_n-b|}{|b|^2}.
$$

Combine reciprocal convergence with the product law. These proofs explain the conditions hidden behind apparently routine algebra.

### 9.3.6 Order and the squeeze theorem

If $a_n\le b_n$ eventually and both converge, then $a\le b$. Otherwise choose $\varepsilon=(a-b)/3>0$ and obtain eventually $a_n>a-\varepsilon>b+\varepsilon>b_n$, a contradiction.

**Squeeze theorem.** If $a_n\le c_n\le b_n$ eventually, and $a_n,b_n$ converge to the same $L$, then $c_n\to L$. For a given $\varepsilon$, eventually $L-\varepsilon<a_n\le c_n\le b_n<L+\varepsilon$.

Example:

$$
-\frac1n\le\frac{\sin n}{n}\le\frac1n.
$$

Since both outside sequences converge to zero, the central sequence converges to zero despite oscillation.

Strict inequalities at every finite step need not yield strict inequalities in the limit. $0<1/n$ for all $n$, yet the limit is 0.

### 9.3.7 Subsequences

A subsequence chooses terms indexed by an increasing sequence $n_1<n_2<\cdots$. Write it as $(a_{n_k})$.

If $a_n\to L$, every subsequence converges to $L$, since $n_k\ge k$ (with positive integer indexing), so subsequence terms eventually belong to any chosen tail.

Thus different limits of subsequences disprove convergence. The sequence $(-1)^n$ has even subsequence constantly 1 and odd subsequence constantly $-1$.

One convergent subsequence does not certify convergence of the full sequence. A program that logs only favorable iterations can hide an oscillation.

---

## 9.4 Monotone sequences and the Cauchy criterion

### 9.4.1 Monotone convergence theorem

A sequence is nondecreasing if $a_{n+1}\ge a_n$ for all $n$, and nonincreasing if the reverse inequality holds.

**Theorem.** Every nondecreasing sequence bounded above converges to its supremum. Every nonincreasing sequence bounded below converges to its infimum.

**Proof of the first part.** Let $L=\sup\{a_n:n\ge1\}$. For every $\varepsilon>0$, there exists $N$ with $a_N>L-\varepsilon$. Monotonicity gives $L-\varepsilon<a_N\le a_n\le L$ for every $n\ge N$. Thus $|a_n-L|<\varepsilon$. The second part follows by applying the first to $-a_n$.

This theorem uses completeness directly. It establishes convergence without knowing the limit in advance.

### 9.4.2 Worked recurrence

Let $a_1=0$ and

$$
a_{n+1}=\frac{a_n+6}{3}.
$$

We first show $0\le a_n\le3$. It holds initially. If it holds at $n$, then $2\le(a_n+6)/3\le3$, so by induction it holds for all $n$.

Next,

$$
a_{n+1}-a_n=\frac{6-2a_n}{3}\ge0.
$$

The sequence is nondecreasing and bounded above, hence converges. Let its limit be $L$. By the limit laws,

$$
L=(L+6)/3\Rightarrow L=3.
$$

Notice the order of reasoning: first prove existence of a limit, then solve an equation for that limit. Merely solving $L=(L+6)/3$ does not prove the recurrence converges.

In fact the recurrence has exact error $3-a_{n+1}=(3-a_n)/3$. Starting with $a_1=0$, the error after index $n$ is $3(1/3)^{n-1}$.

### 9.4.3 The Cauchy property

A sequence is Cauchy if

$$
\boxed{\forall\varepsilon>0\ \exists N\
\forall m,n\ge N:\ |a_n-a_m|<\varepsilon.}
$$

Unlike the convergence definition, it makes no reference to an already known target. It says late terms become arbitrarily close to each other.

If $a_n\to L$, then for all $m,n$ sufficiently large,

$$
|a_n-a_m|\le|a_n-L|+|a_m-L|<\varepsilon/2+\varepsilon/2.
$$

Every convergent sequence is therefore Cauchy.

Conversely every Cauchy sequence in $\mathbb R$ converges, a fact equivalent to completeness when combined with other standard ordered-field properties.

Here is a proof in $\mathbb R$. A Cauchy sequence is bounded: choose a tail whose terms are all within 1 of its first term, and bound the finite prefix separately. Let $s_N=\sup_{n\ge N}a_n$. The sequence $(s_N)$ is nonincreasing and bounded below, so it converges to some $L$. For a given $\varepsilon>0$, choose a tail on which all pairs of terms differ by less than $\varepsilon/2$. Then for any $n\ge N$, every element of the tail is at most $a_n+\varepsilon/2$, hence $a_n\le s_N\le a_n+\varepsilon/2$. Also $s_N\to L$. Choose $N$ sufficiently large to satisfy both conditions and $|s_N-L|<\varepsilon/2$. For all $n\ge N$, $|a_n-L|\le|a_n-s_N|+|s_N-L|<\varepsilon$. Therefore $a_n\to L$.

In $\mathbb Q$, a rational sequence approximating $\sqrt2$ increasingly closely is Cauchy but has no limit in $\mathbb Q$.

### 9.4.4 Vanishing increments are not enough

If a sequence converges, then $a_{n+1}-a_n\to0$. But the converse is false.

Consider harmonic partial sums

$$
s_n=\sum_{k=1}^n\frac1k.
$$

Their consecutive increments $1/(n+1)$ vanish. Nevertheless the sequence diverges to positive infinity. Group terms between powers of two: among the terms $1/(2^{j-1}+1),\ldots,1/2^j$, there are $2^{j-1}$ terms, each at least $1/2^j$, so the group contributes at least $1/2$. Thus $s_{2^m}\ge1+m/2$.

This is an important numerical lesson. Stopping just because two successive iterates are close may be unsafe. If an algorithm has a known contraction inequality, successive differences can provide rigorous error bounds; without it, they may not.

### 9.4.5 Limit superior and inferior

For a bounded sequence, define

$$
\limsup_{n\to\infty}a_n=\lim_{N\to\infty}\sup_{n\ge N}a_n,\quad
\liminf_{n\to\infty}a_n=\lim_{N\to\infty}\inf_{n\ge N}a_n.
$$

The tail suprema decrease and tail infima increase, both bounded, so these limits exist. They describe the eventual upper and lower envelopes.

For $a_n=(-1)^n+1/n$, the limit superior is 1 and the limit inferior is $-1$. To see this, both subsequences approach those values and every tail is eventually bounded within any requested tolerance of the interval $[-1,1]$.

A bounded sequence converges if and only if its limit superior and inferior coincide. Indeed the sequence is eventually squeezed between tail bounds that approach the same value.

In stochastic analysis, limit superior and inferior help formalize long-run behavior when sequences fluctuate. For now they provide a more informative summary than simply saying that a bounded sequence diverges.

---

## 9.5 Infinite series and rates of convergence

An infinite series is not an operation performed in infinitely many simultaneous steps. It is defined by the limit of its partial sums:

$$
\sum_{n=1}^\infty a_n
=\lim_{N\to\infty}\sum_{n=1}^N a_n,
$$

if the limit exists as a finite real number.

### 9.5.1 Geometric series

For $r\ne1$,

$$
S_N=\sum_{k=0}^{N}ar^k,
\qquad (1-r)S_N=a(1-r^{N+1}).
$$

Thus if $|r|<1$,

$$
\boxed{\sum_{k=0}^{\infty}ar^k=\frac{a}{1-r}.}
$$

For example, $1+1/2+1/4+\cdots=2$. The exact remainder after terms through index $N$ is $ar^{N+1}/(1-r)$.

This formula is fundamental for bounding accumulated errors and discounted quantities. The denominator reflects the contribution of all future terms, even when each one is small.

For nonzero $a$, a geometric series with $|r|\ge1$ does not converge, since its terms do not approach zero.

### 9.5.2 Necessary, but not sufficient, term condition

If $s_N=\sum_{n=1}^N a_n$ converges, then $a_N=s_N-s_{N-1}\to0$. Therefore a necessary condition for convergence is $a_n\to0$.

The harmonic series shows this is not sufficient. A series requires enough decay (or cancellation) across its entire tail, not merely small individual terms.

For nonnegative terms, partial sums are nondecreasing. Such a series converges exactly when its partial sums are bounded above. Hence if $0\le a_n\le b_n$ eventually and $\sum b_n$ converges, then $\sum a_n$ converges.

For instance,

$$
0<\frac1{n(n+1)}=\frac1n-\frac1{n+1},
$$

so the partial sums telescope to $1-1/(N+1)$. Thus $\sum_{n=1}^\infty1/[n(n+1)]=1$.

For $n\ge2$, $1/n^2\le1/[n(n-1)]$, whose tail telescopes, so $\sum1/n^2$ converges without requiring its exact value.

### 9.5.3 Absolute convergence

A series is absolutely convergent if $\sum|a_n|$ converges. Every absolutely convergent real series converges.

To prove this, if $m>n$,

$$
|s_m-s_n|=\left|\sum_{k=n+1}^m a_k\right|
\le\sum_{k=n+1}^m |a_k|.
$$

The right side becomes uniformly small as $m,n$ grow because the absolute partial sums are Cauchy. Thus $(s_n)$ is Cauchy and converges by completeness.

A series can converge without absolute convergence. For example $\sum_{n=1}^\infty(-1)^{n+1}/n$ converges by the alternating series argument: its even partial sums increase, its odd partial sums decrease, and the difference between adjacent even and odd sums tends to zero. But the absolute series is harmonic and diverges.

When rearranging or combining infinite series, justify the operation. Finite sum algebra does not automatically transfer to infinite sums.

### 9.5.4 Big-O, little-o and asymptotic equivalence

For sequences with $g_n\ne0$ eventually, write $f_n=O(g_n)$ if there exist $C>0,N$ with $|f_n|\le C|g_n|$ for all $n\ge N$.

Write $f_n=o(g_n)$ if $f_n/g_n\to0$. Write $f_n\sim g_n$ if $f_n/g_n\to1$.

For example,

$$
\frac{3n+1}{n^2}=O(1/n),\qquad
1/n^2=o(1/n),\qquad
\frac{3n+1}{n^2}\sim3/n.
$$

The same notation applies as a real variable approaches a point by using a sufficiently small punctured neighborhood instead of a tail.

These definitions are mathematical rather than performance measurements. If an algorithm's error is $O(1/n)$, its error eventually has a constant-times-$1/n$ bound. It need not equal $1/n$, and the hidden constant may be important.

### 9.5.5 Linear and quadratic convergence

Suppose an iterative method converges to $x^*$ and $e_k=|x_k-x^*|$. If for all sufficiently large $k$,

$$
e_{k+1}\le q e_k,\quad 0<q<1,
$$

the convergence is at least Q-linear. The error decreases by a bounded factor each step. If instead $e_{k+1}\le C e_k^2$ eventually, convergence is at least Q-quadratic.

The usual exact order-$p$ definition, when nonzero errors persist, is $\lim_{k\to\infty}e_{k+1}/e_k^p=C\in(0,\infty)$, with $C<1$ for $p=1$. Upper bounds alone may allow faster convergence.

For illustration, compare $e_{k+1}=e_k/2$ with $e_{k+1}=e_k^2$ starting from $e_0=0.1$:

| $k$ | Halving error | Squaring error |
|---:|---:|---:|
| 0 | $10^{-1}$ | $10^{-1}$ |
| 1 | $5\cdot10^{-2}$ | $10^{-2}$ |
| 2 | $2.5\cdot10^{-2}$ | $10^{-4}$ |
| 3 | $1.25\cdot10^{-2}$ | $10^{-8}$ |
| 4 | $6.25\cdot10^{-3}$ | $10^{-16}$ |

This explains why rapidly convergent iterative methods can be powerful near their target. It does not imply that every algorithm maintains such a rate from arbitrary starting states, or that finite-precision arithmetic can represent arbitrarily small errors.

---

## 9.6 Limits of functions

A sequence concerns the behavior of indexed terms as the index grows without bound. A function limit concerns its behavior as inputs approach a point.

Let $f:D\to\mathbb R$ and let $a$ be an accumulation point of $D$, meaning every punctured neighborhood of $a$ contains some element of $D$. Define

$$
\boxed{\lim_{x\to a}f(x)=L
\iff
\forall\varepsilon>0\ \exists\delta>0\
\forall x\in D:\ 0<|x-a|<\delta\Rightarrow |f(x)-L|<\varepsilon.}
$$

The exclusion $0<|x-a|$ matters. The value at $a$ itself is irrelevant to the limit; the function may even be undefined there.

~~~text
Input neighborhood                   Output neighborhood
   a-δ          a           a+δ          L-ε     L     L+ε
     ├──────────○───────────┤               ├─────●─────┤
       every allowed x ≠ a     ── f ──►         inside
~~~

Epsilon controls closeness of the output; delta controls how close the input must be. The challenge is to find a delta that works for every input in its neighborhood.

### 9.6.1 Linear example

Prove $\lim_{x\to2}(3x-1)=5$.

The error is

$$
|(3x-1)-5|=3|x-2|.
$$

Given $\varepsilon>0$, choose $\delta=\varepsilon/3$. Then $0<|x-2|<\delta$ implies $3|x-2|<\varepsilon$. This proves the limit.

### 9.6.2 Nonlinear example

Prove $\lim_{x\to3}x^2=9$.

The error factors as

$$
|x^2-9|=|x-3||x+3|.
$$

We cannot simply choose $\delta=\varepsilon/|x+3|$, since delta must be a single positive number chosen before the arbitrary input $x$.

Instead impose $|x-3|<1$. This ensures $2<x<4$, so $|x+3|<7$. Given $\varepsilon>0$, choose

$$
\delta=\min(1,\varepsilon/7).
$$

Then any allowed $x$ satisfies

$$
|x^2-9|<7\delta\le\varepsilon.
$$

The extra restriction $\delta\le1$ supplies a uniform local bound on the other factor. This pattern is useful in many epsilon–delta proofs.

### 9.6.3 A removable singularity

Let

$$
f(x)=\frac{x^2-4}{x-2},\quad x\ne2.
$$

For $x\ne2$, factor and cancel to obtain $f(x)=x+2$. Therefore $\lim_{x\to2}f(x)=4$.

It is invalid to substitute $x=2$ into the original quotient: it is undefined. But its limit exists because the nearby values agree with a function whose limit is 4.

Extending the function by defining $f(2)=4$ makes it continuous there (defined formally below). Defining $f(2)=100$ instead would preserve its limit but destroy continuity.

### 9.6.4 One-sided limits

Define the right-hand limit by restricting the epsilon–delta condition to $0<x-a<\delta$. Define the left-hand limit by restricting to $0<a-x<\delta$. They are written

$$
\lim_{x\to a^+}f(x),\qquad \lim_{x\to a^-}f(x).
$$

If $a$ is an accumulation point from both sides, the two-sided finite limit exists exactly when the one-sided limits exist and agree.

For the step function

$$
f(x)=\begin{cases}-1&x<0,\\1&x\ge0,\end{cases}
$$

the limits from the left and right at zero are $-1$ and 1. Thus the two-sided limit does not exist.

At the endpoint of a domain such as $[0,1]$, a limit relative to that domain may be one-sided. There is no requirement to consider inputs outside the specified domain.

### 9.6.5 Sequential characterization

**Theorem.** At an accumulation point $a$ of $D$, $\lim_{x\to a}f(x)=L$ if and only if for every sequence $(x_n)$ with $x_n\in D\setminus\{a\}$ and $x_n\to a$, we have $f(x_n)\to L$.

**Proof.** In the forward direction, choose delta for a given epsilon; sequence convergence places every late $x_n$ into that neighborhood. In the reverse direction, suppose the function limit claim fails. Its negation gives some $\varepsilon_0>0$ such that for every $\delta>0$ there is $x\in D$ with $0<|x-a|<\delta$ and $|f(x)-L|\ge\varepsilon_0$. For each $n$ select such an $x_n$ with $\delta=1/n$. Then $x_n\to a$, but $f(x_n)$ does not converge to $L$, a contradiction.

The theorem provides a powerful strategy for disproving function limits: find two input sequences approaching the same point with different output limits.

For $f(x)=\sin(1/x)$, choose $x_n=1/(2\pi n+\pi/2)$ and $y_n=1/(2\pi n+3\pi/2)$. Both tend to zero, but $f(x_n)=1$ and $f(y_n)=-1$. Thus $f$ has no limit at zero.

Testing finitely many approach paths may give useful evidence but cannot prove a general function limit; the theorem quantifies over every admissible sequence.

### 9.6.6 Limit laws and infinity

The same sum, product and quotient rules established for sequences hold for function limits (with a nonzero denominator limit in the quotient case). One can prove them directly using epsilon–delta neighborhoods or via the sequential criterion and sequence limit laws.

For limits as $x\to+\infty$, the condition becomes

$$
\forall\varepsilon>0\ \exists M\in\mathbb R\
\forall x\in D:\ x>M\Rightarrow|f(x)-L|<\varepsilon,
$$

assuming $D$ is unbounded above. Infinite function limits such as $f(x)\to+\infty$ as $x\to a$ instead mean the outputs exceed every real threshold for sufficiently close admissible inputs.

For example, as $x\to0$, $1/x^2\to+\infty$; this follows by choosing $\delta=1/\sqrt{M}$ for $M>0$. No finite real limit exists.

Expressions like $0/0$ and $\infty/\infty$ are indeterminate forms, not values. They describe situations in which limit algebra alone does not settle the answer. Factoring, comparison, or calculus techniques developed later may resolve them.

---

## 9.7 Continuity

### 9.7.1 Definition

A function $f:D\to\mathbb R$ is continuous at $a\in D$ if

$$
\boxed{\forall\varepsilon>0\ \exists\delta>0\
\forall x\in D:\ |x-a|<\delta\Rightarrow |f(x)-f(a)|<\varepsilon.}
$$

If $a$ is an accumulation point of $D$, this is equivalent to $\lim_{x\to a}f(x)=f(a)$.

At an isolated point (one possessing a neighborhood containing no other domain points), any function is continuous relative to the domain. The definition works without forcing a punctured limit to be defined at isolated points.

A function is continuous on a set if it is continuous at every point of that set.

### 9.7.2 A direct continuity proof

Let $f(x)=|x|$. The reverse triangle inequality gives

$$
\big||x|-|a|\big|\le|x-a|.
$$

Choose $\delta=\varepsilon$. Thus $f$ is continuous at every real point, including zero.

The corner at zero does not make it discontinuous. Differentiability, introduced next, is stronger than continuity. A continuous function can have corners or more complicated local behavior.

### 9.7.3 Algebra and composition

Sums and products of continuous real functions are continuous on their common domains. Quotients are continuous wherever their denominators are nonzero. Hence polynomials are continuous on $\mathbb R$, and rational functions are continuous on their natural domains.

If $g$ is continuous at $a$ and $f$ is continuous at $g(a)$, then $f\circ g$ is continuous at $a$, provided the composition is defined nearby.

**Proof.** Given output tolerance $\varepsilon$, continuity of $f$ gives a tolerance $\eta>0$ for its input. Continuity of $g$ gives $\delta>0$ such that $|x-a|<\delta$ implies $|g(x)-g(a)|<\eta$. The two statements compose to yield $|f(g(x))-f(g(a))|<\varepsilon$.

The proof explains why a collection of individually continuous mathematical operations produces a continuous composite model. But not all logic in software is continuous: hard comparisons, discrete indexing, clipping to integers and argmax tie-breaking may create jumps.

### 9.7.4 Different types of discontinuity

Several qualitatively different failures occur in one dimension:

| Function at $x=0$ | Type of behavior |
|---|---|
| $f(x)=x+1$ for $x\ne0$; $f(0)=0$ | Removable discontinuity: limit exists but differs from value |
| $f(x)=-1$ for $x<0$, $f(x)=1$ for $x\ge0$ | Jump: finite one-sided limits disagree |
| $f(x)=1/x^2$ for $x\ne0$, $f(0)=0$ | Unbounded near the point |
| $f(x)=\sin(1/x)$ for $x\ne0$, $f(0)=0$ | Persistent oscillation |

Continuity is neither differentiability nor boundedness on every domain. For example, $1/x$ is continuous on $(0,1)$ but unbounded there.

### 9.7.5 Sequential continuity

A function is continuous at $a\in D$ exactly when $x_n\to a$ with $x_n\in D$ implies $f(x_n)\to f(a)$.

Prove this by the same neighborhood argument as the function-limit characterization, now allowing $x_n=a$. This equivalence is fundamental in proofs involving limits of iterates.

If $x_{k+1}=g(x_k)$ and $x_k\to x^*$ with $g$ continuous at $x^*$ inside its domain, then $x_{k+1}\to x^*$ and $g(x_k)\to g(x^*)$. Uniqueness of limits gives $g(x^*)=x^*$.

Again this does not prove the sequence converges. It identifies a necessary property of its limit if convergence is established.

### 9.7.6 Continuous models and discontinuous decisions

Consider a score $s(x)=x-0.5$ and a discrete policy

$$
\pi(x)=
\begin{cases}
0 & s(x)<0,\\
1 & s(x)\ge0.
\end{cases}
$$

The score is continuous, but the selected action jumps at $x=0.5$. Arbitrarily small perturbations around the threshold can produce different actions.

An adaptive inference runtime may have continuous telemetry statistics and predicted costs, yet choose from a finite library of policies. That selection can be discontinuous even if every cost estimator is continuous. This matters for robustness, switching costs, hysteresis and formal convergence analysis. A model must distinguish the continuity of its underlying state transition or objective from the continuity of the decision rule constructed from it.

---

## 9.8 Metric spaces, open and closed sets

So far we used absolute value as distance. Many problems involve vector states, functions, probability distributions or other objects. We need a language for distance that is more general.

### 9.8.1 Definition of a metric

A metric space is a set $X$ together with a function $d:X\times X\to[0,\infty)$ satisfying, for every $x,y,z\in X$:

1. $d(x,y)=0$ if and only if $x=y$;
2. $d(x,y)=d(y,x)$;
3. $d(x,z)\le d(x,y)+d(y,z)$.

The codomain already imposes nonnegativity.

Examples:

- $\mathbb R$ with $d(x,y)=|x-y|$.
- $\mathbb R^n$ with $d(x,y)=\|x-y\|_2$ or any other norm-induced distance.
- Any set with discrete metric $d(x,y)=0$ if $x=y$, otherwise 1.
- The space of continuous functions on $[0,1]$ with $d(f,g)=\sup_{x\in[0,1]}|f(x)-g(x)|$.

A metric need not be Euclidean or arise from a vector space. It only needs the distance axioms. In the discrete metric a sequence converges if and only if it eventually becomes constant, because taking epsilon $1/2$ forces every sufficiently late term to equal the limit.

### 9.8.2 Balls and neighborhoods

For radius $r>0$, the open ball around $a\in X$ is

$$
B(a,r)=\{x\in X:d(x,a)<r\}.
$$

A closed ball uses $d(x,a)\le r$.

In two-dimensional Euclidean space an open ball is an open disk. Under the infinity norm it is an axis-aligned open square. Under the one norm it is a diamond. These different shapes define local neighborhoods.

~~~text
Two-dimensional unit balls (boundaries shown)

Euclidean       Infinity        One
  .---.         +-----+          /\
 /     \        |     |         /  \
 |  •  |        |  •  |        < •  >
 \     /        |     |         \  /
  '---'         +-----+          \/
~~~

Although these neighborhoods differ in shape, the three norms induce the same convergence notion in finite-dimensional real space, as shown below.

### 9.8.3 Open sets

A subset $U$ of a metric space is open if every $a\in U$ has some $r>0$ with $B(a,r)\subseteq U$.

For $U=(0,1)\subseteq\mathbb R$, any point $a$ inside has positive distance from both endpoints. Choose $r=\min(a,1-a)/2$.

In $\mathbb R$, $[0,1]$ is not open because any ball around zero includes negative numbers. But $[0,1]$ is open as a subset of the metric space $X=[0,1]$ itself, where balls are relative to that space.

The empty set and the entire space are open. Arbitrary unions and finite intersections of open sets are open: a point of a union lies in some member; a point of a finite intersection has a ball with radius equal to the minimum of its finitely many available positive radii.

Infinite intersections need not be open. The intervals $(-1/n,1/n)$ are open, but their intersection is $\{0\}$, not open in $\mathbb R$.

### 9.8.4 Closed sets and limits

A set $F$ is closed when its complement is open. Equivalently in a metric space, $F$ contains every limit in the ambient space of convergent sequences of its elements.

**Proof.** If $F$ is closed and $x_n\in F$ converges to $x\notin F$, openness of the complement gives a ball around $x$ disjoint from $F$. Convergence forces eventual membership in that ball, impossible.

Conversely, if $F$ is not closed, some $x\notin F$ has every ball intersecting $F$. Choose $x_n\in F\cap B(x,1/n)$. Then $x_n\to x$, exhibiting a limit not in $F$.

The interval $[0,1]$ is closed because any convergent sequence in it has $0\le x\le1$ by the order limit laws. The set $(0,1)$ is not closed because $1/(n+1)\to0$ outside the interval.

Closed does not mean bounded. $\mathbb R$ and $[2,\infty)$ are closed in $\mathbb R$ but unbounded. Also a set need not be either open or closed; $[0,1)$ in $\mathbb R$ is neither.

The closure $\overline S$ consists of points whose every ball meets $S$. The interior consists of points with a ball contained in $S$. The boundary is the closure minus the interior. For $S=(0,1)$ the closure is $[0,1]$, interior is $(0,1)$, and boundary is $\{0,1\}$.

### 9.8.5 Convergence and continuity in metric spaces

Define $x_n\to x$ by replacing $|x_n-x|$ with $d(x_n,x)$. For $f:X\to Y$ between metric spaces with distances $d_X,d_Y$,

$$
\forall\varepsilon>0\ \exists\delta>0:
d_X(x,a)<\delta\Rightarrow d_Y(f(x),f(a))<\varepsilon
$$

defines continuity at $a$.

The sequence uniqueness proof and Cauchy definitions transfer directly because they depended on the triangle inequality, not particular coordinates. A function is continuous exactly when the inverse image of every open set is open: continuity gives an input ball contained in each inverse image, and conversely inverse images of output balls supply the required delta.

A metric space is complete when every Cauchy sequence converges to some point of the space. Closed subsets of complete metric spaces are complete with the inherited metric. Indeed the Cauchy sequence has a limit in the full space, and closedness places the limit in the subset.

### 9.8.6 Finite-dimensional vector spaces and norms

For $x\in\mathbb R^n$, the norm comparisons are

$$
\|x\|_\infty\le\|x\|_2\le\sqrt n\|x\|_\infty,
\qquad
\|x\|_2\le\|x\|_1\le\sqrt n\|x\|_2.
$$

The first pair follows from each $|x_i|\le\|x\|_\infty$ and the largest component's contribution to the squared sum. The second upper bound is Cauchy–Schwarz; squaring the one norm shows it dominates the two norm.

Therefore convergence in any of the three norms is equivalent to coordinatewise convergence: if $\|x_k-x\|_\infty\to0$, each coordinate converges; conversely, for finitely many coordinates, choose the largest of their convergence cutoffs.

A Cauchy sequence of vectors in $\mathbb R^n$ has Cauchy coordinate sequences. By completeness of $\mathbb R$, each coordinate has a limit, and the vector converges to the vector of those limits. This proves completeness of $\mathbb R^n$ under these norms.

In infinite dimensions, the choice of norm or metric can fundamentally alter convergence and completeness. Finite-dimensional norm equivalence must not be transferred without proof.

---

## 9.9 Compactness and existence theorems

Boundedness and closedness individually do not guarantee that an optimization problem has a solution. Their combination in finite-dimensional Euclidean space yields compactness, a form of finiteness that supports powerful existence results.

### 9.9.1 Bolzano–Weierstrass theorem

**Theorem.** Every bounded sequence in $\mathbb R$ has a convergent subsequence.

**Proof.** Place the entire sequence in a closed interval $[a,b]$. Bisect it. At least one half contains infinitely many terms (counting by index); otherwise the original interval contains only finitely many. Select such a half and bisect again.

Continue to obtain nested closed intervals $I_k=[a_k,b_k]$ with lengths $(b-a)/2^k$, each containing infinitely many terms. The left endpoints are nondecreasing and bounded above; the right endpoints are nonincreasing and bounded below. By monotone convergence and the vanishing interval lengths they approach the same $L$. In particular $L\in I_k$ for every $k$.

Select indices $n_1<n_2<\cdots$ with $a_{n_k}^{\mathrm{seq}}\in I_k$, where $a_n^{\mathrm{seq}}$ denotes the original sequence term to distinguish it from interval endpoints. Infinitely many indices in each interval make this possible. Then

$$
|a_{n_k}^{\mathrm{seq}}-L|\le(b-a)/2^k\to0.
$$

Thus the selected subsequence converges. $\square$

In $\mathbb R^n$, extract a convergent subsequence of the first coordinates, then from that a subsequence with convergent second coordinates, and so on through the finitely many coordinates. The final subsequence converges in norm.

The theorem does not imply every bounded sequence converges. It guarantees at least one convergent subsequence.

### 9.9.2 Sequential compactness

A subset $K$ of a metric space is sequentially compact if every sequence in $K$ has a subsequence converging to a point **in $K$**.

For a closed and bounded set $K\subseteq\mathbb R^n$, Bolzano–Weierstrass gives the convergent subsequence, and closedness keeps its limit in $K$.

Conversely, sequential compactness in $\mathbb R^n$ implies boundedness and closedness. If $K$ were unbounded, choose $x_n\in K$ with $\|x_n\|>n$. No subsequence could converge, since its norms are unbounded. If $K$ were not closed, a sequence in $K$ would converge to a point outside it. Every subsequence would share that outside limit, contradicting sequential compactness.

Thus, in finite-dimensional Euclidean space, sequential compactness is equivalent to closedness and boundedness.

### 9.9.3 Open-cover compactness and Heine–Borel

An open cover of $K$ is a collection of open sets $\{U_i:i\in I\}$ whose union contains $K$. A finite subcover is a finite selection of members whose union still contains $K$.

A set is compact if every open cover has a finite subcover. In metric spaces this is equivalent to sequential compactness. We give a proof for the setting needed most in this volume.

**Heine–Borel theorem.** A subset of $\mathbb R^n$ is compact if and only if it is closed and bounded.

For the forward implication assume compactness. The balls $B(0,k)$ for positive integers $k$ cover $\mathbb R^n$ and hence $K$. A finite subcover implies $K$ lies in one such ball, so $K$ is bounded.

To show closedness, fix $x\notin K$. For each $y\in K$ let $r_y=\|x-y\|/3>0$. The balls $B(y,r_y)$ cover $K$. Select a finite subcover; let $r$ be the smallest of those selected radii. By the triangle inequality $B(x,r)$ is disjoint from every selected ball. Thus it is disjoint from $K$. The complement of $K$ is open. The empty set is compact, closed and bounded separately.

For the reverse implication, suppose $K$ is closed and bounded, yet has an open cover without a finite subcover. Enclose it in a closed cube. Bisect each side into halves. At least one of the resulting $2^n$ subcubes has an intersection with $K$ that cannot be covered by finitely many members of the cover; otherwise the finite union of these finite covers would cover $K$.

Repeat, selecting nested cubes of side length tending to zero, each with such a nonempty intersection. Their nested coordinate intervals yield a common point $x$; choosing one point of $K$ in each cube gives a sequence converging to $x$, so $x\in K$ by closedness. Some open cover member contains $x$ and therefore contains a ball around it. Eventually a selected cube lies entirely in that ball (its diameter tends to zero and it contains $x$), contradicting the choice of the cube.

This proof explains the dual notions: every sequence admits a convergent subsequence, and even an infinite family of local neighborhoods suffices via a finite subcollection.

### 9.9.4 Compactness in infinite-dimensional settings

Closed and bounded does not imply compactness in every metric space. Consider the space of square-summable real sequences with norm

$$
\|x\|_2=\left(\sum_{j=1}^\infty x_j^2\right)^{1/2}.
$$

The closed unit ball contains all standard coordinate vectors $e_j$. For $i\ne j$, $\|e_i-e_j\|_2=\sqrt2$. No subsequence is Cauchy, so no subsequence converges. The unit ball is not compact.

To see this directly with open covers, cover the ball with all open balls of radius $1/3$ centered at points of the unit ball. Each such ball contains at most one $e_j$, since two would have distance less than $2/3$. No finite selection covers them all.

This distinction becomes important for optimization over functions or infinite sequences. A proof valid for finite-dimensional parameters may need stronger assumptions in a genuinely infinite-dimensional setting.

### 9.9.5 Extreme value theorem

**Theorem.** A continuous real-valued function on a nonempty compact set $K\subseteq\mathbb R^n$ attains both a maximum and minimum.

First show $f$ is bounded above. If it were not, choose $x_n\in K$ with $f(x_n)>n$. Compactness gives a subsequence $x_{n_k}\to x^*\in K$. Continuity implies $f(x_{n_k})\to f(x^*)$, contradicting divergence of those function values. The same argument applied to $-f$ proves boundedness below.

Let $M=\sup f(K)$. Choose $x_n\in K$ with $M-1/n<f(x_n)\le M$. Extract a subsequence converging to $x_{\max}\in K$. By continuity, $f(x_{\max})=M$. Apply the same argument to $-f$ to attain the minimum.

This theorem proves existence, not uniqueness or an algorithm for finding the optimizer.

Consider minimizing $f(x)=x^2-4x+5=(x-2)^2+1$ on $K=[0,3]$. The theorem guarantees existence. Algebra identifies the minimizer $x=2$ with value 1, and the maximum $f(0)=5$.

Remove the endpoint 2 by restricting $K=[0,2)$ and the infimum 1 is not attained. If continuity is missing, existence may fail on even a compact domain: $f(x)=x$ for $x\in[0,1)$, $f(1)=0$ has supremum 1 without a maximum.

### 9.9.6 Continuous images of compact sets

If $f:K\to Y$ is continuous and $K$ is sequentially compact, then $f(K)$ is sequentially compact. Given any sequence $y_n\in f(K)$, choose $x_n\in K$ with $f(x_n)=y_n$. Extract a convergent subsequence $x_{n_k}\to x\in K$. Continuity gives $y_{n_k}\to f(x)\in f(K)$.

Alternatively, the inverse images of an open cover of $f(K)$ form an open cover of $K$, giving a finite subcover that transfers to the image. Therefore continuous images of compact sets are compact in the open-cover sense.

This is another way to understand the extreme value theorem: $f(K)$ is a nonempty compact set of real numbers, so it contains its supremum and infimum.

### 9.9.7 Coercivity and unbounded feasible sets

A continuous function $f:\mathbb R^n\to\mathbb R$ is coercive if $f(x)\to+\infty$ as $\|x\|\to\infty$. Equivalently, for every real $M$ there exists a radius $R$ such that $\|x\|>R$ implies $f(x)>M$.

If the feasible set $S$ is nonempty and closed, coercivity guarantees a minimum of $f$ over $S$. Pick $x_0\in S$. Choose $R\ge\|x_0\|$ such that outside that ball $f(x)>f(x_0)$. Then $S\cap\{\|x\|\le R\}$ is a nonempty compact set. The extreme value theorem gives a minimizer there, which also minimizes over the rest of $S$ because all outside points have higher value.

For the ridge objective from Chapter 7,

$$
f(x)=\|Ax-b\|_2^2+\lambda\|x\|_2^2,\quad\lambda>0,
$$

we have $f(x)\ge\lambda\|x\|_2^2$. Thus the objective is coercive and continuous, proving existence over any nonempty closed feasible set. Uniqueness over all of $\mathbb R^n$ was established by positive definiteness of the regularized normal equations. Over a general nonconvex closed set, uniqueness need not hold.

This is the kind of existence argument that underpins many optimization formulations.

---

## 9.10 Intermediate values and bisection

### 9.10.1 Intermediate value theorem

**Theorem.** If $f:[a,b]\to\mathbb R$ is continuous, then for every value $v$ between $f(a)$ and $f(b)$ there exists $c\in[a,b]$ such that $f(c)=v$.

Without loss of generality suppose $f(a)<v<f(b)$; equality at an endpoint is trivial. Define

$$
S=\{x\in[a,b]:f(x)\le v\},\qquad c=\sup S.
$$

Continuity near $a$ and $b$ implies $a<c<b$. If $f(c)<v$, continuity gives points just to the right of $c$ with values less than $v$, contradicting its upper-bound property. If $f(c)>v$, continuity gives a neighborhood around $c$ where $f>v$, contradicting the existence of points of $S$ arbitrarily close to $c$. Thus $f(c)=v$. When $f(a)>f(b)$, apply the same argument to $-f$ and $-v$.

The theorem expresses the no-jump property on an interval. A continuous function cannot go from one side of a level to the other without attaining that level.

### 9.10.2 Root existence

If $f(a)f(b)<0$, then by the intermediate value theorem there is at least one root in $(a,b)$. This is not a necessary condition: $f(x)=(x-1)^2$ has a root at 1 but can be positive at both endpoints of an interval surrounding it.

Nor does opposite sign guarantee a root without continuity. A step function that jumps directly from $-1$ to 1 never equals zero.

Continuity plus strict monotonicity yields uniqueness once a root exists. In general there may be many roots in the same bracket.

### 9.10.3 The bisection algorithm

Suppose $f$ is continuous on $[a_0,b_0]$ and its endpoint values have opposite signs. If neither is a root, evaluate $f$ at the midpoint

$$
m_k=\frac{a_k+b_k}{2}.
$$

If $f(m_k)=0$, stop. Otherwise exactly one of the two halves has endpoint values of opposite signs. Retain that half, preserving the invariant that a root lies in the current interval.

After $k$ interval reductions,

$$
b_k-a_k=\frac{b_0-a_0}{2^k}.
$$

The nested closed intervals yield a common limit $r$. Continuity and the maintained opposite-sign bracket imply $f(r)=0$ (if the sign of the limiting value were strictly positive or negative, sufficiently late endpoints would share that sign). The midpoint at stage $k$ obeys the bound

$$
|m_k-r|\le\frac{b_0-a_0}{2^{k+1}}.
$$

Hence to achieve error at most $\varepsilon$, it suffices to perform

$$
k\ge\max\left(0,\left\lceil\log_2\frac{b_0-a_0}{2\varepsilon}\right\rceil\right)
$$

interval reductions, unless an exact root is found sooner.

This is an analytical certificate in exact arithmetic. In floating point it assumes computed signs correctly reflect the mathematical signs and interval endpoints remain distinguishable.

### 9.10.4 Worked example

Solve $x^2-2=0$ on $[1,2]$.

| Stage $k$ | Current bracket | Midpoint | $f(m_k)$ |
|---:|---|---:|---:|
| 0 | $[1,2]$ | 1.5 | 0.25 |
| 1 | $[1,1.5]$ | 1.25 | -0.4375 |
| 2 | $[1.25,1.5]$ | 1.375 | -0.109375 |
| 3 | $[1.375,1.5]$ | 1.4375 | 0.06640625 |
| 4 | $[1.375,1.4375]$ | 1.40625 | -0.0224609375 |

The bracket widths decrease predictably. For absolute error at most $10^{-6}$, $k=19$ suffices since $1/2^{20}\approx9.537\times10^{-7}$.

The method may use more evaluations than derivative-based approaches, but it is robust under its continuity and sign assumptions. Later calculus chapters will derive Newton's method, which can converge much faster locally but requires other conditions.

### 9.10.5 Residuals versus location error for nonlinear roots

A root approximation $x$ has residual $|f(x)|$. This is not interchangeable with $|x-r|$.

For $f(x)=x^3$ at the root $r=0$, $x=10^{-3}$ has residual $10^{-9}$ but location error $10^{-3}$. Near flat functions, small residuals can hide much larger root errors.

If $|f(x)-f(r)|\ge m|x-r|$ for a known $m>0$, then $|x-r|\le |f(x)|/m$. This lower sensitivity bound is the nonlinear analogue of the linear conditioning reasoning from Chapter 7. Bisection instead certifies a location error through the enclosing interval, even without such a bound.

---

## 9.11 Uniform continuity and Lipschitz bounds

### 9.11.1 Pointwise versus uniform continuity

Continuity on $D$ means

$$
\forall a\in D\ \forall\varepsilon>0\ \exists\delta>0\
\forall x\in D:\ d(x,a)<\delta\Rightarrow d(f(x),f(a))<\varepsilon.
$$

The required delta may depend on the point $a$.

Uniform continuity requires

$$
\boxed{\forall\varepsilon>0\ \exists\delta>0\
\forall x,y\in D:\ d(x,y)<\delta\Rightarrow d(f(x),f(y))<\varepsilon.}
$$

The same delta must work everywhere in $D$. The order of quantifiers is the essential difference.

On $\mathbb R$, $f(x)=x^2$ is continuous but not uniformly continuous. Take $x_n=n$ and $y_n=n+1/n$. Their distance tends to zero, but

$$
|f(y_n)-f(x_n)|=2+1/n^2\ge2.
$$

For epsilon 1, no positive delta suffices globally.

On $[-M,M]$, however, $|x^2-y^2|=|x-y||x+y|\le2M|x-y|$. For $M>0$, choose $\delta=\varepsilon/(2M)$. For $M=0$ the result is immediate.

### 9.11.2 Heine–Cantor theorem

**Theorem.** Every continuous function on a compact metric space is uniformly continuous.

We prove it for a sequentially compact domain, which includes compact subsets of Euclidean space. If $f$ were not uniformly continuous, some $\varepsilon_0>0$ would admit pairs $x_n,y_n$ with $d(x_n,y_n)<1/n$ and $d(f(x_n),f(y_n))\ge\varepsilon_0$.

By sequential compactness extract $x_{n_k}\to x\in K$. The triangle inequality implies $y_{n_k}\to x$ too. Continuity forces both output subsequences to converge to $f(x)$, so their mutual distance tends to zero. Contradiction.

Uniform continuity guarantees a common input-resolution requirement across a compact operating region. Its proof may not give an explicit numerical delta; stronger properties are often preferred when designing quantitative algorithms.

### 9.11.3 Lipschitz continuity

A function $f:X\to Y$ is Lipschitz on $D\subseteq X$ if a finite constant $L\ge0$ exists such that

$$
d_Y(f(x),f(y))\le Ld_X(x,y)\quad\text{for all }x,y\in D.
$$

The number $L$ is a Lipschitz constant, not necessarily smallest. If $L>0$, choose $\delta=\varepsilon/L$ to prove uniform continuity. If $L=0$ the function is constant on the domain and uniformly continuous.

For a linear map $A$ between normed spaces, Chapter 6 showed

$$
\|Ax-Ay\|\le\|A\|\|x-y\|.
$$

Thus its induced norm is a Lipschitz constant (in fact the least one). An affine transformation $Ax+b$ has the same sensitivity because the offset cancels.

For bounded scalar multiplication on $[-M,M]$, $f(x)=x^2$ has Lipschitz constant $2M$. For $f(x)=\sqrt x$ on $[0,1]$, no finite Lipschitz constant works because

$$
\frac{|\sqrt x-\sqrt0|}{|x-0|}=\frac1{\sqrt x}\to+\infty.
$$

Yet it is uniformly continuous. For $x\ge y\ge0$, $(\sqrt x-\sqrt y)^2\le x-y$ (expand and use $\sqrt{xy}\ge y$). Therefore $|\sqrt x-\sqrt y|\le\sqrt{|x-y|}$, and $\delta=\varepsilon^2$ suffices.

The implications are

~~~text
Lipschitz ──► uniformly continuous ──► continuous
             (reverse implications generally false)
~~~

### 9.11.4 Propagation of perturbations

If $f$ has Lipschitz constant $L_f$ and $g$ has Lipschitz constant $L_g$ on compatible domains, their composition has constant $L_fL_g$:

$$
d(f(g(x)),f(g(y)))\le L_f d(g(x),g(y))
\le L_fL_g d(x,y).
$$

In a pipeline, multiplying stage bounds provides a worst-case bound on error amplification. The bound may be conservative, because not every input perturbation can be worst-case at every stage simultaneously.

For a piecewise model, the relevant Lipschitz estimate must hold across the pieces, not merely inside each piece. A hard threshold is not Lipschitz on any interval containing its jump. Conversely, $\min(x,c)$ and $\max(x,c)$ are both 1-Lipschitz for real inputs: checking the cases separated by $c$ proves it.

---

## 9.12 Multivariable limits and continuity

In optimization and scientific computing, inputs are usually vectors. Let $f:D\subseteq\mathbb R^n\to\mathbb R^m$. At an accumulation point $a$, define

$$
\lim_{x\to a}f(x)=b
$$

when for every $\varepsilon>0$ some $\delta>0$ satisfies

$$
0<\|x-a\|<\delta\Rightarrow\|f(x)-b\|<\varepsilon
$$

for all $x\in D$. Use any of the equivalent finite-dimensional norms developed earlier. The resulting limit notion is unchanged.

### 9.12.1 Componentwise limits

Write $f(x)=(f_1(x),\ldots,f_m(x))^T$. Since vector convergence is coordinatewise convergence in finite dimensions, the vector function limit equals $b=(b_1,\ldots,b_m)^T$ exactly when every component limit is $b_i$.

For example,

$$
f(x,y)=(x^2+y,\ x-y)^T
$$

is continuous everywhere by polynomial continuity for each coordinate and the sum and product limit laws.

The scalar function of coordinates $f(x,y)$ is continuous at $(a,b)$ if its output tends to $f(a,b)$ whenever the entire input vector tends to $(a,b)$. It is not enough for the function to be continuous in each variable separately.

### 9.12.2 Different approach paths

Let

$$
f(x,y)=\frac{xy}{x^2+y^2},\qquad (x,y)\ne(0,0).
$$

Along the path $y=0$ with $x\ne0$, $f=0$. Along $y=x$ with $x\ne0$, $f=1/2$. The two paths approach the origin and produce different constant outputs. Therefore the joint limit at $(0,0)$ does not exist.

Here is a subtler example:

$$
g(x,y)=\frac{x^2y}{x^4+y^2}.
$$

Along every straight line $y=mx$ with finite $m$,

$$
g(x,mx)=\frac{mx}{x^2+m^2}\to0
$$

when $m\ne0$; it is identically zero for $m=0$. Along the vertical line $x=0$, it is also zero for $y\ne0$.

But along the curved path $y=x^2$, $g(x,x^2)=1/2$. Thus even checking **all straight-line paths** is not enough to prove a multivariable limit.

### 9.12.3 Prove a joint limit using a norm bound

Consider

$$
h(x,y)=\frac{x^2y}{x^2+y^2},\qquad (x,y)\ne(0,0).
$$

We have

$$
|h(x,y)|=|y|\frac{x^2}{x^2+y^2}\le|y|\le\sqrt{x^2+y^2}.
$$

Hence $\delta=\varepsilon$ in the Euclidean norm proves the limit is zero at the origin. This single bound works for every path, curved or otherwise. Define $h(0,0)=0$ to make the function continuous there.

### 9.12.4 Matrix maps and quadratic continuity

For $A\in\mathbb R^{m\times n}$, continuity of $x\mapsto Ax$ follows directly from $\|Ax-Ay\|\le\|A\|\|x-y\|$. Similarly $f(x)=x^THx$ satisfies

$$
\begin{aligned}
|x^THx-y^THy|
&=|(x-y)^THx+y^TH(x-y)|\\
&\le\|H\|_2(\|x\|_2+\|y\|_2)\|x-y\|_2.
\end{aligned}
$$

On a ball of radius $R$, the function is Lipschitz with constant $2R\|H\|_2$. Such bounds prove continuity of a quadratic optimization objective and quantify how much its value can change under perturbation.

### 9.12.5 Feasible sets defined by continuous functions

Suppose $g_i:\mathbb R^n\to\mathbb R$ and $h_j:\mathbb R^n\to\mathbb R$ are continuous. The feasible set

$$
S=\{x:g_i(x)\le0\ \forall i,\quad h_j(x)=0\ \forall j\}
$$

is closed. Each individual constraint is the inverse image of a closed set under a continuous function, hence closed; intersections of closed sets are closed.

For example, the set $\{x\in\mathbb R^2:x_1^2+x_2^2\le1,\ x_1+x_2=0\}$ is closed and bounded, so compact. Every continuous objective attains a minimum on it.

With strict inequality $g_i(x)<0$, the corresponding feasible set is open rather than generally closed. A minimum may be approached at an excluded boundary.

This is not a purely technical distinction. In practical resource-allocation models, excluding or including a capacity boundary changes both the permitted decisions and the mathematical existence guarantees.

---

## 9.13 Contraction mappings and fixed-point convergence

### 9.13.1 Fixed points

A fixed point of a self-map $g:X\to X$ is an element $x^*$ such that $g(x^*)=x^*$.

A root of $f(x)=0$ can often be written as a fixed-point problem. For example, $g(x)=x-\alpha f(x)$ with fixed nonzero $\alpha$ has exactly the roots of $f$ as its fixed points, provided the expression and domain are suitable.

Many different maps can have the same fixed points but wildly different iteration behavior. For $f(x)=x-1$, the map $g(x)=1$ reaches the solution immediately, whereas $g(x)=2x-1$ has the same fixed point but iterates diverge from it unless initialized there.

We need a property that guarantees convergence, not merely existence of a fixed point.

### 9.13.2 Contraction condition

A map $g:X\to X$ is a contraction on a metric space $(X,d)$ if there exists $0\le q<1$ such that

$$
d(g(x),g(y))\le qd(x,y)
$$

for every $x,y\in X$.

The self-map requirement matters: each application must stay inside the region on which the contraction guarantee holds. The metric space must also be complete for the existence guarantee below.

### 9.13.3 Banach fixed-point theorem

**Theorem.** If $X$ is a nonempty complete metric space and $g:X\to X$ is a contraction with constant $q<1$, then $g$ has exactly one fixed point $x^*\in X$. For every $x_0\in X$, the iteration $x_{k+1}=g(x_k)$ converges to $x^*$.

**Proof of existence.** From the contraction property,

$$
d(x_{k+1},x_k)\le q^kd(x_1,x_0).
$$

For integers $m>n$, use repeated triangle inequalities:

$$
\begin{aligned}
d(x_m,x_n)
&\le\sum_{k=n}^{m-1}d(x_{k+1},x_k)\\
&\le d(x_1,x_0)\sum_{k=n}^{m-1}q^k\\
&\le\frac{q^n}{1-q}d(x_1,x_0).
\end{aligned}
$$

The final bound approaches zero as $n$ increases. This proves the sequence is Cauchy. Completeness gives a limit $x^*\in X$. Since Lipschitz maps are continuous, $x_{k+1}=g(x_k)$ converges to $g(x^*)$ as well as $x^*$. By uniqueness of limits $g(x^*)=x^*$.

**Proof of uniqueness.** If $u,v$ are fixed points, then $d(u,v)=d(g(u),g(v))\le qd(u,v)$. As $1-q>0$, we must have $d(u,v)=0$, so $u=v$. $\square$

The theorem simultaneously supplies existence, uniqueness and convergence from any initial point in the certified space.

### 9.13.4 A priori and a posteriori error estimates

The proof provides the a priori estimate

$$
d(x_n,x^*)\le\frac{q^n}{1-q}d(x_1,x_0),
$$

where we let $m\to\infty$ in the Cauchy bound. It depends on the initial step and allows an iteration budget to be planned before the computation.

An a posteriori estimate uses a measured late step. For $n\ge1$,

$$
\boxed{d(x_n,x^*)\le\frac{q}{1-q}d(x_n,x_{n-1}).}
$$

This follows by summing the geometric tail of future increments, which are bounded by $q^j$ times the last increment.

Alternatively, using the fixed-point residual $r_n=d(x_n,g(x_n))$,

$$
\begin{aligned}
d(x_n,x^*)&\le d(x_n,g(x_n))+d(g(x_n),g(x^*))\\
&\le r_n+q d(x_n,x^*),
\end{aligned}
$$

so

$$
\boxed{d(x_n,x^*)\le\frac{r_n}{1-q}.}
$$

This is a rigorous conversion from a computable residual to unknown solution error, under the contraction hypothesis. The denominator becomes large when $q$ is close to 1, explaining why a small update is not always convincing.

### 9.13.5 Worked nonlinear contraction

Let $g(x)=1/(2+x)$ on $X=[0,1]$. Since $1/3\le g(x)\le1/2$, the interval is mapped into itself. It is closed in the complete space $\mathbb R$, hence complete.

For $x,y\in[0,1]$,

$$
|g(x)-g(y)|=\frac{|x-y|}{(2+x)(2+y)}\le\frac14|x-y|.
$$

Thus $q=1/4$ is a contraction constant. The unique fixed point satisfies

$$
x=\frac1{2+x}\Rightarrow x^2+2x-1=0,
$$

so the fixed point in $[0,1]$ is $\sqrt2-1$.

Starting at $x_0=0$,

| $k$ | $x_k$ |
|---:|---:|
| 0 | 0 |
| 1 | $1/2=0.5$ |
| 2 | $2/5=0.4$ |
| 3 | $5/12\approx0.416667$ |
| 4 | $12/29\approx0.413793$ |
| 5 | $29/70\approx0.414286$ |

The limit is approximately $0.4142135624$. The iterates oscillate about it, so monotone convergence of the whole sequence is not available. Contraction theory still guarantees convergence.

At $n=5$, the last step is $(29/70-12/29)=1/2030$, so the a posteriori bound is $(1/3)(1/2030)=1/6090\approx0.00016420$. The actual error is about $0.00007215$, within the certified bound.

### 9.13.6 Why the hypotheses matter

- **Incomplete space:** $g(x)=x/2$ maps $(0,1)$ into itself and contracts with $q=1/2$. Its iterates approach 0, outside the space; no fixed point exists there.
- **Not a self-map:** $g(x)=x/2+1$ contracts on $[0,1]$ but maps most points outside it. Its real fixed point is 2, not in the specified region.
- **Not a strict contraction:** $g(x)=1-x$ maps $[0,1]$ into itself and has Lipschitz constant 1. It has a unique fixed point $1/2$, but iterations from other points oscillate.

These examples prevent the common error of claiming convergence merely because a map is continuous or its action seems small.

### 9.13.7 Linear and nonlinear local models

For $g(x)=Gx+c$, an induced norm $\|G\|<1$ makes it a contraction on the complete space $\mathbb R^n$. Linear spectral theory from Chapter 8 gave a stronger convergence characterization $\rho(G)<1$; an operator norm bound is one convenient sufficient certificate.

For a nonlinear $g$, the contraction inequality may hold only near a fixed point. A local convergence proof must also establish that the chosen neighborhood is invariant under iteration, or otherwise prove the iterates remain in it. Later calculus will relate Lipschitz and contraction bounds to derivative matrices.

The distinction between global and local guarantees is particularly important when deploying algorithms on workload distributions unlike those on which a model was initially tested.

---

## 9.14 Sequences of functions and interchange of limits

Some approximations refine an entire function rather than a single scalar. A polynomial approximation, grid-based value function or learned surrogate may assign predictions across a whole input domain. There are different notions of convergence for these functions.

### 9.14.1 Pointwise convergence

A sequence of functions $f_n:D\to\mathbb R$ converges pointwise to $f$ if for every fixed $x\in D$, $f_n(x)\to f(x)$:

$$
\forall x\in D\ \forall\varepsilon>0\ \exists N\
\forall n\ge N:\ |f_n(x)-f(x)|<\varepsilon.
$$

The needed cutoff may depend on both $x$ and $\varepsilon$.

### 9.14.2 Uniform convergence

Uniform convergence requires one cutoff for all $x$:

$$
\boxed{\forall\varepsilon>0\ \exists N\
\forall n\ge N\ \forall x\in D:\ |f_n(x)-f(x)|<\varepsilon.}
$$

Equivalently,

$$
\sup_{x\in D}|f_n(x)-f(x)|\to0.
$$

If this supremum is not finite for some early terms, uniform convergence can still hold as long as sufficiently late terms have uniformly small finite errors.

For $f_n(x)=x/n$ on $[0,1]$, the uniform error is $1/n$. It converges uniformly to zero. On $\mathbb R$, the same functions converge pointwise to zero but the supremum error is infinite for every $n$.

### 9.14.3 A continuous sequence with a discontinuous limit

Let $f_n(x)=x^n$ on $[0,1]$. Every $f_n$ is continuous. For $0\le x<1$, $x^n\to0$; at $x=1$, $x^n=1$. The pointwise limit is

$$
f(x)=\begin{cases}0&0\le x<1,\\1&x=1.\end{cases}
$$

It is discontinuous at 1.

The sequence is not uniformly convergent: for any finite $n$, let $x_n=(1/2)^{1/n}<1$. Then $f_n(x_n)=1/2$, but $f(x_n)=0$. The error is at least $1/2$ for every $n$.

On $[0,r]$ for a fixed $r<1$, the uniform error is at most $r^n\to0$. The troublesome region lies arbitrarily close to the endpoint 1.

This example is a warning about numerical validation on finite grids. Each fixed interior grid point may converge, while a narrow region of poor approximation moves between grid points.

### 9.14.4 Uniform limits preserve continuity

**Theorem.** If $f_n$ is continuous at $a$ for every $n$ and $f_n\to f$ uniformly on the domain, then $f$ is continuous at $a$.

**Proof.** Given $\varepsilon>0$, choose one $n$ large enough that $|f_n(x)-f(x)|<\varepsilon/3$ for all $x$. Continuity of this particular $f_n$ gives $\delta$ such that $d(x,a)<\delta$ implies $|f_n(x)-f_n(a)|<\varepsilon/3$. Then

$$
|f(x)-f(a)|
\le |f(x)-f_n(x)|+|f_n(x)-f_n(a)|+|f_n(a)-f(a)|<\varepsilon.
$$

Thus $f$ is continuous. $\square$

The uniform bound allows us to choose the approximation stage before choosing inputs near $a$. With pointwise convergence, the stage may depend upon $x$ and cannot serve this proof.

### 9.14.5 Uniform Cauchy property and function spaces

Consider $C([0,1])$, the space of continuous real functions on $[0,1]$, with supremum norm $\|f\|_\infty=\sup_{x\in[0,1]}|f(x)|$. The norm is finite by the extreme value theorem.

This is a complete normed space (a Banach space). If $(f_n)$ is Cauchy in supremum norm, for every $x$ the scalar sequence $(f_n(x))$ is Cauchy, so define $f(x)$ to be its real limit. The uniform Cauchy property gives, for all $n,m\ge N$ and all $x$,

$$
|f_n(x)-f_m(x)|<\varepsilon/2.
$$

Let $m\to\infty$ for each $x$ to obtain $|f_n(x)-f(x)|\le\varepsilon/2$ for all $x$. Thus $f_n\to f$ uniformly. The uniform limit theorem yields continuity of $f$, and the limit belongs to the function space.

This extends Banach's fixed-point theorem from vectors to functions. In later sequential-decision volumes, operators acting on value functions may be contractions under a suitable supremum norm, allowing iterative methods to converge to an optimal value function.

### 9.14.6 Uniform convergence of function series

The Weierstrass M-test is a useful sufficient condition. If functions $g_k:D\to\mathbb R$ satisfy $|g_k(x)|\le M_k$ for every $x$, with $M_k\ge0$ and $\sum M_k<\infty$, then $\sum g_k$ converges uniformly and absolutely.

For each $x$, absolute convergence follows from comparison. For $m>n$, uniformly in $x$,

$$
\left|\sum_{k=n+1}^m g_k(x)\right|\le\sum_{k=n+1}^m M_k.
$$

The convergent numerical series has arbitrarily small tails. Letting $m\to\infty$ bounds the function-series remainder uniformly, proving the result.

Example: on $[-1/2,1/2]$ the geometric function series $\sum_{k=0}^\infty x^k$ converges uniformly to $1/(1-x)$ since $|x^k|\le(1/2)^k$. The same series is not uniformly convergent on $[0,1)$: for any truncation index the errors become arbitrarily large as $x\to1$.

Do not exchange limits, derivatives, integrations or infinite summations indiscriminately. Uniform convergence gives some important interchange guarantees, but it does not generally guarantee convergence of derivatives. Later chapters supply additional hypotheses appropriate to each operation.

---

## 9.15 Case study: stable adaptation under changing workload

This case study is a deliberately simplified model of a runtime tuning a continuous execution-policy parameter. It demonstrates how to turn analysis into a concrete performance and robustness argument. The coefficients and workload values are invented; they are not measured properties of Ola-RT or any other actual system.

### 9.15.1 A fixed environment

Let $\theta_k\in[0,1]$ be a normalized policy parameter and $w\in[0,1]$ a normalized workload measurement. Suppose an update rule is

$$
\theta_{k+1}=g_w(\theta_k)=0.6\theta_k+0.2w.
$$

The interval is invariant because $g_w(\theta)\in[0,0.8]$ for $\theta,w\in[0,1]$. For fixed $w$,

$$
|g_w(\theta)-g_w(\phi)|=0.6|\theta-\phi|.
$$

The complete space $[0,1]$ and contraction factor $q=0.6$ satisfy Banach's theorem. The unique equilibrium satisfies

$$
\theta^*=0.6\theta^*+0.2w
\Rightarrow\theta^*=0.5w.
$$

For $w=0.8$ and $\theta_0=0$, the fixed point is 0.4 and the iterates are $0,0.16,0.256,0.3136,0.34816,\ldots$. Their error satisfies exactly

$$
|\theta_k-\theta^*|=0.4(0.6)^k.
$$

To reduce the error to at most $10^{-3}$, require $0.6^k\le1/400$. Taking logarithms and remembering that $\log 0.6<0$ gives

$$
k\ge\left\lceil\frac{\log(1/400)}{\log(0.6)}\right\rceil=12.
$$

This is a convergence statement about the defined toy rule, not a statement that the equilibrium gives the globally optimal real scheduling policy. The optimality of the chosen target would require a separate objective and analysis.

### 9.15.2 A moving environment

Now allow a time-varying workload $w_k$. The update is $\theta_{k+1}=g_{w_k}(\theta_k)$, with instantaneous fixed point $p_k=0.5w_k$. Define tracking error

$$
e_k=|\theta_k-p_k|.
$$

Using the triangle inequality,

$$
\begin{aligned}
e_{k+1}
&=|g_{w_k}(\theta_k)-p_{k+1}|\\
&\le|g_{w_k}(\theta_k)-g_{w_k}(p_k)|+|p_k-p_{k+1}|\\
&\le0.6e_k+|p_{k+1}-p_k|.
\end{aligned}
$$

Suppose workloads satisfy $|w_{k+1}-w_k|\le0.1$. Then instantaneous fixed points move at most 0.05 per step, so

$$
e_{k+1}\le0.6e_k+0.05.
$$

Unroll the recurrence:

$$
e_k\le0.6^ke_0+\frac{0.05(1-0.6^k)}{1-0.6}
=0.6^ke_0+0.125(1-0.6^k).
$$

Consequently $\limsup e_k\le0.125$. This is a worst-case tracking guarantee, not necessarily the actual error under a particular bounded workload trajectory.

An important distinction emerges: convergence to a fixed point under stationary inputs is not the same as maintaining a small tracking error when the target changes. A changing workload may have no single limit.

### 9.15.3 Add disturbance and numerical error

Suppose a computed update also contains additive error $\eta_k$ with $|\eta_k|\le0.002$:

$$
\widehat\theta_{k+1}=0.6\widehat\theta_k+0.2w_k+\eta_k.
$$

If necessary, clip the computed result to $[0,1]$ using $P(z)=\min(1,\max(0,z))$. This projection is 1-Lipschitz, and $P(p_k)=p_k$. Therefore whether the update is unclipped or uses this projection, the same bound holds:

$$
e_{k+1}\le0.6e_k+0.05+0.002.
$$

The asymptotic upper bound for the tracking error is now $0.052/(1-0.6)=0.13$.

More generally, if a contraction has factor $q<1$ and per-step disturbance at most $d$, then

$$
e_k\le q^k e_0+\frac{d(1-q^k)}{1-q}.
$$

This quantifies how a strong contraction suppresses initial errors and bounds accumulated persistent disturbance. When $q$ is near 1, even small disturbances can dominate eventual accuracy.

### 9.15.4 From smooth parameters to discrete actions

If the runtime converts $\widehat\theta$ into a binary action at a threshold, the discrete policy may change abruptly even though the underlying update is contractive. For example $\pi(\theta)=1$ when $\theta\ge0.4$ and 0 otherwise.

Near this threshold, small tracking errors can invalidate a conclusion about action selection. One might use separate enter/exit thresholds (hysteresis) and account for switching costs. Establishing a bound on a continuous parameter is therefore not the end of policy evaluation.

The following design questions should be answered separately:

- What is the domain, and is it invariant?
- Is the update contractive under a justified metric?
- How fast can the target move?
- How large are measurement and computational disturbances?
- Do continuous-parameter error guarantees translate into action-level feasibility?
- Does the target actually minimize the intended cost?

Later volumes will generalize these questions to optimization, stochastic systems and adaptive decision policies.

---

## 9.16 Computational laboratory — convergence certificates

**Goal:** implement and verify bisection, contraction error estimates, and examples where apparently small numerical changes do not establish convergence.

The program below uses Python's standard library. The exact examples use rational arithmetic to keep rounding separate from the theoretical inequalities. The floating-point experiments illustrate failure modes, not rigorous interval arithmetic for arbitrary transcendental functions.

### 9.16.1 Complete runnable program

~~~python
from fractions import Fraction as F
from math import sqrt
import random


def bisect_exact(f, a, b, tol, max_steps=10000):
    """Rational bisection; f must give exact signs, with a root bracketed.

    Returns the enclosing interval and number of interval reductions.
    Continuity on the interval is a mathematical precondition.
    """
    a, b, tol = F(a), F(b), F(tol)
    if a > b or tol <= 0:
        raise ValueError("invalid bracket or tolerance")
    fa, fb = f(a), f(b)
    if fa == 0:
        return a, a, 0
    if fb == 0:
        return b, b, 0
    if (fa < 0) == (fb < 0):
        raise ValueError("opposite signs required")
    k = 0
    # The midpoint location error is at most half the interval width.
    while b - a > 2 * tol:
        if k == max_steps:
            raise RuntimeError("budget exhausted")
        m = (a + b) / 2
        fm = f(m)
        k += 1
        if fm == 0:
            return m, m, k
        if (fa < 0) == (fm < 0):
            a, fa = m, fm
        else:
            b, fb = m, fm
    return a, b, k


def contraction_iterate(g, x0, q, tol, interval, max_steps=1000):
    """Use a supplied, mathematically justified contraction constant.

    Rational scalar implementation. Domain check is not a proof of
    invariance for all possible inputs, nor is the supplied q verified.
    Returns x, theoretical bound, iteration number.
    """
    q, tol, x = F(q), F(tol), F(x0)
    a, b = map(F, interval)
    if not (0 <= q < 1 and tol > 0 and a <= x <= b):
        raise ValueError("invalid contraction parameters")
    for k in range(1, max_steps + 1):
        y = F(g(x))
        if not a <= y <= b:
            raise ValueError("iterate left declared domain")
        delta = abs(y - x)
        bound = q * delta / (1 - q)
        if bound <= tol:
            return y, bound, k
        x = y
    raise RuntimeError("budget exhausted")


def moving_target_trace(workloads, initial, disturbances):
    """Clipped scalar adaptation from Section 9.15."""
    w = list(map(F, workloads))
    eta = list(map(F, disturbances))
    if len(w) != len(eta) + 1:
        raise ValueError("need one more workload than disturbances")
    if not w or any(not 0 <= wi <= 1 for wi in w):
        raise ValueError("workloads must lie in [0,1]")
    x = F(initial)
    if not 0 <= x <= 1:
        raise ValueError("invalid initial state")
    q = F(3, 5)
    errors = [abs(x - w[0]/2)]
    bounds = [errors[0]]
    for k, disturbance in enumerate(eta):
        y = q*x + w[k]/5 + disturbance
        x = min(F(1), max(F(0), y))
        drift = abs(w[k+1] - w[k])/2
        bounds.append(q*bounds[-1] + drift + abs(disturbance))
        errors.append(abs(x - w[k+1]/2))
    return errors, bounds


def harmonic_sum(n):
    return sum((F(1, k) for k in range(1, n + 1)), F(0))


def tests():
    # Exact bracket for sqrt(2), independent of rounded root digits.
    tol = F(1, 10**6)
    a, b, k = bisect_exact(lambda x: x*x-2, 1, 2, tol)
    assert a*a <= 2 <= b*b
    assert b-a <= 2*tol
    assert k == 19
    midpoint = (a + b)/2
    print("sqrt(2) approximation:", float(midpoint),
          "radius bound:", float((b-a)/2), "reductions:", k)

    # Endpoint cases and sign check.
    assert bisect_exact(lambda x: x-2, 2, 5, tol) == (2, 2, 0)
    try:
        bisect_exact(lambda x: x*x+1, -1, 1, tol)
    except ValueError:
        pass
    else:
        raise AssertionError("missing bracket validation")

    # Nonlinear contraction on [0,1].
    g = lambda x: 1/(2+x)
    x, error, k = contraction_iterate(g, 0, F(1,4),
                                     F(1,10**9), (0,1))
    # Obtain a much tighter exact enclosing interval for sqrt(2)-1.
    lo, hi, _ = bisect_exact(lambda z: z*z+2*z-1, 0, 1, F(1,10**15))
    assert x-error <= hi and x+error >= lo
    # Stronger test: the full independently certified tight bracket fits
    # inside our a posteriori error bound, for this particular run.
    assert x-error <= lo <= hi <= x+error
    assert error <= F(1,10**9)
    print("fixed point:", float(x), "error bound:", float(error),
          "iterations:", k)

    # Contraction with q=0: a constant map reaches its fixed point.
    assert contraction_iterate(lambda x: F(1,2), 0, 0, tol, (0,1)) == (
        F(1,2), F(0), 1
    )

    # The recurrence bound in the adaptive case study.
    w = [F(4,5), F(7,10), F(6,10), F(1,2), F(6,10)]
    eta = [F(1,500), -F(1,500), F(0), F(1,500)]
    errors, bounds = moving_target_trace(w, F(0), eta)
    assert all(e <= b for e,b in zip(errors,bounds))
    for n, e in enumerate(errors):
        bound = F(3,5)**n * errors[0] + F(13,100)*(1-F(3,5)**n)
        assert e <= bound

    # Tiny consecutive changes do not imply convergence.
    for j in range(1, 7):
        assert harmonic_sum(2**j) >= 1 + F(j,2)
    # Pointwise but not uniform convergence near x=1:
    # For x_n=1-1/(2n), Bernoulli's inequality gives x_n^n >= 1/2.
    for n in (1, 2, 8, 50, 500):
        xn = 1 - F(1,2*n)
        assert xn < 1 and xn**n >= F(1,2)

    # 100 reproducible randomized exact brackets, known rational roots.
    rng = random.Random(9)
    for _ in range(100):
        root = F(rng.randint(-100, 100), rng.randint(1, 100))
        l, h, _ = bisect_exact(lambda x: x-root, root-1, root+2, tol)
        assert l <= root <= h
        assert h-l <= 2*tol

    # 100 exact affine contractions with known fixed points.
    for _ in range(100):
        q = F(rng.randint(0, 9), 10)
        p = F(rng.randint(0, 10), 10)
        start = F(rng.randint(0, 10), 10)
        g = lambda x: q*x + (1-q)*p
        x, bound, _ = contraction_iterate(g, start, q, tol, (0,1))
        assert abs(x-p) <= bound <= tol

    # Binary64 stagnation: a mathematically positive increment is lost.
    assert 1.0 + 2.0**-54 == 1.0
    print("All exact convergence-certificate tests passed.")


if __name__ == "__main__":
    tests()
~~~

### 9.16.2 What is actually certified?

In the bisection example, exact fractions allow polynomial evaluation and sign comparisons without rounding. The interval guarantee still depends on continuity of the specified mathematical function and the initial bracket. The code cannot infer continuity merely by sampling.

In the contraction routine, the supplied $q$ is part of the mathematical model, not a statistic inferred from the current update. The program checks that visited iterates lie in the declared domain, but the theorem needs invariance and contraction for every input in that domain. These were derived independently for the example. A small measured ratio of two consecutive steps does not prove a global contraction constant.

The independently constructed root interval in the test makes it possible to examine the a posteriori bound without assuming that a binary64 approximation to $\sqrt2-1$ is exact.

### 9.16.3 Floating-point stopping and stagnation

Binary64 cannot represent every real number. At $x=1.0$, adding $2^{-54}$ rounds back to 1.0 in ordinary round-to-nearest arithmetic. A program that interprets $\widehat x_{k+1}=\widehat x_k$ as absolute proof that the mathematical update is zero may be wrong.

In floating-point bisection, a sufficiently small bracket may contain no distinct representable midpoint. A robust implementation checks for midpoint stagnation and reports the achievable resolution, as well as evaluating residuals at an appropriate scale. In a sign-changing root search, rounded signs near zero may themselves be unreliable. Rigorous numerical certificates may require error bounds on evaluations or interval arithmetic.

The exact rational laboratory is intended for small educational cases. Fractions may grow large during iteration, making them unsuitable as a general high-performance solver. More efficient numerical methods and appropriate error control will be developed later.

### 9.16.4 Further computational projects

1. Implement epsilon–N cutoff functions for $1/n$, $1/n^2$ and $q^n$ for $0<q<1$. Use exact arithmetic for rational inputs where practical. Verify the required bounds on selected tails and distinguish computed tests from mathematical proofs.
2. Implement bisection using binary64, including stopping on midpoint stagnation and a maximum iteration budget. Compare against the exact rational reference on polynomial roots.
3. Plot the family $x^n$ on $[0,1]$ for growing $n$. Compare a fixed grid against a grid with adaptively selected points near 1. Explain how finite sampling can conceal nonuniform convergence.
4. Compare the convergence of iterations $x_{k+1}=(x_k+1)/2$ and $x_{k+1}=2x_k-1$ from the same starting point. Explain their fixed points and different stability.
5. Simulate the adaptive tracking example with piecewise constant, slowly varying and rapidly alternating workloads. Record error against the deterministic bound; specify when the assumed workload-drift bound fails.
6. Port bisection and contraction iteration to Rust or C++. Separate the numerical type, iteration budget, residual calculation and status reporting. Do not treat reaching the budget as success.
7. Design an adaptive solver interface that returns a candidate, stopping reason, residual, optional certified bound and the assumptions under which the bound is valid.

---

## 9.17 Exercises and mastery checks

Work through these problems without immediately consulting a numerical solver. For proof questions, explicitly identify the quantifiers and dependencies. For computational tasks, state what your experiment verifies and what remains a theorem to be proved. No complete solutions are provided; the worked examples are your starting patterns.

### A. The real numbers and sequence convergence

**9.1.** Find the supremum, infimum, maximum and minimum, when they exist, of $(-2,4]$, $\{2-1/n:n\ge1\}$ and $\{(-1)^n/n:n\ge1\}$.

**9.2.** Prove that a nonempty bounded-below subset of $\mathbb R$ has an infimum using the least upper bound property applied to the negated set.

**9.3.** Prove that for each $\varepsilon>0$ there is a positive integer $N$ with $1/N<\varepsilon$, using the Archimedean property. Explain why this helps in convergence proofs.

**9.4.** Prove using the epsilon–N definition that $5/n\to0$. Give an explicit cutoff function of $\varepsilon$.

**9.5.** Prove directly from the definition that $(2n-3)/(n+1)\to2$. Find a cutoff for $\varepsilon=10^{-3}$.

**9.6.** Use the triangle inequality to prove that if $a_n\to a$ and $b_n\to b$, then $a_n-b_n\to a-b$.

**9.7.** State the exact quantified negation of the claim $a_n\to L$. Use it to show that $a_n=1+(-1)^n$ does not converge to $L=1$.

**9.8.** Show that $a_n=\sin n/n$ converges. Does the sequence $\sin n$ itself necessarily converge? Give a mathematical justification for the latter question (you may use standard trigonometric addition identities).

**9.9.** Let $a_n=(-1)^n+2/n$. Determine its limit superior and limit inferior and justify both using tail bounds.

**9.10.** Construct a bounded nonconvergent sequence with three distinct convergent subsequences. Explain why no subsequence of a convergent sequence can have a different limit.

### B. Monotonicity, Cauchy sequences and series

**9.11.** Let $a_1=1$ and $a_{n+1}=(a_n+4)/2$. Prove that the sequence is monotone and bounded, then identify its limit.

**9.12.** Let $a_1=1$ and $a_{n+1}=\sqrt{2+a_n}$. Show that $1\le a_n\le2$, establish monotonicity and find the limit. Do not assume convergence before proving it.

**9.13.** Prove that $a_n=1/n$ is Cauchy directly from the definition, without first using its known limit.

**9.14.** Explain how a rational Cauchy sequence can fail to converge within $\mathbb Q$. Construct or describe a rational approximation sequence for an irrational real number.

**9.15.** Prove that the harmonic partial sums are not Cauchy by comparing $s_{2n}$ and $s_n$. Explain why vanishing consecutive increments fail to imply the Cauchy property.

**9.16.** Calculate $\sum_{k=0}^\infty 3(1/4)^k$. Determine how many terms from $k=0$ suffice to guarantee a tail smaller than $10^{-5}$.

**9.17.** Prove $\sum_{n=2}^\infty1/[n(n-1)]=1$ by telescoping. Use comparison to prove convergence of $\sum_{n=2}^\infty1/n^3$.

**9.18.** Explain the distinction between $O(n^{-2})$, $o(n^{-2})$ and asymptotic equivalence to $n^{-2}$. Give a nonzero sequence illustrating each, and one that is big-O but not little-o.

### C. Function limits and continuity

**9.19.** Prove $\lim_{x\to-1}(4x+7)=3$ with an epsilon–delta argument.

**9.20.** Prove $\lim_{x\to2}x^2=4$ by explicitly bounding $|x+2|$ on a suitable neighborhood.

**9.21.** Find $\lim_{x\to3}(x^2-9)/(x-3)$. Explain why this does not justify evaluating the original quotient at 3.

**9.22.** For a piecewise function equal to $x+1$ when $x<0$ and $2x+3$ when $x\ge0$, determine both one-sided limits at 0 and classify its discontinuity.

**9.23.** Construct two sequences approaching 0 on which $\cos(1/x)$ has distinct constant values. Use the sequential characterization to disprove the limit.

**9.24.** Prove directly from the definition that $f(x)=5/(1+x^2)$ is continuous at zero. State an explicit delta.

**9.25.** Give an example of a function continuous everywhere on a bounded domain yet unbounded, and explain why the extreme value theorem is not contradicted.

**9.26.** Prove that the composition of continuous functions is continuous by tracking the two input tolerances. Clearly distinguish which tolerance depends on which function.

**9.27.** Analyze the continuity relative to the domain $\{0\}\cup\{1/n:n\ge1\}$ of the function $f(0)=0$, $f(1/n)=1$. Identify the isolated points and the accumulation point.

### D. Metric spaces, compactness and existence

**9.28.** Verify the metric axioms for the discrete metric. Prove that any convergent sequence under this metric must eventually be constant.

**9.29.** For $x=(3,-4,12)^T$, calculate the one, two and infinity norms. Verify the norm comparison inequalities.

**9.30.** Prove that the set $\{x\in\mathbb R^2: x_1+x_2=1\}$ is closed using the sequential criterion. Is it bounded? Is it compact?

**9.31.** Show that $K=\{x\in\mathbb R^2:\|x\|_2\le2,\ x_1\ge0\}$ is compact and identify an example of a continuous objective with more than one minimizer on $K$.

**9.32.** Explain why the unit coordinate vectors $e_n$ in the infinite-dimensional square-summable sequence space have no convergent subsequence. What hypothesis of Heine–Borel is missing?

**9.33.** Prove that the intersection of arbitrary closed sets is closed by taking complements and using the union property for open sets. Construct an infinite union of closed subsets of $\mathbb R$ that is not closed.

**9.34.** Let $f(x)=x^4-3x+1$. Prove by continuity and coercivity that a global minimum exists over $\mathbb R$. Do not calculate its location using differentiation yet.

**9.35.** Show that $f(x,y)=x^2+y^2$ has an infimum but no minimum on $\{(x,y):0<x^2+y^2\le1\}$. Identify exactly which existence assumption fails.

**9.36.** Prove that $x^3+x-1=0$ has exactly one real root, using the intermediate value theorem and the strict monotonicity of $x^3+x$.

**9.37.** Apply bisection to $f(x)=x^3-5$ on $[1,2]$ for four interval reductions. Give the final midpoint and a certified bound on its absolute error. Determine the required number of reductions to achieve $10^{-8}$.

### E. Uniform continuity, multivariable limits and contraction

**9.38.** Prove $f(x)=3x-2$ is globally Lipschitz and calculate its smallest Lipschitz constant. Extend the reasoning to an affine vector map with Euclidean norm.

**9.39.** Show that $f(x)=1/x$ is not uniformly continuous on $(0,1]$ by constructing two input sequences whose distance tends to zero but whose output distance does not.

**9.40.** Prove that $x^3$ is Lipschitz on $[-M,M]$ without calculus, using the factorization of a difference of cubes. Find a Lipschitz constant.

**9.41.** Investigate $\lim_{(x,y)\to(0,0)}(x^2-y^2)/(x^2+y^2)$ using two approach paths.

**9.42.** Prove $\lim_{(x,y)\to(0,0)}xy^2/(x^2+y^2)=0$ by a bound valid for every path. Extend the function continuously at the origin.

**9.43.** For $g(x)=(x+3)/4$ on $[0,2]$, verify invariance and contraction, prove the existence of a unique fixed point, and calculate the error bound from the starting point $x_0=0$ after five iterations.

**9.44.** Prove that if $g$ is a contraction with constant $q$, its $k$-fold composition is a contraction with constant at most $q^k$. What is its unique fixed point?

**9.45.** An iteration has a proven contraction factor $q=0.95$. Two successive iterates differ by $10^{-5}$. Derive the a posteriori bound on the distance of the more recent iterate from the fixed point. Contrast this with treating the difference itself as the error.

**9.46.** Construct a contraction on an incomplete metric space with no fixed point, and a continuous self-map of a complete metric space with no fixed point. Explain which theorem hypothesis is missing in each example.

### F. Function convergence and implementation

**9.47.** Determine the pointwise limit of $f_n(x)=1/(1+nx)$ on $[0,1]$. Prove that convergence is not uniform there, but is uniform on $[\delta,1]$ for each fixed $\delta>0$.

**9.48.** Prove uniform convergence of $\sum_{k=1}^\infty x^k/k^2$ on $[-1,1]$ using the Weierstrass M-test. Explain why the limit is continuous.

**9.49.** Implement bisection for $x^3-5=0$ using exact fractions and binary64. Compare location-error brackets, residuals and stopping reasons. Explain why a small residual alone is insufficient to certify a specified location error.

**9.50.** For a normalized adaptive update $\theta_{k+1}=0.7\theta_k+0.15w_k$, with $w_k\in[0,1]$ and per-step drift $|w_{k+1}-w_k|\le0.04$, derive the instantaneous fixed point, prove invariance of $[0,1]$, and bound the tracking error with and without an additive disturbance bounded by $0.003$. Verify the bound on simulated workload trajectories and distinguish the theoretical assumptions from observed evidence.

### Mastery interview

**Challenge 1 — Explain.** Why does showing $|x_{n+1}-x_n|\to0$ not establish that $(x_n)$ converges? Give a counterexample and explain which stronger property would imply convergence in $\mathbb R$.

Proceed sequentially after you can explain the first challenge:

- **Recall:** state the epsilon–delta and Cauchy definitions without looking.
- **Predict:** classify a function limit using multiple approach paths and a uniform bound where appropriate.
- **Debug:** explain why an iterative solver can stop prematurely because of floating-point stagnation.
- **Implement:** construct bisection with a bracket certificate.
- **Design:** establish a contraction and tracking-error guarantee for a parameter update.
- **Teach:** explain how compactness and continuity prove existence of an optimum without finding it.

---

## 9.18 Summary and connection to the next chapter

The foundational language of convergence can be summarized as follows:

| Concept | Essential relation or guarantee |
|---|---|
| Completeness of $\mathbb R$ | Nonempty bounded-above sets have a supremum |
| Sequence convergence | Every tail eventually lies in any chosen neighborhood of the limit |
| Cauchy property | All sufficiently late pairs of terms become arbitrarily close |
| Monotone convergence | Bounded monotone real sequences converge |
| Function limit | Nearby punctured inputs map arbitrarily close to a common output |
| Continuity | The function limit agrees with its value at the point, when the limit applies |
| Compactness in $\mathbb R^n$ | Closed and bounded |
| Extreme value theorem | Continuous real objectives attain extrema on nonempty compact sets |
| Intermediate value theorem | Continuous functions attain intermediate levels on intervals |
| Uniform continuity | One input tolerance works everywhere for a chosen output tolerance |
| Lipschitz continuity | $d(f(x),f(y))\le Ld(x,y)$ |
| Banach fixed-point theorem | A contraction self-map of a nonempty complete space has a unique attracting fixed point |
| Uniform convergence | $\sup_x|f_n(x)-f(x)|\to0$ |

The most important habit is to distinguish a finite observation from a universal guarantee. A small residual is not automatically a small solution error, boundedness is not convergence, a finite infimum is not necessarily attained, and pointwise accuracy is not uniform accuracy. Theorems give us the missing conditions that connect those different concepts.

Chapters 5–8 established the geometry and algebra of finite-dimensional systems. Chapter 9 has established the language of their limiting behavior. We are now ready to study differentiation: slopes, rates of change, linear approximation of nonlinear functions, and the calculus tools that later make optimization and dynamical modeling possible.

> **Keynote:** If two consecutive iterates look the same, your algorithm may have converged. Or your floating-point format may have simply given up. Know which one.

### References and further reading

This chapter is an original exposition, including its proofs, worked examples, synthetic adaptive-system model and computational laboratory. For the connection between convergence theory and numerical iteration, the following sections of the supplied project reference were consulted:

- Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 2, §2.1, “Fixed-Point Iteration” (printed pp. 16–18): fixed-point convergence, Lipschitz bounds and local error estimates; Chapter 7, §7.1 (printed p. 98): extension of functional iteration to vector systems.

For a fuller treatment of general real analysis, a dedicated introductory analysis text covering completeness, compactness, differentiation, Riemann integration and sequences of functions is recommended as a companion. The supplied numerical-analysis text emphasizes numerical algorithms rather than a standalone systematic real-analysis curriculum.

