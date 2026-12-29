# Chapter 18 — Foundations of Probability

> A probability model does not tell you which future will happen. It tells you how to reason consistently about all the futures that might.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Construct a sample space, specify events and distinguish outcomes from observations.
- State the axioms of probability and derive their fundamental consequences.
- Use counting arguments only when elementary outcomes really are equally likely.
- Compute conditional probabilities, distinguish dependence from independence, and use the law of total probability and Bayes' theorem.
- Identify a random variable as a measurable function on a probability space.
- Work with probability mass functions, density functions, cumulative distribution functions, survival functions and quantiles.
- Derive and apply common discrete and continuous probability distributions.
- Construct joint, marginal and conditional distributions and check independence.
- Transform random variables, compute elementary convolution probabilities and sample from distributions.
- Formulate uncertainty models for inference workloads, resource constraints and diagnostic observations.
- Extend MathCore with validated probability distributions and reproducible experiments.

**Prerequisites:** Chapters 2–4 (sets, logic, functions and combinatorics), Chapters 9–12 (analysis, continuity, differentiation and integration), Chapters 14–17 (modelling and dynamical systems).

**Scope:** This chapter establishes probability laws. Chapter 19 is devoted to expectation, variance, covariance, conditional expectation, laws of large numbers and probabilistic convergence. Stochastic processes, statistical inference, Bayesian filtering and sequential decisions are developed further in later volumes. Numerical engineering examples are synthetic; parameter choices are illustrative rather than observations from an actual system.

---

## 18.1 Why probability exists

Suppose you are designing an inference engine. Two requests may arrive at the same time and use the same model, but one may contain 100 input tokens and another 10,000. Even equal prompt lengths do not guarantee equal output lengths or completion times. At a future instant, you may not know how many requests will arrive, how much memory they will occupy, or whether a worker will be available.

A deterministic model could describe what happens for a **given** request trace. It cannot, on its own, quantify your uncertainty about which trace will occur. Rather than invent one representative trace and treat it as certain, probability assigns weights to possible outcomes.

For example, a model might describe the number of requests arriving during the next second by a random integer $N$ and assign probabilities

$$
P(N=0),\quad P(N=1),\quad P(N=2),\ldots.
$$

Once the law of $N$ is specified, you can ask for the probability of more requests than the scheduler can process. The question is not merely whether overload is possible; it is how frequently overload would occur under the assumptions of the model.

### 18.1.1 Uncertainty versus deterministic complexity

In Chapter 17, the logistic map

$$
x_{k+1}=rx_k(1-x_k)
$$

was deterministic, yet could be sensitive to its initial state. Probability is a different abstraction. We can assign a probability distribution to the initial state of a deterministic system, to its parameters or inputs, or explicitly model random state transitions.

For a fixed deterministic function $F$, an uncertain initial $X_0$ induces a distribution for $X_1=F(X_0)$. There is no need for the map itself to contain randomness. Alternatively, a model with an uncertain disturbance $W_k$ may take the form

$$
X_{k+1}=F(X_k,u_k,W_k).
$$

Here $X_k$ is the state, $u_k$ is a decision, and $W_k$ represents uncertainty. Later volumes study how the law of the state changes with the chosen decision and how the decision should respond to new information.

### 18.1.2 Three questions with different answers

| Question | Mathematical activity |
|---|---|
| Given a law for arrivals, what is the probability of overload? | Probability |
| Given observed arrival counts, what arrival law or parameters are plausible? | Statistical inference |
| Given uncertainty about arrivals, what admission policy should we use? | Decision-making under uncertainty |

These activities interact but are not identical. A correct probability calculation can produce a poor recommendation if its assumptions are wrong. A well-fitted statistical model can still lead to an inferior decision if the objective or feasibility constraints are poorly represented.

### 18.1.3 Interpretations of probability

Probability can represent long-run relative frequency under repeated comparable experiments, or a coherent degree of belief about a currently unknown outcome given available information. For example, the frequency of packet failures under controlled tests can motivate a frequency interpretation; uncertainty about which workload regime is currently active can motivate a belief interpretation.

The same mathematical axioms apply to both. Distinguish a model probability such as $0.01$ from a measured relative frequency such as 9 failures in 900 trials. The latter is a data-derived quantity, subject to sampling variability and representativeness of the trials. It is not an exact proof of the former.

---

## 18.2 Sample spaces, outcomes and events

### 18.2.1 Specify the experiment before calculating anything

A random experiment is a mechanism whose outcome is described as uncertain by the model. The **sample space** $\Omega$ is the set of possible elementary outcomes. A single outcome is written $\omega\in\Omega$.

Imagine two workers, each of which completes a task or times out. Use $S$ for success and $F$ for timeout. A natural sample space is

$$
\Omega=\{(S,S),(S,F),(F,S),(F,F)\}.
$$

The order matters: $(S,F)$ means worker 1 succeeds and worker 2 fails; $(F,S)$ means the reverse.

An event is a measurable subset of $\Omega$. For example,

$$
A=\{(S,S),(S,F)\},
\qquad
B=\{(S,F),(F,S)\}.
$$

$A$ occurs when worker 1 succeeds; $B$ occurs when exactly one worker succeeds. If the observed outcome is $(S,F)$, both events occurred.

A sample space should retain enough information to answer the intended questions. If we instead record only the count of successes, the space becomes $\{0,1,2\}$. That is sufficient for a count-based decision but cannot identify which worker timed out. Two descriptions of the same experiment can have different levels of resolution.

### 18.2.2 Finite, countable and uncountable spaces

| Experiment | Sample space | Type |
|---|---|---|
| Cache hit or miss | $\{H,M\}$ | Finite |
| Number of arrivals in a time interval | $\{0,1,2,\ldots\}$ | Countably infinite |
| Idealized nonnegative service time | $[0,\infty)$ | Uncountable |
| Infinite sequence of binary outcomes | $\{0,1\}^{\mathbb N}$ | Uncountable |

In practice timestamps and floating-point measurements use finite precision, but a continuous idealization can be useful. The type of the mathematical space depends on the chosen model, not solely on the storage format used in code.

### 18.2.3 Event algebra

The set operations from Chapter 2 become logical operations on events.

| Set operation | Interpretation |
|---|---|
| $A^c$ | A does not occur |
| $A\cup B$ | A or B or both occur |
| $A\cap B$ | Both occur |
| $A\setminus B$ | A occurs but B does not |
| $A\subseteq B$ | A occurring implies B occurs |
| $\varnothing$ | Impossible event |
| $\Omega$ | Entire space |

Disjoint (mutually exclusive) events satisfy $A\cap B=\varnothing$. Exhaustive events have union $\Omega$. A partition consists of pairwise disjoint nonempty events whose union is the entire space.

Returning to the two workers, let $C=\{(F,F)\}$ be total failure. The events of zero, one and two successes form a partition. The events "worker 1 succeeds" and "worker 2 succeeds" are not disjoint, because both can occur at once.

De Morgan's laws give

$$
(A\cup B)^c=A^c\cap B^c,\qquad
(A\cap B)^c=A^c\cup B^c.
$$

These are useful when computing failure of redundant systems.

### 18.2.4 Indicator functions

An event can be represented numerically by its indicator:

$$
\mathbf1_A(\omega)=
\begin{cases}1,&\omega\in A,\\0,&\omega\notin A.\end{cases}
$$

For a request that violates an SLO, the indicator is 1 on violation and 0 otherwise. Summing indicators over an observed trace gives a violation count.

The following identities hold pointwise:

$$
\mathbf1_{A^c}=1-\mathbf1_A,\quad
\mathbf1_{A\cap B}=\mathbf1_A\mathbf1_B,\quad
\mathbf1_{A\cup B}=\mathbf1_A+\mathbf1_B-\mathbf1_A\mathbf1_B.
$$

They foreshadow the relationship between events and expectation in Chapter 19.

---

## 18.3 Probability spaces and the axioms

The formal foundation is a triple

$$
\boxed{(\Omega,\mathcal F,P).}
$$

$\Omega$ is the sample space; $\mathcal F$ is the collection of permitted measurable events; $P$ assigns probabilities to those events.

### 18.3.1 Why a sigma-algebra is needed

For a finite or countably infinite sample space we can normally take $\mathcal F=2^\Omega$, the power set. In an uncountable space, not every subset can in general be consistently assigned the usual length-like or volume-like probabilities. We use a collection $\mathcal F$ with the closure properties needed for probability calculations.

A sigma-algebra is a family of subsets of $\Omega$ satisfying:

1. $\Omega\in\mathcal F$.
2. $A\in\mathcal F$ implies $A^c\in\mathcal F$.
3. For $A_1,A_2,\ldots\in\mathcal F$, the countable union $\bigcup_{n=1}^{\infty}A_n$ belongs to $\mathcal F$.

These imply $\varnothing\in\mathcal F$ and closure under countable intersections by De Morgan's laws.

For real-valued observations, the Borel sigma-algebra $\mathcal B(\mathbb R)$ is generated by open intervals. It contains the intervals, their complements, countable unions and intersections, including the kinds of threshold events used throughout this book.

A sigma-algebra captures which distinctions the model can express. Suppose $\Omega$ consists of all detailed outcomes of a task, but the only observation is whether it passed. The collection $\{\varnothing,A,A^c,\Omega\}$ describes precisely the events determined by that observation. Later, information over time is represented by increasing sigma-algebras called filtrations.

### 18.3.2 Kolmogorov's axioms

A probability measure is a mapping $P:\mathcal F\to[0,1]$ satisfying:

1. **Nonnegativity:** $P(A)\ge0$ for all measurable events.
2. **Normalization:** $P(\Omega)=1$.
3. **Countable additivity:** for pairwise disjoint measurable events $A_1,A_2,\ldots$,

$$
P\left(\bigcup_{i=1}^{\infty}A_i\right)=
\sum_{i=1}^{\infty}P(A_i).
$$

The axioms are minimal constraints for consistency. They are not algorithms for determining the correct probabilities of real events. Those require assumptions, data or physical models.

### 18.3.3 Derive the properties rather than memorizing them

**Empty event.** Since $\Omega=\Omega\cup\varnothing$ is a disjoint union, $1=1+P(\varnothing)$, so $P(\varnothing)=0$.

**Complement.** The events $A,A^c$ are disjoint and exhaustive. Therefore

$$
P(A^c)=1-P(A).
$$

**Monotonicity.** If $A\subseteq B$, then $B=A\cup(B\setminus A)$ disjointly. Hence $P(B)=P(A)+P(B\setminus A)\ge P(A)$.

**Difference.** The decomposition of $A$ into $A\setminus B$ and $A\cap B$ gives

$$
P(A\setminus B)=P(A)-P(A\cap B).
$$

**Addition rule.** The union $A\cup B$ is the disjoint union of $A$ and $B\setminus A$:

$$
\boxed{P(A\cup B)=P(A)+P(B)-P(A\cap B).}
$$

If $A,B$ are not disjoint, simply adding their probabilities counts the intersection twice.

### 18.3.4 Worked example: failures of two components

Let $A$ mean a memory allocation fails on a request and $B$ mean a timeout occurs. Suppose $P(A)=0.04$, $P(B)=0.06$, and $P(A\cap B)=0.015$.

$$
P(A\cup B)=0.04+0.06-0.015=0.085.
$$

The probability of neither event is $0.915$. The probability of exactly one is $0.085-0.015=0.07$. The individual failure probabilities alone would not determine these results; the intersection encodes the relationship between the failures.

### 18.3.5 Inclusion–exclusion and union bounds

For three events,

$$
\begin{aligned}
P(A\cup B\cup C)
&=P(A)+P(B)+P(C)\\
&\quad-P(A\cap B)-P(A\cap C)-P(B\cap C)\\
&\quad+P(A\cap B\cap C).
\end{aligned}
$$

To understand the signs, consider an outcome in all three events. It was counted three times in the first line, subtracted three times in the second, then restored once in the third.

For any finite or countable family, the union bound is

$$
\boxed{P\left(\bigcup_i A_i\right)\le\sum_iP(A_i).}
$$

One proof disjointifies the events: set $B_i=A_i\setminus\bigcup_{j<i}A_j$, so $B_i\subseteq A_i$, and apply countable additivity to the $B_i$. No independence assumption is needed.

Suppose four sources of SLO violation each have probability at most 0.002. The chance of at least one is at most 0.008. This gives a conservative risk budget even if the failure mechanisms are dependent. It does not establish the exact probability.

For two events with fixed marginal probabilities $p,q$, their joint probability satisfies the Fréchet bounds

$$
\max(0,p+q-1)\le P(A\cap B)\le\min(p,q).
$$

The upper bound follows from set inclusion; the lower follows from $P(A\cup B)\le1$. If two components each have 0.01 failure probability, their simultaneous failure may range from zero to 0.01. Multiplying the probabilities is an additional modelling assumption.

### 18.3.6 Continuity of a probability measure

Let $A_1\subseteq A_2\subseteq\cdots$ be increasing events with union $A$. The disjoint increments $A_1,A_2\setminus A_1,\ldots$ have probabilities summing to $P(A)$. Partial sums equal $P(A_n)$, so

$$
P(A_n)\to P(A).
$$

For a decreasing sequence $A_n\downarrow A=\bigcap_n A_n$, apply the increasing result to complements to obtain the same conclusion. This will justify right-continuity and endpoint limits of distribution functions.

An important distinction: a nonempty event can have probability zero. If $U$ is uniform on $[0,1]$, the event $U=1/2$ is nonempty but has probability zero. Likewise a probability-one event need not contain every outcome. "Almost surely" means probability one, not logical necessity.

---

## 18.4 Finite probability and counting

### 18.4.1 Assigning weights to outcomes

On a finite sample space $\Omega=\{\omega_1,\ldots,\omega_n\}$, choose nonnegative weights $p_i$ summing to one. Then

$$
P(A)=\sum_{\omega_i\in A}p_i.
$$

These assignments satisfy the axioms. For equally likely elementary outcomes, $p_i=1/n$, making

$$
P(A)=\frac{|A|}{|\Omega|}.
$$

This formula is valid only for equiprobable elementary outcomes. Being able to list two possibilities does not establish that each has probability one half.

Example: selecting a worker uniformly at random from five healthy and three overloaded workers makes the probability of selecting an overloaded worker $3/8$. A latency-aware load balancer may assign different selection probabilities; a simple cardinality ratio no longer works.

### 18.4.2 Sampling without replacement

An inspection samples three distinct accelerators uniformly from a rack of 12, of which four have an identified fault. The total number of unordered samples is $\binom{12}{3}=220$.

The event of exactly two faulty accelerators has $\binom42\binom81=48$ possibilities, so

$$
P(X=2)=48/220=12/55\approx0.21818.
$$

To find at least one, use the complement:

$$
P(X\ge1)=1-\frac{\binom83}{\binom{12}3}
=1-\frac{56}{220}=\frac{41}{55}\approx0.74545.
$$

The sampling mechanism matters. If the samples were independent draws with replacement, the probability of no fault would instead be $(8/12)^3=8/27$, giving probability of at least one $19/27\approx0.70370$.

### 18.4.3 Ordered outcomes and unequal count probabilities

Consider three independent equiprobable binary flags. The space of ordered triples has eight equally likely outcomes, but the count $K$ of flags equal to one takes four values with probabilities

$$
P(K=0)=1/8,\quad P(K=1)=3/8,\quad
P(K=2)=3/8,\quad P(K=3)=1/8.
$$

The count values are not equally likely because they summarize different numbers of elementary outcomes. This is the reason combinatorial coefficients appear in the binomial distribution.

### 18.4.4 A hash-collision approximation

Suppose $n$ keys are independently assigned uniformly to $m$ hash values. For $n\le m$, the first key can occupy any value; the second must avoid one value, the third must avoid two, and so on. Thus

$$
P(\text{no collision})=\prod_{j=0}^{n-1}\left(1-\frac jm\right).
$$

For $n>m$, no-collision probability is zero by the pigeonhole principle. For $n$ small relative to $m$, use $\log(1-z)\approx-z$:

$$
\log P(\text{no collision})\approx-\frac{n(n-1)}{2m},
\qquad
P(\text{collision})\approx1-e^{-n(n-1)/(2m)}.
$$

For $m=10,000$ and $n=100$, the exponent is $-0.495$, giving probability about 0.3904. This is an approximation for independent uniform assignments, not a guarantee about any particular hash implementation. In floating-point arithmetic use a sum of log1p terms for the exact product in log space.

---

## 18.5 Conditional probability and multiplication rules

New information changes the relevant sample space. If a monitoring system reports that one workload is long, your probability of a deadline violation may change.

For events $A,B$ with $P(B)>0$, define

$$
\boxed{P(A\mid B)=\frac{P(A\cap B)}{P(B)}.}
$$

We restrict the original probability measure to outcomes in $B$ and renormalize to total probability one.

Conditional probability is itself a probability measure as a function of $A$ for a fixed positive-probability $B$: nonnegativity, normalization and countable additivity follow directly from the original axioms. Therefore the usual algebraic rules hold within that conditioned space.

### 18.5.1 Worked example: identifying a workload

Suppose a randomly selected request belongs to one of these categories:

| | Deadline met | Deadline missed | Total |
|---|---:|---:|---:|
| Short prompt | 0.665 | 0.035 | 0.700 |
| Long prompt | 0.210 | 0.090 | 0.300 |
| Total | 0.875 | 0.125 | 1.000 |

Let $L$ denote long prompt and $M$ a missed deadline. The unconditional miss probability is 0.125.

$$
P(M\mid L)=0.09/0.30=0.30,
\qquad
P(L\mid M)=0.09/0.125=0.72.
$$

Both use the same intersection, but different denominators. Long prompts miss deadlines 30% of the time in the synthetic model; 72% of missed deadlines are long prompts. These statements answer different questions.

### 18.5.2 Chain rule

Rearranging the conditional definition gives

$$
P(A\cap B)=P(B)P(A\mid B)=P(A)P(B\mid A)
$$

when the displayed conditionals are defined.

For a sequence, apply the identity recursively:

$$
P(A_1\cap\cdots\cap A_n)
=P(A_1)\prod_{i=2}^nP(A_i\mid A_1\cap\cdots\cap A_{i-1}),
$$

provided the conditioning probabilities are positive. If a prefix has probability zero, the full intersection has probability zero, and the undefined later factors should not be treated as ordinary numbers.

For a three-stage processing pipeline, suppose the first stage succeeds with probability 0.99; the second succeeds conditional on first-stage success with probability 0.98; the third succeeds conditional on both earlier successes with probability 0.95. Overall success is

$$
0.99(0.98)(0.95)=0.92169.
$$

No independence was assumed. The probabilities were explicitly conditional.

### 18.5.3 Probability trees and path probabilities

A tree can decompose a process into consecutive outcomes. Each branch carries a conditional probability. Multiply branch probabilities down a path; add probabilities of disjoint paths.

~~~text
request
├─ short   0.7
│  ├─ met     0.95  → 0.665
│  └─ missed  0.05  → 0.035
└─ long    0.3
   ├─ met     0.70  → 0.210
   └─ missed  0.30  → 0.090
~~~

The leaves are joint outcomes. Their probabilities sum to one. If they do not, check that the branches are exhaustive and each conditional branch set sums to one.

---

## 18.6 The law of total probability and Bayes' theorem

### 18.6.1 Decompose over hidden conditions

Let $H_1,\ldots,H_m$ be a partition with positive probabilities. Every occurrence of $A$ belongs to exactly one intersection $A\cap H_i$. By additivity and the multiplication rule,

$$
\boxed{P(A)=\sum_{i=1}^mP(A\mid H_i)P(H_i).}
$$

Zero-probability partition elements can be omitted in this finite formula.

In the workload example,

$$
P(M)=0.05(0.7)+0.30(0.3)=0.125.
$$

The miss probability is a weighted mixture of conditional rates. It is not their unweighted arithmetic average, unless the two classes have equal probability.

### 18.6.2 Inverting conditional probabilities

Bayes' theorem follows by equating the two factorizations of the joint probability:

$$
P(H_i\mid A)P(A)=P(A\mid H_i)P(H_i).
$$

Substitute the law of total probability into the denominator:

$$
\boxed{P(H_i\mid A)=
\frac{P(A\mid H_i)P(H_i)}
{\sum_jP(A\mid H_j)P(H_j)}.}
$$

The terminology:

- **Prior:** $P(H_i)$, information before observing $A$.
- **Likelihood:** $P(A\mid H_i)$, probability of this evidence under each hypothesis.
- **Evidence:** $P(A)$, marginal probability of the observation.
- **Posterior:** $P(H_i\mid A)$, updated probability of the hypothesis.

A likelihood considered as a function of the hypothesis is not generally itself a normalized distribution over hypotheses.

### 18.6.3 Worked example: a regime detector

A synthetic inference workload has two regimes: normal $N$ with prior 0.9, and overloaded $O$ with prior 0.1. A detector emits an alarm $A$ with

$$
P(A\mid O)=0.9,\qquad P(A\mid N)=0.08.
$$

Find the posterior probability of overload given the alarm.

$$
\begin{aligned}
P(A)&=0.9(0.1)+0.08(0.9)=0.162,\\
P(O\mid A)&=\frac{0.09}{0.162}=\frac59\approx0.55556.
\end{aligned}
$$

Despite strong sensitivity (0.9), the probability of overload after an alarm is only about 55.6%, because normal operation is much more common and false alarms occur.

Imagine 10,000 comparable observations with proportions exactly matching the model:

| Actual regime | Alarm | No alarm | Total |
|---|---:|---:|---:|
| Overloaded | 900 | 100 | 1,000 |
| Normal | 720 | 8,280 | 9,000 |
| Total | 1,620 | 8,380 | 10,000 |

Among the 1,620 alarms, 900 are associated with overload. The table illustrates expected proportions, not measured data.

For no alarm,

$$
P(O\mid A^c)=\frac{0.1(0.1)}{0.838}\approx0.01193.
$$

The detector's observed outcome informs the hidden regime, but neither observation establishes certainty.

### 18.6.4 Odds and sequential observations

For a binary hypothesis $H$, the posterior odds are

$$
\frac{P(H\mid A)}{P(H^c\mid A)}
=\frac{P(A\mid H)}{P(A\mid H^c)}
\frac{P(H)}{P(H^c)}
$$

when denominators are positive. The first ratio on the right is the likelihood ratio. It measures how much more compatible the evidence is with one hypothesis than another.

If repeated observations are conditionally independent given a fixed hidden hypothesis, their likelihood ratios multiply. For two alarms in the example, the likelihood ratio is $(0.9/0.08)^2$. Prior odds are $1/9$; posterior odds become $14.0625$, giving posterior about 0.93361.

If overload can change between observations or alarms have correlated errors, this calculation may be inappropriate. One must model transitions and conditional dependence. A hidden Markov model in Volume III handles a changing latent regime; posterior beliefs become a state for subsequent decisions.

### 18.6.5 From a posterior to an action

A posterior is not itself a policy. Suppose the cost of taking an unnecessary protective action is 2 units and the cost of failing to take it during overload is 10 units, with zero costs for correct choices. If $p$ is the posterior overload probability, the model-weighted losses are $2(1-p)$ for protecting and $10p$ for not protecting.

Protecting gives the smaller modeled loss when $p>2/12=1/6$. The threshold differs from 1/2 because the two errors have different consequences. This is a finite preview of expected-cost decisions studied formally in Chapter 19 and Volume IV. In a runtime, switching costs, safety constraints, sequential effects and estimation uncertainty can change the policy. This toy calculation is not an operational deployment recommendation.

---

## 18.7 Independence and dependence

### 18.7.1 Define independence by a factorization

Events $A$ and $B$ are independent when

$$
\boxed{P(A\cap B)=P(A)P(B).}
$$

If $P(B)>0$, this is equivalent to $P(A\mid B)=P(A)$. Observing $B$ leaves the probability of $A$ unchanged. The product definition remains meaningful even when $P(B)=0$.

Mutually exclusive does not mean independent. If disjoint $A,B$ both have positive probabilities, their joint probability is zero but the product is positive. Indeed, learning that $B$ occurred rules out $A$, which is maximal information about that event.

### 18.7.2 Reliability and common causes

Two workers each independently fail with probability 0.02. A system that requires at least one worker to succeed is unavailable only when both fail, with probability $0.02^2=0.0004$.

Now suppose a common power or upstream dependency fails with probability 0.01, taking both workers down. Conditional on the common cause being absent, independent local failures occur with probability 0.02 each.

$$
P(\text{both fail})=0.01+0.99(0.02)^2=0.010396.
$$

Each individual unconditional failure probability is $0.01+0.99(0.02)=0.0298$. The simultaneous failure probability is much larger than $0.0298^2\approx0.000888$. Conditional independence did not imply unconditional independence. Redundancy without identifying shared failure domains may provide far less benefit than an independence calculation suggests.

### 18.7.3 Pairwise versus mutual independence

For $n$ events to be mutually independent, every finite subcollection must satisfy

$$
P\left(\bigcap_{i\in I}A_i\right)=\prod_{i\in I}P(A_i).
$$

Pairwise independence verifies only sets $I$ of size two. It is weaker.

Take two independent fair bits $U,V$, and define $W=U\oplus V$ (exclusive OR). The possible triples $(U,V,W)$ are $(0,0,0),(0,1,1),(1,0,1),(1,1,0)$, each with probability 1/4.

Each pair of bits is independent: all four pairs occur with probability 1/4. But the triple $(0,0,0)$ has probability 1/4 rather than $(1/2)^3=1/8$. Knowing any two determines the third. Pairwise tests alone miss a higher-order dependency.

### 18.7.4 Conditional independence

Given $C$ with $P(C)>0$, events $A,B$ are conditionally independent if

$$
P(A\cap B\mid C)=P(A\mid C)P(B\mid C).
$$

Conditional independence depends on what information is conditioned upon. It can appear after conditioning on a common cause, as in the reliability example. Conditioning can also *create* dependence.

For two independent fair switches $A,B$ interpreted as events that each is on, condition on $C=A\cup B$ (at least one is on). Then $P(A\mid C)=P(B\mid C)=2/3$, whereas $P(A\cap B\mid C)=1/3$, not $4/9$. Once one is known to be off, the other must be on.

This matters in observed data: selecting only requests that missed a deadline can create an association between two otherwise independent contributing factors. Association after selection should not be automatically interpreted as causation.

---
## 18.8 Random variables and induced probability laws

An outcome $\omega$ can contain complicated information. A random variable extracts a numerical characteristic from it.

### 18.8.1 Formal definition

A real-valued random variable is a measurable function

$$
X:\Omega\longrightarrow\mathbb R.
$$

Measurability means that for every Borel set $B\subseteq\mathbb R$, the preimage

$$
X^{-1}(B)=\{\omega:X(\omega)\in B\}
$$

belongs to $\mathcal F$. In particular the threshold event $\{X\le x\}$ is measurable for every real $x$.

A random variable is not itself an outcome, nor is it a number with an unknown but fixed value in all contexts. It is a deterministic function of the random outcome. Its realized value is written $x=X(\omega)$.

For the two-worker sample space, define $X$ as the number of successes:

$$
X(S,S)=2,\quad X(S,F)=X(F,S)=1,\quad X(F,F)=0.
$$

Different elementary outcomes can map to the same numerical value. The probability assigned to that value is the sum of probabilities of its preimage.

### 18.8.2 The law of a random variable

The induced distribution or law of $X$ is

$$
P_X(B)=P(X\in B).
$$

The law is a probability measure on the real line. It retains information about $X$ but need not determine the underlying sample space or other variables defined on it.

Two random variables can have the same law while being very different as functions. If $U$ is uniform on $[0,1]$, then $X=U$ and $Y=1-U$ both have the uniform distribution, yet $Y$ is exactly determined by $X$. Having the same distribution is not the same as being equal almost surely, and neither implies independence.

### 18.8.3 Discrete, absolutely continuous and mixed laws

A discrete random variable takes values in a finite or countably infinite support $S$ with probability one. An absolutely continuous random variable has a density with respect to Lebesgue measure (ordinary length on the real line). Mixed distributions contain both point masses and continuous components.

There also exist singular continuous distributions, such as the Cantor distribution, which have continuous CDFs but no ordinary probability density. We do not develop them further here; their existence prevents us from equating "has no jumps" with "has a density" in all generality.

In engineering practice, mixed models are particularly common. A request's waiting time may be exactly zero if a worker is immediately available, and positive with a density otherwise. Modeling it with only a positive continuous density loses the probability of zero delay.

---

## 18.9 Probability mass functions

For a discrete random variable the probability mass function (PMF) is

$$
p_X(x)=P(X=x).
$$

It is nonnegative, zero outside the support, and

$$
\sum_{x\in S}p_X(x)=1.
$$

Conversely any normalized nonnegative collection of masses over a countable support defines a discrete probability law.

### 18.9.1 A discrete token-length model

Let $X$ be the input token count of a request in a deliberately simplified workload with four possible lengths.

| $x$ (tokens) | $p_X(x)$ |
|---:|---:|
| 128 | 0.35 |
| 512 | 0.40 |
| 1,024 | 0.20 |
| 2,048 | 0.05 |

Then $P(X>512)=0.25$ and $P(128<X\le1024)=0.60$. These are sums of masses for the applicable support points. It is incorrect to interpolate PMF values linearly between lengths: the model assigns zero probability to a length such as 800.

Let $B$ be the memory budget for a single request normalized to token slots. With $B=1024$, feasibility under $X\le B$ has probability 0.95. This is a one-request feasibility calculation; extending to many concurrent requests requires their joint law.

### 18.9.2 Normalizing unnormalized weights

Suppose a discrete distribution is specified by nonnegative weights $w_i$ with $0<Z=\sum_iw_i<\infty$. Define $p_i=w_i/Z$.

For weights $w=(2,3,5)$, $Z=10$ and probabilities are $(0.2,0.3,0.5)$. This is not the same as assuming that the original weights are observed relative frequencies. They may arise from a model.

Many computational models produce log weights $\ell_i$ rather than positive weights directly. Then

$$
p_i=\frac{e^{\ell_i}}{\sum_je^{\ell_j}}
=\frac{e^{\ell_i-m}}{\sum_je^{\ell_j-m}},
\qquad m=\max_j\ell_j.
$$

Subtracting the maximum does not change ratios but avoids evaluating exponentials of large positive inputs. With finite log weights at least one shifted exponential equals one. This is the numerically stable softmax normalization used in many statistical and machine-learning systems. If all weights are zero, or all log weights are negative infinity, there is no probability law to normalize.

---

## 18.10 Probability density functions

An absolutely continuous random variable has a density $f_X$ such that

$$
P(X\in B)=\int_B f_X(x)\,dx
$$

for measurable sets $B$. The density satisfies

$$
f_X(x)\ge0\ \text{almost everywhere},\qquad
\int_{-\infty}^{\infty}f_X(x)\,dx=1.
$$

Changing a density at finitely many or other measure-zero points does not change the distribution. A PDF is not the probability of an exact value: for a continuous law $P(X=x)=0$ at every real $x$.

### 18.10.1 Density has units

If $X$ is measured in seconds, $f_X$ has units inverse seconds, because $f_X(x)\,dx$ must be dimensionless. Density can exceed one. For $X$ uniform on $[0,0.25]$ seconds, the density is 4 per second, and its total integral is $4(0.25)=1$.

A probability density plot represents probability through area, not height alone.

### 18.10.2 Worked example: normalize and integrate

Suppose a dimensionless service-time model has

$$
f(x)=\begin{cases}cx,&0\le x\le2,\\0,&\text{otherwise}.\end{cases}
$$

Normalization requires $\int_0^2cx\,dx=2c=1$, so $c=1/2$.

$$
P(0.5<X\le1.5)
=\int_{0.5}^{1.5}\frac x2\,dx
=\frac{1.5^2-0.5^2}{4}=0.5.
$$

At $x=1.5$, density equals 0.75. That value is not a 75% probability at the point. The model assigns exactly zero probability to any singleton.

### 18.10.3 Discretizing a continuous law

Suppose a continuous latency $T$ is recorded to the nearest millisecond. The observed value $Y$ is a discrete transformation of $T$. For an interior grid point $k$ ms,

$$
P(Y=k)=P(k-0.5\le T<k+0.5),
$$

with endpoint conventions chosen to match the rounding rule and physical support. If the underlying law has a density, boundaries have zero probability; if it has atoms, the rounding rule matters.

Do not fit a continuous density to integer timestamps and then claim observed ties are impossible. The observation mechanism changes the distribution of recorded values.

---

## 18.11 Cumulative distribution functions, survival and quantiles

The cumulative distribution function (CDF) works for every real-valued random variable, whether discrete, continuous, mixed or singular:

$$
\boxed{F_X(x)=P(X\le x).}
$$

### 18.11.1 Fundamental properties

Every CDF is nondecreasing and right-continuous, with

$$
\lim_{x\to-\infty}F_X(x)=0,\qquad
\lim_{x\to\infty}F_X(x)=1.
$$

Monotonicity follows because $\{X\le a\}\subseteq\{X\le b\}$ if $a\le b$. Right-continuity follows from measure continuity: for $x_n\downarrow x$, the events $\{X\le x_n\}$ decrease to $\{X\le x\}$. The endpoint limits follow from increasing and decreasing events tending to $\Omega$ and $\varnothing$, since $X$ is real-valued.

Conversely, every function with these properties is the CDF of some probability law on $\mathbb R$.

The left limit $F_X(x^-)=\lim_{t\uparrow x}F_X(t)$ equals $P(X<x)$. Thus

$$
P(X=x)=F_X(x)-F_X(x^-).
$$

For $a<b$,

$$
P(a<X\le b)=F_X(b)-F_X(a),\qquad
P(a\le X\le b)=F_X(b)-F_X(a^-).
$$

These boundary distinctions matter for discrete and mixed laws.

### 18.11.2 Recovering mass and density

For the token-count PMF in Section 18.9,

$$
F_X(x)=
\begin{cases}
0,&x<128,\\
0.35,&128\le x<512,\\
0.75,&512\le x<1024,\\
0.95,&1024\le x<2048,\\
1,&x\ge2048.
\end{cases}
$$

The CDF is a staircase. Each jump is a PMF mass. For an absolutely continuous law,

$$
F_X(x)=\int_{-\infty}^x f_X(t)\,dt.
$$

Differentiating recovers $f_X(x)=F_X'(x)$ almost everywhere. In the triangular density from Section 18.10, $F(x)=x^2/4$ for $0\le x\le2$, zero below zero and one above two.

### 18.11.3 Survival probability and tail constraints

The survival function is

$$
S_X(x)=P(X>x)=1-F_X(x).
$$

In a latency model, $S_T(d)$ is the chance that the completion time exceeds deadline $d$. Beware that $P(T\ge d)$ differs if there is a positive atom at $d$.

Suppose an SLO permits at most 1% of requests to exceed $d=100$ ms. Under the assumed law the requirement is $S_T(100)\le0.01$, equivalently $F_T(100)\ge0.99$. This is a **chance constraint**. It says something about probabilities under the model, not a deterministic guarantee that all requests will meet the deadline.

### 18.11.4 Quantiles and percentiles

For $0<p<1$, use the generalized inverse

$$
q_p=F_X^{-1}(p)=\inf\{x:F_X(x)\ge p\}.
$$

For strictly increasing continuous CDFs, this reduces to solving $F_X(q_p)=p$. For CDFs with jumps or plateaus, direct equality may have no unique solution, which is why the generalized inverse is needed.

The token-length example gives $q_{0.5}=512$, $q_{0.95}=1024$, and $q_{0.99}=2048$. At the median, the CDF jumps from 0.35 to 0.75; no value has cumulative probability exactly 0.5.

For the triangular density above, $q_p=2\sqrt p$. Thus the median is $\sqrt2\approx1.4142$ and the 95th percentile is approximately 1.9494.

A p99 of 100 ms means that 100 ms is the lower 99% quantile under the specified convention. It does not mean every request takes 100 ms, nor that the worst possible delay is 100 ms. Empirical quantile estimators have different interpolation conventions; define the convention when comparing experiments.

### 18.11.5 Mixed waiting-time example

Suppose a request has zero waiting time with probability $a=0.6$. With probability $0.4$, its waiting time follows an exponential law with rate $\lambda=2$ per second. Then

$$
F_W(w)=
\begin{cases}
0,&w<0,\\
1-0.4e^{-2w},&w\ge0.
\end{cases}
$$

The jump at zero is 0.6. The positive continuous part has density $0.8e^{-2w}$ for $w>0$, integrating to 0.4, not one. Adding the point mass produces total probability one.

The median is zero. The p95 is the positive solution to $0.4e^{-2w}=0.05$, namely $w=(\log8)/2\approx1.0397$ seconds. The two-part law distinguishes immediately served requests from those that wait; a purely continuous fit may hide this important structural feature.

---

## 18.12 Common discrete distributions

A distribution family is a collection of probability laws indexed by parameters. Choosing a family is a modelling decision, not a purely algebraic step.

### 18.12.1 Bernoulli

A Bernoulli random variable represents one binary outcome:

$$
X\sim\operatorname{Bernoulli}(p),\quad
P(X=1)=p,\quad P(X=0)=1-p,\quad0\le p\le1.
$$

Example: $X=1$ if a request misses its SLO, else zero. One Bernoulli model describes the marginal probability of a miss. It does not by itself describe correlations across consecutive requests.

### 18.12.2 Binomial

Let $X_1,\ldots,X_n$ be mutually independent Bernoulli variables with common success probability $p$. Define $K=\sum_iX_i$. To have exactly $k$ successes, each specified pattern has probability $p^k(1-p)^{n-k}$, and there are $\binom nk$ such patterns. Hence

$$
\boxed{P(K=k)=\binom nkp^k(1-p)^{n-k}},
\qquad K\sim\operatorname{Binomial}(n,p).
$$

The masses sum to $(p+1-p)^n=1$ by the binomial theorem. For $p=0$ or $p=1$, the distribution is degenerate at zero or $n$ respectively; software should handle these endpoints explicitly.

Suppose ten independent requests each have a 0.1 miss probability. The chance of two misses is $\binom{10}{2}(0.1)^2(0.9)^8\approx0.19371$. The chance of at least one miss is $1-0.9^{10}\approx0.65132$.

If a system experiences a shared overload regime, the miss probabilities may vary together. A binomial law with an average miss rate may badly misrepresent the tail of simultaneous misses.

### 18.12.3 Geometric

Let $T$ be the number of independent Bernoulli trials up to and including the first success, with $0<p\le1$. The first $k-1$ trials must fail and trial $k$ must succeed:

$$
P(T=k)=(1-p)^{k-1}p,\quad k=1,2,\ldots.
$$

The support convention matters. Some books and libraries instead define the geometric variable as the number of failures **before** the first success, taking values $0,1,\ldots$. This is $T-1$.

For $0<p<1$, the survival probability is $P(T>k)=(1-p)^k$ for integer $k\ge0$. Thus for nonnegative integers $m,n$,

$$
P(T>m+n\mid T>m)=\frac{(1-p)^{m+n}}{(1-p)^m}=(1-p)^n.
$$

The geometric waiting time is memoryless under independent identical trials.

If each independently retried allocation succeeds with probability 0.4, the chance that more than three attempts are needed is $0.6^3=0.216$. The chance of success within three attempts is 0.784. Correlated failures, cooldowns and resource depletion may invalidate the constant-independent-trial model.

### 18.12.4 Negative binomial

Let $T_r$ count trials until the $r$-th success, $r\ge1$ an integer. If the $r$-th success occurs at trial $k$, the preceding $k-1$ trials must have $r-1$ successes and the final trial must succeed:

$$
P(T_r=k)=\binom{k-1}{r-1}p^r(1-p)^{k-r},\quad k=r,r+1,\ldots.
$$

Another common convention counts failures before the $r$-th success, $T_r-r$. Specify which is used. For $p=0.5$, probability of the third success on the fifth trial is $\binom42(0.5)^5=6/32=0.1875$.

### 18.12.5 Poisson

The Poisson distribution models nonnegative counts using parameter $\lambda\ge0$:

$$
P(N=k)=e^{-\lambda}\frac{\lambda^k}{k!},\quad k\in\{0,1,\ldots\}.
$$

At $\lambda=0$ all mass is at zero. Otherwise normalization follows from the exponential series:

$$
e^{-\lambda}\sum_{k=0}^\infty\frac{\lambda^k}{k!}
=e^{-\lambda}e^\lambda=1.
$$

A motivating derivation is the rare-event limit of the binomial. For $n$ trials with probability $\lambda/n$ and fixed nonnegative integer $k$,

$$
\begin{aligned}
P(K_n=k)&=\frac{n(n-1)\cdots(n-k+1)}{k!}
\left(\frac{\lambda}{n}\right)^k
\left(1-\frac{\lambda}{n}\right)^{n-k}\\
&\longrightarrow e^{-\lambda}\frac{\lambda^k}{k!}.
\end{aligned}
$$

The product of $k$ factors $(n-j)/n$ tends to one. The remaining power tends to $e^{-\lambda}$. This is a pointwise PMF limit; Chapter 19 formalizes convergence of probability laws.

If a homogeneous Poisson process has rate $4$ arrivals per second, its one-second count has parameter 4. Under that assumption,

$$
P(N=0)=e^{-4}\approx0.01832,\quad
P(N=3)=e^{-4}\frac{4^3}{6}\approx0.19537.
$$

The parameter of the count distribution is dimensionless; a process intensity has units inverse time, and a count interval of duration $t$ has parameter $\lambda t$ when $\lambda$ denotes rate.

A Poisson count distribution for one interval alone does not establish independent increments or a Poisson process. Arrival dependence, burstiness and regime changes require additional modelling.

### 18.12.6 Hypergeometric

A sample of $n$ distinct items from $N$ items with $K$ marked successes yields a success count $X$:

$$
P(X=k)=\frac{\binom Kk\binom{N-K}{n-k}}{\binom Nn},
$$

where $\max(0,n-(N-K))\le k\le\min(n,K)$. This is the sampling-without-replacement model used in Section 18.4. For small sample fractions, a binomial approximation may be reasonable but is not exact.

### 18.12.7 Discrete uniform and categorical

A discrete uniform random variable chooses among $m$ distinct values with mass $1/m$ each. A categorical random variable chooses among $m$ labels with probabilities $p_1,\ldots,p_m$ summing to one. A label can be encoded as an integer but need not represent a numerical ordering.

For $n$ independent categorical trials, the vector of counts $(K_1,\ldots,K_m)$ has the multinomial distribution

$$
P(K_1=k_1,\ldots,K_m=k_m)
=\frac{n!}{k_1!\cdots k_m!}\prod_{j=1}^mp_j^{k_j},
$$

for nonnegative integer counts summing to $n$. The multinomial coefficient counts the arrangements of labels with those counts.

For five independent workloads routed with probabilities $(0.5,0.3,0.2)$, the probability that two go to worker A, two to B and one to C is $30(0.5)^2(0.3)^2(0.2)=0.135$.

### 18.12.8 Choosing the discrete model

| Mechanism | Candidate family | Key assumption |
|---|---|---|
| One binary outcome | Bernoulli | Binary encoding |
| Number of successes in $n$ trials | Binomial | Identical independent trials |
| Attempts to first success | Geometric | Constant independent success probability |
| Attempts to a specified success count | Negative binomial | Independent trials |
| Count of rare arrivals | Poisson | Suitable count mechanism |
| Sampling from finite inventory | Hypergeometric | Uniform sampling without replacement |
| Counts across route categories | Multinomial | Independent categorical trials |

A distribution summary describes a law, not necessarily the mechanism that generated the data. The mechanism determines whether an assumption remains valid after conditions change.

---

## 18.13 Common continuous distributions

### 18.13.1 Uniform

For $a<b$, the continuous uniform law has density

$$
f(x)=\frac1{b-a}\mathbf1_{[a,b]}(x),
$$

CDF $F(x)=(x-a)/(b-a)$ for $a\le x\le b$, zero below $a$ and one above $b$. Its quantile is $a+p(b-a)$.

A random phase relative to a periodic polling interval may be approximated by a uniform waiting time if the arrival phase is genuinely uniform. For a 10 ms interval, $P(U>7)=0.3$ and $q_{0.95}=9.5$ ms. Periodically synchronized arrivals could make the assumption false.

### 18.13.2 Exponential

For $\lambda>0$,

$$
f_T(t)=\lambda e^{-\lambda t}\mathbf1_{[0,\infty)}(t),\quad
F_T(t)=1-e^{-\lambda t}\quad(t\ge0).
$$

The parameter is a **rate**, with units inverse time. The survival probability is $P(T>t)=e^{-\lambda t}$. If $\lambda=0.1$ per millisecond, the chance of more than 20 ms is $e^{-2}\approx0.13534$. The p95 is $-\log(0.05)/0.1\approx29.9573$ ms.

Derive memorylessness: for nonnegative $s,t$,

$$
P(T>s+t\mid T>s)=\frac{e^{-\lambda(s+t)}}{e^{-\lambda s}}
=e^{-\lambda t}.
$$

The elapsed time does not alter the law of remaining time. This is a strong assumption about constant conditional failure or completion intensity. It may be unsuitable for multi-stage work, fatigue, wear-out or known request progress.

If a homogeneous Poisson process has rate $\lambda$, the time $T$ until the first arrival satisfies $P(T>t)=P(N(t)=0)=e^{-\lambda t}$, so it has the exponential law. The relationship requires the process assumptions, not merely matching two unrelated distribution parameters.

### 18.13.3 Normal (Gaussian)

For $\mu\in\mathbb R$ and $\sigma>0$,

$$
f_X(x)=\frac{1}{\sigma\sqrt{2\pi}}
\exp\left[-\frac{(x-\mu)^2}{2\sigma^2}\right],
\qquad X\sim\mathcal N(\mu,\sigma^2).
$$

The notation uses the squared scale $\sigma^2$ as the second parameter. Some software accepts scale $\sigma$ rather than variance; check its interface. The location $\mu$ centers the distribution. Chapter 19 establishes the mean and variance interpretations.

The normalization constant follows from the Gaussian integral. Let $I=\int_{\mathbb R}e^{-x^2/2}\,dx$. Then by nonnegativity and polar coordinates,

$$
I^2=\int_{\mathbb R^2}e^{-(x^2+y^2)/2}\,dx\,dy
=2\pi\int_0^\infty re^{-r^2/2}\,dr=2\pi.
$$

Thus $I=\sqrt{2\pi}$.

Standardize $Z=(X-\mu)/\sigma$. Then $Z\sim\mathcal N(0,1)$, and with standard CDF $\Phi$,

$$
P(a<X\le b)=\Phi((b-\mu)/\sigma)-\Phi((a-\mu)/\sigma).
$$

There is no elementary formula for $\Phi$; use a tested special-function implementation, table or library. It can be expressed using the error function:
$\Phi(z)=\tfrac12[1+\operatorname{erf}(z/\sqrt2)]$.

Example: a signed sensor measurement error $X\sim\mathcal N(0,2^2)$ in kelvins gives $P(|X|\le4)=\Phi(2)-\Phi(-2)\approx0.95450$. The Gaussian is appropriate for signed quantities in many models; naively fitting it to strictly positive latency can assign mass to impossible negative outcomes.

### 18.13.4 Gamma and Erlang

The gamma distribution with shape $\alpha>0$ and rate $\lambda>0$ has density

$$
f(t)=\frac{\lambda^\alpha}{\Gamma(\alpha)}
t^{\alpha-1}e^{-\lambda t},\quad t>0,
$$

where $\Gamma(\alpha)=\int_0^\infty y^{\alpha-1}e^{-y}\,dy$. Substitution $y=\lambda t$ verifies normalization. For integer $\alpha=n$, $\Gamma(n)=(n-1)!$ by integration by parts.

Some software uses scale $\theta=1/\lambda$ instead of rate. For integer shape $n$, the gamma law (Erlang) is the distribution of the sum of $n$ independent exponential variables with rate $\lambda$. We derive the two-stage case using convolution later.

For two independent stages of rate $\lambda$, survival is $e^{-\lambda t}(1+\lambda t)$. At $\lambda=2$ per second and $t=1.5$, the chance of exceeding the deadline is $4e^{-3}\approx0.19915$. The total duration is not exponential and is generally not memoryless.

### 18.13.5 Lognormal

If $Y\sim\mathcal N(\mu,\sigma^2)$ and $X=e^Y$, then $X>0$ has a lognormal law with density

$$
f_X(x)=\frac{1}{x\sigma\sqrt{2\pi}}
\exp\left[-\frac{(\log x-\mu)^2}{2\sigma^2}\right],\quad x>0.
$$

The quantile is $q_p=e^{\mu+\sigma\Phi^{-1}(p)}$. For a dimensioned quantity one should take the logarithm of a dimensionless ratio, e.g. $X/t_{\rm ref}$; the scale reference then multiplies the quantile.

Positive, right-skewed quantities influenced by multiplicative factors may be modeled with a lognormal law. If $\log(T/1\text{ ms})\sim\mathcal N(\log20,0.5^2)$, the median is 20 ms and p95 is approximately $20e^{0.5(1.64485)}=45.52$ ms. Do not interpret $\mu$ as the mean of $T$.

### 18.13.6 Beta

For $\alpha,\beta>0$,

$$
f(p)=\frac{p^{\alpha-1}(1-p)^{\beta-1}}{B(\alpha,\beta)},
\qquad0<p<1,
$$

where $B(\alpha,\beta)=\int_0^1p^{\alpha-1}(1-p)^{\beta-1}\,dp$. The support makes it useful for uncertain proportions and success probabilities. The uniform law is the special case $\alpha=\beta=1$.

As a Bayesian preview, suppose an unknown success probability $p$ has a Beta$(2,2)$ prior density, and we observe seven successes in ten independent Bernoulli trials conditional on $p$. The likelihood is proportional to $p^7(1-p)^3$. Multiplication by the prior $p^{2-1}(1-p)^{2-1}$ yields a posterior proportional to $p^{9-1}(1-p)^{5-1}$, hence Beta$(9,5)$ after normalization. This is a distribution of uncertainty about a parameter, not a frequency of possible outcomes of one Bernoulli trial. Statistical inference and learning are later topics.

### 18.13.7 Weibull and Pareto

A Weibull law with shape $k>0$ and scale $b>0$ has

$$
F(t)=1-\exp[-(t/b)^k],\qquad t\ge0.
$$

Its density is obtained by differentiation and its hazard (instantaneous failure intensity given survival) is $h(t)=f(t)/S(t)=(k/b)(t/b)^{k-1}$ for positive $t$. A shape above one gives increasing hazard, shape below one gives decreasing hazard, and $k=1$ gives the exponential law.

A Pareto type I law with scale $x_m>0$ and tail parameter $\alpha>0$ has

$$
P(X>x)=(x_m/x)^\alpha,\quad x\ge x_m,
$$

and $f(x)=\alpha x_m^\alpha/x^{\alpha+1}$ for $x\ge x_m$. Its tail falls as a power rather than exponentially. If $x_m=10$ ms and $\alpha=2$, the probability of more than 100 ms is 0.01 and its p99 is 100 ms.

A heavy-tail model is not justified merely because a histogram looks skewed. Compare observed tail probabilities and fit assumptions, distinguish finite workload truncation, and avoid extrapolating far beyond measured ranges without uncertainty analysis.

### 18.13.8 Which continuous family should you choose?

| Distribution | Support | Modelling intuition |
|---|---|---|
| Uniform | Bounded interval | No preferred position within an interval |
| Exponential | Nonnegative | Memoryless waiting |
| Normal | Real line | Symmetric variability |
| Gamma | Positive | Multi-stage waiting or positive skew |
| Lognormal | Positive | Multiplicative variability |
| Beta | Unit interval | Uncertain fractions/probabilities |
| Weibull | Nonnegative | Variable hazard |
| Pareto | Lower-bounded positive | Power-law tail |

Support is the first check. Shape and mechanism come next. The same observed median can hide very different tail probabilities, which is decisive for SLOs and capacity planning.

---
## 18.14 Joint and marginal distributions

Systems usually have many uncertain quantities, not just one. Prompt length, output length, service time, queue pressure and resource demand may be related. Separate one-dimensional laws do not describe how those quantities occur together.

### 18.14.1 Joint distribution of discrete variables

For discrete $X,Y$, define

$$
p_{X,Y}(x,y)=P(X=x,Y=y).
$$

The probabilities are nonnegative and sum to one over the joint support. To obtain the marginal law of $X$, sum over every possible value of $Y$:

$$
p_X(x)=\sum_y p_{X,Y}(x,y).
$$

Similarly $p_Y(y)=\sum_xp_{X,Y}(x,y)$. The word marginal comes from the row and column totals of a probability table.

Consider a synthetic joint model of prompt-length class $X$ and output-length class $Y$, both encoded as S (short) or L (long).

| | Output S | Output L | Marginal of prompt |
|---|---:|---:|---:|
| Prompt S | 0.60 | 0.15 | 0.75 |
| Prompt L | 0.10 | 0.15 | 0.25 |
| Marginal of output | 0.70 | 0.30 | 1.00 |

The probability of both long is 0.15. Given the prompt is long, the output is long with probability $0.15/0.25=0.6$. Given the prompt is short, the same probability is $0.15/0.75=0.2$. The marginal output-long probability is 0.30, but knowing prompt length changes it.

A scheduler that observes the prompt and uses the marginal output-length distribution may ignore useful predictive information. The joint law captures the dependency required to update predictions.

### 18.14.2 Joint CDFs

For any real-valued pair $(X,Y)$, the joint CDF is

$$
F_{X,Y}(x,y)=P(X\le x,Y\le y).
$$

Marginal CDFs are limits of the joint function:

$$
F_X(x)=\lim_{y\to\infty}F_{X,Y}(x,y),\qquad
F_Y(y)=\lim_{x\to\infty}F_{X,Y}(x,y).
$$

The probability of a rectangular region $(a,b]\times(c,d]$ is obtained by inclusion–exclusion:

$$
F(b,d)-F(a,d)-F(b,c)+F(a,c).
$$

This is the two-dimensional analogue of subtracting one-dimensional CDF values. Half-open boundaries keep atoms unambiguous.

### 18.14.3 Joint density and geometric support

If $(X,Y)$ is jointly absolutely continuous, a nonnegative joint density $f_{X,Y}$ satisfies

$$
\iint_{\mathbb R^2} f_{X,Y}(x,y)\,dx\,dy=1.
$$

For a region $R$, its probability is the integral of the density over $R$:

$$
P((X,Y)\in R)=\iint_R f_{X,Y}(x,y)\,dx\,dy.
$$

Example: suppose two nonnegative normalized resource demands share a unit-capacity budget. The joint density is constant on the triangle $\{(x,y):x\ge0,y\ge0,x+y\le1\}$ and zero elsewhere. Its area is 1/2, so the density must be 2.

The marginal for $X$ is

$$
f_X(x)=\int_0^{1-x}2\,dy=2(1-x),\qquad0\le x\le1.
$$

By symmetry $f_Y(y)=2(1-y)$ on the same interval. The marginals are not uniform, even though the joint density is uniform on its triangular support.

Find $P(X\le0.25,Y\le0.25)$. The square lies entirely inside the triangle, so the probability is $2(0.25)^2=0.125$. Find $P(X+Y\le0.5)$: the corresponding smaller triangle has area $0.5^2/2$, so probability is 0.25.

Always sketch or describe the support before setting up an integral. Integrating over $[0,1]^2$ rather than the allowed triangle would produce total mass 2, a direct normalization failure.

### 18.14.4 Marginalization does not imply independence

Two variables are independent if for all Borel sets $A,B$,

$$
P(X\in A,Y\in B)=P(X\in A)P(Y\in B).
$$

For discrete variables this is equivalent to $p_{X,Y}(x,y)=p_X(x)p_Y(y)$ at every pair of support values. For jointly absolutely continuous variables it is equivalent to density factorization almost everywhere. The joint CDF factorizes for independent variables.

In the token-count table, independence would imply $P(X=L,Y=L)=0.25(0.30)=0.075$, but the actual value is 0.15. In the triangular continuous model, there is zero probability that both demands exceed 0.75, even though each separately has positive probability of exceeding 0.75: they are dependent.

Two continuous marginals do not even guarantee a two-dimensional joint density. If $X$ is uniform on $[0,1]$ and $Y=X$, the joint law is supported on the diagonal, which has area zero. Probability is one on that line, so no ordinary planar density can represent this law.

### 18.14.5 Random vectors

A random vector $\mathbf X=(X_1,\ldots,X_d)$ assigns a point of $\mathbb R^d$ to each outcome. Marginalizing a subset of components leaves the law of those retained components. In a finite discrete model sum across omitted indices; with a joint density integrate across omitted coordinates.

Independence of components permits the joint law to be expressed as a product of one-dimensional laws. This reduces model complexity dramatically: $d$ binary variables need $2^d-1$ free parameters for an arbitrary joint table but only $d$ Bernoulli parameters if mutually independent.

This efficiency is not free. Imposing an incorrect independence structure can sacrifice the very features relevant to a decision, such as simultaneous resource spikes.

---

## 18.15 Conditional distributions

### 18.15.1 Discrete conditional laws

For $p_X(x)>0$, the conditional mass function of $Y$ given $X=x$ is

$$
p_{Y\mid X}(y\mid x)=\frac{p_{X,Y}(x,y)}{p_X(x)}.
$$

Normalizing a row of a joint probability table yields the conditional distribution. In the example, the conditional output class distribution when prompt is long is $(0.4,0.6)$.

Multiplying the marginal and conditional laws reconstructs the joint:

$$
p_{X,Y}(x,y)=p_X(x)p_{Y\mid X}(y\mid x).
$$

For several variables the chain factorization is similarly

$$
p(x_1,\ldots,x_d)=p(x_1)p(x_2\mid x_1)\cdots p(x_d\mid x_1,\ldots,x_{d-1}).
$$

This identity underlies autoregressive sequence models. It does not imply each term depends only on the most recent observation; limiting the history is an additional assumption.

### 18.15.2 Conditional density for continuous variables

For a jointly continuous pair, $P(X=x)=0$ at every real $x$. The elementary conditional probability formula with the event $\{X=x\}$ has denominator zero, so we cannot apply it directly.

Under usual density assumptions, for $x$ where $f_X(x)>0$ define a version of the conditional density by

$$
\boxed{f_{Y\mid X}(y\mid x)=\frac{f_{X,Y}(x,y)}{f_X(x)}.}
$$

This is normalized over $y$. Intuitively it is obtained by conditioning on a narrow interval near $x$ and taking a limit when the relevant functions are continuous. Formally conditional laws are defined up to $P_X$-null sets, and the formula is valid for almost every relevant $x$. Values at zero-density conditioning points are not determined by the ratio.

For the triangular demand model,

$$
f_{Y\mid X}(y\mid x)=\frac{1}{1-x},\qquad0\le y\le1-x,\quad0\le x<1.
$$

Given $X=0.7$ in this version, $Y$ is uniform on $[0,0.3]$. Therefore $P(Y>0.1\mid X=0.7)=(0.3-0.1)/0.3=2/3$. The conditional support shrinks with increasing demand from $X$.

### 18.15.3 Mixtures: integrating out a hidden variable

If a discrete regime $R$ takes values $r_i$ with weights $w_i$, and conditional on regime $r_i$ latency $T$ has density $f_i(t)$, then the marginal density is

$$
f_T(t)=\sum_iw_i f_i(t),\qquad
F_T(t)=\sum_iw_i F_i(t).
$$

Quantiles are generally **not** weighted averages of component quantiles. First form the mixture CDF, then invert it.

Example: normal operation (probability 0.9) produces exponential completion time with rate 0.1 per millisecond; overloaded operation (probability 0.1) produces exponential completion with rate 0.02 per millisecond. Then

$$
P(T>50)=0.9e^{-5}+0.1e^{-1}\approx0.04285.
$$

The rare overloaded regime contributes around 86% of this tail probability. It is the component whose survival falls more slowly. Estimating a single "typical" completion-time distribution from the fast regime alone would miss it.

Given a continuous observation $t$, the posterior weight of a regime can be computed using the component density:

$$
P(R=r_i\mid T=t)=\frac{w_if_i(t)}{\sum_jw_j f_j(t)}
$$

where the total density is positive, interpreted as a version of the conditional probability. The likelihood in this formula is a density at an observed value, rather than a nonzero point probability. All terms share the same measurement units, so the units cancel.

### 18.15.4 Dependence and information across time

For random variables $X_1,\ldots,X_n$, the notation i.i.d. means **independent and identically distributed**. Identically distributed variables alone may be dependent. Independent variables alone need not share a law.

In a slowly changing workload, adjacent measurements may be dependent even if their aggregate histogram is approximately stationary. If $R$ remains fixed for a long period, requests can be independent conditional on $R$ but dependent marginally. A simulation that samples a new independent regime for every request captures a different joint process from one that draws the regime once per interval.

The order, duration and dependence structure are essential. Chapter 19 examines convergence under stated sampling assumptions, and Volume III describes stochastic processes in which history and conditional transitions are central.

---

## 18.16 Transformations and elementary convolution

When a random input goes through a deterministic computation, the output has an induced distribution. This connects uncertainty to mathematical models from the earlier chapters.

### 18.16.1 Discrete transformation

If $Y=g(X)$ for a discrete variable, then

$$
p_Y(y)=\sum_{x:g(x)=y}p_X(x).
$$

Suppose the token-length distribution from Section 18.9 is assigned to a short batch bucket for $X\le512$ and to a long bucket otherwise. Encode the long bucket by $Y=1$. Then $P(Y=1)=0.25$ and $P(Y=0)=0.75$. The many-to-one mapping combines masses.

### 18.16.2 CDF method

For a continuous or discrete variable, use

$$
F_Y(y)=P(g(X)\le y)
$$

and express the event in terms of $X$. This works even for nonmonotonic transformations.

Example: let $X$ be uniform on $[-1,1]$ and $Y=X^2$. For $0\le y\le1$,

$$
F_Y(y)=P(-\sqrt y\le X\le\sqrt y)=\sqrt y.
$$

Differentiation gives $f_Y(y)=1/(2\sqrt y)$ for $0<y<1$. The density has an integrable singularity near zero because the square transformation compresses values near zero. There is no atom at zero.

### 18.16.3 Change of variables

If $g$ is continuously differentiable and strictly monotone on the relevant support with differentiable inverse away from exceptional points, the density of $Y=g(X)$ is

$$
f_Y(y)= f_X(g^{-1}(y))\left|\frac{d}{dy}g^{-1}(y)\right|.
$$

The absolute derivative accounts for the stretching or compression of intervals. Without it the transformed density usually fails to normalize.

For $Y=aX+b$, $a\ne0$,

$$
f_Y(y)=\frac1{|a|} f_X((y-b)/a).
$$

If a latency in seconds is multiplied by 1000 to express milliseconds, the density scales by $1/1000$, preserving all event probabilities. For a smooth one-to-one multidimensional change of coordinates, the equivalent density factor is the absolute determinant of the inverse Jacobian.

A nonmonotonic transformation may have multiple inverse branches. For $X^2$, both $x=\sqrt y$ and $x=-\sqrt y$ contribute to the density; using only the positive branch loses half the mass.

### 18.16.4 Sums of discrete variables

Let independent $X,Y$ be integer-valued and $Z=X+Y$. The events $\{X=k,Y=z-k\}$ are disjoint over $k$, so

$$
\boxed{p_Z(z)=\sum_{k\in\mathbb Z}p_X(k)p_Y(z-k).}
$$

This operation is the discrete convolution. With dependence, replace the product by the joint PMF at $(k,z-k)$.

Two independent token-cost variables each take values 1,2 with probabilities 0.6,0.4. Then the sum has masses

$$
P(Z=2)=0.36,\quad P(Z=3)=0.48,\quad P(Z=4)=0.16.
$$

The middle value has two distinct paths to it. If capacity is three units, the probability of exceeding capacity is 0.16 under independence. For perfectly correlated variables with the same one-dimensional laws, the overload probability is 0.4.

### 18.16.5 Continuous convolution

For independent absolutely continuous $X,Y$,

$$
f_Z(z)=\int_{-\infty}^\infty f_X(x)f_Y(z-x)\,dx,\quad Z=X+Y.
$$

Derive by transforming $(X,Y)$ to $(X,Z)=(X,X+Y)$. The inverse is $(x,z-x)$ with absolute Jacobian determinant one. Integrating the joint density over $x$ produces the formula.

For independent exponential durations with common rate $\lambda$, the summands are nonnegative. For $z\ge0$,

$$
f_Z(z)=\int_0^z\lambda e^{-\lambda x}\lambda e^{-\lambda(z-x)}\,dx
=\lambda^2ze^{-\lambda z}.
$$

This is Gamma$(2,\lambda)$ in rate convention. The CDF is $1-e^{-\lambda z}(1+\lambda z)$ for $z\ge0$, obtained by integration by parts.

Convolution also connects to computation: polynomial multiplication, signal processing and fast transforms can calculate distributions of sums on large discrete grids. A naive direct convolution of two arrays of length $n$ costs $O(n^2)$ operations. FFT-based convolution can accelerate long arrays, with appropriate padding and handling of numerical error. Volume VI develops computational considerations more deeply.

### 18.16.6 Extreme values and simultaneous events

For independent $X_1,\ldots,X_n$ with CDFs $F_i$, the maximum $M$ satisfies

$$
P(M\le x)=P(X_1\le x,\ldots,X_n\le x)=\prod_i F_i(x).
$$

For the minimum $L$, $P(L>x)=\prod_i (1-F_i(x))$. If the variables are i.i.d. with CDF $F$, these become $F(x)^n$ and $(1-F(x))^n$.

Suppose a request's completion requires every one of ten parallel tasks to complete, independently with probability 0.99 of finishing by a deadline. Then overall deadline success is $0.99^{10}\approx0.90438$, not 0.99.

This explains why system-level deadlines can be more demanding than component-level deadlines. Common causes and dependence can alter these results; the product formula must not be applied mechanically.

---

## 18.17 Simulation and numerical probability calculations

### 18.17.1 Inverse transform sampling

Let $U$ have a uniform law on $(0,1)$ and let $F^{-1}$ be a generalized inverse of a CDF. Then

$$
X=F^{-1}(U)
$$

has CDF $F$. The reason is that $F^{-1}(U)\le x$ exactly when $U\le F(x)$ for $U\in(0,1)$, using the right-continuity of $F$. Therefore $P(X\le x)=P(U\le F(x))=F(x)$.

For the exponential density, set $u=1-e^{-\lambda x}$ and solve:

$$
x=-\frac{\log(1-u)}{\lambda}.
$$

In code use -log1p(-u)/rate for accuracy when $u$ is small. For a discrete distribution, construct cumulative masses, generate a uniform sample and find the first cumulative value strictly greater than it when the generator returns values in $[0,1)$. In the exact continuous uniform model, endpoint and tie choices have probability zero, but floating-point implementations must choose conventions carefully so zero-mass categories remain unsampled.

### 18.17.2 Empirical CDF

For observations $x_1,\ldots,x_n$, define

$$
\widehat F_n(x)=\frac1n\sum_{i=1}^n\mathbf1\{x_i\le x\}.
$$

It is a valid CDF assigning mass $1/n$ to each observation (aggregating ties). It approximates the generating CDF under appropriate assumptions. The empirical $p$-quantile is the observation at rank $\lceil np\rceil$ if using the generalized inverse and one-based ordering.

Do not demand exactly $np$ observations to fall below a quantile from finite samples. Do not confuse empirical agreement with proof of a model. Chapter 19 develops the law of large numbers and sampling error.

### 18.17.3 Finite precision

Probability calculations regularly involve extreme magnitudes and differences between nearly equal numbers.

- Computing $1-(1-p)^n$ is vulnerable to cancellation when $np$ is tiny. Prefer -expm1(n*log1p(-p)) with endpoint checks.
- The Poisson PMF can be evaluated in log space using $\log p_k=-\lambda+k\log\lambda-\log\Gamma(k+1)$ for $\lambda>0$.
- Multiplying many small probabilities may underflow. Sum log probabilities where appropriate.
- Normalizing log weights requires subtracting the maximum before exponentiation.
- For Gaussian right tails, use $S(x)=\tfrac12\operatorname{erfc}(x/\sqrt2)$ in the standard-normal case rather than subtracting a near-one CDF from one.
- Probability zero from floating-point underflow is not necessarily mathematical zero.
- Negative values from cancellation or out-of-range results should be investigated, not indiscriminately clipped.

A generator initialized with a seed is reproducible within the specified implementation and version. A pseudorandom generator is deterministic and need not be appropriate for security-critical randomness. Record the generator, seed, sample count and parameters alongside experimental outputs.

---

## 18.18 Applied project: probabilistic capacity planning for an inference worker

A workload model can turn informal resource concerns into explicit mathematical constraints. The following project is deliberately synthetic: it demonstrates the method without claiming to measure any specific inference engine.

### 18.18.1 Define the model

At a snapshot, two requests are candidates for concurrent execution. Each has prompt class $X$ and output class $Y$ from Section 18.14.

Use input costs of 1 unit for short and 3 units for long prompts, and output costs of 1 unit for short and 4 units for long outputs. Define total predicted resource demand $D=c_{\rm in}(X)+c_{\rm out}(Y)$.

| Prompt | Output | Demand | Probability |
|---|---|---:|---:|
| S | S | 2 | 0.60 |
| S | L | 5 | 0.15 |
| L | S | 4 | 0.10 |
| L | L | 7 | 0.15 |

These demand units stand in for a fixed resource approximation. Actual KV-cache occupancy evolves over time with generated tokens, allocation granularity, evictions, model configuration and scheduling choices. A snapshot law ignores these mechanisms intentionally.

If the requests are independent under a fixed workload model, obtain the distribution of total demand $Z=D_1+D_2$ by convolution. At capacity 10 units the overload cases are $5+7$, $7+5$, $4+7$, $7+4$ and $7+7$.

$$
\begin{aligned}
P(Z>10)&=2(0.15)(0.15)+2(0.10)(0.15)+(0.15)^2\\
&=0.0975.
\end{aligned}
$$

With capacity 12, only $7+7$ exceeds it and overload probability is 0.0225. At capacity 14 there is no overload under the bounded model. A target overload probability of at most 5% is met by capacity 12 but not capacity 10. Capacity 11 can be checked by evaluating the exact CDF; $5+7$ still exceeds 11.

### 18.18.2 Condition on observed prompt classes

Suppose both admitted requests have long prompts. Given a long prompt the output is long with probability 0.60. For each, demand is 4 with probability 0.4 and 7 with probability 0.6. Assuming conditional independence between requests, total demand takes values 8,11,14 with probabilities 0.16,0.48,0.36.

At capacity 12, overload probability is now 0.36 rather than 0.0225. The unconditional risk budget can conceal high-risk conditional states. Different admission decisions may be appropriate based on known prompt sizes, but the appropriate policy requires costs and constraints beyond this example.

### 18.18.3 Shared regime model

Suppose two requests also share a latent regime $R$. Rather than assume the above demands are independent unconditionally, write

$$
P(Z>C)=\sum_rP(R=r)P(D_1+D_2>C\mid R=r).
$$

If requests are independent conditional on $R=r$, compute each inner tail through convolution of its conditional PMFs. But the convolution of the marginal mixture PMF with itself corresponds to independent regime draws for the two requests, not a shared regime. It may give a different probability.

Use explicit state variables and conditional laws to avoid this modelling error. In an adaptive runtime, the regime might be partially observed rather than known, and the posterior law can be updated after arrivals and measurements.

### 18.18.4 Validation plan

1. Define the exact snapshot and resource metric; specify units and capacity.
2. Collect joint prompt, generated-token, and occupation observations in each workload class.
3. Estimate conditional distributions and check held-out calibration, including tails.
4. Preserve temporal grouping when stress-testing correlated requests; do not shuffle data indiscriminately.
5. Compare predicted violation rates against actual rates and report uncertainty.
6. Evaluate admission policies on identical traces and check performance, resource constraints and missed deadlines.
7. State what events fall outside the model's support. Never treat zero model probability as proof that a previously unseen resource failure cannot occur.

This is how probability becomes part of a sequential decision model. The chance constraint at a single snapshot is only the beginning; future workload, ongoing resource release and actions change the state.

---
## 18.19 Computational laboratory

The five experiments below use Python's standard library. Run each block separately. All probabilities and workload distributions are synthetic. The tests compare exact identities, analytical formulas and finite simulations; successful simulation checks alone do not prove theorems.

### Lab 1 — Finite event algebra and sampling without replacement

Implement a probability measure over a finite space and test the axioms and derived identities. Then enumerate equally likely samples to verify the hypergeometric result.

~~~python
from fractions import Fraction
from itertools import combinations

space = {
    ("S","S"): Fraction(65,100),
    ("S","F"): Fraction(15,100),
    ("F","S"): Fraction(10,100),
    ("F","F"): Fraction(10,100),
}
omega = set(space)
assert sum(space.values()) == 1
assert all(p >= 0 for p in space.values())

def probability(event):
    if not event <= omega:
        raise ValueError("event outside sample space")
    return sum((space[w] for w in event), Fraction(0))

def conditional(a,b):
    den=probability(b)
    if den == 0:
        raise ValueError("zero-probability conditioning event")
    return probability(a&b)/den

outcomes=list(omega)
events=[set(c) for k in range(len(omega)+1)
        for c in combinations(outcomes,k)]
for a in events:
    assert probability(a)+probability(omega-a)==1
    for b in events:
        assert probability(a|b)==(
            probability(a)+probability(b)-probability(a&b))
        if a<=b:
            assert probability(a)<=probability(b)
        if probability(b)>0:
            assert conditional(a,b)*probability(b)==probability(a&b)

a={w for w in omega if w[0]=="S"}
b={w for w in omega if w[1]=="S"}
assert probability(a&b)==Fraction(65,100)
assert probability(a&b)!=probability(a)*probability(b)
print("joint success:",probability(a&b),
      "conditional first success:",conditional(a,b))

faulty=set(range(4))
samples=list(combinations(range(12),3))
exact_two=sum(len(set(s)&faulty)==2 for s in samples)
at_least_one=sum(bool(set(s)&faulty) for s in samples)
assert Fraction(exact_two,len(samples))==Fraction(12,55)
assert Fraction(at_least_one,len(samples))==Fraction(41,55)
print("verified",len(events)**2,"event pairs and",len(samples),"samples")
~~~

Rational arithmetic avoids floating-point rounding in this small finite model. The enumeration is exponential in the number of elementary outcomes when all events are generated; it is a teaching test, not a scalable probability algorithm.

### Lab 2 — Bayes updating in log space

Implement normalized posterior weights in a binary regime detector. Verify the analytic posterior and compare repetitive updates with exact odds for moderate observation counts.

~~~python
import math

def normalize_log(logw):
    if not logw or any(math.isnan(x) or x==math.inf for x in logw):
        raise ValueError("invalid log weights")
    m=max(logw)
    if m==-math.inf:
        raise ValueError("all hypotheses impossible")
    weights=[math.exp(x-m) for x in logw]
    total=math.fsum(weights)
    return [w/total for w in weights]

prior=[0.1,0.9]           # overload, normal
alarm=[0.9,0.08]
logw=[math.log(p) for p in prior]
for n in range(1,6):
    logw=[w+math.log(l) for w,l in zip(logw,alarm)]
    post=normalize_log(logw)
    odds=(1/9)*(0.9/0.08)**n
    assert math.isclose(post[0], odds/(1+odds), rel_tol=1e-12)
    assert math.isclose(sum(post),1)
    print(n,"alarms:",post[0])

assert math.isclose(normalize_log([math.log(.09),math.log(.072)])[0],5/9)
# Extreme unnormalized weights: ordinary exponentiation would underflow.
assert math.isclose(normalize_log([-10000,-10001])[0],1/(1+math.exp(-1)))
assert normalize_log([-math.inf,0])==[0,1]
~~~

The model assumes a fixed regime and conditionally independent alarms. The normalization is a computational procedure, not a justification of that assumption. If the regime can change, insert a transition model between observations.

### Lab 3 — Distribution functions and numerical tails

Check binomial and Poisson mass functions, exponential inversion, normal tails and a mixed CDF. This lab demonstrates how normalization and support checks become automated tests.

~~~python
import math

def binomial(n,k,p):
    if n<0 or not 0<=p<=1:
        raise ValueError("invalid parameters")
    if not 0<=k<=n:
        return 0.0
    if p==0:
        return float(k==0)
    if p==1:
        return float(k==n)
    return math.comb(n,k)*p**k*(1-p)**(n-k)

def poisson(lam,k):
    if lam<0:
        raise ValueError("negative parameter")
    if k<0:
        return 0.0
    if lam==0:
        return float(k==0)
    return math.exp(-lam+k*math.log(lam)-math.lgamma(k+1))

def exp_cdf(t,rate):
    if rate<=0:
        raise ValueError("nonpositive rate")
    return 0.0 if t<0 else -math.expm1(-rate*t)

def exp_quantile(p,rate):
    if not 0<=p<1 or rate<=0:
        raise ValueError("invalid probability or rate")
    return -math.log1p(-p)/rate

for n in [1,10,40]:
    for p in [0,0.1,0.5,0.9,1]:
        assert abs(math.fsum(binomial(n,k,p) for k in range(n+1))-1)<1e-12
for lam in [0,0.1,4,20]:
    assert abs(math.fsum(poisson(lam,k) for k in range(201))-1)<1e-12
for p in [0,1e-12,0.001,0.5,0.95,0.9999999]:
    assert math.isclose(exp_cdf(exp_quantile(p,2),2),p,
                        rel_tol=1e-12,abs_tol=1e-15)

stable=-math.expm1(100*math.log1p(-1e-18))
naive=1-(1-1e-18)**100
print("tiny at-least-one probability:",stable,"naive:",naive)
assert stable>0 and math.isclose(stable,1e-16,rel_tol=1e-12)
tail=0.5*math.erfc(10/math.sqrt(2))
assert tail>0
print("normal survival at z=10:",tail)

def mixed_cdf(t):
    return 0 if t<0 else 1-0.4*math.exp(-2*t)
assert mixed_cdf(-1e-12)==0
assert mixed_cdf(0)==0.6
q95=math.log(8)/2
assert math.isclose(mixed_cdf(q95),0.95)
print("mixed p95:",q95)
~~~

The direct binomial formula is only intended for the modest $n$ used here; extremely large combinations or extreme parameters may require a stable log-space or recurrence algorithm. Likewise, truncating the Poisson tail at 200 is adequate for the tested parameter range but is not a general normalization proof.

### Lab 4 — Inverse transform sampling and empirical distribution

Implement a categorical sampler that never chooses a zero-mass outcome, and compare empirical probabilities to exact probabilities with fixed reproducible seed and tolerances.

~~~python
import bisect
import math
import random

class Categorical:
    def __init__(self, values, masses):
        if len(values)!=len(masses) or not values:
            raise ValueError("mismatched or empty arrays")
        if len(set(values))!=len(values):
            raise ValueError("duplicate labels")
        if any(not math.isfinite(w) or w<0 for w in masses):
            raise ValueError("invalid masses")
        total=math.fsum(masses)
        if not math.isfinite(total) or total<=0:
            raise ValueError("invalid total")
        self.values=[]
        self.cumulative=[]
        running=0.0
        for v,w in zip(values,masses):
            if w==0:
                continue
            previous=running
            running+=w/total
            if running<=previous:
                raise ArithmeticError("positive mass lost in cumulative sum")
            self.values.append(v)
            self.cumulative.append(running)
        self.cumulative[-1]=1.0

    def from_uniform(self,u):
        if not 0<=u<1:
            raise ValueError("uniform variate outside [0,1)")
        return self.values[bisect.bisect_right(self.cumulative,u)]

    def sample(self,rng):
        return self.from_uniform(rng.random())

rng=random.Random(18)
dist=Categorical([128,512,1024,2048,9999],[.35,.40,.20,.05,0])
assert dist.from_uniform(0)==128
assert dist.from_uniform(0.35)==512
n=50000
draws=[dist.sample(rng) for _ in range(n)]
assert 9999 not in draws
p=sum(x>512 for x in draws)/n
assert abs(p-.25)<.01
ordered=sorted(draws)
q95=ordered[math.ceil(.95*n)-1]
print("estimated long-prompt probability:",p,"empirical p95:",q95)
# p95 is near a CDF jump boundary; it may be 1024 or 2048.

# Exponential inverse-CDF simulation.
samples=[-math.log1p(-rng.random())/2 for _ in range(n)]
target=1-math.exp(-2)
observed=sum(x<=1 for x in samples)/n
assert abs(observed-target)<.01
print("exponential CDF at 1:",observed,"exact:",target)
~~~

In this simple categorical implementation the cumulative sum rejects positive probabilities that disappear entirely in floating-point arithmetic; extreme weight ratios need a more robust sampler. The fixed numerical tolerances in this test are illustrative. They are not universal confidence intervals, and passing a sample-based check does not guarantee a random generator or sampler is correct for all distributions.

### Lab 5 — Exact joint modelling and capacity risk

Implement a discrete PMF convolution and verify the synthetic capacity example. Compare independent sampling with a shared-regime model.

~~~python
from collections import defaultdict
from fractions import Fraction as F
import random

def convolve(a,b):
    out=defaultdict(F)
    for x,p in a.items():
        for y,q in b.items():
            out[x+y]+=p*q
    assert sum(out.values())==sum(a.values())*sum(b.values())
    return dict(out)

def tail(pmf,c):
    return sum((p for x,p in pmf.items() if x>c), F(0))

d={2:F(60,100),5:F(15,100),4:F(10,100),7:F(15,100)}
total=convolve(d,d)
assert tail(total,10)==F(975,10000)
assert tail(total,12)==F(225,10000)
long={4:F(2,5),7:F(3,5)}
assert tail(convolve(long,long),12)==F(36,100)

# A separate common-cause model: each job is either small (2) or large (7).
# Regime normal: large probability 0.1; regime overload: 0.8.
w=F(1,10)
normal={2:F(9,10),7:F(1,10)}
overload={2:F(2,10),7:F(8,10)}
marginal={x:(1-w)*normal[x]+w*overload[x] for x in normal}
independent_risk=tail(convolve(marginal,marginal),12)
shared_risk=(1-w)*tail(convolve(normal,normal),12)+w*tail(
    convolve(overload,overload),12)
assert independent_risk==F(289,10000)
assert shared_risk==F(73,1000)
assert shared_risk>independent_risk

rng=random.Random(18)
trials=50000
violations=0
for _ in range(trials):
    large_probability=.8 if rng.random()<.1 else .1
    # Shared regime; conditionally independent job sizes.
    a=7 if rng.random()<large_probability else 2
    b=7 if rng.random()<large_probability else 2
    violations+=a+b>12
observed=violations/trials
assert abs(observed-float(shared_risk))<.01
print("independent risk:",float(independent_risk),
      "shared-regime risk:",float(shared_risk),
      "simulated risk:",observed)
~~~

Because the hypothetical shared-regime model has the same per-job marginal probability of large demand as the independent model, examining only individual job histograms cannot identify the difference. The risk is in the joint law.

### Recorded verification results

All five labs were run during preparation of this manuscript. Representative outputs are recorded below so you can compare your results. Seeded results are specific to the implementation and sampling convention.

| Laboratory | Observed result |
|---|---|
| Finite event algebra | 256 event pairs and 220 distinct samples checked |
| Bayesian detector | Posterior overload after one alarm: 0.55556; after two: 0.93361 |
| Numerical tails | Stable rare-event result approximately 1e-16 versus zero from naive subtraction |
| Inverse sampling | Estimated long-prompt probability 0.24876 versus exact 0.25 |
| Capacity risk | Independent risk 0.0289; shared-regime risk 0.073; simulated 0.07336 |

These are checks of the examples and implementation, not empirical validation of a production workload.

### MathCore extension

Define interfaces that distinguish a discrete law (PMF, CDF, quantile, sampler) from an absolutely continuous law (PDF, CDF, survival, quantile, sampler). A general mixed law should expose atoms separately from any continuous density. Add finite event algebra, joint-table validation, marginalization and conditioning, discrete convolution, stable normalization and reproducibility metadata.

Implement reference operations in Python and port the core types to Rust with explicit validation errors for invalid parameters, zero-probability conditions and unsupported operations. Do not return NaN for a well-defined exceptional case merely because a naive formula divides by zero. Test normalization, support, monotonicity of CDFs, exact small examples, tail accuracy and seeded sample checks separately.

---

## 18.20 Debugging probability models

| Symptom | Likely mistake or missing assumption |
|---|---|
| Probabilities sum to more than one | Overlapping events counted repeatedly, or invalid law |
| Every listed outcome is assigned equal weight | Equiprobability assumed without mechanism |
| $P(A\mid B)$ and $P(B\mid A)$ are interchanged | Conditioning event changed |
| Two components have low marginal failure rates but common failures are frequent | Shared cause or dependence omitted |
| PDF exceeds one and is treated as invalid | Density confused with probability mass |
| Continuous point probability is computed as density height | Probability requires integration |
| Quantile of a mixture is a weighted mean of component quantiles | CDF inversion is nonlinear |
| Sum law is computed by convolution despite correlated variables | Independence assumption unjustified |
| Conditional density divides by zero | Conditioning value lies outside valid marginal density |
| Simulation never observes an event, so it is called impossible | Finite sample or rare-event issue |
| Tail becomes exactly zero numerically | Cancellation or underflow |
| Histogram matches but policy fails under bursts | Temporal dependence or conditional structure omitted |

A useful workflow is:

1. State the experiment, observation level and feasible support.
2. Define events and variables as mathematical objects before assigning probabilities.
3. Justify the law, the independence assumptions and any latent conditions.
4. Check normalization and support. Derive simple threshold probabilities by hand.
5. When conditioning, ensure the denominator and conditioning interpretation are correct.
6. Use exact enumeration or analytic laws when possible, and numerical tests as independent checks.
7. Validate with held-out data at the resolution relevant to the decision.
8. Report sensitivity to alternative assumptions, especially when tail or joint probabilities are used.

The critical question is not just "does the probability model fit?" Ask also: fit which conditions, at which times, in which regions of the distribution, and for which decisions?

---

## 18.21 Exercises

The exercises are unsolved. Work through them using definitions first, then verify manageable results with code. Do not substitute simulation for a derivation when a small exact calculation is available.

### A. Recall and probability spaces

**18.1.** Explain the difference between an elementary outcome, an event, a random variable and a realized value. Give one computing example containing all four.

**18.2.** Construct a sample space for three workers each either completing or failing a task. Define the event of exactly one failure, the complement of total success, and the event of the second worker failing.

**18.3.** Explain why a sigma-algebra is required in the general definition of a probability space. Show that its closure properties imply closure under countable intersections.

**18.4.** Derive the complement rule and monotonicity from the probability axioms.

**18.5.** Derive the two-event inclusion–exclusion identity from a disjoint partition.

**18.6.** Explain why probability zero is not the same as logical impossibility. Construct a continuous-law example.

**18.7.** Prove the upper and lower Fréchet bounds for the intersection of two events with probabilities $p,q$.

**18.8.** Four failure events have probabilities 0.004, 0.003, 0.008 and 0.005. Find an upper bound on at least one failure with no independence assumption. Explain why the exact probability is unknown.

**18.9.** Derive the probability of at least one collision among $n$ independent uniformly assigned keys in $m$ buckets. State the conditions for the exponential approximation.

**18.10.** An inspection samples four distinct devices uniformly from 20, of which five are faulty. Calculate the probability that exactly two sampled devices are faulty.

### B. Conditioning, Bayes and dependence

**18.11.** Two events satisfy $P(A)=0.45$, $P(B)=0.6$, $P(A\cap B)=0.3$. Compute $P(A\cup B)$, $P(A\mid B)$ and $P(B\mid A)$. Determine whether they are independent.

**18.12.** Derive the chain rule for three events, specifying the conditions for denominators.

**18.13.** A three-stage pipeline has successive conditional success probabilities 0.98, 0.99 and 0.95. Compute the probability of completing all stages.

**18.14.** A synthetic workload consists of 80% short requests and 20% long requests. Their deadline-miss probabilities are 0.03 and 0.25 respectively. Find the overall miss probability and the posterior probability of long request given a miss.

**18.15.** Derive Bayes' theorem for a partition of three possible hypotheses. Explain each term in the formula.

**18.16.** An alarm has sensitivity 0.95 for a rare condition with prior 0.005 and false-positive probability 0.02. Compute the posterior following an alarm. Explain the influence of the prior.

**18.17.** For Exercise 18.16, assume a fixed hypothesis and two conditionally independent alarms. Compute the updated posterior after both alarms using odds. Explain when this assumption fails.

**18.18.** Construct mutually exclusive events with positive probabilities and prove that they cannot be independent.

**18.19.** Verify pairwise independence of the three bits $U,V,U\oplus V$, where $U,V$ are independent fair bits, and show that mutual independence fails.

**18.20.** Two workers independently fail with probability 0.03 when shared infrastructure is healthy. Shared infrastructure fails with probability 0.02, causing both workers to fail. Find each marginal failure probability and simultaneous failure probability.

### C. Probability laws and distributions

**18.21.** A PMF has $p(k)=ck$ for $k=1,2,3,4$. Find $c$, its CDF and the probability of $X\ge3$.

**18.22.** Explain the difference between a PMF and a PDF. Give a normalized PDF whose value exceeds one somewhere.

**18.23.** Normalize $f(x)=cx^2$ on $[0,3]$, zero elsewhere. Derive the CDF and calculate $P(1<X\le2)$.

**18.24.** Prove right-continuity of a CDF using probability continuity for decreasing events.

**18.25.** Given a variable with masses $0.2,0.3,0.5$ at $1,3,6$, compute $P(1<X\le6)$, $P(1\le X\le6)$, $q_{0.5}$ and $q_{0.9}$ using the generalized inverse.

**18.26.** Ten independent attempts have success probability 0.8. Derive the probability that exactly eight succeed and the probability that all succeed.

**18.27.** For geometric waiting with success probability 0.2, derive the probability that the first success occurs on trial five and that more than five trials are required.

**18.28.** Derive the probability of the fourth success occurring on trial seven for independent trials with success probability 0.4. State which negative-binomial convention you use.

**18.29.** A Poisson count has parameter 5. Compute the probabilities of no arrivals, exactly three arrivals, and at least three arrivals.

**18.30.** Show the binomial PMF limit to the Poisson PMF for fixed $k$ when $p_n=\lambda/n$ and $n\to\infty$.

**18.31.** Five independent requests choose among three categories with probabilities 0.2, 0.4, 0.4. Find the probability of counts $(1,2,2)$.

**18.32.** Derive the CDF of Uniform$(2,8)$ and calculate its p90.

**18.33.** Let $T$ be exponential with rate 0.05 per millisecond. Derive $P(T>40)$ and the p99.

**18.34.** Prove memorylessness of a geometric variable and an exponential variable. Explain why elapsed time affects residual duration in most non-memoryless distributions.

**18.35.** Let $X\sim\mathcal N(10,4)$. Standardize $P(8<X\le14)$ and evaluate using an appropriate normal CDF.

**18.36.** Derive the lognormal CDF if $\log X$ follows $\mathcal N(0,1)$. Express its p95 using the normal quantile.

**18.37.** Derive the Weibull survival and hazard functions. Explain how the hazard behaves for shapes below, equal to and above one.

**18.38.** A Pareto random variable has scale 5 and shape 1.5. Derive its p99 and probability of exceeding 50. Compare the tail interpretation with an exponential law.

### D. Joint, conditional and transformed laws

**18.39.** Construct a normalized $2\times2$ joint PMF with marginals both Bernoulli$(0.5)$ but dependent coordinates. Compute its conditional distributions.

**18.40.** Normalize a constant joint density on $0\le y\le x\le2$. Derive both marginal densities. Determine whether the components are independent.

**18.41.** Using Exercise 18.40, derive the conditional density of $Y$ given $X=x$ for positive $x$.

**18.42.** Explain why $X$ and $Y=X$ for continuous $X$ need not admit a joint PDF even though both marginals do.

**18.43.** For $X$ uniform on $[-2,2]$, derive the CDF and density of $Y=X^2$. Account for both inverse branches.

**18.44.** Compute convolution of independent integer variables with PMFs $P(X=1)=P(X=2)=1/2$ and $P(Y=0)=0.3,\ P(Y=3)=0.7$. Calculate the probability their sum exceeds 3.

**18.45.** Derive the convolution density of two independent exponentials with the same rate and obtain its CDF.

**18.46.** Given 20 independent tasks each completing within a deadline with probability 0.995, calculate the probability that every task completes within it. State how dependence would alter the calculation.

### E. Implementation and research

**18.47.** Implement a discrete law in MathCore with validation, PMF, CDF, quantile and seeded sampling. Test zero-mass labels, invalid normalization and exact CDF jump boundaries.

**18.48.** Implement log-space Bayesian updating for a binary workload detector. Compare results against direct probability products as the number of observations increases; report where naive underflow appears.

**18.49.** Extend the joint-demand capacity project to three independent requests and then to a shared latent regime. Compute exact tails by convolution and conditional mixtures. Validate with seeded simulations and explain the difference.

**18.50.** Design an empirical probability model for request arrivals, prompt lengths and generated tokens in a real or simulated inference trace. Specify sample space, observables, joint dependencies, candidate families, calibration and held-out evaluation. Explain which information would be needed to turn the law into an admission decision model.

---

## 18.22 Chapter synthesis and onward reading

The foundational construction is the probability space $(\Omega,\mathcal F,P)$. Its events obey set algebra, its probability measure obeys nonnegativity, normalization and countable additivity, and its random variables turn raw outcomes into quantities of interest.

- Conditional probability renormalizes the model after information is supplied. Bayes' theorem updates hypotheses using likelihood and prior.
- Independence is an exact factorization property, not a synonym for disjointness or separate components.
- PMFs represent discrete masses; densities represent probabilities via integration. A CDF describes the entire one-dimensional probability law regardless of its type.
- Survival functions and generalized quantiles are natural measures of threshold and tail risk.
- Common probability distributions are compact models built around assumptions about outcomes and mechanisms. The correct support, parameters and dependence must be explicit.
- Joint distributions retain information lost by marginalization. Conditional laws support predictions based on observed data.
- Transformations induce probability laws for deterministic computations; convolution describes the sum of independent quantities.
- Finite simulations and stable numerical algorithms help evaluate probability models, but numerical output cannot substitute for verifying assumptions.

### Connection to the remaining volumes

| Volume | What this chapter supplies |
|---|---|
| II — The Mathematics of Optimization | Chance constraints, uncertainty-aware objectives and scenario generation |
| III — Stochastic Systems | State-transition laws, stochastic processes, observations and filtering |
| IV — Sequential Decision-Making | Beliefs, conditional predictions and uncertain outcomes of actions |
| V — Adaptive Decision Systems | Regime detection, online modelling and distribution changes |
| VI — Computational Optimization | Stable likelihood computations, sampling and scenario-based numerical methods |

Chapter 19, **Expectation and Probabilistic Convergence**, asks how probability laws can be summarized, how random quantities combine in moments, how conditioning affects expected outcomes, and when averages and distributions converge. We will move from describing possible outcomes to reasoning about aggregate behaviour and the reliability of approximations.

### Chapter keynote

> You can have ten independent servers on an architecture diagram and one very dependent failure domain in production.

### Selected source reading

The following available project references informed the foundational definitions and structure. Page numbers refer to printed pagination. The manuscript's examples, workload models, computational experiments and exercise sequence were constructed independently.

- Sheldon M. Ross, *A First Course in Probability*, 8th edition (2010), Chapter 2, §§2.1–2.2, pp. 22–23 (sample spaces and event algebra); Chapter 3, §§3.1–3.2, p. 58 (conditional probability).
- Larry Wasserman, *All of Statistics: A Concise Course in Statistical Inference* (2004), Chapter 1, §§1.2–1.7, pp. 3–13 (events, axioms, independence, conditioning, Bayes); Chapter 2, §§2.2–2.4, pp. 20–29, §§2.5–2.8, pp. 31–37, §2.11, p. 41 (distribution functions, discrete and continuous laws, joint and conditional laws, transformations).

For extended practice beyond the consulted passages, use Ross Chapters 2–6, particularly §2.6 for probability continuity, §§3.3–3.5 for conditional reasoning, §§4.6–4.8 for discrete laws, §§5.3–5.7 for continuous distributions and transformations, and §§6.1–6.3 for joint laws and sums. These are recommended readings, not claims that every page was used as a source for this draft.

Revisit Chapter 2 for set operations, Chapter 4 for counting, Chapter 11 for integration and Chapter 12 for change of variables. These earlier topics are the machinery of probability.

---
