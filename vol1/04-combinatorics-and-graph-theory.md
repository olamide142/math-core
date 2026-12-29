# Chapter 4 — Combinatorics and Graph Theory

> Before asking a computer to search every possibility, it is worth counting how many possibilities there are. The answer might change your entire design.

*Mathematical Systems and Optimization — Volume I: Mathematical Foundations*

## Learning objectives

By the end of this chapter, you should be able to:

- Identify when a counting problem requires the addition rule, multiplication rule, permutations, combinations or another combinatorial construction.
- Derive binomial coefficients, use Pascal's identity and apply the binomial theorem.
- Count arrangements with repeated objects and allocations of indistinguishable resources.
- Use inclusion-exclusion, the pigeonhole principle and recurrence relations to reason about finite systems.
- Recognize combinatorial explosion and distinguish the cardinality of a decision space from the complexity of solving a particular problem.
- Define directed, undirected, weighted and bipartite graphs using sets and relations.
- Interpret vertex degree, walks, paths, cycles, reachability and connectivity.
- Prove basic properties of trees and understand why directed acyclic graphs represent dependencies.
- Represent networks using edge lists, adjacency lists and adjacency matrices.
- Implement breadth-first search, depth-first search, connected components, topological ordering and path counting in a directed acyclic graph.
- Formulate a dependency-constrained scheduling model and explain which aspects of its structure are revealed by graph theory.

Chapters 1–3 established mathematical modelling, sets, logic, proofs, numbers and functions. This chapter applies that language to discrete objects, where the arrangement and relationships of individual elements are just as important as their numerical values.

Our aim is not to cover the entirety of discrete mathematics or graph algorithms. It is to build the foundations needed for probability, scheduling, network optimization and the mathematical representation of interconnected systems. More advanced optimization methods belong to later volumes.

## 4.1 Why counting and connections matter

Imagine a computing cluster with five pending jobs. Each requires one unit of available processing capacity. Two workers are available, and each can execute at most two jobs in a single interval.

Several mathematically different questions arise:

- How many distinct batches of exactly two jobs can be formed?
- How many different sequences of two jobs can be executed on a single worker?
- How many ways can all five jobs be assigned to two labelled workers, ignoring capacity constraints?
- If the jobs have compatibility requirements, which assignments remain feasible?
- If one job must finish before another starts, which execution sequences are permitted?
- Can we finish all the jobs by a given deadline?

The first three questions concern **combinatorics**, the study of discrete configurations and methods for counting them. The remaining questions also involve relationships, which may be represented using **graphs**.

The number of batches of size two is different from the number of ordered pairs. If the jobs are labelled $a,b,c,d,e$, the selection $\{a,b\}$ is the same batch as $\{b,a\}$, but the execution sequence $(a,b)$ is different from $(b,a)$.

If we confuse these objects, our counting model will give the wrong answer.

The same distinction extends to many real problems.

| Application | Objects | Relationships or arrangements |
|---|---|---|
| Inference serving | Requests, replicas, accelerator stages | Compatibility, batching and execution dependencies |
| Computer architecture | Instructions, registers, execution units | Data dependencies and eligible execution units |
| Energy systems | Generation units, buses, transmission lines | Connections, capacities and dispatch combinations |
| Distributed software | Services and communication links | Call dependencies and possible communication paths |
| Logistics | Vehicles, depots, customers | Routes and assignment of shipments |
| Financial market infrastructure | Participants, venues and orders | Permitted routes and interactions |

A numerical state vector can tell us how much work exists. It does not necessarily tell us which parts of that work depend on which others. A graph captures that additional structure.

Throughout this chapter, we will repeatedly ask three questions.

1. What constitutes one distinct outcome, configuration or object?
2. How do the allowed configurations depend on constraints and relationships?
3. Can we count or analyze them without enumerating every possibility?

These questions appear whenever we design a discrete optimization problem.

## 4.2 Fundamental principles of counting

### 4.2.1 The addition principle

Suppose a task can be executed in one of two mutually exclusive ways. The first method has $m$ possible configurations, and the second has $n$ possible configurations.

If a configuration cannot belong to both groups, the total number of choices is

$$
m+n.
$$

This is the **addition principle**.

The set-theoretic justification is immediate. Let $A$ and $B$ be the sets of configurations. If $A\cap B=\varnothing$, Equation (2.1) from Chapter 2 gives

$$
|A\cup B|=|A|+|B|.
$$

For example, suppose a runtime supports three distinct CPU-only execution configurations and five distinct GPU-only configurations. If exactly one configuration must be chosen and the sets are disjoint, eight alternatives exist.

The disjointness condition matters. If a fourth configuration appears on both lists, adding the two list sizes counts it twice.

For a finite collection of pairwise disjoint sets $A_1,\ldots,A_k$,

$$
\left|\bigcup_{i=1}^k A_i\right|
=\sum_{i=1}^k|A_i|.
\tag{4.1}
$$

When counting complicated configurations, one useful strategy is to divide the possible outcomes into cases that are mutually exclusive and collectively exhaustive. We can then count each case separately and add the results.

This is the counting counterpart of proof by cases.

### 4.2.2 The multiplication principle

Now suppose we must make two successive choices. The first offers $m$ possibilities. For *each* of those choices, the second offers $n$ possibilities.

Then the number of combined choices is

$$
mn.
$$

The multiplication principle can be derived from the addition principle. There are $m$ disjoint groups of outcomes, one for each first-stage choice. Each group has $n$ members. Adding their sizes produces $mn$.

For example, suppose a computation may use any of three data representations and any of four execution kernels, and every representation is compatible with every kernel.

There are

$$
3\cdot4=12
$$

representation-kernel pairs.

```text
 Representation        Compatible kernels
       R1       ------ K1 K2 K3 K4
       R2       ------ K1 K2 K3 K4
       R3       ------ K1 K2 K3 K4

                  3 groups of 4
```

*Figure 4.1 — The multiplication principle. A combined configuration is one choice from each stage.*

For a sequence of $k$ choices where stage $i$ has $n_i$ possible outcomes for every legal prefix, the generalized principle gives

$$
\prod_{i=1}^k n_i=n_1n_2\cdots n_k.
\tag{4.2}
$$

The number of available choices can depend on the stage. It may even depend on earlier choices, provided its count is the specified $n_i$ for every legal prefix at that stage.

This is a counting rule, not an assumption of statistical independence. No probabilities have been assigned.

Ross [1, Chapter 1, Section 1.2] develops this principle as the basis of combinatorial analysis in probability. We will use it more broadly for discrete configurations and decision sequences.

### 4.2.3 When the available choices depend on previous decisions

Suppose the compatibility rules are instead:

| Representation | Compatible kernels |
|---|---|
| $R_1$ | $K_1,K_2,K_3$ |
| $R_2$ | $K_2,K_4$ |
| $R_3$ | $K_1$ |

The three representations have different numbers of compatible kernels. The product $3\cdot4$ counts illegal pairs.

The correct count is

$$
3+2+1=6.
$$

More generally, let $A$ be a finite set of first-stage choices, and let $B(a)$ be the finite set of choices permitted after $a\in A$.

The set of legal combined choices is

$$
C=\{(a,b):a\in A,\ b\in B(a)\}.
$$

Since the subsets associated with distinct first-stage choices are disjoint,

$$
|C|=\sum_{a\in A}|B(a)|.
\tag{4.3}
$$

When every $B(a)$ has the same cardinality, Equation (4.3) reduces to the multiplication principle.

This generalization is essential for decision problems: feasible actions usually depend on the state or prior decisions. Blind multiplication can greatly overestimate the number of valid configurations.

### 4.2.4 Counting by bijection

Chapter 3 defined a bijection as a function that is both injective and surjective.

If two finite sets can be placed into bijective correspondence, they have the same cardinality. We can therefore count an unfamiliar collection by constructing a bijection to a familiar one.

For example, a subset of an $n$-element set can be represented by a binary vector of length $n$, whose $i$th component is 1 if the $i$th element is included and 0 otherwise. Every subset determines one binary vector, and every binary vector determines one subset.

The number of subsets is therefore $2^n$.

We previously proved the same result using induction in Chapter 2. The bijection gives a different explanation that will also be useful for binary decision variables.

An important habit in combinatorics is to describe the correspondence explicitly. Merely noticing that two problems appear similar is insufficient. We must show that every object of the first collection maps to exactly one object of the second, without missing or duplicating objects.

## 4.3 Permutations and combinations

### 4.3.1 Ordered arrangements without repetition

A **permutation** is an arrangement of distinct objects in an order. To count all possible arrangements of $n$ distinct objects, there are $n$ choices for the first position, $n-1$ for the second, and so forth.

By the multiplication principle,

$$
n!=n(n-1)(n-2)\cdots2\cdot1.
$$

The notation $n!$ is called factorial. By convention, $0!=1$: there is exactly one arrangement of zero objects, the empty arrangement.

For three distinct jobs $a,b,c$, the six possible full sequences are

$$
(a,b,c),(a,c,b),(b,a,c),
(b,c,a),(c,a,b),(c,b,a).
$$

If we arrange only $k$ distinct objects selected from $n$, where $0\leq k\leq n$, the count is

$$
P(n,k)=n(n-1)\cdots(n-k+1)
=\frac{n!}{(n-k)!}.
\tag{4.4}
$$

For example, selecting and sequencing three distinct jobs from eight gives

$$
P(8,3)=8\cdot7\cdot6=336.
$$

The ordering matters. A sequence beginning with a long-running task may produce different waiting times from a sequence beginning with a short task.

### 4.3.2 Ordered arrangements with repetition

Suppose a system chooses one of $m$ policies at each of $T$ time steps, and any policy may be selected repeatedly. If all action sequences are permitted, their number is

$$
m^T.
$$

For three possible policies and four time steps, there are $3^4=81$ possible sequences.

The repeated selection of a policy is not an error. It is a different problem from ordering distinct jobs, where a job may be completed only once.

In a sequential decision system, feasible policy sequences may be restricted by resource availability, switching constraints or previous actions. The unrestricted count is then an upper bound, not necessarily the number of feasible sequences.

### 4.3.3 Unordered selections

A **combination** is an unordered selection of a specified number of distinct elements from a set.

The number of subsets of size $k$ drawn from an $n$-element set is the binomial coefficient

$$
\binom nk=\frac{n!}{k!(n-k)!},
\qquad 0\leq k\leq n.
\tag{4.5}
$$

Read this as “$n$ choose $k$.”

To derive Equation (4.5), first count the ordered selections, $P(n,k)$. Every unordered subset of size $k$ can be ordered in $k!$ distinct ways. These orderings produce exactly the same subset after order is forgotten.

Dividing the ordered count by $k!$ yields the formula.

Suppose a scheduler selects three requests from eight to form a batch where the order within a batch does not matter. There are

$$
\binom83=\frac{8\cdot7\cdot6}{3\cdot2\cdot1}=56
$$

possible batches.

If execution order matters, there are 336 possibilities. The factor of six corresponds to the six orderings of each three-element batch.

For any $n\geq0$, $\binom n0=\binom nn=1$. Selecting nothing or selecting every element produces exactly one subset.

For integer $k<0$ or $k>n$, we define $\binom nk=0$ when $n$ is nonnegative. This convention is convenient when writing recurrence identities.

### 4.3.4 Four counting situations

Before using a formula, ask whether order matters and whether repetition is allowed.

| Selection of $k$ objects from $n$ types | Repetition allowed? | Count |
|---|---|---|
| Ordered sequence | No | $P(n,k)$ |
| Ordered sequence | Yes | $n^k$ |
| Unordered collection | No | $\binom nk$ |
| Unordered collection with multiplicities | Yes | $\binom{n+k-1}{k}$, for $n\geq1$ |

The last formula will be derived using integer allocations in Section 4.4.2. Its outcomes are multisets, not ordinary sets, because repeated copies are distinguished by multiplicity rather than identity.

For $n=3$, $k=2$ and types $a,b,c$:

- Ordered with repetition: $(a,a),(a,b),(a,c),(b,a),\ldots$, nine possibilities.
- Ordered without repetition: six possibilities.
- Unordered without repetition: $\{a,b\},\{a,c\},\{b,c\}$, three possibilities.
- Unordered with repetition: $aa,ab,ac,bb,bc,cc$, six possibilities.

The fact that two counts happen to equal six does not make the underlying collections equivalent in meaning.

### 4.3.5 Binomial coefficient identities

Choosing $k$ elements to include is equivalent to choosing $n-k$ elements to exclude. The complement establishes a bijection, giving

$$
\binom nk=\binom n{n-k}.
\tag{4.6}
$$

Another identity is

$$
\binom nk
=\binom{n-1}{k}+\binom{n-1}{k-1},
\tag{4.7}
$$

for $n\geq1$ with the out-of-range convention introduced earlier.

To prove it, choose one distinguished element $a$ from the $n$-element set. Every $k$-element subset either excludes or includes $a$.

- If it excludes $a$, choose all $k$ elements from the remaining $n-1$.
- If it includes $a$, choose the remaining $k-1$ elements from those $n-1$.

These cases are disjoint and cover every possible subset. The addition principle gives Equation (4.7), known as **Pascal's identity**.

Repeated application constructs Pascal's triangle:

```text
 n = 0                 1
 n = 1               1   1
 n = 2             1   2   1
 n = 3           1   3   3   1
 n = 4         1   4   6   4   1
 n = 5       1   5  10  10   5   1
 n = 6     1   6  15  20  15   6   1
```

*Figure 4.2 — Pascal's triangle. Interior entries are obtained by adding the two entries above them.*

Because every subset of an $n$-element set has exactly one cardinality between 0 and $n$,

$$
\sum_{k=0}^n\binom nk=2^n.
\tag{4.8}
$$

For five elements the sum is $1+5+10+10+5+1=32$, exactly the number of all subsets.

These identities are useful for reasoning about the structure of discrete decision spaces without constructing them.

### 4.3.6 The binomial theorem

For real numbers $x,y$ and a nonnegative integer $n$,

$$
(x+y)^n=\sum_{k=0}^n\binom nk x^{n-k}y^k.
\tag{4.9}
$$

To derive the formula combinatorially for $n\geq1$, write

$$
(x+y)^n=\underbrace{(x+y)(x+y)\cdots(x+y)}_{n\text{ factors}}.
$$

When expanding the product, each term is obtained by choosing either $x$ or $y$ from every factor.

For a term of the form $x^{n-k}y^k$, exactly $k$ factors must contribute $y$. There are $\binom nk$ ways to choose those positions. Summing over all possible $k$ gives the identity. For $n=0$, both sides equal one under the usual empty-product convention for the polynomial expression.

For $n=4$,

$$
(x+y)^4=x^4+4x^3y+6x^2y^2+4xy^3+y^4.
$$

Putting $x=y=1$ recovers Equation (4.8).

The theorem connects algebra with counting. Its coefficients reflect the number of distinct ways that identical algebraic terms can arise.

Later, in discrete probability, factors of the form $p^k(1-p)^{n-k}$ will represent probabilities of particular success-failure sequences under explicit independence assumptions, and $\binom nk$ will count the sequences containing the specified number of successes. No statistical assumptions are required for the algebraic binomial identity itself.

## 4.4 Repetition, allocation and constraints

### 4.4.1 Permutations with indistinguishable objects

Suppose a sequence contains six operations: three loads, two additions and one store.

If the operations of each type are regarded as identical for our purpose, an arrangement such as

$$
(L,L,A,S,L,A)
$$

is unchanged if we interchange the first and second load labels.

Temporarily distinguishing all six operations gives $6!$ arrangements. Every type-level arrangement corresponds to $3!2!1!$ arrangements of the artificially distinguished operations.

The number of distinct type sequences is therefore

$$
\frac{6!}{3!2!1!}=60.
$$

In general, for $n$ objects distributed among $r$ types with multiplicities $n_1,\ldots,n_r$, satisfying $n_1+\cdots+n_r=n$,

$$
\binom{n}{n_1,\ldots,n_r}
=\frac{n!}{n_1!n_2!\cdots n_r!}.
\tag{4.10}
$$

This is a **multinomial coefficient**.

It also counts the assignments of $n$ distinguishable objects to $r$ labelled groups of prescribed sizes. Choose the first group's $n_1$ members, then the second group's $n_2$ members from the remaining objects, and continue until every group is assigned. Multiplying the corresponding binomial coefficients telescopes to Equation (4.10).

For instance, allocating eight distinct requests to three labelled workers with respective group sizes 3, 3 and 2 gives

$$
\binom83\binom53\binom22
=56\cdot10\cdot1
=560.
$$

The workers are labelled, so changing which three requests are assigned to the first worker can produce a different outcome.

If workers had further constraints, or if they were interchangeable for the purpose of counting, we would need a different model. Distinguishability is a property of the question, not of the notation alone.

### 4.4.2 Counting allocations of identical units

Consider distributing six identical resource units among three labelled worker groups. Let $x_i$ denote the number allocated to worker group $i$.

The mathematical problem is to count solutions to

$$
x_1+x_2+x_3=6,
\qquad x_i\in\mathbb N_0.
$$

We can represent each allocation by placing six markers in a row and inserting two separators. For example,

```text
   * * | * | * * *
      2    1     3
```

*Figure 4.3 — An allocation of six identical units to three labelled groups. A separator with no markers on one side represents an empty group.*

The allocation $(2,1,3)$ corresponds to exactly one such pattern. Consecutive separators represent an empty intermediate group; a separator at either end represents an empty first or last group.

The pattern contains eight positions, two of which hold separators. Thus the number of allocations is

$$
\binom82=28.
$$

More generally, for $r\geq1$ and $n\in\mathbb N_0$, the number of nonnegative integer solutions to

$$
x_1+\cdots+x_r=n
$$

is

$$
\binom{n+r-1}{r-1}.
\tag{4.11}
$$

This arrangement of markers and separators is commonly called the **stars and bars** argument. Ross [1, Section 1.6] treats this relation between allocations and integer solutions.

When every group must receive at least one unit, introduce $y_i=x_i-1\geq0$. Then

$$
y_1+\cdots+y_r=n-r.
$$

For $n\geq r$, the number of positive integer solutions is

$$
\binom{n-1}{r-1}.
\tag{4.12}
$$

For $n<r$, there are no positive integer solutions.

The same method counts multisets. Choosing $k$ items from $n$ types with repetition and ignoring order is equivalent to the number of nonnegative integer vectors of multiplicities summing to $k$. For $n\geq1$, the count is $\binom{n+k-1}{n-1}=\binom{n+k-1}{k}$.

### 4.4.3 Allocations with upper bounds

Now suppose each of the three worker groups can hold at most three resource units, while we still distribute six units.

The unrestricted allocation count is 28. Some allocations violate the upper bound.

Let $A_i$ be the set of allocations with $x_i\geq4$. For $A_1$, substitute $y_1=x_1-4$. The new nonnegative equation is

$$
y_1+x_2+x_3=2.
$$

It has $\binom42=6$ solutions. By symmetry, each $A_i$ has six members.

Two groups cannot both receive at least four units because the total would exceed six. Thus the violation sets are disjoint.

The number of feasible allocations is

$$
28-3\cdot6=10.
$$

This calculation demonstrates an important approach to constraints: count all possibilities, then remove infeasible cases. When violation sets overlap, we must avoid removing shared violations more than once.

Upper bounds also prevent direct use of the elementary stars-and-bars formula. We must incorporate their effects through inclusion-exclusion, recurrence relations or another appropriate counting method.

### 4.4.4 Counting by complement

Sometimes it is easier to count outcomes that fail a requirement than outcomes that satisfy it.

Suppose six accelerator units may each be independently enabled or disabled in the sense that all Boolean configurations are permitted. There are $2^6=64$ configurations. If at least one unit must be enabled, only the all-disabled configuration is excluded.

The count is

$$
64-1=63.
$$

For a finite universe $U$ and allowable set $A\subseteq U$,

$$
|A|=|U|-|A^c|.
$$

If our eligibility condition is complicated, its negation may be simpler to count. This is the combinatorial counterpart of reasoning through negation and contraposition.

### 4.4.5 Inclusion-exclusion in general

Let $U$ be a finite universe of configurations, and let $A_1,\ldots,A_r$ be sets of configurations violating different requirements.

The number of valid configurations is

$$
|U|-\left|\bigcup_{i=1}^rA_i\right|.
$$

Using the two-set principle from Chapter 2 as a starting point, the general inclusion-exclusion formula is

$$
\left|\bigcup_{i=1}^rA_i\right|
=
\sum_{k=1}^r(-1)^{k+1}
\sum_{1\leq i_1<\cdots<i_k\leq r}
\left|A_{i_1}\cap\cdots\cap A_{i_k}\right|.
\tag{4.13}
$$

The terms count all single sets, subtract pairwise intersections, add triple intersections and continue with alternating signs.

To understand why this works, consider any element that belongs to exactly $s\geq1$ of the sets. It contributes

$$
\binom s1-\binom s2+\binom s3-\cdots+(-1)^{s+1}\binom ss.
$$

The binomial theorem applied to $(1-1)^s=0$ shows that this alternating sum equals one. Elements not belonging to any of the sets contribute zero. Hence each member of the union is counted exactly once.

**Worked example.** Suppose a modelled runtime has 100 candidate configurations. Of these, 25 violate memory limits, 20 violate power limits, and 15 violate a latency limit. Five violate both memory and power, six both memory and latency, four both power and latency, and two violate all three.

The number violating at least one requirement is

$$
25+20+15-5-6-4+2=47.
$$

Thus 53 configurations satisfy all three requirements.

The counts are illustrative, not measured performance data. The pairwise intersections include the configurations that violate all three limits, as required by the formula.

## 4.5 The pigeonhole principle

The pigeonhole principle establishes an existence guarantee using counts alone.

**Proposition 4.1.** If $n+1$ distinct objects are assigned to $n$ labelled groups, with $n\geq1$ and each object assigned to exactly one group, at least one group contains two or more objects.

**Proof.** Suppose every group contains at most one object. With $n$ groups, there can be at most $n$ assigned objects in total. This contradicts the assignment of $n+1$ objects. Therefore at least one group contains at least two objects. $\square$

Notice that the proposition tells us some collision must occur without specifying where it occurs.

The generalized principle states that distributing $m$ objects among $n$ groups forces some group to contain at least

$$
\left\lceil\frac mn\right\rceil
$$

objects.

For $m=17$ jobs and $n=4$ workers, at least one worker must be assigned at least five jobs, since $\lceil17/4\rceil=5$.

If every worker can accept at most four jobs, there is no feasible assignment of all 17 jobs. This is a count-based impossibility result.

The conclusion does not prove that a feasible assignment exists whenever $m\leq4n$. Compatibility restrictions may prohibit an otherwise possible assignment. For example, all jobs might require the same specialized worker.

The pigeonhole principle gives a necessary condition for certain assignment problems. It is not automatically sufficient.

Other uses include reasoning about hash collisions, limited storage slots and bounded identifiers. A function mapping more than $n$ distinct inputs into a set of size $n$ cannot be injective. That conclusion follows from the same proof.

## 4.6 Recurrence relations and combinatorial explosion

### 4.6.1 Counting by smaller instances

Chapter 3 introduced sequences defined by recurrences. In combinatorics, a recurrence often counts configurations by decomposing them into smaller instances.

Suppose a controller creates a sequence of $n$ binary decisions, with the rule that two consecutive 1s are not permitted. This might abstract a system that cannot perform a costly action in back-to-back intervals.

Let $a_n$ be the number of legal sequences of length $n$.

There is one empty sequence, so $a_0=1$. For a sequence of length one, both 0 and 1 are legal, so $a_1=2$.

For $n\geq2$, divide the sequences into two disjoint groups.

- Sequences ending in 0: removing the last 0 leaves any legal sequence of length $n-1$. There are $a_{n-1}$.
- Sequences ending in 1: the preceding position must be 0. Removing the terminal 01 leaves any legal sequence of length $n-2$. There are $a_{n-2}$.

Thus

$$
a_n=a_{n-1}+a_{n-2},
\qquad a_0=1,\quad a_1=2.
\tag{4.14}
$$

| Length $n$ | Legal sequences $a_n$ | All binary sequences $2^n$ |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1 | 2 | 2 |
| 2 | 3 | 4 |
| 3 | 5 | 8 |
| 4 | 8 | 16 |
| 5 | 13 | 32 |
| 6 | 21 | 64 |

The recurrence counts admissible patterns without explicitly listing them. It has the Fibonacci form, differing from the familiar Fibonacci sequence only in its starting index and values.

### 4.6.2 A state-based derivation

We could also count legal sequences using information about their last decision.

Let $b_n^{(0)}$ count length-$n$ sequences ending in 0 and $b_n^{(1)}$ those ending in 1, for $n\geq1$.

Any legal sequence can be extended by a 0, while only a sequence ending in 0 can be extended by a 1. Hence

$$
b_{n+1}^{(0)}=b_n^{(0)}+b_n^{(1)},
$$

$$
b_{n+1}^{(1)}=b_n^{(0)}.
$$

The initial values are $b_1^{(0)}=b_1^{(1)}=1$.

The total count is $a_n=b_n^{(0)}+b_n^{(1)}$ for $n\geq1$.

The two variables form an ordered state of cumulative counts. They contain exactly the information needed to calculate how many partial sequences can be extended legally.

This example prepares us for later study of recurrence systems, Markov chains and dynamic programming. Here the quantities are integer counts, not probability distributions or reward functions.

### 4.6.3 Compute the recurrence

A minimal Python implementation uses only the two most recent counts:

```python
def count_no_consecutive_ones(n):
    if type(n) is not int or n < 0:
        raise ValueError("n must be a nonnegative integer")

    if n == 0:
        return 1

    previous, current = 1, 2
    for _ in range(2, n + 1):
        previous, current = current, previous + current
    return current


assert [count_no_consecutive_ones(n) for n in range(7)] == [
    1, 2, 3, 5, 8, 13, 21
]
print(count_no_consecutive_ones(20))
```

Expected output:

```text
17711
```

The implementation performs a number of additions proportional to $n$, and stores a constant number of arbitrary-precision integers.

Counting arithmetic operations yields time complexity $O(n)$. That is not necessarily the total bit complexity: the integers become larger as $n$ increases, and their addition costs therefore grow too.

For small $n$, exhaustive enumeration can independently verify the recurrence:

```python
from itertools import product

for n in range(9):
    count = sum(
        all(not (a == b == 1) for a, b in zip(bits, bits[1:]))
        for bits in product((0, 1), repeat=n)
    )
    assert count == count_no_consecutive_ones(n)
```

The mathematical argument establishes the recurrence for every nonnegative integer $n$. The finite test checks the implementation on the stated range.

### 4.6.4 The growth of decision spaces

When possible arrangements grow rapidly as the problem size increases, we speak informally of **combinatorial explosion**.

Consider $n$ distinguishable jobs.

| $n$ | All subsets $2^n$ | All orderings $n!$ |
|---:|---:|---:|
| 5 | 32 | 120 |
| 10 | 1,024 | 3,628,800 |
| 15 | 32,768 | 1,307,674,368,000 |
| 20 | 1,048,576 | 2,432,902,008,176,640,000 |
| 30 | 1,073,741,824 | approximately $2.65\times10^{32}$ |

Suppose, as a deliberately optimistic illustration, that a program could examine one million full orderings every second. Enumerating every ordering of 20 jobs would take approximately

$$
\frac{20!}{10^6}
\approx2.43\times10^{12}
$$

seconds, or about 77,000 years using 365-day years.

This is not a prediction about a particular computer. It is a scale calculation illustrating how difficult exhaustive enumeration can become.

The number of configurations should not be confused with the inherent complexity of solving a problem. For instance, although there are $n!$ possible permutations, sorting $n$ numerical values does not require evaluating every permutation. Algorithms exploit the structure of the ordering problem.

Similarly, the recurrence in Section 4.6.1 counts a rapidly growing collection without enumerating its members.

Some problems admit polynomial-time algorithms; others have well-established computational complexity barriers under standard assumptions. This chapter does not prove such classifications for individual optimization problems. Our goal is to recognize why the structure of a feasible set can dramatically change the cost of searching it.

Later volumes will investigate formulations, bounds, relaxations, dynamic programming, approximation and other techniques for dealing with large decision spaces.

## 4.7 Graphs: representing relationships

### 4.7.1 From sets and relations to graphs

Combinatorics tells us how to count discrete configurations. Graph theory gives us a language for describing connections among discrete objects.

A **graph** consists of a collection of vertices, also called nodes, and a collection of edges linking vertices. We write

$$
G=(V,E).
$$

Here $V$ is the vertex set and $E$ is the edge set.

In this chapter, unless specified otherwise, all graphs are finite and simple: there are no self-loops or repeated edges. We will explicitly distinguish directed and undirected graphs.

Consider four computing services $A,B,C,D$. Suppose the following pairs can communicate directly in either direction:

$$
E=\{\{A,B\},\{A,C\},\{B,D\},\{C,D\}\}.
$$

The corresponding undirected graph can be drawn as

```text
        A
       / \
      B   C
       \ /
        D
```

*Figure 4.4 — An undirected communication network with four vertices and four edges.*

The graph is the mathematical pair $(V,E)$, not its drawing. The vertices can be rearranged visually without changing the graph, provided the edge relationships remain the same.

An **undirected edge** is represented by an unordered pair of distinct vertices. A **directed edge** is represented by an ordered pair $(u,v)$, often written $u\to v$.

Thus a simple undirected graph has

$$
E\subseteq\{\{u,v\}:u,v\in V,\ u\ne v\},
$$

whereas a simple directed graph has

$$
E\subseteq\{(u,v):u,v\in V,\ u\ne v\}.
$$

The directed-edge set is a relation on $V$. In an undirected graph, adjacency corresponds to a symmetric relation.

Graph-theoretic terminology varies between authors. The conventions in this chapter will distinguish walks, trails and simple paths explicitly. The Princeton Companion [2, Article II.16] presents the basic graph structure, connectivity, trees and weighted graphs in applied mathematics.

### 4.7.2 Directed graphs

A directed graph, or **digraph**, captures asymmetric relationships.

For a software build, the edge $A\to B$ might mean that $A$ must complete before $B$ can begin.

```text
       Parse
       /   \
      v     v
  Analyse  Index
       \   /
        v v
       Emit
```

*Figure 4.5 — A directed dependency graph. Arrows point from prerequisite to dependent task.*

In this model, an edge is not simply a connection. Its direction encodes a precedence constraint.

Other meanings of directed edges include communication links, transactions, transitions between states, dataflow dependencies and permitted movements. We must define the edge semantics for each model.

A directed graph can contain both $(u,v)$ and $(v,u)$ as distinct edges. This may represent reciprocal links, but it still differs mathematically from a single undirected edge.

### 4.7.3 Weighted graphs

A **weighted graph** equips edges (or, in some models, vertices) with numerical attributes. A single edge-weight function can be written

$$
w:E\to\mathbb R.
$$

For a communication network, $w(e)$ might represent latency in milliseconds. For a transportation model, it might represent distance in kilometres. For a power network, an edge may carry capacity, impedance and additional physical data.

Consider

```text
 A ----2---- B ----3---- D
  \                     /
   1                   8
    \                 /
     C ---------------
```

*Figure 4.6 — An illustrative weighted undirected network. The numbers on the edges represent additive traversal cost.*

There are two paths from $A$ to $D$ shown: $A\to B\to D$ with weight $2+3=5$, and $A\to C\to D$ with weight $1+8=9$.

The meaning of an edge weight determines how it may be combined. Distances along a route are usually additive. Communication bottleneck capacity, by contrast, is typically limited by the smallest link capacity rather than the sum of capacities. Electrical flows may follow physical laws that cannot be captured by arbitrary route selection.

A weighted graph is only the beginning of a network model. Its attributes, constraints and objectives must be defined separately.

### 4.7.4 Loops, parallel edges and modelling choices

A self-loop connects a vertex to itself. In a directed state-transition graph, it can represent remaining in the same state.

Parallel edges connect the same vertices multiple times. They may model distinct transport links, separate communication channels or actions with different properties.

A **multigraph** permits repeated edges, while conventions concerning self-loops vary. For our simple graphs, neither is allowed unless an extension is explicitly stated.

This is a modelling choice rather than a universal restriction of graph theory. If two physical links between services have different capacities and failure modes, collapsing them to a single unweighted edge can conceal important information.

Before choosing a graph representation, decide whether vertices, edges, multiplicities, directions and attributes must be preserved.

## 4.8 Degree, graph families and counting networks

### 4.8.1 Adjacency and degree

Two distinct vertices of an undirected graph are **adjacent** if an edge connects them. The set of neighbours of vertex $v$ is

$$
N(v)=\{u\in V:\{u,v\}\in E\}.
$$

The **degree** of a vertex is the number of incident edges. For a finite simple undirected graph,

$$
\deg(v)=|N(v)|.
$$

In Figure 4.4 every vertex has degree two.

For a directed graph, distinguish the **in-degree**

$$
\deg^-(v)=|\{u:(u,v)\in E\}|
$$

and **out-degree**

$$
\deg^+(v)=|\{u:(v,u)\in E\}|.
$$

In a dependency graph, in-degree counts immediate prerequisites and out-degree counts immediate dependents.

A vertex of degree zero in an undirected graph is called isolated. In a directed graph, a vertex with in-degree zero is a **source**, and one with out-degree zero is a **sink**. A directed vertex with no incident edges is both.

### 4.8.2 The handshaking lemma

**Proposition 4.2.** For a finite simple undirected graph,

$$
\sum_{v\in V}\deg(v)=2|E|.
\tag{4.15}
$$

**Proof.** Count vertex-edge incidences in two ways. Summing the degrees counts one incidence for each occurrence of an edge at a vertex. Every undirected edge has exactly two distinct endpoints and therefore contributes two incidences. Hence the total equals twice the number of edges. $\square$

In Figure 4.4, four vertices each have degree two. Their degree sum is 8 and the graph has four edges.

One consequence is that every such graph has an even number of odd-degree vertices.

To see why, the sum of all degrees is even. Adding the even degrees cannot change parity. The sum of the odd degrees is even only when the number of odd terms is even.

For a directed graph, counting the starting and ending vertices of edges gives

$$
\sum_{v\in V}\deg^-(v)=|E|
=\sum_{v\in V}\deg^+(v).
\tag{4.16}
$$

These identities are useful both for mathematical proofs and for checking the consistency of a stored network representation.

### 4.8.3 Complete graphs

A **complete graph** on $n$ vertices, denoted $K_n$, contains an undirected edge between every pair of distinct vertices.

Since each edge corresponds to an unordered pair, the number of edges is

$$
|E(K_n)|=\binom n2=\frac{n(n-1)}2.
\tag{4.17}
$$

For five vertices, the complete graph has ten edges. For 100 vertices, it has 4,950.

Every vertex of a complete graph has degree $n-1$, so the handshaking lemma provides an alternative derivation.

A simple directed graph on $n$ vertices has at most $n(n-1)$ edges: there are $n$ choices for the start and $n-1$ for the end.

The possible edges of a simple undirected graph on $n$ **labelled** vertices form a set of size $\binom n2$. Each possible edge can be present or absent.

Therefore the number of distinct such graphs on that fixed vertex set is

$$
2^{\binom n2}.
\tag{4.18}
$$

For $n=4$, the count is $2^6=64$. For $n=10$, the count is $2^{45}$, approximately 35 trillion.

This is a combinatorial explosion in network topology itself. If vertices were considered unlabelled and graphs equivalent up to relabelling, the count would differ.

### 4.8.4 Subgraphs and induced subgraphs

A **subgraph** of $G=(V,E)$ is a graph $(V',E')$ with $V'\subseteq V$, $E'\subseteq E$, and every edge in $E'$ having its endpoints in $V'$.

A vertex-induced subgraph on a subset $S\subseteq V$ contains exactly the vertices in $S$ and every original edge with both endpoints in $S$.

A spanning subgraph retains all original vertices but may remove edges.

These constructions arise when considering a portion of a network, removing failed links or focusing on tasks satisfying a condition.

For example, if a worker becomes unavailable, the induced subgraph on remaining workers removes that worker and every edge incident on it. Removing only one failed communication link instead produces a spanning subgraph, provided all workers remain in the model.

Deleting vertices and deleting edges are different operations and can have different effects on connectivity.

### 4.8.5 Bipartite graphs and compatibility

A graph is **bipartite** if its vertices can be partitioned into two sets $U$ and $W$ such that every edge connects a vertex in one set to a vertex in the other.

For a job-worker compatibility problem, one part contains jobs and the other workers.

```text
 Jobs                  Workers

 j1 ------------------- w1
                      /
 j2 -----------------+-- w2

 j3 ------------------- w3
```

*Figure 4.7 — A bipartite compatibility graph. Job 2 has two compatible workers; jobs 1 and 3 each have only one.*

The corresponding compatibility table between the two vertex groups is:

| Job | $w_1$ | $w_2$ | $w_3$ |
|---|---:|---:|---:|
| $j_1$ | 1 | 0 | 0 |
| $j_2$ | 1 | 1 | 0 |
| $j_3$ | 0 | 0 | 1 |

The 1s specify compatibility. A feasible assignment of distinct workers to all jobs is $j_1\mapsto w_1$, $j_2\mapsto w_2$, $j_3\mapsto w_3$.

A **matching** is a set of edges such that no vertex belongs to more than one selected edge. In this model, a matching represents assignments where each job and each worker can participate at most once.

An assignment of multiple jobs per worker is not an ordinary matching on the original graph. We would need capacity constraints, duplicated worker-slot vertices or a richer formulation.

Importantly, a graph with at least one compatible worker for every job need not have a matching covering every job. Two jobs might both be compatible only with the same single worker. This is a structural limitation that simple job counts do not capture.

The maximum matching and minimum-cost assignment problems will receive more detailed treatment in Volume II.


## 4.9 Walks, paths, cycles and connectivity

### 4.9.1 Following edges

A graph tells us which vertices are adjacent. A **walk** describes moving through successive adjacent vertices. Formally, a walk of length $k$ is a sequence

$$
(v_0,v_1,\ldots,v_k)
$$

in which each successive pair is joined by an edge. For a directed graph, the edges must be followed in their indicated direction.

The length counts edges, not vertices. A walk consisting of one vertex has length zero.

For instance, in the undirected diamond network of Figure 4.4,

$$
(A,B,D,C,A,B)
$$

is a walk of length five. It visits some vertices repeatedly.

A **trail** is a walk with no repeated edges. A **simple path**, which we will usually call a path, is a walk with no repeated vertices.

The distinctions preserve information about how a graph is traversed. Every path is a trail, and every trail is a walk, but the reverse implications do not generally hold.

In the same diamond network,

$$
(A,B,D,C)
$$

is a path of length three.

The sequence $(A,D)$ is not a walk in that graph because there is no edge directly connecting those vertices.

In an undirected graph we may reverse any walk to obtain another valid walk. This need not be possible in a directed graph.

### 4.9.2 Cycles

A **cycle** in a simple graph is a closed walk of positive length whose vertices are distinct except that its first and last vertices coincide. In the undirected case we additionally require at least three edges, so simply traversing a single edge forward and backward is not a cycle. In a simple directed graph, two opposite directed edges can form a cycle of length two.

The walk

$$
(A,B,D,C,A)
$$

is a cycle in the undirected diamond network.

Cycles have different interpretations across applications.

In a communication network they may provide redundant routes. In a strict precedence relation, a directed cycle represents circular waiting: each task on the cycle must precede another, eventually requiring a task to precede itself.

In a state-transition model, cycles may represent periodic behavior or return to a previous state.

Thus the existence of a cycle is not inherently desirable or undesirable. Its significance is determined by the model's edge semantics.

### 4.9.3 Reachability and distance

Vertex $v$ is **reachable** from vertex $u$ if a walk from $u$ to $v$ exists. Equivalently, a path exists: whenever a walk repeats a vertex, the portion starting and ending at that repeated vertex can be removed, producing a shorter walk with the same endpoints. Repetition of this removal eventually produces a path.

Every vertex is reachable from itself via the length-zero walk.

Let $d_G(u,v)$ denote the minimum number of edges in any path from $u$ to $v$, when such a path exists. If $v$ is unreachable from $u$, we use the extended-value convention $d_G(u,v)=\infty$ to indicate no finite path.

This is the **unweighted shortest-path distance**.

In an undirected graph, finite distance is symmetric:

$$
d_G(u,v)=d_G(v,u).
$$

For a connected undirected graph, the shortest-path distance also satisfies the triangle inequality:

$$
d_G(u,w)\leq d_G(u,v)+d_G(v,w).
\tag{4.19}
$$

To see this, concatenate a shortest path from $u$ to $v$ and one from $v$ to $w$. The concatenation is a walk with length equal to the sum on the right-hand side. Removing repeated-vertex portions gives a path no longer than that walk. The shortest path cannot be longer than this resulting path.

This relates the notion of distance from Chapter 3 to the structure of a discrete network.

For a directed graph, distance need not be symmetric, since the reverse path may be longer or nonexistent.

### 4.9.4 Connectivity in undirected graphs

A nonempty undirected graph is **connected** if every vertex is reachable from every other vertex.

Consider the network

```text
   A ----- B          E ----- F
   |       |
   C ----- D               G
```

*Figure 4.8 — A disconnected undirected network with three connected components.*

The vertices $A,B,C,D$ form one connected component; $E,F$ form a second; the isolated vertex $G$ forms a third.

A **connected component** is a maximal connected vertex group, together with the induced subgraph on those vertices. Maximal means that no additional vertex of the original graph can be included while retaining connectivity within that group.

The components of a nonempty undirected graph form a partition of its vertices.

We can justify this using Chapter 2. Define a relation $u\sim v$ meaning that $v$ is reachable from $u$. In an undirected graph, this relation is reflexive, symmetric and transitive: reachability follows from length-zero walks, reversing walks and concatenating walks respectively. Hence it is an equivalence relation, and its equivalence classes partition the vertex set. The classes are precisely the vertex sets of the connected components.

This is a useful example of a result from elementary set and relation theory carrying over to graphs.

### 4.9.5 Connectivity in directed graphs

In directed graphs we distinguish several notions.

A digraph is **strongly connected** if every vertex is reachable from every other following directed edges. It is **weakly connected** if its underlying undirected graph is connected after directions are discarded.

Consider

```text
     A -----> B -----> C
```

*Figure 4.9 — A weakly connected directed graph that is not strongly connected.*

Ignoring directions, all three vertices form a connected chain. But there is no directed path from $C$ back to $A$, so the graph is not strongly connected.

The strongly connected components are the equivalence classes under mutual reachability. Define $u\sim v$ if $u$ can reach $v$ and $v$ can reach $u$. This relation is reflexive, symmetric and transitive for the same reasons as before, although directional reachability alone is not generally symmetric.

Compressing each strongly connected component into one vertex, with directed edges between components according to original intercomponent edges, gives a directed acyclic graph. Indeed, a directed cycle among distinct components would imply mutual reachability of their vertices, contradicting their being distinct components.

Such compression can reveal higher-level structure in software dependencies and directed networks. Efficient algorithms for computing strongly connected components exist, but their implementation is outside the core laboratory of this chapter.

### 4.9.6 Weighted distance and path objectives

For a weighted graph with additive edge costs, the cost of a path

$$
p=(v_0,v_1,\ldots,v_k)
$$

is defined by

$$
W(p)=\sum_{i=0}^{k-1}w(e_i),
\tag{4.20}
$$

where $e_i$ is the edge traversed between $v_i$ and $v_{i+1}$.

For Figure 4.6, the minimum-cost route from $A$ to $D$ is the route through $B$, with cost 5. Both displayed routes use two edges; an unweighted shortest-path algorithm cannot distinguish their costs.

If negative weights are permitted and walks may repeat vertices, a reachable negative-cost cycle on a route to the destination can make the cost arbitrarily low by repeating the cycle. Then the problem of finding a minimum-cost walk may have no finite optimum.

Thus a shortest-path problem must specify the allowed traversals and the weight properties. Weighted shortest-path algorithms such as Dijkstra's method require particular assumptions; its usual correctness guarantee uses nonnegative weights. We will treat network optimization algorithms systematically in Volume II.

## 4.10 Trees and directed acyclic graphs

### 4.10.1 Trees

A **tree** is a finite nonempty undirected graph that is connected and contains no cycles. An undirected graph with no cycles, possibly disconnected, is a **forest**.

```text
           A
          / \
         B   C
        / \   \
       D   E   F
```

*Figure 4.10 — A tree with six vertices. Every pair of vertices is connected, and there are no cycles.*

A tree may be **rooted** by choosing one vertex as its root. For every other vertex, the next vertex on the unique path toward the root is its parent. Its other neighbours, further from the root, are children.

A vertex with no children in a rooted tree is a leaf. The depth of a vertex is its distance in edges from the root. The height is the maximum of all depths.

If $A$ is the root in Figure 4.10, $B$ and $C$ are at depth one, and $D,E,F$ are at depth two. The tree's height is two.

A binary tree has at most two children per vertex. Despite the name, a binary tree need not be balanced; a chain in which each vertex has one child is also a binary tree. A tree of height $h$ with at most two children per vertex has at most $2^{h+1}-1$ vertices, as there can be no more than $2^k$ vertices at depth $k$.

Tree structures occur in search, hierarchical data, parse trees, file systems and decision representations.

### 4.10.2 Unique paths in trees

**Proposition 4.3.** In a tree, there is exactly one simple path between every pair of distinct vertices.

**Proof.** Existence follows from connectivity. Suppose two different simple paths join vertices $u$ and $v$. Starting at $u$, they agree up to some last vertex before diverging. Since both eventually reach $v$, they meet again. Choose the first subsequent meeting along one diverging segment with the other path. The corresponding two segments between the divergence point and meeting point share no other vertices and together form a cycle. This contradicts the absence of cycles. Hence the path must be unique. $\square$

A tree is therefore a minimally connected structure in the following sense: removing any edge disconnects it. Otherwise its two endpoints would still have another path between them, which, together with the removed edge, would form a cycle.

Adding an edge between two previously nonadjacent vertices of a tree produces a cycle, because an original path already joins them.

### 4.10.3 Counting edges in a tree

**Proposition 4.4.** A tree with $n$ vertices has exactly $n-1$ edges.

**Proof.** We use induction on $n\geq1$.

For $n=1$, the tree has no edges, agreeing with $n-1=0$.

Assume the result holds for every tree with $k$ vertices, and consider a tree with $k+1\geq2$ vertices. First, such a tree contains a vertex of degree one. Choose a longest simple path; it exists because the tree is finite. An endpoint cannot have a neighbour outside that path, since this would extend it. Nor can the endpoint have a neighbour on the path other than the adjacent vertex on the path, because that would create a cycle. Hence the endpoint has degree one.

Remove this endpoint and its unique incident edge. The remaining graph has $k$ vertices, contains no cycles and stays connected: a path between retained vertices could not require a degree-one vertex as an intermediate vertex.

The remaining graph is a tree and therefore has $k-1$ edges by the inductive hypothesis. Restoring the removed edge gives $k$ edges in the original graph.

Thus a tree of $k+1$ vertices has $(k+1)-1$ edges. The result follows by induction. $\square$

For a forest with $n$ vertices and $c$ connected components, applying the tree result to each component yields

$$
|E|=n-c.
\tag{4.21}
$$

### 4.10.4 Spanning trees

A **spanning tree** of a connected undirected graph is a subgraph that includes every vertex and is itself a tree.

Consider a graph containing a cycle. Removing one edge of that cycle does not disconnect it, because the remaining edges around the cycle still connect the endpoints. Repeat until no cycles remain. Since the graph has finitely many edges, the process terminates with a connected acyclic graph spanning the original vertices.

Every finite nonempty connected undirected graph therefore has a spanning tree.

This fact does not mean that all spanning trees have the same total cost. A **minimum spanning tree** problem assigns weights to edges and asks for a spanning tree of minimum total selected edge weight. It is a different problem from finding a shortest path between two given vertices.

For example, a minimum-cost network connecting all sites may not minimize travel distance between every pair of sites. The two objectives have different mathematical meanings.

### 4.10.5 Directed acyclic graphs

A **directed acyclic graph**, abbreviated DAG, is a directed graph containing no directed cycle.

DAGs are essential for representing dependencies because they permit precedence relationships without circular requirements.

Consider six tasks, each representing one stage of an illustrative processing workflow:

| Task | Meaning |
|---|---|
| Read | Obtain the input |
| Parse | Parse the data |
| Validate | Validate input requirements |
| Encode | Construct the execution input |
| Serve | Execute the main operation |
| Log | Record parsing metadata |

Let the edges be

$$
\begin{aligned}
E=\{& (\text{Read},\text{Parse}),\ (\text{Read},\text{Validate}),\\
     &(\text{Parse},\text{Encode}),\ (\text{Validate},\text{Encode}),\\
     &(\text{Encode},\text{Serve}),\ (\text{Parse},\text{Log})\}.
\end{aligned}
$$

```text
                   Read
                  /    \
                 v      v
              Parse   Validate
                | \    /
                v  v  v
               Log Encode
                       |
                       v
                     Serve
```

*Figure 4.11 — A dependency DAG. Each arrow points from a prerequisite task to a dependent. Encode must wait for both Parse and Validate.*

Parse and Validate have no ordering constraint between themselves. Once Read completes, they may execute concurrently if resources permit.

The graph does not specify how long tasks take or how many workers are available. Those attributes are necessary for predicting a complete schedule.

### 4.10.6 Topological ordering

A **topological ordering** of the vertices of a directed graph is a sequence containing each vertex exactly once, such that for every directed edge $(u,v)$, vertex $u$ occurs before $v$.

For the workflow above, one valid order is

$$
(\text{Read},\text{Parse},\text{Validate},
\text{Log},\text{Encode},\text{Serve}).
$$

Another is

$$
(\text{Read},\text{Validate},\text{Parse},
\text{Encode},\text{Serve},\text{Log}).
$$

Both satisfy all directed edges.

**Proposition 4.5.** A finite directed graph admits a topological ordering if and only if it is acyclic.

**Proof.** First suppose a topological order exists. A directed cycle would require a succession of strictly increasing vertex positions ending at its starting vertex. That is impossible. Hence the graph must be acyclic.

Conversely, suppose the graph is a DAG. If it is empty, the empty ordering works. Every nonempty finite DAG has a vertex with in-degree zero: otherwise, starting at any vertex and repeatedly choosing a predecessor must eventually repeat a vertex, since there are finitely many. That repetition gives a directed cycle, a contradiction.

Choose a vertex of in-degree zero and place it first. Remove it and its outgoing edges. The remaining digraph is still acyclic. Repeat on the remaining vertices until no vertices remain.

Whenever a vertex is selected, all its original predecessors have either been removed already or did not exist. Consequently every edge points from an earlier to a later vertex in the resulting ordering. This is a topological ordering. $\square$

This proof provides an algorithm directly: repeatedly remove a source vertex.

The existence of a topological order guarantees that strict dependencies can be respected as an order relation, but does not establish that the resulting execution satisfies a deadline or an energy objective.

### 4.10.7 Counting legal execution orders

A DAG can have multiple topological orderings. The number depends on the constraints.

Suppose three tasks satisfy $A\to C$ and $B\to C$ with no edge between $A$ and $B$. Then $C$ must be last, and the first two tasks may occur in either order. There are exactly two topological orders.

If no edges are present among $n$ vertices, every permutation is a topological ordering, giving $n!$. If the graph is a chain linking all vertices in one direction, only one ordering exists.

For the six-task workflow of Figure 4.11, the answer is not simply the factorial of the number of available source vertices. Which tasks become available depends on the earlier selections.

One recurrence counts orders by the set $S$ of tasks already completed. Let $A(S)$ be the set of uncompleted tasks whose predecessors all belong to $S$. Then

$$
C(S)=
\begin{cases}
1,&S=V,\\
\displaystyle\sum_{v\in A(S)}C(S\cup\{v\}),&S\ne V.
\end{cases}
\tag{4.22}
$$

The terminal value 1 counts the unique empty continuation. Different available next tasks produce disjoint groups of full orders.

The total count from a fresh workflow is $C(\varnothing)$. This recurrence can reuse results for repeated subsets of completed vertices, thereby avoiding repeated exploration of identical subproblems. However, the subset-state space can still be exponential in the number of tasks.

Implementing this recurrence is a useful exercise in combinatorics and prepares for the dynamic programming developed later.

## 4.11 Computational representations of graphs

A mathematical graph can be stored in several ways. The correct choice depends on graph size, sparsity and the operations we perform.

### 4.11.1 Edge lists

An edge list records the edges directly.

For the undirected diamond,

```text
vertices = [A, B, C, D]
edges    = [(A,B), (A,C), (B,D), (C,D)]
```

We list each undirected edge once, with its orientation in the record having no mathematical significance.

An edge list is compact and natural for importing network data or processing edges sequentially. It requires a separate vertex list, because isolated vertices do not appear in any edge record.

Checking whether a particular vertex has a particular neighbour may require scanning the edges if no index has been built.

### 4.11.2 Adjacency lists

An adjacency-list representation stores the neighbours of each vertex.

```text
A: B, C
B: A, D
C: A, D
D: B, C
```

For an undirected graph, each edge appears in two adjacency lists. For a directed graph we ordinarily store the outgoing neighbours of each vertex, possibly supplemented with incoming neighbours.

For $n=|V|$ and $m=|E|$, the asymptotic storage of a basic adjacency-list representation is $O(n+m)$, counting vertex records and edge entries.

This is useful when a graph is sparse, meaning it has relatively few edges compared with the maximum possible number of edges for its vertex set.

The time needed to inspect every outgoing edge of a vertex is proportional to its out-degree (for an ordinary adjacency list). Membership lookup performance depends on whether the neighbours are stored as a list, a hash set or another structure.

### 4.11.3 Adjacency matrices

Fix an ordering $v_1,\ldots,v_n$ of the vertices. The **adjacency matrix** $A$ of a finite simple graph is defined by

$$
A_{ij}=
\begin{cases}
1,&v_i\text{ has an edge to }v_j,\\
0,&\text{otherwise}.
\end{cases}
$$

For an undirected graph, every undirected edge contributes a 1 to each of the two symmetric cells.

For the diamond network, using order $(A,B,C,D)$, the matrix is

$$
A=\begin{pmatrix}
0&1&1&0\\
1&0&0&1\\
1&0&0&1\\
0&1&1&0
\end{pmatrix}.
$$

The matrix is symmetric because adjacency is symmetric, and the diagonal entries are zero because the graph has no self-loops.

For a directed graph, adjacency matrices need not be symmetric. The sum of row $i$ gives its vertex's out-degree, and the sum of column $j$ gives its vertex's in-degree.

A dense adjacency matrix uses $O(n^2)$ entries even if the graph has very few edges. It provides direct access to the adjacency status of any vertex pair when their indices are known.

For weighted graphs, storing a weight in each present-edge cell can be useful. A distinct representation for missing edges is necessary if zero is a valid weight.

### 4.11.4 Matrices and counting walks

We have not yet developed matrix algebra, but a simple use of matrix multiplication reveals why graph theory and linear algebra are closely connected.

For square matrices $A$ and $B$, their product is defined entrywise by

$$
(AB)_{ij}=\sum_{r=1}^{n}A_{ir}B_{rj}.
$$

We will explain its general meaning and properties in Chapter 6.

If $A$ is a graph's adjacency matrix, then

$$
(A^2)_{ij}=\sum_{r=1}^n A_{ir}A_{rj}.
$$

The product $A_{ir}A_{rj}$ equals 1 exactly when there is an edge from $v_i$ to $v_r$ and from $v_r$ to $v_j$. Therefore $(A^2)_{ij}$ counts length-two walks.

For the diamond,

$$
A^2=\begin{pmatrix}
2&0&0&2\\
0&2&2&0\\
0&2&2&0\\
2&0&0&2
\end{pmatrix}.
$$

The entry in the first row and fourth column is 2, representing walks $A,B,D$ and $A,C,D$.

The entry in the first row and first column is also 2: there are walks $A,B,A$ and $A,C,A$. These closed walks are not simple cycles.

**Proposition 4.6.** For a finite simple graph with adjacency matrix $A$, the entry $(A^k)_{ij}$ counts the walks of length $k$ from $v_i$ to $v_j$.

**Proof.** For $k=0$, $A^0$ is the identity matrix, which has diagonal entries 1 and all other entries 0. There is exactly one length-zero walk from every vertex to itself and none to any other vertex.

Assume the result holds for length $k$. Any length-$(k+1)$ walk from $v_i$ to $v_j$ consists of a length-$k$ walk from $v_i$ to some $v_r$, followed by an edge from $v_r$ to $v_j$. Each such walk has a uniquely determined penultimate vertex $v_r$. Counting and summing gives

$$
\sum_{r=1}^n(A^k)_{ir}A_{rj}
=(A^k A)_{ij}=(A^{k+1})_{ij}.
$$

The result follows by induction. $\square$

An important qualification: matrix powers count walks, not necessarily simple paths. Repeated visits are allowed. In a DAG, however, a directed walk cannot repeat a vertex because that would entail a directed cycle.

This is one of the first examples in the series where numerical algebra describes a discrete network's combinatorial structure.

### 4.11.5 Representation trade-offs

| Representation | Storage | Strength | Limitation |
|---|---|---|---|
| Edge list | $O(n+m)$ including vertex records | Simple import and sequential edge processing | Neighbour lookup may require scanning |
| Adjacency list | $O(n+m)$ | Efficient neighbour iteration in sparse networks | Adjacency lookup depends on container |
| Dense adjacency matrix | $O(n^2)$ | Direct pair lookup and matrix operations | Can waste space for sparse graphs |

The mathematical graph remains the same even when its computational storage changes. As in Chapter 3, distinguish the object from its implementation.

An adjacency-list graph naturally supports exploration of neighbours. A matrix representation supports a different set of operations and may be useful when applying linear algebra or processing many related queries.

## 4.12 Traversal, dependency analysis and a graph library

This laboratory will build a small graph library using Python's standard library. We will use it for two tasks: exploring connectivity and analyzing a directed workflow.

The goal is not production-quality graph infrastructure. It is to translate definitions into usable software and establish why the algorithms work. The network and task durations are synthetic teaching examples.

### 4.12.1 Breadth-first search

**Breadth-first search** (BFS) explores vertices in order of their minimum unweighted distance from a chosen source.

It uses a first-in, first-out queue. Start by marking the source as discovered and putting it in the queue. Repeatedly remove the oldest queued vertex, and for each undiscovered neighbour, mark it, record its distance and parent, and append it to the queue.

Consider the undirected graph with edges

$$
\{A,B\},\{A,C\},\{B,D\},\{C,D\},\{D,E\}.
$$

Starting at $A$, visit neighbours in alphabetical order.

| Removed vertex | Newly discovered | Queue after processing |
|---|---|---|
| — | $A$ | $[A]$ |
| $A$ | $B,C$ | $[B,C]$ |
| $B$ | $D$ | $[C,D]$ |
| $C$ | None | $[D]$ |
| $D$ | $E$ | $[E]$ |
| $E$ | None | Empty |

The discovered distances are $d(A)=0$, $d(B)=d(C)=1$, $d(D)=2$, $d(E)=3$.

The parent of $D$ is $B$ in this traversal, even though the alternative path via $C$ has the same length. The precise returned path depends on neighbour ordering, but its minimal length does not.

Why does BFS compute shortest-path distances? The queue processes distance levels in nondecreasing order. The source is at distance zero, and discovering a neighbour of a vertex recorded at distance $k$ creates a walk of length $k+1$.

Inductively, suppose all vertices at true distance at most $k$ are discovered with correct distances before processing completes for level $k$. Every vertex at true distance $k+1$ has a shortest path whose penultimate vertex lies at true distance $k$. When that penultimate vertex is processed, the target must be discovered, if it was not already. Any earlier recorded distance could not be less than its true distance because recorded distances describe actual walks. Thus level $k+1$ receives correct distances. The queue ordering ensures no later level is processed before the current level finishes. The argument starts at the source and applies to all reachable levels.

Unreachable vertices are never discovered: every discovery extends a walk from the source.

### 4.12.2 Depth-first search

**Depth-first search** (DFS) follows an available branch as far as possible before backtracking to another branch.

A recursive implementation marks the current vertex, then recursively visits each undiscovered neighbour. An iterative implementation can simulate that behavior by maintaining a stack of active iterators or frames.

DFS is useful for exploring nested structure and detecting certain kinds of cycles. Unlike BFS, it does not generally discover vertices in order of shortest-path distance.

The order of traversal depends on how adjacent vertices are ordered; reachability does not.

### 4.12.3 Implement the graph data structure

The following class represents a finite simple directed or undirected graph using a dictionary of adjacency sets. We use string identifiers, reject self-loops and require endpoints to be declared. Inserting an existing edge is idempotent.

The graph is mutable while being constructed but is assumed not to be mutated during traversals. The public methods return ordinary result values rather than exposing the internal adjacency sets.

```python
from collections import deque


class Graph:
    def __init__(self, vertices=(), *, directed=False):
        self.directed = directed
        self._adj = {}
        for vertex in vertices:
            self.add_vertex(vertex)

    def add_vertex(self, vertex):
        if not isinstance(vertex, str):
            raise TypeError("Use string vertex identifiers")
        self._adj.setdefault(vertex, set())

    def add_edge(self, u, v):
        if u not in self._adj or v not in self._adj:
            raise KeyError("Both endpoints must exist")
        if u == v:
            raise ValueError("Self-loops are not supported")
        self._adj[u].add(v)
        if not self.directed:
            self._adj[v].add(u)

    def vertices(self):
        return sorted(self._adj)

    def neighbors(self, vertex):
        return sorted(self._adj[vertex])

    def edge_count(self):
        entries = sum(len(adj) for adj in self._adj.values())
        return entries if self.directed else entries // 2

    def _require_source(self, source):
        if source not in self._adj:
            raise KeyError(source)

    def bfs(self, source):
        self._require_source(source)
        distance = {source: 0}
        parent = {source: None}
        order = []
        queue = deque([source])

        while queue:
            u = queue.popleft()
            order.append(u)
            for v in self.neighbors(u):
                if v not in distance:
                    distance[v] = distance[u] + 1
                    parent[v] = u
                    queue.append(v)

        return order, distance, parent

    def shortest_path(self, source, target):
        self._require_source(target)
        _, distance, parent = self.bfs(source)
        if target not in distance:
            return None

        path = []
        vertex = target

        while vertex is not None:
            path.append(vertex)
            vertex = parent[vertex]

        return list(reversed(path))

    def dfs(self, source):
        self._require_source(source)
        seen = {source}
        order = [source]
        stack = [iter(self.neighbors(source))]

        while stack:
            try:
                v = next(stack[-1])
            except StopIteration:
                stack.pop()
                continue

            if v not in seen:
                seen.add(v)
                order.append(v)
                stack.append(iter(self.neighbors(v)))

        return order

    def connected_components(self):
        if self.directed:
            raise ValueError("This method requires an undirected graph")

        unseen = set(self._adj)
        components = []
        for source in self.vertices():
            if source in unseen:
                order, _, _ = self.bfs(source)
                component = set(order)
                components.append(component)
                unseen.difference_update(component)

        return components

    def topological_order(self):
        if not self.directed:
            raise ValueError("Topological order requires a directed graph")

        indegree = {u: 0 for u in self._adj}
        for neighbors in self._adj.values():
            for v in neighbors:
                indegree[v] += 1

        queue = deque(u for u in self.vertices() if indegree[u] == 0)
        order = []
        while queue:
            u = queue.popleft()
            order.append(u)

            for v in self.neighbors(u):
                indegree[v] -= 1
                if indegree[v] == 0:
                    queue.append(v)

        if len(order) != len(self._adj):
            raise ValueError("Graph contains a directed cycle")

        return order

    def count_paths(self, source, target):
        self._require_source(source)
        self._require_source(target)
        order = self.topological_order()
        count = {u: 0 for u in self._adj}
        count[source] = 1

        for u in order:
            for v in self.neighbors(u):
                count[v] += count[u]

        return count[target]

    def adjacency_matrix(self):
        vertices = self.vertices()
        index = {v: i for i, v in enumerate(vertices)}
        n = len(vertices)
        matrix = [[0] * n for _ in range(n)]
        for u in vertices:
            for v in self._adj[u]:
                matrix[index[u]][index[v]] = 1
        return vertices, matrix
```

There are several design decisions worth understanding.

**Adjacency sets.** A set of neighbours naturally prevents duplicate edges. For an undirected edge, we insert both directions. The number of adjacency entries is therefore twice the edge count, consistent with the handshaking lemma.

**Discovery state.** BFS marks a vertex when it is placed in the queue, not when it is removed. This guarantees that each reachable vertex is queued once even when multiple earlier vertices lead to it. It also fixes the recorded parent at first discovery.

**DFS stack.** Each frame holds an iterator for the remaining neighbours of the active vertex. DFS discovers a vertex, follows its first unexplored neighbour, and resumes the earlier iterator during backtracking. This reconstructs recursive exploration without relying on Python's recursion depth.

**Topological ordering.** The in-degree dictionary stores the number of incoming edges from vertices not yet removed. Once a count becomes zero, that vertex has no remaining prerequisites. Every vertex enters the queue at most once. If the queue empties before every vertex is processed, the remaining graph has no source and therefore contains a directed cycle.

**Path counting.** This method requires a DAG. We start with one empty path from the source to itself and zero contributions everywhere else. Processing vertices in topological order ensures that when a vertex is reached in the loop, the counts from all of its predecessors have already been propagated. Extending every source-to-$u$ path by the edge $u\to v$ contributes exactly that many paths to $v$. Every nonempty directed path has exactly one final edge, so no path is counted twice. The source cannot have a reachable predecessor in a DAG; its initial count of one is therefore correct even if the vertex has incoming edges from unreachable vertices.

The class deliberately does not support weighted shortest paths, parallel edges, graph deletion or strong-component computation yet. Adding those capabilities involves changing the representation or adding algorithms with separate correctness requirements.

### 4.12.4 Explore connectivity

Append this example to the class definition:

```python
g = Graph(["A", "B", "C", "D", "E", "F"])
for edge in [
    ("A", "B"), ("A", "C"), ("B", "D"),
    ("C", "D"), ("D", "E"),
]:
    g.add_edge(*edge)

order, distance, parent = g.bfs("A")
print("BFS:", order)
print("Distance:", distance)
print("DFS:", g.dfs("A"))
print("Shortest A to E:", g.shortest_path("A", "E"))
print("Shortest A to F:", g.shortest_path("A", "F"))
print("Components:", [sorted(c) for c in g.connected_components()])
```

Expected output:

```text
BFS: ['A', 'B', 'C', 'D', 'E']
Distance: {'A': 0, 'B': 1, 'C': 1, 'D': 2, 'E': 3}
DFS: ['A', 'B', 'D', 'C', 'E']
Shortest A to E: ['A', 'B', 'D', 'E']
Shortest A to F: None
Components: [['A', 'B', 'C', 'D', 'E'], ['F']]
```

The isolated vertex $F$ is retained even though it never appears as an edge endpoint. It forms a connected component on its own.

The shortest path from a vertex to itself is a one-vertex sequence, corresponding to a path with zero edges. An unreachable target returns `None`, rather than returning an empty path that could be confused with another result.

### 4.12.5 Analyze a dependency workflow

Build the DAG of Figure 4.11:

```python
workflow = Graph(
    ["Read", "Parse", "Validate", "Encode", "Serve", "Log"],
    directed=True,
)
for edge in [
    ("Read", "Parse"), ("Read", "Validate"),
    ("Parse", "Encode"), ("Validate", "Encode"),
    ("Encode", "Serve"), ("Parse", "Log"),
]:
    workflow.add_edge(*edge)

print("Topological order:", workflow.topological_order())
print("Paths from Read to Serve:", workflow.count_paths("Read", "Serve"))
```

Expected output for our identifier-sorted neighbour policy:

```text
Topological order: ['Read', 'Parse', 'Validate', 'Log', 'Encode', 'Serve']
Paths from Read to Serve: 2
```

The two paths to Serve are Read–Parse–Encode–Serve and Read–Validate–Encode–Serve.

A path through a dependency graph is not equivalent to a complete executable schedule. Encode requires both Parse and Validate, so selecting just one of these paths would not satisfy the full dependency specification. Path counts describe graph structure, while scheduling requires honoring every prerequisite.

### 4.12.6 Earliest start times and critical paths

Suppose each task $v$ has a positive duration $d(v)$, measured in milliseconds. Assume tasks start no earlier than time zero, obey finish-to-start precedence constraints and have unlimited parallel processing resources. There are no communication delays, resource contention or preemption constraints other than the graph.

Let $S(v)$ be the earliest start time and $F(v)$ the earliest finish time. For a source vertex,

$$
S(v)=0.
$$

For a vertex with predecessors $\operatorname{Pred}(v)$,

$$
S(v)=\max_{u\in\operatorname{Pred}(v)}F(u),
\qquad
F(v)=S(v)+d(v).
\tag{4.23}
$$

The maximum appears because every prerequisite must finish before the task begins.

Use these illustrative durations:

| Task | Duration (ms) | Earliest start (ms) | Earliest finish (ms) |
|---|---:|---:|---:|
| Read | 2 | 0 | 2 |
| Parse | 3 | 2 | 5 |
| Validate | 4 | 2 | 6 |
| Log | 2 | 5 | 7 |
| Encode | 5 | 6 | 11 |
| Serve | 1 | 11 | 12 |

The completion time of the full workflow is 12 ms under the stated assumptions.

```text
            0   2   4   6   8   10  12
            |---|---|---|---|---|---|
Read        ====
Parse           ======
Validate        ========
Log                   ====
Encode                  ==========
Serve                             ==
```

*Figure 4.12 — Earliest-start schedule under unlimited parallel resources. Encode cannot begin until Validate finishes at time 6.*

The path Read–Validate–Encode–Serve has duration $2+4+5+1=12$ ms. It is a **critical path**, a maximum-duration path through the DAG under the specified vertex durations.

Every feasible schedule respecting the graph requires at least this much time, because tasks along this path must occur sequentially. Our earliest-start construction achieves that lower bound under unlimited parallel resources.

More generally, by induction along a topological order, the earliest finish time of each vertex equals the maximum total duration of a directed path ending at it, counting the duration of the destination and of the path's preceding vertices. The workflow makespan, defined as the largest finish time across all tasks, is consequently the longest such path duration.

If only one worker is available, the six task durations sum to 17 ms, and assuming the worker can execute any task without additional overhead, a topological order provides a feasible sequential schedule of that duration. The 12 ms critical-path lower bound is then not attainable.

The graph supplies precedence constraints; worker capacity adds another constraint. Their interaction is a scheduling and optimization problem rather than graph traversal alone.

The following implementation computes the earliest possible schedule using our DAG representation:

```python
def earliest_schedule(graph, duration):
    order = graph.topological_order()
    if set(duration) != set(order):
        raise ValueError("Provide exactly one duration per vertex")
    if any(type(t) is not int or t <= 0 for t in duration.values()):
        raise ValueError("Durations must be positive integers")

    start = {v: 0 for v in order}
    finish = {}

    for u in order:
        finish[u] = start[u] + duration[u]
        for v in graph.neighbors(u):
            start[v] = max(start[v], finish[u])

    makespan = max(finish.values(), default=0)
    return start, finish, makespan


duration = {
    "Read": 2, "Parse": 3, "Validate": 4,
    "Encode": 5, "Serve": 1, "Log": 2,
}
start, finish, makespan = earliest_schedule(workflow, duration)
print("Makespan:", makespan)
print("Encode starts:", start["Encode"])
```

Expected output:

```text
Makespan: 12
Encode starts: 6
```

The function propagates finish times along outgoing edges, retaining the maximum contribution at every dependent vertex. The topological order guarantees all predecessor contributions have arrived before that vertex is processed.

The code permits only positive integer durations. The mathematical recurrence can be extended to nonnegative real durations, but allowing those inputs in the implementation would require reconsidering its validation and numerical representation.

### 4.12.7 Verify the library

The following tests check the mathematical properties of the example graphs as well as boundary cases.

```python
def test_graph_library():
    assert g.edge_count() == 5
    assert sum(len(g.neighbors(v)) for v in g.vertices()) == 10

    order, distance, parent = g.bfs("A")
    assert order == ["A", "B", "C", "D", "E"]
    assert distance == {"A": 0, "B": 1, "C": 1, "D": 2, "E": 3}
    assert set(g.dfs("A")) == set(distance)
    assert parent["A"] is None
    for v, p in parent.items():
        if p is not None:
            assert v in g.neighbors(p)
            assert distance[v] == distance[p] + 1

    assert g.shortest_path("A", "E") == ["A", "B", "D", "E"]
    assert g.shortest_path("A", "A") == ["A"]
    assert g.shortest_path("A", "F") is None
    assert {frozenset(c) for c in g.connected_components()} == {
        frozenset({"A", "B", "C", "D", "E"}),
        frozenset({"F"}),
    }

    nodes, matrix = g.adjacency_matrix()
    assert len(nodes) == 6
    assert sum(map(sum, matrix)) == 2 * g.edge_count()
    assert all(
        matrix[i][j] == matrix[j][i]
        for i in range(len(nodes))
        for j in range(len(nodes))
    )

    order = workflow.topological_order()
    position = {v: i for i, v in enumerate(order)}
    assert set(order) == set(workflow.vertices())
    assert len(order) == len(position)
    assert all(
        position[u] < position[v]
        for u in workflow.vertices()
        for v in workflow.neighbors(u)
    )
    assert workflow.count_paths("Read", "Serve") == 2
    assert workflow.count_paths("Read", "Read") == 1
    assert workflow.count_paths("Serve", "Read") == 0

    start, finish, makespan = earliest_schedule(workflow, duration)
    assert makespan == 12
    assert start["Encode"] == 6
    assert all(
        start[v] >= finish[u]
        for u in workflow.vertices()
        for v in workflow.neighbors(u)
    )

    cyclic = Graph(["x", "y"], directed=True)
    cyclic.add_edge("x", "y")
    cyclic.add_edge("y", "x")
    try:
        cyclic.topological_order()
    except ValueError:
        pass
    else:
        raise AssertionError("Cycle was not detected")

    assert Graph().connected_components() == []
    assert Graph(directed=True).topological_order() == []
    assert earliest_schedule(Graph(directed=True), {}) == ({}, {}, 0)

    edge_graph = Graph(["a", "b"])
    edge_graph.add_edge("a", "b")
    edge_graph.add_edge("b", "a")
    assert edge_graph.edge_count() == 1

    try:
        edge_graph.add_edge("a", "a")
    except ValueError:
        pass
    else:
        raise AssertionError("Self-loop accepted")


test_graph_library()
```

Passing the tests establishes the specific assertions for these graphs, not the correctness of every implementation on every graph. The proofs and invariants earlier in the chapter justify the algorithms at a mathematical level, subject to the code correctly implementing their assumptions.

### 4.12.8 Algorithmic costs

Let $n=|V|$ and $m=|E|$.

With adjacency lists in a fixed iteration order, BFS and DFS visit each reachable vertex and inspect its outgoing adjacency entries once. Their worst-case time complexity is $O(n+m)$, under a model where vertex lookup and basic queue or stack operations have constant amortized or expected costs as appropriate.

The same graph-theoretic operation count applies to connected-component enumeration, topological ordering, and the DAG path-counting recurrence. For path counting, the cost of arbitrary-precision integer additions can grow with the sizes of the counts.

Our particular implementation sorts neighbours when they are requested, to produce reproducible alphabetical traversal order. This contributes additional sorting work, up to

$$
O\left(n\log(n+1)+\sum_{v\in V}
\deg^+(v)\log(\deg^+(v)+1)\right)
$$

for algorithms that sort the vertex set and each relevant neighbour group once, using out-degrees for directed graphs and ordinary degrees for undirected ones. A coarser upper bound on total time is $O((n+m)\log(n+1))$ for single traversals and order computations, ignoring big-integer arithmetic and assuming ordinary expected-cost hash lookups. The path-counting and scheduling routines make a constant number of such passes.

The stored adjacency sets use $O(n+m)$ graph entries. The result and traversal bookkeeping generally require $O(n)$ vertex records. DFS's active neighbour iterators also retain sorted lists, whose total size may be $O(n+m)$ in the worst case. A version using already ordered adjacency lists can avoid rebuilding them on each traversal.

The dense adjacency matrix allocates $O(n^2)$ entries. It is a different representation, not an additional requirement of BFS or DFS.

### 4.12.9 Laboratory tasks

1. Add an undirected edge connecting the isolated vertex $F$ to $C$. Predict the new connected components and shortest path from $A$ to $F$, then verify them.
2. Add an edge Serve $\to$ Read to the workflow. Predict the behavior of topological ordering and explain why.
3. Implement a weak-component method for directed graphs by constructing the underlying undirected graph and then reusing the undirected component routine. Explain why that is not a strong-component method.
4. Implement the recurrence in Equation (4.22) to count topological orders using memoization on a set of completed vertices. Compare it with enumeration of all vertex permutations for the six-task workflow.
5. Add positive edge weights to the graph representation. Demonstrate why ordinary BFS does not solve weighted shortest-path problems in general. Do not alter BFS's correctness claim: introduce a separate weighted-path specification and method.
6. Change task durations and identify which vertices belong to at least one critical path. Extend the earliest-time calculation to reconstruct one maximum-duration path.
7. Extend the dependency model with two identical workers. Formulate the additional scheduling constraints, compare a selected topological execution order against the critical-path lower bound, and determine whether that bound is attainable for the original workflow.
8. Create small random finite simple graphs and compare graph connectivity against a separate adjacency-matrix reachability method. State the input limits under which you perform exhaustive checks.

## 4.13 From discrete structures to mathematical optimization

The mathematics developed in this chapter provides tools for describing discrete decision problems. We now connect those tools to the language of optimization introduced in Chapter 1.

### 4.13.1 A network assignment model

Let $J$ be a finite set of jobs, $W$ a finite set of workers and $R\subseteq J\times W$ the compatibility relation.

For each pair $(j,w)$, define a binary decision variable

$$
x_{jw}=\begin{cases}
1,&\text{if job }j\text{ is assigned to worker }w,\\
0,&\text{otherwise}.
\end{cases}
$$

Each job must be assigned to exactly one worker:

$$
\sum_{w\in W}x_{jw}=1,
\qquad\forall j\in J.
$$

Incompatible assignments are prohibited:

$$
x_{jw}=0,
\qquad\forall (j,w)\notin R
\quad ((j,w)\in J\times W).
$$

If worker $w$ can process at most $c_w$ unit-size jobs, the capacity constraint is

$$
\sum_{j\in J}x_{jw}\leq c_w,
\qquad\forall w\in W.
$$

Suppose $a_{jw}$ denotes the cost of a permitted assignment. An additive objective can be formulated as

$$
\min_x\sum_{(j,w)\in R}a_{jw}x_{jw}.
$$

We have moved from a bipartite graph to a constrained mathematical optimization problem. The graph specifies which job-worker pairs are possible. The decision variables select edges, while the constraints and objective describe the assignment problem.

This small formulation uses binary variables, and belongs to the broad family of discrete optimization models. Later we will study when a linear programming relaxation suffices and when integer constraints require separate treatment.

### 4.13.2 A dependency-constrained scheduling model

Let a DAG $G=(V,E)$ specify tasks and their strict precedence dependencies. Each task $v$ has positive duration $d(v)$. Let $s_v\geq0$ be its chosen start time.

Every edge $(u,v)$ implies

$$
s_v\geq s_u+d(u).
\tag{4.24}
$$

The makespan variable $T$ must satisfy

$$
T\geq s_v+d(v),
\qquad\forall v\in V.
$$

Minimizing $T$ gives the earliest finishing workflow under unlimited processing resources and no other timing constraints, which our laboratory solves analytically using topological processing.

With a finite number of workers, we must also prevent simultaneous tasks from exceeding their resource capacity. If tasks require different worker types, compatibility introduces additional graph and assignment structure.

It is precisely the combination of these constraints that makes many practical scheduling problems challenging.

Your eventual mathematical scheduling model will not be merely a graph, an objective function or an algorithm. It will include all the relevant components, such as:

- the discrete objects and their attributes;
- the permitted relationships;
- the variables the decision-maker can choose;
- the constraints, including capacity and precedence;
- the objective used to compare feasible decisions.

This distinction will recur throughout Volume II. A graph does not decide the optimization objective, and an optimizer does not automatically infer the network's meaning.

## 4.14 Common mistakes and problem-solving habits

| Mistake | Consequence | Corrective question |
|---|---|---|
| Confusing ordered and unordered choices | Overcounting batches by permutation factors | Does rearranging the same items create a new outcome? |
| Assuming uniform choices at each stage | Counting incompatible combinations | How does each earlier decision restrict later options? |
| Treating identical resource units as labelled | Counting meaningless rearrangements | Which distinctions must the model preserve? |
| Forgetting overlaps when subtracting constraints | Removing shared invalid configurations twice | Are the prohibited sets disjoint? |
| Applying stars and bars with unhandled upper bounds | Including excessive allocations | What other constraints must be incorporated? |
| Ignoring the direction of edges | Reversing a dependency or permitted transition | What does an arrow mean? |
| Confusing paths with walks | Counting repeated vertices as simple paths | Are repeated visits permitted? |
| Treating reachability as connectivity in every direction | Misclassifying directed networks | Is mutual reachability required? |
| Treating a topological order as an optimal schedule | Ignoring durations and resource constraints | What objective and resource limits govern execution? |
| Treating an edge weight as automatically additive | Optimizing an incorrect network quantity | How does that particular attribute combine across edges? |
| Omitting isolated vertices | Losing disconnected entities | Is the vertex set specified independently of the edges? |
| Confusing decision-space size with algorithm complexity | Unnecessary exhaustive enumeration | Can structure remove or aggregate possibilities? |

A consistent problem-solving workflow follows.

First define a single object or outcome using the appropriate sets, ordered tuples or graph representation. Next specify the conditions for validity. Then identify symmetries, mutually exclusive cases and decompositions into smaller problems. Only after that should you choose a counting formula or graph algorithm.

## Chapter summary

Combinatorics provides rigorous methods for counting discrete structures. Addition applies to disjoint alternatives, multiplication to sequences of choices with specified branching counts, and bijections transfer counting questions between equivalent representations.

Permutations count ordered selections, combinations count unordered subsets, and multinomial coefficients count arrangements or allocations with prescribed type multiplicities. Stars and bars converts nonnegative integer allocations into arrangements of separators. Inclusion-exclusion corrects for overlapping cases, while the pigeonhole principle establishes unavoidable collisions or capacity violations.

Recurrence relations count structured configurations by reducing them to smaller instances. Large feasible collections need not always be explicitly enumerated, even when their cardinalities grow exponentially or factorially.

Graphs describe relationships as edges among vertices. Directions encode asymmetric connections, while weights add numerical attributes. Degrees, walks, paths, cycles and connectivity reveal structural properties. Trees are connected acyclic undirected graphs, and DAGs describe dependencies admitting topological ordering.

Computational representations include edge lists, adjacency lists and adjacency matrices. Matrix powers count walks, foreshadowing the connection to linear algebra. Breadth-first search establishes unweighted shortest-path distances, depth-first search explores branches, and topological ordering supports dependency computations.

The laboratory used a graph library to explore connectivity, count paths through a DAG and derive an earliest-start schedule. These applications demonstrate how mathematical definitions become computational procedures, and how a graph can form part of a more complete constrained optimization model.

## Exercises

Try the exercises before consulting the selected hints. For counting questions, first describe what constitutes one distinct outcome. For graph questions, state whether the graph is directed or undirected, and whether it permits loops or repeated edges.

### A. Counting principles and configurations

**4.1** An inference worker supports four kernel configurations and three precision modes. Exactly one kernel and one mode must be selected. Find the number of configurations when every pair is compatible, then modify the answer if two kernels support all modes and the other two support only one mode each.

**4.2** An identifier consists of three ordered letters from a five-letter alphabet followed by two binary digits. Count identifiers with repeated letters permitted and then with no repeated letters.

**4.3** Twelve jobs are available. Count (a) all possible three-job subsets, (b) all possible ordered sequences of three distinct jobs, and (c) all subsets of any size.

**4.4** Five service components must be ordered for testing. Two particular components must occur consecutively, in either internal order. Count the allowable orderings.

**4.5** Eight labelled jobs must be assigned to three labelled workers with respective assignment sizes 3, 3 and 2. Derive the number of assignments by successive choices and by the multinomial formula.

**4.6** Count the distinct ordered sequences containing four identical load symbols, three identical addition symbols and two identical store symbols.

**4.7** A model permits exactly three nonempty disjoint resource groups of sizes 2, 3 and 4 from nine distinct resources. Count the partitions when the group labels are given. How does the question change if group labels are removed but the sizes remain different?

**4.8** Explain why choosing seven items from four types with repetition and ignoring order is equivalent to a nonnegative integer allocation problem. Compute the number.

### B. Binomial identities, allocations and constraints

**4.9** Prove $\binom nk=\binom n{n-k}$ using a bijection between selected and excluded elements.

**4.10** Prove Pascal's identity by algebraic manipulation of factorial expressions for $1\leq k\leq n-1$. Explain how the endpoint cases follow separately.

**4.11** Expand $(2x-y)^5$ using the binomial theorem.

**4.12** Derive the number of nonnegative integer solutions to $x_1+x_2+x_3+x_4=10$.

**4.13** Derive the number of positive integer solutions to $x_1+x_2+x_3+x_4=10$.

**4.14** Count the nonnegative integer solutions to $x_1+x_2+x_3=8$ with $x_i\leq4$ for every $i$.

**4.15** A finite set of 90 candidate configurations contains thirty that fail constraint $A$, twenty-five that fail constraint $B$, and ten that fail both. Count configurations satisfying both constraints.

**4.16** Prove the generalized pigeonhole principle using the ceiling function and contradiction. Apply it to distributing 101 requests among 12 workers.

**4.17** Give a counterexample to the claim that if a sufficient number of worker slots exists in total, all jobs can be assigned to compatible slots.

### C. Recurrences and computational size

**4.18** Derive a recurrence for the number of binary sequences of length $n$ containing no three consecutive 1s. Establish appropriate initial values and compute the first seven counts.

**4.19** Imagine a one-dimensional corridor of $n$ cells. Tiles cover either one cell or two adjacent cells. Derive a recurrence for the number of ways to cover the corridor completely, including the empty corridor. Evaluate the number for $n=6$.

**4.20** Implement Pascal's identity to compute $\binom nk$ without explicitly calculating factorials. Compare results with Python's `math.comb` for valid pairs where $0\leq n\leq20$.

**4.21** A hypothetical implementation examines $10^7$ configurations per second. Estimate how long exhaustive enumeration of all subsets of a 40-element set would require. State the assumptions behind your estimate.

**4.22** Explain why the presence of $n!$ possible permutations does not prove that finding the smallest element of a list, sorting it, or optimizing a specific objective over its orderings necessarily requires $n!$ operations.

### D. Graphs, degree and connectivity

**4.23** Construct the adjacency lists and adjacency matrix for the undirected graph with vertices $\{a,b,c,d,e\}$ and edges $\{a,b\},\{a,c\},\{b,c\},\{c,d\}$. State all degrees and identify isolated vertices.

**4.24** Prove that the number of odd-degree vertices in a finite simple undirected graph is even.

**4.25** Count all possible simple directed graphs on a fixed set of five labelled vertices, allowing both directions between pairs but no self-loops.

**4.26** Construct a directed graph that is weakly connected but has three strongly connected components. Explain your choice of components.

**4.27** For the graph in Exercise 4.23, give a walk that is not a trail, a trail that is not a path, a simple path of length two, and a cycle.

**4.28** Show that reachability in an undirected graph is an equivalence relation. Give an example demonstrating why ordinary reachability in a digraph is not necessarily symmetric.

**4.29** Define an undirected graph of five services with exactly two connected components. Remove one edge so that the number of components increases, and explain why that edge is structurally different from an edge lying on a cycle.

**4.30** Give a weighted graph in which the route with fewest edges differs from the route with minimum additive cost. Compute both for chosen endpoints.

### E. Trees, DAGs and adjacency representations

**4.31** A forest has 30 vertices divided into six nonempty connected components. Determine its edge count and justify your answer.

**4.32** Prove that adding an edge between two distinct nonadjacent vertices of a tree creates exactly one simple cycle, disregarding which direction the undirected cycle is listed.

**4.33** In a rooted binary tree of height at most four, determine the maximum possible number of vertices. Explain the count by levels.

**4.34** Consider the directed edges $a\to c$, $b\to c$, $c\to d$, $b\to e$. List at least three valid topological orders, then use a recurrence or exhaustive enumeration to count all of them.

**4.35** Prove that for every edge in a DAG, the start vertex occurs earlier than the end vertex in any valid topological order. Explain why a directed cycle makes this requirement impossible.

**4.36** For the undirected triangle, construct the adjacency matrix and compute its square using the entrywise multiplication rule from Section 4.11. Interpret a diagonal and an off-diagonal entry as counts of walks.

**4.37** Prove that for a finite digraph with $n$ vertices, if it is acyclic then its adjacency matrix satisfies $A^n=0$. Explain why a directed cycle would prevent this property.

### F. Implementation and mathematical modelling

**4.38** Implement BFS and DFS for the graph in Exercise 4.23. Compare the reached vertex sets and the order in which vertices are discovered from source $a$.

**4.39** Modify the graph library to allow removing an edge. Decide what should occur when a requested edge does not exist, and write tests checking symmetry for undirected graphs and preservation of vertex membership.

**4.40** Implement counting of DAG paths using topological ordering. Independently enumerate all paths in small DAGs and compare the resulting counts.

**4.41** Model six tasks, four workers and an arbitrary compatibility relation as a bipartite graph. Define binary assignment variables and a feasible assignment under each worker having capacity two. Give an example where total capacity exceeds the demand but no feasible assignment exists.

**4.42** Introduce costs for the permitted assignments in Exercise 4.41. Write the additive cost-minimization problem, and use exhaustive enumeration to solve one small synthetic instance. State why the enumeration procedure is different from the mathematical specification.

**4.43** For the workflow in Section 4.12, change the duration of Parse from 3 to 7 ms while keeping all other durations fixed. Determine the new earliest start times, makespan and a critical path.

**4.44** Construct a dependency DAG in which the critical-path duration is smaller than the optimal makespan under two workers. Specify positive durations, compute the lower bound, and justify the claimed best feasible schedule.

**4.45** In an inference runtime, define vertices and edges for a heterogeneous execution graph of request stages. Distinguish precedence relations from worker compatibility and communication costs. Determine which information can be represented in one graph and which may require additional relations or constraints.

### Selected hints

- **4.4:** Treat the consecutive pair as one composite object, then account for its two internal orderings.
- **4.7:** If group sizes are distinct, group identity is already recoverable from size; consider carefully what labels contribute.
- **4.8:** Let one variable count items of each type.
- **4.10:** Express both terms on the right with common denominator $k!(n-k)!$.
- **4.14:** Remove allocations where one variable is at least five. Can two such violations occur simultaneously?
- **4.16:** Suppose every group contains at most $\lceil m/n\rceil-1$ objects; compare their aggregate capacity with $m$.
- **4.18:** Classify legal sequences by whether the final run of 1s has length zero, one or two.
- **4.19:** Classify a covering according to whether its first tile has length one or two.
- **4.24:** The degree sum is even by the handshaking lemma.
- **4.25:** Each ordered pair of distinct vertices can be independently present or absent.
- **4.32:** Every newly created cycle must contain the new edge; the other edges form a path in the original tree.
- **4.34:** Enumerate the currently available source vertices at each step, or reuse Equation (4.22).
- **4.37:** A length-$n$ walk on $n$ vertices must repeat at least one vertex. What does a repeated vertex imply in a DAG?
- **4.41:** A subset of jobs may have access to fewer slots than its cardinality, even when there are many slots elsewhere.
- **4.44:** Consider multiple independent, equal-duration tasks and the finite number of workers.

## Further reading

1. Ross, Sheldon M. *A First Course in Probability*. 8th ed., Pearson Prentice Hall, 2010. Chapter 1, Sections 1.2–1.6. For the multiplication principle, permutations, combinations, multinomial coefficients and integer allocations.
2. Higham, Nicholas J., ed. *The Princeton Companion to Applied Mathematics*. Princeton University Press, 2015. Article II.16, “Graph Theory,” pp. 101–103. For the mathematical description of graphs, reachability, connectivity, trees, bipartite graphs and weighted networks.

These readings support the core definitions and further study. The worked problems, diagrams, recurrence examples, scheduling models, software implementation and exercises in this chapter were created for this series.

## Looking ahead

Chapter 5 — *Vectors and Vector Spaces* — will develop the mathematical structures that allow us to represent multiple numerical quantities together and reason about their combinations. The adjacency matrices and state representations introduced in earlier chapters will gain a richer mathematical interpretation through linear algebra.

From there, we will study matrices, linear transformations, systems of equations and spectral structure. These ideas will later provide the language required to represent large-scale systems and solve optimization problems efficiently.
