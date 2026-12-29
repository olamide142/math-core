# Chapter 2 — Sets, Logic and Proof

> The most dangerous bugs are sometimes not in our implementation, but in the statement we thought we had proved.

*Mathematical Systems and Optimization — Volume I: Mathematical Foundations*

## Learning objectives

By the end of this chapter, you should be able to:

- Describe mathematical collections using membership, set-builder notation, subsets and set operations.
- Construct Cartesian products, power sets, indexed families, partitions and finite feasible sets.
- Represent associations using relations, and distinguish equivalence relations from partial and total orders.
- Translate natural-language requirements into propositions, predicates and quantified statements.
- Interpret implication, equivalence, necessary conditions, sufficient conditions and the negation of a quantified claim.
- Construct proofs using direct reasoning, contraposition, contradiction, cases and mathematical induction.
- Prove the existence or uniqueness of a mathematical object, or disprove a universal claim using a counterexample.
- Distinguish a mathematically proven invariant from an assertion checked in software.
- Specify and verify a simple resource-constrained decision system using set theory and logic.

Chapter 1 introduced mathematical modelling as the construction of representations suitable for reasoning. This chapter develops the language with which those representations can be made precise. Familiarity with elementary arithmetic and algebra is sufficient. We use ordinary classical logic and elementary set theory, without attempting a formal development of the axioms of mathematics.

## 2.1 Why mathematical precision matters

In Chapter 1, we represented the outstanding requests at a server by a nonnegative integer $q_t$. Suppose that server now has several pending requests, not all of which are suitable for the next batch of computation.

Imagine the following instruction to its scheduler:

> Select some requests that are ready and fit in available memory.

To a human reader, this sounds clear. To an implementer, it leaves several important questions unanswered.

- Which requests are considered pending?
- What does it mean for a request to be ready?
- Must every selected request satisfy the readiness condition?
- Are requests individually small enough or must their combined resource demand fit?
- May the scheduler select no requests?
- Is the existence of an admissible batch guaranteed?
- Does a batch satisfying these conditions have to be the best possible batch?

Each question corresponds to a distinct mathematical idea: a set of candidates, a predicate, a universal quantifier, an aggregate constraint, an empty set, an existence statement or an optimization problem.

Consider three requests, labelled $a$, $b$ and $c$. Their memory requirements are 4, 6 and 9 units. The available memory is 10 units.

Every individual request fits. However, the three requests together require 19 units of memory, so they cannot all be selected.

Even the apparently reasonable claim

> Every request in the batch fits in memory.

is too weak if the intended guarantee concerns total memory consumption. We can express the two different requirements explicitly. Let $B$ denote the chosen batch, let $m(r)$ denote the memory requirement of request $r$, and let $M=10$.

The individual requirement is

$$
\forall r\in B,\quad m(r)\leq M.
$$

The combined requirement is

$$
\sum_{r\in B}m(r)\leq M.
$$

The first says something about each member separately. The second says something about their collective resource demand. Under nonnegative memory requirements, the combined constraint implies the individual one, but the reverse implication fails.

The mathematics is not difficult arithmetic. The challenge is to express the intended meaning exactly.

A central habit of this series will be to ask:

1. What objects are we describing?
2. Which statements are being made about them?
3. What follows necessarily from those statements?
4. Under what assumptions do those conclusions cease to hold?

Sets answer much of the first question. Logic addresses the second and third. Proof techniques allow us to establish conclusions rather than merely suspect them.

## 2.2 Sets and membership

### 2.2.1 What is a set?

A **set** is a collection of distinct mathematical objects called its **elements** or **members**.

Let

$$
A=\{2,4,6,8\}.
$$

The braces identify the collection, while the numbers are its elements. We write

$$
4\in A
$$

to say that 4 belongs to $A$, and

$$
5\notin A
$$

to say that 5 does not belong to $A$.

Two sets are equal precisely when they contain the same elements. In particular,

$$
\{2,4,6\}=\{6,2,4\}=\{2,2,4,6\}.
$$

Neither the ordering nor repeated appearances of an element change the set. This is a fundamental distinction between sets and lists.

Suppose that a log of request completions contains the sequence

```text
r1, r2, r1, r3
```

The corresponding set of distinct request identifiers is

$$
\{r_1,r_2,r_3\}.
$$

The sequence has four positions; the set has three elements. If the repeated completion of $r_1$ is a bug, converting the log to a set too early conceals it. A set describes membership, not order or multiplicity.

Mathematical objects should be chosen according to the information the model must preserve.

### 2.2.2 Roster and set-builder notation

We have so far specified finite sets by listing their elements. This is called *roster notation*.

A larger set is often described by a rule. For example,

$$
E=\{n\in\mathbb Z:0\leq n\leq 10,\ n\text{ is even}\}.
$$

Read this as “the set of all integers $n$ such that $n$ lies between 0 and 10, inclusive, and is even.”

The colon separates the candidate variable and its domain from the membership conditions. A vertical bar is sometimes used instead of the colon.

The set is

$$
E=\{0,2,4,6,8,10\}.
$$

The conditions must be sufficiently precise to determine whether a candidate belongs to the set. The phrase “large integers,” for instance, requires a definition of large before it becomes an unambiguous mathematical restriction.

The following symbols are conventional in this volume:

| Symbol | Meaning | Examples |
|---|---|---|
| $\mathbb N_0$ | Nonnegative integers | $0,1,2,\ldots$ |
| $\mathbb N$ | Positive integers | $1,2,3,\ldots$ |
| $\mathbb Z$ | Integers | $\ldots,-2,-1,0,1,2,\ldots$ |
| $\mathbb Q$ | Rational numbers | $-3,1/2,7/5$ |
| $\mathbb R$ | Real numbers | $-2,\sqrt{2},\pi$ |

Some authors include zero in $\mathbb N$. We use $\mathbb N_0$ explicitly whenever zero is permitted. Chapter 3 will develop these number systems more carefully.

Set-builder notation is particularly useful for mathematical models. Rather than listing every permissible configuration of a machine, we can write

$$
C=\{n\in\mathbb N:2\leq n\leq 8\},
$$

where $n$ is the configured worker count.

This specifies the domain of configurations before we consider such questions as cost, performance or optimality.

### 2.2.3 The empty set and subsets

The **empty set**, written $\varnothing$, contains no elements.

There is an important difference between

$$
\varnothing,\qquad\{\varnothing\},\qquad\{0\}.
$$

The first contains nothing. The second contains one element, namely the empty set. The third contains one element, namely the number zero.

The set $A$ is a **subset** of $B$, written $A\subseteq B$, when every member of $A$ is also a member of $B$.

For example,

$$
\{2,4\}\subseteq\{2,4,6\}.
$$

Every set is a subset of itself. The empty set is a subset of every set: there is no member of the empty set that could violate the membership requirement. This is an example of vacuous truth, which we examine when studying quantifiers.

A **proper subset**, written $A\subsetneq B$, satisfies $A\subseteq B$ but $A\ne B$.

Do not confuse element membership with subset membership. If $A=\{1,2,3\}$, then

$$
2\in A,\qquad \{2\}\subseteq A.
$$

The object $2$ is an element; the set $\{2\}$ is a collection containing that element. In this example $\{2\}\notin A$.

For equality between sets, a useful characterization is

$$
A=B
\quad\Longleftrightarrow\quad
(A\subseteq B)\land(B\subseteq A).
$$

Here $\Longleftrightarrow$ means “if and only if” and $\land$ means “and.” We will prove set identities using this characterization.

### 2.2.4 Cardinality and infinity

The **cardinality** of a finite set is its number of distinct elements, written $|A|$.

Thus $|\{2,4,6\}|=3$ and $|\varnothing|=0$.

If $A\subseteq B$ and both are finite, $|A|\leq |B|$. If the inclusion is proper, $|A|<|B|$.

This latter property does not extend unchanged to infinite sets. The positive integers and positive even integers can be paired as follows:

| Positive integer | Positive even integer |
|---:|---:|
| 1 | 2 |
| 2 | 4 |
| 3 | 6 |
| $n$ | $2n$ |

Every positive integer has one corresponding positive even integer, and every positive even integer has exactly one partner. Despite being a proper subset, the positive even integers have the same infinite cardinality as the positive integers.

A set is **countably infinite** if its elements can be put in one-to-one correspondence with $\mathbb N$. A set is called **countable** here if it is finite or countably infinite. The real numbers are uncountable; there is no enumeration of all real numbers by positive integers. We will not prove that result here.

This distinction has a practical consequence. A finite search can be completed by enumeration in principle. An infinite domain cannot generally be searched exhaustively by checking all candidates individually and terminating.

## 2.3 Set operations

Sets can be combined or restricted to form new sets.

Let the current pending requests be

$$
U=\{r_1,r_2,r_3,r_4,r_5,r_6\}.
$$

Define

$$
R=\{r_1,r_2,r_4,r_6\},
\qquad
H=\{r_2,r_3,r_6\}.
$$

The set $R$ contains ready requests, while $H$ contains high-priority requests. The universe $U$ is the collection under consideration.

### 2.3.1 Union and intersection

The **union** contains elements of either operand, including elements belonging to both:

$$
R\cup H=\{r_1,r_2,r_3,r_4,r_6\}.
$$

The **intersection** contains elements common to both operands:

$$
R\cap H=\{r_2,r_6\}.
$$

Their difference is important. A policy selecting ready or high-priority requests produces a different candidate set from a policy requiring both conditions.

The operators have the general definitions

$$
A\cup B=\{x:x\in A\text{ or }x\in B\}
$$

and

$$
A\cap B=\{x:x\in A\text{ and }x\in B\}.
$$

In the first definition, “or” is inclusive.

### 2.3.2 Difference and complement

The set difference $A\setminus B$ contains the elements of $A$ that do not belong to $B$.

For the scheduling example,

$$
R\setminus H=\{r_1,r_4\},
\qquad
H\setminus R=\{r_3\}.
$$

Difference is not generally symmetric. The second set is the collection of high-priority requests that are not ready, rather than ready requests that are not high-priority.

The **complement** of $A$ with respect to a specified universe $U$ is

$$
A^c=U\setminus A.
$$

In the present example,

$$
R^c=\{r_3,r_5\}.
$$

If the universe changes, the complement can change even if $R$ remains unchanged. Whenever a complement is used, verify that its universe has been established.

A related operation is the **symmetric difference**:

$$
A\triangle B=(A\setminus B)\cup(B\setminus A).
$$

It contains elements belonging to exactly one of the two sets. In software, it can describe the difference between an old and a new configuration's enabled feature sets.

The following diagram partitions the pending requests according to their membership in $R$ and $H$.

```text
 U: all pending requests
 +---------------------------------------------------+
 |          Not in H       |          In H           |
 |-------------------------+-------------------------|
 | In R     r1, r4         |          r2, r6         |
 |-------------------------+-------------------------|
 | Not in R r5             |          r3             |
 +---------------------------------------------------+
```

*Figure 2.1 — Four disjoint membership regions. The upper-right region represents the intersection; the union consists of every region except the lower-left region.*

### 2.3.3 Laws of set algebra

Set operations obey laws that permit expressions to be transformed without changing their meaning.

| Name | Union form | Intersection form |
|---|---|---|
| Commutativity | $A\cup B=B\cup A$ | $A\cap B=B\cap A$ |
| Associativity | $(A\cup B)\cup C=A\cup(B\cup C)$ | $(A\cap B)\cap C=A\cap(B\cap C)$ |
| Idempotence | $A\cup A=A$ | $A\cap A=A$ |
| Identity | $A\cup\varnothing=A$ | $A\cap U=A$ |
| Domination | $A\cup U=U$ | $A\cap\varnothing=\varnothing$ |
| Distributivity | $A\cup(B\cap C)=(A\cup B)\cap(A\cup C)$ | $A\cap(B\cup C)=(A\cap B)\cup(A\cap C)$ |
| Absorption | $A\cup(A\cap B)=A$ | $A\cap(A\cup B)=A$ |
| Complement | $A\cup A^c=U$ | $A\cap A^c=\varnothing$ |

Two particularly useful identities are **De Morgan's laws**:

$$
(A\cup B)^c=A^c\cap B^c,
$$

$$
(A\cap B)^c=A^c\cup B^c.
$$

The complement of the union consists of objects belonging to neither set. The complement of the intersection consists of objects missing at least one of its two membership conditions.

Suppose a hardware worker is considered eligible only when it is online and has sufficient memory. If $O$ is the set of online workers and $M$ the set of workers with sufficient memory, the ineligible workers are

$$
(O\cap M)^c=O^c\cup M^c.
$$

A worker is ineligible if it is offline or lacks sufficient memory, or both. It does not need to fail both tests.

In Section 2.7, we will connect this transformation to logical equivalence.

### 2.3.4 Counting without double-counting

For finite sets, the size of a union is

$$
|A\cup B|=|A|+|B|-|A\cap B|.
\tag{2.1}
$$

This is the two-set **inclusion-exclusion principle**.

The term $|A|+|B|$ counts each common element twice. Subtracting $|A\cap B|$ removes the extra count.

In our request example,

$$
|R\cup H|=4+3-2=5.
$$

For three finite sets the formula becomes

$$
\begin{aligned}
|A\cup B\cup C|
={}&|A|+|B|+|C|\\
&-|A\cap B|-|A\cap C|-|B\cap C|\\
&+|A\cap B\cap C|.
\end{aligned}
$$

An element common to all three sets would initially be counted three times. Subtracting the three pairwise intersections would remove it completely. Adding the triple intersection restores one count.

The same principle will reappear when we combine events in probability theory. Wasserman [1, Section 1.2] and Ross [2, Section 2.2] present set operations in that context. We are developing the underlying algebra here before assigning probabilities to events.

### 2.3.5 Indexed collections

Instead of defining a fixed number of sets separately, we can index them. Let $A_i$ be the set of tasks compatible with worker $i$ for $i=1,2,\ldots,n$.

Then

$$
\bigcup_{i=1}^{n}A_i
$$

is the set of tasks compatible with at least one worker, and

$$
\bigcap_{i=1}^{n}A_i
$$

is the set of tasks compatible with every worker.

The union and intersection need not be restricted to finite families, although evaluating membership computationally is not necessarily easy for infinite ones.

For an example of an infinite intersection, let

$$
A_n=\{x\in\mathbb R:0\leq x\leq 1/n\}
$$

for positive integers $n$. The number zero belongs to every $A_n$. Any positive real number is eventually greater than $1/n$ as $n$ increases. Therefore,

$$
\bigcap_{n=1}^{\infty}A_n=\{0\}.
$$

This is an early example of how sets can describe a limiting mathematical construction. No numerical value of $n$ is called “infinity”; the intersection requires membership for every positive integer $n$.

## 2.4 Cartesian products, partitions and power sets

### 2.4.1 Ordered pairs and Cartesian products

A set discards order. An **ordered pair** $(a,b)$ retains it. Two ordered pairs are equal exactly when their corresponding components agree.

For sets $A$ and $B$, the **Cartesian product** is

$$
A\times B=\{(a,b):a\in A,\ b\in B\}.
$$

Let

$$
W=\{w_1,w_2\},
\qquad
K=\{\text{small},\text{large}\}.
$$

Then $W\times K$ contains four worker-size configurations:

$$
\begin{aligned}
W\times K=\{&(w_1,\text{small}),(w_1,\text{large}),\\
            &(w_2,\text{small}),(w_2,\text{large})\}.
\end{aligned}
$$

For finite sets, each element of $A$ can be paired with each element of $B$, so

$$
|A\times B|=|A|\,|B|.
$$

This extends to more than two factors. We write $A^n$ for the Cartesian product of $n$ copies of $A$.

For example, $\mathbb R^3$ is the set of ordered triples of real numbers. Linear algebra will give these triples additional structure and operations. Cartesian products, by themselves, merely describe the underlying collection of possible coordinate values.

A system state might be represented as

$$
s=(q,n,m)\in S
$$

with

$$
S=\mathbb N_0\times\{1,2,3,4\}\times[0,16].
$$

The components describe backlog, worker count and memory usage in gigabytes. Here $[0,16]$ denotes the real interval including both endpoints.

The product $S$ includes every combination of values within the three component domains. It is not necessarily the set of physically reachable states. Additional constraints may remove combinations that cannot occur. Distinguishing a product domain from the feasible subset is essential in optimization.

### 2.4.2 Partitions

Two sets are **disjoint** when they share no elements:

$$
A\cap B=\varnothing.
$$

A collection $\{A_1,\ldots,A_k\}$ is a **partition** of a nonempty set $U$ if:

1. Every $A_i$ is a nonempty subset of $U$.
2. Distinct subsets are pairwise disjoint.
3. Their union is $U$.

Suppose $U$ contains the active requests in a simplified runtime where each request has exactly one phase: waiting, prefill or decode. If every phase occurs, the three corresponding sets form a partition. If a phase contains no requests, it is omitted from the partition.

The partition tells us that no request belongs to two phases simultaneously and that no request is left unclassified.

With finite $U$, pairwise disjointness and complete coverage imply

$$
|U|=\sum_{i=1}^{k}|A_i|.
$$

This count can reveal inconsistency in a runtime state, although equality of the counts alone is insufficient to establish a partition: duplicated elements could be balanced by omitted elements.

### 2.4.3 The power set

The **power set** of $A$, written $\mathcal P(A)$, is the set of every subset of $A$.

If $A=\{a,b,c\}$, then

$$
\mathcal P(A)=\{\varnothing,\{a\},\{b\},\{c\},
\{a,b\},\{a,c\},\{b,c\},\{a,b,c\}\}.
$$

Notice that its elements are themselves sets.

If $A$ contains $n$ distinct elements, its power set contains $2^n$ elements. To see why, consider each element separately: it is either included in the subset or excluded. There are two choices per element.

A subset can consequently be represented by a binary membership vector:

| Subset of $\{a,b,c\}$ | Membership vector |
|---|---|
| $\varnothing$ | $(0,0,0)$ |
| $\{a\}$ | $(1,0,0)$ |
| $\{b,c\}$ | $(0,1,1)$ |
| $\{a,b,c\}$ | $(1,1,1)$ |

Finding a subset of pending requests is therefore equivalent to choosing binary membership decisions, with a fixed ordering of request identifiers.

This representation also exposes a computational problem. For 10 candidates there are 1,024 possible subsets, but for 30 candidates there are 1,073,741,824. Merely constructing the full power set is often impractical.

We have not yet studied optimization algorithms. Nevertheless, set theory has already revealed why a naive enumeration strategy may not scale.

### 2.4.4 Feasible sets

Not every subset of a request set is an admissible batch.

Let $A$ be the candidate set. For each request $r\in A$, let $m(r)\geq 0$ denote its memory requirement, and let $M\geq0$ be the available budget. Assuming additive resource usage, define

$$
\mathcal F=\left\{B\in\mathcal P(A):
\sum_{r\in B}m(r)\leq M\right\}.
\tag{2.2}
$$

The power set describes the unrestricted decision space. The set $\mathcal F$ is the subset that meets the resource constraint. This is called a **feasible set**.

For $A=\{a,b,c\}$ with respective requirements 4, 6 and 9, and $M=10$, the feasible batches are

$$
\mathcal F=\{\varnothing,\{a\},\{b\},\{c\},\{a,b\}\}.
$$

A feasible set need not contain every conceivable choice. It also need not contain exactly one choice. Feasibility indicates that a choice satisfies the constraints; optimality requires a separate criterion for comparing feasible choices.

The empty sum is defined to be zero, so the empty batch is feasible in this example. A model requiring nonempty batches would need an additional condition.

## 2.5 Relations and mathematical structure

A collection of objects does not by itself specify how those objects are connected.

### 2.5.1 Binary relations

A **binary relation** from a set $A$ to a set $B$ is a subset of their Cartesian product:

$$
R\subseteq A\times B.
$$

If $(a,b)\in R$, we may write $a\,R\,b$, meaning that $a$ and $b$ are related in the specified sense.

Let $J=\{j_1,j_2,j_3\}$ be jobs and $W=\{w_1,w_2\}$ workers. The compatibility relation might be

$$
R=\{(j_1,w_1),(j_2,w_1),(j_2,w_2),(j_3,w_2)\}.
$$

This relation can be written as a Boolean table, with 1 representing membership and 0 representing nonmembership:

| Job | $w_1$ | $w_2$ |
|---|---:|---:|
| $j_1$ | 1 | 0 |
| $j_2$ | 1 | 1 |
| $j_3$ | 0 | 1 |

The table is a representation of the relation, not the relation itself. The same information could be stored as pairs, a graph or a bit matrix.

A relation need not associate each element with exactly one destination. Here $j_2$ has two compatible workers. A function, studied in Chapter 3, is a more restrictive kind of relation: every input is associated with exactly one output.

### 2.5.2 Relation properties

When a binary relation is defined on a set $A$, the following properties are frequently important.

| Property | Formal condition for all appropriate elements | Interpretation |
|---|---|---|
| Reflexive | $aRa$ | Every element relates to itself. |
| Symmetric | $aRb\Rightarrow bRa$ | Reversing a related pair preserves the relation. |
| Antisymmetric | $(aRb\land bRa)\Rightarrow a=b$ | Two-way relatedness forces equality. |
| Transitive | $(aRb\land bRc)\Rightarrow aRc$ | Relatedness passes through an intermediate element. |

Antisymmetric is not the same thing as “not symmetric.” Equality satisfies both symmetry and antisymmetry.

### 2.5.3 Equivalence relations

A relation is an **equivalence relation** if it is reflexive, symmetric and transitive.

Suppose every request $r$ has a class label $c(r)$. Define

$$
r\sim s\quad\Longleftrightarrow\quad c(r)=c(s).
$$

The relation $\sim$ means that the requests belong to the same class.

- Reflexivity: $c(r)=c(r)$.
- Symmetry: if $c(r)=c(s)$, then $c(s)=c(r)$.
- Transitivity: if $c(r)=c(s)$ and $c(s)=c(u)$, then $c(r)=c(u)$.

Hence the relation is an equivalence relation.

The **equivalence class** of $r$ is

$$
[r]=\{s:s\sim r\},
$$

where the candidates $s$ range over the request universe.

Equivalence classes of a nonempty set form a partition: every member belongs to its own class, and classes that overlap must coincide. To see the latter, suppose $[r]\cap[s]$ contains $u$. By symmetry and transitivity, $r\sim s$. Every member related to $r$ is therefore related to $s$, and conversely.

Grouping computational states into equivalence classes can enable abstraction. It is only valid for a particular decision problem, however, if the distinction between members of a class is irrelevant to that problem. Classification by request length alone, for instance, does not preserve information about differing deadlines.

### 2.5.4 Partial and total orders

A **partial order** is a relation that is reflexive, antisymmetric and transitive.

The subset relation $\subseteq$ is a partial order on a power set. The ordinary numerical relation $\leq$ is also a partial order on the real numbers.

A **total order** additionally requires every pair to be comparable: for all $a,b$, either $aRb$ or $bRa$ (or both when equal).

Numerical order is total. Subset inclusion generally is not: neither $\{a\}\subseteq\{b\}$ nor $\{b\}\subseteq\{a\}$ holds when $a\ne b$.

This distinction matters when comparing multiple quantities. Suppose a machine configuration is described by a pair $(l,e)$, where $l$ is latency and $e$ is energy consumption, both to be minimized.

We can define an order on numerical pairs by

$$
(l_1,e_1)\preceq(l_2,e_2)
\quad\Longleftrightarrow\quad
l_1\leq l_2\ \land\ e_1\leq e_2.
$$

Compare the following illustrative configurations:

| Configuration | Latency (ms) | Energy (J) |
|---|---:|---:|
| $A$ | 8 | 12 |
| $B$ | 10 | 9 |
| $C$ | 12 | 14 |

Both $A$ and $B$ are better than $C$ in both measured quantities. But $A$ uses more energy than $B$, while $B$ has greater latency than $A$. The two are incomparable under the specified order.

We cannot decide between them without another criterion or preference. This is the mathematical foundation of a later investigation of Pareto optimality. Note that two distinct physical configurations may have identical numerical pairs; the order above is on those pairs, not necessarily antisymmetric on physical configurations themselves.

### 2.5.5 Composition of relations

Relations can be chained. If $R\subseteq A\times B$ and $T\subseteq B\times C$, define their composition in the order $T\circ R$ by

$$
T\circ R=\{(a,c):\exists b\in B,
\ (a,b)\in R\ \land\ (b,c)\in T\}.
$$

The symbol $\exists$ means “there exists.” The composition links $a$ to $c$ when an intermediate element $b$ connects the two relations.

For instance, if jobs are related to compatible workers and workers are related to the machines on which they run, then composition relates jobs to machines capable of hosting at least one compatible worker.

```text
     jobs             workers             machines
      j1 -----------> w1 -----------------> m1
      j2 -----------> w1
       |------------> w2 -----------------> m2
      j3 -----------> w2
```

*Figure 2.2 — Composing compatibility and placement. Job $j_2$ is associated with both machines through different workers.*

Composition says that some connecting intermediate object exists. It does not assert that exactly one exists, or that selecting such a connection is optimal.

## 2.6 Propositions and logical connectives

### 2.6.1 Propositions

A **proposition** is a declarative statement that has a truth value: true or false.

Examples include:

- $7>3$ (true).
- $5$ is an even integer (false).
- $\varnothing\subseteq\{1,2\}$ (true).

A question, a command or an expression with an unspecified variable does not by itself make a proposition. The expression $x>5$ is not assigned a truth value until $x$ is specified or the statement is quantified.

We denote propositions by capital letters such as $P$ and $Q$ and represent truth and falsity by T and F.

A statement whose truth value we do not yet know can still be a proposition. Ignorance of its value is different from being neither true nor false in the classical logic used here.

### 2.6.2 Negation, conjunction and disjunction

The **negation** $\neg P$ means “not $P$.” It reverses the truth value of $P$.

The **conjunction** $P\land Q$ means “$P$ and $Q$.” It is true only when both propositions are true.

The **disjunction** $P\lor Q$ means “$P$ or $Q$.” It is true when at least one proposition is true, including when both are true.

An exclusive alternative, in which exactly one proposition must be true, is sometimes written $P\oplus Q$.

| $P$ | $Q$ | $\neg P$ | $P\land Q$ | $P\lor Q$ | $P\oplus Q$ |
|---|---|---|---|---|---|
| T | T | F | T | T | F |
| T | F | F | F | T | T |
| F | T | T | F | T | T |
| F | F | T | F | F | F |

Such a table is called a **truth table** because it enumerates all possible truth-value assignments to the component propositions.

Suppose

- $P$: the worker is online;
- $Q$: the worker has sufficient memory.

A worker is eligible when $P\land Q$ is true. Replacing the conjunction with disjunction would accept workers satisfying only one condition, which is a different specification.

### 2.6.3 Implication

The **implication**

$$
P\Rightarrow Q
$$

is read “if $P$, then $Q$.” It is false exactly when $P$ is true and $Q$ is false.

| $P$ | $Q$ | $P\Rightarrow Q$ |
|---|---|---|
| T | T | T |
| T | F | F |
| F | T | T |
| F | F | T |

The most surprising rows for a beginner are the last two: when $P$ is false, the implication is true.

Consider the requirement

> If a job is scheduled, it must be ready.

An unscheduled job does not violate the requirement, whether ready or not. The requirement is violated only by a job that is scheduled despite being unready.

This explains why the antecedent $P$ being false makes the implication true. The implication is a restriction on the combinations that may occur, not a claim that the antecedent actually occurs.

The truth table also establishes the equivalence

$$
(P\Rightarrow Q)\quad\Longleftrightarrow\quad(\neg P\lor Q).
$$

Mathematical implication is not necessarily a statement of causal influence. “If $n$ is divisible by 4, then $n$ is even” is a consequence of the meanings of divisibility and evenness, not a physical process in which dividing by 4 causes a number to become even.

### 2.6.4 Converse, inverse and contrapositive

For an implication $P\Rightarrow Q$, there are three related statements.

| Form | Expression |
|---|---|
| Original implication | $P\Rightarrow Q$ |
| Converse | $Q\Rightarrow P$ |
| Inverse | $\neg P\Rightarrow\neg Q$ |
| Contrapositive | $\neg Q\Rightarrow\neg P$ |

Only the contrapositive is always logically equivalent to the original implication. The converse and inverse are equivalent to each other, but not necessarily to the original.

Let $P$ mean that an integer is divisible by 4 and $Q$ mean that it is even.

- Original: divisibility by 4 implies evenness. True.
- Converse: evenness implies divisibility by 4. False; consider 6.
- Inverse: not divisible by 4 implies not even. False for the same integer.
- Contrapositive: not even implies not divisible by 4. True.

A frequent error in applied mathematics is to derive a condition implied by a successful decision and then treat that condition as a guarantee of success.

### 2.6.5 Equivalence and necessary or sufficient conditions

The **biconditional**

$$
P\Longleftrightarrow Q
$$

is true exactly when $P$ and $Q$ have the same truth value.

It is equivalent to proving both implications:

$$
(P\Rightarrow Q)\land(Q\Rightarrow P).
$$

If $P\Rightarrow Q$, we say that $P$ is sufficient for $Q$, and that $Q$ is necessary for $P$.

Suppose a model defines an admissible batch by requiring readiness and adherence to a memory budget. Having sufficient memory is necessary for admissibility. It is not sufficient, since the batch could contain unready requests. The conjunction of both requirements is necessary and sufficient when those are exactly the model's defining conditions.

Read wording carefully:

| English phrase | Logical form |
|---|---|
| $P$ if $Q$ | $Q\Rightarrow P$ |
| $P$ only if $Q$ | $P\Rightarrow Q$ |
| $P$ if and only if $Q$ | $P\Longleftrightarrow Q$ |

The word “only” matters. “A task is scheduled only if it is ready” does not require scheduling every ready task.

## 2.7 Predicates, quantifiers and logical equivalence

### 2.7.1 Predicates

A **predicate** is a statement depending on one or more inputs. Its truth value is determined once the inputs are specified.

For example, let

$$
P(n):\quad n\text{ is divisible by }3,
$$

where $n\in\mathbb Z$.

Then $P(12)$ is true, while $P(14)$ is false.

A predicate defines a subset of its domain:

$$
A=\{n\in\mathbb Z:P(n)\}.
$$

Conversely, every subset $A$ of a universe $U$ defines a membership predicate $P_A(x)$ meaning $x\in A$.

This correspondence connects set algebra and logic:

| Membership condition | Corresponding set operation |
|---|---|
| $P_A(x)\land P_B(x)$ | $A\cap B$ |
| $P_A(x)\lor P_B(x)$ | $A\cup B$ |
| $\neg P_A(x)$ | $A^c$ |
| $P_A(x)\land\neg P_B(x)$ | $A\setminus B$ |

Set identities can therefore be established by proving logical equivalence of their membership conditions.

### 2.7.2 Universal and existential quantifiers

The **universal quantifier**, $\forall$, means “for all.” The **existential quantifier**, $\exists$, means “there exists at least one.”

For example,

$$
\forall n\in\mathbb Z,\quad n^2\geq0
$$

is true, while

$$
\exists n\in\mathbb Z,\quad n^2=9
$$

is also true. The latter statement requires only one witness, such as $n=3$.

The notation $\exists!$ means “there exists exactly one.” We will use it when proving uniqueness.

A universal statement can be translated as a search for violations. The statement $\forall x\in A, P(x)$ requires that there be no member for which $P$ is false.

In contrast, an existential statement asks us to exhibit at least one witness, or establish that one must exist.

A universally quantified proposition about an empty domain is true because there is no counterexample. An existential proposition about an empty domain is false because there is no possible witness.

For instance, if no jobs are scheduled, “every scheduled job is ready” is true. It is not a guarantee that any useful work is performed. To require progress, a different mathematical statement is needed.

### 2.7.3 Negating quantified statements

A common mistake is to negate the inner predicate but leave the quantifier unchanged.

The correct transformations are

$$
\neg(\forall x\in A,\ P(x))
\quad\Longleftrightarrow\quad
\exists x\in A,\ \neg P(x),
\tag{2.3}
$$

and

$$
\neg(\exists x\in A,\ P(x))
\quad\Longleftrightarrow\quad
\forall x\in A,\ \neg P(x).
\tag{2.4}
$$

Consider the statement “All selected jobs fit individually in memory.” Its negation is not “No selected job fits.” It is “At least one selected job does not fit.”

There is a significant difference between a system having one defect and every part of the system being defective.

Suppose $A$ is a candidate set and $d(r)$ is the deadline of request $r$. Let $t$ denote current time. The statement

$$
\forall r\in A,\quad d(r)\geq t
$$

says that no request has a deadline strictly earlier than the present time. The negation is

$$
\exists r\in A,\quad d(r)<t.
$$

We changed $\forall$ to $\exists$ and negated the inequality. Notice the strict inequality: the negation of $d(r)\geq t$ is $d(r)<t$, not $d(r)\leq t$.

### 2.7.4 Quantifier order

When quantifiers are nested, their order carries meaning.

Let $J$ be a set of jobs, $W$ a set of workers, and $C(j,w)$ a predicate describing compatibility.

Compare

$$
\forall j\in J,\ \exists w\in W,\ C(j,w)
\tag{2.5}
$$

with

$$
\exists w\in W,\ \forall j\in J,\ C(j,w).
\tag{2.6}
$$

Equation (2.5) means that every job has some compatible worker. Different jobs can have different witnesses. Equation (2.6) means that there is a single worker compatible with every job.

Our earlier compatibility table satisfies Equation (2.5), but not Equation (2.6): $j_1$ requires $w_1$, while $j_3$ requires $w_2$.

Equation (2.6) implies Equation (2.5). The reverse is not generally true.

A similarly important distinction appears when reasoning about decisions under uncertainty. Let $D$ contain possible workload demands, $A$ contain configurations, and $F(d,a)$ mean that configuration $a$ can serve demand $d$.

- $\forall d\in D,\exists a\in A,F(d,a)$ says that each demand has some suitable configuration.
- $\exists a\in A,\forall d\in D,F(d,a)$ says that one fixed configuration handles every demand.

The first permits the witness to depend on demand; the second requires a common witness. The first does not by itself establish that demand is observable before a decision is required, or that switching configurations is free. Those additional timing and information constraints belong to later decision models.

### 2.7.5 De Morgan's laws for propositions

The negation of a conjunction is equivalent to the disjunction of the negations:

$$
\neg(P\land Q)\Longleftrightarrow\neg P\lor\neg Q.
$$

Similarly,

$$
\neg(P\lor Q)\Longleftrightarrow\neg P\land\neg Q.
$$

We can verify the first identity using a truth table.

| $P$ | $Q$ | $\neg(P\land Q)$ | $\neg P\lor\neg Q$ |
|---|---|---|---|
| T | T | F | F |
| T | F | T | T |
| F | T | T | T |
| F | F | T | T |

The expressions agree under every truth assignment. Thus they are logically equivalent.

Now let $P$ mean $x\in A$ and $Q$ mean $x\in B$. The first identity says that an element outside $A\cap B$ must be outside $A$ or outside $B$. This derives the set identity $(A\cap B)^c=A^c\cup B^c$.

A **tautology** is a proposition in propositional logic that is true under every truth assignment, such as $P\lor\neg P$. A **contradiction** is false under every assignment, such as $P\land\neg P$. Other formulas may be true under some assignments and false under others.

These ideas provide a first method for examining the consistency of formal requirements. If no truth assignment satisfies a conjunction of requirements, the specification cannot be met.

## 2.8 From true statements to mathematical arguments

### 2.8.1 Structure of a proof

A proof is a logically valid argument establishing a mathematical conclusion from definitions, assumptions and previously established results.

A mathematical statement can be true without the particular argument offered for it being valid. For example, the sentence “$2+2=4$ because every prime number is odd” has a true conclusion but an invalid justification. Indeed, the stated reason is false.

A typical proof has four components:

1. **Domain:** what kind of objects are being considered?
2. **Hypotheses:** what assumptions are available?
3. **Conclusion:** what exactly must be established?
4. **Argument:** why must the conclusion follow?

For example, suppose we wish to prove that the sum of two even integers is even.

The domain is the integers. The hypotheses say that the two chosen integers are even. The conclusion concerns their sum. Our argument must apply to any two integers satisfying the hypotheses, not just to particular examples.

We begin by unpacking the definition of evenness: an integer $n$ is even precisely when there exists an integer $k$ such that $n=2k$.

Choosing good definitions allows us to replace a vague intuition with a precise starting point.

### 2.8.2 Rules of inference

An **inference rule** describes a valid transition from one or more propositions to a conclusion. Several commonly used rules are listed below.

| Rule | Premises | Valid conclusion |
|---|---|---|
| Modus ponens | $P$, $P\Rightarrow Q$ | $Q$ |
| Modus tollens | $P\Rightarrow Q$, $\neg Q$ | $\neg P$ |
| Hypothetical syllogism | $P\Rightarrow Q$, $Q\Rightarrow R$ | $P\Rightarrow R$ |
| Conjunction elimination | $P\land Q$ | $P$ (and separately $Q$) |
| Disjunctive syllogism | $P\lor Q$, $\neg P$ | $Q$ |

Suppose an accepted batch satisfies the memory budget. We learn that a proposed batch exceeds the budget. By modus tollens, the proposed batch cannot be accepted if the stated rule is followed.

Two invalid patterns often masquerade as inference rules.

**Affirming the consequent:** from $P\Rightarrow Q$ and $Q$, concluding $P$.

**Denying the antecedent:** from $P\Rightarrow Q$ and $\neg P$, concluding $\neg Q$.

For instance, from “every GPU-processed request was accepted” we cannot conclude that every accepted request was processed on a GPU; it might instead run on a CPU or still be queued.

When reading a proof, check the direction of every implication. Mathematical notation does not make an invalid step valid.

### 2.8.3 A proof construction workflow

Before choosing a proof method, write down the claim in a form that exposes its structure.

```text
 Statement in ordinary language
             |
             v
 Identify the domain and hypotheses
             |
             v
 Write the exact conclusion
             |
             v
 Expand relevant definitions
             |
             v
 Construct and check logical steps
             |
             v
 Test the scope of the conclusion
```

*Figure 2.3 — A proof-development workflow. A failed argument may expose a missing assumption or an incorrect claim.*

Try small examples before beginning a proof. They can reveal a counterexample or suggest a useful pattern. They are exploratory tools, not normally the final argument.

## 2.9 Methods of proof

### 2.9.1 Direct proof

A direct proof of $P\Rightarrow Q$ begins by assuming $P$ and logically deriving $Q$.

**Proposition 2.1.** The sum of two even integers is even.

**Proof.** Let $a,b\in\mathbb Z$ be arbitrary even integers. By definition of evenness, there exist integers $k$ and $l$ such that

$$
a=2k,\qquad b=2l.
$$

Adding gives

$$
a+b=2k+2l=2(k+l).
$$

Because integers are closed under addition, $k+l\in\mathbb Z$. Therefore $a+b$ is twice an integer and is even. Since the chosen even integers were arbitrary, the claim holds for every such pair. $\square$

The square $\square$ marks the end of a proof.

Notice how the algebra did not happen by chance. The definition of the conclusion tells us exactly what form we need: twice an integer.

The same pattern can be applied to operational constraints.

**Proposition 2.2.** Let $A$ be a finite set of candidate requests and $m(r)\geq0$ the memory requirement of each $r\in A$. If batch $B\subseteq A$ is feasible under the budget constraint in Equation (2.2), then every subset $C\subseteq B$ is feasible under that constraint.

**Proof.** The hypotheses give

$$
\sum_{r\in B}m(r)\leq M.
$$

Because $C\subseteq B$, the sets $C$ and $B\setminus C$ are disjoint and their union is $B$. Thus

$$
\sum_{r\in B}m(r)=
\sum_{r\in C}m(r)+\sum_{r\in B\setminus C}m(r).
$$

The second sum is nonnegative because all memory requirements are nonnegative. Consequently,

$$
\sum_{r\in C}m(r)\leq\sum_{r\in B}m(r)\leq M.
$$

Also, $C\subseteq B\subseteq A$. Hence $C$ satisfies the definition of membership in $\mathcal F$. $\square$

This property is sometimes described as **downward closure** of the feasible family. In an optimizer, once a batch is known to exceed an additive nonnegative memory budget, every superset also exceeds the budget. There is no need to examine those supersets for memory feasibility.

This conclusion would not hold for every possible set of constraints. A requirement to select at least two requests, for example, is violated by one-element subsets. A model with shared memory or negative effective contributions would also require separate analysis.

### 2.9.2 Proof of set equality

**Proposition 2.3.** For subsets $A$, $B$ and $C$ of a common universe,

$$
A\cap(B\cup C)=(A\cap B)\cup(A\cap C).
$$

**Proof.** We show both inclusions.

First, take any $x\in A\cap(B\cup C)$. Then $x\in A$, and $x\in B$ or $x\in C$. In the first case $x\in A\cap B$; in the second $x\in A\cap C$. In either case $x\in(A\cap B)\cup(A\cap C)$.

Next, take any $x\in(A\cap B)\cup(A\cap C)$. Then either $x$ belongs to both $A$ and $B$, or it belongs to both $A$ and $C$. In either case $x\in A$ and $x\in B\cup C$. Hence $x\in A\cap(B\cup C)$.

Both sets are subsets of each other, so they are equal. $\square$

The two-direction proof is a useful default when proving set equality. Proving one inclusion only establishes containment, not equality.

### 2.9.3 Proof by contraposition

An implication $P\Rightarrow Q$ is logically equivalent to its contrapositive $\neg Q\Rightarrow\neg P$. We may therefore prove the latter instead.

**Proposition 2.4.** If the square of an integer is even, then the integer is even.

**Proof.** We prove the contrapositive: if an integer $n$ is odd, then $n^2$ is odd.

An odd integer has the form $n=2k+1$ for some integer $k$. Therefore,

$$
\begin{aligned}
n^2&=(2k+1)^2\\
&=4k^2+4k+1\\
&=2(2k^2+2k)+1.
\end{aligned}
$$

Since $2k^2+2k$ is an integer, $n^2$ is odd. Every integer is either even or odd, so this proves the contrapositive of the original claim. $\square$

The direct approach would start with $n^2=2k$ and try to extract information about $n$. The contrapositive offers a simpler algebraic starting point.

Contraposition also explains how Proposition 2.2 can be used for pruning: if a subset $C$ is infeasible, then a superset $B$ cannot be feasible under the same additive nonnegative budget.

### 2.9.4 Proof by contradiction

In a proof by contradiction, we assume that the claim is false and derive an impossibility. Under classical logic, this establishes the original claim.

**Proposition 2.5.** There is no greatest positive integer.

**Proof.** Suppose there exists a greatest positive integer $N$. By the definition of greatest, every positive integer is at most $N$.

However, $N+1$ is a positive integer and $N+1>N$. This contradicts the claimed greatest property of $N$. Therefore no greatest positive integer exists. $\square$

The argument does not require us to search through infinitely many integers. It shows that any proposed greatest integer necessarily fails.

For a system specification, contradiction can reveal that apparently reasonable requirements have no simultaneous solution. Suppose two distinct jobs must each be assigned exclusively to the same worker in the same interval, and that the worker can handle at most one job in that interval. Assuming a feasible assignment exists entails both two assignments and at most one assignment to that worker. No assignment satisfies all the requirements.

This is not an algorithmic failure. The model's feasible set is empty. An algorithm cannot find a feasible solution to an inconsistent specification unless the specification is changed.

### 2.9.5 Proof by cases

A proof by cases divides the domain into exhaustive alternatives, establishes the claim for each alternative and combines the results.

**Proposition 2.6.** For any real numbers $x$ and $y$,

$$
\max(x,y)+\min(x,y)=x+y.
$$

**Proof.**

Case 1: $x\geq y$. Then $\max(x,y)=x$ and $\min(x,y)=y$, giving the required sum.

Case 2: $x<y$. Then $\max(x,y)=y$ and $\min(x,y)=x$, again giving the required sum.

The two cases cover all ordered pairs of real numbers, so the identity holds universally. $\square$

A case split is particularly useful for piecewise functions, clipping operations, queue transitions and conditional rules. If a formula changes when an inequality crosses a threshold, inspecting the cases separately often reveals the correct argument.

### 2.9.6 Counterexamples

A universal claim is disproved by one counterexample satisfying its hypotheses but not its conclusion.

Consider the claim:

> If two sets have equal cardinalities, then they are equal.

Take $A=\{1,2\}$ and $B=\{3,4\}$. Both have cardinality 2, but $A\ne B$. This disproves the claim.

Giving two examples where the claim is true would not repair it. We must change the statement itself.

Now consider a modelling claim:

> If every selected job fits individually within the memory budget, the selected batch fits.

Let the budget be 10 and select two jobs requiring 6 units each. Both meet the individual condition, but their combined cost is 12. The claim is false.

The counterexample obeys the original hypotheses. An example with negative memory requirements, if those are excluded by the model, would not disprove the original statement.

This technique is particularly useful when examining proposed theorems or reviewing system requirements. Before attempting a sophisticated proof, deliberately look for the smallest legal example in which the claim could fail.

## 2.10 Mathematical induction and invariants

### 2.10.1 The principle of induction

Direct proof handles arbitrary values by reasoning about their properties. Mathematical induction is especially useful for statements indexed by nonnegative or positive integers.

Imagine a sequence of dominoes indexed from zero. If domino zero falls, and whenever domino $k$ falls it causes domino $k+1$ to fall, then every domino in the sequence falls.

Mathematical induction has the same logical structure, but no physical causal process is required.

To prove $P(n)$ for every $n\in\mathbb N_0$:

1. Establish the **base case** $P(0)$.
2. Take an arbitrary $k\in\mathbb N_0$ and assume $P(k)$ holds. This assumption is the **inductive hypothesis**.
3. Prove $P(k+1)$ from that hypothesis.
4. Conclude that $P(n)$ holds for every $n\in\mathbb N_0$.

The inductive step must apply to arbitrary $k$. Establishing only $P(0)\Rightarrow P(1)$, for example, is insufficient.

```text
 P(0)       P(1)       P(2)                 P(k)       P(k+1)
  true ----- > -------- > ----- ... ----- assumed ---- > derived
  base                 same implication at each step
```

*Figure 2.4 — Induction. The base case establishes a starting point; the general inductive step propagates truth to every subsequent index.*

### 2.10.2 Example: deriving a finite sum

**Proposition 2.7.** For every $n\in\mathbb N_0$,

$$
\sum_{i=1}^{n}i=\frac{n(n+1)}{2}.
\tag{2.7}
$$

**Proof.** For $n=0$, the sum is empty and equals zero. The right-hand side is also zero, so the base case holds.

Assume the formula holds for an arbitrary $k\in\mathbb N_0$:

$$
\sum_{i=1}^{k}i=\frac{k(k+1)}{2}.
$$

Now add the next term:

$$
\begin{aligned}
\sum_{i=1}^{k+1}i
&=\sum_{i=1}^{k}i+(k+1)\\
&=\frac{k(k+1)}{2}+(k+1)\\
&=\frac{(k+1)(k+2)}{2}.
\end{aligned}
$$

This is exactly the desired expression with $n=k+1$. Therefore the inductive step holds. By induction, Equation (2.7) is true for every nonnegative integer $n$. $\square$

For $n=5$, the identity predicts $5(6)/2=15$, agreeing with $1+2+3+4+5$. This numerical check illustrates the result but is not what proves it.

### 2.10.3 Example: the size of a power set

We previously argued that a set of $n$ elements has $2^n$ subsets. Induction provides a formal justification.

**Proposition 2.8.** Every finite set $A$ with $|A|=n$ satisfies $|\mathcal P(A)|=2^n$.

**Proof.** If $n=0$, the empty set has precisely one subset, itself. Therefore $|\mathcal P(\varnothing)|=1=2^0$.

Assume every set of size $k$ has $2^k$ subsets. Let $A$ be a set of size $k+1$, choose one element $a\in A$, and let $A'=A\setminus\{a\}$.

Every subset of $A$ either excludes $a$ or includes $a$. Subsets excluding $a$ are precisely the subsets of $A'$, so there are $2^k$ of them by the inductive hypothesis. Each subset containing $a$ uniquely corresponds to a subset of $A'$ obtained by removing $a$, so there are another $2^k$.

The two groups are disjoint and exhaust all subsets. Hence

$$
|\mathcal P(A)|=2^k+2^k=2^{k+1}.
$$

The result follows by induction. $\square$

### 2.10.4 Strong induction

Sometimes proving the next case requires more than the immediately preceding case.

In **strong induction**, to establish $P(k+1)$ we may assume all previous statements $P(0),P(1),\ldots,P(k)$ hold. The argument is still an inductive argument because every use of a hypothesis concerns a smaller index.

For example, every integer $n\geq2$ can be expressed as a product of prime numbers. Here a prime is an integer greater than one whose only positive divisors are one and itself.

For the base case, 2 is prime. To prove the statement for $n>2$, assume it holds for every integer from 2 through $n-1$. If $n$ is prime, it is already a product of one prime. Otherwise, it has a factorization $n=ab$ with both $a$ and $b$ between 2 and $n-1$. By the strong inductive hypothesis, each factor is a product of primes. Multiplying those products gives a prime factorization of $n$.

This proves existence of a prime factorization, not uniqueness.

Strong induction is useful for recursive algorithms whose subproblems can have different smaller sizes rather than size exactly one less than the original problem.

### 2.10.5 Invariants in a stateful system

A mathematical **invariant** is a property that is preserved through the permitted transitions of a system, or, more specifically, a property holding throughout all reachable states from the chosen initial states.

Recall the backlog model from Chapter 1:

$$
d_t=\min(q_t+a_t,c_t),\qquad
q_{t+1}=q_t+a_t-d_t.
$$

Here $q_t$ is backlog at interval boundary $t$, $a_t$ is the arrivals during the next interval, $c_t$ is its service capacity, and $d_t$ is the number completed.

Assume $q_0\in\mathbb N_0$ and that every $a_t,c_t$ belongs to $\mathbb N_0$.

We can prove the safety invariant

$$
\forall t\in\mathbb N_0,\quad q_t\geq0.
$$

**Base case:** $q_0\geq0$ by assumption.

**Inductive step:** suppose $q_k\geq0$. Since $a_k\geq0$, the available work $q_k+a_k$ is nonnegative. The completion count $d_k$ is no larger than that available work by definition of the minimum. Thus

$$
q_{k+1}=q_k+a_k-d_k\geq0.
$$

Therefore the invariant holds by induction.

Observe that the arrival counts and service capacities need not be constant. The proof uses only their nonnegativity and the rule defining completions.

The property is a safety guarantee: the model cannot transition to a negative number of outstanding requests under the assumptions. It does not guarantee that every request will eventually complete. For instance, if the service capacity is always zero, the invariant holds but no work is completed.

We must distinguish:

- **Safety:** a prohibited state is never reached.
- **Liveness:** a desired event eventually occurs, under appropriate assumptions.

In decision systems, a safe policy may still perform badly or fail to make progress. Both kinds of properties must be specified if both matter.

### 2.10.6 Conservation as an inductive invariant

Introduce cumulative arrivals and departures at the boundary $t$:

$$
A_t=\sum_{i=0}^{t-1}a_i,\qquad D_t=\sum_{i=0}^{t-1}d_i,
$$

with $A_0=D_0=0$.

We wish to prove

$$
q_t+D_t=q_0+A_t
\tag{2.8}
$$

for every $t\in\mathbb N_0$.

At $t=0$ the equality becomes $q_0=q_0$.

Assume it holds at $k$. The balance equation gives

$$
\begin{aligned}
q_{k+1}+D_{k+1}
&=(q_k+a_k-d_k)+(D_k+d_k)\\
&=q_k+D_k+a_k\\
&=q_0+A_k+a_k\\
&=q_0+A_{k+1}.
\end{aligned}
$$

The invariant follows by induction. Chapter 1 derived the same identity by cancellation in a sum; here we see the complementary state-transition view.

A conservation law can guide the design of runtime assertions, but the mathematical argument is valid only to the extent that the actual implementation and system follow the stated model. A duplicated completion event, a rejected request counted as accepted, or integer overflow can invalidate the correspondence between the program and the mathematics.

## 2.11 Existence, uniqueness and scope

Sometimes our goal is not to prove a universal inequality, but to prove that a solution exists.

A **constructive existence proof** provides a witness or a procedure for obtaining one. For example, to show that there exists an integer whose square is 16, we can exhibit 4.

Some mathematical existence proofs establish that a witness must exist without constructing it. We will encounter more meaningful examples when studying analysis and optimization.

Uniqueness requires a separate argument. A solution to $x^2=16$ over the integers is not unique, since both 4 and $-4$ satisfy the equation. Over the nonnegative integers, however, the solution is unique. If $x\geq0$, the equation implies $(x-4)(x+4)=0$, so either $x=4$ or $x=-4$. The second is excluded by the domain.

An existence-and-uniqueness proof can therefore have two parts:

1. Exhibit or establish the existence of a solution.
2. Show that any two solutions must be equal.

### An early optimization theorem

Let $\mathcal F$ be a nonempty finite feasible set, and suppose we assign a real score $v(B)$ to every $B\in\mathcal F$.

Then there exists at least one $B^*\in\mathcal F$ such that

$$
\forall B\in\mathcal F,\quad v(B^*)\geq v(B).
$$

Why? Since $\mathcal F$ is finite and nonempty, its scores form a finite nonempty collection of real numbers. We can inspect them in sequence, retaining a candidate with the greatest score seen so far. Once the collection has been traversed, a retained candidate has score at least as large as every score in the collection.

This argument establishes existence. It does not prove uniqueness: two candidates might have the same maximum score. It also does not establish that enumeration is computationally practical.

The conditions are essential. For $\mathcal F=\{x\in\mathbb R:0<x<1\}$ and score $v(x)=x$, there is no maximum. For every feasible $x$, the number $(1+x)/2$ is feasible and strictly greater than $x$.

The absence of a maximum is not the same as the absence of an upper bound. The value 1 bounds the scores above but is not attained by a feasible candidate. Chapter 3 and subsequent analysis chapters will make this distinction more precise. Volume II will investigate mathematical conditions for optimization problems to attain solutions.

## 2.12 Computational laboratory: a verified batch selector

We now bring sets, logic, relations and proof together in a small model of a resource-constrained scheduler. Our objective is to understand how formal definitions determine the software we must write.

The example is synthetic. It does not describe measured GPU behavior or the complete specification of an inference engine.

### 2.12.1 Model the decision space

Let the request universe be

$$
U=\{r_1,r_2,r_3,r_4,r_5\}.
$$

Each request has a readiness flag, a nonnegative integer memory requirement $m(r)$, a nonnegative integer service cost $k(r)$ and an integer value $v(r)$.

| Request | Ready? | Memory units | Token units | Value |
|---|---|---:|---:|---:|
| $r_1$ | Yes | 4 | 3 | 8 |
| $r_2$ | Yes | 3 | 5 | 7 |
| $r_3$ | No | 2 | 2 | 9 |
| $r_4$ | Yes | 5 | 2 | 10 |
| $r_5$ | Yes | 2 | 4 | 6 |

Assume that readiness and resource requirements remain unchanged during the decision, that the costs and values are additive, that every selected request is processed once in the interval, and that the memory and token budgets refer only to the resources available for this selection. Let the budgets be $M=7$ and $K=7$ units.

Define the ready set $R=\{r\in U:r\text{ is ready}\}$. The feasible family is

$$
\mathcal F=
\left\{B\in\mathcal P(U):
B\subseteq R
\ \land\
\sum_{r\in B}m(r)\leq M
\ \land\
\sum_{r\in B}k(r)\leq K
\right\}.
\tag{2.9}
$$

Let the score of a batch be $V(B)=\sum_{r\in B}v(r)$.

Our problem is to find a feasible batch whose score is at least as high as every other feasible batch. We can express the requirement using quantifiers:

$$
\exists B^*\in\mathcal F,\quad
\forall B\in\mathcal F,\quad V(B^*)\geq V(B).
\tag{2.10}
$$

The asterisk marks a chosen maximizer; it does not imply uniqueness. The existence proof from Section 2.11 applies: the feasible family is finite and contains the empty set because both budgets are nonnegative. Thus at least one maximizing batch exists.

### 2.12.2 Enumerate a small instance

Each of the five requests can be included or excluded, giving $2^5=32$ possible batches. Requiring readiness reduces the candidates to the 16 subsets of $R$. The budget constraints reduce the feasible family further.

The feasible batches are:

| Batch | Memory | Tokens | Score |
|---|---:|---:|---:|
| $\varnothing$ | 0 | 0 | 0 |
| $\{r_1\}$ | 4 | 3 | 8 |
| $\{r_2\}$ | 3 | 5 | 7 |
| $\{r_4\}$ | 5 | 2 | 10 |
| $\{r_5\}$ | 2 | 4 | 6 |
| $\{r_1,r_5\}$ | 6 | 7 | 14 |
| $\{r_4,r_5\}$ | 7 | 6 | 16 |

All other two-request subsets of $R$ exceed at least one budget, and every subset with three or more ready requests exceeds the memory budget. Every candidate containing $r_3$ violates readiness.

The unique maximizer for these specific data is $\{r_4,r_5\}$ with score 16. Although $r_3$ has an attractive value relative to its costs, it is not ready and is therefore excluded. Optimization occurs *within* the feasible set.

### 2.12.3 Translate the definition into code

We use Python's immutable `frozenset` to represent batches. Unlike a list, it matches the intended semantics of excluding duplicate request identifiers and ignoring order.

The following complete program uses only the Python standard library.

```python
from dataclasses import dataclass
from itertools import combinations


@dataclass(frozen=True)
class Request:
    ready: bool
    memory: int
    tokens: int
    value: int


REQUESTS = {
    "r1": Request(True, 4, 3, 8),
    "r2": Request(True, 3, 5, 7),
    "r3": Request(False, 2, 2, 9),
    "r4": Request(True, 5, 2, 10),
    "r5": Request(True, 2, 4, 6),
}


def powerset(ids):
    items = tuple(sorted(set(ids)))
    for size in range(len(items) + 1):
        for subset in combinations(items, size):
            yield frozenset(subset)


def validate(requests, memory_budget, token_budget):
    if type(memory_budget) is not int or type(token_budget) is not int:
        raise TypeError("Budgets must be integers")
    if memory_budget < 0 or token_budget < 0:
        raise ValueError("Budgets must be nonnegative")
    for request in requests.values():
        if type(request.ready) is not bool:
            raise TypeError("Readiness must be Boolean")
        if any(type(x) is not int for x in
               (request.memory, request.tokens, request.value)):
            raise TypeError("Costs and values must be integers")
        if request.memory < 0 or request.tokens < 0:
            raise ValueError("Resource costs must be nonnegative")


def feasible(batch, requests, memory_budget, token_budget):
    if not batch <= requests.keys():
        return False
    return (
        all(requests[r].ready for r in batch)
        and sum(requests[r].memory for r in batch) <= memory_budget
        and sum(requests[r].tokens for r in batch) <= token_budget
    )


def score(batch, requests):
    return sum(requests[r].value for r in batch)


def select_batch(requests, memory_budget, token_budget):
    validate(requests, memory_budget, token_budget)
    best = frozenset()
    for batch in powerset(requests):
        if feasible(batch, requests, memory_budget, token_budget):
            if score(batch, requests) > score(best, requests):
                best = batch
    return best


if __name__ == "__main__":
    result = select_batch(REQUESTS, 7, 7)
    print("Batch:", ", ".join(sorted(result)))
    print("Score:", score(result, REQUESTS))
```

Expected output:

```text
Batch: r4, r5
Score: 16
```

The expression `batch <= requests.keys()` first checks that all selected identifiers belong to the request universe. The call to `all` represents a universal quantifier over the finite batch. Each call to `sum` represents a mathematical summation. The Boolean conjunction implements exactly the three conditions in Equation (2.9), once membership in the universe is established.

Calling `validate` before enumeration prevents negative resource costs from violating our explicitly stated model assumptions. The code assumes that the input mapping has string identifiers and `Request` values, and that no concurrent mutation of the mapping occurs during the call. A production implementation needs to enforce or otherwise ensure those representations and snapshot semantics too.

The empty set is the initial best batch. It is feasible even when all requests are unready because `all` over an empty collection is true and both empty sums are zero. Negative values are allowed; if all nonempty feasible batches have negative scores, retaining the empty batch is correct for this objective.

When scores tie, this implementation keeps the first encountered maximizer in increasing cardinality and lexicographic identifier enumeration order. This tie-break is a software design choice, not a consequence of Equation (2.10).

### 2.12.4 Prove the algorithm's correctness

Rather than relying only on the example output, consider the loop invariant:

> After inspecting any number of enumerated candidates, the stored batch is feasible and its score is at least as large as those of all feasible candidates inspected so far.

Initially, the stored batch is empty. It is feasible and no candidate has been inspected, so the invariant holds.

Assume it holds before a new batch $B$ is processed.

- If $B$ is infeasible, the stored candidate is unchanged. No new feasible candidate needs to be compared.
- If $B$ is feasible and has score no greater than the stored candidate, retaining the latter preserves the invariant.
- If $B$ is feasible and has a greater score, replacing the stored candidate produces a feasible batch whose score is greater than the previous best, hence greater than every previously encountered feasible score.

The invariant holds after each iteration. Since the number of subsets is finite, the loop terminates. The enumeration contains every subset exactly once: `combinations` lists all choices of each size from a deduplicated sequence of identifiers, and each subset has one size. When the loop finishes, the stored candidate is feasible and its score is at least as large as every feasible candidate's score.

The algorithm therefore solves Equation (2.10) for every finite, valid input meeting the specified assumptions.

Note the scope of the conclusion. It proves correctness for the mathematical search problem and the stated behavior of the code's operations. It does not prove that additive memory or token costs accurately model a physical accelerator.

### 2.12.5 Test specification properties

Append the following test code after the program or place it in a separate module that imports the definitions.

```python
def test_selector():
    requests = REQUESTS
    candidates = list(powerset(requests))
    valid = [b for b in candidates
             if feasible(b, requests, 7, 7)]

    assert len(candidates) == 32
    assert len(set(candidates)) == len(candidates)
    assert len(valid) == 7

    batch = select_batch(requests, 7, 7)
    assert batch == frozenset({"r4", "r5"})
    assert feasible(batch, requests, 7, 7)
    assert all(score(batch, requests) >= score(b, requests)
               for b in valid)

    # Downward closure of this feasible family.
    for b in valid:
        for subset in powerset(b):
            assert feasible(subset, requests, 7, 7)

    # Empty and all-unready instances.
    assert select_batch({}, 0, 0) == frozenset()
    assert select_batch({"x": Request(False, 0, 0, 100)}, 0, 0) == frozenset()

    # Exact equality with the two resource limits is admissible.
    assert feasible(frozenset({"r1", "r5"}), requests, 6, 7)
    assert not feasible(frozenset({"r3"}), requests, 7, 7)
    assert not feasible(frozenset({"unknown"}), requests, 7, 7)

    # Negative values do not require selecting a nonempty batch.
    assert select_batch({"x": Request(True, 1, 1, -2)}, 1, 1) == frozenset()

    # Invalid model parameters are rejected.
    try:
        select_batch({"x": Request(True, -1, 1, 2)}, 7, 7)
    except ValueError:
        pass
    else:
        raise AssertionError("negative resource cost was accepted")


test_selector()
```

The optimum test compares the selected batch with all feasible batches in this particular instance. That is an exhaustive finite check, but it uses the same feasibility function as the selector; an error shared by both could escape the test. The independently determined expected count and answer provide additional checks. Testing other inputs and independent formulations is still worthwhile.

The downward-closure test checks an implication proved in Proposition 2.2. It applies here to both nonnegative additive constraints, and readiness is preserved when members are removed from a ready batch.

An invariant proof reasons over arbitrary iterations; tests examine specified executions. Neither replaces the need to verify that the actual runtime respects the inputs and transitions assumed by the proof.

### 2.12.6 Complexity and alternatives

For $n=|U|$, the algorithm enumerates $2^n$ candidate subsets. Evaluating the constraints and score for a batch of size at most $n$ uses at most a number of membership checks and arithmetic operations proportional to $n$. Under a unit-cost model for those operations, worst-case time is $O(n2^n)$, excluding the initial sorting and assuming expected constant-time identifier lookups.

The generator does not store the entire power set. It retains its input sequence, a current subset and the best batch, each with size at most proportional to $n$. The laboratory's test code does materialize the candidates, so it should not be used on large instances.

Filtering unready requests before enumeration is an immediate improvement justified by Equation (2.9). The number of considered subsets becomes $2^{|R|}$.

Another possibility is to recursively construct candidate subsets and stop exploring a branch once its resource consumption exceeds a budget. The downward-closure proof justifies that pruning when all resource costs are nonnegative. This avoids examining many unusable supersets, although worst-case complexity can remain exponential.

Volume II will study more systematic optimization formulations. Notice that we have already separated the problem specification from the solution procedure: the feasible family and objective remain meaningful even if we replace exhaustive enumeration with an entirely different algorithm.

### Laboratory tasks

1. Run the selector and verify the feasible batches manually against the table. Change the memory budget to 9 and recompute the optimum.
2. Modify the program to enumerate only ready requests. Verify that it agrees with the original on every memory and token budget in the integer range from 0 to 15 for the fixed request table.
3. Add a constraint requiring a batch to contain no more than two requests. Determine and prove whether downward closure is preserved.
4. Replace that constraint with a *minimum* batch size of two. Change the selector so that it can report infeasibility rather than incorrectly initialize its best solution to an infeasible empty batch.
5. Implement the recursive pruning method described above. Explain which proof justifies each early exit and which assumptions are necessary.
6. Construct an instance with two optimal batches and specify an explicit deterministic tie-break. Explain the distinction between uniqueness of the optimal mathematical score and uniqueness of the returned decision.

Do not start the fourth task by merely adding a Boolean condition. Think about which existing proof assumptions will fail. A mathematically legitimate extension of a model often requires redesigning the implementation.

## 2.13 Common mistakes and how to diagnose them

| Mistake | Example or consequence | Corrective question |
|---|---|---|
| Confusing $\in$ with $\subseteq$ | Treating a request and a singleton batch as the same object | Is the operand an element or a collection? |
| Omitting the universe | Complement of “ready” without saying which requests are candidates | Relative to what set? |
| Confusing union and intersection | Accepting requests meeting either requirement when both are mandatory | Do I mean inclusive OR or AND? |
| Assuming an implication is reversible | Treating sufficient memory as a complete guarantee of admissibility | Was the reverse implication separately established? |
| Reversing quantifiers | Assuming one common configuration exists because each demand can be served by some configuration | May the witness depend on the universally quantified variable? |
| Negating quantifiers incorrectly | Interpreting “not all succeed” as “all fail” | Does the negation require one counterexample or every element? |
| Treating a finite test as a universal proof | Checking an invariant over ten simulation steps | Does the argument apply to all allowable transitions? |
| Forgetting a proof hypothesis | Applying nonnegative-cost pruning after introducing arbitrary signed contributions | Which assumptions were used at each step? |
| Assuming feasibility implies progress | The empty selection is safe but performs no work | Is a liveness or performance condition also required? |
| Confusing existence and uniqueness | Selecting one optimizer and declaring it the only optimizer | Have all possible solutions or their equality been considered? |

Mathematical mistakes are often easier to diagnose once the domain, quantifiers, assumptions and conclusion are written separately. In your own work, make this separation a deliberate part of model development.

## Chapter summary

Set theory gives us a language for defining domains, constructing candidate collections and describing constraints. Relations describe the permitted associations among elements. Equivalence relations organize objects into classes, while orders enable meaningful comparisons without requiring every pair to be comparable.

Logic specifies what must be true of objects and systems. The distinction between a statement and its converse is essential; so is the distinction between universal and existential quantification. The order and negation of quantifiers change the meaning of a mathematical specification.

Proofs establish conclusions under stated hypotheses. Direct reasoning expands definitions, contraposition changes the direction of an equivalent implication, contradiction demonstrates impossibility, and case analysis separates exhaustive alternatives. Mathematical induction establishes statements indexed by integers and invariants over state transitions. Counterexamples expose false universal claims.

The batch-selection example demonstrates how these ideas fit together. We defined a finite universe, its feasible subsets and an objective; established existence of an optimum; constructed an exhaustive search algorithm; and justified its correctness through a loop invariant. In future chapters, the mathematical machinery will become more sophisticated, but this reasoning structure will remain fundamental.

## Exercises

Attempt these exercises before consulting the hints. In the proof exercises, clearly identify the domain, hypotheses and required conclusion. A numerical example alone is not an acceptable proof of a universal claim.

### A. Sets and representations

**2.1** Let $U=\{1,2,3,4,5,6,7,8\}$, $A=\{1,2,5,7\}$ and $B=\{2,4,5,8\}$. Compute $A\cup B$, $A\cap B$, $A\setminus B$, $B\setminus A$, $A^c$ and $A\triangle B$.

**2.2** Write each set using set-builder notation: (a) nonnegative integers less than 15; (b) integers divisible by 5; (c) real numbers strictly greater than negative 2 and at most 3.

**2.3** List the elements of $\mathcal P(\{x,y,z\})$. Which of the following belong to the power set: $x$, $\{x\}$, $\varnothing$, $\{x,y,z\}$?

**2.4** Suppose two independent feature flags each have three possible configurations, and a worker count can be one of four positive integers. How many configurations are in their Cartesian product? Explain how constraints might reduce that number.

**2.5** Of 80 requests, 45 are ready for prefill and 50 have sufficiently low memory requirements. If 29 satisfy both conditions, how many satisfy at least one? How many satisfy neither?

**2.6** Given $U=\{1,2,3,4,5,6\}$, design a partition with three nonempty blocks. Then construct three subsets whose cardinalities sum to 6 but which do not partition $U$.

### B. Relations and order

**2.7** On the integers define $aRb$ if $a-b$ is divisible by 3. Prove that $R$ is an equivalence relation. Describe its equivalence classes.

**2.8** On the positive integers define $aRb$ if $a$ divides $b$. Determine whether $R$ is reflexive, symmetric, antisymmetric, transitive and total.

**2.9** Construct a compatibility relation between four jobs and three workers such that each job has a compatible worker, but no worker is compatible with every job.

**2.10** For four hypothetical configurations with latency-energy pairs $(5,8)$, $(6,6)$, $(4,10)$ and $(8,9)$, identify the pairs not strictly dominated by another pair in the given collection, where domination means no larger cost in either coordinate and a strictly smaller cost in at least one coordinate.

### C. Logic and quantifiers

**2.11** Construct truth tables for $(P\Rightarrow Q)\Rightarrow P$ and $(P\land Q)\lor(\neg P\land Q)$. Which proposition is logically equivalent to the latter?

**2.12** Write the converse, inverse and contrapositive of “If an integer is divisible by 6, then it is divisible by 3.” Determine the truth of each.

**2.13** Translate into quantified statements: (a) no active request has a negative remaining token count; (b) at least one candidate exceeds its deadline; (c) every ready request has at least one compatible worker.

**2.14** Negate each statement, moving the negation inside all quantifiers:

a. $\forall x\in\mathbb R,\ x^2\geq 0$.

b. $\exists x\in\mathbb R,\ x^2<0$.

c. $\forall j\in J,\exists w\in W,\ C(j,w)$.

**2.15** Over $\mathbb N$, consider $\forall n\exists m,\ m>n$ and $\exists m\forall n,\ m>n$. Determine their truth and explain the difference between their witness requirements.

**2.16** A service permits a request only if its identity is authenticated. Does authentication imply permission? Does denial of permission imply failure of authentication? Explain.

### D. Proof techniques

**2.17** Prove, directly, that the sum of two odd integers is even.

**2.18** Prove that if $A\subseteq B$ and $B\subseteq C$, then $A\subseteq C$.

**2.19** Establish $(A\cup B)^c=A^c\cap B^c$ by proving both inclusions.

**2.20** Prove by contraposition that if the product of two integers is odd then both integers are odd.

**2.21** Prove by contradiction that no integer is simultaneously even and odd.

**2.22** Prove by cases that $|x|\geq x$ for every real $x$, using $|x|=x$ for nonnegative $x$ and $|x|=-x$ for negative $x$.

**2.23** Find a counterexample to each universal claim:

a. If $A\cap B=\varnothing$, then either $A=\varnothing$ or $B=\varnothing$.

b. If $A\cup B=A\cup C$, then $B=C$.

c. If a feasible batch has the greatest number of requests, it must also have the highest total value.

**2.24** Let $x,y\in\mathbb R$ with $x>0$ and $y>0$. Prove $xy>0$. Identify why the conclusion cannot be generalized to arbitrary pairs of real numbers.

### E. Induction and invariants

**2.25** Prove by induction that $1+3+5+\cdots+(2n-1)=n^2$ for every positive integer $n$.

**2.26** Prove by induction that $2^n\geq n+1$ for every $n\in\mathbb N_0$.

**2.27** Consider the recurrence $x_{t+1}=2x_t$ with $x_0=3$. Use induction to prove $x_t=3\cdot2^t$ for every nonnegative integer $t$.

**2.28** Consider a warehouse with stock $s_t\in\mathbb N_0$ and deliveries $a_t\in\mathbb N_0$. Its shipments satisfy $0\leq d_t\leq s_t+a_t$ and the stock update is $s_{t+1}=s_t+a_t-d_t$. Prove nonnegative stock using induction. Which assumptions would fail if the reported shipments were greater than the available stock?

**2.29** Consider a system with state $x_t\in\{0,1,2,3\}$ and update $x_{t+1}=\min(x_t+1,3)$, starting at 0. Prove that it never exceeds 3. Does the invariant alone prove it eventually reaches 3? Prove the latter statement separately.

### F. Modelling and computation

**2.30** Define a feasible set of worker assignments where every job is assigned to exactly one compatible worker, and each worker is assigned at most two jobs. Express the constraints using quantified statements, sets and cardinality.

**2.31** Let $B$ be a valid batch under two additive nonnegative resource budgets. Prove the downward-closure property for both budgets together. Then introduce a minimum-score requirement and construct a counterexample to downward closure.

**2.32** Rewrite Equation (2.9) using a binary membership variable $x_r\in\{0,1\}$ for each $r\in U$. Explain how it encodes the readiness condition without selecting any unready request.

**2.33** Build a small program to evaluate logical expressions involving three Boolean variables and enumerate all truth assignments. Use it to detect whether two expressions are equivalent for all eight assignments.

**2.34** Implement the recursive batch enumeration and pruning method proposed in the laboratory. Compare the number of visited states against exhaustive enumeration across several synthetic budgets. Prove that the pruned branches contain no feasible decision; do not conclude from a few matching examples alone.

**2.35** In a battery dispatch model, let $D$ be a finite set of possible demands and $A$ a finite set of dispatch choices, with a predicate $F(d,a)$ for feasibility. Construct a small synthetic instance where every demand has a feasible dispatch decision, but no single decision works for all demands. Explain what additional information is needed to choose a demand-dependent action in practice.

### Selected hints

- **2.5:** Count the intersection once, not twice.
- **2.7:** Write $a-b=3k$ for an integer $k$. For transitivity, add two such differences.
- **2.8:** If $a$ and $b$ are positive and each divides the other, compare their sizes.
- **2.14:** Each time a negation crosses a quantifier, swap $\forall$ and $\exists$. Negate the final predicate.
- **2.19:** Fix an arbitrary element of the ambient universe, and translate its membership in the left and right sides into logical conditions.
- **2.20:** Consider the contrapositive of the conjunction in the conclusion. What happens if either factor is even?
- **2.21:** If $n=2k=2l+1$, what would this imply about the integer $k-l$?
- **2.25:** The next term after the first $k$ odd integers is $2k+1$.
- **2.29:** Separate safety from eventual reachability. Compute the first few transitions, then justify the general behavior.
- **2.31:** For the second part, removing a positive-value member of a batch may decrease its score below a required threshold.
- **2.32:** If $h_r$ is 1 for ready and 0 otherwise, compare $x_r$ with $h_r$.
- **2.34:** Use the nonnegativity of resource costs to reason about every extension of an already infeasible partial batch.

## Further reading

1. Wasserman, Larry. *All of Statistics: A Concise Course in Statistical Inference*. Springer, 2004. Section 1.2, “Sample Spaces and Events,” pp. 3–5. For set operations, partitions and indicator functions as the foundations of probability.
2. Ross, Sheldon M. *A First Course in Probability*. 8th ed., Pearson Prentice Hall, 2010. Sections 2.2–2.3, especially the treatment of set operations and De Morgan's laws in Section 2.2. For applying set theory to the space of possible outcomes.
3. Higham, Nicholas J., ed. *The Princeton Companion to Applied Mathematics*. Princeton University Press, 2015. Article I.2, “The Language of Applied Mathematics,” especially Sections 1 and 7. For notation and the role of sets in applied mathematics, including the transition toward geometric properties of sets.

These references complement the development of mathematical notation and collections in the chapter. The proof examples, scheduler formulation, figures, exercises and computational laboratory are original teaching material for this series rather than reproductions of examples from those texts.

## Looking ahead

Having learned how to define collections precisely and establish relationships among them, we are ready to investigate the objects that populate much of mathematics: numbers and functions.

Chapter 3 will deepen our understanding of number systems, domains, mappings and functions. We will see how a function differs from a general relation, how its domain constrains permissible inputs and how functions can be composed to represent transformations. This will establish the foundation for calculus, linear algebra and the mathematical representation of dynamic systems.
