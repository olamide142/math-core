# Chapter 5 — Vectors and Vector Spaces

> A long list of numbers becomes useful mathematics when we understand what can be combined, what is independent, and what each direction means.

*Mathematical Systems and Optimization — Volume I: Mathematical Foundations*

## Learning objectives

By the end of this chapter, you should be able to:

- Distinguish scalars, points, displacement vectors and abstract vectors.
- Interpret vectors geometrically and represent them as ordered collections of coordinates.
- Perform vector addition, subtraction, scalar multiplication and linear combinations.
- Define a vector space over a field and verify its axioms.
- Determine whether a subset is a subspace, and distinguish subspaces from affine and convex sets.
- Compute and interpret spans, assess linear independence and identify redundant directions.
- Construct bases, explain dimension, and find coordinates in different bases.
- Use dot products, inner products, norms, distances, angles and orthogonality to describe vector geometry.
- Derive orthogonal projections and construct orthonormal bases using Gram–Schmidt.
- Implement a small vector library and use it to approximate a multidimensional system observation within a chosen subspace.

Chapters 1–4 developed mathematical reasoning, sets, functions and discrete structures. This chapter begins our study of linear algebra. Its purpose is to understand collections of quantities not merely as data stored together, but as objects on which we can perform meaningful mathematical operations.

The next chapter will explain matrices and linear transformations. For now, we focus on vectors, the spaces containing them and their geometric and algebraic properties.

## 5.1 Why vectors exist

Imagine observing a computing server at three different times. A simplified state consists of three quantities:

- pending requests;
- active workers;
- memory usage in gigabytes.

At one observation, the state is

$$
s_0=(80,4,12).
$$

At another,

$$
s_1=(110,5,14).
$$

At a third,

$$
s_2=(65,3,10).
$$

The three entries of each state belong together because they describe the same system at a particular instant. We could store them separately in a program, but the mathematical representation lets us reason about them as a single object.

For example, the change between the first and second observations is

$$
s_1-s_0=(30,1,2).
$$

The workload grew by 30 requests, one additional worker became active, and memory usage increased by two gigabytes.

The difference is meaningful coordinate by coordinate. But adding the three entries of $(30,1,2)$ to produce 33 is not automatically meaningful: the entries have different units.

Now consider two workload types whose resource requirements are represented using dimensionless normalized resource units:

$$
u=(3,1,2),\qquad v=(1,4,1).
$$

Suppose one request of type $u$ contributes three units of computation, one unit of memory demand and two units of communication demand. A request of type $v$ contributes different amounts.

Under an additive model, processing two requests of the first type and three of the second has combined requirement

$$
2u+3v
=2(3,1,2)+3(1,4,1)
=(9,14,7).
$$

This operation combines resource profiles according to the quantities selected. It is a **linear combination**.

Linear combinations are one of the central structures in mathematics. They appear when we aggregate the resources used by tasks, decompose a signal into elementary patterns, express a physical state using independent coordinates, or combine decisions from a collection of possible directions.

In later volumes, optimization will often amount to selecting the coefficients of a linear combination, subject to constraints.

This chapter asks:

1. What makes an object a vector?
2. What does it mean for a collection of vectors to form a space?
3. When does a vector contain genuinely new information relative to a collection of other vectors?
4. How can we describe a high-dimensional object using a smaller set of meaningful directions?
5. How do we measure the approximation error when the description is incomplete?

These questions arise across applied mathematics, numerical computation, artificial intelligence, control theory, financial modelling and advanced computing.

## 5.2 Scalars, coordinates and geometric vectors

### 5.2.1 Scalars and vectors

A **scalar** is a single number drawn from an appropriate field, such as the real numbers. Scalars represent quantities such as a temperature, a duration, a cost coefficient or an amount of scaling.

A **vector** is an element of a vector space. This general definition will be made precise in Section 5.4.

For the moment, consider vectors represented by ordered tuples of real numbers:

$$
x=(x_1,x_2,\ldots,x_n).
$$

The collection of all such tuples is

$$
\mathbb R^n
=\underbrace{\mathbb R\times\cdots\times\mathbb R}_{n\text{ copies}}.
$$

The subscript $i$ in $x_i$ identifies the $i$th coordinate. The superscript $n$ in $\mathbb R^n$ identifies the number of coordinates, not an exponent applied to an individual number.

For example,

$$
x=(2,-1,4)\in\mathbb R^3.
$$

We may write the same coordinate vector vertically:

$$
x=\begin{pmatrix}2\\-1\\4\end{pmatrix}.
$$

Throughout the linear algebra chapters, column-vector notation will be the usual convention whenever matrix operations are involved. Horizontal tuples are used when introducing examples or when no ambiguity arises.

A vector with a single coordinate is an element of $\mathbb R^1$, which can naturally be identified with $\mathbb R$.

Two coordinate vectors in the same $\mathbb R^n$ are equal if and only if their corresponding coordinates are equal.

Unlike a set, a vector preserves order and multiplicity. In particular,

$$
(2,3)\ne(3,2).
$$

When the first coordinate represents computation and the second memory, reversing them may change the meaning of the entire model.

### 5.2.2 Points and displacement vectors

In elementary geometry, we often draw a vector as an arrow.

Suppose point $A$ has coordinates $(1,1)$ and point $B$ has coordinates $(4,3)$. The displacement from $A$ to $B$ is

$$
\overrightarrow{AB}=B-A=(4-1,3-1)=(3,2).
$$

This displacement tells us how far to move in each coordinate direction.

The same vector may be drawn from the origin to the point $(3,2)$. It may also be drawn from any other point, as long as its displacement remains $(3,2)$.

```text
 y
 4 |
 3 |               B (4,3)
 2 |         . . >
 1 |   A (1,1)
 0 +----------------------- x
       1   2   3   4
```

*Figure 5.1 — A displacement vector between two points. The coordinates of the displacement are obtained by subtracting the starting point from the ending point.*

A point identifies a location. A displacement identifies a change in location. Choosing an origin allows us to represent locations using position vectors, but the conceptual distinction remains useful.

For example, subtracting two temperature observations gives a temperature change. Adding position vectors relative to a chosen origin is mathematically defined, yet adding physical locations is not always a meaningful operation without specifying what it represents.

The same care is required when interpreting state vectors in real-world models.

### 5.2.3 Vectors in higher dimensions

We can visualize vectors in one, two or three dimensions relatively easily. Higher-dimensional vectors are defined using the same coordinate structure even when they cannot be represented directly in a spatial drawing.

Consider a normalized workload feature vector

$$
x=(0.8,0.4,0.7,0.2,0.6)\in\mathbb R^5.
$$

Its entries might represent computation demand, memory pressure, bandwidth utilization, queue occupancy and the proportion of active requests of a particular type.

A five-dimensional vector does not imply the physical existence of five spatial directions. It describes five coordinates in a mathematical representation.

An important distinction is between the number of features used to describe an observation and the number of independent directions in the space containing all possible observations. If some coordinates are constrained by linear relationships, the effective linear dimension may be smaller than the number of stored coordinates.

We will return to that distinction when studying bases and dimension.

## 5.3 Vector arithmetic and linear combinations

### 5.3.1 Addition and subtraction

Let $u=(u_1,\ldots,u_n)$ and $v=(v_1,\ldots,v_n)$ be elements of $\mathbb R^n$. Their sum is defined coordinatewise:

$$
u+v=(u_1+v_1,\ldots,u_n+v_n).
$$

For example,

$$
(2,1)+(1,3)=(3,4).
$$

Geometrically, vector addition can be interpreted by placing the start of the second displacement at the endpoint of the first displacement.

```text
              u + v
                  *
                 /|
                / |
               /  | v
              /   |
 origin  *--------*
              u
```

*Figure 5.2 — The tip-to-tail interpretation of vector addition. The resultant displacement is the sum of the two individually applied displacements. The schematic shows a special case with perpendicular directions.*

The subtraction $u-v$ is defined as $u+(-v)$, giving

$$
u-v=(u_1-v_1,\ldots,u_n-v_n).
$$

For example,

$$
(2,1)-(1,3)=(1,-2).
$$

The zero vector is

$$
0=(0,\ldots,0).
$$

It acts as the additive identity: $u+0=u$.

The additive inverse $-u$ satisfies $u+(-u)=0$.

Coordinatewise arithmetic requires compatible coordinate meanings and dimensions. Adding a two-dimensional vector to a three-dimensional vector is not defined by ordinary vector addition. A program that silently truncates or broadcasts such operands may implement a different operation, not the mathematical operation we intended.

### 5.3.2 Scalar multiplication

For a scalar $a\in\mathbb R$ and a vector $u=(u_1,\ldots,u_n)$, define

$$
au=(au_1,\ldots,au_n).
$$

For example, with $u=(2,1)$,

$$
3u=(6,3),\qquad
-u=(-2,-1),\qquad
\tfrac12u=(1,0.5).
$$

Geometrically, multiplication by a positive scalar scales the vector while preserving its direction. A negative scalar reverses its direction and scales its magnitude by the scalar's absolute value. Multiplication by zero produces the zero vector, which has no distinguished direction.

Scaling is not the same thing as adding a scalar to each coordinate. The vector-space operations are vector addition and scalar multiplication. An expression such as $u+3$ needs an additional convention or representation to be meaningful.

### 5.3.3 Linear combinations

Given vectors $v_1,\ldots,v_k$ in the same vector space and scalars $a_1,\ldots,a_k$, the expression

$$
a_1v_1+\cdots+a_kv_k
=\sum_{i=1}^k a_iv_i
\tag{5.1}
$$

is a **linear combination** of those vectors.

For example, let

$$
v_1=(1,2),\qquad v_2=(3,-1).
$$

Then

$$
2v_1-v_2=(2,4)-(3,-1)=(-1,5).
$$

The coefficients are scalars. They determine how much of each vector contributes to the result.

This construction has two complementary interpretations.

- Given the coefficients, compute the resulting vector.
- Given a desired vector, determine whether suitable coefficients exist.

The first is a forward combination problem. The second is a representation problem and may require solving a system of equations.

Consider

$$
v_1=(1,1),\qquad v_2=(1,-1),\qquad x=(5,1).
$$

Can we find $a,b\in\mathbb R$ such that $x=av_1+bv_2$?

Equating coordinates gives

$$
a+b=5,
\qquad a-b=1.
$$

Adding the two equations yields $2a=6$, so $a=3$. Substitution gives $b=2$. Thus

$$
x=3(1,1)+2(1,-1).
$$

The coordinates of the outcome depend on the chosen reference directions. We will formalize this idea using bases.

### 5.3.4 Linearity and superposition

Vector operations preserve useful algebraic structure. For real coordinate vectors,

$$
a(u+v)=au+av,
$$

$$
(a+b)u=au+bu,
$$

$$
a(bu)=(ab)u.
$$

These properties follow because the corresponding scalar identities hold in each coordinate.

They justify the mathematical principle of combining contributions by addition and scaling.

Suppose a system is modelled by a mapping $T$ satisfying

$$
T(au+bv)=aT(u)+bT(v)
$$

for every allowable pair of vectors and scalar coefficients. Such a mapping is linear. Under that assumption, the response to a combined input is the corresponding combination of the responses to its components. This is commonly called **superposition**.

However, a system does not become linear merely because its inputs are vectors. A memory limit, saturated throughput, nonlinear interaction or changing service rate may violate superposition.

For example, the capacity model from Chapter 3,

$$
Q(n)=\min(30n,150),
$$

does not preserve arbitrary addition. For $n_1=n_2=4$,

$$
Q(8)=150\ne Q(4)+Q(4)=240.
$$

Choosing vectors as a representation does not establish that the system's governing relationships are linear. That is a separate mathematical or empirical question.

## 5.4 Abstract vector spaces

### 5.4.1 Why generalize beyond coordinate arrays?

So far, a vector has been represented by a tuple of numbers. But consider two polynomials,

$$
p(t)=1+2t,\qquad q(t)=3-t.
$$

Their sum is

$$
(p+q)(t)=4+t.
$$

Multiplying $p$ by a scalar gives

$$
(2p)(t)=2+4t.
$$

The objects being added and scaled are functions, not merely numerical tuples. Their operations nevertheless satisfy the same structural properties as those of coordinate vectors.

This observation motivates an abstract definition.

A **vector space** over a field $\mathbb F$ is a nonempty set $V$ equipped with vector addition and scalar multiplication satisfying specified axioms. In this chapter, $\mathbb F$ is usually $\mathbb R$, with occasional examples over $\mathbb C$.

The field provides the scalars. The vector space provides the objects to be combined. A vector is any member of that space, even if its representation is a function, a polynomial or a more complicated mathematical object.

### 5.4.2 The vector-space axioms

Vector addition is an operation from $V\times V$ to $V$, and scalar multiplication is an operation from $\mathbb F\times V$ to $V$. Their codomains establish closure.

For all $u,v,w\in V$ and scalars $a,b\in\mathbb F$, the operations must satisfy the following eight axioms:

| Axiom | Mathematical statement |
|---|---|
| Commutative addition | $u+v=v+u$ |
| Associative addition | $(u+v)+w=u+(v+w)$ |
| Additive identity | There exists $0_V\in V$ with $v+0_V=v$ |
| Additive inverse | For each $v$, some $-v\in V$ satisfies $v+(-v)=0_V$ |
| Scalar multiplication compatibility | $a(bv)=(ab)v$ |
| Scalar identity | $1v=v$ |
| Distribution over vector addition | $a(u+v)=au+av$ |
| Distribution over scalar addition | $(a+b)v=av+bv$ |

Some presentations count the two closure requirements as separate axioms. The mathematical content is the same when the operations are already defined to return elements of $V$.

The operations may be implemented differently in different spaces, but their abstract behavior must satisfy these conditions.

For $\mathbb R^n$ with ordinary coordinatewise arithmetic, every axiom follows from the corresponding property of real arithmetic. The zero vector is the tuple of zeros; the additive inverse is the coordinatewise negative.

For a space of real-valued functions on a fixed domain, addition and scalar multiplication may instead be defined pointwise:

$$
(f+g)(t)=f(t)+g(t),\qquad
(af)(t)=af(t).
$$

The zero vector is the function identically equal to zero.

The axioms do not require that vectors have a length, angle or coordinate ordering. Those additional structures must be introduced separately.

### 5.4.3 Consequences of the axioms

Many familiar properties follow from the axioms rather than having to be assumed separately.

**Proposition 5.1.** For every vector $v\in V$, multiplication by the scalar zero gives the zero vector:

$$
0v=0_V.
$$

**Proof.** Since $0+0=0$ in the scalar field, distributivity gives

$$
0v=(0+0)v=0v+0v.
$$

Adding the additive inverse of $0v$ to both sides yields $0_V=0v$. $\square$

**Proposition 5.2.** For every vector $v\in V$,

$$
(-1)v=-v.
$$

**Proof.** Using Proposition 5.1 and scalar distributivity,

$$
v+(-1)v=(1+(-1))v=0v=0_V.
$$

Thus $(-1)v$ is the additive inverse of $v$, which is unique. $\square$

To see why the additive inverse is unique, suppose both $w$ and $z$ satisfy $v+w=0_V$ and $v+z=0_V$. Then

$$
w=w+0_V=w+(v+z)=(w+v)+z=0_V+z=z.
$$

A similar argument establishes uniqueness of the additive identity.

These small proofs illustrate an important feature of abstract mathematics: once a structure has been defined, its consequences can be derived without appealing to a particular representation.

### 5.4.4 Examples of vector spaces

Consider the following spaces with their usual addition and scalar multiplication.

| Space | Elements | Scalar field |
|---|---|---|
| $\mathbb R^n$ | Tuples of $n$ real numbers | $\mathbb R$ |
| $\mathbb C^n$ | Tuples of $n$ complex numbers | $\mathbb C$ |
| $\mathcal P_k(\mathbb R)$ | Real polynomials of degree at most $k$, including zero | $\mathbb R$ |
| $\mathcal P(\mathbb R)$ | All real polynomials | $\mathbb R$ |
| $\mathbb R^{m\times n}$ | Real arrays of $m$ rows and $n$ columns | $\mathbb R$ |
| $\mathcal F(D,\mathbb R)$ | All real-valued functions on a fixed set $D$ | $\mathbb R$ |
| $\mathbb R^{\mathbb N_0}$ | All infinite sequences of real numbers indexed from zero | $\mathbb R$ |

For $\mathcal P_k(\mathbb R)$, adding two polynomials of degree at most $k$ cannot produce a polynomial of degree greater than $k$. Multiplying by a real scalar cannot do so either. Hence the set is closed under these operations.

A polynomial is a vector in this space, despite its being a function. A matrix is also a vector in the vector space of matrices of a fixed shape under entrywise operations. Its additional interpretation as a linear transformation will be studied in Chapter 6.

For an infinite sequence, addition and scaling are defined term by term. Infinite sequences therefore form a vector space, even when individual sequences grow without bound.

Some spaces require additional conditions before we can define a meaningful norm or inner product. For example, an infinite sequence whose entries are all 1 does not have finite sum of squared entries. We must not silently apply finite-dimensional Euclidean formulas to arbitrary infinite sequences.

### 5.4.5 Nonexamples and the role of the scalar field

The set

$$
V=\{(x,y)\in\mathbb R^2:x\geq0,\ y\geq0\}
$$

does not form a real vector space with ordinary coordinate arithmetic. It contains $(1,2)$ but not $-(1,2)=(-1,-2)$.

Similarly, the set of real polynomials of degree **exactly** two is not a vector space. The zero polynomial is absent, and two degree-two polynomials can sum to one of smaller degree.

The integers $\mathbb Z$ are not a vector space over the real numbers with ordinary operations: multiplying the integer 1 by the scalar $1/2$ produces a noninteger.

The numerical field matters. Consider $\mathbb C$ itself. Viewed as a vector space over $\mathbb C$, it has one basis vector, 1, because every complex number is a complex scalar multiple of 1. Viewed over $\mathbb R$, it has two independent directions, 1 and $i$, because every complex number can be uniquely expressed as $a+bi$ with real coefficients.

The same underlying set can therefore be studied as different vector spaces depending on the allowed scalars.

## 5.5 Subspaces and geometric structure

### 5.5.1 Subspaces

A **subspace** of a vector space $V$ is a subset $W\subseteq V$ that is itself a vector space over the same field using the operations inherited from $V$.

Instead of checking every axiom again, we can use a simple criterion.

**Proposition 5.3 (subspace criterion).** A nonempty subset $W$ of a vector space $V$ is a subspace if it is closed under all two-vector linear combinations:

$$
\forall u,v\in W,\ \forall a,b\in\mathbb F,
\quad au+bv\in W.
\tag{5.2}
$$

**Proof.** Since $W$ is nonempty, take $w\in W$. Applying the condition with both scalar coefficients zero shows that $0_V\in W$.

Choosing $a=b=1$ establishes closure under vector addition. Choosing $b=0$ establishes closure under scalar multiplication. In particular, multiplication by $-1$ shows that additive inverses remain in $W$.

The remaining axioms are inherited from $V$ because the operations are the same. Hence $W$ is a vector space over $\mathbb F$. The converse holds because any subspace is closed under both operations. $\square$

The requirement of nonemptiness is essential. Otherwise an empty subset satisfies the universally quantified closure condition vacuously, but lacks the required zero vector.

### 5.5.2 Lines and planes through the origin

Let

$$
L=\{(t,2t):t\in\mathbb R\}.
$$

The set is a line through the origin.

Take any $u=(s,2s)$ and $v=(t,2t)$ in $L$. For any $a,b\in\mathbb R$,

$$
au+bv=(as+bt,2(as+bt)).
$$

This result belongs to $L$. The set is nonempty, so Proposition 5.3 establishes that $L$ is a subspace of $\mathbb R^2$.

Now consider the plane

$$
W=\{(x,y,z)\in\mathbb R^3:x+y+z=0\}.
$$

The zero vector belongs to $W$. If $u,v\in W$, then the coordinate sums of both are zero. The coordinate sum of any linear combination $au+bv$ is therefore

$$
a\cdot0+b\cdot0=0.
$$

Thus $W$ is a subspace.

```text
       y                          y
       |                          |
       |                   =======|=======  y = 1
 ======O======> x          -------O-------> x
       |                          |
       |                          |

  y = 0: line subspace      y = 1: affine line
```

*Figure 5.3 — A line through the origin can be a subspace. A parallel translated line not containing the origin cannot be a subspace.*

The zero vector is a basic diagnostic. If a candidate subset does not contain zero, it is not a vector subspace under the inherited operations.

Containing zero, however, does not guarantee that a subset is a subspace. We must still check closure.

### 5.5.3 Homogeneous and nonhomogeneous constraints

A linear homogeneous constraint has zero on its right-hand side. For example,

$$
x+y+z=0.
$$

Its solution set is a subspace.

A nonhomogeneous condition such as

$$
x+y+z=1
$$

defines a translated plane. It excludes the zero vector and is therefore not a subspace.

Its solution set can nevertheless be written as

$$
p+W=\{p+w:w\in W\},
$$

where $W$ is the zero-sum plane and $p$ is a particular solution, for example $(1,0,0)$.

Indeed, adding a zero-sum vector to $p$ preserves a coordinate sum of one. Conversely, subtracting $p$ from any vector whose coordinate sum is one produces a zero-sum vector.

A translate of a subspace is called an **affine subspace**.

This construction will be important in Chapter 7 when solving systems of linear equations: a consistent nonhomogeneous linear system often has a solution set consisting of one particular solution plus the corresponding homogeneous solution space.

### 5.5.4 Convex sets and feasible regions

A set $C$ in a real vector space is **convex** if for all $u,v\in C$ and all $\lambda\in[0,1]$,

$$
\lambda u+(1-\lambda)v\in C.
\tag{5.3}
$$

Geometrically, the line segment joining any two members of $C$ lies entirely in $C$.

A vector subspace is convex, since it is closed under every linear combination. An affine subspace is also convex. A convex set need not be a subspace or an affine subspace.

For example, the nonnegative quadrant is convex: a weighted average of nonnegative coordinates remains nonnegative. But it is not a real vector space because multiplying a nonzero nonnegative vector by $-1$ violates the coordinate constraints.

Similarly, the probability simplex

$$
\Delta_{n-1}=\left\{x\in\mathbb R^n:
x_i\geq0\ \forall i,\quad
\sum_{i=1}^n x_i=1\right\}
$$

is convex but not a subspace.

In an optimization model, a decision vector may be an element of $\mathbb R^n$ while the feasible set is a much smaller subset. It may be convex, discrete or neither. The ambient vector space and the feasible set have different roles.

Convexity will become a major subject in Volume II. Here we introduce it only to avoid confusing it with linear closure.

### 5.5.5 Intersections and sums of subspaces

If $U$ and $W$ are subspaces of the same vector space $V$, then their intersection $U\cap W$ is also a subspace.

The reason is that any linear combination of vectors belonging to both $U$ and $W$ remains in both. Both spaces contain zero, so the intersection is nonempty.

Their union $U\cup W$ is not generally a subspace.

For example, let the two subspaces be the horizontal and vertical coordinate axes in $\mathbb R^2$. Their union contains $(1,0)$ and $(0,1)$, but not their sum $(1,1)$.

The appropriate construction for combining subspaces is their **sum**:

$$
U+W=\{u+w:u\in U,\ w\in W\}.
\tag{5.4}
$$

This set is a subspace. It contains zero, and closure follows from

$$
a(u_1+w_1)+b(u_2+w_2)
=(au_1+bu_2)+(aw_1+bw_2).
$$

Both bracketed terms belong to their respective original subspaces.

For the horizontal and vertical axes, their sum is all of $\mathbb R^2$.

If $U\cap W=\{0\}$, then every element of their sum has a unique representation $u+w$. To prove this, suppose

$$
u_1+w_1=u_2+w_2.
$$

Rearranging,

$$
u_1-u_2=w_2-w_1.
$$

The left side belongs to $U$ and the right side to $W$. Their shared value therefore belongs to $U\cap W=\{0\}$. Hence $u_1=u_2$ and $w_1=w_2$.

Such a sum is called a **direct sum**, written $U\oplus W$.

This idea captures the possibility of decomposing a vector uniquely into components belonging to different subspaces. Orthogonal decomposition, studied later in the chapter, is a particularly useful example.

## 5.6 Span and linear dependence

### 5.6.1 The span of a collection of vectors

Suppose we are given one nonzero vector $v=(2,1)$.

By multiplying it by every real scalar, we obtain all vectors on the line through the origin in direction $v$:

$$
\{av:a\in\mathbb R\}.
$$

If two vectors are available, we can form all their linear combinations:

$$
\{av_1+bv_2:a,b\in\mathbb R\}.
$$

This is the **span** of the two vectors.

In general,

$$
\operatorname{span}(v_1,\ldots,v_k)
=\left\{\sum_{i=1}^k a_iv_i:
a_1,\ldots,a_k\in\mathbb F\right\}.
\tag{5.5}
$$

The span of an empty collection is defined to be $\{0_V\}$, consistent with the empty sum.

The span contains every vector that can be produced by combining the given directions with unrestricted scalar coefficients.

It is a subspace by Proposition 5.3. The sum or scalar multiple of linear combinations is another linear combination. It is also the smallest subspace containing all $v_i$: any subspace that contains those vectors must contain every linear combination of them.

```text
      y
      |
  2   |    v = (1,2)          u+v = (3,2)
      |     *-------------------*
      |    /                   /
      |   /                   /
  0   O-------------------*----------> x
                          u = (2,0)
```

*Figure 5.4 — Two nonparallel directions in a plane generate the plane through arbitrary real linear combinations. The displayed parallelogram uses $u=(2,0)$ and $v=(1,2)$; unrestricted coefficients extend beyond the parallelogram to every point of the plane.*

### 5.6.2 Does a proposed vector belong to a span?

Let

$$
v_1=(1,1,0),\qquad v_2=(1,0,1).
$$

Their linear combinations have the form

$$
av_1+bv_2=(a+b,a,b).
\tag{5.6}
$$

Every resulting vector $(x,y,z)$ satisfies $x=y+z$.

Conversely, any real triple satisfying $x=y+z$ can be represented by taking $a=y$ and $b=z$.

Therefore,

$$
\operatorname{span}(v_1,v_2)
=\{(x,y,z)\in\mathbb R^3:x-y-z=0\}.
$$

This is a plane through the origin.

The vector $(5,3,2)$ belongs to the plane because $5=3+2$. Its representation is

$$
(5,3,2)=3v_1+2v_2.
$$

The vector $(4,3,2)$ does not belong because $4\ne3+2$.

In general, determining span membership amounts to finding coefficients satisfying a collection of linear equations. We will study systematic solution methods in Chapter 7.

### 5.6.3 Linear dependence and independence

A collection of vectors $v_1,\ldots,v_k$ is **linearly independent** if the equation

$$
a_1v_1+\cdots+a_kv_k=0_V
\tag{5.7}
$$

has only the trivial solution

$$
a_1=\cdots=a_k=0.
$$

If there exists a solution with at least one nonzero coefficient, the collection is **linearly dependent**.

The definition asks whether the vectors can cancel one another in a nontrivial way.

Let

$$
u=(1,2),\qquad v=(2,4).
$$

These vectors are dependent because $v=2u$, so

$$
2u-v=0.
$$

The coefficient pair $(2,-1)$ is not the zero pair.

Now take

$$
u=(1,2),\qquad w=(2,-1).
$$

Suppose $au+bw=0$. Equating coordinates,

$$
a+2b=0,\qquad 2a-b=0.
$$

The first equation implies $a=-2b$. Substitution into the second yields $-5b=0$, so $b=0$ and $a=0$.

Thus $u$ and $w$ are linearly independent.

The question is not whether vectors are numerically different. Two distinct vectors can be dependent if one is a multiple of the other. In higher dimensions, dependence can also involve combinations of several vectors even when no individual pair is proportional.

### 5.6.4 Dependence as redundancy

**Proposition 5.4.** A finite nonempty collection of vectors is linearly dependent if and only if at least one vector is a linear combination of the others.

**Proof.** Suppose the collection is dependent. Then there exist coefficients, not all zero, satisfying

$$
\sum_{i=1}^k a_iv_i=0_V.
$$

Choose an index $j$ with $a_j\ne0$. Rearranging,

$$
v_j=-\sum_{i\ne j}\frac{a_i}{a_j}v_i.
$$

Thus $v_j$ belongs to the span of the remaining vectors.

Conversely, if one vector equals a linear combination of the others, move all terms to one side. The coefficient of that vector can be taken to be 1, so the resulting zero combination is nontrivial. Hence the collection is dependent. $\square$

The proposition translates an algebraic condition into an information statement. A dependent collection includes at least one direction that can be reconstructed from the others.

For example,

$$
v_1=(1,0,0),\quad
v_2=(0,1,0),\quad
v_3=(1,1,0).
$$

All three vectors are distinct, and no two nonzero vectors are proportional. Yet $v_3=v_1+v_2$, so the collection is dependent.

Removing $v_3$ leaves the same span.

In a data model, an exact linear dependence means that a particular feature direction is algebraically redundant. In measured data, relationships may only be approximate. Exact dependence and approximate redundancy are different concepts, and numerical algorithms must distinguish them carefully.

### 5.6.5 Independence tests and useful consequences

Several conclusions follow directly from the definition.

- A collection containing the zero vector is dependent: assign its coefficient 1 and all others 0.
- A collection containing a repeated vector is dependent: subtract the two copies.
- A subset of an independent collection is independent; a nontrivial relation among the subset would also be a relation among the whole collection.
- Adding a vector outside the span of an independent collection preserves independence.

To establish the last statement, suppose $v_1,\ldots,v_k$ are independent and $w$ lies outside their span. If

$$
\sum_{i=1}^k a_iv_i+bw=0,
$$

then $b$ cannot be nonzero, since that would express $w$ as a combination of the original vectors. Hence $b=0$. Independence of the original collection implies every $a_i=0$.

This observation will give us a constructive method for extending independent directions to a basis.


## 5.7 Bases, dimension and coordinate systems

### 5.7.1 What is a basis?

A finite collection of vectors can contain redundant directions, or it can fail to generate some elements of a space.

A **basis** solves both problems simultaneously.

A finite ordered collection $B=(b_1,\ldots,b_k)$ is a basis for a vector space $V$ when:

1. The vectors span $V$.
2. The vectors are linearly independent.

The first condition guarantees that every vector in $V$ can be expressed as a linear combination of the basis vectors. The second guarantees that the representation is unique.

**Proposition 5.5.** If $B=(b_1,\ldots,b_k)$ is a basis of $V$, then every $v\in V$ has exactly one representation

$$
v=\sum_{i=1}^k c_ib_i.
\tag{5.8}
$$

**Proof.** Existence follows from the spanning condition. For uniqueness, suppose

$$
\sum_{i=1}^k c_ib_i=\sum_{i=1}^k d_ib_i.
$$

Subtracting produces

$$
\sum_{i=1}^k(c_i-d_i)b_i=0_V.
$$

Since the basis vectors are independent, $c_i-d_i=0$ for every $i$. Hence the coefficients agree. $\square$

The empty collection is a basis of the zero vector space $\{0_V\}$. The unique representation of its sole element is the empty sum.

A basis provides a coordinate system for a space. It is not necessarily a geometrically perpendicular set of directions; orthogonality is an additional property.

### 5.7.2 The standard basis

In $\mathbb R^n$, define $e_i$ to be the vector whose $i$th coordinate is 1 and whose remaining coordinates are zero.

For $\mathbb R^3$,

$$
e_1=(1,0,0),\quad e_2=(0,1,0),\quad e_3=(0,0,1).
$$

Every vector $x=(x_1,x_2,x_3)$ can be written

$$
x=x_1e_1+x_2e_2+x_3e_3.
$$

The vectors are independent because

$$
a_1e_1+a_2e_2+a_3e_3=(a_1,a_2,a_3)=0
$$

forces all coefficients to be zero.

Thus $(e_1,e_2,e_3)$ is a basis of $\mathbb R^3$, called the **standard basis**.

For general $n$, $(e_1,\ldots,e_n)$ is the standard basis of $\mathbb R^n$.

```text
                 e2
                  ^
                  |
                  |     * x = (3,2)
                2 |     |
                  |     |
 origin ----------+-----+--------> e1
                        3

 x = 3 e1 + 2 e2
```

*Figure 5.5 — In the standard coordinate system, the coefficients of the basis vectors are precisely the usual coordinates.*

### 5.7.3 Alternative bases

The standard basis is convenient, but it is not the only possible basis.

Consider

$$
b_1=(1,1),\qquad b_2=(1,-1).
$$

As we saw in Section 5.3.3, these vectors can represent $(5,1)$ as $3b_1+2b_2$.

In fact, they span all of $\mathbb R^2$. Given any $(x,y)$, consider

$$
a+b=x,\qquad a-b=y.
$$

The system has the unique solution

$$
a=\frac{x+y}{2},\qquad b=\frac{x-y}{2}.
$$

In particular, if $x=y=0$, both coefficients are zero, proving independence. Hence $(b_1,b_2)$ is a basis.

The standard coordinates of the vector $v=(5,1)$ are

$$
[v]_{\mathrm{std}}=\begin{pmatrix}5\\1\end{pmatrix},
$$

while its coordinates in the basis $B=(b_1,b_2)$ are

$$
[v]_B=\begin{pmatrix}3\\2\end{pmatrix}.
$$

The mathematical vector is the same. Its coordinate description has changed.

The order of a basis matters when writing coordinates. Reversing the basis to $(b_2,b_1)$ changes the coordinate tuple to $(2,3)$.

Distinct coordinate systems may reveal different structure. In the alternative basis above, the first coefficient describes the common component of the two standard coordinates and the second describes their difference. Such decompositions are useful when modelling systems with shared and differential effects.

### 5.7.4 Bases of polynomial and function spaces

Consider $\mathcal P_2(\mathbb R)$, the space of real polynomials of degree at most two.

The collection

$$
B=(1,t,t^2)
$$

is a basis. Every polynomial in the space has the form

$$
p(t)=a_0+a_1t+a_2t^2.
$$

The coefficients are unique, since a polynomial identically equal to zero has every coefficient zero.

Thus the polynomial $p(t)=2-3t+5t^2$ has coordinate vector

$$
[p]_B=(2,-3,5).
$$

We can choose a different basis:

$$
C=(1,t-1,(t-1)^2).
$$

For illustration, rewrite the polynomial using $u=t-1$, so $t=u+1$:

$$
\begin{aligned}
p(t)&=2-3(u+1)+5(u+1)^2\\
&=4+7u+5u^2.
\end{aligned}
$$

Consequently,

$$
[p]_C=(4,7,5).
$$

The function has not changed; the representation has.

Basis functions appear in numerical approximation, spectral methods, signal analysis and function approximation. Choosing a good basis can simplify computation or make certain structural properties easier to observe.

### 5.7.5 Why all finite bases have the same size

A fundamental theorem tells us that although a finite-dimensional space may have many different bases, they all contain the same number of vectors.

We can understand the theorem using a replacement argument.

**Proposition 5.6 (exchange bound).** If $u_1,\ldots,u_m$ are linearly independent vectors in a space spanned by $v_1,\ldots,v_n$, then $m\leq n$.

**Proof.** Begin with the spanning list $(v_1,\ldots,v_n)$.

Since $u_1$ belongs to the space, it can be expressed as a linear combination of the spanning list. Because $u_1\ne0$, at least one coefficient is nonzero. Solve that equation for a corresponding $v_j$. Replacing $v_j$ by $u_1$ leaves a spanning list of length $n$: the removed vector can be recovered from the new list.

Suppose we have completed $k$ such replacements, so the current spanning list contains $u_1,\ldots,u_k$ and $n-k$ original vectors. If $u_{k+1}$ exists, express it using the current list. At least one coefficient of the remaining original vectors must be nonzero. Otherwise, $u_{k+1}$ would belong to the span of $u_1,\ldots,u_k$, contradicting independence.

We can therefore replace one of those original vectors by $u_{k+1}$ while maintaining a spanning list of length $n$.

There cannot be more than $n$ such replacements. Once all original vectors have been replaced, the list of $n$ independent $u$ vectors spans the space, so an additional independent vector cannot exist. Hence $m\leq n$. $\square$

The argument assumes ordinary finite spanning lists; it does not address infinite-dimensional basis cardinalities.

Now let $B$ and $C$ be two finite bases for $V$, of lengths $m$ and $n$ respectively.

Since $B$ is independent and $C$ spans, Proposition 5.6 gives $m\leq n$. Since $C$ is independent and $B$ spans, it also gives $n\leq m$.

Therefore $m=n$.

### 5.7.6 Dimension

The **dimension** of a finite-dimensional vector space $V$, denoted $\dim V$, is the number of vectors in any basis of $V$.

The exchange theorem ensures that this number is well defined.

| Space | Example basis | Dimension |
|---|---|---:|
| $\{0\}$ | Empty collection | 0 |
| $\mathbb R^2$ | $(1,0),(0,1)$ | 2 |
| $\mathbb R^3$ | $(1,0,0),(0,1,0),(0,0,1)$ | 3 |
| A nonzero line through the origin | One nonzero vector on the line | 1 |
| $\mathcal P_2(\mathbb R)$ | $1,t,t^2$ | 3 |
| $\mathcal P_k(\mathbb R)$ | $1,t,\ldots,t^k$ | $k+1$ |
| $\mathbb R^{m\times n}$ | Arrays with a single 1 in each possible location | $mn$ |

Dimension describes how many independent scalar coefficients are required to represent vectors in the space.

The plane $x-y-z=0$ studied in Section 5.6.2 has dimension two. It is a subspace of the three-dimensional ambient space $\mathbb R^3$. Its vectors have three standard coordinates, but only two independent degrees of freedom.

By contrast, the space of all real polynomials has arbitrarily large independent collections:

$$
1,t,t^2,\ldots,t^k
$$

for any nonnegative integer $k$. If the space admitted a finite spanning list of some length $n$, the exchange bound would prohibit independent collections longer than $n$. Hence it is infinite-dimensional.

We will limit our computational work here to finite-dimensional spaces.

### 5.7.7 Extending or reducing a collection to a basis

In a finite-dimensional vector space of dimension $n$:

- An independent collection contains at most $n$ vectors.
- A spanning collection contains at least $n$ vectors.
- An independent collection of exactly $n$ vectors is a basis.
- A spanning collection of exactly $n$ vectors is a basis.

Why does the third statement hold? If an independent collection of $n$ vectors failed to span the whole space, we could add a vector outside its span. By Section 5.6.5, the enlarged collection would remain independent and contain $n+1$ vectors, contradicting the exchange bound.

For the fourth statement, if a spanning collection of $n$ vectors were dependent, Proposition 5.4 would permit removal of a redundant vector without changing its span. We would then have a spanning collection of only $n-1$ vectors, again a contradiction.

This gives two conceptual algorithms.

**Basis extension:** start with independent vectors. While their span is smaller than the desired space, add a vector outside the current span. The collection remains independent and the process necessarily stops in finite dimension.

**Basis reduction:** start with a finite spanning list. While dependence exists, remove a vector expressible using the other vectors. Each removal preserves the span, until the remaining list is independent.

In exact arithmetic, these constructions are theoretically straightforward. In a large or floating-point problem, determining whether a direction is redundant may be numerically difficult. Chapter 7 and Chapter 8 will develop tools for doing so systematically.

### 5.7.8 Subspace dimension and direct sums

Let $W$ be a subspace of a finite-dimensional space $V$.

A basis for $W$ can be constructed by starting with the empty collection and repeatedly adding vectors of $W$ lying outside the current span. No more than $\dim V$ independent vectors can be selected, so the process terminates with a spanning independent collection in $W$. Thus

$$
\dim W\leq\dim V.
$$

If the dimensions are equal, any basis of $W$ is an independent collection of exactly $\dim V$ vectors in $V$, and hence a basis of $V$. Consequently $W=V$.

Suppose $U$ and $W$ are subspaces with $U\cap W=\{0\}$. Every vector in $U\oplus W$ has a unique decomposition into a component in $U$ and a component in $W$.

If we combine a basis of $U$ and a basis of $W$, the combined list spans $U+W$. It is also independent: any zero linear combination splits into a vector $u\in U$ and $w\in W$ satisfying $u=-w$. Their intersection is trivial, so $u=w=0$. Independence of the two original bases forces every coefficient to vanish.

Therefore

$$
\dim(U\oplus W)=\dim U+\dim W.
$$

More generally, in finite dimensions,

$$
\dim(U+W)=\dim U+\dim W-\dim(U\cap W).
\tag{5.9}
$$

To see why, take a basis of $U\cap W$ and extend it separately to bases of $U$ and $W$. Form a list consisting of the intersection basis and both groups of added vectors, listing the common basis only once.

The list spans $U+W$. To check independence, rearrange any zero combination so that the contribution from one group's added vectors lies in both $U$ and $W$. It can then be expressed using the intersection basis. Independence of that group's extended basis forces those added coefficients to be zero. Independence of the other extended basis then forces all remaining coefficients to be zero.

The combined list is a basis, and counting its members gives Equation (5.9).

This relation is the linear-algebra analogue of accounting for overlap when combining collections. It will later help us reason about complementary components, redundant constraints and the structure of linear mappings.

## 5.8 Introduction to vector geometry

A vector space provides addition and scaling. It does not by itself define lengths or angles.

To study geometry, we need additional mathematical structure.

### 5.8.1 The Euclidean norm

For $x=(x_1,\ldots,x_n)\in\mathbb R^n$, the **Euclidean norm** is

$$
\|x\|_2=\sqrt{x_1^2+\cdots+x_n^2}.
\tag{5.10}
$$

In two dimensions this is the familiar length obtained from the Pythagorean theorem.

For $x=(3,4)$,

$$
\|x\|_2=\sqrt{9+16}=5.
$$

The Euclidean distance between vectors $u$ and $v$ is the norm of their difference:

$$
d(u,v)=\|u-v\|_2.
$$

For points $A=(1,1)$ and $B=(4,3)$,

$$
d(A,B)=\sqrt{(4-1)^2+(3-1)^2}=\sqrt{13}.
$$

The notation $\|\cdot\|$ distinguishes the norm of a vector from the absolute value of a scalar.

The Euclidean norm is nonnegative, and equals zero only for the zero vector.

It also satisfies

$$
\|ax\|_2=|a|\,\|x\|_2.
$$

This follows immediately from factoring $a^2$ out of the sum of squares.

### 5.8.2 Unit vectors and normalization

A **unit vector** has Euclidean norm one.

If $x\ne0$, its normalized vector is

$$
\widehat x=\frac{x}{\|x\|_2}.
\tag{5.11}
$$

Its norm is indeed one:

$$
\|\widehat x\|_2
=\frac{\|x\|_2}{\|x\|_2}=1.
$$

For $x=(3,4)$,

$$
\widehat x=(3/5,4/5).
$$

Normalization removes magnitude while preserving direction. It is undefined for the zero vector, which has no direction.

We can reconstruct the original nonzero vector as

$$
x=\|x\|_2\widehat x.
$$

This decomposition separates magnitude and direction.

In data analysis, normalization can also refer to feature scaling using a maximum, mean, standard deviation or other quantity. Those operations are distinct from normalizing a vector to unit length. We must specify which operation is intended.

### 5.8.3 Dot products

The **dot product** of two real coordinate vectors is the scalar

$$
u\cdot v=\sum_{i=1}^n u_iv_i.
\tag{5.12}
$$

For example, with $u=(2,3,-1)$ and $v=(4,-2,5)$,

$$
u\cdot v=2(4)+3(-2)+(-1)(5)=-3.
$$

The dot product combines corresponding coordinates by multiplication and aggregates the results by addition.

A weighted sum is a dot product. Suppose

$$
x=(3,5,2)
$$

contains numbers of jobs of three different types, and

$$
c=(4,2,7)
$$

contains the associated cost per job of each type.

Then the total cost is

$$
c\cdot x=4(3)+2(5)+7(2)=36.
$$

The units are consistent because each product represents a cost and each term can be added meaningfully.

In matrix computations, dot products appear repeatedly: matrix-vector multiplication can be interpreted as computing an inner product with each row. At the hardware level, a dot product can be implemented using multiplication and accumulation operations, possibly arranged in parallel reductions. The mathematical definition remains independent of the hardware design.

### 5.8.4 Algebraic properties of the dot product

For real vectors, the dot product is symmetric:

$$
u\cdot v=v\cdot u.
$$

It distributes over addition and scales appropriately:

$$
(au+bv)\cdot w=a(u\cdot w)+b(v\cdot w).
$$

Symmetry gives the corresponding property in the second argument.

Also,

$$
u\cdot u=\sum_{i=1}^n u_i^2=\|u\|_2^2.
\tag{5.13}
$$

The result is nonnegative and is zero only for $u=0$.

The dot product therefore connects algebraic combination with geometric length.

Expanding the norm of a sum gives

$$
\begin{aligned}
\|u+v\|_2^2
&=(u+v)\cdot(u+v)\\
&=u\cdot u+2u\cdot v+v\cdot v\\
&=\|u\|_2^2+2u\cdot v+\|v\|_2^2.
\end{aligned}
\tag{5.14}
$$

This identity is the starting point for several geometric results.

### 5.8.5 Cauchy–Schwarz inequality

**Proposition 5.7 (Cauchy–Schwarz).** For real Euclidean vectors,

$$
|u\cdot v|\leq\|u\|_2\|v\|_2.
\tag{5.15}
$$

**Proof.** If $v=0$, both sides are zero. Suppose $v\ne0$.

Every squared Euclidean norm is nonnegative. In particular, take

$$
t=\frac{u\cdot v}{v\cdot v}.
$$

Then

$$
0\leq\|u-tv\|_2^2
=u\cdot u-2t(u\cdot v)+t^2(v\cdot v).
$$

Substitute the selected $t$:

$$
0\leq\|u\|_2^2-\frac{(u\cdot v)^2}{\|v\|_2^2}.
$$

Multiplying by the positive value $\|v\|_2^2$ gives

$$
(u\cdot v)^2\leq\|u\|_2^2\|v\|_2^2.
$$

Taking nonnegative square roots yields Equation (5.15). $\square$

Equality holds when the vectors are linearly dependent, including the case where either vector is zero. For nonzero $v$, equality in the proof is equivalent to $\|u-tv\|_2=0$, meaning $u=tv$.

Cauchy–Schwarz controls the magnitude of an inner product by the sizes of its inputs. It is indispensable in analysis, numerical error bounds, statistics and optimization.

### 5.8.6 Angles and cosine similarity

For nonzero vectors $u,v\in\mathbb R^n$, define their angle $\theta\in[0,\pi]$ by

$$
\cos\theta=\frac{u\cdot v}{\|u\|_2\|v\|_2}.
\tag{5.16}
$$

Cauchy–Schwarz guarantees that the ratio lies between $-1$ and 1, so such an angle is well defined.

In two or three dimensions, the formula agrees with the familiar geometric angle. It extends the same concept to higher dimensions.

For $u=(1,0)$ and $v=(1,1)$,

$$
\cos\theta=\frac{1}{\sqrt2},
$$

so $\theta=\pi/4$, or 45 degrees.

The ratio in Equation (5.16) is also called **cosine similarity**. It measures directional alignment rather than the absolute magnitudes of the vectors.

If $x=(1,2)$ and $y=(10,20)$, their cosine similarity is one: they point in the same direction despite their different lengths.

In a machine learning system, cosine similarity can compare normalized feature or embedding vectors. Its meaning depends on features, scaling and the representation. A high cosine similarity does not automatically establish semantic equivalence or identical physical behavior.

### 5.8.7 Orthogonality and Pythagoras

Two vectors are **orthogonal** if

$$
u\cdot v=0.
$$

For nonzero vectors, this means their angle is 90 degrees.

For example,

$$
(1,2)\cdot(2,-1)=2-2=0.
$$

These two directions are orthogonal.

The zero vector is algebraically orthogonal to every vector, although no geometric angle involving the zero vector is defined.

For orthogonal vectors, Equation (5.14) becomes

$$
\|u+v\|_2^2=\|u\|_2^2+\|v\|_2^2.
\tag{5.17}
$$

This is the Pythagorean identity.

A nonempty collection of mutually orthogonal nonzero vectors is linearly independent.

To prove this, suppose $\sum_i a_iv_i=0$ for an orthogonal collection. Take the dot product with a particular $v_j$:

$$
0=\sum_i a_i(v_i\cdot v_j)=a_j\|v_j\|_2^2.
$$

Since $v_j\ne0$, its squared norm is positive, so $a_j=0$. Repeating for every $j$ proves independence.

Orthogonality makes representation and computation especially convenient because each direction can be considered without contributions from the other orthogonal directions.

### 5.8.8 The Euclidean triangle inequality

The Euclidean norm obeys the triangle inequality:

$$
\|u+v\|_2\leq\|u\|_2+\|v\|_2.
\tag{5.18}
$$

Squaring and using Equation (5.14) gives

$$
\begin{aligned}
\|u+v\|_2^2
&=\|u\|_2^2+2u\cdot v+\|v\|_2^2\\
&\leq\|u\|_2^2+2\|u\|_2\|v\|_2+\|v\|_2^2\\
&=(\|u\|_2+\|v\|_2)^2.
\end{aligned}
$$

The inequality uses Cauchy–Schwarz. Taking nonnegative square roots proves the claim.

This generalizes the scalar triangle inequality developed in Chapter 3. It says that the magnitude of a combined displacement cannot exceed the sum of the individual displacement magnitudes.

## 5.9 Inner products and other norms

### 5.9.1 Inner-product spaces

The ordinary dot product supplies geometry to real coordinate spaces. However, other vector spaces and other coordinate metrics can possess analogous structures.

An **inner product** on a real vector space $V$ is a function

$$
\langle\cdot,\cdot\rangle:V\times V\to\mathbb R
$$

satisfying the following properties for all $u,v,w\in V$ and real $a,b$:

1. Symmetry: $\langle u,v\rangle=\langle v,u\rangle$.
2. Linearity in the first argument: $\langle au+bv,w\rangle=a\langle u,w\rangle+b\langle v,w\rangle$.
3. Positive definiteness: $\langle v,v\rangle\geq0$, and equality holds if and only if $v=0_V$.

Symmetry implies linearity in the second argument. The space equipped with this structure is an inner-product space.

The usual dot product is an inner product on $\mathbb R^n$.

The inner product induces a norm

$$
\|v\|=\sqrt{\langle v,v\rangle}.
$$

The proofs of Cauchy–Schwarz and the triangle inequality can be repeated using the inner-product axioms, so the induced norm has the expected geometric properties.

For complex coordinate spaces, a standard convention is

$$
\langle u,v\rangle=\sum_{i=1}^n\overline{u_i}v_i,
$$

where the bar denotes complex conjugation. Under this convention, the inner product is conjugate-linear in the first argument and linear in the second, and satisfies $\langle u,v\rangle=\overline{\langle v,u\rangle}$. Some mathematical texts use the opposite convention; we will state ours whenever complex inner products occur.

Conjugation is needed because without it the expression $\sum z_i^2$ may not be real or nonnegative. With conjugation,

$$
\langle z,z\rangle=\sum_i|z_i|^2\geq0.
$$

The remainder of this chapter uses real inner products unless otherwise stated.

Scott [1, Chapter 5, Section 5.4] develops inner-product spaces and their connections to orthogonal approximation and numerical linear algebra. Our treatment establishes their foundations before introducing matrix algorithms.

### 5.9.2 Weighted inner products

For positive weights $w_1,\ldots,w_n$, define

$$
\langle u,v\rangle_w
=\sum_{i=1}^n w_i u_i v_i.
\tag{5.19}
$$

Symmetry and linearity follow from the arithmetic of the individual terms. Further,

$$
\langle v,v\rangle_w
=\sum_iw_iv_i^2\geq0.
$$

Because the weights are strictly positive, the sum is zero only if every $v_i=0$. Hence this is an inner product.

Its induced norm is

$$
\|v\|_w=\sqrt{\sum_i w_i v_i^2}.
$$

For $v=(3,4)$ and weights $(1,4)$,

$$
\|v\|_w=\sqrt{9+64}=\sqrt{73}.
$$

The same vector is assigned a different length under the weighted geometry. Changes in the second coordinate are penalized more heavily in this metric.

A zero weight would allow some nonzero vector to have zero length, violating positive definiteness. Negative weights can even produce a negative squared-length expression.

In applications, weighting may reflect the relative importance of error components or compensate for coordinate scales. It should be determined by the modelling purpose and units, not chosen automatically.

### 5.9.3 Norms as a general concept

A **norm** on a real or complex vector space is a function $N:V\to\mathbb R_{\geq0}$, written $N(v)=\|v\|$, satisfying:

- Nondegeneracy: $\|v\|=0$ if and only if $v=0_V$.
- Absolute homogeneity: $\|av\|=|a|\,\|v\|$ for every scalar $a$.
- Triangle inequality: $\|u+v\|\leq\|u\|+\|v\|$.

Norms generalize the absolute value of a scalar and the Euclidean length of a vector. They need not arise from inner products.

For $x\in\mathbb R^n$, three frequently used norms are

$$
\|x\|_1=\sum_{i=1}^n|x_i|,
$$

$$
\|x\|_2=\left(\sum_{i=1}^n x_i^2\right)^{1/2},
$$

$$
\|x\|_\infty=\max_{1\leq i\leq n}|x_i|.
\tag{5.20}
$$

Here $n\geq1$. They are called the 1-norm, Euclidean or 2-norm, and infinity or maximum norm.

For $x=(3,-4)$,

$$
\|x\|_1=7,\qquad\|x\|_2=5,\qquad\|x\|_\infty=4.
$$

All three answers are correct under their respective definitions.

The 1-norm measures the sum of component magnitudes, the 2-norm measures Euclidean length, and the infinity norm measures the magnitude of the largest component.

The triangle inequality for the 1-norm follows by applying the scalar triangle inequality in every coordinate and summing. For the infinity norm,

$$
|u_i+v_i|\leq|u_i|+|v_i|
\leq\|u\|_\infty+\|v\|_\infty
$$

holds for every coordinate $i$. Taking the maximum gives its triangle inequality.

The earlier proof established the same property for the Euclidean norm.

More generally, the $p$-norm is defined for $1\leq p<\infty$ by

$$
\|x\|_p=\left(\sum_{i=1}^n|x_i|^p\right)^{1/p}.
$$

The triangle inequality for arbitrary $p$ requires additional results. Scott [1, Sections 5.1–5.3] develops this theory, and Chapter 13 will revisit norms in the context of error and convergence.

### 5.9.4 Unit balls and different notions of distance

The closed unit ball of a norm is

$$
B=\{x:\|x\|\leq1\}.
$$

In two dimensions, different norms produce different shapes:

```text
  1-norm                 2-norm                infinity norm

      *                     ****                *----------*
     / \                  **    **              |          |
    /   \                *        *             |          |
   *     *               *        *             |          |
    \   /                 **    **              |          |
     \ /                    ****                *----------*
      *

   |x|+|y|<=1           x^2+y^2<=1             max(|x|,|y|)<=1
```

*Figure 5.6 — Schematic closed unit balls for three different norms: a diamond, a disk and a square. Their boundary shapes determine different notions of distance.*

Suppose a prediction has residual vector

$$
r=(2,-3,1).
$$

The 1-norm is 6, the Euclidean norm is $\sqrt{14}$, and the infinity norm is 3.

If the objective is to minimize the largest individual error, the infinity norm directly expresses that objective. If individual error magnitudes must be added, the 1-norm may be appropriate. With a squared-error objective, the Euclidean norm provides the corresponding geometry.

We should not select a norm solely because it is familiar.

### 5.9.5 Relations between norms

For $x\in\mathbb R^n$,

$$
\|x\|_\infty\leq\|x\|_2\leq\|x\|_1.
\tag{5.21}
$$

The first inequality holds because the squared Euclidean norm includes the square of every coordinate, including the largest one.

For the second, expand $(\sum_i|x_i|)^2$. The expansion contains every $x_i^2$ and additional nonnegative cross terms. Thus $\|x\|_1^2\geq\|x\|_2^2$.

Other useful bounds are

$$
\|x\|_2\leq\sqrt n\,\|x\|_\infty,
$$

$$
\|x\|_1\leq\sqrt n\,\|x\|_2.
\tag{5.22}
$$

For the first, each $x_i^2$ is at most $\|x\|_\infty^2$, so their sum is at most $n\|x\|_\infty^2$.

For the second, use Cauchy–Schwarz on the vectors $(|x_1|,\ldots,|x_n|)$ and $(1,\ldots,1)$, whose Euclidean norms are $\|x\|_2$ and $\sqrt n$ respectively.

These bounds show that the norms cannot differ by an arbitrarily large multiplicative factor when the dimension $n$ is fixed. But the factors can grow with dimension.

For example, if every coordinate of $x$ equals 1, then $\|x\|_\infty=1$, $\|x\|_2=\sqrt n$, and $\|x\|_1=n$.

Finite-dimensional norm equivalence is a broader theorem. We will examine its consequences for approximation and convergence later, rather than treating the similarly named norms as interchangeable in modelling objectives.

### 5.9.6 Not every norm comes from an inner product

Every inner-product-induced norm satisfies the parallelogram identity

$$
\|u+v\|^2+\|u-v\|^2
=2\|u\|^2+2\|v\|^2.
$$

This follows by expanding both squared norms using inner-product linearity; the cross terms cancel.

But the 1-norm does not satisfy this identity in general. Let $u=(1,0)$ and $v=(0,1)$. Then

$$
\|u+v\|_1=\|u-v\|_1=2,
$$

so the left-hand side is $4+4=8$, while the right-hand side is $2+2=4$.

Therefore the 1-norm on $\mathbb R^2$ cannot be induced by an inner product.

This distinction explains why an algorithm based on orthogonal projection minimizes Euclidean or suitable inner-product-induced distance, but does not automatically minimize every possible norm.

## 5.10 Orthogonal projection and approximation

### 5.10.1 The projection problem

Suppose vector $x$ describes an observation and vector $v$ describes a possible direction of that observation.

We want to approximate $x$ by a scalar multiple $av$.

If $x$ does not lie on the line spanned by $v$, no choice of $a$ gives equality. Nevertheless, one particular scalar multiple is closest to $x$ in Euclidean distance.

The problem is

$$
\min_{a\in\mathbb R}\|x-av\|_2^2.
\tag{5.23}
$$

We will derive its solution geometrically and algebraically, without differential calculus.

### 5.10.2 Projection onto a nonzero vector

For $v\ne0$, define

$$
a^*=\frac{x\cdot v}{v\cdot v}.
$$

The orthogonal projection of $x$ onto the line spanned by $v$ is

$$
p=a^*v
=\frac{x\cdot v}{v\cdot v}v.
\tag{5.24}
$$

The residual is

$$
r=x-p.
$$

Its dot product with $v$ is

$$
r\cdot v=x\cdot v-a^*(v\cdot v)=0.
$$

Thus $r$ is orthogonal to the projection direction.

```text
          x *
           /|
          / |
         /  | r = x-p
        /   |
       /    |
      0-----*--------------> span(v)
            p
```

*Figure 5.7 — Orthogonal projection separates a vector into a component along a chosen line and an orthogonal residual.*

For example, take $x=(4,2)$ and $v=(1,1)$. Then

$$
x\cdot v=6,\qquad v\cdot v=2,
$$

so

$$
p=3(1,1)=(3,3).
$$

The residual is

$$
r=(4,2)-(3,3)=(1,-1).
$$

We verify orthogonality:

$$
(1,-1)\cdot(1,1)=0.
$$

The approximation error is $\|r\|_2=\sqrt2$.

### 5.10.3 Why the projection is the closest vector

**Proposition 5.8.** The vector in Equation (5.24) is the unique closest vector to $x$ in $\operatorname{span}(v)$ under Euclidean distance.

**Proof.** Let $y=av$ be any vector on the line. Since both $p$ and $y$ are on the line, $p-y$ also lies on it. The residual $r=x-p$ is orthogonal to every scalar multiple of $v$, including $p-y$.

Now write

$$
x-y=(x-p)+(p-y)=r+(p-y).
$$

By the Pythagorean identity,

$$
\|x-y\|_2^2=\|r\|_2^2+\|p-y\|_2^2.
\tag{5.25}
$$

The second term is nonnegative and is zero only when $p=y$. Therefore every other vector $y$ is strictly further away whenever it differs from $p$. Hence $p$ is the unique closest vector. $\square$

The proof illustrates a powerful pattern: decompose the error into an unavoidable component and an additional nonnegative component. The minimum follows without enumerating candidates or differentiating the objective.

### 5.10.4 Orthonormal collections and coordinates

A collection of vectors $(q_1,\ldots,q_k)$ is **orthonormal** if every vector has unit norm and distinct vectors are orthogonal:

$$
q_i\cdot q_j=
\begin{cases}
1,&i=j,\\
0,&i\ne j.
\end{cases}
$$

This relation is often written $q_i\cdot q_j=\delta_{ij}$, where $\delta_{ij}$ is the Kronecker delta.

Let $W=\operatorname{span}(q_1,\ldots,q_k)$ and $x\in W$. Then

$$
x=\sum_{i=1}^k c_iq_i.
$$

Taking the dot product with $q_j$ gives

$$
x\cdot q_j
=\sum_i c_i(q_i\cdot q_j)
=c_j.
$$

Thus coordinates in an orthonormal basis can be obtained by individual dot products:

$$
c_j=x\cdot q_j.
\tag{5.26}
$$

No coupled system of equations needs to be solved in this particular representation.

Moreover,

$$
\|x\|_2^2=\sum_{j=1}^k c_j^2
$$

because the cross terms vanish. This is a coordinate expression of the Pythagorean identity.

### 5.10.5 Projection onto a subspace

Let $q_1,\ldots,q_k$ be an orthonormal basis for a subspace $W\subseteq\mathbb R^n$.

For any $x\in\mathbb R^n$, not necessarily in $W$, define

$$
p=\sum_{i=1}^k(x\cdot q_i)q_i.
\tag{5.27}
$$

The vector $p$ lies in $W$ because it is a linear combination of its basis vectors.

For every basis vector $q_j$,

$$
(x-p)\cdot q_j=x\cdot q_j-x\cdot q_j=0.
$$

By linearity, the residual is orthogonal to every vector in $W$.

For any $y\in W$, $p-y\in W$, so the proof of Proposition 5.8 applies unchanged:

$$
\|x-y\|_2^2=\|x-p\|_2^2+\|p-y\|_2^2.
$$

Thus Equation (5.27) gives the unique best Euclidean approximation to $x$ in the subspace $W$.

Notice the role of orthonormality. If the basis vectors are not orthonormal, we cannot generally obtain coordinates by taking independent dot products with each vector. Projecting onto the basis lines separately and adding the projections can be wrong when the directions overlap geometrically.

A major computational benefit of orthonormal bases is that they eliminate those cross contributions.

### 5.10.6 Orthogonal complements

The **orthogonal complement** of a subspace $W\subseteq\mathbb R^n$ is

$$
W^\perp=\{x\in\mathbb R^n:
x\cdot w=0\ \forall w\in W\}.
\tag{5.28}
$$

It contains all vectors perpendicular to every direction in $W$.

It is a subspace because zero belongs to it and dot products distribute over linear combinations.

Also, $W\cap W^\perp=\{0\}$. If a vector belongs to both spaces, it is orthogonal to itself, which forces its squared norm to equal zero.

Given an orthonormal basis of $W$, Equation (5.27) gives a decomposition

$$
x=p+r,\qquad p\in W,\quad r\in W^\perp
$$

for every $x\in\mathbb R^n$.

The decomposition is unique by the trivial intersection and the direct-sum argument from Section 5.5.5. Thus

$$
\mathbb R^n=W\oplus W^\perp.
$$

Once we have established in Section 5.11 that any finite-dimensional real subspace has an orthonormal basis, we obtain

$$
\dim W+\dim W^\perp=n.
$$

In the workload example, $W=\{(x,y,z):x-y-z=0\}$ has dimension two and its orthogonal complement is generated by $(1,-1,-1)$:

$$
(1,-1,-1)\cdot(x,y,z)=x-y-z=0
$$

for every vector in $W$.

The complementary direction describes precisely the component of an observation that cannot be represented by the two original basis directions.

## 5.11 Gram–Schmidt orthonormalization

### 5.11.1 Why construct orthonormal bases?

A linearly independent collection can form a good algebraic basis while being inconvenient for geometric computation.

For example, consider the vectors

$$
v_1=(1,1,0),\qquad v_2=(1,0,1).
$$

They are independent, but they are not orthogonal because

$$
v_1\cdot v_2=1.
$$

To construct an orthonormal basis of their span, we can remove the part of the second vector that lies in the direction of the first, then normalize the remaining component.

This procedure generalizes to any finite independent list and is called the **Gram–Schmidt process**.

### 5.11.2 Derivation of the process

Begin with an independent list $v_1,\ldots,v_k$.

Normalize the first vector:

$$
q_1=\frac{v_1}{\|v_1\|_2}.
$$

Suppose we have already constructed mutually orthonormal vectors $q_1,\ldots,q_{j-1}$ spanning the same subspace as $v_1,\ldots,v_{j-1}$.

Subtract from $v_j$ its projection onto that subspace:

$$
u_j=v_j-\sum_{i=1}^{j-1}(v_j\cdot q_i)q_i.
\tag{5.29}
$$

The residual $u_j$ is orthogonal to all previously constructed $q_i$. Since $v_j$ is not in the span of the earlier vectors, $u_j\ne0$.

We may therefore normalize it:

$$
q_j=\frac{u_j}{\|u_j\|_2}.
\tag{5.30}
$$

The new vector lies in the span of the first $j$ original vectors. Conversely, rewriting Equation (5.29) expresses $v_j$ as a combination of the first $j$ orthonormal vectors. Hence the two spans remain equal at every stage.

By induction, the process constructs an orthonormal basis of the original span.

In particular, every finite-dimensional real inner-product space admits an orthonormal basis: take any basis and apply this process using its inner product and induced norm.

### 5.11.3 Worked numerical example

Let

$$
v_1=(1,1,0),\qquad v_2=(1,0,1).
$$

The first vector has Euclidean norm $\sqrt2$, giving

$$
q_1=\frac{1}{\sqrt2}(1,1,0).
$$

Calculate the dot product of the second input with $q_1$:

$$
v_2\cdot q_1=\frac{1}{\sqrt2}.
$$

Remove its component along $q_1$:

$$
\begin{aligned}
u_2
&=v_2-(v_2\cdot q_1)q_1\\
&=(1,0,1)-\frac12(1,1,0)\\
&=(1/2,-1/2,1).
\end{aligned}
$$

Its norm is

$$
\|u_2\|_2=\sqrt{1/4+1/4+1}=\sqrt{3/2}.
$$

Therefore

$$
q_2=\frac{1}{\sqrt6}(1,-1,2).
$$

Check orthogonality:

$$
q_1\cdot q_2
=\frac{1-1+0}{\sqrt{12}}=0.
$$

Both norms equal one. The vectors $q_1,q_2$ therefore form an orthonormal basis of the same plane spanned by $v_1,v_2$.

### 5.11.4 Project an observation onto the constructed subspace

Take

$$
x=(4,3,2).
$$

The coordinates of its projection in the orthonormal basis are

$$
c_1=x\cdot q_1=\frac7{\sqrt2},
$$

$$
c_2=x\cdot q_2=\frac5{\sqrt6}.
$$

Equation (5.27) gives

$$
\begin{aligned}
p
&=c_1q_1+c_2q_2\\
&=\frac72(1,1,0)+\frac56(1,-1,2)\\
&=\left(\frac{13}{3},\frac83,\frac53\right).
\end{aligned}
$$

The residual is

$$
r=x-p=\left(-\frac13,\frac13,\frac13\right).
$$

Verify that the projection belongs to the plane:

$$
p_1-p_2-p_3
=\frac{13-8-5}{3}=0.
$$

And verify that its residual is orthogonal to the original spanning vectors:

$$
r\cdot v_1=-\frac13+\frac13+0=0,
$$

$$
r\cdot v_2=-\frac13+0+\frac13=0.
$$

The residual norm is

$$
\|r\|_2=\sqrt{\frac19+\frac19+\frac19}
=\frac1{\sqrt3}.
$$

The projection can also be written in the original basis. From Equation (5.6),

$$
p=\frac83 v_1+\frac53 v_2.
$$

The original basis coefficients and the orthonormal basis coefficients differ, although both describe the same vector $p$.

### 5.11.5 Exact dependence versus numerical near-dependence

In exact mathematics, Gram–Schmidt produces a zero residual precisely when a new vector lies in the span of the earlier directions.

In floating-point arithmetic, a computed residual may be very small without being exactly zero. It may result from roundoff in a genuinely dependent input, or it may represent a real but weak independent direction.

For example,

$$
v_1=(1,1),\qquad v_2=(1,1+\varepsilon)
$$

are independent whenever $\varepsilon\ne0$. But when $\varepsilon$ is very small relative to the numerical precision, distinguishing the vectors becomes difficult.

A practical implementation must specify a numerical threshold and understand what it means. Rejecting a nearly dependent vector under a tolerance is a computational decision, not an exact proof that the vector is mathematically dependent.

The classical Gram–Schmidt formula in Equation (5.29) subtracts projections formed from the original incoming vector. A commonly used modified version progressively subtracts each projection from an updated residual. In exact arithmetic the two produce the same result, but their floating-point behavior can differ.

Later chapters will study matrix decompositions, conditioning, and numerically robust algorithms. This chapter's laboratory uses a small modified Gram–Schmidt implementation so that the operations are transparent.


## 5.12 Computational laboratory: a vector library and subspace model

The purpose of this laboratory is to turn the chapter's mathematical definitions into executable operations. We will implement basic vector arithmetic, Gram–Schmidt orthonormalization and orthogonal projection.

Then we will use the library to answer a modelling question: how well can a multidimensional observation be represented using a small collection of known workload directions?

The example uses synthetic dimensionless values, not actual measurements from Ola-RT or a deployed inference service.

### 5.12.1 Specify the model

Imagine that a runtime represents a workload observation by three normalized numerical features:

$$
x=(x_1,x_2,x_3)\in\mathbb R^3.
$$

We are using dimensionless coordinates measured relative to chosen reference scales, so the Euclidean norm is meaningful under the assumption that all three normalized feature errors carry equal weight.

Suppose two idealized workload patterns are

$$
v_1=(1,1,0),\qquad v_2=(1,0,1).
$$

One contributes mainly to the first and second features; the other contributes to the first and third features.

Our simplified ambient model represents observations using arbitrary real combinations of these patterns:

$$
W=\{av_1+bv_2:a,b\in\mathbb R\}.
$$

We accept an important assumption: the coefficients are unrestricted real numbers. If the coefficients represent nonnegative quantities of physical workloads, we would need to impose $a,b\geq0$, yielding a convex cone rather than the full vector subspace. The projection mathematics below would then need to be checked against those constraints.

Here, because we are representing centered or signed features and studying approximation, arbitrary real coefficients are permitted.

For an observed vector $x$, our decision is the approximation $p\in W$ minimizing

$$
\|x-p\|_2^2.
$$

Section 5.10 proved that the orthogonal projection solves this problem.

### 5.12.2 Implement the elementary vector operations

Write the following code in a Python module. It uses the standard library and works with real-valued coordinate vectors of positive finite dimension.

For simplicity, vectors are immutable tuples of ordinary floating-point values. This implementation is an educational one: it rejects nonfinite inputs and mismatched dimensions, but its arithmetic is still subject to floating-point limitations and does not guarantee robust behavior for extreme magnitudes.

```python
from math import fsum, hypot, isfinite, isclose


def vector(values):
    result = tuple(float(x) for x in values)
    if not result:
        raise ValueError("Vectors must have at least one coordinate")
    if not all(isfinite(x) for x in result):
        raise ValueError("Coordinates must be finite")
    return result


def same_dimension(u, v):
    u, v = vector(u), vector(v)
    if len(u) != len(v):
        raise ValueError("Vector dimensions must agree")
    return u, v


def add(u, v):
    u, v = same_dimension(u, v)
    return vector(a + b for a, b in zip(u, v))


def subtract(u, v):
    u, v = same_dimension(u, v)
    return vector(a - b for a, b in zip(u, v))


def scale(a, v):
    a = float(a)
    if not isfinite(a):
        raise ValueError("Scalar must be finite")
    return vector(a * x for x in vector(v))


def dot(u, v):
    u, v = same_dimension(u, v)
    result = fsum(a * b for a, b in zip(u, v))
    if not isfinite(result):
        raise ArithmeticError("Nonfinite dot product")
    return result


def norm_1(v):
    return fsum(abs(x) for x in vector(v))


def norm_2(v):
    # hypot uses scaled arithmetic to compute a Euclidean length.
    result = hypot(*vector(v))
    if not isfinite(result):
        raise ArithmeticError("Nonfinite norm")
    return result


def norm_inf(v):
    return max(abs(x) for x in vector(v))


def normalize(v):
    v = vector(v)
    length = norm_2(v)
    if length == 0:
        raise ValueError("Cannot normalize the zero vector")
    return vector(x / length for x in v)


def linear_combination(coefficients, vectors):
    coefficients = tuple(coefficients)
    vectors = tuple(vector(v) for v in vectors)
    if len(coefficients) != len(vectors):
        raise ValueError("One coefficient required per vector")
    if not vectors:
        raise ValueError("Provide at least one vector")

    n = len(vectors[0])
    if any(len(v) != n for v in vectors):
        raise ValueError("Vector dimensions must agree")

    result = (0.0,) * n
    for coefficient, v in zip(coefficients, vectors):
        result = add(result, scale(coefficient, v))
    return result
```

The operations closely resemble their mathematical definitions.

- `add` and `subtract` use corresponding coordinates.
- `scale` applies the same scalar to each coordinate.
- `dot` multiplies corresponding coordinates and sums the products.
- The norm functions implement three different notions of magnitude.
- `linear_combination` accumulates scaled vectors.

The explicit dimension checks prevent a subtle Python error: `zip` by itself stops at the shorter iterable, so mismatched vectors could otherwise be truncated silently.

The mathematical zero-dimensional space exists, but this particular library supports only positive coordinate dimension. That is an implementation restriction, not a modification of the mathematical definition of a vector space.

Likewise, a mathematical zero linear combination of an empty collection can be defined in a specified ambient space; the library requires a nonempty collection for `linear_combination` because otherwise it cannot infer the ambient coordinate dimension.

Python's `math.fsum` helps improve the summation of floating-point values, but it cannot undo rounding already incurred in individual products. The library uses `hypot` for Euclidean norms rather than explicitly squaring and summing large values. Although this improves scaling compared with the most naive computation, the full library is not a substitute for thoroughly engineered numerical linear algebra software.

### 5.12.3 Implement modified Gram–Schmidt

We now construct an orthonormal basis from a collection of independent vectors.

The implementation performs one modified Gram–Schmidt pass. At each iteration, it removes the direction of an existing unit vector from the current residual.

```python
def orthonormalize(vectors, *, rtol=1e-10):
    vectors = tuple(vector(v) for v in vectors)
    if not isfinite(rtol) or not (0 < rtol < 1):
        raise ValueError("rtol must lie strictly between zero and one")
    if not vectors:
        return []

    n = len(vectors[0])
    if any(len(v) != n for v in vectors):
        raise ValueError("Vector dimensions must agree")
    if len(vectors) > n:
        raise ValueError("Too many vectors for an independent list")

    basis = []

    for v in vectors:
        original_length = norm_2(v)
        if original_length == 0:
            raise ValueError("Zero input vector")

        residual = v
        for q in basis:
            coefficient = dot(residual, q)
            residual = subtract(residual, scale(coefficient, q))

        residual_length = norm_2(residual)
        if residual_length / original_length <= rtol:
            raise ValueError("Dependent or numerically near-dependent input")

        basis.append(normalize(residual))

    return basis
```

In exact arithmetic, the residual after removing one orthogonal direction remains perpendicular to that direction when subsequent orthogonal directions are removed. Thus the progressively updated formula is equivalent to the multi-term subtraction derived in Section 5.11.

The test

```python
residual_length / original_length <= rtol
```

compares the remaining magnitude with the incoming magnitude. It defines a practical relative threshold for rejecting directions whose computed residual is too small to use reliably in this teaching implementation.

A detected near-dependence is not a mathematically exact rank determination. The result depends on input order, floating-point precision, tolerance and the numerical conditioning of the directions.

We deliberately raise an error rather than silently return a smaller basis: this makes the loss of an input direction visible to the caller.

### 5.12.4 Projection and residual analysis

Given an orthonormal basis, use Equation (5.27) to project a vector into its span.

```python
def project(x, basis, *, tol=1e-9):
    x = vector(x)
    basis = tuple(vector(q) for q in basis)

    if not isfinite(tol) or not (0 < tol < 1):
        raise ValueError("tol must lie strictly between zero and one")
    if any(len(q) != len(x) for q in basis):
        raise ValueError("Vector dimensions must agree")
    if len(basis) > len(x):
        raise ValueError("Too many basis vectors")

    for i, q in enumerate(basis):
        if not isclose(dot(q, q), 1.0, rel_tol=0, abs_tol=tol):
            raise ValueError("Basis vectors must have unit norm")
        for previous in basis[:i]:
            if not isclose(dot(q, previous), 0.0,
                           rel_tol=0, abs_tol=tol):
                raise ValueError("Basis vectors must be orthogonal")

    coefficients = tuple(dot(x, q) for q in basis)
    if basis:
        projection = linear_combination(coefficients, basis)
    else:
        projection = (0.0,) * len(x)

    residual = subtract(x, projection)
    return coefficients, projection, residual
```

This function validates its basis to a specified absolute tolerance. For empty basis input, the target space is the zero subspace and the projection is the zero vector in the known ambient dimension.

For a valid orthonormal basis, the results consist of:

1. the coefficients of the projection in that basis;
2. the projection in the standard coordinate system;
3. the remaining residual in the standard coordinate system.

If the supplied basis is only approximately orthonormal, these operations give an approximate orthogonal projection. The validation cannot transform an approximate basis into an exactly orthonormal object.

### 5.12.5 Run the workload example

Append the following code:

```python
patterns = [(1, 1, 0), (1, 0, 1)]
basis = orthonormalize(patterns)

observation = (4, 3, 2)
coefficients, projection, residual = project(observation, basis)

def rounded(v):
    return tuple(round(x, 6) for x in v)

print("Orthonormal basis:")
for q in basis:
    print(rounded(q))

print("Coordinates:", rounded(coefficients))
print("Projection:", rounded(projection))
print("Residual:", rounded(residual))
print("Residual norm:", round(norm_2(residual), 6))
```

Expected output, up to rounding in the final digits:

```text
Orthonormal basis:
(0.707107, 0.707107, 0.0)
(0.408248, -0.408248, 0.816497)
Coordinates: (4.949747, 2.041241)
Projection: (4.333333, 2.666667, 1.666667)
Residual: (-0.333333, 0.333333, 0.333333)
Residual norm: 0.57735
```

The result matches the analytical example from Section 5.11.4.

The magnitude of the residual quantifies the degree to which the observed vector deviates from the chosen linear subspace under the Euclidean metric.

The residual's direction provides additional information. Here the first feature is lower than the model predicts, while the other two features are higher by the same amount.

We should not infer that the residual is necessarily caused by a particular unmodelled phenomenon. It could reflect measurement error, an omitted workload pattern, incorrect normalization or an inadequate additive assumption.

This is an example of interpreting a mathematical approximation in its original modelling context.

### 5.12.6 Independent analytical verification using the plane normal

The known subspace is

$$
W=\{(x,y,z):x-y-z=0\}.
$$

Its orthogonal complement is generated by the normal vector

$$
n=(1,-1,-1).
$$

Instead of constructing an orthonormal basis for the plane, we can project the observation onto the normal direction to obtain its residual:

$$
r=\frac{x\cdot n}{n\cdot n}n.
\tag{5.31}
$$

Then $p=x-r$.

For $x=(4,3,2)$,

$$
x\cdot n=4-3-2=-1,
\qquad n\cdot n=3.
$$

Consequently,

$$
r=-\frac13(1,-1,-1)
=(-1/3,1/3,1/3),
$$

which is exactly the residual derived through Gram–Schmidt.

This provides a separate mathematical route for verifying the computation. It relies on the specific structure of the known plane, rather than repeating the same projection calculation in another way.

When verifying scientific or numerical software, independent formulations can reveal errors that tests duplicating the original algorithm might fail to discover.

### 5.12.7 Test the implementation

Add these tests after the implementation.

```python
from fractions import Fraction
from itertools import product


def close(a, b, *, tol=1e-8):
    return isclose(a, b, rel_tol=tol, abs_tol=tol)


def vector_close(u, v, *, tol=1e-8):
    u, v = same_dimension(u, v)
    return all(close(a, b, tol=tol) for a, b in zip(u, v))


def expect_error(error_type, action):
    try:
        action()
    except error_type:
        return
    raise AssertionError(f"Expected {error_type.__name__}")


def test_vector_library():
    assert add((1, 2), (3, 4)) == (4.0, 6.0)
    assert subtract((1, 2), (3, 4)) == (-2.0, -2.0)
    assert scale(2, (3, -1)) == (6.0, -2.0)
    assert dot((2, 3, -1), (4, -2, 5)) == -3.0

    assert norm_1((3, -4)) == 7
    assert norm_2((3, -4)) == 5
    assert norm_inf((3, -4)) == 4
    assert vector_close(normalize((3, 4)), (0.6, 0.8))

    assert linear_combination(
        (2, -1), ((1, 2), (3, -1))
    ) == (-1.0, 5.0)

    expect_error(ValueError, lambda: add((1, 2), (1, 2, 3)))
    expect_error(ValueError, lambda: normalize((0, 0)))
    expect_error(ValueError, lambda: vector((float("inf"),)))
    expect_error(
        ValueError, lambda: orthonormalize(((1, 2), (2, 4)))
    )

    basis = orthonormalize(((1, 1, 0), (1, 0, 1)))
    assert len(basis) == 2
    assert close(dot(basis[0], basis[0]), 1.0)
    assert close(dot(basis[1], basis[1]), 1.0)
    assert close(dot(basis[0], basis[1]), 0.0)

    x = (4, 3, 2)
    c, p, r = project(x, basis)

    assert vector_close(p, (13/3, 8/3, 5/3))
    assert vector_close(r, (-1/3, 1/3, 1/3))
    assert close(norm_2(r), 1 / (3 ** 0.5))
    assert vector_close(add(p, r), x)

    for q in basis:
        assert close(dot(r, q), 0.0)

    # A vector already in the space is unchanged by projection.
    _, p, r = project((5, 3, 2), basis)
    assert vector_close(p, (5, 3, 2))
    assert vector_close(r, (0, 0, 0))

    # Projection is idempotent: project(project(x)) = project(x).
    _, p, _ = project(x, basis)
    _, p2, _ = project(p, basis)
    assert vector_close(p, p2)

    # Compare to an independent exact-rational normal-vector formula.
    normal = (1, -1, -1)
    for x in product(range(-5, 6), repeat=3):
        numerator = sum(a*b for a, b in zip(x, normal))
        exact_residual = tuple(
            Fraction(numerator * ni, 3) for ni in normal
        )
        exact_projection = tuple(
            Fraction(xi) - ri
            for xi, ri in zip(x, exact_residual)
        )
        _, actual_p, actual_r = project(x, basis)
        assert vector_close(actual_p, exact_projection)
        assert vector_close(actual_r, exact_residual)

    # Edge cases: zero subspace and a full orthonormal coordinate basis.
    _, p, r = project((1, 2), [])
    assert p == (0.0, 0.0)
    assert r == (1.0, 2.0)
    _, p, r = project((1, 2), ((1, 0), (0, 1)))
    assert p == (1.0, 2.0)
    assert r == (0.0, 0.0)

    expect_error(
        ValueError,
        lambda: project((1, 2), ((1, 0), (1, 0)))
    )


test_vector_library()
print("All vector-library tests passed.")
```

The normal-vector comparison checks all $11^3=1,331$ triples with integer coordinates between -5 and 5. It computes the expected result using exact rational arithmetic, independently of the implemented Gram–Schmidt projection.

The finite test does not prove the mathematical statement for every possible vector, nor does it establish numerical accuracy for arbitrary scales or nearly dependent bases. It nevertheless increases confidence that the implementation faithfully corresponds to our model over the examined input range.

The mathematical proof from Section 5.10 remains the justification for exact orthogonal projection in the specified vector space.

### 5.12.8 Operation counts and numerical limitations

Let $n$ be the coordinate dimension and $k$ the number of independent input vectors, where $k\leq n$.

A basic vector operation such as addition, scalar multiplication or a dot product involves a number of coordinate operations proportional to $n$.

Gram–Schmidt computes a growing number of projections for its successive input vectors. Specifically, the $j$th vector requires removing $j-1$ earlier directions. The total number of such pairings is

$$
\sum_{j=1}^k(j-1)=\frac{k(k-1)}2.
$$

Therefore orthonormalization requires $O(nk^2)$ scalar arithmetic operations, counting the input and output norms too. The basis storage is $O(nk)$ coordinates.

Projection with an already verified orthonormal basis requires $k$ dot products and $k$ scaled-vector contributions, giving $O(nk)$ arithmetic operations. Our teaching routine additionally verifies its entire basis on every call, which requires $O(nk^2)$ operations. A production design could validate a fixed basis once and reuse it, provided that later mutation is prevented.

These counts concern abstract scalar operations. Actual runtime depends on representation, memory layout, Python overhead, hardware and numerical implementation.

A dot product is a common computational primitive. A hardware implementation may exploit parallel multiply-accumulate operations, pipelining or reduction trees. But as we will learn in the later numerical and processor studies, mathematically equivalent arithmetic arrangements may produce different floating-point results or require different hardware resources.

For robust production numerical linear algebra, one should use well-tested libraries and select algorithms appropriate to the problem's conditioning. A single modified Gram–Schmidt pass is not guaranteed to maintain sufficient orthogonality for difficult inputs. Later chapters will discuss more robust matrix factorizations and the principles behind such choices.

### 5.12.9 Model interpretation: from approximation to a policy input

The residual magnitude can become a feature in a decision system. For example, define an illustrative predicate

$$
\operatorname{outside}(x)
\quad\Longleftrightarrow\quad
\|x-\operatorname{proj}_W(x)\|_2>\tau,
$$

where $\tau$ is a chosen dimensionless threshold.

If a hypothetical runtime observes an unusually large residual, it might flag the observation for further investigation. The residual alone does not establish the underlying workload regime or prove that changing an execution policy is beneficial.

A complete adaptive decision model would need to specify how the subspace and threshold are estimated or chosen, how observations vary over time, what actions are permitted, and what costs and benefits are associated with those actions.

The vector-space representation supplies one mathematical ingredient. It should not be mistaken for the entire decision policy.

This illustrates how foundations build upon one another. Set theory supplies admissible domains; functions describe mappings; vector spaces provide representations and decompositions; probability will describe uncertainty; and optimization and sequential decision theory will connect those representations to actions.

### Laboratory tasks

1. Use the library to calculate all three norms of $(2,-3,6)$. Explain the differing results in terms of possible error objectives.
2. Implement a function computing Euclidean distance between vectors and verify the triangle inequality on several synthetic triples. Distinguish mathematical proof from finite testing.
3. Extend the library with a weighted dot product and weighted norm. Validate that each weight is strictly positive and matches the coordinate dimension.
4. Replace the input patterns with $(1,0,1)$, $(0,1,1)$ and $(1,1,2)$. Predict whether orthonormalization should succeed and explain why.
5. Test the near-dependent pair $(1,1)$ and $(1,1+\varepsilon)$ over several values of $\varepsilon$. Record when the library rejects the input for a fixed tolerance, and explain why the threshold is not an exact mathematical rank test.
6. Construct a three-dimensional space whose first two basis directions span a plane. Generate observations lying exactly in the plane and observations with added normal components. Verify the relationship between added component magnitude and projection residual.
7. Modify the workload interpretation so that the two original pattern coefficients must be nonnegative. Find an observation for which the unrestricted projection violates this condition. Explain why a constrained optimization formulation is needed instead.
8. Compare projection errors after different feature scaling choices. Explain how rescaling a coordinate changes the implicit relative weighting of its residual.
9. Implement the dot product with a simple loop and compare it to the `fsum` version using test vectors with mixed magnitudes. Investigate accuracy separately from execution time.
10. Consider implementing vector addition, scalar multiplication and dot product in a small Rust library or, as a hardware exercise, as integer or fixed-point primitives in Hardcaml. State the representation, scaling, overflow behavior and accumulation assumptions before writing the implementation.

## 5.13 Common mistakes and mathematical habits

| Mistake | Consequence | Corrective question |
|---|---|---|
| Confusing a vector with its coordinates | Treating the same vector in two bases as different objects | Which basis defines these coordinates? |
| Ignoring units and feature scales | Adding incompatible quantities or comparing meaningless distances | Do operations preserve the quantities' intended meaning? |
| Calling any set of tuples a vector space | Overlooking closure or missing zero | Is the collection closed under every real linear combination? |
| Confusing affine sets with subspaces | Treating a translated plane as a linear space | Does the set contain the zero vector? |
| Assuming distinct vectors are independent | Retaining redundant directions | Is there a nontrivial zero linear combination? |
| Confusing pairwise nonproportionality with independence | Missing dependence involving three or more vectors | Have all possible linear combinations been considered? |
| Equating stored coordinate count with subspace dimension | Missing constraints that reduce degrees of freedom | How many independent directions generate the actual space? |
| Summing individual projections onto nonorthogonal directions | Producing an incorrect closest vector | Are the chosen projection directions orthonormal? |
| Normalizing the zero vector | Division by zero | Does the vector have nonzero length? |
| Using Euclidean projection for a different error objective | Solving the wrong approximation problem | Which norm or metric defines the intended error? |
| Treating a numerical tolerance as an exact mathematical theorem | Misclassifying weak independent directions | Is the conclusion exact or numerical? |
| Confusing unrestricted span with a feasible decision set | Returning negative or otherwise invalid coefficients | Do the coefficients have additional constraints? |

A useful workflow follows directly from this chapter.

First identify the objects and the field of allowed scalars. Next decide whether the relevant sets form vector spaces, subspaces or more restricted feasible collections. Identify independent directions and select a basis. Only then choose a geometric structure, such as an inner product or norm, suited to the modelling purpose.

Finally, derive the required computation and verify it against the mathematical representation.

## Chapter summary

Vectors generalize numerical quantities into objects that support addition and scalar multiplication. In coordinate spaces, these operations act component by component, but vector spaces also include functions, polynomials, sequences and arrays.

A vector space is defined by algebraic axioms. Its subspaces are nonempty subsets closed under all linear combinations. Affine and convex sets possess related but different structures and often arise as feasible sets in optimization.

The span of a collection is the set of every linear combination of its vectors. Linear dependence indicates redundancy, while independence identifies directions that cannot be constructed from one another. A basis is both spanning and independent, guaranteeing a unique coordinate representation of every vector. In finite-dimensional spaces, every basis has the same number of vectors, the dimension.

Inner products supply geometry through lengths, dot products, angles and orthogonality. Norms generalize magnitude and distance; different norms describe different notions of error. Orthogonal projection decomposes a vector into its closest component in a subspace and an orthogonal residual. Gram–Schmidt constructs orthonormal bases, making such decompositions particularly easy to compute.

The laboratory demonstrated how these mathematical properties become software operations and how vector geometry can reveal the adequacy or limitations of a simplified workload representation.

## Exercises

Attempt the exercises independently before consulting the selected hints. For proofs, give a clear domain, hypothesis and conclusion. For vector calculations, distinguish exact expressions from approximate numerical values.

### A. Coordinates and arithmetic

**5.1** Let $u=(2,-1,3)$ and $v=(4,2,-2)$. Compute $u+v$, $u-v$, $3u$, $-2v$ and $2u-3v$.

**5.2** A point moves from $(2,1,-1)$ to $(5,4,3)$. Compute its displacement and Euclidean displacement magnitude.

**5.3** Three request types have dimensionless resource vectors $(3,1,2)$, $(1,4,1)$ and $(2,2,0)$. Compute their combined resource vector if the numbers selected are 2, 3 and 4 respectively. State the assumption that makes linear combination appropriate.

**5.4** Let $v_1=(2,1)$, $v_2=(1,-2)$ and $x=(5,0)$. Determine coefficients $a,b$ such that $x=av_1+bv_2$.

**5.5** Explain why a vector of queue length, latency and memory usage should not automatically be assigned a Euclidean norm. Propose a meaningful normalized representation.

**5.6** Prove directly from the coordinate definitions that $a(u+v)=au+av$ for $u,v\in\mathbb R^n$ and real $a$.

### B. Vector spaces and subspaces

**5.7** Verify that $\mathbb R^2$ with ordinary addition and scalar multiplication satisfies the eight vector-space axioms.

**5.8** Determine whether each subset of $\mathbb R^2$ is a real vector subspace. Prove your answer or give a counterexample:

a. $\{(x,y):y=3x\}$.

b. $\{(x,y):y=3x+1\}$.

c. $\{(x,y):xy=0\}$.

d. $\{(x,y):x\geq0,\ y\geq0\}$.

**5.9** Prove that the set of real triples satisfying $2x-y+4z=0$ is a subspace.

**5.10** Determine whether the space of real polynomials of degree at most three is a vector space, and whether the set of polynomials of degree exactly three is one.

**5.11** Prove that the pointwise sum and real scalar multiple of functions that vanish at a fixed input $t_0$ also vanish at $t_0$. What does this establish about the corresponding subset of a real function space?

**5.12** Prove that the intersection of two vector subspaces is a subspace.

**5.13** Let $U$ and $W$ be two subspaces of the same vector space. Prove that $U\cup W$ is a subspace if and only if one is contained in the other.

**5.14** Show that the set $C=\{(x,y):x+y=1,\ x\geq0,\ y\geq0\}$ is convex but not a subspace.

### C. Span, independence and bases

**5.15** Determine whether $(4,3)$ belongs to the span of $(1,1)$ and $(1,-1)$. If so, find its coefficients.

**5.16** Describe the span of $(2,4,6)$ and $(1,2,3)$. Is their collection independent?

**5.17** Determine whether the vectors $(1,0,1)$, $(0,1,1)$ and $(1,1,2)$ are independent. If dependent, exhibit a nontrivial zero combination.

**5.18** Show that $(1,2)$ and $(3,4)$ are independent by solving the equation $a(1,2)+b(3,4)=0$.

**5.19** Find a basis for the subspace $W=\{(x,y,z):x+y+z=0\}$ of $\mathbb R^3$. Prove that your proposed basis is both independent and spanning.

**5.20** Extend $(1,1,1)$ to a basis of $\mathbb R^3$. Explain why your extension adds independent directions.

**5.21** Find a basis for the span of $(1,0,0)$, $(1,1,0)$ and $(2,1,0)$. Determine its dimension.

**5.22** In $\mathcal P_3(\mathbb R)$, express $2-3t+t^2+4t^3$ in the standard monomial basis. Then rewrite it using $(1,t-1,(t-1)^2,(t-1)^3)$.

**5.23** Explain why the same complex number space has dimension two over $\mathbb R$ and dimension one over $\mathbb C$.

**5.24** Prove that if $U\subseteq V$ and both are finite-dimensional vector spaces of equal dimension, then $U=V$.

**5.25** Let $U=\operatorname{span}((1,0,0),(0,1,0))$ and $W=\operatorname{span}((0,1,0),(0,0,1))$. Find $U\cap W$, $U+W$ and all three dimensions; verify Equation (5.9).

### D. Norms, inner products and geometry

**5.26** Compute the 1-norm, 2-norm and infinity norm of $(2,-3,6)$.

**5.27** Evaluate the dot product and cosine similarity of $u=(1,2)$ and $v=(2,-1)$. Interpret the result.

**5.28** Normalize $v=(3,-4,12)$. Verify that the resulting vector has Euclidean norm one.

**5.29** Find a nonzero vector in $\mathbb R^3$ orthogonal to both $(1,1,0)$ and $(1,0,1)$.

**5.30** Prove that a collection of mutually orthogonal nonzero vectors is independent.

**5.31** Verify Cauchy–Schwarz for $(1,2,3)$ and $(2,1,0)$ numerically, then give an example where equality holds.

**5.32** Prove the triangle inequality for the infinity norm using the scalar triangle inequality.

**5.33** Show that the function $N(x,y)=|x|$ on $\mathbb R^2$ is not a norm, despite being nonnegative and absolutely homogeneous.

**5.34** Let $w=(2,1,4)$. Compute the weighted inner product of $u=(1,2,3)$ and $v=(3,1,2)$, and compute the weighted norm of $u$.

**5.35** Prove that the infinity norm on $\mathbb R^2$ does not arise from an inner product by finding a counterexample to the parallelogram identity.

**5.36** Prove the identity $\|u-v\|_2^2=\|u\|_2^2+\|v\|_2^2-2u\cdot v$. Explain the effect of increasing the angle while holding both nonzero vector magnitudes fixed.

### E. Projections and orthonormal bases

**5.37** Compute the orthogonal projection of $(3,4)$ onto the line spanned by $(2,1)$. Determine the residual and verify its orthogonality.

**5.38** Let $W=\operatorname{span}((1,0,0),(0,0,1))$. Find the Euclidean projection of $(2,3,4)$ onto $W$ and its residual.

**5.39** Prove that orthogonal projection onto a subspace is idempotent: projecting a vector that is already the projection leaves it unchanged.

**5.40** Apply Gram–Schmidt to $(1,1,0)$ and $(0,1,1)$ to construct an orthonormal basis of their span.

**5.41** Apply Gram–Schmidt by hand to $(1,0,1)$, $(1,1,0)$ and $(0,1,1)$. Verify the three resulting unit vectors are mutually orthogonal.

**5.42** Find the orthogonal complement of $W=\{(x,y,z):x+2y-z=0\}$. Use the complement to project $(3,1,2)$ onto $W$.

**5.43** Construct a numerical example showing that adding the individual Euclidean projections onto two nonorthogonal lines does not generally equal projection onto their combined span.

### F. Computation and modelling

**5.44** Implement an inner product, Euclidean norm and normalization operation using your preferred programming language. Include dimension and zero-input tests.

**5.45** Model a synthetic two-pattern workload using linearly independent vectors of your choice in $\mathbb R^3$. Construct a vector that belongs to their span and another that does not. Compute the projections and explain the residuals.

**5.46** Investigate how the weighted metric $\|x\|_w$ changes the closest point to $(4,3,2)$ on the workload subspace. Derive the weighted projection using the weighted inner product and compare it to the Euclidean projection.

**5.47** Design a sparse vector representation for an extremely high-dimensional coordinate vector containing few nonzero entries. Explain how the dot product can take advantage of this representation and which mathematical operations remain unchanged.

**5.48** Suppose numerical feature vectors depend linearly on one another up to a small error. Distinguish the task of establishing exact algebraic dependence from the task of identifying a useful low-dimensional approximation. Discuss what extra information or threshold is needed in the latter.

**5.49** Define a workload feature space and an admissible decision set in that space. Give an example in which the ambient space is a vector space but its feasible decision set is not a subspace. Explain why that does not invalidate the use of linear algebra.

**5.50** Write a short mathematical specification for a real or fixed-point dot-product unit. Define the input domain, expected output, numerical scaling and allowable error. Explain how the mathematical vector operation differs from the computational circuit that evaluates it.

### Selected hints

- **5.8:** First check whether zero belongs to the set. If it does, check closure under arbitrary linear combinations.
- **5.13:** Suppose neither subspace contains the other. Choose $u\in U\setminus W$ and $w\in W\setminus U$. What would follow if $u+w$ belonged to either subspace?
- **5.19:** Choose two coordinates freely and express the third in terms of them.
- **5.20:** Add a vector not lying on the line through $(1,1,1)$, then add a third outside the span of the first two.
- **5.25:** The common direction lies along the second standard coordinate axis.
- **5.28:** Compute the squared length before taking its square root.
- **5.29:** Solve the two equations obtained by requiring the dot products to vanish.
- **5.30:** Take the dot product of a supposed zero combination with one vector at a time.
- **5.33:** Consider a nonzero vector with first coordinate zero.
- **5.35:** Try the two standard basis vectors.
- **5.37:** Use Equation (5.24). Subtract the projection from the original vector.
- **5.39:** Projections belong to their target subspace, and every vector already in that subspace has approximation error zero.
- **5.41:** Construct the unit vectors in the stated order and keep exact fractions and square roots where possible.
- **5.42:** The coefficients of the homogeneous equation give a normal vector.
- **5.43:** Try $x=(1,0)$ with spanning directions $(1,0)$ and $(1,1)$.
- **5.46:** Equation (5.19) supplies a new geometry; repeat the orthogonality argument using that inner product.
- **5.47:** Preserve the ambient dimension even when zero-valued coordinates are omitted from storage.

## Further reading

1. Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 5, Sections 5.1–5.4. For normed vector spaces, norm comparisons, inner products, orthogonal projections, orthonormalization and the connection to least squares.
2. Higham, Nicholas J., ed. *The Princeton Companion to Applied Mathematics*. Princeton University Press, 2015. Article I.2, Section 1 and its notation table. For standard applied-mathematics conventions covering real and complex coordinate spaces, matrices and mathematical notation.

The examples, formal development of abstract vector spaces, diagrams, proofs, exercises, workload model and computational laboratory were constructed for this series. The supplied references complement the discussion of vector geometry and its numerical applications; the chapter does not reproduce their text.

## Looking ahead

Chapter 6 — *Matrices and Linear Transformations* — will investigate mappings between vector spaces that preserve addition and scalar multiplication. We will learn how a matrix represents such a mapping with respect to chosen bases, why matrix multiplication represents composition, and how changing a basis changes the matrix description.

The independent directions, coordinates, inner products and subspaces established in this chapter will become essential tools for understanding linear systems, matrix decompositions, numerical algorithms and optimization.
