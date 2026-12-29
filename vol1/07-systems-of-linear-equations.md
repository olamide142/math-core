# Chapter 7 — Systems of Linear Equations

> In Chapter 6, a matrix told us what happened when we applied a transformation. In this chapter, we ask what must have happened to produce a particular result.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Formulate a system of linear equations from a physical or computational problem.
- Determine whether a system is inconsistent, has a unique solution, or has infinitely many solutions.
- Explain why elementary row operations preserve the solution set.
- Derive Gaussian elimination, Gauss–Jordan elimination, forward substitution and back substitution.
- Construct particular and homogeneous solutions, including bases for free directions.
- Interpret elimination as LU factorization, use pivoting, and reuse factors for multiple right-hand sides.
- Relate determinants, pivots, rank and invertibility.
- Distinguish conditioning, residuals, forward error and backward error.
- Derive ordinary least squares from orthogonal projection and recognize when a regularized system is useful.
- Implement and test exact and floating-point linear-system solvers, and understand how their mathematical structure affects implementation on modern hardware.

**Prerequisites:** Chapters 5 and 6: basis, dimension, span, inner products, norm, matrix products, linear transformations, rank–nullity and matrix inverses.

**Scope:** All systems are over the real numbers unless otherwise stated. We treat foundational direct methods, an introduction to iterative methods and least squares. Chapter 8 will develop eigenvalues, QR, singular value decomposition and related matrix factorizations in greater depth. Later volumes will study large-scale numerical optimization and stochastic systems.

---

## 7.1 The inverse problem: from outcomes to unknowns

A linear transformation describes how an input produces an output. Solving a linear system reverses this question: given the output and the transformation, find an input consistent with that output.

Consider two classes of work in a computational system. Under a deliberately simplified measurement model, a job of class 1 uses 2 compute units and 1 memory unit; a job of class 2 uses 1 compute unit and 3 memory units. Suppose the observed totals are 11 compute and 13 memory units.

If $x$ is the number of class-1 jobs and $y$ is the number of class-2 jobs, then

$$
\begin{aligned}
2x+y&=11,\\
x+3y&=13.
\end{aligned}
$$

The first equation restricts the possible pair $(x,y)$ to a line. The second restricts it to another line. Their intersection is the solution.

From the first equation, $y=11-2x$. Substitute into the second:

$$
x+3(11-2x)=13
\Rightarrow -5x=-20
\Rightarrow x=4.
$$

Then $y=11-8=3$. Verify against both original equations: $2(4)+3=11$ and $4+3(3)=13$.

Written in matrix notation, the problem and its answer are

$$
A=\begin{bmatrix}2&1\\1&3\end{bmatrix},
\qquad b=\begin{bmatrix}11\\13\end{bmatrix},
\qquad Ax=b,
\qquad x_{\mathrm{vec}}=\begin{bmatrix}4\\3\end{bmatrix}.
$$

We use $x$ for an entire unknown vector in the remainder of the chapter; its components will be denoted $x_1,x_2,\ldots$.

The numbers in this example are synthetic accounting coefficients. Real scheduling problems may have integrality, nonlinear resource consumption and uncertain measurements. Before solving a mathematical model, decide what physical assumptions make its equations appropriate.

### 7.1.1 Why this problem recurs everywhere

Linear systems arise in at least three broad ways:

1. **Exact constraints.** Flow conservation, circuit equations, balances of physical quantities and coordinate changes can be linear under suitable assumptions.
2. **Approximation.** A nonlinear problem can be approximated near a point by a linear problem. Repeatedly solving these smaller problems is a powerful computational strategy.
3. **Inference.** Observed data may be related to unknown parameters by a linear measurement model. Recovering the parameters becomes a system of equations, or a least-squares problem if the data are inconsistent.

The same mathematical machinery may therefore appear inside a simulation of a heat equation, a regression algorithm, an optimization solver and a runtime telemetry system.

### 7.1.2 Standard form

An $m$-equation system with $n$ unknowns is

$$
\sum_{j=1}^n a_{ij}x_j=b_i,
\quad i=1,\ldots,m.
$$

Collect the data into

$$
A\in\mathbb R^{m\times n},\quad
x\in\mathbb R^n,\quad b\in\mathbb R^m.
$$

Then $Ax=b$. Rows represent equations and columns represent the unknowns' contributions to each equation. The right-hand side is given; $x$ is unknown.

A linear system is not necessarily square. The relation between $m$ and $n$ is useful background information but does not alone determine whether a solution exists. For example, a system with one equation and one unknown, $0x=1$, has no solution, while $0x=0$ has infinitely many.

---

## 7.2 Geometry and solvability

### 7.2.1 The intersection of constraints

In two dimensions, a nontrivial linear equation $a_1x_1+a_2x_2=b$ describes a line. Its normal vector is $(a_1,a_2)^T$. In higher dimensions, a nontrivial equation describes a hyperplane: a flat set of dimension $n-1$.

A system asks for the intersection of all such sets.

~~~text
Unique solution          No solution              Infinitely many
   \    /                  /    /                     /
    \  /                  /    /                     /
     ●                   /    /                     /  coincident
    / \                 /    /                     /   constraints
~~~

These two-dimensional cases generalize. The intersection of three planes may be a point, a line, a plane or an empty set. Some equations may be redundant.

Three examples:

| Equations | Result |
|---|---|
| $x_1+x_2=4$, $x_1-x_2=2$ | Unique: $(3,1)^T$ |
| $x_1+x_2=4$, $2x_1+2x_2=9$ | Inconsistent |
| $x_1+x_2=4$, $2x_1+2x_2=8$ | Infinite: $(4-t,t)^T$ |

The first two equations of the last system represent the same line. Multiplying an equation by a nonzero number gives another description of the same constraint.

### 7.2.2 The column-space view

Chapter 6 established

$$
Ax=x_1a_1+\cdots+x_na_n,
$$

where $a_j$ is column $j$ of $A$. The equation $Ax=b$ asks whether $b$ can be constructed as a linear combination of the columns.

Therefore:

$$
\boxed{Ax=b\text{ is consistent}\ \Longleftrightarrow\ b\in\operatorname{im}A.}
$$

Example:

$$
A=\begin{bmatrix}1&2\\2&4\\3&6\end{bmatrix}.
$$

The image is the line spanned by $(1,2,3)^T$. The target $(2,4,6)^T$ is attainable. The target $(2,4,7)^T$ is not, because its last component does not have the necessary ratio.

This explains inconsistency as a geometric property of the target, not as a failure of the solver.

### 7.2.3 Homogeneous and nonhomogeneous systems

A homogeneous system has right-hand side zero:

$$
Ax=0.
$$

It always admits the trivial solution $x=0$. Its complete solution set is $\ker A$, a vector subspace. If rank is $r$, rank–nullity gives the dimension $n-r$.

For a nonhomogeneous consistent system, let $x_p$ be one particular solution. Then the complete solution set is

$$
\boxed{\{x:Ax=b\}=x_p+\ker A.}
$$

**Proof.** If $x$ is another solution, then $A(x-x_p)=b-b=0$. Hence $x-x_p\in\ker A$. Conversely, if $v\in\ker A$, then $A(x_p+v)=b+0=b$. Both inclusions hold.

The notation $x_p+\ker A$ describes a translated subspace, an affine set. When $b\ne0$, this solution set does not contain zero and is not itself a vector subspace.

For example,

$$
x_1+2x_2-x_3=5
$$

has the particular solution $(5,0,0)^T$ and the homogeneous solutions $s(-2,1,0)^T+t(1,0,1)^T$. Every solution is

$$
x=\begin{bmatrix}5\\0\\0\end{bmatrix}
+s\begin{bmatrix}-2\\1\\0\end{bmatrix}
+t\begin{bmatrix}1\\0\\1\end{bmatrix},
\quad s,t\in\mathbb R.
$$

If the unknowns are counts or probabilities, additional domain constraints may reduce the permitted set. Solving the real linear system alone does not enforce $x_i\ge0$, $x_i\in\mathbb Z$, or any other restriction.

### 7.2.4 A complete classification by rank

Let $[A\mid b]$ be the augmented matrix obtained by attaching $b$ as one additional column.

Because the columns of $A$ are included in the augmented matrix, the rank can only remain unchanged or increase by one. It remains unchanged precisely when $b$ is in their span.

**Consistency theorem.**

$$
Ax=b\text{ is consistent}
\iff\operatorname{rank}A=\operatorname{rank}[A\mid b].
$$

When consistent, the solution set has $n-\operatorname{rank}A$ free dimensions.

| Condition | Solution set |
|---|---|
| $\operatorname{rank}A<\operatorname{rank}[A\mid b]$ | Empty |
| Both ranks equal $n$ | One solution |
| Both ranks equal $r<n$ | Affine set of dimension $n-r$ |

Over $\mathbb R$, a consistent system with at least one free dimension has infinitely many solutions.

For a tall full-column-rank matrix, a consistent system has a unique solution but a general target need not be consistent. For a wide full-row-rank matrix, every target is consistent but uniqueness is impossible. A square full-rank matrix gives a unique solution for every target.

An important caution for numerical computation: these statements concern exact rank. Near-dependent columns can make deciding rank from rounded measurements a problem of numerical tolerance and model uncertainty.

---

## 7.3 Elementary row operations

Our goal is to convert a complicated system into an easier equivalent one. We need transformations that do not change which vectors satisfy the system.

The three elementary row operations are:

1. Exchange two rows: $R_i\leftrightarrow R_j$.
2. Multiply a row by a nonzero scalar: $R_i\leftarrow cR_i$, $c\ne0$.
3. Replace one row with itself plus a multiple of another: $R_i\leftarrow R_i+cR_j$, $i\ne j$.

Every operation must be applied to the entire augmented row, including the right-hand side.

### 7.3.1 Why they preserve solutions

Each operation is reversible. Exchanging rows twice restores the original system; multiplying by $c$ is undone by multiplying by $1/c$; adding $cR_j$ is undone by subtracting $cR_j$.

Any vector satisfying the original equations satisfies every recombined equation. Reversibility establishes the converse: a vector satisfying the new equations must satisfy the old ones. Thus their solution sets coincide.

Multiplying a row by zero is not permitted, because it discards the equation and cannot be undone. Adding one equation to another without retaining a way to reconstruct the original constraints can likewise change the solution set.

### 7.3.2 Row operations as matrix multiplication

Each row operation corresponds to multiplication on the left by an invertible elementary matrix.

For a three-row system, to subtract twice the first row from the third, use

$$
E=\begin{bmatrix}1&0&0\\0&1&0\\-2&0&1\end{bmatrix}.
$$

Then $EA$ has the modified third row and $Eb$ has the corresponding modified right-hand side. The equivalence is

$$
Ax=b\iff EAx=Eb.
$$

Indeed, multiplying by the inverse $E^{-1}$ recovers the original equation. That inverse has entry $2$ in position $(3,1)$ instead of $-2$.

Elementary row operations preserve the kernel, rank and row space of the coefficient matrix. They do **not** generally preserve its column space as a subset of $\mathbb R^m$, since they transform the output coordinates through $E$.

Column operations are different: they act on the variables or their coordinate representation. Blindly performing column operations on an augmented system while keeping the unknown vector unchanged generally changes the solution set.

### 7.3.3 Echelon forms

A matrix is in row echelon form (REF) if:

- All zero rows are below all nonzero rows.
- The first nonzero entry of each nonzero row (the leading entry or pivot) is strictly to the right of the pivot in the row above.
- Entries below every pivot vanish.

For example,

$$
\begin{bmatrix}
2&1&-1&4\\
0&3&2&1\\
0&0&0&5\\
0&0&0&0
\end{bmatrix}
$$

has pivots in columns 1, 2 and 4.

Reduced row echelon form (RREF) additionally requires every pivot to equal 1 and every other entry in its column to equal zero.

For instance,

$$
\begin{bmatrix}
1&0&2&0\\
0&1&-3&0\\
0&0&0&1\\
0&0&0&0
\end{bmatrix}
$$

is in reduced row echelon form.

A zero row on the coefficient side may have a nonzero right-hand side. When treating an augmented matrix as a system, a pivot in the last column with all coefficient entries zero exposes an inconsistency.

REF is not unique: different row-operation sequences give different echelon matrices. RREF is unique for a given matrix. The important practical point is that systematic elimination identifies pivot and free variables reliably in exact arithmetic.

---

## 7.4 Gaussian elimination

Gaussian elimination converts a system into echelon form using row operations, avoiding the need for ad hoc symbolic substitution.

### 7.4.1 The algorithm's central idea

Suppose row $k$ has a nonzero pivot $a_{kk}$ and we wish to eliminate the entry $a_{ik}$ in row $i>k$. Set

$$
\ell_{ik}=\frac{a_{ik}}{a_{kk}}.
$$

Apply

$$
R_i\leftarrow R_i-\ell_{ik}R_k.
$$

The new entry in column $k$ is $a_{ik}-\ell_{ik}a_{kk}=0$. Every other coefficient and the right-hand side are updated similarly.

The pivot row stays fixed during this step. After clearing the column below the pivot, move to the next pivot.

For a rectangular or singular system, the pivot column and pivot row may have different indices. If a column has no nonzero entry among unused rows, skip that column and consider the next one. If an entry above the current pivot is nonzero, it does not prevent echelon form.

### 7.4.2 Complete worked example

Solve

$$
\begin{aligned}
2x_1+x_2-x_3&=1,\\
4x_1+3x_2+x_3&=11,\\
-2x_1+2x_2+3x_3&=8.
\end{aligned}
$$

Form the augmented matrix:

$$
\left[\begin{array}{rrr|r}
2&1&-1&1\\
4&3&1&11\\
-2&2&3&8
\end{array}\right].
$$

Pivot on 2. The multipliers for rows 2 and 3 are 2 and $-1$.

$$
R_2\leftarrow R_2-2R_1,\qquad
R_3\leftarrow R_3+R_1.
$$

The result is

$$
\left[\begin{array}{rrr|r}
2&1&-1&1\\
0&1&3&9\\
0&3&2&9
\end{array}\right].
$$

Now pivot on the 1 in row 2. Subtract three times row 2 from row 3:

$$
\left[\begin{array}{rrr|r}
2&1&-1&1\\
0&1&3&9\\
0&0&-7&-18
\end{array}\right].
$$

The third equation yields $x_3=18/7$. The second then gives

$$
x_2=9-3(18/7)=9/7.
$$

The first gives

$$
2x_1=1-9/7+18/7=16/7
\Rightarrow x_1=8/7.
$$

So $x=(8/7,9/7,18/7)^T$. Verify with the original coefficients:

$$
Ax=\frac17\begin{bmatrix}16+9-18\\32+27+18\\-16+18+54\end{bmatrix}
=\begin{bmatrix}1\\11\\8\end{bmatrix}.
$$

Verification uses the original system, not merely the final triangular form. This matters when debugging an implementation.

### 7.4.3 Back substitution

In the square full-rank case, eliminating the entries below each pivot gives an upper triangular system $Ux=c$.

The last row gives $x_n=c_n/u_{nn}$. Once $x_{i+1},\ldots,x_n$ are known, solve row $i$:

$$
\boxed{x_i=\frac{c_i-\sum_{j=i+1}^n u_{ij}x_j}{u_{ii}},
\quad i=n,n-1,\ldots,1.}
$$

Every denominator must be nonzero. A zero diagonal element invalidates the assumption that this triangular system has a unique solution.

For a lower triangular system $Ly=b$, solve from the first row downward:

$$
\boxed{y_i=\frac{b_i-\sum_{j=1}^{i-1}l_{ij}y_j}{l_{ii}},
\quad i=1,\ldots,n.}
$$

This is forward substitution. If $L$ has ones on its diagonal (unit lower triangular), the divisions disappear.

### 7.4.4 When a pivot is zero

Consider

$$
\left[\begin{array}{rr|r}0&2&6\\1&3&11\end{array}\right].
$$

The first coefficient is zero, but the system is nonsingular. Exchange rows:

$$
\left[\begin{array}{rr|r}1&3&11\\0&2&6\end{array}\right].
$$

Then $x_2=3$, $x_1=2$. A zero candidate pivot does not necessarily indicate singularity. It may indicate that the row order is unsuitable.

If every available entry in that pivot column is zero, a rectangular echelon algorithm skips the column. In square nonsingular elimination with row swaps, this situation at a required pivot indicates singularity.

### 7.4.5 Why elimination terminates

Maintain two indices: the next unused row and the next candidate column.

For each column, search the unused rows for a nonzero entry. If found, bring it into the next pivot row, eliminate entries below it, and advance the row index. Whether or not a pivot is found, advance the column index. There are only $n$ coefficient columns. The algorithm terminates after at most $n$ column searches and $\min(m,n)$ pivots.

The invariant is:

- Already selected pivot columns are zero below their pivots.
- Already processed rows are not altered by subsequent elimination below them (apart from later optional reductions above the pivots).
- The current system remains row-equivalent to the original system.

These properties follow from elementary row operations and the fact that later pivot rows have zeros in earlier pivot columns. Their combination proves that the output is an equivalent echelon system.

### 7.4.6 Arithmetic cost

For dense square $n\times n$ Gaussian elimination without counting pivot search or the right-hand side, step $k$ performs approximately $(n-k)^2$ multiply-subtract updates to the trailing matrix and $n-k$ divisions for multipliers.

The number of trailing updates is

$$
\sum_{k=1}^{n-1}(n-k)^2=\frac{(n-1)n(2n-1)}6.
$$

Counting a multiplication and subtraction as two floating-point operations gives a leading cost of $\frac23n^3$ operations. Back substitution costs $O(n^2)$ operations. Pivot searches and row interchanges add lower-order work and data movement.

For $n=1000$, the leading elimination cost is roughly $6.67\times10^8$ floating-point operations. Merely storing a dense $1000\times1000$ matrix in 64-bit floating point requires $8{,}000{,}000$ bytes (about 7.63 MiB), excluding metadata and additional workspace.

The arithmetic count is not a performance prediction. Real runtime depends on memory hierarchy, parallelism, layout, optimized kernels, precision and hardware. LU factorization can be blocked so that most arithmetic is formulated as matrix multiplication, which makes it much more amenable to optimized implementations.

---

## 7.5 Gauss–Jordan elimination and complete solution sets

Gaussian elimination typically stops at echelon form and uses substitution. Gauss–Jordan elimination continues until the matrix is in reduced row echelon form.

After finding a pivot, scale its row to make the pivot 1 and eliminate entries in that column above as well as below it. Alternatively, first construct REF and then work upward through the pivots.

### 7.5.1 A unique system in RREF

Take

$$
\left[\begin{array}{rr|r}2&1&11\\1&3&13\end{array}\right].
$$

Exchange rows, subtract twice the new row 1 from row 2, scale row 2 by $-1/5$, then subtract three times row 2 from row 1:

$$
\left[\begin{array}{rr|r}1&3&13\\2&1&11\end{array}\right]
\rightarrow
\left[\begin{array}{rr|r}1&3&13\\0&-5&-15\end{array}\right]
\rightarrow
\left[\begin{array}{rr|r}1&3&13\\0&1&3\end{array}\right]
\rightarrow
\left[\begin{array}{rr|r}1&0&4\\0&1&3\end{array}\right].
$$

The solution is directly visible.

### 7.5.2 Free variables in an underdetermined system

Consider

$$
\left[\begin{array}{rrrr|r}
1&2&0&-1&3\\
2&4&1&1&8\\
3&6&1&0&11
\end{array}\right].
$$

Subtract twice the first row from the second and three times the first from the third:

$$
\left[\begin{array}{rrrr|r}
1&2&0&-1&3\\
0&0&1&3&2\\
0&0&1&3&2
\end{array}\right].
$$

Subtract the second row from the third. The resulting matrix is already RREF:

$$
\left[\begin{array}{rrrr|r}
1&2&0&-1&3\\
0&0&1&3&2\\
0&0&0&0&0
\end{array}\right].
$$

The pivots occur in columns 1 and 3. Variables $x_1,x_3$ are pivot variables and $x_2,x_4$ are free. Let $x_2=s$, $x_4=t$.

$$
x_1=3-2s+t,\qquad x_3=2-3t.
$$

Hence

$$
x=\begin{bmatrix}3\\0\\2\\0\end{bmatrix}
+s\begin{bmatrix}-2\\1\\0\\0\end{bmatrix}
+t\begin{bmatrix}1\\0\\-3\\1\end{bmatrix}.
$$

This is a particular solution plus two independent homogeneous directions. The two free coordinates can be chosen independently, so they give a basis for a kernel of dimension 2.

To verify the parameterization, observe that $(3,0,2,0)^T$ maps to $(3,8,11)^T$ and the other two displayed vectors map to zero.

### 7.5.3 Overdetermined systems

More equations than unknowns does not automatically imply inconsistency. Consider

$$
\begin{aligned}
x_1+x_2&=5,\\
2x_1-x_2&=1,\\
3x_1&=6.
\end{aligned}
$$

The third equation is the sum of the first two. All three are satisfied by $(2,3)^T$. If the last right-hand side were 7 instead, subtracting the sum of the first two from the third would produce $0=1$. The resulting augmented RREF would have a pivot in the final column.

Noise often causes inconsistencies in overdetermined systems. Instead of pretending all equations are exact, we may use a least-squares approximation (Section 7.11).

### 7.5.4 Extracting bases from elimination

Given the RREF of a coefficient matrix:

- Nonzero rows form a basis of the original row space.
- Pivot columns identify linearly independent columns of the **original** matrix, which form a basis of its image.
- Setting each free coordinate successively to 1, with the other free coordinates zero, and solving the homogeneous reduced system gives a kernel basis.

Why use columns of the original matrix? Row operations multiply $A$ on the left by an invertible matrix. They preserve linear dependencies between columns but move the columns into a potentially different subspace. The indices of pivot columns transfer back to the original matrix; the altered column vectors need not.

### 7.5.5 Choosing the appropriate method

Gauss–Jordan is useful for learning the solution structure, constructing null-space bases and manipulating exact symbolic systems. For a dense nonsingular square system, Gaussian elimination with back substitution is usually preferred over fully reducing every column to solve a single right-hand side. It has less elimination work and fits naturally into reusable matrix factorizations.

If all we need is $Ax=b$, constructing the entire inverse of $A$ by Gauss–Jordan elimination is normally wasteful. The inverse represents the solutions for all standard-basis right-hand sides, most of which may never be needed.

---

## 7.6 LU factorization: separate the matrix from the data

Suppose you have to solve the same physical model for hundreds of different inputs $b$. It is unnecessary to repeat the expensive elimination of $A$ every time. Instead, decompose the coefficient matrix into simpler matrices.

### 7.6.1 Deriving LU from elimination

Consider the coefficient matrix from Section 7.4:

$$
A=\begin{bmatrix}2&1&-1\\4&3&1\\-2&2&3\end{bmatrix}.
$$

Without row exchanges, Gaussian elimination used multipliers $\ell_{21}=2$, $\ell_{31}=-1$, and $\ell_{32}=3$.

The resulting triangular matrix was

$$
U=\begin{bmatrix}2&1&-1\\0&1&3\\0&0&-7\end{bmatrix}.
$$

Store the multipliers in a unit lower triangular matrix:

$$
L=\begin{bmatrix}1&0&0\\2&1&0\\-1&3&1\end{bmatrix}.
$$

Then

$$
LU=\begin{bmatrix}2&1&-1\\4&3&1\\-2&2&3\end{bmatrix}=A.
$$

To understand why, the first elimination stage was left multiplication by

$$
E_1=\begin{bmatrix}1&0&0\\-2&1&0\\1&0&1\end{bmatrix}.
$$

The second used

$$
E_2=\begin{bmatrix}1&0&0\\0&1&0\\0&-3&1\end{bmatrix}.
$$

Consequently $U=E_2E_1A$. Rearranging gives $A=E_1^{-1}E_2^{-1}U$. Multiplying the two inverse elementary matrices in this order produces precisely the displayed $L$.

In the general no-pivot case, each inverse elementary factor contains the multipliers of one elimination column below its diagonal. Multiplying the factors in increasing pivot order yields the unit lower triangular matrix containing those multipliers. This represents the effect of reversing the elimination. Thus Gaussian elimination without swaps, when all required pivots exist, gives $A=LU$.

### 7.6.2 Solving with the factors

If $A=LU$, then $LUx=b$. Introduce $y=Ux$. Solve

$$
Ly=b,\qquad Ux=y.
$$

The first solve is forward substitution and the second is back substitution.

For $b=(1,11,8)^T$,

$$
\begin{aligned}
y_1&=1,\\
y_2&=11-2(1)=9,\\
y_3&=8-(-1)(1)-3(9)=-18.
\end{aligned}
$$

Thus $y=(1,9,-18)^T$, exactly the transformed right-hand side obtained during Gaussian elimination. Solving $Ux=y$ gives $x=(8/7,9/7,18/7)^T$ as before.

### 7.6.3 Reuse versus recomputation

For a fixed nonsingular $n\times n$ matrix and $q$ different right-hand sides, factoring $A$ costs approximately $\frac23n^3$ operations once. Each solve with its factors costs $O(n^2)$.

$$
\text{Total work with reuse}=O(n^3+qn^2).
$$

Repeating the complete elimination for every target typically costs $O(qn^3)$. This difference matters in simulations, repeated inference, circuit analysis and optimization algorithms whose right-hand sides change while their coefficient matrices stay fixed.

When processing several right-hand sides simultaneously, collect them as the columns of $B$ and solve $AX=B$. Matrix-oriented triangular solves can exploit parallelism and locality across those columns.

### 7.6.4 Computing the factors directly

Expanding $A=LU$ entry by entry gives the equations

$$
a_{ij}=\sum_{k=1}^{\min(i,j)}\ell_{ik}u_{kj}.
$$

Choose $\ell_{ii}=1$. For pivot index $k$,

$$
u_{kj}=a_{kj}-\sum_{s=1}^{k-1}\ell_{ks}u_{sj},
\quad j=k,\ldots,n,
$$

and

$$
\ell_{ik}=\frac{a_{ik}-\sum_{s=1}^{k-1}\ell_{is}u_{sk}}{u_{kk}},
\quad i=k+1,\ldots,n.
$$

This is one arrangement of the LU factorization recurrence. It makes the dependency structure explicit: the previously calculated columns of $L$ and rows of $U$ are used to obtain new entries.

The formulas require nonzero pivots. For a nonsingular matrix, an unpivoted unit-lower LU factorization exists when its leading principal minors are nonzero. This condition ensures that every successive leading pivot is nonzero, as can be seen by applying elimination to each leading principal block.

For a nonsingular matrix admitting such a factorization it is unique. If $LU=\widetilde L\widetilde U$, multiply by $\widetilde L^{-1}$ on the left and $U^{-1}$ on the right:

$$
\widetilde L^{-1}L=\widetilde U U^{-1}.
$$

The left side is unit lower triangular and the right is upper triangular. A matrix with both properties must equal the identity, so the factors agree.

### 7.6.5 Pivoted LU: $PA=LU$

Not every invertible matrix admits a factorization of this particular no-pivot form. For example,

$$
A=\begin{bmatrix}0&1\\1&0\end{bmatrix}
$$

is invertible but its leading pivot is zero. Swapping rows gives the identity.

More generally we use a permutation matrix $P$ to represent the cumulative row exchanges:

$$
\boxed{PA=LU.}
$$

The order matters. This convention implies $A=P^TLU$. To solve $Ax=b$,

$$
Ly=Pb,\qquad Ux=y.
$$

If the permutation is stored as an index array $p$, then $(Pb)_i=b_{p_i}$ under zero-based indexing.

**Worked example.** Let

$$
A=\begin{bmatrix}1&2\\4&3\end{bmatrix},\quad
P=\begin{bmatrix}0&1\\1&0\end{bmatrix}.
$$

Exchange the rows to bring the larger pivot into position. The result is

$$
PA=\begin{bmatrix}4&3\\1&2\end{bmatrix}
=\begin{bmatrix}1&0\\1/4&1\end{bmatrix}
\begin{bmatrix}4&3\\0&5/4\end{bmatrix}.
$$

For $b=(5,10)^T$, $Pb=(10,5)^T$. Forward substitution gives $y_1=10$, $y_2=5-(1/4)(10)=5/2$. Back substitution gives $x_2=2$, $x_1=1$. The original matrix sends $(1,2)^T$ to $(5,10)^T$.

When implementing LU with pivoting, if rows are exchanged after some elimination stages have already occurred, the previously stored multipliers for those rows must be exchanged too. Swapping only the active rows of $U$ and failing to exchange the corresponding earlier columns of $L$ is a common bug.

### 7.6.6 A useful block interpretation

Partition a square matrix into blocks,

$$
A=\begin{bmatrix}B&C\\D&E\end{bmatrix},
\qquad
x=\begin{bmatrix}u\\v\end{bmatrix},
\qquad
b=\begin{bmatrix}f\\g\end{bmatrix},
$$

where $B$ is square and invertible. The first block equation is $Bu+Cv=f$, so $u=B^{-1}(f-Cv)$. Substitute into the second:

$$
D B^{-1}(f-Cv)+Ev=g.
$$

Rearrange:

$$
\boxed{(E-DB^{-1}C)v=g-DB^{-1}f.}
$$

The matrix $S=E-DB^{-1}C$ is the **Schur complement** of $B$ in $A$. This is elimination at block scale: remove a block of variables, solve a reduced system, and recover the removed variables.

For example,

$$
B=\begin{bmatrix}2&0\\0&1\end{bmatrix},\quad
C=\begin{bmatrix}1\\1\end{bmatrix},\quad
D=\begin{bmatrix}2&1\end{bmatrix},\quad E=[5].
$$

Let $f=(4,3)^T$ and $g=12$. Solving $Bz=C$ gives $z=(1/2,1)^T$, so $S=5-Dz=3$. Solving $Bw=f$ gives $w=(2,3)^T$, hence the reduced target equals $12-Dw=5$. Thus $v=5/3$, and

$$
u=w-zv=\begin{bmatrix}7/6\\4/3\end{bmatrix}.
$$

In computation we usually obtain $B^{-1}C$ and $B^{-1}f$ by solving systems with $B$, not by building its inverse. This distinction turns an algebraic expression into a better numerical algorithm.

Schur complements recur in constrained optimization, sparse elimination and block numerical methods.

---

## 7.7 Determinants, pivots and singularity

Chapter 6 introduced the determinant for two-by-two matrices. We now give a general definition and explain its relationship to elimination.

### 7.7.1 The determinant of an $n\times n$ matrix

A permutation $\sigma$ of $\{1,\ldots,n\}$ rearranges those indices. Its sign $\operatorname{sgn}(\sigma)$ is $+1$ for even permutations and $-1$ for odd permutations, according to the parity of the number of pairwise swaps in a decomposition.

The determinant is

$$
\det A=\sum_{\sigma\in S_n}\operatorname{sgn}(\sigma)
\prod_{i=1}^n a_{i,\sigma(i)},
$$

where $S_n$ is the set of all $n!$ permutations.

For $n=2$, the two permutations give $a_{11}a_{22}-a_{12}a_{21}$. For $n=3$,

$$
\begin{aligned}
\det A={}&a_{11}a_{22}a_{33}+a_{12}a_{23}a_{31}+a_{13}a_{21}a_{32}\\
&-a_{13}a_{22}a_{31}-a_{12}a_{21}a_{33}-a_{11}a_{23}a_{32}.
\end{aligned}
$$

The expression is useful as a definition, not as an efficient general-purpose algorithm. Its number of terms grows factorially.

### 7.7.2 Row operations and determinants

The determinant is linear in each row individually, and changes sign when two rows are swapped. These facts follow from the permutation formula: each term uses precisely one entry from each row, and exchanging two rows pairs each permutation with another of opposite sign.

If two rows coincide, swapping them changes nothing in the matrix but negates its determinant. Thus its determinant must be zero. Consequently:

- Swapping rows negates the determinant.
- Scaling one row by $c$ scales the determinant by $c$.
- Adding a multiple of a different row leaves the determinant unchanged, by multilinearity and the zero determinant of a matrix with repeated rows.

For an upper triangular matrix $U$, only the identity permutation can contribute a nonzero product. Any nonidentity permutation has at least one $\sigma(i)<i$, selecting a zero below the diagonal. Thus

$$
\det U=\prod_{i=1}^n u_{ii}.
$$

### 7.7.3 Computing determinants using elimination

If row elimination with no pivot normalization produces an upper triangular $U$ after $s$ row exchanges,

$$
\boxed{\det A=(-1)^s\prod_{i=1}^n u_{ii}.}
$$

For the worked $3\times3$ system in Section 7.4, there were no swaps and the pivots were $2,1,-7$. Therefore $\det A=-14$.

For the pivoted $2\times2$ system in Section 7.6, there was one swap and the diagonal of $U$ was $4,5/4$. Thus $\det A=-5$.

A square matrix is singular precisely when its exact determinant is zero. Gaussian elimination with row swaps gives $n$ nonzero pivots for a nonsingular matrix, in which case the product is nonzero. If it is singular, its echelon form has a zero row, and elementary operations preserve whether the determinant vanishes.

Hence, for square $A$,

$$
\det A\ne0
\iff\operatorname{rank}A=n
\iff A^{-1}\text{ exists}
\iff Ax=b\text{ has a unique solution for every }b.
$$

The determinant also obeys $\det(AB)=\det(A)\det(B)$, which follows from the alternating multilinearity of the determinant: expanding each column of $AB$ as a combination of columns of $A$, the terms with repeated columns vanish, leaving precisely the permutation expansion of $\det(B)$ multiplied by $\det(A)$.

### 7.7.4 Cramer's rule

If $A$ is invertible, the $j$th solution coordinate can be expressed as

$$
x_j=\frac{\det(A_j)}{\det A},
$$

where $A_j$ is obtained by replacing column $j$ of $A$ with $b$.

**Derivation.** Since $b=\sum_k x_ka_k$, expand $\det(A_j)$ linearly in column $j$. Every term with $k\ne j$ has two identical columns and vanishes. The remaining term is $x_j\det A$.

For the first example

$$
A=\begin{bmatrix}2&1\\1&3\end{bmatrix},\quad b=\begin{bmatrix}11\\13\end{bmatrix},
$$

$\det A=5$, $\det A_1=33-13=20$, and $\det A_2=26-11=15$. Hence $(x_1,x_2)=(4,3)$.

Cramer's rule is mathematically elegant and convenient for some small symbolic problems, but directly computing a separate determinant by elimination for each variable would cost $O(n^4)$ work. A single factorization is generally the better way to solve a numerical system.

### 7.7.5 Determinants are not condition numbers

Consider $A=10^{-6}I_4$. Its determinant is $10^{-24}$, while its induced condition number is 1. It is perfectly conditioned with respect to relative errors in any induced norm.

Conversely,

$$
B=\operatorname{diag}(10^6,10^{-6})
$$

has determinant 1 but $\kappa_\infty(B)=10^{12}$. It squeezes one direction and stretches another drastically.

Do not decide numerical singularity by applying a universal threshold to the magnitude of a determinant. Scale, relative singular values, the chosen norm and the accuracy of the data all matter.

---

## 7.8 Floating-point arithmetic and pivoting

On paper, rational arithmetic is exact. A computer typically stores finite-precision approximations. The same mathematically correct elimination formula can result in very different computed accuracy depending on how it is executed.

### 7.8.1 Floating-point arithmetic

In an idealized base-2 system with rounding to nearest and sufficiently normal nonzero results, a basic arithmetic operation satisfies

$$
\operatorname{fl}(a\circ b)=(a\circ b)(1+\delta),
\qquad |\delta|\le u,
$$

where $\circ$ is an arithmetic operation and $u$ is the unit roundoff. This model assumes no overflow or harmful underflow. For IEEE binary64 arithmetic with round-to-nearest, $u=2^{-53}\approx1.11\times10^{-16}$.

A small error at each step need not produce a small error in the final answer. Subtraction of nearly equal approximate quantities can reveal previous rounding errors, and division by a small pivot can amplify them.

### 7.8.2 A near-zero pivot example

Consider

$$
\begin{bmatrix}\varepsilon&1\\1&1\end{bmatrix}
\begin{bmatrix}x_1\\x_2\end{bmatrix}
=\begin{bmatrix}1\\2\end{bmatrix},
\quad\varepsilon=10^{-20}.
$$

Under exact real arithmetic, subtracting the first equation from the second gives

$$
(1-\varepsilon)x_1=1,\quad x_1=\frac1{1-\varepsilon},\quad x_2=2-x_1.
$$

The exact solution is extremely close to $(1,1)^T$.

Unpivoted elimination divides by $\varepsilon$ to obtain the multiplier $10^{20}$. The updated second equation in real arithmetic is

$$
(1-10^{20})x_2=2-10^{20}.
$$

In binary64 arithmetic, both large negative expressions round to the same value, $-10^{20}$. The computed $x_2$ is 1. The first row now gives

$$
\widehat x_1=(1-\widehat x_2)/\varepsilon=0.
$$

The computed answer $(0,1)^T$ is badly wrong despite an approximately well-conditioned coefficient matrix. The algorithm has introduced avoidable numerical error.

Exchange the rows first:

$$
\begin{bmatrix}1&1\\\varepsilon&1\end{bmatrix}
\begin{bmatrix}x_1\\x_2\end{bmatrix}
=\begin{bmatrix}2\\1\end{bmatrix}.
$$

The multiplier is now $\varepsilon$. Eliminating below the first pivot gives $(1-\varepsilon)x_2=1-2\varepsilon$. Both values round to 1, so the computed solution is $(1,1)^T$. It is accurate to the available precision.

### 7.8.3 Partial pivoting

At step $k$ of square Gaussian elimination, choose

$$
p=\arg\max_{i=k,\ldots,n}|a^{(k)}_{ik}|,
$$

where $a^{(k)}$ denotes the current working matrix. Exchange rows $k$ and $p$, then proceed.

The magnitude of each multiplier after that exchange is at most 1, because the pivot is at least as large in magnitude as every entry below it in that column.

Partial pivoting avoids zero pivots where a suitable alternative exists and usually controls numerical growth very effectively. It is not a universal guarantee of tiny forward error. There exist matrices for which intermediate growth under partial pivoting is large, and ill-conditioned systems remain inherently sensitive even with good pivot choices.

Complete pivoting searches the entire remaining submatrix and may exchange both rows and columns. This can give better growth control in some cases, but needs more search and bookkeeping, including undoing column permutations when recovering unknowns.

Scaled partial pivoting can consider the relative size of candidate entries compared with the scale of their rows. Equilibration can also rescale the system before factorization. Such techniques must be used carefully: floating-point tolerances should be related to the scale of the problem, not chosen blindly.

### 7.8.4 Pivoting in hardware

Each pivot requires a search, row exchange or permutation update, reciprocal or division, and an update of the remaining matrix. The trailing updates have considerable parallelism, but pivot discovery and the sequence of elimination stages create dependencies.

A hardware design might use a comparator reduction to choose a pivot, broadcasting its row to multiple multiply-accumulate units. In a blocked solver, a panel is factored and then the remaining block is updated with a matrix multiplication.

A matrix multiplier alone does not implement the full solver. The solver also needs control over data movement, pivot permutations, triangular solves, divisions, precision and singularity reporting.

---

## 7.9 Residuals, conditioning and numerical correctness

A solver must return more than a plausible-looking vector. We must understand what a returned answer actually certifies.

### 7.9.1 Forward error and residual

Suppose $A$ is nonsingular and $x$ is the exact solution. A computed vector $\widehat x$ has forward error

$$
e=x-\widehat x.
$$

The residual is

$$
r=b-A\widehat x.
$$

Because $Ax=b$,

$$
r=A(x-\widehat x)=Ae,\qquad e=A^{-1}r.
$$

The residual is directly computable from the problem and approximate answer. The forward error is usually unknown, because we do not know the exact answer.

Taking compatible norms gives

$$
\|e\|\le\|A^{-1}\|\|r\|.
$$

If $b\ne0$, then

$$
\frac{\|x-\widehat x\|}{\|x\|}
\le \kappa(A)\frac{\|r\|}{\|b\|},
\qquad \kappa(A)=\|A\|\|A^{-1}\|.
$$

The derivation uses $\|b\|\le\|A\|\|x\|$. This is a concrete reason why a small residual is not necessarily a small forward error.

### 7.9.2 Worked example: small residual, large error

Let

$$
A=\begin{bmatrix}1&0\\0&10^{-8}\end{bmatrix},\quad
b=\begin{bmatrix}1\\10^{-8}\end{bmatrix}.
$$

The exact solution is $(1,1)^T$. Suppose a computed answer is $\widehat x=(1,0)^T$.

Then $r=(0,10^{-8})^T$. Its infinity norm is $10^{-8}$, a seemingly small residual. Yet $\|x-\widehat x\|_\infty=1$. Here $\kappa_\infty(A)=10^8$, and the condition-number bound allows a relative forward error of 1.

The smaller second coefficient makes changes in the second unknown hard to detect in output measurements. An algorithm cannot manufacture information missing from the data.

### 7.9.3 Backward error

A backward error measures how much the problem must be perturbed so that the computed answer becomes an exact solution of the perturbed problem.

For example, keeping $A$ fixed, set

$$
\Delta b=A\widehat x-b=-r.
$$

Then $A\widehat x=b+\Delta b$. The relative perturbation to the right-hand side is $\|r\|/\|b\|$ for nonzero $b$.

Allowing perturbations to both $A$ and $b$, a widely used normwise scaled residual is

$$
\eta=\frac{\|b-A\widehat x\|}
{\|A\|\|\widehat x\|+\|b\|},
$$

when the denominator is nonzero. With the infinity norm on vectors and compatible induced matrix norm, this is the minimal common relative bound on $\|\Delta A\|/\|A\|$ and $\|\Delta b\|/\|b\|$ needed to make $(A+\Delta A)\widehat x=b+\Delta b$ (with zero terms interpreted as zero allowed perturbation).

To see the lower bound, $r=\Delta A\widehat x-\Delta b$ implies $\|r\|\le\|\Delta A\|\|\widehat x\|+\|\Delta b\|$. For attainability under the infinity norm when $\widehat x\ne0$, choose an index $j$ where $|\widehat x_j|=\|\widehat x\|_\infty$ and set $w=e_j/\widehat x_j$. Then $w^T\widehat x=1$, and $\|w\|_1=1/\|\widehat x\|_\infty$. Let $\alpha=\|A\|_\infty\|\widehat x\|_\infty/D$, $\beta=\|b\|_\infty/D$, where $D$ is the denominator. Taking $\Delta A=\alpha rw^T$ and $\Delta b=-\beta r$ gives the required equality and norm bounds. If $\widehat x=0$ and $b\ne0$, simply setting $\Delta b=-b$ attains $\eta=1$.

A backward-stable algorithm yields a computed solution to a nearby problem, relative to the rounding errors expected from its arithmetic. This is a property of the algorithm and execution. Conditioning describes the sensitivity of the mathematical problem itself.

~~~text
Original data (A, b) ── exact mathematical solve ──► x
          │                                          ▲
          │ small perturbation                       │ forward error
          ▼                                          │
Nearby data (A+ΔA, b+Δb) ── exact solve ───────────► x̂
~~~

A small backward error and small condition number generally support a small forward error. A small backward error with a large condition number may not.

### 7.9.4 Iterative refinement

Assume we have computed an approximate solution $\widehat x_0$ and stored an LU factorization. Form its residual $r_0=b-A\widehat x_0$. Solve

$$
Ad_0=r_0.
$$

Update $\widehat x_1=\widehat x_0+d_0$. In exact arithmetic the correction is precisely the forward error, and one step suffices.

In actual floating point, the factorization, residual, correction solve and addition are all approximate. When the factorization is sufficiently accurate and the residual is computed reliably (often at higher precision), repeating this process can improve the solution.

This is iterative refinement, not the same as an iterative method that constructs a solution from scratch without an existing direct factorization. Its efficiency comes from reusing already computed factors. A practical implementation should stop when error indicators cease to improve or a maximum iteration count is reached.

### 7.9.5 Scaling and verification checklist

Before accepting a numerical result:

1. Confirm matrix dimensions and units.
2. Check the input values for missing, nonfinite or unreasonable entries.
3. Use a solver appropriate to the structure and rank of $A$.
4. Compute the original-system residual, preferably in adequate precision.
5. Scale it to the problem and examine the condition number or a condition estimate.
6. Compare against additional known information or physical constraints.
7. Distinguish a numerical failure from an inconsistent or misspecified model.

Do not test floating-point equality by demanding bit-for-bit agreement with a mathematically exact answer. Use tolerances appropriate to the magnitude and error budget, recognizing that residual tolerances alone cannot guarantee forward accuracy for ill-conditioned problems.

---

## 7.10 An introduction to iterative linear solvers

Direct elimination is a systematic way to solve finite-dimensional linear systems. But large sparse systems may be impractical to factor explicitly because of storage, fill-in (new nonzero entries appearing during elimination), or expense. Iterative methods improve a candidate solution step by step. This section establishes their foundations; later chapters and Volume VI develop convergence theory and more advanced solvers.

### 7.10.1 Splitting the matrix

Write

$$
A=D+L+U,
$$

where $D$ is the diagonal, $L$ the strictly lower triangular part, and $U$ the strictly upper triangular part. In this section only, these letters refer to a splitting of $A$, not LU factors.

Assume every diagonal entry is nonzero. Rearrange $Ax=b$ as

$$
Dx=b-(L+U)x.
$$

This suggests the Jacobi iteration

$$
\boxed{x^{(k+1)}=D^{-1}[b-(L+U)x^{(k)}].}
$$

In coordinates,

$$
x_i^{(k+1)}
=\frac{b_i-\sum_{j\ne i}a_{ij}x_j^{(k)}}{a_{ii}}.
$$

Every component of the next vector uses only the previous vector. Consequently the component updates may be computed in parallel.

### 7.10.2 A worked Jacobi trace

Consider

$$
A=\begin{bmatrix}4&1\\2&3\end{bmatrix},\quad b=\begin{bmatrix}9\\8\end{bmatrix}.
$$

The solution is $(19/10,7/5)^T=(1.9,1.4)^T$. Starting with $(0,0)^T$, iterate

$$
x_1^{(k+1)}=\frac{9-x_2^{(k)}}4,
\qquad x_2^{(k+1)}=\frac{8-2x_1^{(k)}}3.
$$

| Iteration | $x_1$ | $x_2$ |
|---:|---:|---:|
| 0 | 0.000000 | 0.000000 |
| 1 | 2.250000 | 2.666667 |
| 2 | 1.583333 | 1.166667 |
| 3 | 1.958333 | 1.611111 |
| 4 | 1.847222 | 1.361111 |
| 5 | 1.909722 | 1.435185 |

The iterates fluctuate but approach the solution. The values in the table are rounded for display.

### 7.10.3 Gauss–Seidel iteration

Instead of calculating every new coordinate from the old vector, immediately use newly computed components:

$$
x_i^{(k+1)}
=\frac{b_i-\sum_{j<i}a_{ij}x_j^{(k+1)}
-\sum_{j>i}a_{ij}x_j^{(k)}}{a_{ii}}.
$$

In matrix form,

$$
(D+L)x^{(k+1)}=b-Ux^{(k)}.
$$

This requires a forward triangular solve in each iteration. Gauss–Seidel often converges faster in terms of iteration count on suitable problems, but exposes less straightforward component-level parallelism.

For the same example, starting at zero, the first update gives $x_1^{(1)}=2.25$, then $x_2^{(1)}=(8-4.5)/3=7/6$. The second update gives $x_1^{(2)}=(9-7/6)/4=47/24$, followed by $x_2^{(2)}=(8-47/12)/3=49/36$.

### 7.10.4 Convergence: a first sufficient condition

Jacobi is a fixed-point iteration

$$
x^{(k+1)}=Gx^{(k)}+c,\qquad
G=-D^{-1}(L+U),\quad c=D^{-1}b.
$$

For an exact solution $x^*$, define $e^{(k)}=x^{(k)}-x^*$. Subtract the fixed-point equation:

$$
e^{(k+1)}=Ge^{(k)}=G^{k+1}e^{(0)}.
$$

By submultiplicativity,

$$
\|e^{(k)}\|\le\|G\|^k\|e^{(0)}\|.
$$

If $\|G\|<1$ for a compatible induced norm, this bound tends to zero. Thus the iteration converges for every initial vector.

For the infinity norm,

$$
\|G\|_\infty=\max_i\frac{\sum_{j\ne i}|a_{ij}|}{|a_{ii}|}.
$$

If every diagonal entry exceeds the sum of the magnitudes of the other entries of its row, $A$ is strictly diagonally dominant by rows. This implies $\|G\|_\infty<1$ and guarantees Jacobi convergence.

In the example, $\|G\|_\infty=\max(1/4,2/3)=2/3$. The bound establishes convergence, although it need not give the exact rate.

The norm condition is sufficient, not necessary. In Chapter 8 we will relate asymptotic convergence of $G^k$ to eigenvalues and the spectral radius.

### 7.10.5 Direct versus iterative methods

| Property | Dense pivoted LU | Jacobi iteration |
|---|---|---|
| Main computation | Factorization and triangular solves | Repeated matrix-vector-style updates |
| Work | $O(n^3)$ setup | Dense $O(n^2)$ or sparse $O(\operatorname{nnz}(A)+n)$ per step |
| Output precision | Subject to rounding and conditioning | Depends on iteration count, convergence and rounding |
| Reuse | Factors reused for multiple targets | Previous iterate can be useful as an initial guess |
| Main challenge | Factorization cost, fill-in and stability | Convergence and stopping criteria |

An iterative method should not be chosen solely because its per-iteration work is smaller. If convergence is too slow or absent, the total cost can exceed a direct solver. More advanced approaches such as conjugate gradients for symmetric positive definite systems and Krylov subspace methods will become important once we understand eigenvalues and structured factorization.

---

## 7.11 Least squares: when exact equations disagree

Real measurements are often noisy. An observation model $Ax=b$ may be inconsistent not because the model is useless, but because the target contains measurement errors, unmodeled effects or fluctuations.

Suppose $A$ relates a parameter vector $x$ to predicted measurements $Ax$. When $b$ does not lie in the column space of $A$, there is no exact solution. Instead ask:

$$
\boxed{\min_{x\in\mathbb R^n}\|Ax-b\|_2^2.}
$$

This is ordinary linear least squares (OLS). Squaring the Euclidean norm preserves the minimizers of the norm and produces a convenient quadratic expression.

The quantity being minimized is

$$
\sum_{i=1}^m ((Ax)_i-b_i)^2.
$$

Every measurement contributes a squared error. Large residuals therefore receive disproportionately large weight.

### 7.11.1 Derive the normal equations geometrically

Let $\mathcal C=\operatorname{im}A$, a subspace of $\mathbb R^m$. We need to find the closest vector in $\mathcal C$ to $b$.

By orthogonal decomposition, there is a unique $p\in\mathcal C$ and $r\in\mathcal C^\perp$ with $b=p+r$. Since $p$ is in the image, there is at least one $x_*$ with $Ax_*=p$.

For any $x$,

$$
b-Ax=r+(Ax_*-Ax).
$$

The two terms are perpendicular, so

$$
\|b-Ax\|_2^2=\|r\|_2^2+\|A(x_*-x)\|_2^2.
$$

The first term is fixed; the second is nonnegative. Its minimum is attained when $Ax=Ax_*$. Thus the best achievable prediction is the orthogonal projection $p$, and the residual of any minimizing $x_*$ satisfies $A^T(b-Ax_*)=0$ because it is orthogonal to every column of $A$.

Rearrange to obtain the normal equations:

$$
\boxed{A^TAx_*=A^Tb.}
$$

No calculus was required. This derivation illustrates why linear algebra comes before optimization.

### 7.11.2 A complementary algebraic derivation

Let $x_*$ be an arbitrary candidate and change it by $h$. Then

$$
\begin{aligned}
\|A(x_*+h)-b\|_2^2
&=\|Ax_*-b\|_2^2+2h^TA^T(Ax_*-b)+h^TA^TAh.
\end{aligned}
$$

If $x_*$ satisfies the normal equations, the middle term is zero, and the final term is $\|Ah\|^2\ge0$. Hence no perturbation can decrease the objective.

Conversely, if $g=A^T(Ax_*-b)\ne0$, choose $h=-t g$ for positive sufficiently small $t$. The linear term is $-2t\|g\|^2$, while the quadratic term is $t^2\|Ag\|^2$. For small enough $t$, the objective decreases. Therefore any minimizer must satisfy the normal equations.

### 7.11.3 Fitting a straight line

Suppose we observe three pairs of values:

| Input $s$ | Measured $z$ |
|---:|---:|
| 0 | 1 |
| 1 | 2 |
| 2 | 4 |

Fit a model $z\approx\beta_0+\beta_1s$. The unknown parameters are the intercept and slope.

$$
A=\begin{bmatrix}1&0\\1&1\\1&2\end{bmatrix},
\quad x=\begin{bmatrix}\beta_0\\\beta_1\end{bmatrix},
\quad b=\begin{bmatrix}1\\2\\4\end{bmatrix}.
$$

No straight line passes through all three points. Calculate

$$
A^TA=\begin{bmatrix}3&3\\3&5\end{bmatrix},\qquad
A^Tb=\begin{bmatrix}7\\10\end{bmatrix}.
$$

The normal equations are

$$
3\beta_0+3\beta_1=7,\qquad3\beta_0+5\beta_1=10.
$$

Subtract the first from the second to obtain $2\beta_1=3$, so $\beta_1=3/2$, and $\beta_0=5/6$.

The fitted vector is

$$
Ax_*=\begin{bmatrix}5/6\\7/3\\23/6\end{bmatrix},
$$

giving the residual

$$
r=b-Ax_*=\begin{bmatrix}1/6\\-1/3\\1/6\end{bmatrix}.
$$

Check the defining property:

$$
A^Tr=\begin{bmatrix}1/6-1/3+1/6\\-1/3+2(1/6)\end{bmatrix}
=\begin{bmatrix}0\\0\end{bmatrix}.
$$

The sum of squared residuals is $1/36+1/9+1/36=1/6$. There is no residual-free answer, but this answer is provably optimal for the stated objective.

### 7.11.4 Existence and uniqueness

A least-squares minimizer always exists in finite dimensions because projection onto the column space exists. It is unique if and only if the columns of $A$ are linearly independent.

From Chapter 6,

$$
x^TA^TAx=\|Ax\|_2^2.
$$

If $\ker A=\{0\}$, then $A^TA$ is positive definite, hence invertible and the normal equations have a unique solution.

If the kernel is nontrivial, adding any kernel vector to one minimizer leaves the prediction and objective unchanged. All minimizers form an affine family. One can choose among them by minimizing the Euclidean norm of $x$, leading to the minimum-norm least-squares problem and the pseudoinverse, which Chapter 8 will develop using the singular value decomposition.

### 7.11.5 Why normal equations can be numerically problematic

Although the normal equations are mathematically valid, forming $A^TA$ may make the system harder to solve accurately. For a full-column-rank matrix, in the Euclidean induced norm,

$$
\kappa_2(A^TA)=\kappa_2(A)^2.
$$

For a rectangular full-column-rank $A$, the quantity $\kappa_2(A)$ here means the ratio of largest to smallest singular value (equivalently $\|A\|_2\|A^\dagger\|_2$). The singular value interpretation and proof are deferred to Chapter 8.

Even without that theory, consider a square example:

$$
A=\operatorname{diag}(1,10^{-4}).
$$

Then $A^TA=\operatorname{diag}(1,10^{-8})$. The Euclidean condition numbers are $10^4$ and $10^8$, respectively. The transformed problem's conditioning has squared.

Forming the Gram matrix can also cause cancellation and loss of information when columns are almost dependent. Stable practical least-squares solvers commonly use QR factorization or SVD rather than explicitly computing and solving the normal equations. Normal equations remain valuable as theory and as an exact-arithmetic teaching method.

### 7.11.6 Weighted least squares

Different measurements may have different trustworthiness or physical units. A weighted objective is

$$
\min_x (Ax-b)^TW(Ax-b),
$$

where $W$ is a symmetric positive definite matrix of weights.

The same perturbation argument yields

$$
A^TWAx=A^TWb.
$$

With a diagonal $W=\operatorname{diag}(w_1,\ldots,w_m)$, this means minimizing $\sum_i w_i((Ax)_i-b_i)^2$. A high weight penalizes discrepancies in that measurement more strongly.

Weights must be chosen for a reason. If the measurement errors are independent with known nonzero variances, inverse variance weights have a useful statistical interpretation, developed in the stochastic-systems volume. Arbitrarily combining residuals measured in different units without scaling them can give meaningless fits.

### 7.11.7 Regularization

If data poorly determine $x$, one may add a penalty for excessively large parameter values:

$$
\min_x \|Ax-b\|_2^2+\lambda\|x\|_2^2,\qquad \lambda>0.
$$

This is a form of quadratic (ridge or Tikhonov) regularization. Repeating the algebraic expansion yields

$$
(A^TA+\lambda I)x=A^Tb.
$$

The matrix is positive definite:

$$
z^T(A^TA+\lambda I)z=\|Az\|_2^2+\lambda\|z\|_2^2>0
$$

for every nonzero $z$. Thus the minimizer is unique even when $A$ is rank deficient.

Example: one measurement says $x_1+x_2\approx2$. Let $A=[1\ 1]$, $b=2$, $\lambda=1$. The equations become

$$
\begin{bmatrix}2&1\\1&2\end{bmatrix}x
=\begin{bmatrix}2\\2\end{bmatrix},
$$

so $x=(2/3,2/3)^T$. The unregularized system admits every pair whose sum is 2. The regularized answer has sum $4/3$, intentionally accepting a residual in exchange for a smaller parameter norm.

Regularization changes the problem. It does not create new measurement information or guarantee a more accurate physical estimate. It expresses an additional preference or assumption about the unknowns. The regularization strength must be selected with regard to the modeling goal, scale and data.

---

## 7.12 Case study: estimate workload from runtime telemetry

We now connect the mathematical ideas to a small inverse problem that resembles one encountered in adaptive inference systems. All observations and coefficients here are invented for teaching purposes, not measured results from Ola-RT or any production system.

### 7.12.1 Set up the model

Let the unknown workload intensity vector be

$$
x=\begin{bmatrix}x_p\\x_d\end{bmatrix},
$$

representing continuous normalized quantities of prefill and decode work during an observation window. We use continuous intensities rather than discrete job counts, so fractional values are meaningful.

Assume two resource measurements have models

$$
\begin{aligned}
2x_p+x_d&=b_1,\\
x_p+3x_d&=b_2.
\end{aligned}
$$

A third independent telemetry channel reports a combined score $3x_p+4x_d$, which is exactly the sum of the first two coefficient rows. Thus it is a separate measurement channel but not a new independent linear direction.

Under an exact noiseless model, $(x_p,x_d)=(4,3)$ yields the target $(11,13,24)^T$. In practice a given observation might be $(11,13,25)^T$.

$$
A=\begin{bmatrix}2&1\\1&3\\3&4\end{bmatrix},\quad
b=\begin{bmatrix}11\\13\\25\end{bmatrix}.
$$

The third equation is inconsistent with the first two, since $11+13\ne25$. A solver for exact equations must report inconsistency rather than arbitrarily discarding a row.

### 7.12.2 Least-squares reconstruction

Assume the measurement channels are normalized to comparable units and their squared residuals receive equal weight. Compute

$$
A^TA=\begin{bmatrix}14&17\\17&26\end{bmatrix},\qquad
A^Tb=\begin{bmatrix}110\\150\end{bmatrix}.
$$

The determinant is $14(26)-17^2=75$. The normal equations give

$$
x_*=\frac1{75}\begin{bmatrix}26&-17\\-17&14\end{bmatrix}
\begin{bmatrix}110\\150\end{bmatrix}
=\begin{bmatrix}62/15\\46/15\end{bmatrix}.
$$

This is approximately $(4.1333,3.0667)^T$. The predicted measurements are

$$
Ax_*=\begin{bmatrix}34/3\\40/3\\74/3\end{bmatrix}.
$$

Their residual against $b$ is

$$
r=\begin{bmatrix}-1/3\\-1/3\\1/3\end{bmatrix},
\quad A^Tr=0.
$$

The squared residual norm is $1/3$. Rather than perfectly matching two channels and assigning the entire discrepancy to the third, least squares distributes the discrepancy across the observations under the chosen objective.

### 7.12.3 Identifiability and the meaning of another measurement

Suppose the only two available measurements had coefficient rows $(2,1)$ and $(4,2)$. Then the matrix has rank 1 and kernel spanned by $(1,-2)^T$. No exact method can uniquely identify both workload quantities from these measurements alone.

Repeated measurements can reduce statistical noise, but repeating a linear direction cannot eliminate the exact null space. To identify two unknown directions, the measurement rows must collectively span $\mathbb R^2$.

Even when the rows are independent, if they nearly point in the same direction, the inverse problem may be sensitive to noise. Before adding an elaborate learning algorithm, examine whether the observables can identify the quantities that algorithm is expected to infer.

### 7.12.4 From estimation to a decision

Suppose a scheduling policy observes an estimated workload vector and predicts some linear resource accounting vector $Cx$. A scheduler might use the estimate to select a feasible action. The pipeline is

~~~text
Telemetry b
   │
   ▼
Estimate workload x̂ using an inverse problem
   │
   ▼
Predict action-dependent resource requirements
   │
   ▼
Evaluate feasibility and objective
   │
   ▼
Select action, observe new telemetry, repeat
~~~

The linear solve estimates an unknown state; it does not itself choose the best action. The estimation stage, model of resources, constraints and decision objective must be kept separate. Incorrect identification, poor conditioning, unmodeled interference and nonlinear behavior can propagate through subsequent decisions.

This is a motivating connection to later volumes on optimization, uncertainty and sequential decision-making.

---

## 7.13 Computational laboratory — build and verify linear-system solvers

**Goal:** implement an exact RREF solver for arbitrary rectangular systems, a pivoted LU solver for nonsingular square systems, and elementary least squares and Jacobi methods. Then reproduce the failure of unpivoted floating-point elimination.

The code below is intentionally educational. It is not a production numerical library. In particular, the exact solver uses Python's standard-library fractions; the floating-point LU routine checks for exact zero pivots but does not implement a robust numerical-rank estimator, equilibration, overflow handling or optimized blocking. Fractions can grow very large in realistic systems.

### 7.13.1 Exact elimination and solution families

The following complete script also contains the later laboratory functions and tests. Mathematical indices start at 1; Python indices start at 0.

~~~python
from fractions import Fraction as F
from math import isclose


def shape(A):
    if not A or not A[0]:
        raise ValueError("positive dimensions required")
    n = len(A[0])
    if any(len(row) != n for row in A):
        raise ValueError("ragged matrix")
    return len(A), n


def matvec(A, x):
    m, n = shape(A)
    if len(x) != n:
        raise ValueError("incompatible shapes")
    return [sum(A[i][j] * x[j] for j in range(n))
            for i in range(m)]


def transpose(A):
    m, n = shape(A)
    return [[A[i][j] for i in range(m)] for j in range(n)]


def matmul(A, B):
    m, n = shape(A)
    n2, p = shape(B)
    if n != n2:
        raise ValueError("incompatible shapes")
    return [[sum(A[i][k] * B[k][j] for k in range(n))
             for j in range(p)] for i in range(m)]


def rref(A):
    """Exact RREF and list of zero-based pivot-column indices."""
    m, n = shape(A)
    M = [[F(v) for v in row] for row in A]
    pivots = []
    r = 0
    for c in range(n):
        if r == m:
            break
        p = next((i for i in range(r, m) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pivot = M[r][c]
        M[r] = [v / pivot for v in M[r]]
        for i in range(m):
            if i == r:
                continue
            t = M[i][c]
            if t:
                M[i] = [a - t*b for a, b in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
    return M, pivots


def solve_family(A, b):
    """Return (particular, nullspace_basis), or None if inconsistent."""
    m, n = shape(A)
    if len(b) != m:
        raise ValueError("incompatible right-hand side")
    M, pivots = rref([list(row) + [bi] for row, bi in zip(A, b)])
    if n in pivots:
        return None

    free = [j for j in range(n) if j not in pivots]
    particular = [F(0) for _ in range(n)]
    for i, j in enumerate(pivots):
        particular[j] = M[i][-1]

    basis = []
    for k in free:
        v = [F(0) for _ in range(n)]
        v[k] = F(1)
        for i, j in enumerate(pivots):
            v[j] = -M[i][k]
        basis.append(v)
    return particular, basis


def lu(A, cast=F, pivoting=True):
    """PA=LU; p[i] is the original index of current row i."""
    m, n = shape(A)
    if m != n:
        raise ValueError("square matrix required")
    U = [[cast(v) for v in row] for row in A]
    L = [[cast(int(i == j)) for j in range(n)] for i in range(n)]
    p = list(range(n))
    swaps = 0
    for k in range(n):
        r = (max(range(k, n), key=lambda i: abs(U[i][k]))
             if pivoting else k)
        if U[r][k] == 0:
            raise ValueError("zero pivot; singular or pivoting required")
        if r != k:
            U[k], U[r] = U[r], U[k]
            p[k], p[r] = p[r], p[k]
            for j in range(k):
                L[k][j], L[r][j] = L[r][j], L[k][j]
            swaps += 1
        for i in range(k + 1, n):
            t = U[i][k] / U[k][k]
            L[i][k] = t
            U[i][k] = cast(0)
            for j in range(k + 1, n):
                U[i][j] -= t * U[k][j]
    return p, L, U, swaps


def forward(L, b):
    m, n = shape(L)
    if m != n or len(b) != n:
        raise ValueError("invalid triangular system")
    y = [0] * n
    for i in range(n):
        if L[i][i] == 0:
            raise ValueError("zero diagonal")
        y[i] = (b[i] - sum(L[i][j]*y[j]
                           for j in range(i))) / L[i][i]
    return y


def backward(U, y):
    m, n = shape(U)
    if m != n or len(y) != n:
        raise ValueError("invalid triangular system")
    x = [0] * n
    for i in range(n - 1, -1, -1):
        if U[i][i] == 0:
            raise ValueError("zero diagonal")
        x[i] = (y[i] - sum(U[i][j]*x[j]
                           for j in range(i + 1, n))) / U[i][i]
    return x


def lu_solve(factors, b):
    p, L, U, _ = factors
    if len(b) != len(p):
        raise ValueError("incompatible right-hand side")
    return backward(U, forward(L, [b[i] for i in p]))


def determinant_from_lu(factors):
    _, _, U, swaps = factors
    det = (-1) ** swaps
    for i in range(len(U)):
        det *= U[i][i]
    return det


def residual(A, x, b):
    ax = matvec(A, x)
    if len(b) != len(ax):
        raise ValueError("incompatible shapes")
    return [bi - ai for bi, ai in zip(b, ax)]


def norm_inf(x):
    return max(abs(v) for v in x)


def matrix_norm_inf(A):
    shape(A)
    return max(sum(abs(v) for v in row) for row in A)


def scaled_residual(A, x, b):
    numerator = norm_inf(residual(A, x, b))
    denominator = matrix_norm_inf(A)*norm_inf(x) + norm_inf(b)
    return numerator / denominator if denominator else 0


def jacobi(A, b, max_iterations=1000, tol=1e-12):
    m, n = shape(A)
    if m != n or len(b) != n or any(A[i][i] == 0 for i in range(n)):
        raise ValueError("requires square A and nonzero diagonal")
    x = [0.0] * n
    for k in range(max_iterations + 1):
        if scaled_residual(A, x, b) <= tol:
            return x, k, True
        if k == max_iterations:
            break
        x = [(b[i] - sum(A[i][j]*x[j] for j in range(n) if j != i))
             / A[i][i] for i in range(n)]
    return x, max_iterations, False


def least_squares_exact(A, b):
    """Normal equations in exact arithmetic, full column rank only."""
    m, _ = shape(A)
    if len(b) != m:
        raise ValueError("incompatible right-hand side")
    At = transpose(A)
    return lu_solve(lu(matmul(At, A)), matvec(At, b))


def tests():
    # Unique, infinite and absent solutions.
    A = [[2, 1, -1], [4, 3, 1], [-2, 2, 3]]
    b = [1, 11, 8]
    expected = [F(8, 7), F(9, 7), F(18, 7)]
    assert solve_family(A, b) == (expected, [])
    assert lu_solve(lu(A), b) == expected
    assert determinant_from_lu(lu(A, pivoting=False)) == -14

    M = [[1, 2, 0, -1], [2, 4, 1, 1], [3, 6, 1, 0]]
    target = [3, 8, 11]
    p, basis = solve_family(M, target)
    assert p == [3, 0, 2, 0]
    assert basis == [[-2, 1, 0, 0], [1, 0, -3, 1]]
    assert matvec(M, p) == target
    assert all(matvec(M, v) == [0, 0, 0] for v in basis)
    assert solve_family([[1, 1], [2, 2]], [4, 9]) is None
    assert solve_family([[0, 0]], [0]) == ([0, 0], [[1, 0], [0, 1]])
    assert solve_family([[0, 0]], [1]) is None

    # Pivot after a previous stage: check earlier L multipliers are swapped.
    N = [[4, 2, 1], [2, 1, 3], [1, 3, 2]]
    factors = lu(N)
    perm, L, U, swaps = factors
    assert perm == [0, 2, 1] and swaps == 1
    assert matmul(L, U) == [N[i] for i in perm]
    assert lu_solve(factors, matvec(N, [2, -1, 3])) == [2, -1, 3]
    assert lu_solve(factors, matvec(N, [7, 0, 1])) == [7, 0, 1]

    # Exact least squares: projection residual is perpendicular.
    X = [[1, 0], [1, 1], [1, 2]]
    y = [1, 2, 4]
    beta = least_squares_exact(X, y)
    assert beta == [F(5, 6), F(3, 2)]
    r = residual(X, beta, y)
    assert matvec(transpose(X), r) == [0, 0]
    assert sum(v*v for v in r) == F(1, 6)

    T = [[2, 1], [1, 3], [3, 4]]
    obs = [11, 13, 25]
    estimate = least_squares_exact(T, obs)
    assert estimate == [F(62, 15), F(46, 15)]
    assert residual(T, estimate, obs) == [F(-1, 3), F(-1, 3), F(1, 3)]

    # Jacobi reaches a small scaled residual on a convergent example.
    J = [[4, 1], [2, 3]]
    x, k, converged = jacobi(J, [9, 8])
    assert converged and k > 0
    assert isclose(x[0], 1.9, abs_tol=1e-10)
    assert isclose(x[1], 1.4, abs_tol=1e-10)
    assert scaled_residual(J, x, [9, 8]) <= 1e-12
    _, _, converged = jacobi([[1, 2], [2, 1]], [1, 1], 10)
    assert not converged

    # Repeat the small-pivot experiment using binary64 floats.
    S = [[1e-20, 1.0], [1.0, 1.0]]
    rhs = [1.0, 2.0]
    bad = lu_solve(lu(S, float, pivoting=False), rhs)
    good = lu_solve(lu(S, float, pivoting=True), rhs)
    assert bad == [0.0, 1.0]
    assert good == [1.0, 1.0]
    assert norm_inf(residual(S, bad, rhs)) == 1.0
    assert norm_inf(residual(S, good, rhs)) < 1e-15
    print("Unpivoted:", bad, "pivoted:", good)
    print("All linear-system laboratory tests passed.")


if __name__ == "__main__":
    tests()
~~~

### 7.13.2 Trace and inspect the solver

In the RREF function, the variable $r$ tracks the next pivot row, while $c$ traverses columns. They must be separate indices because not every column contains a pivot. After normalization, the pivot row remains fixed while the function updates every other row. The solution-family function checks whether the augmented column became a pivot; if so, the original equations are inconsistent. Otherwise the free column indices define independent parameters.

When the factorization stores $p$, it actually records the order of original rows in the permuted matrix. The test on $N$ forces a row swap after an earlier elimination stage, not just at the first stage. This catches a subtle implementation error: earlier multipliers in $L$ must move with the exchanged rows.

To verify a solver, do not merely compare it with another implementation on one example. Use original-system residuals, known constructed solutions $b=Ax$, deliberately singular systems, rectangular cases and independently derived expected outputs. Exact arithmetic enables strict equality tests for these small cases.

### 7.13.3 Further implementation tasks

1. Generate random small integer matrices and integer vectors $x$. Form $b=Ax$. For nonsingular $A$, verify both exact RREF and LU recover $x$. For singular $A$, verify returned particular solutions and kernel vectors separately.
2. Add an explicit rank function based on pivot count. Test the rank–nullity theorem on rectangular matrices.
3. Modify the LU factorization to store both triangular factors in one matrix, with the diagonal of $L$ implicit. Test against the separated version.
4. Implement Gauss–Seidel and compare iteration counts with Jacobi using identical initial guesses and stopping criteria.
5. Implement iterative refinement using a retained LU factorization. Record a residual indicator each iteration, and stop if it no longer improves.
6. Port the pivoted LU routine to Rust or C++. Start with contiguous row-major storage and distinguish arithmetic precision, data layout and pivot-selection policy. Use bounds checks during development and verify against the exact Python reference.
7. Sketch how a blocked LU solver would use a multiply-accumulate matrix engine, including separate routines for pivoting, panel factorization and triangular solves. Do not claim an acceleration before measuring an implementation.

---

## 7.14 Exercises and mastery checks

Attempt the exercises without consulting a solver first. For numerical problems show the equations and intermediate calculations. For theoretical ones state the assumptions under which your reasoning holds. Then use the laboratory to verify, not replace, your mathematical reasoning.

No complete solutions are included, so you can use these questions for active recall and deliberate practice.

### A. Formulation, geometry and solvability

**7.1.** A data-processing system runs jobs of two categories. Each job of category A consumes 3 compute units and 2 traffic units; each job of B consumes 2 compute units and 5 traffic units. Total consumption was 16 and 18 units, respectively. Form the matrix system and recover the counts. State the modeling assumptions.

**7.2.** Solve $x_1+x_2=7$, $2x_1-x_2=2$ by substitution and verify the answer in both equations.

**7.3.** For each pair, state whether its lines meet at a point, coincide or are parallel and distinct: (a) $x+2y=5$, $2x+4y=7$; (b) $x+2y=5$, $-x-2y=-5$; (c) $x+2y=5$, $2x+y=5$.

**7.4.** A matrix $A$ is $5\times3$ and has rank 3. Can every right-hand side be reached? Can a consistent system have infinitely many solutions? Justify with rank–nullity.

**7.5.** For $A=\begin{bmatrix}2&4\\-1&-2\\3&6\end{bmatrix}$, determine whether each of $(2,-1,3)^T$, $(4,-2,6)^T$ and $(4,-2,5)^T$ belongs to the image.

**7.6.** Prove that if $b\ne0$, the solution set of a consistent system $Ax=b$ cannot be a vector subspace.

**7.7.** A coefficient matrix has 8 columns, 6 rows and rank 5. The augmented matrix has rank 6. What is the solution set? What would be the dimension of the solution set if the augmented rank were 5 instead?

**7.8.** Show that if two distinct vectors satisfy $Ax=b$, their entire affine line satisfies it. Does the same statement generally hold after imposing integer constraints?

### B. Elimination and row operations

**7.9.** Write a $3\times3$ elementary matrix that adds four times the third row to the first row. Find its inverse and explain how it acts on the augmented system.

**7.10.** Explain why a row swap preserves solutions whereas exchanging two coefficient columns without relabeling variables generally does not.

**7.11.** Reduce $\left[\begin{array}{rr|r}3&2&7\\6&5&16\end{array}\right]$ to REF, then solve by back substitution.

**7.12.** Solve the system whose augmented matrix is $\left[\begin{array}{rrr|r}1&2&-1&2\\3&1&1&7\\2&-1&2&5\end{array}\right]$. Verify the result against the original equations.

**7.13.** Solve $\left[\begin{array}{rrr|r}0&2&1&7\\1&1&0&4\\2&3&1&12\end{array}\right]$ by pivoting and elimination.

**7.14.** Solve $\left[\begin{array}{rrr|r}1&0&2&5\\2&1&3&8\\3&1&5&13\end{array}\right]$ as a complete solution family.

**7.15.** Construct three equations in two unknowns whose first two are consistent and independent but whose third makes the system inconsistent. Show how elimination detects the contradiction.

**7.16.** Determine the RREF of $\begin{bmatrix}0&1&3&0\\0&2&6&1\\0&0&0&2\end{bmatrix}$. Find pivot columns, rank and kernel basis.

**7.17.** Explain the distinction between the pivot columns of an echelon matrix and the original columns selected by those pivot indices. Construct an example where the column spaces of a matrix and its echelon form differ.

**7.18.** Derive the backward-substitution recurrence from the equation $Ux=c$. Then solve the triangular system with $U=\begin{bmatrix}2&-1&3\\0&2&4\\0&0&-2\end{bmatrix}$ and $c=(11,12,-4)^T$.

### C. LU, determinants and structured systems

**7.19.** Factor $A=\begin{bmatrix}2&1\\6&5\end{bmatrix}$ into a unit lower triangular $L$ and upper triangular $U$. Solve for $b=(4,14)^T$ using both factors.

**7.20.** Calculate the LU factors of $\begin{bmatrix}1&2&3\\2&5&8\\3&8&15\end{bmatrix}$ without pivoting. Verify $LU=A$.

**7.21.** Find a pivoted LU factorization for $\begin{bmatrix}0&2\\3&4\end{bmatrix}$. State the permutation convention used and solve $Ax=(6,15)^T$.

**7.22.** Give a nonsingular $2\times2$ matrix admitting no unit-lower unpivoted LU factorization. Explain which equation for the factors makes it impossible.

**7.23.** Prove that a square unit lower triangular matrix is invertible and its inverse is unit lower triangular.

**7.24.** Explain why the multipliers already stored in $L$ must move when rows are exchanged at a later pivoting stage. Write a test that would fail if this were neglected.

**7.25.** Evaluate $\det\begin{bmatrix}2&1&0\\1&3&2\\0&2&4\end{bmatrix}$ using elimination. Compute it again by the three-dimensional permutation formula.

**7.26.** Prove that adding a multiple of row $j$ to a different row $i$ leaves the determinant unchanged, using multilinearity and alternation.

**7.27.** Solve $\begin{bmatrix}3&2\\1&4\end{bmatrix}x=(12,10)^T$ using Cramer's rule. Compare with LU.

**7.28.** Derive the Schur complement for a block system by eliminating the lower block of unknowns instead of the upper block. State the invertibility assumption required.

**7.29.** For a dense square problem of order $n=2000$, estimate the leading arithmetic work of LU and the storage for the coefficient matrix in binary64. Compare the cost of 100 solves with and without reuse of one factorization.

### D. Numerical stability and iterative methods

**7.30.** Repeat the small-pivot example of Section 7.8 with $\varepsilon=10^{-8}$ and then $10^{-16}$. Compare the computed errors with and without partial pivoting. Explain why exact equivalence does not imply identical floating-point results.

**7.31.** For $A=\operatorname{diag}(10^{-5},2)$, calculate $\kappa_\infty(A)$ and construct an output perturbation that produces a large relative change in the recovered input.

**7.32.** Given $A=\begin{bmatrix}3&1\\2&4\end{bmatrix}$, $b=(7,10)^T$ and $\widehat x=(2,0.99)^T$, calculate the residual, scaled residual and forward error in the infinity norm.

**7.33.** Explain why a backward-stable algorithm may still give an inaccurate solution to an ill-conditioned system. Give a specific numerical example.

**7.34.** Starting from $Ax=b$ and $r=b-A\widehat x$, derive the correction equation used in iterative refinement. Explain why reusing factors is useful.

**7.35.** For $A=\begin{bmatrix}5&1\\1&4\end{bmatrix}$ and $b=(12,9)^T$, perform three Jacobi iterations starting from zero. Use the infinity norm to prove convergence.

**7.36.** Use the same data for three Gauss–Seidel iterations. Compare the residual after three steps with the residual from Jacobi.

**7.37.** Show that Jacobi iteration on $\begin{bmatrix}1&2\\2&1\end{bmatrix}$ with $b=(1,1)^T$ does not converge from the zero initial vector. Characterize the one-dimensional behavior of the iteration when both coordinates are equal.

**7.38.** Prove strict row diagonal dominance implies nonsingularity: if $Ax=0$ with $x\ne0$, choose an index of maximal $|x_i|$ and derive a contradiction.

**7.39.** Explain which parts of a dense pivoted LU algorithm allow parallel computation, and which steps introduce dependencies. Sketch a block-based approach using a shared matrix multiplication engine.

### E. Least squares, modeling and implementation

**7.40.** Fit $z=\beta_0+\beta_1s$ to the observations $(0,2),(1,2),(2,5)$. Derive and solve the normal equations exactly.

**7.41.** Prove that the residual of an ordinary least-squares solution is perpendicular to the column space of $A$.

**7.42.** Let $A=\begin{bmatrix}1&2\\2&4\\3&6\end{bmatrix}$ and $b=(1,3,4)^T$. Derive the normal equations, characterize all minimizers and identify the predicted vector shared by them.

**7.43.** Suppose three observations of the same unknown scalar are $2,3,8$ with weights $1,1,0.1$. Derive and compute the weighted least-squares estimate. Compare with the unweighted estimate.

**7.44.** For $A=[1\ 2]$, $b=3$ and $\lambda=2$, derive the ridge-regularized equations and solve. Describe how increasing $\lambda$ affects the balance between parameter size and data fit.

**7.45.** A measurement system has rows $(2,1)$ and $(6,3)$. Identify the null space. Propose a third measurement that would make both unknowns identifiable. What property should it have relative to the existing rows?

**7.46.** Show that forming the normal equations for $A=\operatorname{diag}(1,10^{-6})$ squares its Euclidean condition number. Explain why this observation motivates alternative least-squares algorithms.

**7.47.** Add input validation to the floating-point LU solver for NaNs and infinities. Create tests for ragged matrices, incompatible right-hand sides and exactly singular matrices. Describe why detecting near-singularity requires more than testing for a zero pivot.

**7.48.** Implement a solver for a tridiagonal matrix by adapting elimination to use only the diagonal and its two immediate neighbors. Derive its work and storage costs when no pivoting is needed. Test on a strictly diagonally dominant example against the exact reference solver.

**7.49.** Design a telemetry-estimation experiment: choose a well-conditioned and a nearly dependent measurement matrix, form exact targets from known workloads, perturb each target using the same noise magnitude, and measure reconstruction error. Distinguish model error from solver rounding.

**7.50.** Assemble a decision guide for choosing a linear-system solver. Include shape, rank, consistency, conditioning, sparsity, repeated right-hand sides, tolerance, and constraints on the unknowns. For each branch state a mathematical justification, not just an algorithm name.

### Mastery interview

**Challenge 1 — Explain.** Without performing elimination, explain why an $m\times n$ matrix of rank $r<n$ cannot uniquely recover an arbitrary input from an exact reachable output. Use the kernel and the affine solution-family theorem.

Then tackle these in order, returning to earlier concepts whenever a mistake appears:

- **Predict:** classify a system using only the ranks of the coefficient and augmented matrices.
- **Debug:** find why unpivoted elimination fails on a near-zero pivot.
- **Implement:** construct a reusable factorization and validate it against exact arithmetic.
- **Design:** choose a measurement matrix and a least-squares estimator for a noisy physical system.
- **Teach:** explain forward error, residual and condition number to a colleague without conflating them.

---

## 7.15 Summary and connection to the next chapter

A system $Ax=b$ asks for a preimage of $b$ under a linear transformation.

~~~text
Formulate equations and unknowns
              │
              ▼
Check consistency and rank
              │
              ├── inconsistent ──► reconsider model / least squares
              │
              └── consistent
                     │
                     ├── full column rank ──► unique solution
                     │
                     └── rank deficient ────► particular + kernel
                                  │
                                  ▼
                  Choose numerical algorithm and evaluate error
~~~

| Concept | Essential relation |
|---|---|
| Consistency | $b\in\operatorname{im} A$ |
| Rank criterion | $\operatorname{rank}A=\operatorname{rank}[A\mid b]$ |
| Complete solution family | $x_p+\ker A$ |
| Gaussian elimination | $R_i\leftarrow R_i-(a_{ik}/a_{kk})R_k$ |
| Pivoted LU | $PA=LU$ |
| Triangular solves | $Ly=Pb$, $Ux=y$ |
| Residual | $r=b-A\widehat x$ |
| Forward error | $x-\widehat x=A^{-1}r$ (nonsingular square case) |
| Conditioning | $\kappa(A)=\|A\|\|A^{-1}\|$ (nonsingular square case) |
| Jacobi | $x^{(k+1)}=D^{-1}(b-(L+U)x^{(k)})$ |
| Least squares | $A^T(Ax-b)=0$ |
| Ridge regularization | $(A^TA+\lambda I)x=A^Tb$ |

The central lesson is that finding a solution is not the same as understanding it. A system may be inconsistent or underdetermined, its measurements may be noisy, its coefficients may be poorly scaled, or its solution may be extremely sensitive to small perturbations. The right algorithm depends on the mathematical properties of the problem.

Chapter 8 will examine eigenvalues and matrix decompositions. We will learn how to recognize directions that an operator stretches, contracts or leaves invariant; decompose matrices into factors with exploitable structure; and explain why QR and SVD provide robust alternatives for least squares and rank-deficient systems. These concepts will also clarify iterative convergence and the conditioning of matrix problems.

> **Keynote:** If your solver returns a beautiful vector that fails the original equations, the vector is not beautiful. It is a bug.

### References and further reading

The exposition, worked numbers, exercise collection and laboratory are original. For a more formal numerical treatment, consult the following sections of the supplied project references:

- Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 3, “Linear Systems,” §§3.1–3.4 (printed pp. 36–46): elimination, triangular substitution, factorization, work estimates, repeated right-hand sides and pivoting.
- Higham, Nicholas J., ed. *The Princeton Companion to Applied Mathematics*. Princeton University Press, 2015. Article IV.10, “Numerical Linear Algebra and Matrix Analysis,” especially the introduction and §§1–3 (printed pp. 263–266): nonsingularity, conditioning, LU factorization, pivoting, iterative refinement and matrix decomposition.

