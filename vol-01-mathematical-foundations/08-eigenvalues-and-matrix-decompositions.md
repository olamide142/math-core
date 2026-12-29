# Chapter 8 — Eigenvalues and Matrix Decompositions

> The right coordinate system can turn a complicated transformation into a collection of simple scalar operations. Finding that coordinate system is one of the most useful ideas in applied mathematics.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Explain eigenvalues and eigenvectors geometrically and derive them from a linear system.
- Compute characteristic polynomials, eigenspaces, and algebraic and geometric multiplicities.
- Determine when a matrix is diagonalizable and explain what happens when it is not.
- Use spectral radius to reason about matrix powers, fixed-point iterations and dynamical stability.
- Prove the spectral theorem for real symmetric matrices and connect eigenvalues to quadratic forms.
- Derive Cholesky, QR and singular value decompositions and choose between them for numerical problems.
- Construct a pseudoinverse and explain minimum-norm least squares, numerical rank and low-rank approximation.
- Relate principal components to data covariance and explain the limitations of linear compression.
- Implement and verify fundamental decomposition algorithms and use a trusted numerical software library for more advanced problems.

**Prerequisites:** Chapters 5–7 (vector spaces, bases, projections, norms, matrix transformations, determinants, linear systems, LU factorization and least squares).

**Scope:** Unless stated otherwise we use real matrices and the Euclidean inner product. Complex eigenvalues appear naturally even for real matrices; the conjugate transpose will be introduced when needed. This chapter develops foundational theory and small numerical algorithms; advanced iterative eigensolvers, sparse matrix methods and production implementations belong to the computational-optimization volume.

---

## 8.1 Why eigenvalues exist as a useful concept

Suppose a system evolves in discrete time according to

$$
x_{k+1}=Ax_k,\qquad
A=\begin{bmatrix}3&1\\1&3\end{bmatrix}.
$$

The vector $x_k\in\mathbb R^2$ represents its state after $k$ steps. We want to understand what repeated application of $A$ does: which states grow, which directions remain unchanged, and how different components interact.

If we apply $A$ to the standard basis vector $e_1=(1,0)^T$, we obtain $(3,1)^T$. Its direction changes. Likewise, $Ae_2=(1,3)^T$. In the standard coordinate system, each output depends on both input coordinates.

Now try two other directions:

$$
v_1=\begin{bmatrix}1\\1\end{bmatrix},\qquad
v_2=\begin{bmatrix}1\\-1\end{bmatrix}.
$$

Direct multiplication gives

$$
Av_1=4v_1,\qquad Av_2=2v_2.
$$

These vectors have a special property. The transformation does not mix them into other directions; it merely multiplies each by a scalar.

Because $v_1,v_2$ are independent, every vector can be written $x=\alpha v_1+\beta v_2$. By linearity,

$$
Ax=4\alpha v_1+2\beta v_2.
$$

Apply $A$ again:

$$
A^2x=4^2\alpha v_1+2^2\beta v_2.
$$

After $k$ applications,

$$
A^kx=4^k\alpha v_1+2^k\beta v_2.
$$

We have replaced repeated coupled matrix operations by two scalar powers. The two modes have different growth rates. If $\alpha\ne0$, the first mode eventually dominates the second in magnitude.

This is not merely a computational trick. It exposes the underlying behavior of the system. The same idea helps us analyze coupled oscillators, transition models, optimization convergence, correlations in large datasets and numerical error propagation.

### 8.1.1 Visual interpretation

~~~text
Generic input direction       Special input direction

       Ax                              Av = λv
      ↗                               ↗
     /                             ↗
    •────► x                      •──── (same line as v)

Direction can change             Same line, possibly reversed
~~~

The scalar $\lambda$ tells us how the transformation acts on a particular invariant line.

- $\lambda>1$: stretch without reversal.
- $0<\lambda<1$: contract without reversal.
- $\lambda=1$: leave the vector unchanged.
- $\lambda=0$: collapse the vector to zero.
- $\lambda<0$: reverse direction and scale by $|\lambda|$.

Complex eigenvalues extend this interpretation to rotation and scaling within real invariant planes. They will be useful in understanding oscillatory behavior.

### 8.1.2 What a decomposition means

A matrix decomposition expresses a matrix through simpler components. We have already met $PA=LU$ in Chapter 7. Its simplicity comes from triangular solves. The decompositions in this chapter reveal other kinds of structure:

| Decomposition | Main structural idea |
|---|---|
| $A=PDP^{-1}$ | Separate independent eigenmodes when possible |
| $A=Q\Lambda Q^T$ | Orthogonal spectral decomposition of a symmetric matrix |
| $A=LL^T$ | Exploit symmetric positive definiteness |
| $A=QR$ | Separate orthogonal geometry from triangular coordinates |
| $A=U\Sigma V^T$ | Separate every linear map into directional scalings and orthogonal basis changes |

Not all factorizations apply to the same matrices, and they answer different questions. Learning which decomposition to use is more important than memorizing a catalogue of formulas.

---

## 8.2 Eigenvalues, eigenvectors and eigenspaces

Let $A\in\mathbb F^{n\times n}$, where $\mathbb F$ is usually $\mathbb R$ or $\mathbb C$. An eigenvector is a nonzero vector $v\in\mathbb F^n$ such that

$$
\boxed{Av=\lambda v}
$$

for some scalar $\lambda\in\mathbb F$. The scalar is the associated eigenvalue.

Why require $v\ne0$? Because $A0=\lambda0$ for every scalar. Allowing the zero vector would make every scalar an eigenvalue, regardless of the transformation.

If $v$ is an eigenvector, every nonzero scalar multiple $cv$ is another eigenvector for the same $\lambda$:

$$
A(cv)=cAv=c\lambda v=\lambda(cv).
$$

We are interested in invariant directions rather than a particular vector length.

### 8.2.1 Eigenspaces

Rearrange the defining equation:

$$
(A-\lambda I)v=0.
$$

Define the eigenspace associated with $\lambda$ by

$$
E_\lambda=\ker(A-\lambda I).
$$

An eigenspace is a vector subspace; it includes zero even though zero is not an eigenvector. The nonzero vectors of the eigenspace are precisely the eigenvectors for that eigenvalue.

A scalar $\lambda$ is an eigenvalue if and only if that kernel contains a nonzero vector. Chapter 7 tells us that a square matrix has a nontrivial kernel exactly when it is singular. Therefore

$$
\boxed{\det(A-\lambda I)=0.}
$$

The eigenvalue problem is a search for values of $\lambda$ at which a family of linear systems becomes singular.

### 8.2.2 The characteristic polynomial

We use the convention

$$
p_A(t)=\det(tI-A).
$$

This is a monic polynomial of degree $n$ in $t$. Its roots are the eigenvalues; using $\det(A-tI)$ instead would multiply the polynomial by $(-1)^n$ without changing its roots.

For a two-dimensional matrix,

$$
A=\begin{bmatrix}a&b\\c&d\end{bmatrix},
$$

we have

$$
\begin{aligned}
p_A(t)&=\det\begin{bmatrix}t-a&-b\\-c&t-d\end{bmatrix}\\
&=(t-a)(t-d)-bc\\
&=t^2-(a+d)t+(ad-bc).
\end{aligned}
$$

Hence

$$
p_A(t)=t^2-\operatorname{tr}(A)t+\det A.
$$

The trace $\operatorname{tr}(A)$ is the sum of diagonal entries. For a two-by-two matrix, knowing trace and determinant determines the characteristic polynomial.

For a general $n\times n$ matrix over $\mathbb C$, the fundamental theorem of algebra guarantees $n$ roots counted with multiplicity. Over $\mathbb R$, some roots may be nonreal.

### 8.2.3 Worked example: characteristic polynomial and eigenspaces

Consider

$$
A=\begin{bmatrix}4&1\\2&3\end{bmatrix}.
$$

Compute

$$
p_A(t)=t^2-7t+10=(t-5)(t-2).
$$

The eigenvalues are 5 and 2.

For $\lambda=5$,

$$
A-5I=\begin{bmatrix}-1&1\\2&-2\end{bmatrix}.
$$

Solving $(A-5I)v=0$ yields $v_2=v_1$, so $E_5=\operatorname{span}\{(1,1)^T\}$.

For $\lambda=2$,

$$
A-2I=\begin{bmatrix}2&1\\2&1\end{bmatrix}.
$$

The homogeneous equation gives $v_2=-2v_1$, so $E_2=\operatorname{span}\{(1,-2)^T\}$.

Verify:

$$
A\begin{bmatrix}1\\1\end{bmatrix}=\begin{bmatrix}5\\5\end{bmatrix},
\qquad
A\begin{bmatrix}1\\-2\end{bmatrix}=\begin{bmatrix}2\\-4\end{bmatrix}.
$$

We used the determinant to find candidate eigenvalues and the null-space machinery of Chapter 7 to determine the corresponding directions.

### 8.2.4 Triangular matrices

If $A$ is triangular, then $tI-A$ is triangular with diagonal entries $t-a_{ii}$. Therefore

$$
p_A(t)=\prod_{i=1}^n(t-a_{ii}).
$$

A triangular matrix's eigenvalues are its diagonal entries, including repeated entries. Its eigenvectors need not be its standard basis vectors.

For $A=\begin{bmatrix}2&4\\0&3\end{bmatrix}$, the eigenvalues are 2 and 3. The eigenvectors for 2 span $(1,0)^T$, but those for 3 span $(4,1)^T$, not $(0,1)^T$.

### 8.2.5 Singular matrices and zero eigenvalues

The equivalence

$$
0\text{ is an eigenvalue of }A
\iff\ker A\ne\{0\}
\iff\det A=0
$$

shows how spectral information connects to invertibility. A matrix with a zero eigenvalue completely loses at least one input direction.

However, having nonzero eigenvalues is not the same as having an accurately computable inverse under arbitrary measurement errors. Numerical sensitivity depends on singular values and the conditioning of the matrix, not merely whether each eigenvalue is nonzero.

### 8.2.6 Trace, determinant and eigenvalues

Over a splitting field such as $\mathbb C$, write

$$
p_A(t)=\prod_{i=1}^n(t-\lambda_i)
$$

with repetitions included. Evaluating the constant term gives $\det A=\prod_i\lambda_i$. Comparing the coefficient of $t^{n-1}$ gives $\operatorname{tr}(A)=\sum_i\lambda_i$: in the permutation expansion of $\det(tI-A)$, that coefficient arises by selecting $-a_{ii}$ once and $t$ from every other diagonal position.

Thus

$$
\boxed{\operatorname{tr}(A)=\sum_i\lambda_i,\quad
\det A=\prod_i\lambda_i.}
$$

The formulas hold even for non-diagonalizable matrices. They are useful checks on small calculations, but knowing only the sum and product generally does not determine all eigenvalues for $n>2$.

---

## 8.3 Independence, multiplicity and diagonalizability

### 8.3.1 Independence of distinct eigenmodes

**Theorem.** Eigenvectors associated with distinct eigenvalues are linearly independent.

**Proof by induction.** One nonzero vector is independent. Assume the statement holds for $k-1$ distinct eigenvalues. Suppose

$$
c_1v_1+\cdots+c_kv_k=0,
$$

where $Av_i=\lambda_iv_i$ and the $\lambda_i$ are pairwise distinct. Apply $A-\lambda_kI$:

$$
\sum_{i=1}^{k-1}c_i(\lambda_i-\lambda_k)v_i=0.
$$

By induction the first $k-1$ eigenvectors are independent, so each coefficient $c_i(\lambda_i-\lambda_k)$ is zero. Distinctness implies $c_i=0$ for $i<k$. The original equation then gives $c_kv_k=0$, and $v_k\ne0$ implies $c_k=0$. All coefficients vanish. $\square$

This theorem guarantees that a matrix with $n$ distinct eigenvalues has an eigenvector basis over a field containing those eigenvalues.

It is a sufficient condition, not a necessary one. A matrix may have repeated eigenvalues and still possess a complete eigenvector basis.

### 8.3.2 Algebraic versus geometric multiplicity

The **algebraic multiplicity** of $\lambda$ is its multiplicity as a root of $p_A(t)$. Its **geometric multiplicity** is

$$
g_\lambda=\dim E_\lambda=\dim\ker(A-\lambda I).
$$

If the algebraic multiplicity is $a_\lambda$, then

$$
1\le g_\lambda\le a_\lambda.
$$

To prove the upper bound, choose a basis of $E_\lambda$ and extend it to a basis of the whole space. In that basis, the matrix has block form

$$
\begin{bmatrix}\lambda I_g&B\\0&C\end{bmatrix}.
$$

The characteristic polynomial of this block upper triangular matrix is $(t-\lambda)^g\det(tI-C)$. Thus the polynomial has a factor $(t-\lambda)^g$, proving $g\le a_\lambda$.

This argument uses the fact that similarity preserves the characteristic polynomial, established in the next subsection. The lower bound follows from the definition of an eigenvalue.

### 8.3.3 Similarity

Let $P$ be invertible and set $B=P^{-1}AP$. Recall from Chapter 6 that $B$ represents the same linear operator in the coordinate basis given by the columns of $P$.

The characteristic polynomials are equal because

$$
\begin{aligned}
p_B(t)&=\det(tI-P^{-1}AP)\\
&=\det(P^{-1}(tI-A)P)\\
&=\det(P^{-1})\det(tI-A)\det(P)\\
&=p_A(t).
\end{aligned}
$$

Therefore similar matrices have identical eigenvalues with identical algebraic multiplicities. Their eigenvector coordinates change: if $Av=\lambda v$, then $B(P^{-1}v)=\lambda(P^{-1}v)$.

The converse is false. Two matrices with identical characteristic polynomials need not be similar, because their eigenspace dimensions and other structural properties may differ.

### 8.3.4 Deriving diagonalization

Suppose $v_1,\ldots,v_n$ form a basis of eigenvectors. Put them into a matrix

$$
P=[v_1\;\cdots\;v_n],
\qquad D=\operatorname{diag}(\lambda_1,\ldots,\lambda_n).
$$

Then

$$
AP=[Av_1\;\cdots\;Av_n]=[\lambda_1v_1\;\cdots\;\lambda_nv_n]=PD.
$$

Since $P$ is invertible,

$$
\boxed{A=PDP^{-1},\qquad P^{-1}AP=D.}
$$

Conversely, if this factorization exists with diagonal $D$ and invertible $P$, multiplying by $P$ gives $AP=PD$, which means each column of $P$ is an eigenvector associated with the corresponding entry of $D$.

Thus a matrix is diagonalizable precisely when it has an eigenvector basis over the chosen field.

When its characteristic polynomial splits completely, this occurs if and only if $g_\lambda=a_\lambda$ for every eigenvalue. Indeed the sum of eigenspaces for distinct eigenvalues is direct (apply the same induction argument to nonzero linear combinations within each eigenspace). Their dimensions sum to $n$ exactly when all multiplicities agree.

### 8.3.5 Worked diagonalization

Take the matrix from Section 8.2.3:

$$
A=\begin{bmatrix}4&1\\2&3\end{bmatrix},
\quad P=\begin{bmatrix}1&1\\1&-2\end{bmatrix},
\quad D=\begin{bmatrix}5&0\\0&2\end{bmatrix}.
$$

Calculate

$$
P^{-1}=\frac13\begin{bmatrix}2&1\\1&-1\end{bmatrix}.
$$

Then

$$
PD P^{-1}=\frac13\begin{bmatrix}5&2\\5&-4\end{bmatrix}
\begin{bmatrix}2&1\\1&-1\end{bmatrix}
=\begin{bmatrix}4&1\\2&3\end{bmatrix}.
$$

For $x=(3,0)^T$, the eigenbasis coordinates are $P^{-1}x=(2,1)^T$. Apply $D$ to obtain $(10,2)^T$. Transform back to obtain $Ax=(12,6)^T$. The same procedure with $D^k$ calculates $A^kx$.

The eigenvectors of this nonsymmetric matrix are not orthogonal: $(1,1)^T(1,-2)=-1$. In general $P^{-1}\ne P^T$. Do not substitute the transpose for the inverse unless the columns are orthonormal.

### 8.3.6 Repeated eigenvalues: two contrasting examples

Let

$$
A=\begin{bmatrix}2&0\\0&2\end{bmatrix},\qquad
B=\begin{bmatrix}2&1\\0&2\end{bmatrix}.
$$

Both have characteristic polynomial $(t-2)^2$. For $A$, every nonzero vector is an eigenvector, and the eigenspace has dimension 2. For $B$,

$$
B-2I=\begin{bmatrix}0&1\\0&0\end{bmatrix},
$$

so $E_2=\operatorname{span}\{e_1\}$, a one-dimensional eigenspace.

The matrix $A$ is diagonalizable. The matrix $B$ is not, over either $\mathbb R$ or $\mathbb C$. It is called defective.

The upper off-diagonal entry of $B$ couples the second coordinate into the first. Its eigenvalues alone do not capture that coupling. A complete diagonalization is impossible because there are too few eigenvectors to build an invertible $P$.

---

## 8.4 Complex eigenvalues, Jordan blocks and Schur decomposition

### 8.4.1 Complex eigenvalues of real matrices

Consider the real rotation $R=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$. Its characteristic polynomial is $t^2+1$, whose roots are $\lambda=\pm i$ (where $i^2=-1$).

There is no real invariant line for a rotation by $90^\circ$. Over $\mathbb C$, however,

$$
R\begin{bmatrix}1\\-i\end{bmatrix}
=i\begin{bmatrix}1\\-i\end{bmatrix}.
$$

The conjugate vector $(1,i)^T$ is an eigenvector with eigenvalue $-i$. More generally, if $A$ is real and $Av=\lambda v$, taking complex conjugates establishes $A\overline v=\overline\lambda\,\overline v$.

A real $2\times2$ block

$$
C=\begin{bmatrix}a&-b\\b&a\end{bmatrix}
$$

acts on a vector $(x,y)^T$ in the same way that multiplication by $a+ib$ acts on the complex number $x+iy$. Its eigenvalues are $a\pm ib$. For $(a,b)\ne(0,0)$, it rotates by an angle with cosine $a/\sqrt{a^2+b^2}$ and sine $b/\sqrt{a^2+b^2}$, while scaling length by $\sqrt{a^2+b^2}$.

For example, with $a=0.6$, $b=0.8$, the eigenvalues have modulus 1 and the map preserves Euclidean length. With $a=0.3$, $b=0.4$, the same rotation angle occurs but each step halves the length.

### 8.4.2 The complex inner product

For complex vectors the Euclidean inner product uses the conjugate transpose $v^*=\overline v^T$. In our convention $\langle u,v\rangle=u^*v$, conjugate-linear in its first argument and linear in its second.

Then $\|v\|_2^2=v^*v=\sum_i |v_i|^2$.

A matrix $Q$ is unitary if $Q^*Q=QQ^*=I$. It is the complex analogue of an orthogonal matrix. A matrix $H$ is Hermitian if $H^*=H$, the complex analogue of a real symmetric matrix.

### 8.4.3 Generalized eigenvectors and Jordan blocks

For the defective matrix $B$ in Section 8.3.6,

$$
B=2I+N,\qquad N=\begin{bmatrix}0&1\\0&0\end{bmatrix},\qquad N^2=0.
$$

The vector $e_1$ satisfies $Ne_1=0$. The vector $e_2$ satisfies $Ne_2=e_1$. The latter is not an eigenvector, but it forms a generalized eigenvector chain with $e_1$.

An $s\times s$ Jordan block is

$$
J_s(\lambda)=
\begin{bmatrix}
\lambda&1&&0\\
&\lambda&\ddots&\\
&&\ddots&1\\
0&&&\lambda
\end{bmatrix}
=\lambda I+N,
$$

where $N^s=0$. A matrix is nilpotent if some positive integer power is zero.

The Jordan canonical form theorem states that every complex square matrix is similar to a block-diagonal matrix of Jordan blocks. A real matrix with a characteristic polynomial that does not split over $\mathbb R$ may require complex coordinates; a related real block form also exists.

We will not prove the full Jordan theorem here. It requires a systematic study of chains of generalized eigenvectors. Its main conceptual contribution is showing that when ordinary eigenvectors are insufficient, generalized chains account for the remaining coupling.

Jordan form is valuable for exact structural reasoning but usually not a sound numerical goal: tiny perturbations can split repeated eigenvalues and radically alter the Jordan block structure.

### 8.4.4 Schur decomposition

A much more numerically useful universal reduction is available over $\mathbb C$.

**Schur theorem.** Every complex $n\times n$ matrix $A$ can be expressed as

$$
\boxed{A=QTQ^*,}
$$

where $Q$ is unitary and $T$ is upper triangular.

**Proof by induction.** For $n=1$ this is immediate. For larger $n$, choose an eigenvalue $\lambda$ and a corresponding unit eigenvector $q_1$. Extend $q_1$ to an orthonormal basis of $\mathbb C^n$ and place these vectors in a unitary matrix $Q_1$.

Because $Aq_1=\lambda q_1$, the first column of $Q_1^*AQ_1$ is $\lambda e_1$. Thus the matrix has block form

$$
Q_1^*AQ_1=\begin{bmatrix}\lambda&w^*\\0&B\end{bmatrix}.
$$

Apply the induction hypothesis to the $(n-1)\times(n-1)$ block $B$, writing $B=Q_2T_2Q_2^*$. Let $\widetilde Q=\operatorname{diag}(1,Q_2)$. Conjugation by $\widetilde Q$ produces

$$
\widetilde Q^*Q_1^*AQ_1\widetilde Q
=\begin{bmatrix}\lambda&w^*Q_2\\0&T_2\end{bmatrix},
$$

which is triangular. Set $Q=Q_1\widetilde Q$, a unitary product. $\square$

The existence proof uses the fundamental theorem of algebra. It does not itself furnish an efficient algorithm; numerical Schur computations use transformations such as the QR iteration introduced later.

For real matrices, a real Schur decomposition uses a real orthogonal $Q$ and a quasi-upper-triangular factor having $1\times1$ and $2\times2$ diagonal blocks to represent real eigenvalues and complex-conjugate pairs.

A triangular Schur factor still contains coupling information. The diagonal contains the eigenvalues, because triangular matrices have their eigenvalues on the diagonal.

### 8.4.5 Normal matrices

A complex matrix is normal if $A^*A=AA^*$. Hermitian and unitary matrices are examples. Every normal matrix admits a unitary diagonalization.

To see this, apply Schur: $A=QTQ^*$. Normality transfers to $T$. For an upper triangular normal matrix, equality of the $(1,1)$ entries of $T^*T$ and $TT^*$ implies

$$
|t_{11}|^2=\sum_j|t_{1j}|^2.
$$

Thus every entry to the right of $t_{11}$ vanishes. The remaining trailing block is upper triangular and normal; inductively it too is diagonal. Hence $T$ is diagonal.

The converse follows by direct multiplication for any unitarily diagonalizable matrix, since diagonal matrices commute with their conjugate transposes.

This is useful because orthonormal eigenvector bases preserve Euclidean lengths and avoid the numerical amplification caused by a poorly conditioned general eigenvector matrix.

---

## 8.5 Matrix powers and spectral stability

### 8.5.1 Powers in an eigenbasis

If $A=PDP^{-1}$, cancellation of adjacent $P^{-1}P$ factors gives

$$
A^k=PD^kP^{-1},\quad k=0,1,2,\ldots.
$$

Here $D^k=\operatorname{diag}(\lambda_1^k,\ldots,\lambda_n^k)$, with $D^0=I$.

For

$$
A=\begin{bmatrix}0.7&0.1\\0.1&0.7\end{bmatrix},
$$

the eigenvectors $(1,1)^T$ and $(1,-1)^T$ have eigenvalues $0.8$ and $0.6$. For $x_0=(3,1)^T$,

$$
x_0=2\begin{bmatrix}1\\1\end{bmatrix}
+\begin{bmatrix}1\\-1\end{bmatrix}.
$$

Hence

$$
x_k=\begin{bmatrix}2(0.8)^k+(0.6)^k\\2(0.8)^k-(0.6)^k\end{bmatrix}.
$$

| Step $k$ | First component | Second component |
|---:|---:|---:|
| 0 | 3 | 1 |
| 1 | 2.2 | 1.0 |
| 2 | 1.64 | 0.92 |
| 3 | 1.24 | 0.808 |
| 4 | 0.9488 | 0.6896 |

The average component decays less rapidly than the difference, so the two state coordinates become increasingly similar before both approach zero.

### 8.5.2 Spectral radius

Define

$$
\rho(A)=\max_i|\lambda_i|.
$$

This is the spectral radius. For any induced operator norm on $\mathbb C^n$,

$$
\rho(A)\le\|A\|,
$$

since for an eigenvector $v\ne0$,

$$
|\lambda|=\frac{\|Av\|}{\|v\|}\le\|A\|.
$$

The usual real induced one, infinity and Euclidean norms agree with their complex counterparts for real matrices, so the same bound holds in those cases.

For normal matrices, $\|A\|_2=\rho(A)$: use a unitary diagonalization and note that the Euclidean norm is invariant under unitary coordinate changes. For nonnormal matrices the gap can be large.

Spectral radius is not a norm on all square matrices. For example, a nonzero strictly upper triangular matrix is nilpotent and has spectral radius zero.

### 8.5.3 A precise convergence condition

**Theorem.** For a finite-dimensional square matrix,

$$
\boxed{A^k\longrightarrow0\ \Longleftrightarrow\ \rho(A)<1.}
$$

Convergence here means entrywise convergence, equivalently convergence in any fixed matrix norm.

Necessity follows by evaluating $A^k$ on an eigenvector: $A^kv=\lambda^kv$. If $|\lambda|\ge1$, this cannot converge to zero.

For sufficiency, use the Schur theorem to reduce the problem to an upper triangular $T$. Write $T=D+N$ with $D$ diagonal and $N$ strictly upper triangular. A product containing at least $n$ strictly upper triangular factors, with any diagonal factors interspersed, is zero: each strictly upper triangular factor shifts any potentially nonzero entry one or more positions above the diagonal. Expanding $(D+N)^k$ into ordered products (no commutativity assumed) therefore gives, for $k\ge n$,

$$
\|T^k\|_2\le
\sum_{j=0}^{n-1}\binom{k}{j}\|D\|_2^{k-j}\|N\|_2^j.
$$

When $0<\rho(A)=\|D\|_2<1$, each fixed-$j$ term decays to zero because exponential decay dominates polynomial growth in $k$. When $\rho=0$, $T=N$ is nilpotent. Thus $T^k\to0$, and $A^k=QT^kQ^*\to0$.

This proof gives a convergence result for defective matrices as well as diagonalizable ones.

### 8.5.4 Boundary cases and transient amplification

The matrix

$$
J=\begin{bmatrix}1&1\\0&1\end{bmatrix}
$$

has spectral radius 1, yet $J^k=\begin{bmatrix}1&k\\0&1\end{bmatrix}$ grows without bound. The identity also has spectral radius 1, but its powers are bounded. Thus $\rho(A)=1$ requires more detailed analysis.

Even when $\rho(A)<1$, a nonnormal matrix can exhibit substantial transient growth before eventual decay. Consider

$$
T=\begin{bmatrix}0.9&10\\0&0.9\end{bmatrix}.
$$

Because $T=0.9I+N$ with $N^2=0$,

$$
T^k=\begin{bmatrix}0.9^k&10k(0.9)^{k-1}\\0&0.9^k\end{bmatrix},\quad k\ge1.
$$

Starting from $e_2$, the first state coordinate becomes $10$ at step 1 and approximately $38.74$ at step 10, despite an eventual return to zero. A stability claim based on spectral radius does not guarantee that every intermediate state is safe, small or feasible.

If a diagonalization exists, a useful bound is

$$
\|A^k\|_2\le\kappa_2(P)\rho(A)^k.
$$

A large condition number of the eigenvector matrix allows substantial finite-time amplification. When no diagonalization exists, the Schur or Jordan structures give a more appropriate analysis.

### 8.5.5 Fixed-point iterations

Chapter 7 introduced $x^{(k+1)}=Gx^{(k)}+c$. If $x^*$ is a fixed point, the error obeys

$$
e^{(k)}=G^ke^{(0)}.
$$

The convergence theorem shows $\rho(G)<1$ is necessary and sufficient for convergence to the fixed point for every starting vector. It also implies $I-G$ is invertible (since 1 is not an eigenvalue), so the fixed point is unique.

The norm condition $\|G\|<1$ used previously is sufficient but may be conservative. For instance,

$$
G=\begin{bmatrix}0&2\\0&0\end{bmatrix}
$$

has infinity norm 2, but $G^2=0$. Every error is eliminated in at most two steps under the idealized iteration.

### 8.5.6 Discrete versus continuous dynamics

For discrete dynamics $x_{k+1}=Ax_k$, decay is governed by eigenvalue moduli. For continuous dynamics $x'(t)=Ax(t)$, individual eigenmodes evolve as $e^{\lambda t}$, and strictly negative real parts of all eigenvalues imply decay to zero. Calculus and differential equations later in this volume will justify the matrix exponential and this statement.

Do not confuse the discrete criterion $|\lambda|<1$ with the continuous criterion $\operatorname{Re}\lambda<0$. Negative eigenvalues may reverse discrete states each step; in continuous time, a negative real eigenvalue gives exponential decay without sign alternation.

---

## 8.6 The spectral theorem for symmetric matrices

Real symmetric matrices are especially important. They occur in covariance matrices, Gram matrices, curvature approximations, graph Laplacians and energy functions. Unlike arbitrary real matrices, every real symmetric matrix has a complete orthonormal eigenvector basis.

### 8.6.1 Eigenvalues are real

Let $A=A^T$ be real symmetric and suppose $Av=\lambda v$ for a possibly complex nonzero $v$. Then

$$
v^*Av=\lambda v^*v.
$$

Since $A^*=A$, the scalar $v^*Av$ equals its complex conjugate and is real. Also $v^*v>0$. Therefore $\lambda=(v^*Av)/(v^*v)$ is real.

Once $\lambda$ is real, writing $v=u+iw$ yields $Au=\lambda u$ and $Aw=\lambda w$. At least one of $u,w$ is nonzero, so there is a real eigenvector.

### 8.6.2 Eigenvectors for distinct eigenvalues are orthogonal

Suppose $Au=\lambda u$ and $Av=\mu v$. Then

$$
u^TAv=\mu u^Tv,\qquad
u^TAv=(Au)^Tv=\lambda u^Tv.
$$

Subtract:

$$
(\mu-\lambda)u^Tv=0.
$$

If $\mu\ne\lambda$, this forces $u^Tv=0$. The symmetry permits the matrix to move from one side of the inner product to the other.

For repeated eigenvalues, arbitrary eigenvectors within the same eigenspace might not be orthogonal. But an orthonormal basis can be constructed within that subspace by Gram–Schmidt without leaving the eigenspace.

### 8.6.3 The real spectral theorem

**Theorem.** If $A\in\mathbb R^{n\times n}$ is symmetric, then

$$
\boxed{A=Q\Lambda Q^T,}
$$

where $Q$ is real orthogonal and $\Lambda$ is real diagonal.

**Proof.** Choose a real unit eigenvector $q_1$ as established above. Complete it to a real orthonormal basis. The orthogonal complement of $q_1$ is invariant under $A$: if $q_1^Tv=0$, then $q_1^TAv=(Aq_1)^Tv=\lambda_1q_1^Tv=0$.

In the basis consisting of $q_1$ followed by this orthogonal complement, the matrix is block diagonal with first block $\lambda_1$ and a smaller symmetric block. Apply induction to the smaller block to construct an orthonormal eigenbasis there. Together with $q_1$ this gives an orthonormal eigenbasis for all of $\mathbb R^n$. $\square$

The complex Hermitian spectral theorem has the corresponding decomposition $A=Q\Lambda Q^*$ with real diagonal $\Lambda$.

### 8.6.4 Worked spectral decomposition

Let

$$
A=\begin{bmatrix}5&2\\2&5\end{bmatrix}.
$$

The eigenvalues are 7 and 3. Corresponding orthonormal eigenvectors are

$$
q_1=\frac1{\sqrt2}\begin{bmatrix}1\\1\end{bmatrix},\quad
q_2=\frac1{\sqrt2}\begin{bmatrix}1\\-1\end{bmatrix}.
$$

Thus

$$
A=\frac1{\sqrt2}\begin{bmatrix}1&1\\1&-1\end{bmatrix}
\begin{bmatrix}7&0\\0&3\end{bmatrix}
\frac1{\sqrt2}\begin{bmatrix}1&1\\1&-1\end{bmatrix}.
$$

Expanding into rank-one contributions:

$$
A=7q_1q_1^T+3q_2q_2^T.
$$

Each $q_iq_i^T$ is the orthogonal projection onto an eigenvector line. Thus to apply $A$, decompose the input into orthogonal components and scale each by its eigenvalue.

For $x=(2,0)^T$, the components in the eigenbasis are $(\sqrt2,\sqrt2)^T$. After scaling they become $(7\sqrt2,3\sqrt2)^T$, giving the original-coordinate output $(10,4)^T$.

### 8.6.5 Rayleigh quotient

For nonzero real $x$, define the Rayleigh quotient of a symmetric matrix by

$$
R_A(x)=\frac{x^TAx}{x^Tx}.
$$

Write $x=Qz$, where $z=Q^Tx$. Then

$$
R_A(x)=\frac{\sum_i\lambda_iz_i^2}{\sum_i z_i^2}.
$$

This is a weighted average of the eigenvalues, with nonnegative weights $z_i^2/\sum_j z_j^2$ that sum to 1.

Hence

$$
\lambda_{\min}\le R_A(x)\le\lambda_{\max}.
$$

Both limits are attained at their corresponding eigenvectors. In particular,

$$
\boxed{\max_{\|x\|_2=1}x^TAx=\lambda_{\max},\qquad
\min_{\|x\|_2=1}x^TAx=\lambda_{\min}.}
$$

This is already an optimization result. It tells us exactly how to find the maximal and minimal quadratic energy on the unit sphere.

For the preceding $A$, $x=(1,0)^T$ gives quotient 5, while $q_1$ gives 7 and $q_2$ gives 3.

### 8.6.6 Positive definite and semidefinite matrices

A real symmetric matrix $A$ is positive definite (PD) if $x^TAx>0$ for all nonzero $x$, and positive semidefinite (PSD) if $x^TAx\ge0$ for all $x$.

By the spectral theorem,

$$
x^TAx=\sum_i\lambda_i z_i^2.
$$

Therefore:

| Classification of symmetric $A$ | Eigenvalues |
|---|---|
| Positive definite | All strictly positive |
| Positive semidefinite | All nonnegative |
| Negative definite | All strictly negative |
| Negative semidefinite | All nonpositive |
| Indefinite | Both positive and negative eigenvalues |

A PSD matrix can be singular if some eigenvalue is zero. A PD matrix is nonsingular.

For

$$
H=\begin{bmatrix}2&3\\3&2\end{bmatrix},
$$

the eigenvalues are 5 and $-1$. It is indefinite despite both diagonal entries being positive. Evaluating along $(1,-1)^T$ gives $x^THx=-2$.

In later chapters on calculus and optimization, the second-derivative matrix (Hessian) of a sufficiently smooth scalar function will encode local curvature. Spectral signs will help classify minima, maxima and saddle behavior under the relevant hypotheses.

### 8.6.7 Matrix functions

For a symmetric matrix, functions of eigenvalues can be lifted to the matrix:

$$
f(A)=Q\operatorname{diag}(f(\lambda_1),\ldots,f(\lambda_n))Q^T,
$$

provided the scalar function is defined at each eigenvalue. This agrees with ordinary matrix polynomial evaluation by diagonalization.

For PSD $A$, the symmetric PSD square root is

$$
A^{1/2}=Q\operatorname{diag}(\sqrt{\lambda_1},\ldots,\sqrt{\lambda_n})Q^T.
$$

Its square equals $A$. It is the unique PSD square root: any symmetric PSD square root commutes with $A$ because its square is $A$, so it preserves every eigenspace of $A$; within each such eigenspace its eigenvalues must all equal the same nonnegative square root of the corresponding eigenvalue.

The inverse of a PD matrix is positive definite because its eigenvalues are $1/\lambda_i>0$.

For a concrete example, the matrix $\begin{bmatrix}5&4\\4&5\end{bmatrix}$ has eigenvalues 9 and 1, and its PSD square root is $\begin{bmatrix}2&1\\1&2\end{bmatrix}$, as direct squaring confirms.

---

## 8.7 Cholesky decomposition

Chapter 7 showed how LU decomposes a general nonsingular square matrix into triangular factors. When the matrix is symmetric positive definite, we can exploit that structure more directly.

### 8.7.1 Definition

**Cholesky theorem.** Every real symmetric positive definite matrix $A$ has a unique factorization

$$
\boxed{A=LL^T,}
$$

where $L$ is lower triangular with strictly positive diagonal entries.

The upper-triangular convention $A=R^TR$ is equivalent with $R=L^T$. This resembles a square root but $L$ is generally not symmetric and $L^2$ need not equal $A$.

### 8.7.2 Existence by block elimination

Partition $A$ as

$$
A=\begin{bmatrix}a&b^T\\b&C\end{bmatrix}.
$$

As $A$ is positive definite, $a=e_1^TAe_1>0$. Seek a factor

$$
L=\begin{bmatrix}\sqrt a&0\\b/\sqrt a&L_2\end{bmatrix}.
$$

Then

$$
LL^T=\begin{bmatrix}a&b^T\\b&bb^T/a+L_2L_2^T\end{bmatrix}.
$$

Thus we require $L_2L_2^T=C-bb^T/a$, the Schur complement of $a$.

For every nonzero vector $z$ of the trailing dimension, set $x=(-b^Tz/a,z^T)^T$, understood as the concatenation of the scalar and column $z$. Then

$$
x^TAx=z^T(C-bb^T/a)z>0.
$$

So the Schur complement is itself symmetric positive definite. Apply induction until the last scalar pivot. This constructs a lower triangular factor with positive diagonal.

For uniqueness, if $LL^T=MM^T$ and both factors have positive diagonals, then $M^{-1}L$ is lower triangular and orthogonal. An orthogonal triangular matrix must be diagonal with entries of absolute value 1, since its transpose and inverse must agree and have opposite triangular structures. Positive diagonal entries force it to be the identity.

### 8.7.3 Entrywise algorithm

From $a_{ij}=\sum_k\ell_{ik}\ell_{jk}$, we obtain for $j=1,\ldots,n$:

$$
\ell_{jj}=\sqrt{a_{jj}-\sum_{k=1}^{j-1}\ell_{jk}^2},
$$

and, for $i>j$,

$$
\ell_{ij}=\frac{a_{ij}-\sum_{k=1}^{j-1}\ell_{ik}\ell_{jk}}{\ell_{jj}}.
$$

In exact arithmetic every expression under the square root is positive for SPD input. For indefinite or singular input the algorithm may break down. Floating-point rounding can also cause difficulties for a nearly singular positive definite matrix.

### 8.7.4 Worked example

Take

$$
A=\begin{bmatrix}4&2&2\\2&5&3\\2&3&6\end{bmatrix}.
$$

Compute the first column: $\ell_{11}=2$, $\ell_{21}=1$, $\ell_{31}=1$.

The second diagonal is $\ell_{22}=\sqrt{5-1}=2$, with $\ell_{32}=(3-1)/2=1$.

Finally $\ell_{33}=\sqrt{6-1-1}=2$. Therefore

$$
L=\begin{bmatrix}2&0&0\\1&2&0\\1&1&2\end{bmatrix}.
$$

Direct multiplication verifies $LL^T=A$. In fact, this reconstruction with a positive-diagonal nonsingular $L$ proves $A$ is PD, since $x^TAx=\|L^Tx\|^2>0$ for nonzero $x$.

For solving $Ax=b$, solve $Ly=b$ and $L^Tx=y$. If $b=(12,14,20)^T$, forward substitution gives $y=(6,4,5)^T$. Backward substitution proceeds as follows: $2x_3=5$, hence $x_3=5/2$; $2x_2+x_3=4$, hence $x_2=3/4$; $2x_1+x_2+x_3=6$, hence $2x_1=11/4$ and $x_1=11/8$. Multiplication by the original matrix gives $(12,14,20)^T$.

### 8.7.5 Cost and numerical applications

Dense Cholesky factorization costs approximately $n^3/3$ floating-point operations, half the leading work of LU factorization on a general dense square matrix. It need only store one triangular part of the symmetric matrix. No pivoting is needed for theoretical SPD matrices, although numerical diagnostics remain important.

Applications include:

- Solving SPD systems from quadratic optimization and discretizations.
- Evaluating $\log\det A=2\sum_i\log\ell_{ii}$ for SPD $A$ without multiplying potentially very large or small determinants.
- Constructing correlated random vectors: if $z$ is a centered random vector with identity covariance, $Lz$ has covariance $LL^T$ (a topic for Volume III).
- Whitening data or measuring quadratic forms using triangular systems instead of computing inverses.

The symmetric structure also helps hardware implementations reduce redundant arithmetic and memory traffic. Positive definiteness is a mathematical precondition, not simply a performance optimization. Never use Cholesky on an arbitrary symmetric indefinite matrix merely because it appears to have positive diagonal entries.

---

## 8.8 QR decomposition

Unlike a diagonalization or Cholesky factorization, QR applies directly to rectangular matrices. It separates an orthonormal basis for the columns from the coordinates needed to reconstruct the original columns.

### 8.8.1 Definition and derivation from Gram–Schmidt

Let $A\in\mathbb R^{m\times n}$ with $m\ge n$ and linearly independent columns $a_1,\ldots,a_n$. Apply orthogonalization sequentially. Define

$$
w_j=a_j-\sum_{i<j}q_i(q_i^Ta_j),\quad
r_{jj}=\|w_j\|_2,\quad q_j=w_j/r_{jj}.
$$

For $i<j$ let $r_{ij}=q_i^Ta_j$; for $i>j$ set $r_{ij}=0$.

Since the columns are independent, $w_j\ne0$ at each step. Rearrange the equation:

$$
a_j=\sum_{i=1}^jq_i r_{ij}.
$$

Collect these column identities:

$$
\boxed{A=QR,\qquad Q^TQ=I_n,}
$$

where $Q\in\mathbb R^{m\times n}$ has orthonormal columns and $R\in\mathbb R^{n\times n}$ is upper triangular with positive diagonal. This is a reduced or thin QR factorization.

Extending the columns of $Q$ to a full orthonormal basis gives a full QR factorization with square $m\times m$ orthogonal factor and an $m\times n$ upper trapezoidal factor. For rank-deficient matrices QR can also be constructed using orthogonal transformations, though the simple Gram–Schmidt normalization above breaks down when a residual column is zero.

### 8.8.2 Worked rectangular example

Take

$$
A=\begin{bmatrix}1&1\\1&0\\0&1\end{bmatrix}.
$$

The first column is $a_1=(1,1,0)^T$ with norm $\sqrt2$. Thus

$$
q_1=\frac1{\sqrt2}(1,1,0)^T,\qquad r_{11}=\sqrt2.
$$

For the second column $a_2=(1,0,1)^T$,

$$
r_{12}=q_1^Ta_2=\frac1{\sqrt2},
\quad w_2=a_2-r_{12}q_1=(1/2,-1/2,1)^T.
$$

Its norm is $\sqrt{3/2}=\sqrt6/2$. Hence

$$
q_2=\frac1{\sqrt6}(1,-1,2)^T.
$$

The factorization is

$$
Q=\begin{bmatrix}
1/\sqrt2&1/\sqrt6\\
1/\sqrt2&-1/\sqrt6\\
0&2/\sqrt6
\end{bmatrix},\qquad
R=\begin{bmatrix}
\sqrt2&1/\sqrt2\\
0&\sqrt6/2
\end{bmatrix}.
$$

Verify that $Q^TQ=I_2$ and $QR=A$. The projection onto the column space of $A$ is $QQ^T$, not the identity on the three-dimensional ambient space.

### 8.8.3 Least squares using QR

Recall Chapter 7's problem

$$
\min_x\|Ax-b\|_2^2.
$$

With thin QR, decompose $b=QQ^Tb+(I-QQ^T)b$. These terms lie in the column space and its orthogonal complement, respectively. Then

$$
\|Ax-b\|_2^2
=\|Q(Rx-Q^Tb)-(I-QQ^T)b\|_2^2
=\|Rx-Q^Tb\|_2^2+\|(I-QQ^T)b\|_2^2.
$$

The second term is fixed. As $R$ is nonsingular for full-column-rank input, the first term is minimized at zero, so solve

$$
\boxed{Rx=Q^Tb.}
$$

No normal equations and no matrix inverse are required. Orthogonal transformations preserve Euclidean norms. Avoiding explicit $A^TA$ also avoids the squaring of the condition number of the normal equations.

For the matrix above and $b=(3,1,1)^T$,

$$
Q^Tb=\begin{bmatrix}
4/\sqrt2\\4/\sqrt6
\end{bmatrix}.
$$

Back substitution gives $x_2=4/3$, then $x_1=4/3$. The prediction is $(8/3,4/3,4/3)^T$ and the residual is $(1/3,-1/3,-1/3)^T$. Dotting this residual with either column of $A$ gives zero.

### 8.8.4 Gram–Schmidt versus Householder transformations

Classical Gram–Schmidt computes all projections of $a_j$ onto earlier $q_i$ and subtracts their sum. Modified Gram–Schmidt updates a residual sequentially and computes each new projection against the updated residual. These are equivalent in exact arithmetic but behave differently under rounding; modified Gram–Schmidt generally improves orthogonality.

For difficult numerical problems, Householder QR is often preferable. A Householder reflector has the form

$$
H=I-2\frac{vv^T}{v^Tv},\quad v\ne0.
$$

The matrix $P=vv^T/(v^Tv)$ is an orthogonal projection, so $H^TH=(I-2P)^2=I-4P+4P^2=I$. It is symmetric and its own inverse.

Geometrically it reflects a vector across the hyperplane perpendicular to $v$. To zero the entries below the first entry of a nonzero vector $x$, set

$$
\alpha=-\operatorname{sign}(x_1)\|x\|_2,\quad v=x-\alpha e_1,
$$

taking $\operatorname{sign}(0)=1$ here. Then $Hx=\alpha e_1$. Indeed $v^Tx=\|x\|^2-\alpha x_1$ and $v^Tv=2(\|x\|^2-\alpha x_1)$, so $2v(v^Tx)/(v^Tv)=v$. Choosing the opposite sign for $\alpha$ avoids subtracting nearly equal large values in the first component of $v$.

For $x=(3,4)^T$, choose $\alpha=-5$, $v=(8,4)^T$:

$$
H=\begin{bmatrix}-3/5&-4/5\\-4/5&3/5\end{bmatrix},\quad Hx=(-5,0)^T.
$$

Apply such a reflection to the first column of $A$, then work on the trailing submatrix. A sequence of orthogonal reflectors reduces $A$ to triangular form. Reversing the reflections gives the $Q$ factor.

In an implementation, we generally store the reflection vectors and apply their rank-one updates without explicitly constructing each dense reflector. Dense Householder QR for an $m\times n$ matrix ($m\ge n$) costs about $2mn^2-\frac23n^3$ operations to factor, not including explicitly constructing full $Q$.

### 8.8.5 Givens rotations

A Givens rotation is an orthogonal transformation affecting two coordinates. To eliminate the second component of $(a,b)^T$, for nonzero $r=\sqrt{a^2+b^2}$ set $c=a/r$, $s=b/r$. Then

$$
G=\begin{bmatrix}c&s\\-s&c\end{bmatrix},\quad G\begin{bmatrix}a\\b\end{bmatrix}=\begin{bmatrix}r\\0\end{bmatrix}.
$$

Use stable norm calculations (such as a hypot function) in software. Embedded in a larger identity matrix, the rotation can eliminate one selected entry. Givens rotations are useful when a few entries must be updated, such as streaming least squares or certain sparse structured problems.

Householder reflectors operate on entire trailing vectors, while Givens rotations operate on coordinate pairs. The tradeoff depends on structure, update patterns, hardware and numerical requirements.

### 8.8.6 QR with column pivoting

For matrices with dependent or nearly dependent columns, a rank-revealing approach can reorder columns:

$$
AP=QR.
$$

A common strategy chooses at each stage the remaining column whose projected residual has largest norm. If rank is exactly $r$, an ideal echelon-like factor can expose $r$ independent columns followed by zero residuals. In finite precision, a small trailing block suggests possible numerical rank deficiency but must be interpreted relative to matrix scale and error.

SVD is particularly useful when a more explicit assessment of directional magnitudes or a minimum-norm solution is required.

---

## 8.9 Singular value decomposition

Eigenvalues tell us how a square matrix acts on invariant directions. Yet many operators map between spaces of different dimensions. Even for a square nonnormal matrix, eigenvalues may poorly describe how it changes lengths.

The singular value decomposition (SVD) solves both problems. It describes a linear transformation using two orthonormal bases, one for the input and one for the output, with nonnegative scalings between them.

### 8.9.1 The geometric idea

Take a nonzero matrix $A\in\mathbb R^{m\times n}$. Consider all unit input vectors. Their images form the image of a unit sphere, typically an ellipsoid (possibly degenerate, and not necessarily filling the entire ambient output space). We want to find the principal stretch directions and magnitudes.

Note

$$
\|Ax\|_2^2=x^TA^TAx.
$$

The matrix $A^TA$ is symmetric positive semidefinite. By the spectral theorem it has an orthonormal eigenbasis $v_1,\ldots,v_n$ with nonnegative eigenvalues $\mu_i$. Order these eigenvalues nonincreasingly.

Let

$$
\sigma_i=\sqrt{\mu_i}.
$$

For a unit eigenvector $v_i$,

$$
\|Av_i\|_2^2=v_i^T(\mu_i v_i)=\mu_i=\sigma_i^2.
$$

Thus $\sigma_i$ is precisely the length of the image of $v_i$.

### 8.9.2 Deriving the factorization

Let $r$ be the number of positive $\sigma_i$ and set $u_i=Av_i/\sigma_i$ for $i\le r$.

Then

$$
u_i^Tu_j=\frac{v_i^TA^TAv_j}{\sigma_i\sigma_j}
=\frac{\sigma_j^2v_i^Tv_j}{\sigma_i\sigma_j}
=\delta_{ij},
$$

where $\delta_{ij}=1$ if $i=j$, zero otherwise. The vectors $u_i$ therefore form an orthonormal family in $\mathbb R^m$. In particular $r\le m$. For $i>r$, $\|Av_i\|^2=\mu_i=0$, so $Av_i=0$.

Complete the $u_i$ to an orthonormal basis of the output space; call its matrix $U\in\mathbb R^{m\times m}$. Put the $v_i$ into $V\in\mathbb R^{n\times n}$. Let $\Sigma\in\mathbb R^{m\times n}$ be zero except for the singular values on its main diagonal, ordered $\sigma_1\ge\cdots\ge\sigma_p\ge0$, where $p=\min(m,n)$.

The column equations give $AV=U\Sigma$. Consequently

$$
\boxed{A=U\Sigma V^T.}
$$

The orthogonal matrices $U,V$ contain the left and right singular vectors, respectively. The $\sigma_i$ are the singular values. This proves existence of SVD for every real rectangular matrix.

The complex version uses unitary $U,V$ and $V^*$ rather than $V^T$.

### 8.9.3 Three-stage interpretation

~~~text
Input x            Vᵀx               ΣVᵀx                 UΣVᵀx
 R^n     ─────►    R^n      ─────►      R^m      ─────►       R^m
         express in         stretch or            express in
         right basis        discard directions    output coordinates
~~~

The two basis changes may include reflections as well as rotations. The singular value matrix changes the lengths and may remove entire dimensions. Arbitrary linear transformations can therefore always be understood as orthogonal coordinate changes with directional scaling between them.

The nonzero singular vectors satisfy

$$
Av_i=\sigma_i u_i,\qquad A^Tu_i=\sigma_i v_i.
$$

The second equation follows from $A^Tu_i=A^TAv_i/\sigma_i=\sigma_i v_i$. Right and left singular vectors are generally different; neither set is necessarily an eigenbasis of $A$ itself.

### 8.9.4 Worked SVD of a rectangular matrix

Take

$$
A=\begin{bmatrix}1&1\\1&1\\0&0\end{bmatrix}.
$$

Then

$$
A^TA=\begin{bmatrix}2&2\\2&2\end{bmatrix}.
$$

The eigenvalues of $A^TA$ are 4 and 0, with orthonormal right singular vectors

$$
v_1=\frac1{\sqrt2}(1,1)^T,\qquad
v_2=\frac1{\sqrt2}(1,-1)^T.
$$

The singular values are $\sigma_1=2,\sigma_2=0$.

Compute the left singular vector:

$$
u_1=Av_1/2=\frac1{\sqrt2}(1,1,0)^T.
$$

Complete it with $u_2=(1,-1,0)^T/\sqrt2$ and $u_3=(0,0,1)^T$. The decomposition is

$$
A=
\begin{bmatrix}
1/\sqrt2&1/\sqrt2&0\\
1/\sqrt2&-1/\sqrt2&0\\
0&0&1
\end{bmatrix}
\begin{bmatrix}2&0\\0&0\\0&0\end{bmatrix}
\begin{bmatrix}1/\sqrt2&1/\sqrt2\\1/\sqrt2&-1/\sqrt2\end{bmatrix}.
$$

Only the first singular direction survives. For $x=(3,1)^T$, the transformed coordinates are $(2\sqrt2,\sqrt2)^T$. The rectangular diagonal factor sends them to $(4\sqrt2,0,0)^T$, and the final basis change returns $(4,4,0)^T$.

The rank-one representation is simply $A=2u_1v_1^T$.

### 8.9.5 Rank, null space and image

Since orthogonal basis changes are invertible, the rank of $A$ equals the number of positive singular values. The right singular vectors $v_{r+1},\ldots,v_n$ form a basis of $\ker A$, while $u_1,\ldots,u_r$ form a basis of its image.

Thus SVD explicitly identifies all four fundamental subspaces studied in Chapter 6:

| Space | Orthonormal basis |
|---|---|
| Column space | $u_1,\ldots,u_r$ |
| Left null space | $u_{r+1},\ldots,u_m$ |
| Row space | $v_1,\ldots,v_r$ |
| Null space | $v_{r+1},\ldots,v_n$ |

Notice the difference between the number of singular values conventionally listed ($p$) and the number of columns in a full $U$ or $V$. For a wide matrix with $n>m$, there may be right null-space vectors beyond the $p$ diagonal positions.

### 8.9.6 Full, reduced and compact SVD

Full SVD uses square $U$ and $V$. A reduced SVD retains $p$ columns in each factor, so $A=U_p\Sigma_pV_p^T$ with a square $p\times p$ diagonal. The compact SVD retains only the $r$ nonzero singular components:

$$
A=U_r\Sigma_r V_r^T
=\sum_{i=1}^{r}\sigma_i u_i v_i^T.
$$

The compact form uses $r(m+n+1)$ scalar entries if the diagonal is stored as a vector, compared to $mn$ for dense $A$. The reduced or compact forms do not necessarily retain complete bases for both null spaces; use full factors if those are needed.

Singular values are unique, but singular vectors need not be. A simultaneous sign reversal of $u_i$ and $v_i$ leaves their product unchanged. Within a repeated positive singular-value subspace, coordinated orthogonal basis rotations preserve the decomposition. The null-space bases also admit freedom.

### 8.9.7 Spectral and Frobenius norms

For any input $x$,

$$
\|Ax\|_2^2=\sum_{i=1}^p\sigma_i^2(v_i^Tx)^2
\le\sigma_1^2\|x\|_2^2.
$$

Equality holds at $v_1$ when $A\ne0$. Therefore

$$
\boxed{\|A\|_2=\sigma_1.}
$$

The Frobenius norm satisfies

$$
\|A\|_F^2=\operatorname{tr}(A^TA)=\sum_{i=1}^p\sigma_i^2.
$$

For a square nonsingular matrix, the SVD gives

$$
A^{-1}=V\Sigma^{-1}U^T,\qquad
\boxed{\kappa_2(A)=\frac{\sigma_1}{\sigma_n}.}
$$

This proves the condition-number relation introduced in Chapter 7. For a rectangular full-column-rank matrix the ratio $\sigma_1/\sigma_n$ measures the conditioning of recovering input coordinates from reachable observations or performing the pseudoinverse mapping. For full-row-rank wide matrices the analogous ratio uses the smallest listed positive singular value and describes conditioning on the observable input subspace.

Because $A^TA=V\Sigma^T\Sigma V^T$, for full-column-rank $A$,

$$
\kappa_2(A^TA)=\frac{\sigma_1^2}{\sigma_n^2}=\kappa_2(A)^2.
$$

That is precisely why forming normal equations can destroy accuracy in a difficult least-squares problem.

### 8.9.8 Eigenvalues are not singular values

Compare

$$
A=\begin{bmatrix}0&100\\0&0\end{bmatrix}.
$$

Both eigenvalues are zero, because $A$ is nilpotent. Its singular values are 100 and 0, since $A^TA=\operatorname{diag}(0,10000)$. It stretches $e_2$ by a factor of 100 while sending $e_1$ to zero.

Eigenvalues answer questions about the same-space recurrence and invariant directions. Singular values answer questions about amplification, data geometry, invertibility and sensitivity. For a normal matrix, singular values are the magnitudes of its eigenvalues (sorted), but that coincidence does not hold generally.

For real symmetric positive semidefinite matrices singular values agree with their eigenvalues. For symmetric indefinite matrices the negative eigenvalues lose their signs when converted to singular values.

---

## 8.10 Pseudoinverse and minimum-norm solutions

A square invertible matrix has an ordinary inverse. A rectangular or rank-deficient matrix has no two-sided inverse, yet we would like a principled mapping from observation vectors to input estimates.

### 8.10.1 Definition through SVD

Let $A=U\Sigma V^T$ with rank $r$. Define the rectangular matrix $\Sigma^\dagger\in\mathbb R^{n\times m}$ by replacing each positive singular value by its reciprocal and leaving zero entries zero.

The Moore–Penrose pseudoinverse is

$$
\boxed{A^\dagger=V\Sigma^\dagger U^T
=\sum_{i=1}^r\frac1{\sigma_i}v_i u_i^T.}
$$

It exists for every matrix. For a nonsingular square matrix it equals the ordinary inverse.

### 8.10.2 Why this is the minimum-norm least-squares answer

Consider $\min_x\|Ax-b\|_2^2$. Use the SVD coordinates $z=V^Tx$ and $c=U^Tb$. Orthogonal invariance gives

$$
\|Ax-b\|_2^2
=\sum_{i=1}^r(\sigma_i z_i-c_i)^2+\sum_{i=r+1}^m c_i^2.
$$

The second sum cannot be influenced by $x$. The first is minimized by $z_i=c_i/\sigma_i$ for $i\le r$. Coordinates $z_{r+1},\ldots,z_n$ are free.

Among all minimizers, $\|x\|_2^2=\|z\|_2^2$ is smallest when the free coordinates are zero. Thus

$$
x_*=\sum_{i=1}^r\frac{u_i^Tb}{\sigma_i}v_i=A^\dagger b
$$

is the unique minimum-Euclidean-norm least-squares solution.

If the system is consistent, this is the smallest-norm exact solution. If inconsistent, it is the smallest-norm vector among the best approximate solutions. The formula imposes no nonnegativity, integer or other feasibility constraints.

### 8.10.3 Worked rank-deficient example

Use the matrix from Section 8.9.4:

$$
A=\begin{bmatrix}1&1\\1&1\\0&0\end{bmatrix},
\quad b=\begin{bmatrix}3\\1\\2\end{bmatrix}.
$$

The target cannot be reached exactly, because all outputs have equal first two coordinates and zero third coordinate.

The rank-one pseudoinverse is

$$
A^\dagger=\frac12v_1u_1^T
=\frac14\begin{bmatrix}1&1&0\\1&1&0\end{bmatrix}.
$$

Therefore $x_*=A^\dagger b=(1,1)^T$. Its predicted vector is $(2,2,0)^T$, with residual $(1,-1,2)^T$. Check $A^Tr=0$.

Every least-squares minimizer satisfies $x_1+x_2=2$, so the set is $(1+t,1-t)^T$. Its squared norm is $2+2t^2$, minimized exactly at $t=0$. SVD has recovered both the best attainable observation and the minimum-norm input.

### 8.10.4 Projection identities

Multiplying the SVD factors yields

$$
AA^\dagger=U_rU_r^T,\qquad A^\dagger A=V_rV_r^T.
$$

The first matrix projects onto the column space. The second projects onto the row space. They are identities only when their target spaces are the full respective ambient spaces.

The pseudoinverse is characterized uniquely by four equations (the Moore–Penrose conditions):

$$
AA^\dagger A=A,\quad
A^\dagger AA^\dagger=A^\dagger,\quad
(AA^\dagger)^T=AA^\dagger,\quad
(A^\dagger A)^T=A^\dagger A.
$$

These follow by multiplying the SVD expressions and using the projection identities. Uniqueness can be shown by transforming a candidate into SVD coordinates and using the four equations to force the reciprocal diagonal block and zero off-diagonal blocks.

If $A$ has full column rank, $A^\dagger=(A^TA)^{-1}A^T$. If it has full row rank, $A^\dagger=A^T(AA^T)^{-1}$. These are conceptual identities; in practical computation one uses stable factorization or solve routines instead of explicitly forming these inverses.

### 8.10.5 Numerical rank and truncated pseudoinverse

If a positive singular value is very small, multiplying $u_i^Tb$ by $1/\sigma_i$ can amplify measurement noise dramatically.

For exact rank, every positive singular value counts. For numerical rank, choose a threshold $\tau$ relative to the scale of $A$, data precision and purpose. Count singular values larger than $\tau$. A common computational starting point for rounding-dominated data is $\tau=\max(m,n)u_{\mathrm{eps}}\sigma_1$, where $u_{\mathrm{eps}}$ is a machine-precision scale (often the gap between 1 and the next representable number). This is a heuristic, not a universal statistical threshold.

A truncated pseudoinverse ignores directions whose singular values are below the chosen threshold:

$$
A_\tau^\dagger b=\sum_{\sigma_i>\tau}\frac{u_i^Tb}{\sigma_i}v_i.
$$

This can reduce noise amplification at the cost of discarding genuine signal components. It is no longer necessarily the exact pseudoinverse of the original matrix, but is the pseudoinverse of the corresponding truncated matrix.

### 8.10.6 Regularization as a spectral filter

Chapter 7 introduced ridge regularization:

$$
\min_x\|Ax-b\|_2^2+\lambda\|x\|_2^2,\qquad\lambda>0.
$$

In SVD coordinates the first $r$ terms become $(\sigma_i z_i-c_i)^2+\lambda z_i^2$. Completing the square, or solving the one-dimensional normal equation, yields

$$
z_i=\frac{\sigma_i}{\sigma_i^2+\lambda}c_i.
$$

Null-space coordinates minimize $\lambda z_i^2$ at zero. Thus

$$
x_\lambda=\sum_{i=1}^r
\frac{\sigma_i}{\sigma_i^2+\lambda}(u_i^Tb)v_i.
$$

Compare this with amplification $1/\sigma_i$ in the pseudoinverse. Large singular-value directions are approximately inverted; small singular-value directions are smoothly suppressed. The penalty parameter determines a bias–variance or fit–stability tradeoff, developed more fully in the optimization and stochastic volumes.

For instance with $A=\operatorname{diag}(1,0.001)$, $b=(1,0.002)^T$, the unregularized answer is $(1,2)^T$. With $\lambda=10^{-4}$, the regularized answer is approximately $(0.999900,0.019802)^T$. The second coordinate is radically reduced because its associated direction is poorly observed. This illustrates both regularization's stabilizing effect and the danger of choosing its strength blindly.

---

## 8.11 Low-rank approximation and principal component analysis

### 8.11.1 Truncating a matrix

Suppose

$$
A=\sum_{i=1}^r\sigma_i u_i v_i^T,
$$

with singular values in descending order. The rank-$k$ truncation is

$$
A_k=\sum_{i=1}^k\sigma_i u_i v_i^T,\quad 0\le k<r.
$$

The residual matrix has exactly the omitted singular components. Therefore

$$
\|A-A_k\|_2=\sigma_{k+1},\qquad
\|A-A_k\|_F^2=\sum_{i=k+1}^r\sigma_i^2.
$$

These errors are optimal among all approximations of rank at most $k$ (the Eckart–Young–Mirsky theorem for these norms).

For the operator-norm case, here is a proof. Let $B$ have rank at most $k$. Restrict its action to the $(k+1)$-dimensional subspace $S=\operatorname{span}(v_1,\ldots,v_{k+1})$. Since its rank is at most $k$, there is a unit vector $x\in S$ with $Bx=0$ by rank–nullity. Then

$$
\|(A-B)x\|_2=\|Ax\|_2\ge\sigma_{k+1}.
$$

The truncation attains that lower bound.

For the Frobenius case, let $P$ be the orthogonal projection onto the column space of $B$. It has rank at most $k$. Since the output columns of $B$ belong to that space, orthogonal decomposition of each residual column gives $\|A-B\|_F^2\ge\|(I-P)A\|_F^2$. Now

$$
\|PA\|_F^2=\sum_i\sigma_i^2\|Pu_i\|_2^2.
$$

The weights $w_i=\|Pu_i\|^2$ lie in $[0,1]$, and their sum over the full orthonormal basis of output vectors equals $\operatorname{tr}P\le k$. Assigning no more than unit weight to each decreasing $\sigma_i^2$, a total weight of at most $k$ cannot exceed the sum of the first $k$ squared singular values. Therefore

$$
\|(I-P)A\|_F^2=\|A\|_F^2-\|PA\|_F^2
\ge \sum_{i>k}\sigma_i^2.
$$

Again the truncation attains equality. The optimality is relative to the chosen global norm, not to arbitrary application-specific objectives.

### 8.11.2 Storage and arithmetic tradeoffs

A $1000\times800$ dense matrix stores $800{,}000$ scalar entries. A rank-20 approximation stores

$$
1000(20)+20+800(20)=36{,}020
$$

entries in factor form, a nominal storage compression factor of about 22.2, excluding metadata and alignment.

Instead of computing a dense matrix-vector product at cost $O(mn)$, apply $V_k^Tx$ in $O(nk)$, scale in $O(k)$, and apply $U_k$ in $O(mk)$.

The savings depend on the selected rank, actual matrix dimensions, layout and available hardware. Low-rank factors must be computed or learned, and the error might matter much more than the storage saving. A compression ratio alone is not a performance or correctness guarantee.

### 8.11.3 Covariance and principal components

Let $X\in\mathbb R^{N\times d}$ represent $N\ge2$ observations of $d$ features. Row $i$ is an observation; column $j$ is a feature. Center each feature by subtracting its sample mean, giving $X_c$.

The sample covariance matrix is

$$
C=\frac1{N-1}X_c^TX_c.
$$

Its entries measure sample pairwise centered products. It is symmetric PSD since $w^TCw=\|X_cw\|^2/(N-1)\ge0$.

For a unit feature direction $w$, projected data values are $X_cw$. Their sample variance equals $w^TCw$. The direction of maximum variance thus maximizes the Rayleigh quotient and is a unit eigenvector of $C$ associated with its largest eigenvalue.

These orthogonal variance directions are the **principal components**. The second component maximizes variance subject to orthogonality to the first; continuing gives an ordered orthonormal basis.

From $X_c=U\Sigma V^T$,

$$
C=V\frac{\Sigma^T\Sigma}{N-1}V^T.
$$

Hence principal directions are right singular vectors of the centered data and variances are $\sigma_i^2/(N-1)$ (including zeros as necessary). In practice, SVD avoids explicitly forming a potentially ill-conditioned covariance matrix.

### 8.11.4 A numerical PCA example

Suppose the four two-dimensional, already-centered observations are

$$
X_c=\begin{bmatrix}2&2\\-2&-2\\1&-1\\-1&1\end{bmatrix}.
$$

Then

$$
C=\frac13\begin{bmatrix}10&6\\6&10\end{bmatrix}.
$$

Its eigenvalues are $16/3$ and $4/3$. The principal directions are $q_1=(1,1)^T/\sqrt2$ and $q_2=(1,-1)^T/\sqrt2$.

Project onto the first component:

$$
X_cq_1=(2\sqrt2,-2\sqrt2,0,0)^T.
$$

The first component explains the fraction

$$
\frac{16/3}{16/3+4/3}=0.8
$$

of the total sample variance. Reconstruct the centered observations by $(X_cq_1)q_1^T$, which preserves the first two observations and projects the last two to zero. The discarded squared Frobenius error is $4$, matching the second singular value squared.

For noncentered data, add back the mean vector after reconstruction.

### 8.11.5 Modeling caveats

PCA preserves variance, not necessarily predictive information or causal mechanisms. A low-variance sensor might be critical to identifying a rare operating condition. Large-variance directions can also be driven by units and scale; standardized features may be appropriate when units differ, but standardizing changes the optimization criterion.

For time-series observations, centering and scaling should be fitted on training data only and applied to held-out data without using their future observations to calculate parameters. The covariance and principal directions may change under regime shifts. PCA can be one component in a modeling pipeline; it does not replace the need to validate the model against the intended decision objective.

---

## 8.12 How eigenvalues and factorizations are computed

The characteristic polynomial is useful for reasoning about small matrices. Explicitly constructing its coefficients and finding its roots is generally not an appropriate method for numerical eigenvalue computation. The coefficients themselves can be highly sensitive to floating-point errors. Instead, work directly with the matrix and use algorithms that exploit structure.

### 8.12.1 Power iteration

Suppose a diagonalizable real matrix has a unique strictly dominant eigenvalue in magnitude, $|\lambda_1|>|\lambda_2|\ge\cdots$, with $\lambda_1\ne0$. Express the initial vector in the eigenbasis with nonzero coefficient $c_1$:

$$
x_0=\sum_i c_i v_i.
$$

Then

$$
A^kx_0=\lambda_1^k
\left(c_1v_1+\sum_{i>1}c_i(\lambda_i/\lambda_1)^kv_i\right).
$$

Every ratio inside the sum tends to zero as $k$ grows. Thus the direction of the iterates approaches the dominant eigenspace. Normalize after every step to avoid uncontrolled growth or decay:

$$
x_{k+1}=\frac{Ax_k}{\|Ax_k\|_2}.
$$

The sign may alternate when $\lambda_1<0$, but the line approaches the same eigenspace. For a symmetric matrix, estimate the eigenvalue with the Rayleigh quotient $x_k^TAx_k$ for unit $x_k$. A diagnostic is the eigenpair residual $Ax_k-\widehat\lambda_k x_k$.

For $A=\begin{bmatrix}3&1\\1&3\end{bmatrix}$, unnormalized iterations starting from $(1,0)^T$ are:

| $k$ | $A^kx_0$ | Ratio of smaller to larger eigenbasis amplitude |
|---:|---|---:|
| 0 | $(1,0)^T$ | 1 |
| 1 | $(3,1)^T$ | 0.5 |
| 2 | $(10,6)^T$ | 0.25 |
| 3 | $(36,28)^T$ | 0.125 |

Here the eigenvalues are 4 and 2, so the unwanted mode shrinks relative to the dominant one at rate $1/2$ per step.

If the initial vector lies entirely in the other eigenspaces, iteration may never find the dominant eigenvector. If several eigenvalues have equal dominant magnitude, there may be no unique dominant line. If the spectral gap is small, convergence can be very slow. For general nonnormal matrices, conditioning of the eigenvectors also influences the convergence behavior.

Power iteration uses matrix-vector products and can work with sparse or matrix-free operators. It is valuable when only one dominant eigenmode is needed, but is not a complete eigensolver.

### 8.12.2 Inverse iteration and shifts

If $A$ is invertible, its eigenvectors are also eigenvectors of $A^{-1}$, with eigenvalues $1/\lambda_i$. Applying power iteration to the inverse therefore targets an eigenvalue of $A$ with the smallest magnitude, under suitable dominance and starting assumptions.

A shift $\mu$ changes the eigenvalues of $A-\mu I$ to $\lambda_i-\mu$. Inverse iteration on this shifted matrix targets an eigenvalue close to $\mu$ in magnitude:

$$
(A-\mu I)y_k=x_k,\quad x_{k+1}=y_k/\|y_k\|.
$$

Do not explicitly construct the inverse. Factor $A-\mu I$ and reuse the factors for the repeated linear solves. If the shift is exactly an eigenvalue, the shifted matrix is singular. If it is extremely close, the solve may be ill-conditioned. Numerical eigensolver algorithms handle these issues carefully rather than simply choosing an arbitrarily exact shift.

### 8.12.3 QR iteration

Given a square matrix $A_0=A$, repeatedly compute a full QR factorization and reverse the factors:

$$
A_k=Q_kR_k,\quad A_{k+1}=R_kQ_k.
$$

Why does this preserve eigenvalues?

$$
R_kQ_k=Q_k^TA_kQ_k.
$$

Each step is an orthogonal similarity transformation. Under suitable conditions, the unshifted iteration approaches triangular form for real eigenvalues or corresponding block structures for complex pairs. For example, symmetric matrices with suitably separated eigenvalues and appropriate starting coordinates may approach diagonal form.

Real production eigensolvers use substantially more sophisticated variants: reduction to Hessenberg form (or tridiagonal form for symmetric matrices), shifts, deflation, carefully chosen stopping rules and implicit orthogonal transformations. Unshifted QR is not guaranteed to converge rapidly or to a diagonal form for arbitrary input. For example, repeated equal-magnitude eigenvalues can cause stalled or cyclic behavior.

The Schur decomposition is therefore a more suitable general target than computing Jordan form.

### 8.12.4 Numerical diagnostics

For a computed eigenpair $(\widehat\lambda,\widehat v)$ with $\|\widehat v\|=1$, a small residual

$$
\|A\widehat v-\widehat\lambda\widehat v\|
$$

checks the defining equation. In the symmetric case, write $\widehat v$ in the orthonormal eigenbasis; then $\|A\widehat v-\widehat\lambda\widehat v\|_2^2=\sum_i|\lambda_i-\widehat\lambda|^2|q_i^T\widehat v|^2$. At least one eigenvalue is within the residual norm of $\widehat\lambda$. This does not by itself identify which eigenvalue it is or guarantee an accurate eigenvector when eigenvalues cluster.

For a general matrix, eigenvalues can be much more sensitive. Consider

$$
A_\varepsilon=\begin{bmatrix}1&1\\\varepsilon&1\end{bmatrix}.
$$

Its eigenvalues are $1\pm\sqrt{\varepsilon}$ for $\varepsilon\ge0$. Changing the one zero entry of the defective matrix $A_0$ by $10^{-12}$ moves the eigenvalues by $10^{-6}$. This demonstrates why numerical Jordan structure and nearly defective eigenvectors are difficult to infer reliably from rounded data.

For decompositions, verify the reconstruction and structural identities:

| Algorithm | Useful numerical tests |
|---|---|
| Symmetric eigen | $AQ-Q\Lambda\approx0$, $Q^TQ\approx I$ |
| Cholesky | $LL^T\approx A$, triangular factor with positive diagonal |
| QR | $QR\approx A$, $Q^TQ\approx I$, $R$ triangular |
| SVD | $U\Sigma V^T\approx A$, both orthogonality checks, sorted nonnegative singular values |
| Pseudoinverse | Four Moore–Penrose conditions, scaled to the problem |

Use relative error metrics where the reference norm is nonzero, and absolute thresholds for true zero quantities. A single small reconstruction error does not guarantee that every component is well determined. For repeated eigenvalues or singular values, compare invariant subspaces or projectors instead of insisting on identical individual vectors.

---

## 8.13 Case study: workload identifiability and adaptive execution

This synthetic example connects linear algebra to inference runtime analysis. It uses constructed observations and coefficients rather than measurements from Ola-RT or another real runtime.

### 8.13.1 Detect poorly observed workload directions

Suppose normalized deviations in workload composition are $x=(x_p,x_d)^T$, and two normalized telemetry channels measure

$$
b=Ax+e,\qquad
A=\begin{bmatrix}1&1\\1&1.02\end{bmatrix}.
$$

Here $e$ is an observation error. Since the two columns are nearly parallel, the measurements react similarly to different workload types.

The two eigenvalues of $A$ (which happens to be symmetric PD) and therefore its singular values are

$$
\sigma_1=1.01+\sqrt{1.0001}\approx2.01005,\qquad
\sigma_2=1.01-\sqrt{1.0001}\approx0.009950.
$$

Their ratio is approximately 202. The first singular vector is nearly the combined workload direction $(1,1)^T/\sqrt2$; the second is nearly the contrast direction $(1,-1)^T/\sqrt2$.

Let the true workload be $x=(5,3)^T$, so the noiseless observation is $(8,8.06)^T$. Add error $(0,0.02)^T$, producing $(8,8.08)^T$. The exact solution of this perturbed system is $(4,4)^T$: a small measurement discrepancy has hidden a major change in the inferred workload split.

The issue is not necessarily a bad solver. It is that the two channels carry almost the same directional information.

### 8.13.2 Improve the design of the observation matrix

Add a channel measuring the workload contrast $x_p-x_d$ in compatible normalized units:

$$
\widetilde A=\begin{bmatrix}
1&1\\1&1.02\\1&-1
\end{bmatrix}.
$$

Then

$$
\widetilde A^T\widetilde A
=\begin{bmatrix}3&1.02\\1.02&3.0404\end{bmatrix}.
$$

The eigenvalues are approximately $4.0404$ and $2.0000$, so its condition number in the Euclidean norm is about $\sqrt{4.0404/2.0000}\approx1.42$. It now observes both directions much more evenly.

If the new channel measures 2 and the original two report $(8,8.08)^T$, the least-squares estimate using all three is approximately $(5.00495,3.00505)^T$. It is far closer to the original workload split under this particular error realization. A real sensing design would need to assess the noise and cost of the third channel, not merely its coefficient direction.

This suggests a useful design rule: identify the smallest singular directions of a candidate observation matrix and ask what additional observable responds strongly to them.

### 8.13.3 Track the state transition, not just the observations

Separately, suppose a linearized control model predicts deviation dynamics

$$
d_{k+1}=Td_k,\qquad
T=\begin{bmatrix}0.8&1.2\\0&0.6\end{bmatrix}.
$$

The eigenvalues $0.8,0.6$ indicate eventual decay of deviations under a constant transition matrix. However, for $d_0=(0,1)^T$, $d_1=(1.2,0.6)^T$ has norm $\sqrt{1.8}\approx1.342$, larger than the initial norm 1.

In a capacity-constrained runtime, even short-term amplification could cause a constraint violation. Eigenvalues establish a long-horizon conclusion for this fixed linear model; the singular values of $T^k$ quantify worst-case finite-horizon gains over unit deviations. A policy evaluation might inspect $\max_{0\le k\le H}\|T^k\|_2$ for a chosen horizon $H$, alongside explicit workload and feasibility constraints.

If a runtime switches between matrices $T_1,T_2,\ldots$, the state evolves through products in time order. Stability of every individual matrix alone does not guarantee stability of arbitrary products. For example,

$$
T_1=\begin{bmatrix}0&2\\0&0\end{bmatrix},\qquad
T_2=\begin{bmatrix}0&0\\2&0\end{bmatrix}.
$$

Both matrices are nilpotent and have spectral radius zero. But $T_2T_1=\operatorname{diag}(0,4)$, whose repeated application grows the second coordinate. A common contraction bound in a compatible norm, $\|T_i\|\le q<1$ for every permitted transition matrix, would be a sufficient condition for uniform decay under arbitrary switching.

This example links spectral theory to adaptive systems, control and robust policy design. Nonlinear effects, uncertainty, saturation and switching constraints require further analysis beyond this linear model.

---

## 8.14 Computational laboratory — verify spectral and decomposition algorithms

We will implement power iteration, Cholesky and thin Householder QR transparently, then use NumPy as a numerical reference for symmetric eigendecomposition and SVD. NumPy is used here because a robust full numerical SVD or general eigensolver is substantially more complex than the foundational algorithms.

This is educational Python code, not a production solver. It assumes finite real arrays of moderate scale, rejects unsupported dimensions and rank failures, and uses simple tolerances. Production software must also address extreme dynamic range, data types, optimized kernels, numerical-rank assessment and more rigorous stopping criteria.

### 8.14.1 A complete runnable script

Requires Python and NumPy. The factorization conventions match those in the text.

~~~python
import numpy as np


def as_matrix(A):
    A = np.array(A, dtype=float, copy=True)
    if A.ndim != 2 or min(A.shape) == 0:
        raise ValueError("nonempty matrix required")
    if not np.all(np.isfinite(A)):
        raise ValueError("nonfinite input")
    return A


def chol(A):
    """Lower Cholesky factor for symmetric positive definite A."""
    A = as_matrix(A)
    n, m = A.shape
    if n != m or not np.array_equal(A, A.T):
        raise ValueError("requires an exactly symmetric square matrix")
    L = np.zeros_like(A)
    for j in range(n):
        d = A[j, j] - L[j, :j] @ L[j, :j]
        if d <= 0:
            raise ValueError("nonpositive pivot")
        L[j, j] = np.sqrt(d)
        for i in range(j + 1, n):
            L[i, j] = (A[i, j] - L[i, :j] @ L[j, :j]) / L[j, j]
    return L


def thin_qr(A):
    """Unpivoted Householder QR for tall/full-column-rank matrices."""
    R = as_matrix(A)
    m, n = R.shape
    if m < n:
        raise ValueError("requires rows >= columns")
    Q = np.eye(m)
    scale = np.linalg.norm(R, ord="fro")
    tol = max(m, n) * np.finfo(float).eps * scale
    for j in range(n):
        x = R[j:, j].copy()
        nx = np.linalg.norm(x)
        if nx <= tol:
            raise ValueError("zero or numerically small pivot")
        # Opposite sign avoids cancellation in the first component.
        alpha = -np.copysign(nx, x[0])
        v = x.copy()
        v[0] -= alpha
        v /= np.linalg.norm(v)
        # Reflect the trailing columns, without constructing H.
        R[j:, j:] -= 2 * np.outer(v, v @ R[j:, j:])
        R[j+1:, j] = 0.0
        # Accumulate Q = H0 H1 ... in chronological order.
        Q[:, j:] -= 2 * np.outer(Q[:, j:] @ v, v)
    return Q[:, :n], R[:n, :]


def backsub(R, b):
    R = as_matrix(R)
    n, m = R.shape
    b = np.asarray(b, dtype=float)
    if n != m or b.shape != (n,):
        raise ValueError("incompatible shapes")
    x = np.zeros(n)
    for i in range(n-1, -1, -1):
        if R[i, i] == 0:
            raise ValueError("zero diagonal")
        x[i] = (b[i] - R[i, i+1:] @ x[i+1:]) / R[i, i]
    return x


def qr_least_squares(A, b):
    Q, R = thin_qr(A)
    b = np.asarray(b, dtype=float)
    if b.shape != (Q.shape[0],):
        raise ValueError("incompatible right-hand side")
    return backsub(R, Q.T @ b)


def power_iteration(A, x0, tol=1e-12, max_iter=1000):
    """Return eigenvalue, unit vector, iterations, converged flag."""
    A = as_matrix(A)
    n, m = A.shape
    x = np.array(x0, dtype=float, copy=True)
    if (n != m or x.shape != (n,) or not np.all(np.isfinite(x))
            or np.linalg.norm(x) == 0):
        raise ValueError("invalid eigenproblem or initial vector")
    x /= np.linalg.norm(x)
    scale = np.linalg.norm(A, "fro")
    for k in range(max_iter + 1):
        y = A @ x
        lam = float(x @ y)
        # A converged zero eigenpair is possible.
        if np.linalg.norm(y - lam*x) <= tol * scale:
            return lam, x, k, True
        if k == max_iter:
            break
        ny = np.linalg.norm(y)
        if ny == 0:
            return 0.0, x, k, True
        x = y / ny
    return lam, x, max_iter, False


def svd_pinv(A, rtol=None):
    """Truncated pseudoinverse and numerical rank via reduced SVD."""
    A = as_matrix(A)
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    if rtol is None:
        rtol = max(A.shape) * np.finfo(float).eps
    if not np.isfinite(rtol) or rtol < 0:
        raise ValueError("nonnegative finite rtol required")
    cutoff = rtol * s[0]
    keep = s > cutoff
    inv = np.zeros_like(s)
    inv[keep] = 1.0 / s[keep]
    return (Vt.T * inv) @ U.T, int(keep.sum())


def truncate(A, k):
    A = as_matrix(A)
    if not isinstance(k, (int, np.integer)) or not 0 <= k <= min(A.shape):
        raise ValueError("invalid truncation rank")
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    return (U[:, :k] * s[:k]) @ Vt[:k, :]


def assert_close(actual, expected, tol=1e-10):
    np.testing.assert_allclose(actual, expected, rtol=tol, atol=tol)


def tests():
    # Spectral theorem and power iteration.
    S = np.array([[3., 1.], [1., 3.]])
    vals, Q = np.linalg.eigh(S)
    assert_close(vals, [2, 4])
    assert_close(Q.T @ Q, np.eye(2))
    assert_close(S @ Q, Q * vals)
    assert_close((Q * vals) @ Q.T, S)
    lam, v, k, ok = power_iteration(S, [1, 0])
    assert ok and k > 0
    assert_close(lam, 4)
    assert_close(S @ v, lam * v)
    # Negative dominant eigenvalue: direction, not sign, converges.
    lam, v, _, ok = power_iteration(np.diag([-5., 2.]), [1, 1])
    assert ok
    assert_close(lam, -5)

    # Cholesky worked example.
    A = np.array([[4., 2., 2.], [2., 5., 3.], [2., 3., 6.]])
    L = chol(A)
    assert_close(L, [[2, 0, 0], [1, 2, 0], [1, 1, 2]])
    assert_close(L @ L.T, A)
    x = np.linalg.solve(L.T, np.linalg.solve(L, [12, 14, 20]))
    assert_close(x, [11/8, 3/4, 5/2])
    try:
        chol([[1, 2], [2, 1]])
    except ValueError:
        pass
    else:
        raise AssertionError("indefinite matrix should be rejected")

    # Householder thin QR and least squares.
    B = np.array([[1., 1.], [1., 0.], [0., 1.]])
    Q, R = thin_qr(B)
    assert_close(Q.T @ Q, np.eye(2))
    assert_close(Q @ R, B)
    assert_close(R, np.triu(R))
    x = qr_least_squares(B, [3, 1, 1])
    assert_close(x, [4/3, 4/3])
    residual = np.array([3, 1, 1]) - B @ x
    assert_close(B.T @ residual, [0, 0])

    # Rank-deficient SVD and the pseudoinverse.
    C = np.array([[1., 1.], [1., 1.], [0., 0.]])
    U, s, Vt = np.linalg.svd(C, full_matrices=False)
    assert_close(s, [2, 0])
    assert_close((U * s) @ Vt, C)
    assert_close(U.T @ U, np.eye(2))
    assert_close(Vt @ Vt.T, np.eye(2))
    P, rank = svd_pinv(C)
    assert rank == 1
    assert_close(P, [[.25, .25, 0], [.25, .25, 0]])
    assert_close(P @ [3, 1, 2], [1, 1])
    assert_close(C @ P @ C, C)
    assert_close(P @ C @ P, P)
    assert_close((C @ P).T, C @ P)
    assert_close((P @ C).T, P @ C)

    # Low-rank error identities and PCA.
    D = np.diag([5., 2., 1.])
    approx = truncate(D, 1)
    assert_close(np.linalg.norm(D-approx, 2), 2)
    assert_close(np.linalg.norm(D-approx, 'fro')**2, 5)
    X = np.array([[2., 2.], [-2., -2.], [1., -1.], [-1., 1.]])
    Xc = X - X.mean(axis=0)
    _, s, Vt = np.linalg.svd(Xc, full_matrices=False)
    assert_close(s[0]**2 / np.sum(s**2), 0.8)
    assert_close(np.linalg.norm(Xc - truncate(Xc, 1), 'fro')**2, 4)

    # Observation design and transient amplification.
    M = np.array([[1., 1.], [1., 1.02]])
    M3 = np.vstack([M, [1., -1.]])
    assert np.linalg.cond(M) > 200
    assert np.linalg.cond(M3) < 1.5
    assert_close(np.linalg.solve(M, [8, 8.08]), [4, 4])
    obs_fit = qr_least_squares(M3, [8, 8.08, 2])
    assert np.linalg.norm(obs_fit - [5, 3]) < 0.01
    T = np.array([[.8, 1.2], [0., .6]])
    assert max(abs(np.linalg.eigvals(T))) < 1
    assert np.linalg.norm(T @ [0, 1]) > 1

    print("All spectral and decomposition tests passed.")


if __name__ == "__main__":
    tests()
~~~

### 8.14.2 What the implementation is doing

In Cholesky, $L[j,:j]$ contains the previously computed entries of row $j$. Its dot product with itself is the sum of their squares. Subtracting that contribution from the corresponding diagonal of $A$ leaves the square of the next Cholesky diagonal. The algorithm then computes the remaining entries of that column.

The thin QR implementation accumulates $Q$ by applying each reflector on its right. The working matrix $R$ is multiplied by the same reflector on the left. This ensures the invariant $Q R=A$ at every stage (up to rounding). The code explicitly sets the mathematically annihilated entries to zero after each reflection. The full $Q$ is allocated for clarity; optimized libraries often store the reflector vectors and apply them to another matrix or vector on demand instead.

The SVD routine uses a trusted numerical library rather than forming $A^TA$ and taking square roots of its eigenvalues. The latter derivation proves existence but is not the preferred general numerical construction. Forming the Gram matrix squares the condition number and can lose small singular components.

### 8.14.3 What to implement next

1. Implement modified Gram–Schmidt QR independently. Test both reconstruction and $\|Q^TQ-I\|$ on matrices with almost dependent columns. Compare the behavior with Householder QR.
2. Construct symmetric positive definite matrices $BB^T+\delta I$ for $\delta>0$. Verify Cholesky factors against reconstruction and a reference implementation.
3. Implement power iteration using a function that applies $A$ without constructing it explicitly. Test sparse adjacency operators or a diagonal-plus-low-rank operator.
4. Implement shifted inverse iteration with a reused LU factorization from Chapter 7. Report residuals and explain the effect of the shift.
5. Use a rank-$k$ SVD to compress a synthetic matrix of model weights. Measure reconstruction error, operator error, storage and matrix-vector performance independently.
6. Port Cholesky or Householder updates to Rust/C++. Separate scalar reductions from trailing-matrix kernels. Design tests using the Python reference, and examine how data layout and floating-point precision affect the results.
7. Investigate a streaming telemetry dataset with changing feature covariance. Fit principal components on one window and measure reconstruction error on subsequent windows. Do not infer causality solely from correlations.

---

## 8.15 Exercises and mastery checks

Attempt each exercise by hand where practical before verifying with code. Explain not only how you calculated an answer, but why the decomposition or theorem applies. No complete solutions are included, so you can use these problems for active recall.

### A. Eigenvalues and diagonalization

**8.1.** For $A=\begin{bmatrix}2&1\\1&2\end{bmatrix}$, test whether $(1,1)^T$, $(1,-1)^T$ and $(2,1)^T$ are eigenvectors. Identify the corresponding eigenvalues where appropriate.

**8.2.** Given $A=\begin{bmatrix}5&2\\0&-1\end{bmatrix}$, compute the eigenspaces and determine how repeated application acts on each.

**8.3.** Derive the characteristic polynomial of a general $2\times2$ matrix using its trace and determinant. Explain why these two scalar quantities are insufficient in general to determine three eigenvalues.

**8.4.** Calculate the eigenvalues and eigenspaces of $\begin{bmatrix}3&2\\1&4\end{bmatrix}$ and verify the eigen-equations by direct multiplication.

**8.5.** Construct a nonzero square matrix with only zero eigenvalues. Find its kernel and explain why it cannot be invertible.

**8.6.** Prove that eigenvectors corresponding to two distinct eigenvalues are independent, then generalize the reasoning to three distinct eigenvalues.

**8.7.** Find a diagonalization of $\begin{bmatrix}2&1\\0&4\end{bmatrix}$. Calculate its fifth power using the factors.

**8.8.** For $A=\begin{bmatrix}3&1&0\\0&3&0\\0&0&5\end{bmatrix}$, find the algebraic and geometric multiplicities of all eigenvalues. Is the matrix diagonalizable over $\mathbb R$? Justify.

**8.9.** Find two matrices with the same characteristic polynomial that are not similar. Prove their failure of similarity using an invariant.

**8.10.** Prove that if $A=PDP^{-1}$, then $A^k=PD^kP^{-1}$ for all nonnegative integers $k$. What additional assumption is necessary for negative powers?

### B. Complex modes, Schur form and stability

**8.11.** Find the complex eigenvalues of $\begin{bmatrix}0.6&-0.8\\0.8&0.6\end{bmatrix}$. Interpret the modulus and angle geometrically. What happens to the magnitude of a real vector under repeated application?

**8.12.** Give a real two-dimensional matrix whose eigenvalues are nonreal but have magnitude less than one. Describe the resulting behavior of its powers.

**8.13.** Let $J=\begin{bmatrix}3&1\\0&3\end{bmatrix}$. Derive a formula for $J^k$ without diagonalizing it. Explain why an off-diagonal entry contains a factor of $k$.

**8.14.** Explain the difference between diagonalization and Schur decomposition. Why can Schur form exist when an eigenvector basis does not?

**8.15.** Prove $\rho(A)\le\|A\|_2$ for a complex square matrix.

**8.16.** Construct two matrices with spectral radius 1, one with bounded powers and one with unbounded powers. Verify explicitly.

**8.17.** For $A=\begin{bmatrix}0.7&4\\0&0.7\end{bmatrix}$, derive the second-column entries of $A^k$ and calculate the norm of $A^3e_2$. Explain the corresponding transient behavior.

**8.18.** Consider $x^{(k+1)}=Gx^{(k)}+c$ with $G=\begin{bmatrix}0.3&0.4\\0.4&0.3\end{bmatrix}$ and $c=(1,2)^T$. Find the unique fixed point and prove convergence from every initial state.

**8.19.** Construct two stable matrices whose alternating product is unstable. Explain why a bound on each matrix's spectral radius alone fails as a switching-system guarantee.

**8.20.** Suppose $\|T_i\|_2\le0.95$ for every matrix in a finite collection. Prove a decay bound after $k$ arbitrary applications of these matrices and discuss why this condition is stronger than requiring individual spectral radii below one.

### C. Symmetric spectral theory and Cholesky

**8.21.** Find an orthonormal eigenbasis for $\begin{bmatrix}4&-1\\-1&4\end{bmatrix}$ and reconstruct the matrix from its rank-one spectral components.

**8.22.** Prove that eigenvectors of a real symmetric matrix belonging to distinct eigenvalues are perpendicular.

**8.23.** For $A=\begin{bmatrix}4&1\\1&2\end{bmatrix}$, compute the maximum and minimum of $x^TAx$ on the unit circle and give directions attaining them.

**8.24.** Classify each matrix as PD, PSD, negative definite, negative semidefinite or indefinite: $\operatorname{diag}(3,0)$, $\operatorname{diag}(-2,-1)$, $\begin{bmatrix}1&2\\2&1\end{bmatrix}$ and $\begin{bmatrix}2&1\\1&2\end{bmatrix}$.

**8.25.** Let $A=Q\operatorname{diag}(9,4)Q^T$ with orthogonal $Q$. Construct $A^{1/2}$ and $A^{-1}$ using the factors and verify both identities.

**8.26.** Calculate the Cholesky factor of $\begin{bmatrix}9&6\\6&8\end{bmatrix}$ and use it to solve $Ax=(15,14)^T$ via two triangular solves.

**8.27.** Prove that if a square matrix can be expressed as $LL^T$ with an invertible real lower triangular $L$, then it is symmetric positive definite.

**8.28.** Show where the Cholesky recurrence fails for $\begin{bmatrix}2&3\\3&2\end{bmatrix}$. Explain why positive diagonal entries alone are insufficient.

### D. QR and singular values

**8.29.** Compute thin QR using Gram–Schmidt on the columns of $\begin{bmatrix}1&2\\2&1\\2&0\end{bmatrix}$. Verify $QR=A$ and $Q^TQ=I$.

**8.30.** Use your QR factors from 8.29 to solve the least-squares problem with $b=(3,3,1)^T$. Check orthogonality of the residual to the original columns.

**8.31.** Derive a Householder reflector that maps $(4,3)^T$ to $(-5,0)^T$. Verify that its transpose is its inverse.

**8.32.** Construct a Givens rotation that eliminates the second component of $(5,12)^T$. Explain how it differs computationally from a Householder reflector acting on a long vector.

**8.33.** For $A=\begin{bmatrix}3&0\\0&-2\\0&0\end{bmatrix}$, determine the singular values and one full SVD. Explain why singular values are nonnegative even though a diagonal coefficient is negative.

**8.34.** Compute an SVD for $A=\begin{bmatrix}1&2\\2&4\end{bmatrix}$. Identify its rank, image and kernel.

**8.35.** For an arbitrary $m\times n$ matrix use SVD to prove $\|A\|_2=\sigma_1$ and $\|A\|_F^2=\sum_i\sigma_i^2$.

**8.36.** Find the singular values and eigenvalues of $\begin{bmatrix}1&100\\0&1\end{bmatrix}$ (the singular values may be expressed using square roots). Explain why the eigenvalues give a misleading picture of conditioning.

**8.37.** Suppose an observation matrix has singular values 5, 1 and $10^{-4}$. Find its Euclidean condition number if it has full column rank. What is the condition number of its normal equations?

**8.38.** Prove that a square orthogonal matrix has all singular values equal to one. Are its eigenvalues necessarily all one?

### E. Pseudoinverse, approximation and applications

**8.39.** Find the pseudoinverse of $A=[2\ 1]$. Recover the minimum-norm solution of $Ax=5$ and verify it by minimizing the squared norm along the solution line.

**8.40.** For $A=\begin{bmatrix}2&2\\1&1\\0&0\end{bmatrix}$, use an SVD or rank-one representation to determine the minimum-norm least-squares estimate for $b=(3,2,1)^T$.

**8.41.** Prove $AA^\dagger$ is the orthogonal projection onto the column space and $A^\dagger A$ is the orthogonal projection onto the row space.

**8.42.** Use $A=\operatorname{diag}(1,10^{-3})$ and two observations differing only by $10^{-3}$ in the second coordinate. Compare the exact inverse answers. Then compare truncated pseudoinverse solutions using cutoff $10^{-2}$.

**8.43.** Derive the SVD expression for ridge regularization and explain how its spectral filter differs from a hard singular-value cutoff.

**8.44.** If the singular values of a matrix are $(10,5,2,1)$, calculate the optimum spectral-norm error and squared Frobenius error of a rank-two approximation.

**8.45.** A dense weight matrix has dimensions $4096\times4096$. Calculate the scalar storage difference between the full matrix and a rank-64 compact approximation. Compare asymptotic multiplication costs and identify two reasons the wall-clock speedup might differ.

**8.46.** Center the three observations $(1,0),(2,1),(3,2)$, calculate their sample covariance matrix, and identify their principal components and explained-variance ratios.

**8.47.** Give an example in which a low-variance feature is essential to a decision objective. Explain why selecting components solely by variance could harm the resulting model.

**8.48.** Implement power iteration and test it with eigenvalues of equal largest magnitude and with an initial vector orthogonal to the dominant eigenvector. Explain why a small residual alone does not certify that the dominant eigenvalue has been recovered.

**8.49.** Generate tall matrices with progressively more nearly dependent columns. Compute least-squares solutions using normal equations and Householder QR and compare residual, forward error for known noiseless input, and conditioning. Document the precise floating-point type and perturbations used.

**8.50.** Design a telemetry measurement matrix for three workload categories. Create one nearly unobservable contrast direction, use SVD to identify it, then add a measurement to improve observability. Compare conditioning before and after the change. Explain the modeling limitations.

### Mastery interview

**Challenge 1 — Explain.** Why does a square matrix possessing $n$ independent eigenvectors admit diagonalization, while a rectangular matrix always admits an SVD without needing a notion of eigenvectors of the rectangular matrix itself?

Once your explanation is solid, proceed through the following challenges one at a time:

- **Predict:** infer whether a linear recurrence decays from its spectral radius, and separately assess the possibility of transient amplification.
- **Debug:** explain why explicitly forming the normal equations can lose numerical accuracy.
- **Implement:** construct a QR-based least-squares solver and verify its residual orthogonality.
- **Design:** choose a decomposition for a rank-deficient inverse model and justify its treatment of weak singular directions.
- **Teach:** explain the difference between eigenvalues, singular values and conditioning to another engineer.

---

## 8.16 Summary and connection to the next chapter

This chapter examined how matrices reveal their structure through carefully chosen bases.

| Concept | Essential relation |
|---|---|
| Eigenvalue problem | $Av=\lambda v$, $v\ne0$ |
| Characteristic polynomial | $\det(tI-A)$ |
| Diagonalization | $A=PDP^{-1}$ |
| Schur decomposition | $A=QTQ^*$ |
| Spectral radius | $\rho(A)=\max_i|\lambda_i|$ |
| Asymptotic discrete decay | $A^k\to0\iff\rho(A)<1$ |
| Symmetric spectral theorem | $A=Q\Lambda Q^T$ |
| Rayleigh quotient | $x^TAx/(x^Tx)$ |
| Cholesky | $A=LL^T$ for SPD matrices |
| Thin QR | $A=QR$, $Q^TQ=I$ |
| QR least squares | $Rx=Q^Tb$ |
| SVD | $A=U\Sigma V^T$ |
| Induced Euclidean norm | $\|A\|_2=\sigma_1$ |
| Pseudoinverse | $A^\dagger=V\Sigma^\dagger U^T$ |
| Optimal rank-$k$ spectral error | $\sigma_{k+1}$ |
| PCA | Eigenvectors of centered covariance matrix |

The matrix perspective is now substantially complete for our foundational purposes. A matrix represents a linear transformation; a linear solve recovers inputs; a decomposition reveals directions, ranks, sensitivities and computational structure. These tools will recur in calculus, statistics, optimization, dynamical systems, sequential decisions and numerical computation.

In the next chapter we turn to limits, continuity and real analysis. We need precise language to reason about convergence, approximation, errors and existence of solutions, before deriving differentiation, integration and more general mathematical models.

> **Keynote:** When a matrix looks complicated, don't immediately buy a faster accelerator. First ask whether you're using the wrong basis.

### References and further reading

The exposition, numerical examples, exercises and computational laboratory are original. The following sections of the supplied project references were consulted for the numerical-linear-algebra context:

- Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 6, “Operators,” §§6.1–6.4: operator norms, Schur decomposition, spectral radius and convergent matrix powers (printed pp. 82–91).
- Higham, Nicholas J., ed. *The Princeton Companion to Applied Mathematics*. Princeton University Press, 2015. Article IV.10, “Numerical Linear Algebra and Matrix Analysis,” §2, matrix factorizations (printed pp. 264–266): LU, QR, Cholesky, orthogonal transformations and SVD.

