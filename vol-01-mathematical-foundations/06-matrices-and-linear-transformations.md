# Chapter 6 — Matrices and Linear Transformations

> A matrix is not merely a rectangular arrangement of numbers. Given the right interpretation, it is a complete description of a machine that converts one vector into another.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Distinguish a linear transformation from its matrix representation and from a general function.
- Derive matrix-vector and matrix-matrix multiplication from linear combinations and composition.
- Reason about dimensions, matrix structure, transpose, identities, inverse maps and powers.
- Construct the matrix of a linear transformation in arbitrary bases.
- Determine kernels, images, rank, nullity, injectivity and surjectivity.
- Explain how matrices represent geometric operations, resource constraints and transformations of system state.
- Measure the size of linear operators, interpret amplification and quantify information loss.
- Implement and verify elementary matrix computations without depending on a numerical library.

**Prerequisites:** Chapter 5, especially span, linear independence, basis, coordinates, dimension, inner products and vector norms. We work over the real numbers unless specifically stated otherwise. All vector spaces are finite-dimensional unless stated otherwise.

**Boundary of this chapter:** We study what matrices mean and what their algebra tells us about transformations. Chapter 7 develops systematic methods for solving linear systems; Chapter 8 develops eigenvalues and matrix decompositions.

---

## 6.1 Why matrices exist

Suppose a runtime processes two types of requests. In a simplified accounting model, each request of type 1 consumes 2 units of compute and 1 unit of memory. A request of type 2 consumes 3 units of compute and 4 units of memory. Let

$$
x=\begin{bmatrix}x_1\\x_2\end{bmatrix}
$$

describe the numbers of requests of each type. The total resource requirements are

$$
c=2x_1+3x_2,\qquad m=x_1+4x_2.
$$

Both resource requirements depend on the same inputs. Rather than separate the equations, we collect their coefficients:

$$
A=\begin{bmatrix}2&3\\1&4\end{bmatrix},
\qquad
y=Ax=\begin{bmatrix}c\\m\end{bmatrix}.
$$

If $x=(5,2)^T$, then $y=(16,13)^T$. If we double the workload, the model doubles both outputs. If we combine two workloads, the corresponding resource vectors add. These properties characterize the kind of function we will study.

The matrix does not contain the workload or its resource consumption. It contains the rules connecting them. Think of $A$ as the map, $x$ as its input and $Ax$ as its output.

~~~text
Workload space              Resource space
 [ x1 ]    ── A ──►          [ compute ]
 [ x2 ]                      [ memory  ]
~~~

This is a deliberately simplified additive model, not a claim that real inference serving has linear latency or that memory use always scales this way. Interference, batching, cache reuse, fragmentation, and saturation may introduce nonlinearities. The linear model can nevertheless be useful for resource accounting under explicit assumptions.

### 6.1.1 Two interpretations of the same object

A matrix can be a **data table**. For example, a matrix of observed temperatures with rows representing times and columns representing sensors is a data set. Alternatively, it can represent a **linear map** that converts coordinates of an input vector into coordinates of an output vector.

These interpretations are compatible, but they are not interchangeable without specifying the meaning of the rows and columns. Multiplying a table of temperatures by another matrix might produce a useful feature transformation, but only if the corresponding dimensions and units make sense.

A vector of quantities may contain different physical units. Each coefficient in the matrix then carries the unit needed to convert the corresponding input into the output. Bare numerical multiplication cannot check physical compatibility.

### 6.1.2 Notation and shapes

An $m\times n$ matrix over a field $\mathbb F$ is a rectangular array of $m$ rows and $n$ columns, whose entries are elements of $\mathbb F$:

$$
A=(a_{ij})=
\begin{bmatrix}
a_{11}&a_{12}&\cdots&a_{1n}\\
a_{21}&a_{22}&\cdots&a_{2n}\\
\vdots&\vdots&\ddots&\vdots\\
a_{m1}&a_{m2}&\cdots&a_{mn}
\end{bmatrix}.
$$

The first index is the row; the second is the column. Write $A\in\mathbb R^{m\times n}$. A square matrix satisfies $m=n$. A column vector is an $n\times1$ matrix and a row vector is a $1\times n$ matrix.

For

$$
A=\begin{bmatrix}1&-2&4\\0&5&3\end{bmatrix},
$$

we have $m=2$, $n=3$, $a_{12}=-2$, and $a_{23}=3$. Its second column is the vector $(-2,5)^T$.

When interpreted as a map using column vectors,

$$
A:\mathbb R^n\longrightarrow\mathbb R^m.
$$

The number of columns is the input dimension. The number of rows is the output dimension. This rule becomes an indispensable debugging tool.

**Equality.** Matrices $A$ and $B$ are equal if they have the same shape and their corresponding entries are equal. Having the same set of entries is insufficient: their positions matter.

In mathematical writing we usually index from 1. In Python, C++ and Rust we generally index from 0. Thus the mathematical entry $a_{23}$ may be accessed as the program element at row 1, column 2. Neither convention changes the underlying object.

---

## 6.2 The algebra of matrices

### 6.2.1 Addition and scalar multiplication

Two matrices of the same shape can be added entry by entry:

$$
(A+B)_{ij}=a_{ij}+b_{ij}.
$$

For a scalar $\alpha$,

$$
(\alpha A)_{ij}=\alpha a_{ij}.
$$

For example,

$$
\begin{bmatrix}1&2\\3&4\end{bmatrix}
+2\begin{bmatrix}0&-1\\5&2\end{bmatrix}
=\begin{bmatrix}1&0\\13&8\end{bmatrix}.
$$

Addition and scalar multiplication satisfy the vector-space axioms. Consequently $\mathbb R^{m\times n}$ is itself a vector space. A natural basis consists of matrices $E_{ij}$ having a 1 in position $(i,j)$ and zeros everywhere else. Every matrix has the unique expansion

$$
A=\sum_{i=1}^m\sum_{j=1}^n a_{ij}E_{ij}.
$$

Hence $\dim(\mathbb R^{m\times n})=mn$. The space of symmetric $n\times n$ real matrices has smaller dimension, $n(n+1)/2$, because entries below the diagonal duplicate entries above it. This is a useful example of a structured subspace.

### 6.2.2 Transpose

The transpose interchanges rows and columns:

$$
(A^T)_{ij}=a_{ji},\qquad
A\in\mathbb R^{m\times n}\Rightarrow A^T\in\mathbb R^{n\times m}.
$$

For example,

$$
\begin{bmatrix}1&2&3\\4&5&6\end{bmatrix}^T
=\begin{bmatrix}1&4\\2&5\\3&6\end{bmatrix}.
$$

Directly from the definition,

$$
(A^T)^T=A,\qquad
(A+B)^T=A^T+B^T,\qquad
(\alpha A)^T=\alpha A^T.
$$

With complex matrices, the conjugate transpose $A^*$ replaces the real transpose in inner-product calculations. It transposes and conjugates each entry. If $A$ is real, $A^*=A^T$.

Transposition is not inversion. Transposition rearranges entries, whereas inversion reverses a transformation. Later we will identify a special class of matrices for which these operations coincide.

### 6.2.3 The zero and identity matrices

The zero matrix $0_{m\times n}$ has every entry equal to zero. The identity matrix $I_n$ is square and has ones on its main diagonal and zeros elsewhere:

$$
I_3=\begin{bmatrix}1&0&0\\0&1&0\\0&0&1\end{bmatrix}.
$$

The zero matrix represents the map sending every input to the zero output. The identity represents a map leaving every input unchanged.

---

## 6.3 Matrix-vector multiplication: two viewpoints

Let $A\in\mathbb R^{m\times n}$ and $x\in\mathbb R^n$. We define

$$
(Ax)_i=\sum_{j=1}^{n}a_{ij}x_j
$$

for $i=1,\ldots,m$. The result is a vector in $\mathbb R^m$.

### 6.3.1 Row viewpoint

For

$$
A=\begin{bmatrix}1&2&-1\\3&0&4\end{bmatrix},
\qquad x=\begin{bmatrix}2\\5\\1\end{bmatrix},
$$

the output is

$$
Ax=\begin{bmatrix}
1(2)+2(5)-1(1)\\
3(2)+0(5)+4(1)
\end{bmatrix}=\begin{bmatrix}11\\10\end{bmatrix}.
$$

Every row defines a linear measurement of the input. Written with row vectors $r_i^T$, the components are $r_i^Tx$. This is the natural viewpoint when a matrix describes observations, resource limits or a neural network's linear layer.

### 6.3.2 Column viewpoint

Write $A=[a_1\;a_2\;\cdots\;a_n]$, where $a_j\in\mathbb R^m$ is column $j$. The same computation is

$$
Ax=x_1a_1+\cdots+x_na_n.
$$

For our example,

$$
2\begin{bmatrix}1\\3\end{bmatrix}
+5\begin{bmatrix}2\\0\end{bmatrix}
+\begin{bmatrix}-1\\4\end{bmatrix}
=\begin{bmatrix}11\\10\end{bmatrix}.
$$

The column viewpoint tells us something deeper: every output belongs to the span of the columns of $A$. In particular, an output outside that span is impossible, regardless of the input.

### 6.3.3 Why the columns matter

Let $e_j$ denote the $j$th standard basis vector in $\mathbb R^n$. Its only nonzero coordinate is a 1 at position $j$. Then

$$
Ae_j=a_j.
$$

A matrix is therefore determined by what it does to the input basis vectors. To find out how it treats a general input, express the input as a linear combination of basis vectors and combine the corresponding outputs.

This observation will explain both arbitrary-basis matrix representations and rank.

### 6.3.4 The cost of a dense matrix-vector product

For a dense $m\times n$ matrix, direct evaluation requires $mn$ scalar multiplications and $m(n-1)$ additions when each dot product is initialized with its first term (assuming $n\ge1$). A typical accumulator implementation starts at zero and executes $mn$ multiply-accumulate steps. Its asymptotic arithmetic cost is $O(mn)$.

The operations within a row can be parallelized with a reduction tree; different rows can also be evaluated concurrently. On real hardware the amount of data moved, the precision, and layout may dominate the arithmetic cost. A matrix is a mathematical specification, not a requirement that one particular hardware architecture be used.

---

## 6.4 Matrix multiplication is composition

Suppose we first apply $B:\mathbb R^p\to\mathbb R^n$ and then $A:\mathbb R^n\to\mathbb R^m$. The overall operation is $x\mapsto A(Bx)$. Can we represent it using one matrix $C$?

Let $B=(b_{jk})$. The intermediate vector has entries

$$
(Bx)_j=\sum_{k=1}^p b_{jk}x_k.
$$

Substitute into $A(Bx)$:

$$
\begin{aligned}
(A(Bx))_i
&=\sum_{j=1}^n a_{ij}(Bx)_j\\
&=\sum_{j=1}^n a_{ij}\sum_{k=1}^p b_{jk}x_k\\
&=\sum_{k=1}^p\left(\sum_{j=1}^n a_{ij}b_{jk}\right)x_k.
\end{aligned}
$$

Consequently define $C=AB$ by

$$
\boxed{c_{ik}=\sum_{j=1}^n a_{ij}b_{jk}.}
$$

This is the row-column rule, derived rather than memorized. Matrix multiplication represents composition.

~~~text
R^p ─── B ───► R^n ─── A ───► R^m
 │                              ▲
 └────────── AB ────────────────┘
~~~

### 6.4.1 Dimension checks

$$
\underbrace{A}_{m\times n}\;
\underbrace{B}_{n\times p}
=\underbrace{AB}_{m\times p}.
$$

The inner dimensions must agree. The outer dimensions determine the result.

With standard column-vector notation, the rightmost matrix acts first. Read the matrices from right to left when following the input through the computation. Function composition behaves the same way.

### 6.4.2 Worked example: rectangular composition

Let

$$
A=\begin{bmatrix}1&2&0\\-1&3&4\end{bmatrix},\quad
B=\begin{bmatrix}2&1\\0&-1\\3&2\end{bmatrix}.
$$

Their shapes are $2\times3$ and $3\times2$. Compute every entry:

$$
AB=\begin{bmatrix}
1(2)+2(0)+0(3)&1(1)+2(-1)+0(2)\\
-1(2)+3(0)+4(3)&-1(1)+3(-1)+4(2)
\end{bmatrix}
=\begin{bmatrix}2&-1\\10&4\end{bmatrix}.
$$

Now test the composition with $x=(3,-2)^T$:

$$
Bx=\begin{bmatrix}4\\2\\5\end{bmatrix},\quad
A(Bx)=\begin{bmatrix}8\\22\end{bmatrix}
=(AB)x.
$$

This is a useful test, though checking one input alone cannot establish equality of matrices. Checking all standard basis inputs can.

### 6.4.3 Multiplication is not generally commutative

Take

$$
S=\begin{bmatrix}1&2\\0&1\end{bmatrix},\quad
D=\begin{bmatrix}3&0\\0&1\end{bmatrix}.
$$

Then

$$
SD=\begin{bmatrix}3&2\\0&1\end{bmatrix},
\qquad DS=\begin{bmatrix}3&6\\0&1\end{bmatrix}.
$$

The results differ. Shearing after scaling can differ from scaling after shearing. Sometimes $AB$ is defined but $BA$ is not even possible. Even when both products exist, their shapes may differ.

Contrast matrix multiplication with entrywise (Hadamard) multiplication, denoted $A\odot B$. For equal shapes,

$$
(A\odot B)_{ij}=a_{ij}b_{ij}.
$$

This is commutative but is not composition. Software frameworks often distinguish the operations by operator notation. Always check which one your language or library implements.

### 6.4.4 Associativity and distributivity

When dimensions are compatible,

$$
(AB)C=A(BC),\quad A(B+C)=AB+AC,\quad (A+B)C=AC+BC.
$$

**Proof of associativity.** Both products have entries

$$
\sum_j\sum_k a_{ij}b_{jk}c_{k\ell}.
$$

The equality follows by rearranging finite sums. Equivalently, both represent applying three functions in exactly the same order.

Associativity grants freedom to choose parentheses but not to reorder the factors. For instance, if $A$ has shape $1000\times2$, $B$ has shape $2\times1000$, and $C$ has shape $1000\times2$:

| Parenthesization | Scalar multiplications (ordinary algorithm) |
|---|---:|
| $(AB)C$ | $2{,}000{,}000+2{,}000{,}000$ |
| $A(BC)$ | $4{,}000+4{,}000$ |

The mathematical result is identical over exact arithmetic. The computational costs differ by a factor of 500. Under finite-precision arithmetic, the results may also differ slightly because the order of arithmetic affects rounding.

### 6.4.5 Multiplicative identities and transpose

If $A\in\mathbb R^{m\times n}$, then

$$
I_mA=A=AI_n.
$$

For compatible matrices,

$$
(AB)^T=B^TA^T.
$$

Indeed, the $(i,k)$ entry on the left equals $(AB)_{ki}=\sum_j a_{kj}b_{ji}$, and that is also the $(i,k)$ entry of the right side. Notice the reversed order.

For a matrix $A$ and vectors $x,y$ of suitable shape,

$$
\langle Ax,y\rangle=\langle x,A^Ty\rangle.
$$

This follows from $(Ax)^Ty=x^TA^Ty$. The transpose transfers a linear transformation from one side of an inner product to the other. In real Euclidean spaces it represents the adjoint. In arbitrary coordinates or with a nonstandard inner product, the adjoint is not necessarily the ordinary transpose.

### 6.4.6 Matrix powers

For square $A$, define

$$
A^0=I,\qquad A^{k+1}=AA^k.
$$

The map $A^k$ applies the same transformation $k$ times. If a discrete state model is $x_{t+1}=Ax_t$, induction gives $x_t=A^tx_0$. Here the exponent $t$ counts time steps and is not a transpose (which is written $T$).

Take

$$
A=\begin{bmatrix}1&1\\0&1\end{bmatrix}.
$$

Then $A^2=\begin{bmatrix}1&2\\0&1\end{bmatrix}$ and, by induction,

$$
A^k=\begin{bmatrix}1&k\\0&1\end{bmatrix}.
$$

Each step adds the second component to the first and leaves the second unchanged. Thus a repeated shear can create an output whose magnitude grows without bound.

The graph-theoretic connection is another important example. If $A$ is the adjacency matrix of a finite directed graph with $a_{ij}=1$ when there is an arc from vertex $i$ to vertex $j$, then $(A^k)_{ij}$ counts walks of length $k$ from $i$ to $j$. A walk may repeat vertices or edges. The proof is by induction on $k$: multiplying by $A$ appends one possible edge to each previously counted walk. This connects Chapter 4's combinatorics to a purely algebraic calculation.

If only one vector is needed, it is often better to repeatedly apply $A$ instead of constructing $A^k$. If the full power is needed, repeated squaring computes it using $O(\log k)$ matrix products for positive integer $k$; this is not the same as $O(\log k)$ scalar operations.

---

## 6.5 Linear transformations

A function $T:V\to W$ between vector spaces over the same field is **linear** if, for all $u,v\in V$ and all scalars $\alpha,\beta$,

$$
T(\alpha u+\beta v)=\alpha T(u)+\beta T(v).
$$

Equivalently, it preserves vector addition and scalar multiplication separately. This definition applies to arbitrary vector spaces, not merely arrays of numbers.

### 6.5.1 Immediate consequences

Setting $\alpha=\beta=0$ gives $T(0_V)=0_W$. Taking $\alpha=-1$ gives $T(-u)=-T(u)$. Repeated application of the definition establishes

$$
T\left(\sum_{j=1}^n\alpha_jv_j\right)
=\sum_{j=1}^n\alpha_jT(v_j).
$$

This preservation of superposition is the fundamental property of linear maps.

**Theorem.** Every matrix $A\in\mathbb R^{m\times n}$ defines a linear transformation $T_A:\mathbb R^n\to\mathbb R^m$ through $T_A(x)=Ax$.

**Proof.** Using the component formula,

$$
\begin{aligned}
(T_A(\alpha x+\beta y))_i
&=\sum_j a_{ij}(\alpha x_j+\beta y_j)\\
&=\alpha\sum_j a_{ij}x_j+\beta\sum_j a_{ij}y_j\\
&=(\alpha T_A(x)+\beta T_A(y))_i.
\end{aligned}
$$

Every corresponding component is equal. Hence the vectors are equal.

### 6.5.2 Recognizing linear and nonlinear functions

| Function | Linear? | Reason |
|---|---|---|
| $T(x,y)=(2x-y,x+y)$ | Yes | Each output is a fixed linear combination of inputs |
| $T(x,y)=x^2+y$ | No | Squaring breaks scalar homogeneity |
| $T(x)=3x+1$ | No | $T(0)=1$ |
| $T(x,y)=|x|+|y|$ | No | Negating the input need not negate the output |
| $T(x,y,z)=(x,z)$ | Yes | Coordinate selection |
| $T(p)=p(2)$ on polynomials | Yes | Evaluation preserves sums and scalar products |

Checking whether a function sends zero to zero is a quick method for disproving linearity, but is insufficient for proving it. For example, $f(x)=x^2$ sends zero to zero but $f(2x)=4x^2$ instead of $2f(x)$.

A graph that looks like a straight line may describe an affine function rather than a linear map. In linear algebra, $f(x)=mx+b$ is linear only when $b=0$.

### 6.5.3 A non-coordinate example

Let $\mathcal P_2$ be the space of real polynomials of degree at most 2. Define

$$
T:\mathcal P_2\to\mathbb R^2,\qquad
T(p)=(p(0),p(2))^T.
$$

For $p(s)=a+bs+cs^2$,

$$
T(p)=\begin{bmatrix}a\\a+2b+4c\end{bmatrix}.
$$

With the basis $(1,s,s^2)$ for $\mathcal P_2$ and the standard basis for $\mathbb R^2$, the representation is

$$
A=\begin{bmatrix}1&0&0\\1&2&4\end{bmatrix}.
$$

The polynomial is not inherently a three-component column. Its coefficients are coordinates relative to an ordered basis. The matrix describes a function on those coordinates. This distinction becomes important whenever the objects being transformed are functions, signals, distributions or other abstract vectors.

Define another map $D:\mathcal P_2\to\mathcal P_1$ by $D(a+bs+cs^2)=b+2cs$. This is the polynomial differentiation rule; one does not need the analytic definition of a derivative to verify its linearity. In monomial bases it has matrix

$$
[D]=\begin{bmatrix}0&1&0\\0&0&2\end{bmatrix}.
$$

Later, calculus will give differentiation a broader meaning. The algebra already illustrates how a linear operation on functions can become a matrix operation.

### 6.5.4 The space of linear maps

The collection $\mathcal L(V,W)$ of linear maps from $V$ to $W$ is a vector space with operations defined pointwise:

$$
(S+T)(v)=S(v)+T(v),\quad(\alpha T)(v)=\alpha T(v).
$$

If $V$ has dimension $n$ and $W$ dimension $m$, then $\dim\mathcal L(V,W)=mn$. To see why, choose bases for $V$ and $W$. As the next section shows, any $m\times n$ matrix corresponds to exactly one linear map, and this correspondence preserves the vector-space operations.

When $V=W$, the composition of maps in $\mathcal L(V,V)$ produces another map in the same space. This algebraic structure has addition, scalar multiplication, composition and an identity. Matrix algebra is a coordinate realization of that structure.

---

## 6.6 Representing a linear transformation

**Theorem (basis determination).** Let $\mathcal B=(v_1,\ldots,v_n)$ be an ordered basis of $V$. If $w_1,\ldots,w_n\in W$ are arbitrary, there is a unique linear transformation $T:V\to W$ satisfying $T(v_j)=w_j$ for every $j$.

**Proof.** Every $v\in V$ has a unique expansion $v=\sum_j x_jv_j$. Define $T(v)=\sum_j x_jw_j$. Uniqueness of the coordinates makes this definition well-defined. The map is linear because its output coefficients obey addition and scalar multiplication. Any linear map with the specified values on the basis must obey that same formula; therefore it is unique. $\square$

This gives us a constructive way to specify a linear transformation. We need only specify what it does to the basis.

### 6.6.1 Standard-coordinate matrix

For $T:\mathbb R^n\to\mathbb R^m$,

$$
A=[T(e_1)\;T(e_2)\;\cdots\;T(e_n)].
$$

Then $T(x)=Ax$. The $j$th column is the output when the $j$th input coordinate is set to 1 and all others are zero.

Example:

$$
T(x,y,z)=(2x+y-z,\;3x+2z).
$$

Evaluating on the three standard basis vectors produces $(2,3)$, $(1,0)$ and $(-1,2)$. Thus

$$
A=\begin{bmatrix}2&1&-1\\3&0&2\end{bmatrix}.
$$

For $v=(1,4,2)^T$, both the formula and matrix give $(4,7)^T$.

### 6.6.2 Arbitrary domain and codomain bases

Let $\mathcal B=(v_1,\ldots,v_n)$ be a basis of $V$ and $\mathcal C=(w_1,\ldots,w_m)$ a basis of $W$. Write

$$
T(v_j)=\sum_{i=1}^m a_{ij}w_i.
$$

The coefficient matrix $A=(a_{ij})$ is denoted $[T]_{\mathcal C\leftarrow\mathcal B}$. It satisfies

$$
[T(v)]_{\mathcal C}=A[v]_{\mathcal B}.
$$

Here $[v]_{\mathcal B}$ denotes the column of coordinates of $v$ in $\mathcal B$. The matrix maps one coordinate description to another. Without the basis information, the same numeric matrix can describe different abstract transformations.

### 6.6.3 Worked example: polynomial coordinates

Let $\mathcal B=(1,s-1,(s-1)^2)$ for $\mathcal P_2$, let $T$ evaluate at 0 and 2 as in Section 6.5.3, and keep the standard codomain basis.

Compute

$$
T(1)=\begin{bmatrix}1\\1\end{bmatrix},\quad
T(s-1)=\begin{bmatrix}-1\\1\end{bmatrix},\quad
T((s-1)^2)=\begin{bmatrix}1\\1\end{bmatrix}.
$$

Thus

$$
[T]_{\mathrm{std}\leftarrow\mathcal B}=
\begin{bmatrix}1&-1&1\\1&1&1\end{bmatrix}.
$$

The polynomial $1+2(s-1)+3(s-1)^2$ has shifted-basis coordinates $(1,2,3)^T$. The output is $(2,6)^T$. Expanding the polynomial gives $2-4s+3s^2$, and applying the original monomial-basis matrix likewise gives $(2,6)^T$.

The transformation did not change. Only its representation did.

## 6.7 Kernel, image and rank

A transformation may discard some input information. It may also be unable to produce some possible output vectors. Kernel and image describe these two facts precisely.

### 6.7.1 Kernel (null space)

The kernel of $T:V\to W$ is

$$
\ker T=\{v\in V:T(v)=0_W\}.
$$

For $T(x)=Ax$, this becomes

$$
\ker A=\{x\in\mathbb R^n:Ax=0_m\}.
$$

It contains the directions of input space that the transformation cannot distinguish from zero.

**Example.** Let

$$
A=\begin{bmatrix}1&2&-1\\2&4&-2\end{bmatrix}.
$$

Then $Ax=0$ if and only if $x_1+2x_2-x_3=0$. Set $x_2=s$ and $x_3=t$, giving

$$
x=\begin{bmatrix}-2s+t\\s\\t\end{bmatrix}
=s\begin{bmatrix}-2\\1\\0\end{bmatrix}
+t\begin{bmatrix}1\\0\\1\end{bmatrix}.
$$

Both vectors are independent, so the kernel has dimension 2. Any combination of these vectors can be added to a workload without changing its measured output in this model.

**Proof that the kernel is a subspace.** It contains zero. If $u,v\in\ker T$ and $\alpha,\beta$ are scalars, then $T(\alpha u+\beta v)=\alpha T(u)+\beta T(v)=0$. Hence it is closed under linear combinations.

### 6.7.2 Image (range or column space)

The image of $T$ is

$$
\operatorname{im}T=\{T(v):v\in V\}\subseteq W.
$$

For a matrix,

$$
\operatorname{im}A=\operatorname{span}\{a_1,\ldots,a_n\}.
$$

This follows directly from the column formula for $Ax$.

For the previous example, the columns are $(1,2)^T$, $(2,4)^T$, and $(-1,-2)^T$. They all lie on one line. The image is the span of $(1,2)^T$. No input can produce $(1,0)^T$.

**Proof that the image is a subspace.** Suppose $y=T(u)$ and $z=T(v)$. Then $\alpha y+\beta z=T(\alpha u+\beta v)$, so the linear combination belongs to the image. Also $T(0)=0$.

### 6.7.3 Rank and nullity

Define

$$
\operatorname{rank}T=\dim(\operatorname{im}T),
\qquad \operatorname{nullity}T=\dim(\ker T).
$$

Rank is the number of independent output directions that can be produced. Nullity is the number of independent input directions lost. If $A$ is $m\times n$,

$$
0\le \operatorname{rank}A\le\min(m,n).
$$

For our example the rank is 1 and the nullity is 2. Notice that having six entries does not mean the matrix contains six independent directions of information.

### 6.7.4 The rank–nullity theorem

**Theorem.** If $T:V\to W$ is linear and $V$ is finite-dimensional, then

$$
\boxed{\dim V=\operatorname{nullity}T+\operatorname{rank}T.}
$$

**Proof.** Choose a basis $(v_1,\ldots,v_k)$ for the kernel. Extend this basis to a basis $(v_1,\ldots,v_k,v_{k+1},\ldots,v_n)$ of $V$.

We claim that $(T(v_{k+1}),\ldots,T(v_n))$ is a basis of the image.

First consider any $y\in\operatorname{im}T$. There exists $v=\sum_{i=1}^n c_iv_i$ with $y=T(v)$. Then

$$
y=\sum_{i=k+1}^n c_iT(v_i),
$$

since the first $k$ basis vectors belong to the kernel. The proposed vectors therefore span the image.

Next suppose $\sum_{i=k+1}^n c_iT(v_i)=0$. By linearity, $\sum_{i=k+1}^n c_iv_i$ belongs to the kernel. Thus it equals a linear combination of $v_1,\ldots,v_k$. Subtract the two expressions. Independence of the full basis forces every coefficient to be zero. The proposed image basis is independent.

The image therefore has dimension $n-k$. Adding the kernel dimension $k$ gives $n$. $\square$

This theorem gives a conservation law for dimensions. If a map with a 7-dimensional domain loses 3 independent directions, its image has dimension 4. There is no room for an additional independent direction in the output, regardless of the number of rows of its matrix.

### 6.7.5 Injectivity and surjectivity

A linear map is **injective** (one-to-one) when $T(u)=T(v)$ implies $u=v$.

**Criterion.** $T$ is injective if and only if $\ker T=\{0\}$.

*Proof.* If $T$ is injective, $T(v)=T(0)$ implies $v=0$. Conversely, $T(u)=T(v)$ implies $T(u-v)=0$, so a trivial kernel forces $u-v=0$.

A linear map is **surjective** (onto) when every $w\in W$ is an output of some $v\in V$. Equivalently $\operatorname{im}T=W$.

A map is **bijective** when it is both injective and surjective. Using rank–nullity,

| Matrix shape | Injective possible? | Surjective possible? |
|---|---|---|
| $m>n$ (tall) | Yes, rank $n$ | No |
| $m<n$ (wide) | No | Yes, rank $m$ |
| $m=n$ (square) | Yes, rank $n$ | Yes, rank $n$ |

These are possibilities, not guarantees. A tall zero matrix is not injective; a wide zero matrix is not surjective.

### 6.7.6 Four fundamental subspaces

For $A\in\mathbb R^{m\times n}$ there are four important subspaces:

| Subspace | Ambient space | Description |
|---|---|---|
| Column space $\operatorname{im} A$ | $\mathbb R^m$ | Reachable outputs |
| Kernel $\ker A$ | $\mathbb R^n$ | Invisible inputs |
| Row space $\operatorname{im} A^T$ | $\mathbb R^n$ | Span of measurement directions |
| Left kernel $\ker A^T$ | $\mathbb R^m$ | Directions orthogonal to every reachable output |

From the inner-product identity of Section 6.4,

$$
(\operatorname{im}A)^\perp=\ker A^T,\qquad
(\operatorname{im}A^T)^\perp=\ker A.
$$

For example, $y$ belongs to $(\operatorname{im}A)^\perp$ if and only if $y^TAx=0$ for every $x$. This is equivalent to $A^Ty=0$, because a vector orthogonal to every vector in its own space must be zero.

Taking orthogonal complements and using rank–nullity gives

$$
\dim(\operatorname{im}A^T)=n-\dim(\ker A)=\operatorname{rank}A.
$$

This proves equality of column rank and row rank without relying on a particular elimination algorithm.

If the rank is $r$, then the four dimensions are $r$, $n-r$, $r$, and $m-r$, respectively. Moreover,

$$
\mathbb R^n=\operatorname{im}A^T\oplus\ker A,
\qquad
\mathbb R^m=\operatorname{im}A\oplus\ker A^T.
$$

Both sums are orthogonal direct sums. Thus every input can be uniquely broken into an observable part (in the row space) and an invisible part (in the kernel). Every output candidate can be uniquely broken into a reachable part and a perpendicular residual. The second decomposition motivates the least-squares problem developed later.

### 6.7.7 Rank of compositions

Let $A$ and $B$ have compatible shapes. We know that $\operatorname{im}(AB)=A(\operatorname{im}B)$. Therefore it is contained in $\operatorname{im}A$. Its dimension cannot exceed the dimension of $\operatorname{im}B$, either: applying a linear map to a basis yields a spanning set for the transformed space. Hence

$$
\operatorname{rank}(AB)\le
\min(\operatorname{rank}A,\operatorname{rank}B).
$$

A downstream linear map cannot restore independent information lost upstream. A chain of linear layers containing a narrow bottleneck has rank at most that bottleneck's dimension. This is a statement about an entire composition of linear maps; it does not imply that a nonlinear neural network has a single global matrix representation.

---

## 6.8 Invertibility and the meaning of a matrix inverse

An inverse undoes a transformation. If $A:\mathbb R^n\to\mathbb R^n$ is bijective, its inverse $A^{-1}$ satisfies

$$
A^{-1}A=AA^{-1}=I_n.
$$

A matrix possessing such an inverse is called nonsingular or invertible. A square matrix without an inverse is singular.

### 6.8.1 Equivalence theorem

For a square $n\times n$ matrix $A$, the following are equivalent:

1. $A$ is invertible.
2. $\ker A=\{0\}$.
3. The columns of $A$ are linearly independent.
4. The columns of $A$ form a basis of $\mathbb R^n$.
5. $\operatorname{rank}A=n$.
6. For every $b\in\mathbb R^n$, $Ax=b$ has precisely one solution.

To see the connections, a matrix with inverse satisfies $Ax=0\Rightarrow x=A^{-1}0=0$. A zero kernel means that no nontrivial linear combination of columns vanishes. An independent set of $n$ vectors in $\mathbb R^n$ is a basis. Consequently the map is injective and onto, so every $b$ has a unique preimage. Define its inverse by that preimage. The inverse is linear: if $Ax=b$ and $Ay=c$, then $A(\alpha x+\beta y)=\alpha b+\beta c$, and uniqueness identifies the preimage of the latter expression. Thus that inverse has a matrix representation.

### 6.8.2 The two-dimensional inverse formula

For

$$
A=\begin{bmatrix}a&b\\c&d\end{bmatrix},
$$

direct multiplication yields

$$
A\begin{bmatrix}d&-b\\-c&a\end{bmatrix}
=(ad-bc)I_2.
$$

Multiplication in the other order gives the same scalar identity. Therefore if $ad-bc\ne0$,

$$
\boxed{
A^{-1}=\frac{1}{ad-bc}
\begin{bmatrix}d&-b\\-c&a\end{bmatrix}.
}
$$

The scalar $ad-bc$ is the determinant of $A$, denoted $\det A$. When it vanishes, the columns are dependent: if the first column is nonzero, this follows by considering a nonzero entry in it and using $ad=bc$ to establish proportionality; if the first column is zero, dependence is immediate. Thus there is no inverse.

For the resource matrix of Section 6.1,

$$
A=\begin{bmatrix}2&3\\1&4\end{bmatrix},
\quad \det A=8-3=5,
\quad A^{-1}=\frac15\begin{bmatrix}4&-3\\-1&2\end{bmatrix}.
$$

Given exact observed resources $y=(16,13)^T$, recover

$$
x=A^{-1}y=\frac15\begin{bmatrix}64-39\\-16+26\end{bmatrix}
=\begin{bmatrix}5\\2\end{bmatrix}.
$$

We recovered the input of the model. However, if a resource observation lies outside the feasible set $A\mathbb Z_{\ge0}^2$ of this integer workload model, the algebraic inverse may produce a fractional or negative workload. Inversion alone does not enforce domain-specific feasibility.

### 6.8.3 One-sided inverses

Consider

$$
A=\begin{bmatrix}1&0\\0&1\\0&0\end{bmatrix},
\qquad L=\begin{bmatrix}1&0&0\\0&1&0\end{bmatrix}.
$$

We have $LA=I_2$, but

$$
AL=\begin{bmatrix}1&0&0\\0&1&0\\0&0&0\end{bmatrix}\ne I_3.
$$

The map $A$ embeds a plane into three-dimensional space. A left inverse $L$ recovers every original input, but $A$ never produces output points off the plane.

In general, a left inverse implies injectivity: if $Ax=Ay$, multiply by $L$ to obtain $x=y$. A right inverse $R$ with $AR=I_m$ implies surjectivity because $A(Rb)=b$ for any $b\in\mathbb R^m$. Conversely, a finite-dimensional injective map has a left inverse (extend the images of a domain basis to a codomain basis and define the inverse on that basis), and a surjective map has a right inverse (choose a preimage of every codomain basis vector, then extend linearly).

Rectangular matrices cannot have a two-sided inverse unless their dimensions coincide.

### 6.8.4 Inverse of compositions

For compatible invertible square matrices,

$$
(AB)^{-1}=B^{-1}A^{-1}.
$$

Indeed,

$$
(AB)(B^{-1}A^{-1})=A(BB^{-1})A^{-1}=I.
$$

The reverse order is necessary. To undo a sequence of steps, undo the last step first.

### 6.8.5 Determinants: geometric intuition

In two dimensions the determinant is signed area scaling. The unit square has vertices $0,e_1,e_2,e_1+e_2$. Under $A$ it becomes a parallelogram with sides $a_1,a_2$. Its signed area is $a_{11}a_{22}-a_{21}a_{12}$ and ordinary area is the absolute value of this number.

- $|\det A|>1$ expands area.
- $0<|\det A|<1$ contracts area.
- $\det A<0$ reverses orientation.
- $\det A=0$ collapses the plane into a lower-dimensional set.

Higher-dimensional determinants encode signed volume scaling. Their full algebra and efficient computation are addressed alongside elimination. Never confuse determinant magnitude with numerical conditioning: $\det(\varepsilon I_n)=\varepsilon^n$ may be extremely small even though the map equally scales every direction and its relative condition number is 1 when $\varepsilon\ne0$.

**Computational warning.** The matrix inverse is a mathematical concept. When the numerical task is solving $Ax=b$, explicitly constructing $A^{-1}$ is generally unnecessary and can be more expensive than solving directly by factorization. We will develop those algorithms in the next chapter.

---

## 6.9 Geometry expressed through matrices

A useful way to learn a transformation in two dimensions is to draw where it sends $e_1$ and $e_2$. Everything else follows by linearity.

### 6.9.1 Scaling

$$
S=\begin{bmatrix}s_x&0\\0&s_y\end{bmatrix}
$$

sends $(x,y)$ to $(s_xx,s_yy)$. For $s_x=3$ and $s_y=2$, $(1,2)$ becomes $(3,4)$. If either factor is zero, the map loses one or more dimensions. If either factor is negative, that coordinate's orientation reverses.

### 6.9.2 Shearing

$$
H_k=\begin{bmatrix}1&k\\0&1\end{bmatrix}
$$

sends $(x,y)$ to $(x+ky,y)$. Horizontal lines remain horizontal; the first coordinate is displaced by an amount proportional to the second coordinate. The inverse is $H_{-k}$. The determinant is 1, even though lengths and angles may change.

### 6.9.3 Rotation

Take a positive angle $\theta$ measured counterclockwise from the positive first axis. The image of $e_1$ is $(\cos\theta,\sin\theta)^T$, and the image of $e_2$ is $(-\sin\theta,\cos\theta)^T$. Thus the rotation matrix is

$$
R_\theta=\begin{bmatrix}
\cos\theta&-\sin\theta\\
\sin\theta&\cos\theta
\end{bmatrix}.
$$

For $\theta=90^\circ$,

$$
R_{\pi/2}=\begin{bmatrix}0&-1\\1&0\end{bmatrix}
$$

and $R_{\pi/2}(3,1)^T=(-1,3)^T$. The squared norm remains 10.

Geometrically, applying rotations by $\phi$ and then by $\theta$ gives a rotation by $\theta+\phi$. Multiplying the corresponding matrices yields the same conclusion by the trigonometric addition identities.

### 6.9.4 Reflection

Reflection in the horizontal axis sends $(x,y)$ to $(x,-y)$, giving

$$
F=\begin{bmatrix}1&0\\0&-1\end{bmatrix}.
$$

Reflection in the line $y=x$ sends $(x,y)$ to $(y,x)$, giving

$$
G=\begin{bmatrix}0&1\\1&0\end{bmatrix}.
$$

Each reflection is its own inverse: $F^2=G^2=I$. Both have determinant $-1$ and preserve Euclidean lengths.

### 6.9.5 Orthogonal projection onto a line

Let $u$ be a nonzero vector. To find the orthogonal projection of $x$ onto $\operatorname{span}\{u\}$, write the desired point as $p=\alpha u$ and require the residual $x-p$ to be perpendicular to $u$:

$$
u^T(x-\alpha u)=0.
$$

Solving gives $\alpha=u^Tx/(u^Tu)$. Therefore

$$
p=\frac{uu^T}{u^Tu}x,\qquad
P=\frac{uu^T}{u^Tu}.
$$

For $u=(1,2)^T$,

$$
P=\frac15\begin{bmatrix}1&2\\2&4\end{bmatrix}.
$$

Given $x=(4,1)^T$, the projection is $(6/5,12/5)^T$. The residual is $(14/5,-7/5)^T$, and its dot product with $u$ is $14/5-14/5=0$.

This projection satisfies $P^2=P$ (idempotence) and $P^T=P$ (symmetry). Repeating the projection has no further effect because the output already lies on the target line. Its rank is 1 and its kernel is the perpendicular line. Unlike rotations and nonzero scalings, it cannot be inverted on the whole plane.

More generally, let $Q$ have orthonormal columns spanning a subspace $U$. Then $Q^TQ=I$ and $P=QQ^T$ projects orthogonally onto $U$. The vector $Q^Tx$ contains the inner products of $x$ with the orthonormal basis vectors, and $QQ^Tx$ reconstructs the component in $U$.

### 6.9.6 Orthogonal matrices

A square real matrix $Q$ is orthogonal if

$$
Q^TQ=I.
$$

Its columns form an orthonormal basis. Since it is square this implies also $QQ^T=I$, and consequently $Q^{-1}=Q^T$.

For arbitrary vectors $x,y$,

$$
(Qx)^T(Qy)=x^TQ^TQy=x^Ty.
$$

Thus orthogonal matrices preserve inner products, lengths, distances and angles (for nonzero vectors where angles are defined). Conversely, a square real matrix that preserves inner products has $Q^TQ=I$, as can be seen by evaluating on every pair of standard basis vectors.

A rectangular matrix with orthonormal columns also preserves lengths and inner products, but its transpose is only a left inverse. Do not assume that $QQ^T$ is the identity on a larger ambient space.

### 6.9.7 Affine transformations and homogeneous coordinates

Translation by $b\ne0$ is not linear: $T(x)=x+b$ sends zero to $b$. More generally,

$$
f(x)=Ax+b
$$

is affine. In computer graphics and robotics a useful representation is

$$
\begin{bmatrix}y\\1\end{bmatrix}
=\begin{bmatrix}A&b\\0^T&1\end{bmatrix}
\begin{bmatrix}x\\1\end{bmatrix}.
$$

This represents the affine operation using a linear map on an augmented coordinate space. The augmented vectors with final coordinate 1 do not form a vector subspace; it is the extended matrix map that is linear.

For instance, rotate $(2,1)$ by $90^\circ$ and then translate by $(4,3)$. The augmented matrix is

$$
\begin{bmatrix}0&-1&4\\1&0&3\\0&0&1\end{bmatrix}.
$$

Multiplication by $(2,1,1)^T$ gives $(3,5,1)^T$, as expected.

---

## 6.10 Change of basis

We now distinguish transforming a vector from changing the coordinates used to describe it.

Imagine a physical velocity vector described by north-east coordinates. Rotating the coordinate axes changes its components, not the actual physical velocity. If we instead rotate the velocity itself, we have transformed the underlying vector. These are different operations.

### 6.10.1 Coordinate matrices

Let $\mathcal B=(v_1,\ldots,v_n)$ be a basis of $\mathbb R^n$. Define

$$
P=[v_1\;\cdots\;v_n].
$$

The matrix $P$ maps $\mathcal B$-coordinates into standard coordinates:

$$
x=P[x]_{\mathcal B},\qquad [x]_{\mathcal B}=P^{-1}x.
$$

This direction is worth remembering: the columns of $P$ are the new basis vectors described in standard coordinates. Therefore $P$ takes a list of new-basis coefficients and reconstructs the standard-coordinate vector.

### 6.10.2 Worked coordinate conversion

Let $v_1=(1,1)^T$, $v_2=(1,-1)^T$. Then

$$
P=\begin{bmatrix}1&1\\1&-1\end{bmatrix},
\qquad
P^{-1}=\frac12\begin{bmatrix}1&1\\1&-1\end{bmatrix}.
$$

For $x=(5,1)^T$,

$$
[x]_{\mathcal B}=P^{-1}x=\begin{bmatrix}3\\2\end{bmatrix}.
$$

Indeed, $3v_1+2v_2=(5,1)^T$. Although $P$ has orthogonal columns, they are not unit vectors; consequently $P^{-1}$ is not $P^T$.

To convert from basis $\mathcal B$ to another basis $\mathcal D$ with basis matrix $R$, the conversion is $R^{-1}P$. First reconstruct the vector in standard coordinates, then convert to $\mathcal D$.

### 6.10.3 Transforming a matrix representation

Let $A$ represent a map $T:\mathbb R^n\to\mathbb R^m$ in standard coordinates. Let $P$ contain a new domain basis and $Q$ contain a new codomain basis. Let $\xi=[x]_{\mathcal B}$ and $\eta=[T(x)]_{\mathcal C}$. Then

$$
x=P\xi,\quad y=Ax=AP\xi,\quad y=Q\eta.
$$

Combining these equations produces

$$
\boxed{\eta=Q^{-1}AP\xi.}
$$

Therefore the representation in the new bases is

$$
[T]_{\mathcal C\leftarrow\mathcal B}=Q^{-1}AP.
$$

~~~text
input B-coords      input standard       output standard      output C-coords
     ξ       ── P ──►      x       ── A ──►      y       ── Q⁻¹ ──►      η
     └──────────────────────── Q⁻¹ A P ──────────────────────────────►┘
~~~

Check the dimensions: $P$ is $n\times n$, $A$ is $m\times n$, and $Q^{-1}$ is $m\times m$. The result has the same shape as $A$.

### 6.10.4 Similarity: one space, one new basis

When $T:V\to V$ and the same basis change $P$ is used for the input and output, the new matrix is

$$
B=P^{-1}AP.
$$

Matrices related in this way are called similar. They represent the same abstract linear operator in different bases.

Let

$$
A=\begin{bmatrix}3&1\\1&3\end{bmatrix},\qquad
P=\begin{bmatrix}1&1\\1&-1\end{bmatrix}.
$$

Compute

$$
AP=\begin{bmatrix}4&2\\4&-2\end{bmatrix}
$$

and therefore

$$
P^{-1}AP=\begin{bmatrix}4&0\\0&2\end{bmatrix}=B.
$$

Check with $x=(5,1)^T$ and $\xi=(3,2)^T$. In standard coordinates,

$$
Ax=(16,8)^T.
$$

In the new coordinates, $B\xi=(12,4)^T$. Convert back: $P(12,4)^T=(16,8)^T$. The simpler diagonal matrix performs the identical abstract operation using better-adapted coordinates.

Chapter 8 will explain when this kind of diagonalization is possible. Not every square matrix admits an eigenvector basis over the reals, or even over the complex numbers.

### 6.10.5 A rectangular example with different bases

Let $T:\mathbb R^2\to\mathbb R^3$ have standard matrix

$$
A=\begin{bmatrix}1&2\\0&1\\1&0\end{bmatrix}.
$$

Choose input basis $(1,1)^T,(0,1)^T$ and output basis $(1,0,1)^T,(0,1,0)^T,(0,0,1)^T$. Then

$$
P=\begin{bmatrix}1&0\\1&1\end{bmatrix},\quad
Q=\begin{bmatrix}1&0&0\\0&1&0\\1&0&1\end{bmatrix},
\quad Q^{-1}=\begin{bmatrix}1&0&0\\0&1&0\\-1&0&1\end{bmatrix}.
$$

Now

$$
AP=\begin{bmatrix}3&2\\1&1\\1&0\end{bmatrix},
\quad
Q^{-1}AP=\begin{bmatrix}3&2\\1&1\\-2&-2\end{bmatrix}.
$$

With new input coordinates $\xi=(2,3)^T$, the original input is $P\xi=(2,5)^T$. The output in standard coordinates is $(12,5,2)^T$. In the new output basis, the transformed matrix gives $(12,5,-10)^T$. Multiplying this by $Q$ yields the same standard output.

### 6.10.6 What stays invariant?

Changing bases with invertible matrices does not change rank. For example, $AP$ has the same image as $A$ because $P$ is surjective, and $Q^{-1}$ maps that image bijectively to another subspace of the same dimension. Rank–nullity then shows that nullity is also unchanged.

Under similarity, the trace (sum of diagonal entries) is invariant. For compatible $m\times n$ and $n\times m$ matrices,

$$
\operatorname{tr}(AB)=\sum_{i=1}^m\sum_{j=1}^n a_{ij}b_{ji}
=\operatorname{tr}(BA).
$$

Thus

$$
\operatorname{tr}(P^{-1}AP)=\operatorname{tr}(APP^{-1})=\operatorname{tr}(A).
$$

The determinant of a square operator and its eigenvalues are also similarity invariants; we will develop the corresponding theory later. These invariances make sense: the operator itself has not changed.

The entries, sparsity pattern and symmetry of a matrix need not be preserved by arbitrary basis changes. Even a Euclidean length calculated directly from coordinates can change if the new basis is not orthonormal.

---

## 6.11 Matrix structure: mathematics that saves computation

Knowing a matrix's structure can change how we store it, analyze it and implement its action. Many matrices used in scientific computing are not arbitrary dense arrays.

### 6.11.1 Diagonal and triangular matrices

A diagonal matrix has zero entries whenever $i\ne j$:

$$
D=\operatorname{diag}(d_1,\ldots,d_n).
$$

Then $(Dx)_i=d_ix_i$. A diagonal matrix needs just $n$ stored values and $n$ multiplications to apply. It is invertible precisely when all diagonal entries are nonzero; its inverse is $\operatorname{diag}(1/d_1,\ldots,1/d_n)$.

An upper triangular matrix has $a_{ij}=0$ for $i>j$, whereas a lower triangular matrix has $a_{ij}=0$ for $i<j$. For example,

$$
U=\begin{bmatrix}2&4&3\\0&1&5\\0&0&2\end{bmatrix}.
$$

An equation $Ux=b$ can be solved starting with its last row and working upward, because each new equation involves one unknown plus previously determined values when all diagonal entries are nonzero. This is the basis of back substitution (Chapter 7). Multiplying two upper triangular matrices preserves upper triangularity: for $i>j$, every term $a_{ik}b_{kj}$ vanishes because a nonzero term would require $i\le k\le j$.

### 6.11.2 Symmetric and skew-symmetric matrices

A real square matrix $S$ is symmetric if $S=S^T$. A real square matrix $K$ is skew-symmetric if $K=-K^T$. All diagonal elements of a skew-symmetric real matrix vanish.

Every real square matrix has a unique decomposition

$$
A=S+K,\qquad S=\frac{A+A^T}{2},\quad K=\frac{A-A^T}{2}.
$$

Transpose these expressions to verify their respective properties. Uniqueness follows because if $S_1+K_1=S_2+K_2$, their differences form a matrix simultaneously symmetric and skew-symmetric, which must be zero over the real numbers.

For any real vector $x$, $x^TKx$ is a scalar equal to its transpose. Since $K^T=-K$,

$$
x^TKx=-x^TKx\Rightarrow x^TKx=0.
$$

Consequently $x^TAx=x^TSx$. Only the symmetric part contributes to a real quadratic form.

A symmetric matrix is not necessarily orthogonal, invertible, or positive definite. These are separate properties.

### 6.11.3 Gram matrices and positivity

Given $A\in\mathbb R^{m\times n}$, the **Gram matrix** $G=A^TA$ consists of inner products between the columns of $A$: $g_{ij}=a_i^Ta_j$.

It satisfies

$$
G^T=G,\qquad x^TGx=(Ax)^T(Ax)=\|Ax\|_2^2\ge0.
$$

A symmetric matrix with $x^TGx\ge0$ for every real $x$ is called positive semidefinite (PSD). If the inequality is strict for every nonzero $x$, the matrix is positive definite (PD).

Since $x^TA^TAx=\|Ax\|_2^2$, $A^TA$ is positive definite exactly when $A$ has independent columns (a trivial kernel).

Take

$$
A=\begin{bmatrix}1&2\\2&1\\0&1\end{bmatrix}.
$$

Then

$$
G=\begin{bmatrix}5&4\\4&6\end{bmatrix}.
$$

For $x=(2,-1)^T$, $Ax=(0,3,-1)^T$ and $\|Ax\|_2^2=10$. The quadratic form gives $5(4)+8(2)(-1)+6(1)=10$.

This structure underlies covariance matrices, least squares, energy models and quadratic optimization. A deeper treatment of positive definiteness and its computational consequences belongs with matrix decompositions and optimization.

### 6.11.4 Permutation matrices

A permutation matrix $P$ is obtained by permuting the rows of the identity matrix. Every row and every column has exactly one entry equal to 1. All other entries are zero. For example,

$$
P=\begin{bmatrix}0&0&1\\1&0&0\\0&1&0\end{bmatrix}
$$

maps $(x_1,x_2,x_3)^T$ to $(x_3,x_1,x_2)^T$. The columns form an orthonormal basis, so $P^{-1}=P^T$. Left multiplication permutes rows of a matrix; right multiplication permutes columns, according to the positions of the ones.

Permutation matrices appear in reordering equations, graph algorithms and scheduling. In code it is ordinarily more economical to store the permutation as a vector of indices rather than an explicit dense matrix.

### 6.11.5 Block matrices

Partitioning rows and columns into groups lets us write

$$
A=\begin{bmatrix}A_{11}&A_{12}\\A_{21}&A_{22}\end{bmatrix},\qquad
x=\begin{bmatrix}x_1\\x_2\end{bmatrix}.
$$

Provided block dimensions agree,

$$
Ax=\begin{bmatrix}A_{11}x_1+A_{12}x_2\\A_{21}x_1+A_{22}x_2\end{bmatrix}.
$$

The same row-column rule applies to block multiplication, but each term is itself a matrix product, whose order matters.

When $A_{12}=A_{21}=0$, the two block subsystems act independently. If both diagonal blocks are invertible, so is the block-diagonal matrix and its inverse has the block inverses on its diagonal. This is a simple model of a distributed computation: independent subsystems can be handled independently, while off-diagonal blocks represent interactions.

### 6.11.6 Sparse and matrix-free operators

A sparse matrix contains relatively few nonzero entries compared with its dimensions. The adjective is contextual, not an exact mathematical threshold. If a matrix has $k$ nonzero entries, applying it to a vector can require only $O(k+m)$ work with a suitable sparse representation (including initialization of $m$ outputs), rather than $O(mn)$.

An adjacent-difference operator demonstrates another possibility:

$$
D=\begin{bmatrix}
-1&1&0&0&0\\
0&-1&1&0&0\\
0&0&-1&1&0\\
0&0&0&-1&1
\end{bmatrix}.
$$

It sends $(x_1,\ldots,x_5)^T$ to $(x_2-x_1,\ldots,x_5-x_4)^T$. We can calculate this directly using a loop of four subtractions, with no stored matrix. For length $n$, the corresponding operator has rank $n-1$ and kernel consisting of constant vectors. This is immediate from the condition $x_{i+1}=x_i$ for every $i$ and rank–nullity.

A matrix-free operator represents $x\mapsto Ax$ as a function, often exploiting a known pattern. In large-scale optimization, the cost of constructing an explicit matrix can make the matrix-free approach essential.

### 6.11.7 Storage is not mathematics

A dense matrix may be stored in row-major order, column-major order, or tiles. For a row-major contiguous array with $n$ columns, zero-based element $(i,j)$ has linear offset $in+j$. In column-major order with $m$ rows, the offset is $jm+i$.

A transposed view may reuse the underlying storage by exchanging dimensions and strides rather than physically moving every entry. Such a view is mathematical transposition, but its performance depends on access patterns.

For an ordinary dense $m\times n$ by $n\times p$ product, the algorithm uses $mnp$ multiplications and $mp(n-1)$ additions if each sum starts from its first term. Blocking typically improves locality by reusing chunks of data. A systolic array can spatially distribute multiply-accumulate operations. GPUs can assign tiles and reductions to parallel threads. Those implementation choices do not change the algebra, although floating-point evaluation order can change rounding errors.

---

## 6.12 How large is a matrix?

Chapter 5 introduced vector norms. An analogous question for operators is: how strongly can a linear map amplify its inputs? Merely reading the largest entry may give a poor answer because many entries can contribute to the same output.

### 6.12.1 Induced operator norms

Let compatible norms on input and output space be denoted $\|\cdot\|_V$ and $\|\cdot\|_W$. Define

$$
\|A\|_{V\to W}=\sup_{x\ne0}\frac{\|Ax\|_W}{\|x\|_V}.
$$

The supremum is the least upper bound. This ratio is unchanged by nonzero scalar multiplication of $x$, so we can equivalently take the supremum over vectors of norm 1.

In finite-dimensional real vector spaces with the usual norms, this supremum is finite and attained. The later analysis chapters will supply the compactness and continuity arguments needed to prove attainment in general. For now the explicit formulas below provide direct proofs for two important cases.

By definition,

$$
\|Ax\|_W\le\|A\|_{V\to W}\|x\|_V.
$$

If $A$ and $B$ compose with compatible norms on the intermediate space, then

$$
\|AB\|\le\|A\|\|B\|
$$

because $\|ABx\|\le\|A\|\|Bx\|\le\|A\|\|B\|\|x\|$ for every $x$. This is submultiplicativity. It allows amplification bounds to be propagated through composed systems.

The operator norm obeys positivity, homogeneity and the triangle inequality. For the last property,

$$
\|(A+B)x\|\le\|Ax\|+\|Bx\|
\le(\|A\|+\|B\|)\|x\|.
$$

Take the supremum over unit inputs. Also $\|A\|=0$ only when $Ax=0$ for every $x$, i.e. when $A=0$.

### 6.12.2 Induced infinity norm

The vector infinity norm is $\|x\|_\infty=\max_j|x_j|$. For each output component,

$$
|(Ax)_i|\le\sum_j |a_{ij}||x_j|
\le\left(\sum_j|a_{ij}|\right)\|x\|_\infty.
$$

Taking the largest output component yields

$$
\boxed{\|A\|_\infty=\max_i\sum_j|a_{ij}|.}
$$

To prove equality rather than merely an upper bound, choose a row $k$ with maximal absolute row sum. Set $x_j=1$ when $a_{kj}\ge0$ and $x_j=-1$ otherwise. Then $\|x\|_\infty=1$ and $(Ax)_k=\sum_j|a_{kj}|$.

For

$$
A=\begin{bmatrix}1&-2\\3&4\end{bmatrix},
$$

the row sums are 3 and 7, so $\|A\|_\infty=7$. The input $(1,1)^T$ attains that amplification.

### 6.12.3 Induced one norm

The vector one norm is $\|x\|_1=\sum_j|x_j|$. Then

$$
\begin{aligned}
\|Ax\|_1
&=\sum_i\left|\sum_j a_{ij}x_j\right|\\
&\le\sum_j\left(\sum_i|a_{ij}|\right)|x_j|\\
&\le\left(\max_j\sum_i|a_{ij}|\right)\|x\|_1.
\end{aligned}
$$

Choosing the standard basis vector corresponding to a largest absolute column sum attains equality. Hence

$$
\boxed{\|A\|_1=\max_j\sum_i|a_{ij}|.}
$$

For the previous matrix the column sums are 4 and 6, giving $\|A\|_1=6$. The input $e_2$ attains this ratio.

The difference between the two matrix norms reflects the difference between the two underlying definitions of vector size.

### 6.12.4 Frobenius norm

Another commonly used norm is

$$
\|A\|_F=\sqrt{\sum_i\sum_j a_{ij}^2}.
$$

It is the Euclidean norm of the vector formed by concatenating all entries. For our numerical matrix, $\|A\|_F=\sqrt{30}$.

Cauchy–Schwarz applied to each row shows

$$
\begin{aligned}
\|Ax\|_2^2
&=\sum_i (r_i^Tx)^2\\
&\le\sum_i\|r_i\|_2^2\|x\|_2^2
=\|A\|_F^2\|x\|_2^2.
\end{aligned}
$$

Therefore $\|A\|_2\le\|A\|_F$, where $\|A\|_2$ is the induced Euclidean operator norm (not the entrywise Euclidean norm).

For $I_n$, $\|I_n\|_2=1$ but $\|I_n\|_F=\sqrt n$. The difference is important: the Frobenius norm measures total entry energy, while the induced Euclidean norm measures worst directional amplification. Chapter 8 will relate the latter to singular values.

### 6.12.5 Sensitivity and conditioning

Suppose a true input $x$ is perturbed by $\delta x$. Then

$$
A(x+\delta x)-Ax=A\delta x.
$$

Thus $\|\delta y\|\le\|A\|\|\delta x\|$. For an invertible square map, errors in observed outputs propagate through the inverse:

$$
\|\delta x\|\le\|A^{-1}\|\|\delta y\|.
$$

For nonzero $x$ and $y=Ax$,

$$
\frac{\|\delta x\|}{\|x\|}
\le\|A^{-1}\|\frac{\|\delta y\|}{\|x\|}
\le\|A^{-1}\|\|A\|\frac{\|\delta y\|}{\|y\|}.
$$

The last step uses $\|y\|\le\|A\|\|x\|$. Define the condition number in a compatible induced norm by

$$
\kappa(A)=\|A\|\|A^{-1}\|.
$$

For example,

$$
A=\begin{bmatrix}1&0\\0&0.001\end{bmatrix}
$$

has $\|A\|_\infty=1$, $\|A^{-1}\|_\infty=1000$, and $\kappa_\infty(A)=1000$. Let $x=(1,1)^T$, so $y=(1,0.001)^T$. Suppose the second output is perturbed by $0.001$. Then the recovered input becomes $(1,2)^T$. A maximum-norm relative output error of $0.001$ causes a relative input error of 1.

Invertibility in exact arithmetic does not guarantee robust recovery of inputs from noisy observations. This is a fundamental principle of numerical analysis and inverse problems. The condition number measures a problem's sensitivity, not the quality of any particular algorithm.

---

## 6.13 Case study: linear components of an inference scheduling model

We want to construct a simplified two-stage resource model for a workload planning problem. All numbers below are invented for illustration and do not represent measured performance of any actual runtime.

A workload has three categories:

- short prefill jobs;
- long prefill jobs;
- decode batches.

Define $x=(x_s,x_\ell,x_d)^T$ as counts for one scheduling window. Suppose each category consumes the following additive resource accounting units:

| Resource | Short prefill | Long prefill | Decode batch |
|---|---:|---:|---:|
| Compute units | 2 | 6 | 1 |
| Memory-traffic units | 1 | 3 | 4 |

The map $A:\mathbb R^3\to\mathbb R^2$ is

$$
A=\begin{bmatrix}2&6&1\\1&3&4\end{bmatrix}.
$$

For $x=(3,2,4)^T$, compute

$$
Ax=\begin{bmatrix}22\\25\end{bmatrix}.
$$

### 6.13.1 What can be inferred from these measurements?

The second column is three times the first. The first and third columns are independent (their two-dimensional determinant is $2(4)-1(1)=7$). Hence $\operatorname{rank}A=2$ and its kernel has dimension 1. It is spanned by $k=(-3,1,0)^T$, since

$$
Ak=-3a_1+a_2=0.
$$

Consequently $x=(3,2,4)^T$ and $x+k=(0,3,4)^T$ both produce exactly $(22,25)^T$. On the full real coordinate space, the entire line $x+tk$ gives the same output. Under nonnegative integer workload constraints, only integer values $t\in\{-2,-1,0,1\}$ are feasible here. The linear map alone cannot distinguish them.

If the scheduler needs to tell short and long jobs apart, it must acquire more information. Suppose a third independent measurement reports their total number of jobs, $x_s+x_\ell$. Then the augmented map is

$$
\widetilde A=\begin{bmatrix}2&6&1\\1&3&4\\1&1&0\end{bmatrix}.
$$

Its kernel is trivial: any element of the old kernel has form $tk$, and the new measurement gives $-2t$, which vanishes only if $t=0$. Thus the augmented matrix has rank 3 and uniquely determines the workload in exact arithmetic.

This example shows why adding a measurement is only useful for identifiability if it reduces the kernel. Repeating an existing measurement or a linear combination of existing measurements does not help recover missing independent information in exact arithmetic (although noisy repeated measurements can improve statistical precision).

### 6.13.2 Compose a reporting transformation

Suppose an accounting report produces two scores using weights

$$
B=\begin{bmatrix}1&2\\3&1\end{bmatrix}.
$$

Its first score is compute plus twice traffic; the second is three times compute plus traffic. These weights are defined with compatible score-per-resource units. The resulting composition is

$$
BA=\begin{bmatrix}4&12&9\\7&21&7\end{bmatrix}.
$$

For the workload above,

$$
B(Ax)=\begin{bmatrix}72\\91\end{bmatrix}
=(BA)x.
$$

This reporting transformation is invertible on the two-dimensional resource space ($\det B=-5$). It changes the representation of the observed information but cannot recover the workload direction lost by $A$. Indeed $\ker(BA)=\ker A$ because $B$ is injective.

### 6.13.3 Add feasibility constraints

Let capacity limits in a window be $b=(24,26)^T$. The workload is feasible in this toy accounting model when

$$
Ax\le b,\qquad x\in\mathbb Z_{\ge0}^3,
$$

where inequalities are interpreted componentwise. Our $x$ uses compute 22 and traffic 25, so its remaining budget is $(2,1)^T$.

If we assign a reward vector $r=(1,4,3)^T$, then choosing a feasible workload with maximum reward becomes

$$
\begin{aligned}
\max_x\quad &r^Tx\\
\text{subject to}\quad &Ax\le b,\quad x\in\mathbb Z_{\ge0}^3.
\end{aligned}
$$

This is an elementary integer linear optimization model. The mathematical transformation $x\mapsto Ax$ computes resource consumption; the feasibility constraints permit only workloads that fit; the objective ranks feasible workloads. These roles are distinct. Solving the full optimization problem is a task for Volume II, not a feature of matrix multiplication alone.

### 6.13.4 Inspect limitations before believing a model

- Are per-category coefficients genuinely constant over the operating range?
- Does the accounting capture peak consumption, average consumption or total consumption?
- Are there interaction terms between prefill and decode?
- Are all resources measured in compatible units over the same window?
- Can two distinct workloads produce the same measured telemetry?
- What noise is present? How does it affect the estimated workload?

A linear model should be understood as a hypothesis about a system. It may be an exact accounting identity under chosen assumptions, a local approximation to a nonlinear process, or an inadequate model. Mathematics allows the assumptions to be stated and tested rather than hidden.

---

## 6.14 Computational laboratory — build a matrix operator

**Goal:** implement the mathematical operations from this chapter directly, use exact arithmetic for small examples, and verify algebraic identities. The implementation is intentionally pedagogical rather than optimized. It uses Python's standard library only and assumes positive matrix dimensions. Python integers and fractions supply exact arithmetic in the examples.

### 6.14.1 Core operations

The following is a complete runnable program. Save it as a Python script. The shape function rejects empty or ragged matrices; multiplication explicitly checks compatible dimensions.

~~~python
from fractions import Fraction as F


def shape(A):
    if not A or not A[0]:
        raise ValueError("positive matrix dimensions required")
    n = len(A[0])
    if any(len(row) != n for row in A):
        raise ValueError("ragged matrix")
    return len(A), n


def transpose(A):
    m, n = shape(A)
    return [[A[i][j] for i in range(m)] for j in range(n)]


def identity(n):
    if n <= 0:
        raise ValueError("positive dimension required")
    return [[int(i == j) for j in range(n)] for i in range(n)]


def matvec(A, x):
    m, n = shape(A)
    if len(x) != n:
        raise ValueError("incompatible matrix/vector shapes")
    return [sum(A[i][j] * x[j] for j in range(n))
            for i in range(m)]


def matmul(A, B):
    m, n = shape(A)
    n2, p = shape(B)
    if n != n2:
        raise ValueError("incompatible matrix shapes")
    C = [[0 for _ in range(p)] for _ in range(m)]
    for i in range(m):
        for k in range(p):
            for j in range(n):
                C[i][k] += A[i][j] * B[j][k]
    return C


def inverse2(A):
    if shape(A) != (2, 2):
        raise ValueError("requires a 2x2 matrix")
    a, b = map(F, A[0])
    c, d = map(F, A[1])
    det = a*d - b*c
    if det == 0:
        raise ValueError("singular matrix")
    return [[d/det, -b/det], [-c/det, a/det]]


def norm_one(A):
    return max(sum(abs(x) for x in col)
               for col in transpose(A))


def norm_inf(A):
    shape(A)
    return max(sum(abs(x) for x in row) for row in A)


def outer(u, v):
    return [[a*b for b in v] for a in u]


def projection(u):
    norm_sq = sum(a*a for a in u)
    if not norm_sq:
        raise ValueError("zero projection direction")
    return [[F(a*b)/F(norm_sq) for b in u] for a in u]


def power(A, k):
    m, n = shape(A)
    if m != n or not isinstance(k, int) or k < 0:
        raise ValueError("requires square matrix and nonnegative integer")
    result = identity(n)
    base = A
    while k:
        if k % 2:
            result = matmul(result, base)
        k //= 2
        if k:
            base = matmul(base, base)
    return result


def must_raise(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def run_tests():
    A = [[1, 2, 0], [-1, 3, 4]]
    B = [[2, 1], [0, -1], [3, 2]]
    x = [3, -2]
    assert matmul(A, B) == [[2, -1], [10, 4]]
    assert matvec(A, matvec(B, x)) == [8, 22]
    assert matvec(matmul(A, B), x) == [8, 22]
    assert transpose(matmul(A, B)) == matmul(
        transpose(B), transpose(A))

    C = [[1, 3, 7], [2, 4, 1]]
    assert matmul(matmul(A, B), C) == matmul(A, matmul(B, C))
    assert matmul(identity(2), A) == A
    assert matmul(A, identity(3)) == A

    resources = [[2, 3], [1, 4]]
    assert matmul(resources, inverse2(resources)) == identity(2)
    assert matmul(inverse2(resources), resources) == identity(2)
    assert matvec(inverse2(resources), [16, 13]) == [5, 2]

    M = [[3, 1], [1, 3]]
    P = [[1, 1], [1, -1]]
    D = matmul(matmul(inverse2(P), M), P)
    assert D == [[4, 0], [0, 2]]
    xi = [3, 2]
    assert matvec(P, matvec(D, xi)) == matvec(M, matvec(P, xi))

    proj = projection([1, 2])
    assert matmul(proj, proj) == proj
    assert transpose(proj) == proj
    assert matvec(proj, [4, 1]) == [F(6, 5), F(12, 5)]
    assert matvec(proj, [2, -1]) == [0, 0]

    Q = [[0, -1], [1, 0]]
    assert matmul(transpose(Q), Q) == identity(2)
    assert matvec(Q, [3, 1]) == [-1, 3]

    N = [[1, -2], [3, 4]]
    assert norm_one(N) == 6
    assert norm_inf(N) == 7
    assert norm_inf([[1, 0], [0, F(1, 1000)]]) == 1
    assert norm_inf(inverse2([[1, 0], [0, F(1, 1000)]])) == 1000

    H = [[1, 1], [0, 1]]
    for k in range(21):
        assert power(H, k) == [[1, k], [0, 1]]

    W = [[2, 6, 1], [1, 3, 4]]
    assert matvec(W, [-3, 1, 0]) == [0, 0]
    assert matvec(W, [3, 2, 4]) == matvec(W, [0, 3, 4])
    report = [[1, 2], [3, 1]]
    assert matvec(matmul(report, W), [3, 2, 4]) == [72, 91]

    must_raise(shape, [[1, 2], [3]])
    must_raise(shape, [])
    must_raise(matmul, [[1, 2]], [[1, 2]])
    must_raise(matvec, [[1, 2]], [1])
    must_raise(inverse2, [[1, 2], [2, 4]])
    must_raise(projection, [0, 0])
    must_raise(power, [[1, 2]], 2)
    must_raise(power, [[1]], -1)

    print("All exact-arithmetic matrix tests passed.")


if __name__ == "__main__":
    run_tests()
~~~

### 6.14.2 Trace the loop

For the product $A$ ($2\times3$) times $B$ ($3\times2$), the first loop targets output row $i=0$; the second targets column $k=0$. The inner index $j$ traverses the shared dimension. Each iteration contributes a product:

| Zero-based $j$ | Product | Accumulated $C[0][0]$ |
|---:|---:|---:|
| 0 | $1\cdot2=2$ | 2 |
| 1 | $2\cdot0=0$ | 2 |
| 2 | $0\cdot3=0$ | 2 |

Then the algorithm moves to the next output entry. This directly implements the formula $c_{ik}=\sum_j a_{ij}b_{jk}$. In an actual optimized implementation, loop interchange (e.g. $i,j,k$) or blocking can lead to more efficient access to contiguous memory.

The initialization with nested list comprehensions creates independent rows. Using a single row list repeated by multiplication would alias the rows, meaning writing into one row could change another.

### 6.14.3 The distinction between tests and proofs

The identity tests above verify concrete examples. They do not prove associativity or any general theorem for all real matrices. The preceding mathematical proofs establish general identities under their assumptions.

The tests also do not validate numerical stability for arbitrary floating-point inputs. An exact integer or rational program has a different arithmetic model from a finite-precision implementation. In production, precision and error tolerance must be chosen explicitly, and the implementation should be checked against suitable reference computations.

### 6.14.4 Matrix-free extension

Implement the adjacent-difference map without allocating a matrix:

~~~python
def difference(x):
    return [b - a for a, b in zip(x, x[1:])]


def explicit_difference(n):
    if n < 2:
        raise ValueError("requires n >= 2")
    A = [[0] * n for _ in range(n - 1)]
    for i in range(n - 1):
        A[i][i] = -1
        A[i][i + 1] = 1
    return A


if __name__ == "__main__":
    x = [2, 7, 1, 1, 5]
    A = explicit_difference(len(x))
    y = [sum(a*b for a, b in zip(row, x)) for row in A]
    assert difference(x) == y == [5, -6, 0, 4]
    assert difference([9, 9, 9, 9]) == [0, 0, 0]
    print("Matrix-free difference tests passed.")
~~~

The direct function stores no coefficients, while the explicit function allocates $(n-1)n$ entries. Both describe the same linear map. The direct version even avoids multiplication by 1 or -1. This is why identifying mathematical structure before implementation matters.

### 6.14.5 Implementation challenges

Start with the exact implementation and extend it one task at a time.

1. Implement matrix addition, scalar multiplication and Hadamard multiplication. Check linearity of matrix-vector multiplication on several rational inputs.
2. Implement the column-oriented matrix-vector product separately and compare its outputs with the row version.
3. Construct a matrix from the outputs of a user-supplied linear function evaluated on standard basis vectors. Test that the constructed matrix agrees with the function on additional inputs.
4. Write a compressed sparse row matrix-vector multiplication for matrices represented by nonzero values, column indices and row offsets. Validate every index and shape.
5. In Rust or C++, implement a contiguous row-major matrix type with checked shape construction. Compare exact integer products with the Python implementation for small bounded inputs, avoiding overflow.
6. Implement naive and tiled floating-point multiplication. Measure runtime for several shapes without claiming a speedup until measurements support it. Report the difference in numerical outputs and explain how ordering and precision might contribute.
7. Sketch a multiply-accumulate datapath for a two-by-two product. Identify registers, arithmetic units, control and cycle count under explicit assumptions about available multipliers and adders.

---

## 6.15 Exercises and mastery checks

Work on these sequentially. For calculation problems, show the intermediate steps. For proofs, state the definitions you use and explain why each conclusion follows. For programming tasks, write the tests before attempting performance improvements.

Solutions are intentionally withheld in this chapter so that you can attempt the questions independently. The worked examples above provide patterns, not answers to these particular problems.

### A. Recognition, notation and structure

**6.1.** A matrix has 4 rows and 7 columns. State its shape, the dimension of its input space and the dimension of its output space. Which index in $a_{36}$ refers to the input coordinate?

**6.2.** Let $A=\begin{bmatrix}2&5&-3\\4&0&1\end{bmatrix}$. Write all of its column vectors, its row vectors and its transpose.

**6.3.** For $A\in\mathbb R^{3\times5}$, $B\in\mathbb R^{5\times2}$ and $C\in\mathbb R^{2\times3}$, state whether each expression is defined and its shape if defined: $AB$, $BA$, $BC$, $CA$, $ABC$, $A+B$, $A^TB^T$.

**6.4.** Explain why a rectangular collection of historical observations is not automatically a model of a physical system.

**6.5.** Construct a basis for the space of real symmetric $2\times2$ matrices. Prove its dimension.

**6.6.** Find the symmetric and skew-symmetric parts of $\begin{bmatrix}2&5\\1&-3\end{bmatrix}$ and verify their sum equals the original matrix.

### B. Matrix operations and composition

**6.7.** Compute $\begin{bmatrix}2&0&-1\\1&4&2\end{bmatrix}(3,2,-1)^T$ by both the row and column methods.

**6.8.** Let $A=\begin{bmatrix}2&-1\\0&3\\1&2\end{bmatrix}$ and $B=\begin{bmatrix}1&4&0\\2&-1&3\end{bmatrix}$. Calculate $AB$ and $BA$. Explain why equality is impossible even before calculating.

**6.9.** Given $S=\begin{bmatrix}1&1\\0&1\end{bmatrix}$ and $R=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$, calculate $SR$ and $RS$. Evaluate each on $(2,1)^T$. Describe the geometric difference.

**6.10.** Prove $A(B+C)=AB+AC$ directly from the entrywise definition, carefully stating all dimensions.

**6.11.** Prove $(ABC)^T=C^TB^TA^T$ for compatible matrices. Explain the reversed order in terms of the adjoint identity.

**6.12.** A $50\times200$ matrix is composed with a $200\times5$ matrix, followed on the right by a $5\times40$ matrix. Compute the ordinary multiplication counts for both parenthesizations.

**6.13.** For $H=\begin{bmatrix}1&3\\0&1\end{bmatrix}$, conjecture a formula for $H^k$ and prove it by induction for all integers $k\ge0$.

**6.14.** Draw a directed graph with three vertices forming a directed cycle. Write its adjacency matrix and calculate its first four powers. Interpret the entries as walk counts.

### C. Linear transformations and coordinates

**6.15.** Decide which of the following maps are linear and justify every answer: $T_1(x,y)=(x+2y,4x)$; $T_2(x,y)=(x,y+1)$; $T_3(x,y)=xy$; $T_4(x,y)=(-x,-y)$; $T_5(x,y)=(|x|,y)$.

**6.16.** Give an example of a nonlinear function that sends zero to zero and preserves multiplication by $-1$. Exhibit a failure of full linearity.

**6.17.** Find the standard matrix for $T(x,y,z)=(2x+z,x-y,3y+z)$.

**6.18.** Construct the matrix of the map evaluating $p\in\mathcal P_2$ at $-1,0,1$ in the monomial basis. Compute its action on $p(s)=3-2s+4s^2$.

**6.19.** Prove that the polynomial map $T(p)=p+2D(p)$ on $\mathcal P_2$ is linear, where $D$ is polynomial differentiation. Find its $3\times3$ matrix.

**6.20.** Suppose a linear function on $\mathbb R^3$ satisfies $T(e_1)=(1,2)^T$, $T(e_2)=(-1,0)^T$ and $T(e_3)=(4,3)^T$. Compute $T(2,-1,5)$ without using a matrix-multiplication algorithm.

**6.21.** Let $\mathcal B=(1,s+2,(s+2)^2)$ be a basis of $\mathcal P_2$. Find the matrix of evaluation at $s=1$ relative to $\mathcal B$. Compare with the representation in the monomial basis.

### D. Kernels, images and invertibility

**6.22.** Find bases of the kernel and image of $\begin{bmatrix}1&2&3\\2&4&6\end{bmatrix}$ and verify rank–nullity.

**6.23.** Consider $T:\mathbb R^3\to\mathbb R^2$ given by $T(x,y,z)=(x+y,y+z)$. Determine its kernel, rank, nullity and whether it is injective or surjective.

**6.24.** A linear map has domain dimension 10 and codomain dimension 4. Its kernel has dimension 7. What is its rank? Is it injective? Is it surjective?

**6.25.** Construct a $3\times2$ matrix of rank 2, a $2\times3$ matrix of rank 2, and a nonzero $3\times3$ matrix of rank 1.

**6.26.** Prove that if $\ker A=\{0\}$ and $A$ is square, then for every $b$ there is precisely one $x$ satisfying $Ax=b$.

**6.27.** Find the inverse of $\begin{bmatrix}4&1\\2&3\end{bmatrix}$ and verify both possible products with the original matrix.

**6.28.** Construct two nonzero square matrices $A,B$ with $AB=0$. Explain using $\operatorname{im}B$ and $\ker A$ why the product vanishes.

**6.29.** Prove that if $B$ is surjective then $\operatorname{im}(AB)=\operatorname{im}A$.

**6.30.** For $A=\begin{bmatrix}1&2\\2&4\\-1&-2\end{bmatrix}$, find bases for all four fundamental subspaces. Confirm that the kernels are perpendicular to the appropriate row or column spaces.

**6.31.** Find an explicit left inverse for $A=\begin{bmatrix}2&0\\0&3\\1&1\end{bmatrix}$. Explain why there can be no two-sided inverse. Is the left inverse unique?

### E. Geometry and change of basis

**6.32.** Construct matrices for reflection across the vertical axis, rotation by $180^\circ$ and scaling the first coordinate by 2. Apply each to $(3,-4)^T$.

**6.33.** Derive the projection matrix onto the line spanned by $(3,4)^T$. Project $(5,0)^T$ and verify orthogonality of the residual.

**6.34.** Prove $P^2=P$ for $P=uu^T/(u^Tu)$ with $u\ne0$. Determine its image and kernel.

**6.35.** Prove that an orthogonal matrix maps an orthonormal set to another orthonormal set.

**6.36.** Construct a two-dimensional affine map that first reflects across $y=x$ and then translates by $(2,-1)^T$. Represent it as a homogeneous-coordinate matrix and apply it to $(4,3)^T$.

**6.37.** Let $\mathcal B=((2,1)^T,(1,1)^T)$. Find the coordinates of $(7,4)^T$ in $\mathcal B$ and convert them back to standard coordinates.

**6.38.** For $A=\begin{bmatrix}2&1\\1&2\end{bmatrix}$, find the representation in the basis $((1,1)^T,(1,-1)^T)$. Verify on a vector of your choice.

**6.39.** Let $A=\begin{bmatrix}1&0\\2&1\\3&2\end{bmatrix}$, $P=\begin{bmatrix}2&1\\1&1\end{bmatrix}$ and $Q=\operatorname{diag}(2,1,3)$. Calculate $Q^{-1}AP$. Explain what spaces and coordinate systems each factor connects.

**6.40.** Prove that if $B=P^{-1}AP$, then $B^k=P^{-1}A^kP$ for every integer $k\ge0$.

### F. Structure, norms and applications

**6.41.** For $A=\begin{bmatrix}-3&1\\2&5\\0&-4\end{bmatrix}$, calculate its induced one norm, induced infinity norm and Frobenius norm. Find inputs achieving the first two induced norms.

**6.42.** For $A=\operatorname{diag}(0.01,2)$, compute $\kappa_\infty(A)$. Construct a small perturbation of an observed output and show how inverse recovery can amplify it.

**6.43.** Prove that $\|A^k\|\le\|A\|^k$ for compatible induced norms. If $\|A\|<1$, what happens to $\|A^kx\|$ as $k\to\infty$?

**6.44.** For $A=\begin{bmatrix}2&1\\1&0\\0&3\end{bmatrix}$, calculate $A^TA$ and prove that it is positive definite.

**6.45.** Prove that if both $A$ and $B$ are invertible and diagonal, then $AB=BA$. Does this prove that every pair of symmetric matrices commutes? Provide a proof or counterexample to the latter assertion.

**6.46.** A toy runtime has a resource matrix $A=\begin{bmatrix}1&2&3\\2&4&1\end{bmatrix}$. Find two distinct nonnegative integer workload vectors with the same nonzero resource observation. Propose a new measurement that removes the ambiguity and justify it using the kernel.

**6.47.** Suppose a workload estimate $x$ is perturbed by $\delta x$ with $\|\delta x\|_\infty\le0.2$. For $A=\begin{bmatrix}2&6&1\\1&3&4\end{bmatrix}$, bound the maximum absolute change in resource consumption using an induced norm. State why the units matter and why the bound need not be attained for every perturbation.

**6.48.** A simulation updates $x_{t+1}=Ax_t$. Explain the difference between $A^Tx_t$, $A^tx_0$ and $(Ax_t)^T$ using the uppercase symbol $T$ for transposition and lowercase $t$ for a time index.

**6.49.** Prove that two linear maps with the same matrix columns in the same domain and codomain bases agree at every input. Explain how to use this fact to verify a matrix-product implementation against a reference implementation for specifically fixed matrices under exact arithmetic.

**6.50.** Design a matrix-free operator for $T(x)_i=x_i-2x_{i+1}+x_{i+2}$, $i=1,\ldots,n-2$, where $n\ge3$. Characterize its kernel, state its rank and compare its storage requirements with a dense representation. Implement it and test on a constant vector, a vector whose values are an arithmetic progression, and a vector whose values are not.

### Mastery interview: one challenge at a time

Start with the following challenge. Do not proceed to a later challenge until you can explain your reasoning in your own words.

**Challenge 1 — Explain.** Why is the $j$th column of the matrix of a linear transformation the image of the $j$th basis vector, and why does this determine the output for every possible input?

Next, predict what information a rank-deficient map loses; debug a dimension mismatch; implement an operator; design a sensing system that is injective for a specified linear model; and finally teach the rank–nullity theorem to a colleague.

---

## 6.16 Summary and connection to the next chapter

The central ideas of this chapter can be summarized in a sequence:

~~~text
Vector spaces and bases
          │
          ▼
Linear maps preserve combinations
          │
          ▼
Images of basis vectors determine matrix columns
          │
          ▼
Matrix products compose maps
          │
          ▼
Kernels and images describe information flow
          │
          ▼
Inverses describe reversibility
          │
          ▼
Change of basis changes representation, not the underlying map
          │
          ▼
Structure and norms guide computation and sensitivity analysis
~~~

| Concept | Essential statement |
|---|---|
| Linear map | $T(\alpha x+\beta y)=\alpha T(x)+\beta T(y)$ |
| Matrix-vector product | $Ax=\sum_j x_ja_j$ |
| Matrix product | $ABx=A(Bx)$ |
| Rank–nullity | $\dim V=\operatorname{rank}T+\operatorname{nullity}T$ |
| Injectivity | $\ker T=\{0\}$ |
| Surjectivity | $\operatorname{im}T=W$ |
| Inverse | $A^{-1}A=AA^{-1}=I$ |
| Orthogonal matrix | $Q^TQ=I$ |
| Change of basis | $[T]_{\mathcal C\leftarrow\mathcal B}=Q^{-1}AP$ |
| Operator norm | $\|Ax\|\le\|A\|\|x\|$ |
| Condition number | $\kappa(A)=\|A\|\|A^{-1}\|$ |

You now have the language to pose a central computational question: if we know a linear transformation $A$ and a desired output $b$, can we determine an input $x$ such that $Ax=b$? Do solutions exist? Are they unique? How much numerical error should we expect?

The next chapter develops linear systems and systematic computational methods for answering those questions. After that, eigenvalues and matrix decompositions will reveal how carefully chosen coordinates and structured factors simplify difficult operations.

> **Keynote:** A matrix doesn't care how many times you rotate your head trying to understand it. Pick a better basis.

### References and further reading

The chapter is an original exposition with original numerical examples and a synthetic application. The following sections of the supplied project reference books support the notation and numerical perspective:

- Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 6, §6.1, especially §6.1.1, “Operator norms.” See the definition and multiplicative bounds for induced norms (printed pp. 82–83).
- Higham, Nicholas J., ed. *The Princeton Companion to Applied Mathematics*. Princeton University Press, 2015. Article IV.10, “Numerical Linear Algebra and Matrix Analysis,” by Nicholas J. Higham (printed p. 263 onward). The introductory discussion and opening section connect matrix structure, nonsingularity, conditioning and computational methods.

