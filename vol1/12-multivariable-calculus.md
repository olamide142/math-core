# Chapter 12 — Multivariable Calculus

> A complex system rarely has one knob. Multivariable calculus tells us how its behavior changes when we turn several knobs together.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Represent physical, computational and decision systems as scalar- and vector-valued functions of several variables.
- Establish limits and continuity in Euclidean spaces and distinguish partial derivatives from total differentiability.
- Compute directional derivatives, gradients, Jacobians and Hessians, and interpret their shapes and units.
- Derive the multivariable chain rule and use it to propagate sensitivities through computational graphs.
- Construct first- and second-order Taylor approximations with explicit assumptions on the error.
- Classify stationary points, relate Hessian eigenvalues to curvature, and distinguish local from global optimality.
- Analyze equality constraints using feasible directions and Lagrange multipliers.
- Use the implicit and inverse function theorems to reason about locally defined dependencies.
- Derive multiple integrals, coordinate transformations and basic vector calculus identities.
- Implement numerical derivatives, Jacobian-vector products, Hessian-vector products and optimization experiments, and diagnose their numerical limitations.

**Prerequisites:** Chapter 5 (vectors and vector spaces), Chapter 6 (matrices and linear maps), Chapter 7 (linear systems), Chapter 8 (eigenvalues), Chapter 9 (limits and continuity), Chapter 10 (differentiation), and Chapter 11 (integration).

**Scope:** We develop finite-dimensional real multivariable calculus. Convex analysis, numerical optimization algorithms, rigorous constrained optimality conditions for inequalities, stochastic optimization, differential equations and calculus of variations will receive fuller treatment in later chapters or volumes. Unless stated otherwise, gradients are column vectors and norms are Euclidean.

---

## 12.1 Why multivariable calculus exists

Suppose you designed an inference runtime with two adjustable parameters:

- $x$: a normalized batching intensity;
- $y$: a normalized amount of memory reserved for incoming requests.

Increasing either parameter may improve throughput, but could also increase latency, energy use, or queue pressure. The impact of one parameter may depend on the other. A single-variable function cannot describe these interactions without fixing all but one knob.

Consider this deliberately simplified cost model:

$$
J(x,y)=10-4x-6y+2x^2+xy+3y^2.
$$

The model is dimensionless and is not a measured description of an inference runtime. It encodes baseline cost (10), separate first-order effects ($-4x$ and $-6y$), own-variable curvature ($2x^2$ and $3y^2$), and an interaction ($xy$).

At $(x,y)=(0,0)$, the cost is 10. At $(1,0)$, it is 8. At $(0,1)$, it is 7. At $(1,1)$, it is 6. The combined change differs from the sum of the two separate changes.

Our questions are no longer only about slope.

- How does cost change when only one knob moves?
- What if both knobs move simultaneously?
- Which direction reduces cost fastest?
- Is the local landscape a valley, a hill or a saddle?
- Can we change the knobs while keeping total memory allocation fixed?
- Can we calculate these sensitivities without constructing large derivative matrices?

These questions lead to partial derivatives, gradients, Jacobians, Hessians, constrained calculus and matrix-free differentiation.

### 12.1.1 The general modeling pattern

A vector of decision variables is written

$$
x=(x_1,\ldots,x_n)^T\in\mathbb R^n.
$$

Here $x_i$ denotes the $i$th component and $n$ is the number of inputs. We frequently distinguish:

$$
f:\mathbb R^n\to\mathbb R
\qquad\text{and}\qquad
F:\mathbb R^n\to\mathbb R^m.
$$

The first is scalar-valued; the second returns $m$ outputs. A cost function is typically scalar-valued, whereas a simulator or a system of equations is often vector-valued.

For example,

$$
F(x)=
\begin{bmatrix}
\text{average latency}\\
\text{power consumption}\\
\text{throughput}
\end{bmatrix}.
$$

Its outputs may have different physical units. We should not add them without defining meaningful weights or normalization.

| Input vector | Output | Mathematical object |
|---|---|---|
| Runtime parameters | Cost | Scalar field |
| CPU frequencies of several cores | Temperature sensor readings | Vector-valued mapping |
| Position in a fluid | Velocity vector | Vector field |
| Model parameters | Predicted values across a dataset | Vector-valued mapping |
| Resource allocations | Constraint residuals | Vector-valued mapping |

Some variables, such as batch size or number of workers, are actually discrete integers. Differentiation assumes locally continuous variables. A differentiable surrogate can be useful, but rounding a continuously optimal solution does not automatically solve the original discrete problem.

### 12.1.2 Geometry becomes algebra

For two scalar inputs, a graph $z=f(x,y)$ lives in three dimensions. A **level set**

$$
L_c=\{(x,y):f(x,y)=c\}
$$

contains points producing the same output. Level sets allow us to view a function without plotting its entire graph.

For $f(x,y)=x^2+y^2$, level sets at $c>0$ are circles of radius $\sqrt c$, while the graph is a paraboloid. For $f(x,y)=x^2-y^2$, the level sets are hyperbolas for $c\ne0$; at $c=0$, they are the two lines $y=\pm x$.

For hundreds or millions of inputs, drawing the graph is infeasible. The linear algebra of derivatives supplies geometric information that remains meaningful in high dimensions.

---

## 12.2 Domains, limits and continuity in higher dimensions

### 12.2.1 Reading domains correctly

A multivariable formula does not automatically define a function everywhere.

Consider

$$
f(x,y)=\ln(4-x^2-y^2).
$$

The logarithm requires a positive argument, so the domain is the open disk $x^2+y^2<4$.

For

$$
g(x,y)=\frac{\sqrt{x-y}}{x+y},
$$

we need both $x\ge y$ and $x+y\ne0$. Notice that a domain can contain boundaries and excluded curves.

An open ball of radius $r>0$ centered at $a\in\mathbb R^n$ is

$$
B_r(a)=\{x:\|x-a\|_2<r\}.
$$

A set is open when each of its points has an open ball lying entirely inside the set. This matters because ordinary derivatives at a point describe arbitrary sufficiently small perturbations; at a boundary, some perturbations may leave the domain.

### 12.2.2 The multivariable limit

Let $f:D\subseteq\mathbb R^n\to\mathbb R^m$, and let $a$ be an accumulation point of $D$. We write

$$
\lim_{x\to a}f(x)=L
$$

if for every $\varepsilon>0$ there exists $\delta>0$ such that

$$
x\in D,\quad 0<\|x-a\|_2<\delta
\quad\Longrightarrow\quad
\|f(x)-L\|_2<\varepsilon.
$$

The approach to $a$ is not restricted to a straight line. In $\mathbb R^2$ we can approach along horizontal lines, vertical lines, parabolas, spirals or arbitrary sequences.

For vector-valued functions, the limit exists exactly when each component has its corresponding scalar limit. One direction follows from $|F_i(x)-L_i|\le\|F(x)-L\|_2$. In the other, bound each of the finitely many component errors by $\varepsilon/\sqrt m$ and use the minimum of their individual $\delta$ values.

### 12.2.3 Worked example: a limit that exists

Find

$$
\lim_{(x,y)\to(0,0)}\frac{x^2y}{x^2+y^2}.
$$

For nonzero $(x,y)$,

$$
\left|\frac{x^2y}{x^2+y^2}\right|
\le |y|
\le \sqrt{x^2+y^2}.
$$

The right-hand side tends to zero, so the squeeze theorem gives the limit zero. Given $\varepsilon>0$, simply take $\delta=\varepsilon$.

Polar coordinates offer equivalent reasoning: let $x=r\cos\theta$ and $y=r\sin\theta$. The expression is $r\cos^2\theta\sin\theta$, whose magnitude is at most $r$ for every angle. The bound is uniform in the angle, so arbitrary paths are covered.

### 12.2.4 Worked example: a limit that fails

Consider

$$
g(x,y)=\frac{xy}{x^2+y^2}.
$$

Along $y=0$, the value is always zero. Along $y=x$ with $x\ne0$, the value is $1/2$. The two approaches disagree, so the limit does not exist.

Finding two conflicting paths is sufficient to disprove a limit. Finding many agreeing paths is not sufficient to prove one.

Consider the more deceptive function

$$
h(x,y)=\frac{x^2y}{x^4+y^2}.
$$

Along $y=kx$ for fixed $k\ne0$, it equals $kx/(x^2+k^2)\to0$, and it is zero along both axes. But along $y=x^2$, its value is $1/2$. Every straight-line approach gives zero, yet the overall limit fails.

### 12.2.5 Continuity and compactness

The function $F$ is continuous at $a\in D$ if

$$
\lim_{x\to a}F(x)=F(a).
$$

Polynomials are continuous everywhere. Rational functions are continuous wherever their denominators are nonzero. Compositions of continuous functions are continuous on their natural domains.

Recall from Chapter 9 that closed and bounded subsets of $\mathbb R^n$ are compact (Heine–Borel). Therefore:

**Extreme value theorem.** A continuous scalar-valued function on a nonempty compact set attains its minimum and maximum.

For example, a continuous cost restricted to $0\le x\le1$, $0\le y\le1$ has at least one minimizer. This does not say how to find it or whether it is unique.

On an open feasible region a minimum can fail to exist. The function $f(x,y)=x^2+y^2$ on $0<x<1$, $0<y<1$ has infimum zero but no point attaining zero. Distinguish an **infimum** from an attained **minimum**.

---

## 12.3 Partial derivatives: change one variable at a time

### 12.3.1 Definition

Let $f:U\subseteq\mathbb R^n\to\mathbb R$, where $U$ is open. For the $i$th standard basis vector $e_i$, define

$$
\frac{\partial f}{\partial x_i}(a)
=\lim_{h\to0}\frac{f(a+he_i)-f(a)}{h},
$$

provided the limit exists. Hold every other coordinate fixed.

The notation $\partial$ signals that we are differentiating with respect to one variable within a multivariable function. In two dimensions, $f_x$ and $f_y$ are common abbreviations.

### 12.3.2 Worked example: measuring separate effects

For $f(x,y)=3x^2+2xy+y^3$,

$$
f_x(x,y)=6x+2y,
\qquad
f_y(x,y)=2x+3y^2.
$$

At $(1,2)$,

$$
f_x(1,2)=10,
\qquad
f_y(1,2)=14.
$$

To first order, increasing $x$ by 0.01 with $y$ fixed increases $f$ by about 0.10; increasing $y$ by 0.01 with $x$ fixed increases $f$ by about 0.14. The estimates are local, not exact finite-step predictions.

We can verify the first derivative directly:

$$
\frac{f(1+h,2)-f(1,2)}h
=\frac{10h+3h^2}{h}
=10+3h\to10.
$$

The mixed term $2xy$ contributes to both partial derivatives. Coupling matters.

### 12.3.3 First versus second partial derivatives

Differentiate a partial derivative again to obtain second-order information. We write explicitly

$$
f_{xx}=\frac{\partial}{\partial x}f_x,
\quad f_{xy}=\frac{\partial}{\partial y}f_x,
\quad f_{yx}=\frac{\partial}{\partial x}f_y.
$$

For the previous example,

$$
f_{xx}=6,\qquad f_{xy}=2,\qquad f_{yx}=2,\qquad f_{yy}=6y.
$$

The mixed derivative $f_{xy}$ describes how the sensitivity to $x$ changes when $y$ varies. It is not the product $f_x f_y$.

### 12.3.4 Partial derivatives are not automatically a total derivative

Define

$$
f(x,y)=
\begin{cases}
xy/(x^2+y^2),&(x,y)\ne(0,0),\\
0,&(x,y)=(0,0).
\end{cases}
$$

Along each axis the function is zero, so both partial derivatives at the origin exist and equal zero. But on the line $y=x$, its value is $1/2$. The function is not continuous at the origin and cannot be differentiable there.

We need a derivative that accounts for arbitrary simultaneous perturbations, not just coordinate axes.

### 12.3.5 Units and scale

If $f$ is latency in milliseconds and $x_i$ is a memory allocation in gigabytes, then $\partial f/\partial x_i$ has units milliseconds per gigabyte. Another derivative with respect to processing frequency may have entirely different units.

Suppose changing memory by one byte produces a tiny derivative while changing frequency by one gigahertz produces a large one. It would be misleading to conclude that frequency is necessarily the dominant lever solely from these numbers. They refer to different perturbation scales.

A normalized variable $z_i=(x_i-a_i)/s_i$ gives

$$
\frac{\partial f}{\partial z_i}=s_i\frac{\partial f}{\partial x_i}.
$$

The scale $s_i$ should be chosen with meaningful feasible perturbations or numerical conditioning in mind.

---

## 12.4 Total differentiability and local linear models

Chapter 10 defined a scalar derivative by a local linear approximation. The same idea extends to multiple inputs and outputs.

### 12.4.1 The derivative is a linear map

Let $F:U\subseteq\mathbb R^n\to\mathbb R^m$ and $a\in U$, with $U$ open. The function is **(Fréchet) differentiable** at $a$ if there is a linear map $A:\mathbb R^n\to\mathbb R^m$ satisfying

$$
F(a+h)=F(a)+Ah+r(h),
\qquad
\lim_{h\to0}\frac{\|r(h)\|_2}{\|h\|_2}=0.
$$

The remainder is written $r(h)=o(\|h\|)$.

This is stronger than saying the error tends to zero: it must tend to zero faster than the length of the perturbation. The map $A$ represents the best first-order linear approximation and is denoted $DF(a)$.

Uniqueness follows by supposing two linear maps $A,B$ work. Then $(A-B)h=o(\|h\|)$. Pick a nonzero vector $v$ and take $h=tv$. Dividing by $|t|$ and sending $t$ to zero gives $(A-B)v=0$. Since every vector is covered, $A=B$.

Differentiability implies continuity because $Ah\to0$ and $r(h)\to0$. It also implies existence of all partial derivatives: along $h=te_i$, the difference quotient converges to $Ae_i$. Therefore the $i$th column of $A$ contains the derivatives with respect to the $i$th input.

### 12.4.2 Scalar case: the gradient representation

When $m=1$, the derivative maps a vector to a scalar. With the Euclidean inner product, we can express it as

$$
Df(a)[h]=\nabla f(a)^T h
$$

where

$$
\nabla f(a)=
\begin{bmatrix}
f_{x_1}(a)\\
\vdots\\
f_{x_n}(a)
\end{bmatrix}.
$$

The derivative itself is a linear functional (a row when written as a matrix); the gradient is its column-vector representation under the Euclidean inner product. In other inner products the gradient representation changes.

The approximation is

$$
f(a+h)\approx f(a)+\nabla f(a)^Th.
$$

For $f(x,y)=xy$ at $(2,3)$, let $h=(u,v)$. Then

$$
f(2+u,3+v)=6+3u+2v+uv.
$$

The linear derivative is $3u+2v$ and the remainder is $uv$. The bound $|uv|\le(u^2+v^2)/2$ proves $|uv|/\|h\|\to0$. This is differentiability directly from the definition.

### 12.4.3 A useful sufficient condition

**Theorem.** If all first partial derivatives of $F$ exist and are continuous on a neighborhood of $a$, then $F$ is differentiable at $a$.

For a scalar function of two variables, split a joint perturbation into two coordinate steps:

$$
f(a_1+h_1,a_2+h_2)-f(a_1,a_2)
$$

$$
=\big[f(a_1+h_1,a_2+h_2)-f(a_1,a_2+h_2)\big]
+\big[f(a_1,a_2+h_2)-f(a_1,a_2)\big].
$$

By the one-variable mean value theorem, the first bracket is $f_x(a_1+\theta_1h_1,a_2+h_2)h_1$ for some $\theta_1\in(0,1)$, and the second is $f_y(a_1,a_2+\theta_2 h_2)h_2$. Zero-length steps can simply be omitted.

Subtract the candidate linear derivative $f_x(a)h_1+f_y(a)h_2$. Each difference in derivative tends to zero by continuity and $|h_i|\le\|h\|$. Hence the remainder divided by $\|h\|$ tends to zero. The proof extends to finitely many coordinates and components.

Continuously differentiable functions are called $C^1$ functions. The condition is sufficient, not necessary. For example, the one-variable function $g(t)=t^2\sin(1/t)$ for $t\ne0$, extended by $g(0)=0$, is differentiable at zero but its derivative is not continuous there. A multivariable extension $F(x,y)=g(x)$ inherits this property.

### 12.4.4 A local error budget

Assume a latency surrogate is differentiable and at the current normalized operating point has gradient $(8,-3)^T$ milliseconds per normalized unit. Taking $h=(0.02,0.05)^T$ predicts

$$
\Delta f\approx8(0.02)-3(0.05)=0.01\ \mathrm{ms}.
$$

A near-zero first-order prediction does not guarantee a near-zero actual change. If the gradient contributions cancel, second-order effects can dominate the remaining difference.

The important numerical distinction is between a derivative vector, which records sensitivities, and a full derivative action on a specified perturbation, which predicts a change.

---

## 12.5 Directional derivatives and gradient geometry

### 12.5.1 Measuring change along arbitrary directions

For a vector $v\in\mathbb R^n$, define

$$
D_v f(a)=\lim_{t\to0}\frac{f(a+tv)-f(a)}t
$$

when the limit exists. If $\|v\|=1$, this measures change in $f$ per unit distance along that direction. Otherwise it measures change per unit parameter $t$ with speed $\|v\|$.

Differentiability implies

$$
D_v f(a)=\nabla f(a)^Tv.
$$

Proof: substitute $h=tv$ in the definition of differentiability, divide by $t$, and use the vanishing normalized remainder.

For $f(x,y)=x^2+3y^2$ at $(2,1)$, $\nabla f=(4,6)^T$. Along the unit vector $v=(3/5,4/5)^T$,

$$
D_v f=4(3/5)+6(4/5)=36/5.
$$

The coordinate slopes alone do not give this result; their weighted sum does.

### 12.5.2 Every directional derivative may exist without differentiability

Consider

$$
f(x,y)=
\begin{cases}
x^3/(x^2+y^2),&(x,y)\ne(0,0),\\
0,&(x,y)=(0,0).
\end{cases}
$$

The bound $|f(x,y)|\le|x|$ establishes continuity at the origin. For nonzero $v=(p,q)$,

$$
D_v f(0,0)=\frac{p^3}{p^2+q^2}.
$$

If a total derivative existed, this map in $v$ would be linear. But $D_{(1,0)}f=1$, $D_{(0,1)}f=0$, whereas $D_{(1,1)}f=1/2$. Additivity fails. Therefore the function is not differentiable at the origin despite continuity and directional derivatives in all directions.

### 12.5.3 Steepest ascent and descent

For every unit vector $v$, Cauchy–Schwarz gives

$$
-\|\nabla f\|\le\nabla f^Tv\le\|\nabla f\|.
$$

When $\nabla f\ne0$, the upper bound is attained by $v=\nabla f/\|\nabla f\|$ and the lower by $v=-\nabla f/\|\nabla f\|$. Hence the gradient points in the steepest first-order ascent direction and its negative points in the steepest first-order descent direction under the Euclidean metric.

This does not claim that moving any distance along the negative gradient always decreases the function. The step must be sufficiently small, or selected by a suitable search.

At $\nabla f=0$, every directional first-order derivative vanishes. That point could be a minimum, maximum, saddle, or a more degenerate stationary point.

### 12.5.4 Level sets and tangent directions

Let $\gamma(t)$ be a differentiable curve lying on the level set $f(x)=c$, so $f(\gamma(t))=c$. The derivative of this identity gives

$$
\nabla f(\gamma(t))^T\gamma'(t)=0.
$$

Thus the nonzero gradient is perpendicular to tangent directions. At a point where the gradient is nonzero, the implicit function theorem (Section 12.8) supplies the local smooth level-set structure.

For $f(x,y)=x^2+4y^2$, the level set through $(2,1)$ has value 8 and normal vector $(4,8)^T$. A tangent vector is $(2,-1)^T$, because $4(2)+8(-1)=0$.

The tangent line is

$$
4(x-2)+8(y-1)=0.
$$

The line approximates the curved level set locally; moving along it may violate the level-set equation at second order.

### 12.5.5 Metric dependence and scaled directions

If distance is measured by $\|v\|_M=\sqrt{v^TMv}$ for symmetric positive definite $M$, the steepest direction under that norm changes. Write $w=M^{1/2}v$. Cauchy–Schwarz gives the steepest descent direction proportional to $-M^{-1}\nabla f$.

This is the mathematical reason why feature scaling, preconditioning and coordinate choice affect descent algorithms. The same objective can produce very different numerical trajectories under different parameter metrics.

## 12.6 The Jacobian: derivatives of vector-valued functions

A scalar cost is rarely the only quantity that matters. A system may have several outputs, each affected by all inputs. The derivative of $F:\mathbb R^n\to\mathbb R^m$ is then represented by its **Jacobian matrix**.

$$
J_F(a)=
\begin{bmatrix}
\partial F_1/\partial x_1 & \cdots & \partial F_1/\partial x_n\\
\vdots & \ddots & \vdots\\
\partial F_m/\partial x_1 & \cdots & \partial F_m/\partial x_n
\end{bmatrix}_{x=a}.
$$

The matrix has $m$ rows and $n$ columns. Rows correspond to outputs, columns to inputs. When $F$ is differentiable,

$$
F(a+h)=F(a)+J_F(a)h+o(\|h\|).
$$

### 12.6.1 Worked example: two inputs, three outputs

Let

$$
F(x,y)=
\begin{bmatrix}
x^2+y\\
xy\\
e^x-y^2
\end{bmatrix}.
$$

Then

$$
J_F(x,y)=
\begin{bmatrix}
2x & 1\\
y & x\\
e^x & -2y
\end{bmatrix}.
$$

At $(0,2)$,

$$
J_F(0,2)=
\begin{bmatrix}
0&1\\
2&0\\
1&-4
\end{bmatrix}.
$$

A perturbation $h=(0.01,-0.02)^T$ predicts the output change

$$
J_F h=
\begin{bmatrix}
-0.02\\
0.02\\
0.09
\end{bmatrix}.
$$

The original output is $(2,0,-3)^T$. Our first-order predicted output is $(1.98,0.02,-2.91)^T$. The actual output equals approximately $(1.9801,0.0198,-2.91035)^T$. The small discrepancies are higher-order terms.

### 12.6.2 Rank and identifiable directions

At a given point, the Jacobian's rank tells us how many independent output directions can be generated to first order. If $v$ lies in its null space, then

$$
J_F(a)v=0.
$$

The perturbation $tv$ produces no first-order output change. This need not mean the function is constant in that direction.

For instance, $F(x,y)=(x,y^2)^T$ has Jacobian $\operatorname{diag}(1,2y)$. At $(0,0)$, perturbations purely in $y$ have no first-order effect, but the second output changes quadratically.

If fitting a model to observations, a rank-deficient residual Jacobian indicates that some parameter combinations are locally indistinguishable at first order. Ill-conditioning can produce a subtler problem: a direction changes the observations only slightly, so small measurement errors can lead to large parameter-estimation errors.

### 12.6.3 Linear maps and derivatives

If $F(x)=Ax+b$ for constant $A\in\mathbb R^{m\times n}$ and $b\in\mathbb R^m$, then $J_F(x)=A$ everywhere, and the linearization is exact. Nonlinear functions generalize linear maps by allowing the local Jacobian to change with the input.

### 12.6.4 Jacobian-vector and vector-Jacobian products

The product

$$
J_F(x)v
$$

is the derivative of the vector output along an input direction $v$. It is often called a **JVP**. The reverse product

$$
J_F(x)^Tu
$$

is the gradient of the scalar function $u^TF(x)$ for a fixed output weight $u$. It is a transposed **VJP** (vector-Jacobian product); a row-oriented convention writes $u^T J_F(x)$.

For $m=n=10^6$, a dense Jacobian has $10^{12}$ entries, which requires about 8 TB of storage using 64-bit floats even before overhead. In many applications, computing only the action of the Jacobian on vectors is far more feasible.

If $F$ is implemented as differentiable elementary operations, forward-mode automatic differentiation naturally propagates a single JVP, while reverse-mode automatic differentiation propagates a VJP through the graph. Neither operation inherently needs the full matrix.

---

## 12.7 The multivariable chain rule

Most real systems are compositions: raw inputs become features, features influence intermediate states, and those states produce costs. The chain rule is the mathematical mechanism for tracing a perturbation through this pipeline.

### 12.7.1 The matrix formulation

Let $F:\mathbb R^n\to\mathbb R^m$ be differentiable at $a$ and $G:\mathbb R^m\to\mathbb R^k$ differentiable at $b=F(a)$. Then $G\circ F$ is differentiable at $a$ and

$$
\boxed{J_{G\circ F}(a)=J_G(F(a))J_F(a).}
$$

The matrix dimensions are

$$
(k\times m)(m\times n)=k\times n.
$$

The order reflects the sequence of operations. A perturbation in the input first passes through $J_F$ and then $J_G$.

**Proof.** Write

$$
F(a+h)=b+Ah+r_F(h),
\qquad
G(b+\eta)=G(b)+B\eta+r_G(\eta).
$$

Here $A=J_F(a)$, $B=J_G(b)$, and each remainder is little-o of its perturbation. Let $\eta=Ah+r_F(h)$. Because $F$ is differentiable, $\|\eta\|=O(\|h\|)$. Substitution gives

$$
G(F(a+h))=G(b)+BAh+Br_F(h)+r_G(\eta).
$$

The last two terms are both $o(\|h\|)$: $B$ is bounded as a linear map, and $r_G(\eta)=o(\|\eta\|)$ with $\|\eta\|=O(\|h\|)$. The derivative is therefore $BA$.

### 12.7.2 Scalar objective after vector transformation

If $G$ is scalar-valued, the gradient chain rule becomes

$$
\nabla_x(G\circ F)(x)=J_F(x)^T\nabla G(F(x)).
$$

Notice the transpose. Gradients are column vectors; Jacobians send input perturbations to output perturbations. The transpose transports output sensitivities backward to input sensitivities.

**Worked example.** Define $u=x+y$ and $v=xy$, and let $L(u,v)=u^2+v^2$. The composed function is

$$
f(x,y)=(x+y)^2+(xy)^2.
$$

At $(x,y)=(1,2)$, $(u,v)=(3,2)$, and

$$
J_F=
\begin{bmatrix}1&1\\2&1\end{bmatrix},
\qquad
\nabla L=\begin{bmatrix}6\\4\end{bmatrix}.
$$

Hence

$$
\nabla f=J_F^T\nabla L
=\begin{bmatrix}1&2\\1&1\end{bmatrix}
\begin{bmatrix}6\\4\end{bmatrix}
=\begin{bmatrix}14\\10\end{bmatrix}.
$$

Direct differentiation gives the same answer.

### 12.7.3 Total derivatives along trajectories

Let $x=x(t)$ be a differentiable trajectory. If $f(x,t)$ also depends explicitly on time,

$$
\frac{d}{dt}f(x(t),t)=\nabla_x f(x(t),t)^Tx'(t)+\frac{\partial f}{\partial t}(x(t),t).
$$

For $f(q,t)=q^2+3t$ and $q(t)=2-t$, the total derivative is $-2(2-t)+3=2t-1$. The explicit partial derivative $f_t=3$ alone does not capture the changing state.

This distinction becomes crucial in dynamical models: the rate of change along a physical or modeled trajectory is usually not simply the partial derivative with respect to time.

### 12.7.4 Computational graph perspective

The previous scalar composition can be decomposed into elementary operations:

~~~text
x ----+---- u = x + y ---- a = u² ---+
      |                             |
      +---- v = x*y ------ b = v² ---+--> L = a + b
      |
y ----+
~~~

Forward mode propagates perturbations. Starting with input direction $(\dot x,\dot y)=(1,0)$ at $(1,2)$,

$$
\dot u=\dot x+\dot y=1,
\qquad
\dot v=y\dot x+x\dot y=2.
$$

Then $\dot a=2u\dot u=6$ and $\dot b=2v\dot v=8$, giving $\dot L=14$.

Reverse mode begins with $\bar L=1$. At the addition, both $\bar a$ and $\bar b$ receive 1. The square operations give $\bar u=2u=6$ and $\bar v=2v=4$. At the inputs,

$$
\bar x=\bar u+y\bar v=14,\qquad
\bar y=\bar u+x\bar v=10.
$$

The bars denote sensitivities of the final scalar output to intermediate quantities. Contributions from multiple paths must be added, not overwritten.

For a differentiable scalar loss with many parameters, one reverse sweep can compute the full gradient at a cost related to evaluating the original computation, though memory for intermediate values, operator implementation, parallelism and checkpointing all affect practical performance. Forward mode is often convenient for a small number of input directions.

### 12.7.5 Derivatives through branches

The chain rule applies to differentiable maps. A computational graph containing a conditional branch may be differentiable within each regime but not at its switching boundary.

Consider $f(x)=\max(0,x)$. Its derivative is zero for $x<0$, one for $x>0$, and does not exist at zero. A software framework may choose a convention at zero, but returning a number does not establish classical differentiability there.

Likewise, a scheduler selecting an integer batch size or a discrete kernel cannot generally be differentiated as though it were a smooth polynomial. Surrogate models or nonsmooth and discrete optimization methods may be needed.

---

## 12.8 Implicit and inverse function theorems

Some relationships specify a constraint rather than an explicit formula. It may not be possible to isolate the dependent variable analytically, but derivatives can still reveal how it changes locally.

### 12.8.1 Implicit differentiation

Suppose $G(x,y)=0$ defines $y=y(x)$ locally. Differentiating gives

$$
G_x+G_y\frac{dy}{dx}=0.
$$

If $G_y\ne0$,

$$
\frac{dy}{dx}=-\frac{G_x}{G_y}.
$$

For $G(x,y)=x^2+y^2-25$, at $(3,4)$,

$$
\frac{dy}{dx}=-\frac{2(3)}{2(4)}=-\frac34.
$$

At $(5,0)$ the denominator vanishes. The circle still exists, but it is not locally a single smooth function $y(x)$ through that point on a full interval of $x$. We might instead express $x$ as a function of $y$.

### 12.8.2 Implicit function theorem

Let $G:U\subseteq\mathbb R^{n+p}\to\mathbb R^p$ be continuously differentiable on an open neighborhood of $(a,b)$. Suppose

$$
G(a,b)=0,\qquad
\det J_yG(a,b)\ne0,
$$

where $J_yG$ is the $p\times p$ Jacobian block with respect to the dependent variables $y$. Then there are neighborhoods on which the solutions near $(a,b)$ can be written uniquely as

$$
y=\varphi(x),\qquad \varphi(a)=b,
$$

with $\varphi$ continuously differentiable. Its derivative is

$$
J_\varphi(x)=-[J_yG(x,\varphi(x))]^{-1}J_xG(x,\varphi(x)).
$$

The theorem guarantees the local function; the derivative formula follows by applying the chain rule to $G(x,\varphi(x))=0$ and solving the resulting linear system. This is a statement of the theorem, not a full proof of its existence and uniqueness part.

**Example.** Let the dependent variables be $u,v$, the independent parameter be $t$, and define

$$
G(t,u,v)=
\begin{bmatrix}
u+v^2-t\\
u^2+v-2t
\end{bmatrix}.
$$

At $(t,u,v)=(0,0,0)$, both residuals vanish. The Jacobian block in $(u,v)$ is the identity at that point and the parameter column is $(-1,-2)^T$. Thus a unique local branch exists and

$$
\begin{bmatrix}u'(0)\\v'(0)\end{bmatrix}
=-I^{-1}\begin{bmatrix}-1\\-2\end{bmatrix}
=\begin{bmatrix}1\\2\end{bmatrix}.
$$

For small $t$, this predicts $(u,v)\approx(t,2t)$ without solving the nonlinear system exactly.

Computationally, use a linear solver rather than explicitly forming the inverse. If $J_yG$ is nearly singular, sensitivity can become very large and the linear solve can be ill-conditioned.

### 12.8.3 Inverse function theorem

Let $F:U\subseteq\mathbb R^n\to\mathbb R^n$ be $C^1$ on an open neighborhood of $a$. If $\det J_F(a)\ne0$, there are neighborhoods of $a$ and $F(a)$ on which $F$ has a $C^1$ inverse, with

$$
J_{F^{-1}}(F(a))=[J_F(a)]^{-1}.
$$

The derivative formula follows by differentiating $F^{-1}(F(x))=x$. The existence assertion is the substantive part of the theorem.

The guarantee is local, not global. For example, $F(x,y)=(e^x\cos y,e^x\sin y)$ has determinant $e^{2x}>0$ everywhere but is not globally injective on $\mathbb R^2$ because increasing $y$ by $2\pi$ leaves its output unchanged.

### 12.8.4 Why these theorems matter for systems

A nonlinear equilibrium model may be written $G(\theta,s)=0$, where $\theta$ is a policy parameter and $s$ is the equilibrium state. Under the implicit function theorem's conditions, the sensitivity of the equilibrium state is

$$
\frac{ds}{d\theta}=-G_s^{-1}G_\theta.
$$

If a loss is $L(\theta,s)$, then its derivative **along the equilibrium branch** is

$$
\frac{dL}{d\theta}=L_\theta+L_s\frac{ds}{d\theta},
$$

where $L_s$ is a row derivative. Ignoring equilibrium response means computing a different derivative.

The assumptions are not automatic: multiple equilibria, nonsmooth transitions, and singular Jacobians may invalidate the formula. Near a bifurcation or regime boundary, local sensitivity may be particularly unreliable.

---

## 12.9 The Hessian: curvature in many directions

Gradients describe the first-order slope. A Hessian describes how that slope changes.

For a scalar-valued twice differentiable $f$,

$$
H_f(x)=\nabla^2 f(x)=
\begin{bmatrix}
\frac{\partial^2 f}{\partial x_1^2}&\cdots&
\frac{\partial}{\partial x_n}\frac{\partial f}{\partial x_1}\\
\vdots&\ddots&\vdots\\
\frac{\partial}{\partial x_1}\frac{\partial f}{\partial x_n}&\cdots&
\frac{\partial^2 f}{\partial x_n^2}
\end{bmatrix}.
$$

It is an $n\times n$ Jacobian of the gradient. Its $ij$ entry is the derivative of the $i$th gradient component with respect to the $j$th coordinate.

For

$$
f(x,y)=3x^2+2xy+y^3,
$$

we obtain

$$
\nabla f=\begin{bmatrix}6x+2y\\2x+3y^2\end{bmatrix},
\qquad
H_f=\begin{bmatrix}6&2\\2&6y\end{bmatrix}.
$$

At $(1,2)$ the Hessian is $\begin{bmatrix}6&2\\2&12\end{bmatrix}$. The mixed entries quantify coupling; they indicate whether changing one variable alters the gradient with respect to another.

### 12.9.1 Why mixed partials usually agree

**Clairaut–Schwarz theorem.** If the mixed second partial derivatives are continuous on a neighborhood of a point (with the relevant first derivatives defined there), then the mixed partials at the point are equal.

A useful proof considers the rectangular difference

$$
R=f(x+h,y+k)-f(x+h,y)-f(x,y+k)+f(x,y).
$$

For positive $h,k$, the fundamental theorem of calculus applied twice gives

$$
R=\int_x^{x+h}\int_y^{y+k} f_{xy}(s,t)\,dt\,ds.
$$

Applying the single-variable fundamental theorem in the opposite sequence gives

$$
R=\int_y^{y+k}\int_x^{x+h}f_{yx}(s,t)\,ds\,dt.
$$

Dividing by $hk$ and letting $h,k\downarrow0$, continuity makes the two averages converge to $f_{xy}(x,y)$ and $f_{yx}(x,y)$, respectively. Their equality follows.

Under the usual $C^2$ assumption (continuous second partial derivatives), the Hessian is symmetric.

Continuity cannot be casually omitted. Define

$$
f(x,y)=
\begin{cases}
xy(x^2-y^2)/(x^2+y^2),&(x,y)\ne(0,0),\\
0,&(x,y)=(0,0).
\end{cases}
$$

Along the line $x=0$, $f_x(0,y)=-y$. Along $y=0$, $f_y(x,0)=x$. Therefore $f_{xy}(0,0)=-1$ and $f_{yx}(0,0)=1$. Both exist but differ. This function does not satisfy the continuity hypotheses.

### 12.9.2 Directional curvature

Given a fixed direction $v$, define the one-dimensional restriction $\phi(t)=f(x+tv)$. For $C^2$ functions,

$$
\phi'(t)=\nabla f(x+tv)^Tv,
\qquad
\phi''(t)=v^TH_f(x+tv)v.
$$

At $t=0$ the value $v^TH_f(x)v$ is the curvature along $v$. If $v$ is a unit vector it is curvature per squared unit distance in this particular sense (not the geometric curvature of a graph in differential geometry).

Let $H=\begin{bmatrix}4&1\\1&2\end{bmatrix}$. The curvature along $e_1$ is 4 and along $e_2$ is 2. Along $v=(1,1)^T/\sqrt2$, it is

$$
v^THv=\frac12(4+1+1+2)=4.
$$

Along $w=(1,-1)^T/\sqrt2$, the curvature is 2. A single coordinate second derivative does not reveal the entire landscape.

### 12.9.3 Eigenvalues and the sign of curvature

For a symmetric Hessian, use the spectral theorem from Chapter 8:

$$
H=Q\Lambda Q^T,
$$

with orthogonal $Q$ and diagonal $\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_n)$. For $z=Q^Tv$,

$$
v^THv=\sum_i\lambda_i z_i^2.
$$

The eigenvectors give principal curvature directions, while eigenvalues give their signed curvature.

| Hessian property | Eigenvalues | Directional quadratic behavior |
|---|---|---|
| Positive definite (PD) | All positive | Positive in every nonzero direction |
| Positive semidefinite (PSD) | All nonnegative | Nonnegative in every direction |
| Negative definite (ND) | All negative | Negative in every nonzero direction |
| Negative semidefinite (NSD) | All nonpositive | Nonpositive in every direction |
| Indefinite | Both positive and negative | Increases in some directions, decreases in others |

For a symmetric $2\times2$ matrix $H=\begin{bmatrix}a&b\\b&c\end{bmatrix}$, positive definiteness is equivalent to $a>0$ and $ac-b^2>0$ (complete the square or use Sylvester's criterion). For classification in larger dimensions, determinant sign alone is insufficient.

### 12.9.4 Large Hessians and matrix-free curvature

A Hessian can require $O(n^2)$ storage. Often the desired quantity is only

$$
H_f(x)v=D(\nabla f)(x)[v].
$$

This Hessian-vector product (HVP) can be obtained as a JVP of the gradient, or through appropriate compositions of automatic differentiation. It is fundamental to matrix-free algorithms and curvature diagnostics.

For numerical approximation,

$$
H_f(x)v\approx\frac{\nabla f(x+hv)-\nabla f(x-hv)}{2h}.
$$

This uses two gradient evaluations, regardless of dimension, but inherits gradient approximation error and numerical cancellation if the gradient is computed inaccurately.

---

## 12.10 Multivariable Taylor expansions

### 12.10.1 First-order approximation revisited

Differentiability at $x$ means

$$
f(x+h)=f(x)+\nabla f(x)^Th+o(\|h\|).
$$

The linear model captures the immediate change but treats the gradient as constant over the perturbation.

If the Hessian is continuous and its operator norm is bounded by $M$ along the segment from $x$ to $x+h$, there is a quantitative error bound:

$$
|f(x+h)-f(x)-\nabla f(x)^Th|
\le\frac M2\|h\|^2.
$$

To derive it, restrict $f$ to $\phi(t)=f(x+th)$ for $0\le t\le1$ and apply the scalar Taylor formula with integral remainder:

$$
f(x+h)=f(x)+\nabla f(x)^Th
+\int_0^1(1-t)h^TH_f(x+th)h\,dt.
$$

The bound follows from $|h^THh|\le\|H\|_2\|h\|^2$ and $\int_0^1(1-t)dt=1/2$.

### 12.10.2 Second-order approximation

For $f\in C^2$,

$$
\boxed{
f(x+h)=f(x)+\nabla f(x)^Th+
\frac12h^TH_f(x)h+o(\|h\|^2).
}
$$

Indeed, subtract the term $\frac12h^TH_f(x)h$ from the integral remainder above. The remainder magnitude divided by $\|h\|^2$ is at most

$$
\frac12\sup_{0\le t\le1}\|H_f(x+th)-H_f(x)\|_2,
$$

which tends to zero by continuity at $x$.

If the Hessian is Lipschitz on the segment with constant $L_H$,

$$
\|H_f(u)-H_f(v)\|_2\le L_H\|u-v\|,
$$

then the second-order approximation has the stronger bound

$$
|R_2|\le L_H\|h\|^3\int_0^1t(1-t)dt
=\frac{L_H}{6}\|h\|^3.
$$

Without the stronger smoothness condition, claiming a cubic remainder is unjustified.

### 12.10.3 Worked example: the interaction term

Return to $f(x,y)=3x^2+2xy+y^3$ at $(1,2)$. The function value is 15, the gradient is $(10,14)^T$, and the Hessian is $\begin{bmatrix}6&2\\2&12\end{bmatrix}$.

Choose $h=(0.1,-0.2)^T$.

The first-order estimate is

$$
15+10(0.1)+14(-0.2)=13.2.
$$

The second-order contribution is

$$
\frac12\left(6(0.1)^2+4(0.1)(-0.2)+12(-0.2)^2\right)
=\frac12(0.06-0.08+0.48)=0.23.
$$

The second-order estimate is 13.43. Direct evaluation at $(1.1,1.8)$ yields

$$
3(1.1)^2+2(1.1)(1.8)+(1.8)^3
=3.63+3.96+5.832=13.422.
$$

The second-order error is 0.008 in magnitude, exactly the omitted cubic magnitude $|(-0.2)^3|$. The first-order error magnitude is 0.222.

Notice that the coefficient of the interaction in $\frac12h^THh$ is $H_{12}$, not $H_{12}/2$, because both symmetric off-diagonal terms appear in the matrix product.

### 12.10.4 Multi-index notation

For higher-order multivariable derivatives, a **multi-index** $\alpha=(\alpha_1,\ldots,\alpha_n)$ consists of nonnegative integers. Define

$$
|\alpha|=\sum_i\alpha_i,\qquad
\alpha!=\prod_i\alpha_i!,\qquad
h^\alpha=\prod_i h_i^{\alpha_i},
$$

and $D^\alpha f=\partial^{|\alpha|}f/\partial x_1^{\alpha_1}\cdots\partial x_n^{\alpha_n}$, assuming enough continuous derivatives to interchange the order.

The order-$p$ Taylor polynomial is

$$
T_p(x,h)=\sum_{|\alpha|\le p}\frac{D^\alpha f(x)}{\alpha!}h^\alpha.
$$

For two variables through degree two this is

$$
f(x,y)+f_xu+f_yv+\frac12f_{xx}u^2+f_{xy}uv+\frac12f_{yy}v^2.
$$

In high dimensions, the number of monomials of degree at most $p$ is $\binom{n+p}{p}$. This combinatorial growth illustrates why algorithms commonly use only low-order derivatives or structured derivative products.

---

## 12.11 Stationary points and unconstrained optimization

We now have the mathematical tools to describe a landscape. How do we use them to find a desirable decision?

### 12.11.1 First-order necessary condition

Consider minimizing $f:U\to\mathbb R$ over open $U\subseteq\mathbb R^n$. A point $x^*$ is a local minimizer if there exists $r>0$ such that $f(x^*)\le f(x)$ for all feasible $x$ within distance $r$.

**Theorem.** If $f$ is differentiable at an interior local minimizer $x^*$, then $\nabla f(x^*)=0$.

If the gradient were nonzero, $v=-\nabla f(x^*)$ would satisfy

$$
D_v f(x^*)=-\|\nabla f(x^*)\|^2<0.
$$

For sufficiently small positive $t$, differentiability would yield $f(x^*+tv)<f(x^*)$, contradicting local minimality. The point is interior, so a sufficiently small step remains feasible.

A point where $\nabla f=0$ is stationary. This condition is necessary for the stated class of minima, but not sufficient.

### 12.11.2 Second-order necessary and sufficient conditions

For twice continuously differentiable $f$, if $x^*$ is an interior local minimizer then its Hessian is positive semidefinite. Restrict to any line through $x^*$; the one-dimensional second derivative test supplies $\phi''(0)=v^TH_f(x^*)v\ge0$. This must hold for every direction.

Conversely, if $\nabla f(x^*)=0$ and $H_f(x^*)$ is positive definite, then $x^*$ is a strict local minimizer. To prove this, let $\mu>0$ be the smallest Hessian eigenvalue at $x^*$. For all $h$,

$$
h^TH_f(x^*)h\ge\mu\|h\|^2.
$$

By Taylor's theorem,

$$
f(x^*+h)-f(x^*)
\ge\frac{\mu}2\|h\|^2+o(\|h\|^2).
$$

For sufficiently small nonzero $h$, the right-hand side is at least $\mu\|h\|^2/4>0$. The negative definite case gives a strict local maximum by applying the argument to $-f$.

An indefinite Hessian at a stationary point implies a saddle: choose directions with positive and negative quadratic forms; sufficiently small steps give both increases and decreases.

### 12.11.3 Examples and inconclusive cases

| Function | Gradient at $(0,0)$ | Hessian there | Classification |
|---|---|---|---|
| $x^2+y^2$ | Zero | $2I$ | Strict global minimum |
| $-x^2-y^2$ | Zero | $-2I$ | Strict global maximum |
| $x^2-y^2$ | Zero | $\operatorname{diag}(2,-2)$ | Saddle |
| $x^4+y^4$ | Zero | Zero matrix | Strict global minimum |
| $x^3+y^4$ | Zero | Zero matrix | Neither min nor max |

The Hessian test is inconclusive when it is merely semidefinite and not definite. Consider $f(x,y)=x^2+y^4$ and $g(x,y)=x^2-y^4$. Both have the same gradient and Hessian at the origin; the former has a strict minimum, the latter a saddle. Higher-order terms decide behavior along flat directions.

### 12.11.4 A bridge to convexity

A scalar function on a convex domain is convex if

$$
f((1-t)x+ty)\le(1-t)f(x)+tf(y)
\quad\text{for }0\le t\le1.
$$

The restriction to every line segment is a convex one-variable function. For $C^2$ functions on an open convex domain, convexity is equivalent to $H_f(x)\succeq0$ at every point. One direction uses nonnegative second derivatives of all line restrictions; the reverse uses the one-variable result that a nonnegative second derivative yields a convex function.

For differentiable convex $f$, the supporting inequality is

$$
f(y)\ge f(x)+\nabla f(x)^T(y-x).
$$

To see this, apply convexity to the point $x+t(y-x)$, subtract $f(x)$, divide by $t>0$ and let $t\downarrow0$.

A stationary point of a differentiable convex function is consequently a global minimum. Strict convexity permits at most one minimizer. Positive definite Hessian everywhere on an open convex domain implies strict convexity, but positive definiteness everywhere is not necessary for strict convexity, as $f(x)=x^4$ shows.

These are foundational calculus connections. Volume II will study convex sets, duality and convexity in much more detail.

### 12.11.5 Worked quadratic optimization problem

Revisit our opening cost:

$$
J(x,y)=10-4x-6y+2x^2+xy+3y^2.
$$

Find the stationary point:

$$
\nabla J=\begin{bmatrix}-4+4x+y\\-6+x+6y\end{bmatrix}=0.
$$

The linear system

$$
\begin{bmatrix}4&1\\1&6\end{bmatrix}
\begin{bmatrix}x\\y\end{bmatrix}
=\begin{bmatrix}4\\6\end{bmatrix}
$$

gives $x=18/23$, $y=20/23$. The Hessian $H$ has leading entry 4 and determinant 23, so it is positive definite everywhere. This is the unique global minimizer on $\mathbb R^2$; both coordinates also lie in $[0,1]$.

The cost is $10-\frac12(4x+6y)=134/23\approx5.8261$. Because this is a quadratic,

$$
J(z)-J(z^*)=\frac12(z-z^*)^TH(z-z^*),
$$

with $z=(x,y)^T$. This identity provides a global certificate rather than relying on sampling a graph.

### 12.11.6 Gradient descent and Newton's method as applications

Gradient descent iterates

$$
x_{k+1}=x_k-\alpha_k\nabla f(x_k)
$$

with a positive step size $\alpha_k$. If $\nabla f$ is $L$-Lipschitz along the update segment, the Taylor bound (or integration of the gradient along the segment) gives

$$
f(x-\alpha g)\le f(x)-\alpha(1-L\alpha/2)\|g\|^2.
$$

For $g=\nabla f(x)\ne0$ and $0<\alpha<2/L$, the value decreases. The bound is not applicable without the Lipschitz assumption or a feasible segment.

Newton's method for a stationary point solves the local model

$$
H_f(x_k)p_k=-\nabla f(x_k),\qquad x_{k+1}=x_k+p_k.
$$

When the Hessian is positive definite, the Newton step minimizes the local quadratic model. If the Hessian is singular or indefinite, the solve can fail or produce a direction unsuitable for minimization. Even with a good local Hessian, a full Newton step can overshoot on a general nonlinear objective; damping, line search and trust regions address this issue.

For our exact quadratic, the Hessian is constant and nonsingular; one full Newton step from any starting point reaches the solution. That special fact should not be generalized to arbitrary nonlinear systems.

---

## 12.12 Equality constraints and Lagrange multipliers

Real decisions must satisfy resource constraints. A gradient can point toward a desirable improvement that is physically infeasible.

### 12.12.1 Tangent-space reasoning

Suppose we minimize $f(x)$ subject to one smooth equality constraint $g(x)=0$. At a feasible point $x^*$ with $\nabla g(x^*)\ne0$, tangent vectors $v$ satisfy

$$
\nabla g(x^*)^Tv=0.
$$

The nonzero-gradient assumption and the implicit function theorem ensure that the local feasible level set is smooth and every vector in this kernel is realized as the tangent of a differentiable feasible curve. At a local constrained optimum, the derivative of $f$ along every such curve must vanish:

$$
\nabla f(x^*)^Tv=0\quad\text{for all feasible tangent }v.
$$

Therefore the objective gradient is orthogonal to the tangent space. The normal space is spanned by $\nabla g(x^*)$, hence there exists a scalar $\lambda$ such that

$$
\nabla f(x^*)+\lambda\nabla g(x^*)=0.
$$

This is the Lagrange multiplier condition using the sign convention

$$
\mathcal L(x,\lambda)=f(x)+\lambda g(x).
$$

We solve $\nabla_x\mathcal L=0$ together with $g(x)=0$. Another convention uses $f-\lambda g$; the solution $x^*$ is unchanged, but the reported multiplier has opposite sign.

### 12.12.2 Worked example: allocating a fixed resource

Suppose two normalized resource allocations $x,y$ must sum to 1, and cost is

$$
f(x,y)=2x^2+y^2,\qquad x+y=1.
$$

Define $g=x+y-1$ and $\mathcal L=2x^2+y^2+\lambda(x+y-1)$. The conditions are

$$
4x+\lambda=0,\quad 2y+\lambda=0,\quad x+y=1.
$$

Thus $y=2x$, $x=1/3$, $y=2/3$, $\lambda=-4/3$. The cost is $2/3$.

Substitution $y=1-x$ gives $f=3x^2-2x+1$, a strictly convex quadratic with its minimum at $x=1/3$. This independently verifies the constrained optimum. Both variables are nonnegative, so explicitly adding nonnegativity would not change the answer in this particular example.

### 12.12.3 Interpreting a multiplier

Replace the constraint by $x+y=B$. Solving yields $x=B/3$, $y=2B/3$ and the optimal value $V(B)=2B^2/3$ for $B>0$. The multiplier is $\lambda=-4B/3$. Hence

$$
V'(B)=4B/3=-\lambda.
$$

The multiplier measures local sensitivity of the optimal value to the right-hand side in this regular example, with sign determined by the convention. It does not always represent a positive price or benefit; here the equality forces the allocation of $B$, and allocating more increases the specified cost.

The envelope rule that generally relates multipliers to value-function derivatives has additional regularity requirements. Do not assume differentiability of the optimal value across changing active sets or nonunique optima.

### 12.12.4 Multiple equality constraints

Let $g:\mathbb R^n\to\mathbb R^p$ collect $p$ equality constraints, with $p\le n$. Assume $J_g(x^*)$ has full row rank. The Lagrangian is

$$
\mathcal L(x,\lambda)=f(x)+\lambda^Tg(x),
\qquad \lambda\in\mathbb R^p.
$$

At a regular local minimum,

$$
\nabla f(x^*)+J_g(x^*)^T\lambda=0,
\qquad g(x^*)=0.
$$

The Jacobian rows span the constraint-normal space, while its null space represents first-order tangent directions.

For a full-row-rank linear constraint $Ax=b$, feasible directions are in $\ker A$. The Euclidean orthogonal projection onto this null space is

$$
P=I-A^T(AA^T)^{-1}A.
$$

It is symmetric and idempotent, and $AP=0$. Projecting $-\nabla f$ gives the steepest descent component that preserves the linear equality to first order and, for a linear constraint, preserves it exactly for any step from a feasible point.

For nonlinear constraints, a tangent step generally introduces second-order constraint violation. Projection back onto the nonlinear feasible set or a more advanced algorithm may be required.

### 12.12.5 Why regularity matters

Minimize $f(x)=x$ subject to $g(x)=x^2=0$. The only feasible point is zero, so it is a global minimizer. However $f'(0)=1$, $g'(0)=0$, and the equation $1+\lambda(0)=0$ is impossible.

The multiplier condition fails because the constraint gradient is zero. This is not a contradiction of the theorem, whose regularity assumption is violated. Constraint qualifications become central in general constrained optimization.

### 12.12.6 Preview: boundaries and inequalities

Consider minimizing $f(x)=x^2$ on $[1,3]$. The minimum occurs at $x=1$, where $f'(1)=2\ne0$. The negative derivative direction would leave the feasible region. Therefore the unconstrained condition $\nabla f=0$ is not necessary at this boundary point.

For smooth inequalities, the Karush–Kuhn–Tucker conditions generalize multiplier reasoning using feasible directions, nonnegative multipliers for appropriately signed inequalities, primal feasibility and complementary slackness, under constraint qualifications. We reserve the theorem, derivations and algorithms for Volume II.

For nonlinear equality constraints, second-order tests involve the Hessian of the Lagrangian restricted to tangent directions, not simply the Hessian of $f$ on all of $\mathbb R^n$. A curved constraint can affect second-order behavior even when the objective Hessian is zero.

---

## 12.13 Multiple integrals and accumulated quantities

Chapter 11 accumulated a scalar rate along one independent variable. Now consider a quantity distributed throughout a region: heat across a chip surface, mass within a volume, or probability across multiple uncertain variables.

### 12.13.1 Double Riemann sums

Let $f(x,y)$ be continuous on the rectangle $R=[a,b]\times[c,d]$. Partition each axis into subintervals and form rectangular cells with side lengths $\Delta x_i$, $\Delta y_j$. Pick $(\xi_{ij},\eta_{ij})$ in each cell.

$$
S=\sum_i\sum_j f(\xi_{ij},\eta_{ij})\Delta x_i\Delta y_j.
$$

The limit as the mesh in both directions goes to zero is

$$
\iint_R f(x,y)\,dA.
$$

The area element is denoted $dA=dx\,dy$ in Cartesian coordinates. The product of widths is essential: if $f$ is watts per square meter, integrating over area gives watts.

The same compactness and uniform continuity argument as in Chapter 11 establishes existence for continuous functions on rectangles: bound the oscillation of $f$ on each sufficiently small cell and multiply by its area. Summing all cell areas gives the rectangle's area.

For $f=1$, the integral is the region's area. For nonnegative $f$, it can be interpreted as the volume between the surface $z=f(x,y)$ and the horizontal plane over the region.

### 12.13.2 Iterated integrals

For continuous $f$ on a rectangle, Fubini's theorem gives

$$
\iint_R f(x,y)\,dA
=\int_a^b\left(\int_c^d f(x,y)\,dy\right)dx
=\int_c^d\left(\int_a^b f(x,y)\,dx\right)dy.
$$

Conceptually, integrate along a slice, then accumulate the slice totals across the other axis. Continuity on a compact rectangle is a sufficient hypothesis here; more general versions require integrability conditions. For unbounded or discontinuous functions, changing integration order without checking applicability may be invalid.

**Example.** Integrate $f(x,y)=2x+y$ over $[0,1]\times[0,2]$.

For fixed $x$,

$$
\int_0^2(2x+y)\,dy=4x+2.
$$

Then

$$
\int_0^1(4x+2)\,dx=4.
$$

Reverse the order: $\int_0^1(2x+y)\,dx=1+y$, then $\int_0^2(1+y)\,dy=4$.

### 12.13.3 Nonrectangular regions

Let $D=\{(x,y):0\le x\le1,\ 0\le y\le x\}$. This is the triangle below the line $y=x$ in the unit square.

$$
\iint_D xy\,dA
=\int_0^1\int_0^x xy\,dy\,dx.
$$

The inner integral is $x^3/2$; the outer integral is $1/8$.

Reversing the order requires rewriting the geometry:

$$
0\le y\le1,\quad y\le x\le1.
$$

Thus

$$
\int_0^1\int_y^1xy\,dx\,dy
=\int_0^1\frac{y(1-y^2)}2\,dy
=\frac18.
$$

The inner bounds are functions of the outer variable. Swapping only the differential symbols is incorrect.

For piecewise smooth bounded regions such as this triangle, the integral can be defined by extending the integrand by zero over an enclosing rectangle. The boundary curves here have zero area and do not disturb integrability.

### 12.13.4 Triple integrals and marginalization

A triple integral

$$
\iiint_D \rho(x,y,z)\,dV
$$

can represent total mass if $\rho$ is mass density. For a rectangular box and continuous $\rho$, it is computed by iterated integration in three variables. If $\rho$ is constant, the result is density times volume.

A joint density $p(x,y)$ on a region must be nonnegative and integrate to 1. Its marginal density in $x$ is obtained by integrating out $y$:

$$
p_X(x)=\int p(x,y)\,dy.
$$

For example, let $p(x,y)=2$ on the unit triangle $0\le y\le x\le1$, and zero elsewhere. Its integral is $2\int_0^1 x\,dx=1$. For $0\le x\le1$, $p_X(x)=2x$, and

$$
\mathbb E[X]=\int_0^1 x(2x)\,dx=\frac23.
$$

The corresponding marginal in $y$ is $2(1-y)$ on $[0,1]$. Neither marginal alone captures the joint dependence. We will revisit joint distributions systematically in the probability chapters and Volume III.

---

## 12.14 Change of variables and the Jacobian determinant

In one dimension, substitution scales the differential by a derivative. In higher dimensions, the scale factor is determined by how a linear map transforms area or volume.

### 12.14.1 Local area scaling

Consider the linear map

$$
T(u,v)=(2u+v,u+3v).
$$

Its Jacobian is

$$
J_T=\begin{bmatrix}2&1\\1&3\end{bmatrix}.
$$

A unit square maps to a parallelogram spanned by the columns of the matrix, with area $|2\cdot3-1\cdot1|=5$. More generally, a linear map in $\mathbb R^n$ scales $n$-dimensional volume by the absolute determinant.

For nonlinear $T$, nearby perturbations approximately follow its local Jacobian, so infinitesimal areas are locally scaled by $|\det J_T|$.

### 12.14.2 Change-of-variables theorem

For a sufficiently regular one-to-one continuously differentiable coordinate transformation $T$ between open regions of the same dimension, with nonzero Jacobian determinant, and an integrable $f$ satisfying the change-of-variables theorem's conditions,

$$
\int_{T(D)}f(x)\,dx
=\int_Df(T(u))|\det J_T(u)|\,du.
$$

The absolute value is needed because orientation reversal changes determinant sign but not volume. For domains with boundaries one can work with their interiors and include the boundaries when they have zero volume. We use this theorem without reproducing its full measure-theoretic proof.

For transformations that cover the same region multiple times, a naïve application may double-count. Check the injectivity of the map, except for allowable negligible sets, and transform the region as well as the integrand.

### 12.14.3 Polar coordinates

Set

$$
x=r\cos\theta,\qquad y=r\sin\theta.
$$

Then

$$
J_T=\begin{bmatrix}
\cos\theta&-r\sin\theta\\
\sin\theta&r\cos\theta
\end{bmatrix},
\qquad \det J_T=r.
$$

For $r\ge0$,

$$
dA=r\,dr\,d\theta.
$$

The polar mapping is singular at $r=0$ and periodic in angle; restricting to a full angular interval without repeating its endpoints covers the disk except for boundary conventions of zero area.

Find the integral of $x^2+y^2$ over a disk of radius $R>0$:

$$
\iint_{x^2+y^2\le R^2}(x^2+y^2)\,dA
=\int_0^{2\pi}\int_0^Rr^2\,r\,dr\,d\theta
=\frac{\pi R^4}{2}.
$$

The extra $r$ is the Jacobian factor. Forgetting it would integrate using the wrong measure. Geometrically, a polar cell's arc width is approximately $r\,d\theta$, so its area is approximately $r\,dr\,d\theta$.

### 12.14.4 Cylindrical and spherical coordinates

In cylindrical coordinates, $(x,y,z)=(r\cos\theta,r\sin\theta,z)$ and $dV=r\,dr\,d\theta\,dz$.

For spherical coordinates, use $\rho$ for distance from the origin, $\theta$ for azimuth in the horizontal plane, and $\phi$ for the angle down from the positive $z$-axis:

$$
(x,y,z)=(\rho\sin\phi\cos\theta,\rho\sin\phi\sin\theta,\rho\cos\phi).
$$

With $\rho\ge0$, $0\le\theta<2\pi$, $0\le\phi\le\pi$, the absolute Jacobian determinant is $\rho^2\sin\phi$. This can be obtained from the scalar triple product of the three coordinate partial derivative vectors. They are mutually orthogonal and have lengths $1$, $\rho\sin\phi$, and $\rho$, respectively.

The volume of a radius-$R$ ball is then

$$
\int_0^{2\pi}\int_0^\pi\int_0^R
\rho^2\sin\phi\,d\rho\,d\phi\,d\theta
=2\pi\cdot2\cdot\frac{R^3}{3}=\frac43\pi R^3.
$$

Coordinate conventions vary across books, so always define the angles before using a memorized Jacobian.

### 12.14.5 Transforming a probability density

Suppose a random vector $U$ has density $p_U$ and $X=T(U)$ under a regular bijective transformation. Probability of corresponding regions must agree:

$$
p_X(x)=p_U(T^{-1}(x))|\det J_{T^{-1}}(x)|.
$$

For an invertible linear transformation $X=AU+b$, this becomes

$$
p_X(x)=\frac{p_U(A^{-1}(x-b))}{|\det A|}.
$$

Expansion of volume reduces density and contraction raises density. This change-of-variables principle is fundamental to probability, transformations of random variables and generative modeling. It is not enough simply to substitute the inverse into the original density.

---

## 12.15 Vector calculus: fields, flux and circulation

A vector field assigns a vector to each point in a domain. A fluid velocity field, for example, associates a velocity with each spatial location rather than a single scalar. This section introduces three operators that describe local field behavior, and the integral theorems that connect local changes to global quantities.

### 12.15.1 Gradient fields and line integrals

Let $\gamma:[a,b]\to\mathbb R^n$ be a piecewise continuously differentiable curve. For a continuous vector field $F$ defined along it, the work-type line integral is

$$
\int_\gamma F\cdot dx=\int_a^b F(\gamma(t))^T\gamma'(t)\,dt.
$$

It sums the component of the field in the direction of motion. Reversing the path reverses the sign. For force measured in newtons and displacement in meters, the result is work in joules.

For a scalar field $q$, the arc-length integral is instead

$$
\int_\gamma q\,ds=\int_a^b q(\gamma(t))\|\gamma'(t)\|\,dt.
$$

It is independent of orientation. These two line integrals represent different kinds of accumulation.

If $F=\nabla\phi$ for some continuously differentiable scalar potential $\phi$, then by the chain rule and fundamental theorem of calculus,

$$
\int_\gamma \nabla\phi\cdot dx
=\phi(\gamma(b))-\phi(\gamma(a)).
$$

Such fields are conservative: their work-type integrals depend only on the endpoints. Integrating around any closed curve gives zero.

**Example.** Let $F(x,y)=(2x,2y)^T=\nabla(x^2+y^2)$. Every piecewise smooth path from $(0,0)$ to $(1,2)$ has work integral 5. This does not depend on whether the path is a straight line or two orthogonal segments.

### 12.15.2 Divergence

For a differentiable vector field $F:\mathbb R^n\to\mathbb R^n$,

$$
\nabla\cdot F=\sum_{i=1}^n\frac{\partial F_i}{\partial x_i}
=\operatorname{tr}(J_F).
$$

The divergence is scalar. It describes net outward flux per unit volume in the small-volume limit, assuming the relevant smoothness.

In two dimensions, $F(x,y)=(x,y)^T$ points outward from the origin. Its divergence is $1+1=2$. The field $F(x,y)=(-y,x)^T$ rotates around the origin and has zero divergence.

A zero divergence at a point does not imply the field itself is zero. It indicates local flux balance.

### 12.15.3 Curl

For a $C^1$ vector field $F=(P,Q,R)^T$ in three dimensions,

$$
\nabla\times F=
\begin{bmatrix}
R_y-Q_z\\
P_z-R_x\\
Q_x-P_y
\end{bmatrix}.
$$

Curl measures local circulation density. For the planar field $F(x,y,z)=(-y,x,0)^T$, the curl is $(0,0,2)^T$, despite its divergence being zero.

For a $C^2$ scalar potential, $\nabla\times(\nabla\phi)=0$ by equality of mixed partial derivatives. Conversely, under suitable domain assumptions (for example, a simply connected open region in $\mathbb R^3$ with $C^1$ field), zero curl implies existence of a potential.

The domain condition matters. On the punctured plane,

$$
F(x,y)=\frac1{x^2+y^2}(-y,x)^T
$$

has planar curl zero away from the origin. But on the unit circle $\gamma(t)=(\cos t,\sin t)$ for $0\le t\le2\pi$, $F(\gamma(t))=\gamma'(t)$ and the line integral is $2\pi$. It cannot be a global gradient field on this domain. A hole changes which global conclusions follow from local derivative information.

### 12.15.4 Laplacian

For a twice continuously differentiable scalar field,

$$
\Delta f=\nabla\cdot\nabla f=\sum_i f_{x_i x_i}=\operatorname{tr}(H_f).
$$

This scalar operator plays a major role in diffusion, electrostatics and heat equations. For $f(x,y)=x^2+3y^2$, its Laplacian is $2+6=8$.

An objective's Laplacian alone does not determine convexity. The Hessian of $f(x,y)=3x^2-y^2$ has trace 4 but is indefinite.

### 12.15.5 Surface integrals and global identities

For a regularly parameterized oriented surface $r(u,v)\in\mathbb R^3$, the surface area element is

$$
dS=\|r_u\times r_v\|\,du\,dv.
$$

The flux of a vector field through the surface is

$$
\iint_S F\cdot n\,dS
=\iint_D F(r(u,v))\cdot(r_u\times r_v)\,du\,dv
$$

when the chosen parameterization agrees with the specified orientation (and represents the surface once, modulo permissible seams). The cross product converts the parameter-area element into an oriented surface-area vector.

Three cornerstone theorems relate local derivatives to global integrals. We state them for suitably smooth fields and bounded, appropriately oriented, piecewise smooth domains or surfaces. Full proofs and weaker regularity conditions are beyond our present scope.

| Theorem | Identity | Interpretation |
|---|---|---|
| Green's theorem (circulation form) | $\oint_{\partial D}P\,dx+Q\,dy=\iint_D(Q_x-P_y)\,dA$ | Planar circulation equals accumulated planar curl |
| Divergence theorem | $\iint_{\partial V}F\cdot n\,dS=\iiint_V\nabla\cdot F\,dV$ | Outward boundary flux equals accumulated divergence |
| Stokes' theorem | $\oint_{\partial S}F\cdot dx=\iint_S(\nabla\times F)\cdot n\,dS$ | Boundary circulation equals curl flux |

In Green's circulation formula $\partial D$ has positive orientation (region on the left as its boundary is traversed). In the divergence theorem $n$ is the outward unit normal. In Stokes' theorem the boundary orientation is consistent with the chosen surface normal via the right-hand rule.

**Example.** Let $F(x,y,z)=(x,y,z)^T$ over a sphere of radius $R>0$. Since $\nabla\cdot F=3$, its outward flux is

$$
3\cdot\frac43\pi R^3=4\pi R^3.
$$

Independently, $F\cdot n=R$ at every point on the sphere, whose surface area is $4\pi R^2$. The same flux is obtained.

These theorems generalize the intuition of the fundamental theorem of calculus: aggregate a suitable local derivative over a domain and obtain a corresponding boundary quantity. They form a bridge to conservation laws and partial differential equations.

---

## 12.16 Case study: sensitivity of a runtime objective

Consider a synthetic fluid approximation of an inference runtime. Let $b,c$ denote continuous normalized batching and chunking control parameters. The purpose of the model is mathematical instruction, not a claim about the true performance of any inference engine.

Define residuals relative to desired latency and energy targets:

$$
r(b,c)=
\begin{bmatrix}
2b+c-3\\
b+2c-3\\
bc-1
\end{bmatrix}.
$$

The first two terms model interacting linear effects; the third models a nonlinear interaction. We assume all residuals have been made dimensionless and comparable, for example by dividing measurement errors by chosen scales. Let

$$
L(b,c)=\frac12\|r(b,c)\|_2^2.
$$

### 12.16.1 Gradient and Hessian of least squares

For general differentiable $r:\mathbb R^n\to\mathbb R^m$ and $L(x)=\frac12r(x)^Tr(x)$, the differential is

$$
dL=r^Tdr=r^TJ_r\,dx,
$$

or, with column gradients,

$$
\boxed{\nabla L=J_r^Tr.}
$$

Differentiating the sum $\frac12\sum_i r_i^2$ again yields

$$
H_L=J_r^TJ_r+\sum_{i=1}^m r_iH_{r_i}.
$$

The first term is positive semidefinite since $v^TJ_r^TJ_rv=\|J_rv\|^2$. The second may be indefinite. A sum of squares is not automatically convex if the residuals are nonlinear.

The **Gauss–Newton approximation** drops the second term. It is exact when residuals are affine or when all residuals vanish at the point. It can be useful near a small-residual solution, but small residual magnitude alone is not enough if residual Hessians are large.

### 12.16.2 Evaluate a concrete operating point

At $(b,c)=(0,1)$,

$$
r=\begin{bmatrix}-2\\-1\\-1\end{bmatrix},
\quad
J_r=\begin{bmatrix}
2&1\\1&2\\1&0
\end{bmatrix}.
$$

The objective is $L=3$, and the gradient is

$$
\nabla L=J_r^Tr=\begin{bmatrix}-6\\-4\end{bmatrix}.
$$

The Gauss–Newton matrix is

$$
J_r^TJ_r=\begin{bmatrix}6&4\\4&5\end{bmatrix}.
$$

Only the third residual has nonzero Hessian, namely $\begin{bmatrix}0&1\\1&0\end{bmatrix}$. Its value is $-1$, so the exact objective Hessian is

$$
H_L=\begin{bmatrix}6&3\\3&5\end{bmatrix}.
$$

A Gauss–Newton step solves

$$
\begin{bmatrix}6&4\\4&5\end{bmatrix}p
=\begin{bmatrix}6\\4\end{bmatrix},
$$

which gives $p=(1,0)^T$. It takes us to $(1,1)$, where all residuals vanish. The nonnegativity of the sum of squares certifies that this point is a global minimizer. In fact, the first two residuals vanish simultaneously only at $(1,1)$, ensuring uniqueness for this model.

Do not infer a one-step convergence guarantee for general nonlinear least-squares problems from this specially constructed example.

### 12.16.3 Add a feasibility constraint

Suppose memory pressure imposes $b+c\le1.5$, with $b,c\ge0$. Our zero-residual solution $(1,1)$ is infeasible. Continuous minimization must consider the constrained domain.

The symmetry of the objective in swapping $b,c$ suggests—but does not by itself prove—that an optimum has $b=c$. To analyze, write $s=b+c$, $d=b-c$, so $b=(s+d)/2$, $c=(s-d)/2$ and $bc=(s^2-d^2)/4$. Then

$$
L=\left(\frac32s-3\right)^2+\frac14d^2+
\frac12\left(\frac{s^2-d^2}{4}-1\right)^2.
$$

For $0\le s\le1.5$ and $|d|\le s$, the last residual is negative. Increasing $d^2$ cannot reduce its squared magnitude and also increases $d^2/4$. Thus for any fixed $s$, the minimum occurs at $d=0$.

The reduced one-variable objective is

$$
L(s,0)=(1.5s-3)^2+\frac12(s^2/4-1)^2.
$$

Its derivative is $3(1.5s-3)+(s/2)(s^2/4-1)$, strictly negative on $[0,1.5]$. Therefore $s=1.5$ and $b=c=0.75$ give the unique feasible minimizer. Its residuals are $(-0.75,-0.75,-0.4375)^T$, and loss is approximately 0.658203125.

The unconstrained optimum is mathematically correct for a different feasible domain. A solver that ignores constraints may return a beautifully optimized decision that cannot execute.

### 12.16.4 Sensitivities of accumulated objectives

Let $x\in\mathbb R^n$ be a vector of continuous policy parameters. Suppose the modeled cost rate $c(t,x)$ is continuous and has continuous partial derivatives in an open neighborhood of the parameter of interest, uniformly over a compact time interval $[0,T]$. Define

$$
J(x)=\int_0^T c(t,x)\,dt.
$$

Applying Chapter 11's differentiation-under-the-integral rule to each coordinate gives

$$
\nabla J(x)=\int_0^T\nabla_x c(t,x)\,dt.
$$

If continuous second derivatives satisfy the same compactness conditions, the Hessian can also be taken inside the integral.

If the policy influences a state trajectory $s(t,x)$ rather than only the instantaneous explicit cost, the integrand may be $c(t,s(t,x),x)$, and its derivative must include the state sensitivity through the chain rule. If the state evolves discontinuously with changes in scheduling decisions, additional analysis is required.

### 12.16.5 Research discipline

A mathematically differentiable surrogate does not establish that a discrete implementation is differentiable. An optimization result is a claim about the stated model and feasible set. To evaluate whether the resulting policy improves a real runtime:

- Specify how continuous parameters are mapped into executable discrete choices.
- Compare equal workloads and record latency distributions, completions, resource pressure and power semantics.
- Validate the surrogate outside the training or calibration sample.
- Account for uncertainty and switching overhead.
- Compare against baselines; separately report optimization convergence, simulator error and experimental variance.

This distinction is essential in applied mathematics: solving the mathematical problem and demonstrating that it models a physical problem well are separate responsibilities.

---

## 12.17 Computational laboratory — differentiation and optimization kernels

The following experiments use standard Python only. Each fenced Python block is standalone and executable. The aim is to understand the underlying operations, validate them against analytical formulas and see where numerical approximation can fail.

### 12.17.1 Central differences and Jacobian construction

For a smooth scalar function, the central difference approximation in coordinate direction $e_i$ is

$$
\frac{\partial f}{\partial x_i}(x)
\approx\frac{f(x+he_i)-f(x-he_i)}{2h}.
$$

Taylor expansion along the line implies second-order truncation error $O(h^2)$ if the third derivative along that line is bounded. Floating-point subtraction introduces error that can grow as $h$ decreases, often modeled roughly by $O(\epsilon/h)$ with appropriate scaling. The ideal balance near $h\sim\epsilon^{1/3}$ is a heuristic, not a universal step size.

For vector-valued functions, two vector evaluations give one Jacobian column. For a scalar loss, each perturbed coordinate requires two function evaluations; a full gradient therefore costs $2n$ calls in this scheme.

~~~python
from math import exp, isfinite

def perturb(x, i, h):
    y = list(x)
    y[i] += h
    if y[i] == x[i]:
        raise ValueError("step too small for floating-point coordinate")
    return tuple(y)

def jacobian(F, x, rel_step=1e-5):
    x = tuple(x)
    if not x or rel_step <= 0 or not isfinite(rel_step):
        raise ValueError("nonempty x and finite positive step required")
    if not all(isfinite(t) for t in x):
        raise ValueError("non-finite input")
    m = len(F(x))
    rows = [[] for _ in range(m)]

    for i, xi in enumerate(x):
        h = rel_step * max(1.0, abs(xi))
        xp = perturb(x, i, h)
        xm = perturb(x, i, -h)
        fp, fm = F(xp), F(xm)
        if len(fp) != m or len(fm) != m:
            raise ValueError("output size changed")
        denominator = xp[i] - xm[i]
        for j in range(m):
            if not isfinite(fp[j]) or not isfinite(fm[j]):
                raise ValueError("non-finite function value")
            rows[j].append((fp[j]-fm[j])/denominator)

    return rows

def gradient(f, x, rel_step=1e-5):
    return jacobian(lambda z: (f(z),), x, rel_step)[0]

def F(z):
    x, y = z
    return (x*x+y, x*y, exp(x)-y*y)

def f(z):
    x, y = z
    return 3*x*x+2*x*y+y**3

exact_J = [[0., 1.], [2., 0.], [1., -4.]]
numerical_J = jacobian(F, (0., 2.))
for observed, expected in zip(numerical_J, exact_J):
    assert max(abs(a-b) for a,b in zip(observed, expected)) < 1e-8

for h in (1e-1, 1e-3, 1e-5, 1e-7, 1e-10, 1e-13):
    g = gradient(f, (1., 2.), h)
    err = max(abs(g[0]-10.), abs(g[1]-14.))
    print(f"step={h:g}, max error={err:.3e}")
assert max(abs(a-b) for a,b in zip(gradient(f,(1.,2.)),[10.,14.])) < 1e-7

try:
    gradient(f, (1.,2.), 1e-20)
except ValueError:
    print("Unrepresentable step correctly rejected")
else:
    raise AssertionError("expected step detection")
~~~

The denominator uses the actual difference between the two perturbed floating-point coordinates rather than assuming it equals $2h$ exactly. This slightly improves consistency but does not remove cancellation or all grid asymmetry error. The chosen scale is sensible for this experiment, not for every physical model.

Inspect the error as the step size changes. It generally decreases first and then increases because the two sampled function values become almost equal.

### 12.17.2 Directional automatic differentiation

A dual number $(x,\dot x)$ stores a primal value and its derivative in a selected direction. Addition and multiplication propagate derivatives using

$$
(a,\dot a)+(b,\dot b)=(a+b,\dot a+\dot b),
$$

$$
(a,\dot a)(b,\dot b)=(ab,a\dot b+b\dot a).
$$

For exponential, $(e^a,e^a\dot a)$.

~~~python
from dataclasses import dataclass
from math import exp
from random import Random

@dataclass(frozen=True)
class Dual:
    value: float
    tangent: float = 0.0

    def __add__(self, other):
        other = promote(other)
        return Dual(self.value+other.value, self.tangent+other.tangent)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.value, -self.tangent)

    def __sub__(self, other):
        return self + (-promote(other))

    def __rsub__(self, other):
        return promote(other) + (-self)

    def __mul__(self, other):
        other = promote(other)
        return Dual(self.value*other.value,
                    self.tangent*other.value+self.value*other.tangent)

    __rmul__ = __mul__

def promote(value):
    return value if isinstance(value, Dual) else Dual(value)

def dual_exp(x):
    x = promote(x)
    y = exp(x.value)
    return Dual(y, y*x.tangent)

def F(x, y):
    return (x*x+y, x*y, dual_exp(x)-y*y)

def jvp(F, x, direction):
    if len(x) != len(direction):
        raise ValueError("direction shape mismatch")
    outputs = tuple(promote(y) for y in F(
        *(Dual(a,b) for a,b in zip(x,direction))))
    return tuple(y.value for y in outputs), tuple(y.tangent for y in outputs)

values, tangents = jvp(F, (0.,2.), (0.01,-0.02))
print(values, tangents)
assert max(abs(a-b) for a,b in zip(tangents, (-0.02,0.02,0.09))) < 1e-12

rng = Random(2027)
for _ in range(200):
    x,y,v,w = (rng.uniform(-2.,2.) for _ in range(4))
    _, actual = jvp(F, (x,y), (v,w))
    expected = (2*x*v+w, y*v+x*w, exp(x)*v-2*y*w)
    assert max(abs(a-b) for a,b in zip(actual,expected)) < 1e-12
print("200 randomized JVP trials passed")
~~~

This forward-mode implementation requires no perturbation step and does not use finite differences. It propagates exact chain-rule expressions through the executed elementary operations, subject to floating-point rounding. It supports only the implemented operators and does not resolve nondifferentiability.

To construct a full Jacobian, seed each standard basis direction separately. To compute only $Jv$, seed $v$ and perform one directional pass.

### 12.17.3 Hessian-vector products and gradient descent

This experiment compares gradient descent, Newton's method and numerical Hessian-vector products on the quadratic from Section 12.11. It includes a trace of decreasing objective values and validates the exact optimal point.

~~~python
from math import sqrt, isclose

def cost(z):
    x,y = z
    return 10-4*x-6*y+2*x*x+x*y+3*y*y

def grad(z):
    x,y = z
    return (4*x+y-4, x+6*y-6)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def hvp_exact(v):
    u,w = v
    return (4*u+w,u+6*w)

def hvp_numeric(x,v,h=1e-4):
    xp = tuple(a+h*b for a,b in zip(x,v))
    xm = tuple(a-h*b for a,b in zip(x,v))
    gp,gm = grad(xp),grad(xm)
    return tuple((a-b)/(2*h) for a,b in zip(gp,gm))

def solve_2x2(A,b):
    (a,c),(d,e) = A
    det = a*e-c*d
    if det == 0:
        raise ValueError("singular matrix")
    return ((e*b[0]-c*b[1])/det,(-d*b[0]+a*b[1])/det)

H = ((4.,1.),(1.,6.))
reference = (18/23,20/23)
z = (0.,0.)
alpha = 0.15  # largest eigenvalue = 5+sqrt(2), alpha < 2/L
trace = [cost(z)]

for iteration in range(200):
    g = grad(z)
    if sqrt(dot(g,g)) < 1e-10:
        break
    z = tuple(a-alpha*b for a,b in zip(z,g))
    trace.append(cost(z))

assert all(b <= a+1e-12 for a,b in zip(trace,trace[1:]))
assert max(abs(a-b) for a,b in zip(z,reference)) < 1e-9
print("gradient descent:", iteration, z, cost(z))

start = (-2.,3.)
p = solve_2x2(H, tuple(-g for g in grad(start)))
newton = tuple(a+b for a,b in zip(start,p))
assert max(abs(a-b) for a,b in zip(newton,reference)) < 1e-12
print("one Newton step:", newton)

for v in [(1.,0.),(1.,-2.),(0.3,0.7)]:
    assert max(abs(a-b) for a,b in zip(hvp_exact(v),hvp_numeric(z,v))) < 1e-9
assert isclose(cost(newton),134/23,rel_tol=1e-12)
~~~

The two-by-two determinant formula is provided for educational convenience. For general larger systems, use a reliable factorization or iterative solver with conditioning checks rather than computing determinants to solve systems.

A gradient descent step needs the gradient but no Hessian. Newton requires solving a system involving the Hessian. The latter converges in one iteration here only because the objective is an exact positive definite quadratic.

### 12.17.4 Verify the nonlinear least-squares model

~~~python
def residuals(x,y):
    return (2*x+y-3, x+2*y-3, x*y-1)

def loss(x,y):
    return sum(r*r for r in residuals(x,y))/2

def gradient(x,y):
    a,b,c = residuals(x,y)
    return (2*a+b+y*c, a+2*b+x*c)

def hessian(x,y):
    _,_,c = residuals(x,y)
    return ((5+y*y,4+x*y+c),(4+x*y+c,5+x*x))

assert residuals(0.,1.) == (-2.,-1.,-1.)
assert gradient(0.,1.) == (-6.,-4.)
assert hessian(0.,1.) == ((6.,3.),(3.,5.))
assert loss(1.,1.) == 0.
assert loss(0.75,0.75) == 0.658203125

# Sample the triangular feasible set to check the exact derivation.
best = (float("inf"), None)
for i in range(151):
    for j in range(151-i):
        x,y = i/100,j/100
        value = loss(x,y)
        if value < best[0]:
            best = (value,(x,y))
assert best == (0.658203125,(0.75,0.75))
print("best grid sample:",best)
~~~

The grid experiment corroborates the analytical constrained solution on a finite subset. It cannot by itself prove global optimality on the continuous region; the argument in Section 12.16 supplies that proof.

### 12.17.5 Extensions for the advanced computing reader

- Implement reverse-mode automatic differentiation using a small directed acyclic graph and additive adjoint propagation.
- Add shape validation and finite-value checking to every numerical derivative routine.
- Compare a full Jacobian with directional products on increasingly large sparse linear maps.
- Implement projected gradient descent for affine equality constraints; test both descent and feasibility residuals.
- Port the JVP and HVP APIs to Rust. Decide whether derivative actions should be methods on a differentiable operator trait.
- Implement a batch of JVPs as matrix-vector or matrix-matrix kernels. Consider data layout, reduction order and memory bandwidth.
- Investigate precision differences between finite-difference and AD implementations on FP32 versus FP64.
- Fit a smooth two-parameter surrogate to synthetic latency data, then compare predicted sensitivities with held-out perturbations.

These are educational reference algorithms, not production numerical software.

---

## 12.18 Common mistakes and a debugging checklist

| Symptom | Likely issue | Diagnostic |
|---|---|---|
| Partial derivatives exist, but linearization fails | Total differentiability not established | Check the remainder for arbitrary directions |
| Directional derivative unexpectedly scales | Direction not normalized | Clarify per-distance versus per-parameter change |
| Chain-rule matrix product has wrong shape | Jacobian order reversed | Label every input and output dimension |
| Gradient sensitivity changes when units change | Coordinates rescaled | Include variable scaling or use a chosen metric |
| Hessian seems asymmetric | Indexing, derivative error or lack of smoothness | Compare mixed partials with assumptions |
| Positive Hessian trace mistaken for convexity | Trace hides negative eigenvalues | Check quadratic forms or eigenvalues |
| A stationary point is called optimal automatically | Necessity confused with sufficiency | Test curvature, constraints and global structure |
| Newton direction increases cost | Indefinite Hessian or excessively large step | Check $g^Tp$ and use globalization |
| Feasible constraint solution lacks multiplier | Constraint qualification may fail | Check rank of constraint Jacobian |
| Multiple integral has wrong units | Missing area or volume factor | Derive the differential element |
| Polar integral has wrong radial power | Missing Jacobian determinant factor | Include $r$ in $dA$ |
| AD disagrees at a branch boundary | Nondifferentiability or convention | Inspect one-sided derivatives |
| Finite difference gets worse as step shrinks | Cancellation or unrepresentable perturbation | Observe error across scales |
| Grid search is called exact continuous optimization | Discretization mistaken for proof | Establish analytical or certified bounds |

Before trusting a derivative-based result:

1. Define input and output types, domain and units.
2. Determine which quantities are continuous variables and which are discrete.
3. Establish the relevant differentiability hypotheses.
4. Compute derivative shapes and selected coordinate values by hand.
5. Test directional actions against independent finite differences or AD.
6. Inspect conditioning, scaling and possible singularities.
7. Check constraints and boundary behavior.
8. Separate local optimality from global optimality.
9. Validate the mathematical model against the actual system.

## 12.19 Exercises

Work through the exercises without immediately relying on a symbolic solver. For every derivative or model, state the domain, assumptions and interpretation. Solutions are deliberately withheld.

### A. Domains, limits and differentiability

**12.1.** Give the respective input and output dimensions for a function mapping four runtime parameters to latency, energy and throughput. What are the dimensions of its Jacobian?

**12.2.** Find the exact domain of $f(x,y)=\sqrt{9-x^2-y^2}/(x-y)$. Identify admitted boundary points and excluded points.

**12.3.** Use the epsilon–delta definition to prove $\lim_{(x,y)\to(0,0)}xy=0$.

**12.4.** Determine whether $\lim_{(x,y)\to(0,0)}(x^2-y^2)/(x^2+y^2)$ exists. Justify using paths.

**12.5.** Analyze $f(x,y)=x^2y/(x^4+y^2)$ at the origin along straight lines and along $y=cx^2$. Explain why testing only lines is insufficient.

**12.6.** Compute $f_x,f_y,f_{xx},f_{xy},f_{yx},f_{yy}$ for $f(x,y)=x^3y^2+e^{xy}$.

**12.7.** Starting from the definition, differentiate $f(x,y)=x^2+3xy$ totally at $(1,2)$, giving an explicit bound on the remainder.

**12.8.** Construct a function with both partial derivatives at the origin but without continuity there. Explain why this rules out total differentiability.

**12.9.** Prove that if a scalar function is differentiable at $a$, its directional derivative is a linear map of the direction $v$.

**12.10.** For $f(x,y)=x^3/(x^2+y^2)$ extended by zero at the origin, use two directions and their sum to show why the directional derivative map violates linearity.

### B. Gradients, Jacobians and the chain rule

**12.11.** For $f(x,y)=2x^2-3xy+y^2$, compute the gradient at $(2,-1)$. Find the Euclidean steepest ascent and descent unit vectors.

**12.12.** Find the directional derivative of $f(x,y,z)=xy+yz+zx$ at $(1,2,3)$ in the direction from that point to $(2,4,1)$. Normalize the direction.

**12.13.** Determine a tangent line to the level set $x^2+9y^2=9$ at $(0,1)$. Explain the role of the gradient.

**12.14.** Suppose $f$ has gradient $(2,3)^T$ and a distance metric $M=\operatorname{diag}(4,1)$. Derive its steepest descent unit vector under $\|v\|_M$ and compare it with Euclidean steepest descent.

**12.15.** Compute the $3\times2$ Jacobian of $F(x,y)=(xy,\sin(x+y),x^2-y^2)^T$ and use it to approximate the change caused by perturbation $(0.02,-0.01)$ at $(1,0)$.

**12.16.** For $F(x,y)=(x+y,x-y,(x+y)^2)^T$, characterize the Jacobian rank at arbitrary points. Is the third output locally independent of the first two?

**12.17.** For $F(x,y)=(x^2,y^2,xy)^T$, let $u=(2,-1,3)^T$. Find $J_F(1,2)^Tu$ and verify using direct differentiation of $u^TF$.

**12.18.** Given $F(x,y)=(x+y,xy)^T$ and $G(u,v)=(e^u,v^2-u)^T$, find the Jacobian of $G\circ F$ using matrix multiplication. Check its shape.

**12.19.** Let $f(q,t)=q^2 t + e^{-t}$ and $q(t)=1+t^2$. Compute its total derivative along the trajectory and compare with its explicit partial time derivative.

**12.20.** Derive forward and reverse derivative traces for $L(x,y)=(x^2+xy)^2+y$. Evaluate at $(2,1)$ and check that the two methods agree.

### C. Implicit functions and Taylor models

**12.21.** For $x^2+4y^2=20$, determine $dy/dx$ at $(2,2)$. Find where this expression cannot define a smooth local function of $x$.

**12.22.** Let $G(t,u,v)=(u+v-t,u-v^2)^T$. At $(0,0,0)$, check the implicit function theorem conditions and compute $(u'(0),v'(0))$.

**12.23.** For $F(x,y)=(x^2+y,x-y^2)^T$, determine where the inverse function theorem guarantees a local inverse. Compute the derivative of that inverse at the image of $(1,1)$.

**12.24.** Give an example of an everywhere nonsingular Jacobian on an open domain for a map that is not globally injective. Explain why this does not contradict the inverse function theorem.

**12.25.** Derive the Hessian for $f(x,y,z)=x^2y+yz^2+2xz$. Test symmetry and compute the curvature in direction $(1,0,1)^T/\sqrt2$ at $(1,2,3)$.

**12.26.** Verify directly the unequal mixed partial derivatives at $(0,0)$ of the example in Section 12.9.1.

**12.27.** Form the second-order Taylor polynomial of $f(x,y)=e^{x+y}$ at $(0,0)$. Evaluate it at $(0.1,-0.05)$ and compare with the exact value.

**12.28.** Suppose $\|H_f(x)\|_2\le12$ along a segment of length 0.04. Bound the first-order approximation error along that segment.

**12.29.** Derive the second-order Taylor remainder bound $L_H\|h\|^3/6$ under a Lipschitz Hessian assumption using the integral expression.

**12.30.** Show that the second-order Taylor model is exactly equal to any quadratic objective of the form $\frac12x^TQx+b^Tx+c$ with symmetric $Q$.

### D. Optimization and constraints

**12.31.** Find and classify every stationary point of $f(x,y)=x^3-3x+y^2$. Distinguish local and global claims.

**12.32.** Show why both $x^2+y^4$ and $x^2-y^4$ yield the same Hessian at the origin but different classifications.

**12.33.** Determine whether $Q=\begin{bmatrix}2&3\\3&2\end{bmatrix}$ is positive definite, semidefinite or indefinite. Give explicit directions with the appropriate signs of curvature.

**12.34.** Minimize $f(x,y)=5x^2+2xy+2y^2-8x-4y$ analytically. Prove uniqueness and global optimality using the Hessian.

**12.35.** For $f(x,y)=50x^2+y^2$, identify its largest Hessian eigenvalue, determine the range of constant gradient descent steps guaranteeing descent away from stationarity, and explain how anisotropic curvature affects convergence.

**12.36.** Apply one Newton step at $(1,1)$ to $f(x,y)=x^4+y^4$. Compare with the exact minimizer and explain why the constant-Hessian argument no longer applies.

**12.37.** Minimize $3x^2+y^2$ subject to $x+y=8$ using Lagrange multipliers and verify by eliminating one variable.

**12.38.** Minimize $x^2+y^2+z^2$ subject to $x+y+z=6$ and $x-y=0$. Check the constraint Jacobian's rank, compute the multipliers and verify feasibility.

**12.39.** Find the Euclidean projection of the vector $(1,2,3)^T$ onto the tangent space of the linear constraint $x+y+z=1$.

**12.40.** Minimize $f(x,y)=x^2+y^2$ subject to $x^2+y^2=0$. Analyze constraint regularity and determine what the multiplier equations can and cannot tell you.

### E. Integrals and fields

**12.41.** Evaluate $\int_0^2\int_0^1(3xy+y^2)\,dy\,dx$ and verify by reversing the order.

**12.42.** Rewrite $\int_0^1\int_{x^2}^1 f(x,y)\,dy\,dx$ with reversed order, carefully describing the region.

**12.43.** Compute the area of the ellipse $x^2/a^2+y^2/b^2\le1$ for $a,b>0$ via a transformation from the unit disk.

**12.44.** Integrate $e^{-(x^2+y^2)}$ over the disk $x^2+y^2\le R^2$ using polar coordinates, then find its limit as $R\to\infty$.

**12.45.** For $F(x,y,z)=(xy,yz,zx)^T$, compute its divergence and curl. Explain the dimensional difference between the outputs.

**12.46.** Compute the work integral of $F(x,y)=(-y,x)^T$ around the positively oriented unit square, using Green's theorem and then direct parameterization of the four sides.

### F. Computational and systems challenges

**12.47.** Extend the dual-number implementation to division, logarithm and sine. State domain restrictions and test JVPs for a composed vector-valued function against analytical derivatives.

**12.48.** Implement a reverse-mode differentiation trace for scalar functions of several variables. Test it on functions where a single input is used in more than one branch of the graph.

**12.49.** For a surrogate $r(x,y)=(x+y-2,xy-1)^T$, derive the exact gradient and Hessian of $\frac12\|r\|^2$ as well as the Gauss–Newton matrix. Determine where they differ, and compare their curvature at $(0,0)$ and $(1,1)$.

**12.50.** Design a two-parameter inference policy calibration experiment using a continuous surrogate. Specify the mathematical domain, the objective and constraints, data collection protocol, numerical derivative verification, scaling choices, condition checks, local optimum assessment, conversion into discrete executable settings and evaluation against baseline policies. Identify at least three ways a mathematically correct optimum could nevertheless fail in real deployment.

---

## 12.20 Chapter summary

| Concept | Essential statement |
|---|---|
| Multivariable limit | A common limit along arbitrary approaches to a point |
| Partial derivative | Change along one coordinate direction with others fixed |
| Total differentiability | $F(a+h)=F(a)+DF(a)[h]+o(\|h\|)$ |
| Gradient | Column vector representing scalar derivative under Euclidean inner product |
| Directional derivative | $D_v f=\nabla f^Tv$ for differentiable $f$ |
| Jacobian | $m\times n$ derivative matrix for $F:\mathbb R^n\to\mathbb R^m$ |
| Chain rule | $J_{G\circ F}=J_G(F)J_F$ |
| Implicit sensitivity | $J_\varphi=-J_yG^{-1}J_xG$ under stated regularity |
| Hessian | Jacobian of the gradient; symmetric under $C^2$ assumptions |
| Directional curvature | $v^TH_fv$ |
| Second-order Taylor model | $f(x+h)=f(x)+\nabla f^Th+\frac12h^TH_fh+o(\|h\|^2)$ |
| Interior first-order condition | $\nabla f(x^*)=0$ at a differentiable local minimum |
| Positive definite Hessian at stationary point | Sufficient for strict local minimality of $C^2$ objective |
| Convex differentiable objective | A stationary point is globally minimizing |
| Equality-constrained stationarity | $\nabla f+J_g^T\lambda=0,\ g=0$ under full constraint rank |
| Multiple integral | Accumulation over area or volume |
| Change of variables | Integrand composed with map, weighted by absolute Jacobian determinant |
| Divergence | Trace of a vector field's Jacobian |
| Laplacian | Trace of a scalar field's Hessian |
| JVP and HVP | Matrix-free derivative actions on directions |

Multivariable calculus connects linear algebra with nonlinear systems. The derivative at a point is a local linear map. The gradient is a useful representation of a scalar derivative, while the Jacobian and Hessian encode how outputs and sensitivities respond to input perturbations. Multiple integrals and vector calculus describe accumulated quantities over regions and the relation of local field changes to boundary behavior.

These tools make it possible to formalize a system's objective, reason about feasible changes, and optimize continuous decisions. In later study, differential-equation models, probability and sequential optimization will build on these same ideas to capture evolution, uncertainty and long-term objectives.

> **Keynote:** Turning one knob at a time is debugging. Understanding how all the knobs interact is multivariable calculus.

### References and further reading

The explanations, examples, proofs, exercises, synthetic models and computational laboratory in this chapter are original instructional material. The following project reference was consulted for the optimization perspective:

- Nocedal, Jorge, and Stephen J. Wright. *Numerical Optimization*. Springer, 1999. Chapter 2, “Fundamentals of Unconstrained Optimization,” opening discussion and least-squares example (printed pp. 11–12), and optimality conditions and convexity discussion (printed pp. 16–18). This provides further context for gradient and Hessian-based optimization and the limitations of classical smooth optimization.
