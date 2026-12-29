# Chapter 15 — Discrete Dynamical Systems

> A state transition may look simple. Repeating it a thousand times can reveal behavior that is anything but simple.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Formulate discrete-time dynamical systems, identify states and construct trajectories from transition maps and initial conditions.
- Solve first- and higher-order linear difference equations, including repeated and complex characteristic roots and forced responses.
- Transform higher-order recurrences into first-order vector state-space models.
- Analyze matrix powers, eigenmodes, input response and equilibrium behavior of linear systems.
- Distinguish autonomous, time-varying, controlled, switched, discrete-state and continuous-state systems.
- Derive and interpret nonlinear fixed points, local linearizations, invariant sets and periodic orbits.
- Analyze elementary logistic-map behavior and distinguish discrete dynamics from numerical approximations of continuous models.
- Understand the introductory ideas of feedback, reachability, observability and trajectory sensitivities.
- Model workload evolution, inventory pipelines and capacity adaptation using explicitly ordered state transitions.
- Implement a reusable discrete-time simulation framework, verify it against exact solutions and invariants, and identify numerical and modelling limitations.

**Prerequisites:** Chapters 5–8 (vector spaces, matrices, linear systems, eigenvalues), Chapter 9 (limits), Chapter 12 (multivariable differentiation), Chapter 13 (convergence and contractions) and Chapter 14 (mathematical modelling).

**Scope:** This chapter focuses on deterministic discrete-time systems and their solution structure. We introduce stability and nonlinear phenomena only as needed to understand trajectories; Chapter 17 will develop equilibrium, stability, bifurcation and nonlinear dynamics further. Continuous-time differential equations belong to Chapter 16, stochastic transition models to later probability and sequential decision-making study. Examples are synthetic educational models, not measured operational results.

---

## 15.1 Why discrete dynamical systems exist

Consider a processor updating a register on each clock edge. A warehouse updating inventory after each sales period. A runtime selecting an execution plan at each scheduling epoch. An iterative solver updating an estimate after each iteration.

All share a mathematical pattern: there is a current state, a rule for computing the next state, and an ordering of successive steps.

Suppose a queue starts with 2 units of work. At each interval, 5 more arrive and up to 4 are processed. With no capacity bound and admission before service,

$$
q_{k+1}=\max(0,q_k+5-4)=q_k+1,\qquad q_0=2.
$$

The sequence is $2,3,4,5,\ldots$. A simple one-step balance implies persistent accumulation.

Now suppose a controller increases service when the backlog becomes large:

$$
c(q)=\begin{cases}
4,&q<5,\\
8,&q\ge5,
\end{cases}
\qquad q_{k+1}=\max(0,q_k+5-c(q_k)).
$$

Starting at 2 yields $2,3,4,5,2,3,4,5,\ldots$. The policy introduces a periodic cycle rather than a constant equilibrium.

This example reveals why studying the repeated application of a rule is different from merely evaluating the rule once. A locally sensible action can lead to unexpected long-term behavior.

### 15.1.1 What is a discrete dynamical system?

Let $X$ be a state space and $F:X\to X$ a self-map. A deterministic autonomous discrete-time system is

$$
x_{k+1}=F(x_k),\qquad x_0\in X,\qquad k=0,1,2,\ldots.
$$

Each $x_k$ is a state. The sequence produced from a chosen initial condition is called a trajectory or orbit.

A more general formulation is

$$
x_{k+1}=F_k(x_k,u_k,w_k),
$$

where $u_k$ is a controlled input and $w_k$ an exogenous disturbance. If disturbances are specified deterministic sequences, the model is deterministic even though external conditions change. Random disturbance laws lead to stochastic systems, studied later.

"Discrete" here describes the time index, not necessarily the state values. A state may be a real vector, integer count, Boolean word, graph or structured request collection.

| System | State | One update |
|---|---|---|
| Register counter | Bit vector | Clock edge |
| Inventory system | Stock and pipeline orders | Day or replenishment period |
| Inference worker | Backlog and active requests | Scheduling epoch |
| Battery storage | Energy in kWh | Dispatch interval |
| Gradient descent | Current parameter estimate | Solver iteration |
| Population model | Population or normalized density | Generation |

The index $k$ carries no physical time unit by itself. If each step lasts $h$ seconds, the physical time is $t_k=kh$. When intervals differ, specify the duration of each step separately.

### 15.1.2 Transition maps and composition

Write $F^0=I$ for the identity map and $F^{k+1}=F\circ F^k$ for repeated composition. Then

$$
x_k=F^k(x_0).
$$

These are powers under composition, not pointwise numerical powers. For $F(x)=x+2$, $F^3(x)=x+6$, not $(x+2)^3$.

The autonomous evolution obeys

$$
F^{m+n}=F^m\circ F^n.
$$

Knowing the current state is sufficient for further evolution under that same rule. In a time-varying system, the start time matters, so the composition becomes $F_{k-1}\circ\cdots\circ F_j$.

### 15.1.3 Domain and invariance

A model must be well defined at every step. A subset $S\subseteq X$ is forward invariant if $F(S)\subseteq S$. If $x_0\in S$, induction gives $x_k\in S$ for every $k$.

The queue map $q\mapsto\max(0,q+a-c)$ maps nonnegative states to nonnegative states, provided $a,c$ are admissible. A map $q\mapsto q+a-c$ may not do so.

Invariant sets represent important model properties, such as nonnegative population, valid inventory or feasible storage. They should be proved from transition laws or tested as implementation invariants, not assumed from a few trajectories.

---

## 15.2 Difference equations and recurrences

### 15.2.1 From changes to updates

Define the forward difference operator

$$
\Delta x_k=x_{k+1}-x_k.
$$

A difference equation relates such differences or sequence terms. For example,

$$
\Delta x_k=c
$$

means $x_{k+1}=x_k+c$, hence $x_k=x_0+kc$.

The discrete analogue of a derivative at a uniform time step $h$ is a difference quotient,

$$
\frac{x_{k+1}-x_k}{h}.
$$

This quotient approximates a continuous derivative under suitable smoothness if $x_k$ samples a continuous trajectory; in an inherently discrete model it represents an average change per time step, not a limiting derivative.

Second differences are

$$
\Delta^2x_k=x_{k+2}-2x_{k+1}+x_k.
$$

If $\Delta^2x_k=c$, then $\Delta x_k=\Delta x_0+kc$. Summing once more,

$$
x_k=x_0+k\Delta x_0+\frac{k(k-1)}2c.
$$

The binomial factor differs from $k^2/2$. Difference calculus is closely related to, but not identical with, differential calculus.

### 15.2.2 Telescoping sums

If

$$
x_{k+1}-x_k=r_k,
$$

then summing from $k=0$ to $N-1$ gives

$$
x_N-x_0=\sum_{k=0}^{N-1}r_k.
$$

Intermediate terms cancel. This is the discrete counterpart of accumulating a rate with integration. Chapter 14 used this identity to verify queue, energy and inventory balances.

If $r_k$ is a rate per physical time unit instead of an accumulated increment, it must be multiplied by the step duration.

### 15.2.3 Order and initial conditions

A first-order recurrence determines the next term from the current one:

$$
x_{k+1}=f(x_k,k).
$$

A second-order recurrence may require two previous values:

$$
x_{k+2}=g(x_{k+1},x_k,k).
$$

An order-$p$ explicit recurrence typically requires $p$ consecutive initial values to determine a unique forward trajectory, assuming the update is defined throughout the resulting domain.

For example, the recurrence $x_{k+2}=x_{k+1}+x_k$ does not specify a unique sequence without $x_0,x_1$. Selecting $(0,1)$ gives the Fibonacci sequence, while $(2,1)$ gives the Lucas sequence starting $2,1,3,4,7,\ldots$.

A recurrence written implicitly may have multiple possible next states, or none. For example, $x_{k+1}^2=x_k$ has two possible real successors when $x_k>0$, one when $x_k=0$, and none when $x_k<0$. To define a deterministic map one needs a branch or an additional selection rule.

### 15.2.4 Linear, affine and nonlinear recurrences

A scalar homogeneous linear recurrence with constant coefficients has the form

$$
x_{k+p}+a_{p-1}x_{k+p-1}+\cdots+a_0x_k=0.
$$

A nonhomogeneous linear equation adds a prescribed forcing sequence on the right-hand side. Its solution set is generally an affine translate of the homogeneous solution space.

A first-order system $x_{k+1}=ax_k+b$ is technically an affine map when $b\ne0$, even though it is often called a linear nonhomogeneous difference equation.

The update $x_{k+1}=x_k^2$ is nonlinear. So is $x_{k+1}=\max(0,x_k-c)$, even though each region separately has a linear or affine expression.

By distinguishing these classes early, we can select analytical tools that respect the mathematical structure.

---

## 15.3 First-order homogeneous and affine equations

### 15.3.1 Homogeneous evolution

Consider

$$
x_{k+1}=ax_k,\qquad x_0\text{ given}.
$$

Repeated substitution gives

$$
x_1=ax_0,\quad x_2=a^2x_0,\quad x_3=a^3x_0.
$$

Induction establishes

$$
\boxed{x_k=a^kx_0.}
$$

The base case is $x_0=a^0x_0$. If the formula holds at $k$, then $x_{k+1}=a(a^kx_0)=a^{k+1}x_0$.

For $a=0$, the state reaches zero after one update. At $k=0$, interpret the matrix or scalar power of order zero as the identity, including in this degenerate case.

For nonzero initial states:

| Coefficient | Behavior |
|---|---|
| $0<a<1$ | Geometric decay without sign alternation |
| $-1<a<0$ | Geometric decay with sign alternation |
| $a=1$ | Constant state |
| $a=-1$ | Two-step oscillation |
| $a>1$ | Unbounded magnitude growth without sign alternation |
| $a<-1$ | Unbounded magnitude growth with sign alternation |

A sign-alternating solution can be a good model of an error signal. It may be physically invalid for a population or stock quantity required to stay nonnegative. Dynamics cannot be interpreted independently of the state domain.

### 15.3.2 Affine constant-coefficient evolution

Let

$$
x_{k+1}=ax_k+b.
$$

Expanding:

$$
x_1=ax_0+b,
$$

$$
x_2=a^2x_0+ab+b,
$$

and in general,

$$
x_k=a^kx_0+b\sum_{j=0}^{k-1}a^j.
$$

For $a\ne1$, use the geometric sum:

$$
\boxed{x_k=a^kx_0+b\frac{1-a^k}{1-a}.}
$$

For $a=1$, the solution is $x_k=x_0+kb$.

The fixed point when $a\ne1$ is

$$
x^*=\frac{b}{1-a},
$$

because $x^*=ax^*+b$. Subtracting this equation from the update yields

$$
x_{k+1}-x^*=a(x_k-x^*).
$$

Thus

$$
x_k=x^*+a^k(x_0-x^*).
$$

This form emphasizes that a constant forcing shifts the equilibrium without changing the homogeneous error dynamics.

If $a=1,b=0$, every state is fixed. If $a=1,b\ne0$, there is no fixed point on the real line.

### 15.3.3 Worked example: smoothing a measured quantity

Suppose a controller maintains a running estimate of a normalized service metric:

$$
x_{k+1}=0.75x_k+0.25y,
$$

where the measured target $y=12$ remains constant for the example. Starting at $x_0=4$,

$$
x^*=12,\qquad x_k=12-8(0.75)^k.
$$

| $k$ | $x_k$ | Error relative to 12 |
|---:|---:|---:|
| 0 | 4 | -8 |
| 1 | 6 | -6 |
| 2 | 7.5 | -4.5 |
| 3 | 8.625 | -3.375 |
| 4 | 9.46875 | -2.53125 |
| 8 | 11.19910 | -0.80090 |

To achieve absolute error at most 0.1, require $8(0.75)^k\le0.1$. Thus

$$
k\ge\frac{\ln(0.1/8)}{\ln0.75}.
$$

Because the denominator is negative, the inequality reverses when dividing. The minimum integer is $k=16$.

This is a performance bound in units of iterations. If updates arrive every 50 milliseconds, the bound corresponds to 800 milliseconds. Step duration must be specified to translate convergence speed into physical time.

### 15.3.4 Interpretation of a geometric time constant

For $0<a<1$, write $a=e^{-h/\tau}$ with step duration $h>0$. Solving,

$$
\tau=-\frac{h}{\ln a}.
$$

Then $a^k=e^{-kh/\tau}$. The error has the same exponential envelope as a continuously decaying signal sampled every $h$ seconds.

A negative $a$ additionally produces sign alternation. The magnitude envelope uses $|a|$, but a real exponential alone cannot reproduce the sign changes.

---

## 15.4 Forced and time-varying scalar equations

A system rarely evolves without external inputs. Consider

$$
x_{k+1}=ax_k+u_k.
$$

Here $u_k$ is an arbitrary specified forcing term.

### 15.4.1 Deriving the forced response

Repeated substitution yields

$$
\begin{aligned}
x_1&=ax_0+u_0,\\
x_2&=a^2x_0+au_0+u_1,\\
x_3&=a^3x_0+a^2u_0+au_1+u_2.
\end{aligned}
$$

In general,

$$
\boxed{x_k=a^kx_0+\sum_{j=0}^{k-1}a^{k-1-j}u_j.}
$$

Prove it by induction: multiply the expression by $a$ and add $u_k$, which introduces the term having exponent zero.

The first term is the response to the initial state with zero input, often called the zero-input response. The sum is the response to inputs starting from zero, called the zero-state response.

For $|a|<1$, earlier inputs receive smaller weights in magnitude. The system has fading memory in this specific sense.

### 15.4.2 Exponential moving average

The update

$$
x_{k+1}=(1-\alpha)x_k+\alpha y_k,\qquad0<\alpha\le1
$$

is a first-order filter with $a=1-\alpha$ and forcing $\alpha y_k$.

The solution is

$$
x_k=(1-\alpha)^kx_0+
\alpha\sum_{j=0}^{k-1}(1-\alpha)^{k-1-j}y_j.
$$

The weights on $x_0$ and all previous observations sum to one and are nonnegative. Hence if $x_0$ and every $y_j$ lie in an interval $[m,M]$, then every estimate remains in that interval.

A large $\alpha$ emphasizes recent observations and responds quickly; a small $\alpha$ emphasizes older data and responds slowly. Whether this is beneficial depends on noise, workload variation and the decision being supported.

Suppose $\alpha=0.5$, $x_0=0$ and $y=(8,8,2,2)$. The estimate evolves as $0,4,6,4,3$. After the workload drops, the estimate remains elevated temporarily.

The estimator's lag can matter when a policy depends on a rapidly changing workload. A stable estimator can still produce stale decisions.

### 15.4.3 Bounded input and bounded response

If $|a|<1$ and $|u_k|\le U$,

$$
|x_k|\le|a|^k|x_0|+U\frac{1-|a|^k}{1-|a|}.
$$

In particular,

$$
\limsup_{k\to\infty}|x_k|\le\frac{U}{1-|a|}.
$$

The bound follows from the triangle inequality and the geometric sum. It does not say the trajectory converges for arbitrary bounded input; a periodic forcing can generate a periodic response.

For example $x_{k+1}=0.5x_k+(-1)^k$ has a steady alternating solution, not a constant limit. Try an expression $x_k=c(-1)^k$; the equation gives $-c=0.5c+1$ so $c=-2/3$. Other initial conditions converge toward this alternating pattern because their difference follows the homogeneous equation.

### 15.4.4 Time-varying coefficients

For

$$
x_{k+1}=a_kx_k+b_k,
$$

the solution is

$$
x_k=\left(\prod_{\ell=0}^{k-1}a_\ell\right)x_0+
\sum_{j=0}^{k-1}
\left(\prod_{\ell=j+1}^{k-1}a_\ell\right)b_j.
$$

An empty product is 1. Each input is propagated only by the coefficients appearing after it.

The homogeneous dynamics depend on the product of coefficients, not just on their average. If $a_k$ alternates between 2 and 0.2, the product across each two-step period is 0.4. Errors can expand on one step and contract more on the next.

If all $|a_k|\le q<1$, then the solution admits uniform geometric error bounds. If some coefficients exceed one in magnitude, convergence may still occur, but a different analysis is needed.

---

## 15.5 Higher-order linear difference equations

### 15.5.1 Characteristic equation

Consider a second-order homogeneous recurrence with constant real coefficients:

$$
x_{k+2}=a x_{k+1}+b x_k.
$$

Look for a geometric solution of the form $x_k=\lambda^k$. Substitution produces the characteristic equation

$$
\lambda^2-a\lambda-b=0.
$$

For a nonzero root, this follows by dividing through by $\lambda^k$. The equation also describes a zero-root mode: the convention $\lambda^0=1$ gives the sequence $(1,0,0,\ldots)$ when $\lambda=0$ and the constant term $b$ vanishes.

Because the original recurrence is linear, linear combinations of its solutions are also solutions.

The characteristic roots represent elementary modes of the recurrence. Their multiplicities and magnitudes determine the general solution.

### 15.5.2 Two distinct real roots

If $\lambda_1,\lambda_2$ are distinct, the sequences $\lambda_1^k,\lambda_2^k$ are independent. A general solution is

$$
x_k=c_1\lambda_1^k+c_2\lambda_2^k.
$$

Use the initial conditions

$$
\begin{bmatrix}1&1\\\lambda_1&\lambda_2\end{bmatrix}
\begin{bmatrix}c_1\\c_2\end{bmatrix}
=\begin{bmatrix}x_0\\x_1\end{bmatrix}.
$$

The determinant is $\lambda_2-\lambda_1\ne0$, so the constants are uniquely determined. Since an explicit recurrence has a unique forward trajectory, the constructed sequence gives every solution.

**Example.** Solve

$$
x_{k+2}=2.5x_{k+1}-x_k,\qquad x_0=3,\quad x_1=3.
$$

The characteristic polynomial factors as

$$
\lambda^2-2.5\lambda+1=(\lambda-2)(\lambda-0.5).
$$

The equations $c_1+c_2=3$, $2c_1+0.5c_2=3$ yield $c_1=1,c_2=2$. Hence $x_k=2^k+2(0.5)^k$.

One mode grows while the other decays. Even though the second mode is stable, the overall trajectory is eventually dominated by the growing mode unless its coefficient is zero.

### 15.5.3 Repeated roots

If the characteristic polynomial has a repeated nonzero root $\lambda$, a second independent solution is $k\lambda^k$. Thus

$$
x_k=(c_1+c_2k)\lambda^k.
$$

For a repeated root, $a=2\lambda$ and $b=-\lambda^2$. Substituting $k\lambda^k$,

$$
2\lambda(k+1)\lambda^{k+1}-\lambda^2 k\lambda^k
=(k+2)\lambda^{k+2},
$$

which verifies the recurrence. The first two values establish independence when $\lambda\ne0$.

For $x_{k+2}=x_{k+1}-0.25x_k$, the repeated root is 0.5. With $x_0=1,x_1=1$, the solution is $(1+k)2^{-k}$. It initially changes more slowly than $2^{-k}$ but eventually tends to zero.

If the repeated root is zero, then $a=b=0$ and the recurrence is $x_{k+2}=0$. The two initial values are arbitrary and all later terms vanish. The standard $k\lambda^k$ basis is not applicable in that degenerate case.

### 15.5.4 Complex conjugate roots

For real coefficients, nonreal roots occur in conjugate pairs. Write

$$
\lambda_{1,2}=r e^{\pm i\theta}
$$

with $r>0$, $0<\theta<\pi$. Euler's formula gives real solutions

$$
x_k=r^k[A\cos(k\theta)+B\sin(k\theta)].
$$

The factor $r$ controls the envelope and $\theta$ the angular phase increment per step.

**Example.** The equation

$$
x_{k+2}=0.8x_{k+1}-0.64x_k
$$

has roots $0.4\pm i0.4\sqrt3=0.8e^{\pm i\pi/3}$. If $x_0=1,x_1=0.4$, then $A=1,B=0$ and

$$
x_k=0.8^k\cos(k\pi/3).
$$

The trajectory oscillates with a shrinking envelope. Its angles repeat after six steps, but its values do not form an exact periodic orbit because $0.8^6\ne1$.

If the roots have magnitude one, bounded oscillations may persist. Exact periodicity also requires a rational phase ratio $\theta/(2\pi)$.

### 15.5.5 General order and multiplicity

For an order-$p$ monic homogeneous recurrence

$$
x_{k+p}+a_{p-1}x_{k+p-1}+\cdots+a_0x_k=0,
$$

the characteristic polynomial is

$$
P(\lambda)=\lambda^p+a_{p-1}\lambda^{p-1}+\cdots+a_0.
$$

A nonzero root $\lambda$ of multiplicity $m$ contributes modes $\lambda^k,k\lambda^k,\ldots,k^{m-1}\lambda^k$. Conjugate modes can be combined into real sequences. Zero roots are best handled directly through the recurrence or the associated companion matrix, whose nilpotent blocks create finite-duration transients.

The relationship to matrix eigenvalues becomes explicit in Section 15.7.

---

## 15.6 Nonhomogeneous higher-order recurrences

### 15.6.1 Homogeneous plus particular solution

Consider

$$
x_{k+2}-a x_{k+1}-b x_k=f_k.
$$

Let $p_k$ be any particular solution for the prescribed forcing. If $x_k$ is another solution, subtracting the equations shows $x_k-p_k$ solves the homogeneous recurrence. Thus

$$
x_k=x_k^{(h)}+p_k.
$$

One chooses a particular solution with a convenient form and then uses initial conditions to determine the constants of the homogeneous part.

### 15.6.2 Constant forcing example

Solve

$$
x_{k+2}=0.5x_{k+1}+0.25x_k+2,
\quad x_0=0,\quad x_1=2.
$$

Try a constant solution $p$. Then $p=0.75p+2$ gives $p=8$.

Let $e_k=x_k-8$. The error recurrence is homogeneous:

$$
e_{k+2}=0.5e_{k+1}+0.25e_k.
$$

Its roots are $(1\pm\sqrt5)/4$, both of magnitude less than one. Hence the state converges to 8 from any finite initial pair. The constants of the two modes can be obtained from $e_0=-8,e_1=-6$.

The first terms are $0,2,3,4,4.75,\ldots$. A constant solution is an equilibrium; identifying it is simpler than evaluating the full closed form, but determining convergence requires the error dynamics.

### 15.6.3 Exponential forcing and resonance

Consider

$$
x_{k+2}-3x_{k+1}+2x_k=3^k.
$$

Its characteristic polynomial is $P(\lambda)=(\lambda-1)(\lambda-2)$. Try a particular solution $p_k=C3^k$. Substitution gives

$$
C3^kP(3)=3^k,\qquad P(3)=2,
$$

so $C=1/2$. The general solution is $x_k=c_1+c_2 2^k+\frac12 3^k$.

If the forcing is $2^k$ instead, this trial overlaps a homogeneous solution and fails because $P(2)=0$. Use $p_k=Ck2^k$. Substituting yields $2C2^k=2^k$, so again $C=1/2$, but the additional factor $k$ changes the behavior.

This overlap between input and natural mode is an elementary example of resonance. For a root of multiplicity $m$, the trial is generally multiplied by $k^m$ in the nonzero exponential forcing case.

### 15.6.4 Arbitrary forcing

For an arbitrary forcing sequence, guessing a particular solution can be inconvenient. State-space representation converts the problem into a first-order matrix system with an input, enabling a general finite convolution formula.

That method also supports time-varying inputs and numerical implementation without symbolic solution.

---

## 15.7 State-space representation

### 15.7.1 A first-order vector representation

A higher-order recurrence can be encoded as a first-order system by remembering enough previous values.

For

$$
x_{k+2}=ax_{k+1}+bx_k+u_k,
$$

define

$$
z_k=\begin{bmatrix}x_{k+1}\\x_k\end{bmatrix}.
$$

Then

$$
z_{k+1}=
\begin{bmatrix}a&b\\1&0\end{bmatrix}z_k+
\begin{bmatrix}1\\0\end{bmatrix}u_k.
$$

The initial state is $(x_1,x_0)^T$, not $(x_0,x_1)^T$ under this convention. To read the original sequence at step $k$, select the second coordinate.

The matrix

$$
A=\begin{bmatrix}a&b\\1&0\end{bmatrix}
$$

is a companion matrix. Its characteristic polynomial $\det(\lambda I-A)=\lambda^2-a\lambda-b$ is precisely the characteristic polynomial of the scalar recurrence.

The extra state coordinate does not introduce a new mechanism; it stores history needed for the next update.

### 15.7.2 General discrete-time linear state space

A time-invariant linear system with inputs and outputs is

$$
\boxed{
x_{k+1}=Ax_k+Bu_k,\qquad y_k=Cx_k+Du_k.
}
$$

For $n$ state variables, $m$ inputs and $p$ outputs:

| Object | Dimension | Meaning |
|---|---|---|
| $x_k$ | $n\times1$ | State |
| $u_k$ | $m\times1$ | Input |
| $y_k$ | $p\times1$ | Output |
| $A$ | $n\times n$ | Internal state evolution |
| $B$ | $n\times m$ | Input-to-state influence |
| $C$ | $p\times n$ | State-to-output mapping |
| $D$ | $p\times m$ | Direct input-to-output influence |

An affine term $c$ may be added to the state equation. It can be represented as an additional constant input or by augmenting the state with a coordinate fixed at one:

$$
\begin{bmatrix}x_{k+1}\\1\end{bmatrix}
=\begin{bmatrix}A&c\\0&1\end{bmatrix}
\begin{bmatrix}x_k\\1\end{bmatrix}
+\begin{bmatrix}B\\0\end{bmatrix}u_k.
$$

The augmented matrix necessarily has an eigenvalue 1 associated with the constant coordinate. That eigenvalue does not by itself imply the physical state cannot converge.

### 15.7.3 Simultaneous versus sequential updates

Suppose

$$
x_{k+1}=0.5x_k+0.2y_k,\qquad
y_{k+1}=0.3x_k+0.6y_k.
$$

Both right-hand sides use the old state. Updating $x$ in place and then using the newly assigned $x$ when updating $y$ changes the transition law.

For $(x_k,y_k)=(10,0)$, the intended result is $(5,3)$. A sequential in-place implementation may instead obtain $(5,1.5)$.

The distinction is especially important in software simulators, cellular automata and synchronous digital circuits. In a clocked synchronous design, combinational next-state logic is evaluated from the old register state; the registers capture their next values together at the clock edge, subject to timing constraints. HDL elaboration constructs the circuit, whereas the state updates occur at runtime.

### 15.7.4 Example: two coupled stocks

Let $x_k$ and $y_k$ be amounts of a conserved material in two compartments. At each step, 20% of compartment 1 moves to compartment 2 and 10% of compartment 2 moves to compartment 1. There is no external flow.

$$
\begin{bmatrix}x_{k+1}\\y_{k+1}\end{bmatrix}
=\begin{bmatrix}0.8&0.1\\0.2&0.9\end{bmatrix}
\begin{bmatrix}x_k\\y_k\end{bmatrix}.
$$

The columns sum to one, so total material is conserved:

$$
x_{k+1}+y_{k+1}=x_k+y_k.
$$

Starting from $(30,0)$, the first three states are $(24,6)$, $(19.8,10.2)$ and $(16.86,13.14)$.

At equilibrium, $0.2x=0.1y$, hence $y=2x$. With total 30, the equilibrium is $(10,20)$. The eigenvalues are 1 and 0.7. The invariant total determines the coefficient of the eigenmode with eigenvalue 1; the other mode decays.

The full system does not attract every initial state to one common equilibrium. Each fixed total defines its own invariant set and equilibrium. This illustrates why stability claims must specify the relevant space and invariants.

---

## 15.8 Solving linear state-space systems

### 15.8.1 Homogeneous response

For $x_{k+1}=Ax_k$,

$$
x_k=A^kx_0.
$$

This is proved exactly as for the scalar homogeneous recurrence. Matrix multiplication captures interactions among state coordinates.

If $A=P\Lambda P^{-1}$ is diagonalizable, then

$$
A^k=P\Lambda^k P^{-1},\qquad
\Lambda^k=\operatorname{diag}(\lambda_1^k,\ldots,\lambda_n^k).
$$

The eigenvector coefficients $z_0=P^{-1}x_0$ evolve independently in this basis:

$$
x_k=\sum_i \lambda_i^k z_{0,i}v_i.
$$

Eigenvectors identify modes; eigenvalues determine their growth, decay and phase. This expression must be interpreted using complex eigenvectors where necessary, with conjugate contributions combining to give a real state.

### 15.8.2 Worked example: coupled decay

Let

$$
A=\begin{bmatrix}0.7&0.2\\0.2&0.7\end{bmatrix},\quad x_0=(4,0)^T.
$$

The eigenvectors $(1,1)^T$ and $(1,-1)^T$ have eigenvalues 0.9 and 0.5. Since $(4,0)=2(1,1)+2(1,-1)$,

$$
x_k=2(0.9)^k\begin{bmatrix}1\\1\end{bmatrix}
+2(0.5)^k\begin{bmatrix}1\\-1\end{bmatrix}.
$$

Thus the common-mode component decays gradually, while the difference between coordinates decays more rapidly. The original components approach each other before both become small.

At $k=1$ the expression gives $(2.8,0.8)^T$, matching direct multiplication.

### 15.8.3 Defective matrices and polynomial factors

Not every matrix has a complete eigenvector basis. Consider

$$
A=\begin{bmatrix}\lambda&1\\0&\lambda\end{bmatrix}
=\lambda I+N,\quad
N=\begin{bmatrix}0&1\\0&0\end{bmatrix}.
$$

Since $N^2=0$ and $N$ commutes with $\lambda I$, the binomial expansion yields

$$
A^k=\lambda^kI+k\lambda^{k-1}N\qquad(k\ge1),
$$

for nonzero $\lambda$. If $\lambda=0$, $A=N$ and $A^2=0$.

The term $k\lambda^{k-1}$ is the matrix counterpart of repeated characteristic roots in scalar recurrences.

For any Jordan block $\lambda I+N$ of size $m$, with $N^m=0$, the power expansion for nonzero $\lambda$ is

$$
(\lambda I+N)^k=\sum_{j=0}^{\min(k,m-1)}\binom kj\lambda^{k-j}N^j.
$$

Therefore even when all eigenvalues have magnitude less than one, the decay can include polynomial factors and substantial transient amplification.

### 15.8.4 Forced response

For

$$
x_{k+1}=Ax_k+Bu_k,
$$

unroll the recurrence:

$$
\boxed{x_k=A^kx_0+
\sum_{j=0}^{k-1}A^{k-1-j}Bu_j.}
$$

The proof uses induction, exactly as in Section 15.4. The sum is a matrix-valued convolution of past inputs with the impulse response.

Consider

$$
A=\begin{bmatrix}0.5&0\\0.2&0.5\end{bmatrix},
\quad B=\begin{bmatrix}1\\0\end{bmatrix},
\quad x_0=0.
$$

Apply a unit pulse $u_0=1$, then $u_k=0$ for $k\ge1$.

$$
x_1=B=(1,0)^T,\quad
x_2=AB=(0.5,0.2)^T,\quad
x_3=A^2B=(0.25,0.2)^T.
$$

The input acts directly on coordinate 1 but subsequently affects coordinate 2 through the coupling in $A$. This is a simple model of delayed influence.

If an output has $C=(0,1)$ and $D=0$, the input pulse is not visible at the output immediately or at step 1; it first appears at step 2.

### 15.8.5 Constant input and equilibrium

For $u_k=\bar u$,

$$
x^*=Ax^*+B\bar u.
$$

If $I-A$ is invertible,

$$
x^*=(I-A)^{-1}B\bar u.
$$

Computationally, solve the linear system rather than explicitly forming the inverse.

The deviation obeys $e_{k+1}=Ae_k$. Therefore a unique equilibrium need not attract trajectories: invertibility of $I-A$ excludes eigenvalue 1 but does not exclude eigenvalues of magnitude greater than one.

When $A^k\to0$,

$$
x_k=x^*+A^k(x_0-x^*)\to x^*.
$$

The corresponding matrix geometric series is

$$
\sum_{j=0}^{\infty}A^j=(I-A)^{-1}.
$$

For finite $k$, multiplying the partial sum by $I-A$ telescopes to $I-A^k$. The infinite identity follows by taking the limit.

---

## 15.9 Matrix convergence and amplification

### 15.9.1 Spectral radius

Recall Chapter 13: a square finite-dimensional matrix satisfies

$$
A^k\to0\quad\Longleftrightarrow\quad
\rho(A)=\max_i|\lambda_i(A)|<1.
$$

For sufficiency, the Jordan power formula gives terms polynomial in $k$ times exponentially decaying factors. For necessity, if $Av=\lambda v$ with $v\ne0$, then $A^kv=\lambda^kv$. When $|\lambda|\ge1$, that trajectory cannot decay to zero (using the complex extension if needed).

This criterion characterizes asymptotic stability of the origin for homogeneous linear discrete-time systems on the entire vector space. The boundary case $\rho(A)=1$ need not cause unbounded growth: identity and rotation matrices are counterexamples. But nontrivial Jordan blocks on the unit circle can cause unbounded polynomial growth.

We will distinguish stability, attraction and asymptotic stability systematically in Chapter 17.

### 15.9.2 The unit disk and discrete time

Continuous-time linear systems are often analyzed using eigenvalues in the complex left half-plane. Discrete-time systems use magnitudes relative to the unit circle.

A discrete eigenvalue $\lambda=re^{i\theta}$ has magnitude decay or growth factor $r$ per step. For instance:

- $\lambda=0.8$ gives monotone decay of a real positive scalar mode;
- $\lambda=-0.8$ gives sign-alternating decay;
- $\lambda=0.8e^{i\pi/4}$ gives damped oscillation;
- $\lambda=1.05$ gives exponential growth.

These classifications refer to modes, not necessarily monotonic behavior of each original coordinate.

### 15.9.3 Operator norm certificates

If a compatible induced norm satisfies $\|A\|\le q<1$, then

$$
\|A^k x_0\|\le q^k\|x_0\|.
$$

This sufficient condition certifies contraction at every step in the chosen norm.

For bounded inputs $\|u_j\|\le U$,

$$
\|x_k\|\le q^k\|x_0\|
+\|B\|U\frac{1-q^k}{1-q}.
$$

More generally, $\rho(A)<1$ in finite dimensions implies there exist constants $M>0$ and $q\in(\rho(A),1)$ with $\|A^k\|\le Mq^k$ in any fixed induced norm. This follows from the Jordan expansion since polynomial factors can be absorbed into a slightly slower geometric decay. The bound may include $M>1$ to account for transient amplification.

### 15.9.4 Nonnormal systems and transient effects

Take

$$
A=\begin{bmatrix}0.6&4\\0&0.6\end{bmatrix},\quad x_0=(0,1)^T.
$$

Its only eigenvalue is 0.6, but

$$
A^k x_0=\begin{bmatrix}4k(0.6)^{k-1}\\0.6^k\end{bmatrix}.
$$

The first states are

| $k$ | State |
|---:|---|
| 0 | $(0,1)$ |
| 1 | $(4,0.6)$ |
| 2 | $(4.8,0.36)$ |
| 3 | $(4.32,0.216)$ |
| 4 | $(3.456,0.1296)$ |

A state constraint such as $|x_{k,1}|\le3$ can be violated almost immediately, even though the unforced trajectory eventually decays.

A system may be mathematically stable in a long-term sense but still violate finite-horizon operational limits. In a workload or energy-storage problem, such transient behavior can matter more than its asymptotic equilibrium.

### 15.9.5 Computing matrix powers

Repeated simulation computes $A^kx_0$ with $k$ matrix-vector products. Exponentiation by squaring computes $A^k$ using $O(\log k)$ matrix-matrix multiplications by expressing $k$ in binary.

Which is cheaper depends on matrix structure, dimension and whether the full power is needed. A sparse matrix-vector product may cost far less than squaring a matrix, which can destroy sparsity. For a complete trajectory, repeated steps are necessary to obtain every state even if the final state can be computed faster.

Diagonalization can provide insight, but computing eigenvectors of a nearly defective matrix can be ill-conditioned. An analytical formula is not automatically a numerically stable algorithm.

---

## 15.10 Time-varying and switched systems

### 15.10.1 State-transition matrices

Consider

$$
x_{k+1}=A_kx_k+B_ku_k.
$$

For $k\ge j$, define the state-transition matrix

$$
\Phi(k,j)=
\begin{cases}
I,&k=j,\\
A_{k-1}A_{k-2}\cdots A_j,&k>j.
\end{cases}
$$

The ordering matters. In general, matrices do not commute. The transition matrix obeys

$$
\Phi(k,j)\Phi(j,\ell)=\Phi(k,\ell)
$$

when $\ell\le j\le k$.

The forced solution is

$$
x_k=\Phi(k,0)x_0+\sum_{j=0}^{k-1}\Phi(k,j+1)B_ju_j.
$$

In the time-invariant case, $\Phi(k,j)=A^{k-j}$ and the earlier formula is recovered. This general expression is particularly useful when operating conditions or policies change the evolution matrix over time.

### 15.10.2 Switching between stable modes

A switched linear model has a finite family of matrices and a switching sequence:

$$
x_{k+1}=A_{\sigma_k}x_k,\qquad \sigma_k\in\{1,\ldots,m\}.
$$

Do not assume that stable individual matrices guarantee stability under arbitrary switching.

For example,

$$
A_1=\begin{bmatrix}0.5&2\\0&0.5\end{bmatrix},\qquad
A_2=\begin{bmatrix}0.5&0\\2&0.5\end{bmatrix}.
$$

Each separately has spectral radius 0.5. But

$$
A_2A_1=\begin{bmatrix}0.25&1\\1&4.25\end{bmatrix}
$$

has trace 4.5 and determinant 0.0625. Its largest eigenvalue is

$$
\frac{4.5+\sqrt{20}}2>1.
$$

If the modes alternate $1,2,1,2,\ldots$, the two-step map is $A_2A_1$. Starting along its dominant eigenvector produces exponential growth across pairs of steps.

This is a mathematical example, not evidence that switching inference scheduling policies inherently destabilizes a real runtime. To establish such a claim one would need a validated dynamical model of that runtime.

### 15.10.3 A common contraction certificate

A sufficient condition for arbitrary switching to decay is that there exists a single norm and $q<1$ such that

$$
\|A_i\|\le q\quad\text{for every mode }i.
$$

Then

$$
\|x_k\|\le q^k\|x_0\|
$$

regardless of mode sequence. The crucial word is *single*: different norms providing individual bounds are not enough to multiply their contraction factors without accounting for changes of norm.

When switching is controlled, additional constraints such as minimum dwell times, feasible mode transitions or switching costs can matter. These belong to advanced hybrid systems and sequential decisions; here we establish why transition ordering is mathematically substantive.

---

## 15.11 Inputs, outputs and feedback

### 15.11.1 Open-loop versus closed-loop

In an open-loop model, the input sequence $(u_k)$ is prescribed independently of the evolving state. In closed-loop operation, current information determines the action.

Suppose

$$
x_{k+1}=Ax_k+Bu_k,\qquad u_k=-Kx_k.
$$

Substituting the feedback law gives

$$
x_{k+1}=(A-BK)x_k.
$$

The state matrix of the closed-loop system differs from that of the uncontrolled system. The feedback gain $K$ shapes the modes.

For a scalar model $x_{k+1}=1.2x_k+u_k$, set $u_k=-0.7x_k$. The resulting state update is $x_{k+1}=0.5x_k$. Without feedback, errors grow; with this ideal linear feedback they decay.

This conclusion assumes the input is unconstrained and the state fully observed. If $u_k$ is limited, delayed or computed from a noisy measurement, the actual model differs.

### 15.11.2 Feedback around a desired state

Suppose we seek equilibrium $x_{\mathrm{ref}}$ for

$$
x_{k+1}=a x_k+bu_k.
$$

If $b\ne0$, a constant input maintaining the target is

$$
u_{\mathrm{ref}}=\frac{(1-a)x_{\mathrm{ref}}}{b}.
$$

A feedback law

$$
u_k=u_{\mathrm{ref}}-K(x_k-x_{\mathrm{ref}})
$$

then yields

$$
e_{k+1}=(a-bK)e_k,\quad e_k=x_k-x_{\mathrm{ref}}.
$$

The condition $|a-bK|<1$ makes errors decay, provided the required inputs remain feasible. The same mode can be produced by different gains when the dynamics and input scaling are changed.

### 15.11.3 Saturation

A realistic actuator may constrain $u$ to $[-U,U]$. Define

$$
\operatorname{sat}_U(v)=\min(U,\max(-U,v)).
$$

Then $u_k=\operatorname{sat}_U(-Kx_k)$ makes the closed-loop dynamics nonlinear:

$$
x_{k+1}=ax_k+b\operatorname{sat}_U(-Kx_k).
$$

Near zero, for $U>0$ and finite gain, the saturation is inactive, so the local dynamics agree with linear feedback. Far away, bounded action may be insufficient to counter an unstable natural mode.

For $a=1.2,b=1,K=0.7,U=1$, the unsaturated region is $|x|\le1/0.7$. If $x>5$, then even the largest negative input $-1$ gives $1.2x-1>x$. No admissible input can force immediate decay there under this model.

The linear stability result is local to the operating regime. Real constraints require a feasible region or reachable-set analysis.

### 15.11.4 Delayed feedback

If the action uses the preceding state,

$$
u_k=-Kx_{k-1},
$$

then

$$
x_{k+1}=ax_k-bKx_{k-1}.
$$

This is a second-order recurrence. Its characteristic polynomial $\lambda^2-a\lambda+bK$ differs from the delay-free scalar factor $a-bK$.

For $a=b=1$ and $K=1.2$, the delay-free factor is $-0.2$, whose magnitude is below one. With one-step delay, the characteristic roots are complex with product 1.2 and magnitude $\sqrt{1.2}>1$. The delay can fundamentally change the qualitative behavior.

In practice, a policy may rely on delayed telemetry, batched counters or periodically refreshed estimators. A model that ignores observation delay may overstate responsiveness.

---

## 15.12 Reachability and observability — a first look

State-space models raise two separate questions:

- Can available inputs move the system to a desired state?
- Can the hidden state be reconstructed from available outputs?

These are central topics in later control and estimation study.

### 15.12.1 Reachability

For the linear system $x_{k+1}=Ax_k+Bu_k$, after $n$ steps,

$$
x_n-A^nx_0=
\begin{bmatrix}B&AB&\cdots&A^{n-1}B\end{bmatrix}
\begin{bmatrix}u_{n-1}\\u_{n-2}\\\vdots\\u_0\end{bmatrix}.
$$

The block matrix

$$
\mathcal C=\begin{bmatrix}B&AB&\cdots&A^{n-1}B\end{bmatrix}
$$

is the reachability matrix (also commonly called the controllability matrix). With unconstrained real inputs, every target state can be reached from any initial state in $n$ steps exactly when its rank is $n$.

If the rank is smaller, the reachable displacement lies in a proper subspace. Additional steps do not enlarge the span beyond the first $n$ powers, by the Cayley–Hamilton theorem.

**Example.** Let

$$
A=\begin{bmatrix}0.5&0\\1&0.5\end{bmatrix},\quad
B=\begin{bmatrix}1\\0\end{bmatrix}.
$$

Then $\mathcal C=[B,AB]=\begin{bmatrix}1&0.5\\0&1\end{bmatrix}$, which has full rank. Starting at zero, $x_2=B u_1+ABu_0=(u_1+0.5u_0,u_0)^T$. To reach $(3,2)^T$, choose $u_0=2,u_1=2$.

If the inputs were restricted to $|u_i|\le1$, this particular target would not be reachable in two steps. The rank test concerns the unconstrained linear model, not arbitrary resource-constrained control.

### 15.12.2 Observability

For $y_k=Cx_k$ with zero known input, the first $n$ outputs satisfy

$$
\begin{bmatrix}y_0\\y_1\\\vdots\\y_{n-1}\end{bmatrix}
=\begin{bmatrix}C\\CA\\\vdots\\CA^{n-1}\end{bmatrix}x_0
=\mathcal O x_0.
$$

The matrix $\mathcal O$ is the observability matrix. When $\operatorname{rank}(\mathcal O)=n$, the initial state can be uniquely recovered from these outputs in exact arithmetic.

Known input contributions can be subtracted using the forced response formula. Unknown disturbances, measurement noise and ill-conditioning complicate actual estimation.

For the previous $A$, take $C=(0,1)$:

$$
\mathcal O=\begin{bmatrix}0&1\\1&0.5\end{bmatrix}.
$$

It has full rank: $y_0=x_{0,2}$ and $y_1=x_{0,1}+0.5x_{0,2}$. We can recover both initial coordinates despite having only one scalar observation per step.

If instead $C=(1,0)$, then $CA=(0.5,0)$ and the rank is one. The second state cannot be inferred from this output because it has no influence on coordinate 1.

These calculations use the exact specified matrices. In a real inference server, total throughput observation alone may be insufficient to reconstruct hidden workload composition. Observability is a property of the chosen dynamics and measurement model, not merely the number of sensors.

---

## 15.13 Nonlinear maps, fixed points and local linearization

### 15.13.1 Fixed points and invariance

For a nonlinear autonomous system $x_{k+1}=F(x_k)$, a fixed point satisfies $F(x^*)=x^*$. If initialized exactly there, the trajectory remains there.

A fixed point is not necessarily a desirable state, unique, or attracting. A queue may have an empty fixed point under one workload and no finite equilibrium under sustained overload. A nonlinear map may have several equilibria within the same domain.

Consider

$$
F(x)=x^2,\quad X=[0,1].
$$

The fixed points are 0 and 1. Every $0<x_0<1$ yields $x_k=x_0^{2^k}\to0$, whereas starting at 1 stays at 1. The first point attracts the interval $[0,1)$; the second does not attract nearby points from within the interval.

The **basin of attraction** of a fixed point is the set of initial states in the specified domain whose trajectories converge to it.

### 15.13.2 Local derivative test in one dimension

Suppose $F$ is continuously differentiable near $x^*$, with $F(x^*)=x^*$. For a perturbation $e_k=x_k-x^*$,

$$
e_{k+1}=F(x^*+e_k)-F(x^*)=F'(x^*)e_k+o(|e_k|).
$$

If $|F'(x^*)|<1$, continuity implies $|F'(x)|\le q<1$ in a sufficiently small interval about the fixed point. The mean value theorem gives $|F(x)-x^*|\le q|x-x^*|$, so sufficiently nearby states stay nearby and converge geometrically.

If $|F'(x^*)|>1$, for sufficiently small nonzero errors the magnitude increases by at least a factor strictly greater than one. This implies instability: arbitrarily small perturbations eventually leave a sufficiently small neighborhood, provided the domain admits those perturbations.

When $|F'(x^*)|=1$, first-order analysis is inconclusive. Compare near zero:

$$
F_1(x)=x-x^3,\qquad F_2(x)=x+x^3.
$$

Both derivatives at zero equal 1. For sufficiently small nonzero $x$, the first reduces magnitude and preserves sign; its iterates converge to zero. The second increases magnitude and makes zero unstable.

The same first derivative can therefore hide opposite nonlinear tendencies.

### 15.13.3 Vector nonlinear maps

Let $F:\mathbb R^n\to\mathbb R^n$ be $C^1$ near a fixed point. Taylor expansion gives

$$
e_{k+1}=J_F(x^*)e_k+r(e_k),
\quad \|r(e)\|=o(\|e\|).
$$

The Jacobian $J_F(x^*)$ is the local state-transition matrix. If an induced norm has $\|J_F(x^*)\|<1$, a local contraction follows by continuity and the line-segment argument from Chapter 13.

More generally, spectral radius strictly below one is sufficient for local asymptotic stability under these smoothness assumptions; one can construct an equivalent norm making the linearized map contractive, or analyze a sufficiently high iterate whose derivative is a contracting matrix power. For the latter approach, choose $m$ with $\|J_F(x^*)^m\|<1$. By the chain rule this is the derivative of $F^m$ at the fixed point, so the subsequence of $m$-step iterates converges locally. The intermediate iterates converge as well by continuity of the finitely many maps $F^j$.

An eigenvalue outside the unit circle implies local instability under the standard differentiability hypotheses for an interior fixed point. We defer the general instability proof and the delicate unit-circle case to Chapter 17.

### 15.13.4 Worked example: a coupled nonlinear update

Consider

$$
F(x,y)=\begin{bmatrix}
0.6x+0.1y^2\\
0.2x+0.5y
\end{bmatrix}.
$$

The origin is fixed, and the Jacobian there is

$$
J_F(0,0)=\begin{bmatrix}0.6&0\\0.2&0.5\end{bmatrix}.
$$

Its eigenvalues are 0.6 and 0.5; its induced infinity norm is 0.7. More directly,

$$
J_F(x,y)=\begin{bmatrix}0.6&0.2y\\0.2&0.5\end{bmatrix}.
$$

For $|x|,|y|\le1$, the maximum absolute row sum is at most 0.8. Since $F(0)=0$, the box is forward invariant and the map contracts there. Thus every initialization in that box converges to zero with the bound $\|x_k\|_\infty\le0.8^k\|x_0\|_\infty$.

Outside the box, the quadratic term can dominate. The local result gives no global guarantee.

### 15.13.5 Periodic orbits

A point is periodic with period $p$ when

$$
F^p(x)=x
$$

and no smaller positive iterate returns it to the same point. A fixed point is a period-one orbit.

For $F(x)=1-x$ on $[0,1]$, every point returns after two applications. The point $1/2$ is fixed; every other point has period two.

A period-$p$ orbit can be studied as a fixed point of the $p$-fold map. For a scalar differentiable map, the chain rule gives the multiplier at a periodic point:

$$
(F^p)'(x_0)=\prod_{j=0}^{p-1}F'(x_j).
$$

When its magnitude is below one, the corresponding periodic orbit locally attracts perturbations in the usual phase-specific sense. When it is greater than one, the orbit is unstable. Unit magnitude requires further analysis.

---

## 15.14 The logistic map and nonlinear regimes

The logistic map is a compact example of how qualitative behavior changes as a single parameter varies.

$$
\boxed{x_{k+1}=r x_k(1-x_k),\quad x_k\in[0,1],\quad0\le r\le4.}
$$

Here $x_k$ is dimensionless. The parameter $r$ is also dimensionless. This model is distinct from the continuous logistic differential equation introduced in Chapter 14, despite the similar quadratic expression.

### 15.14.1 Forward invariance

For $x\in[0,1]$, $x(1-x)\ge0$. Completing the square,

$$
x(1-x)=\frac14-(x-\tfrac12)^2\le\frac14.
$$

Thus $0\le F(x)\le r/4\le1$. The interval is forward invariant for $0\le r\le4$.

For $r>4$, the midpoint maps above 1, so this domain is not forward invariant in general. A normalized population model would need justification for using such a parameter range or extending the state domain.

### 15.14.2 Equilibria

Solve $x=r x(1-x)$:

$$
x[r(1-x)-1]=0.
$$

Thus $x_0^*=0$ always, and for $r>0$ the second algebraic fixed point is $x_1^*=1-1/r$. This second point belongs to $[0,1]$ when $r\ge1$; at $r=1$ it coincides with zero.

The derivative is

$$
F'(x)=r(1-2x).
$$

At zero, the multiplier is $r$. For $0\le r<1$, zero attracts; at $r>1$ it is unstable relative to the interval.

At the nonzero equilibrium,

$$
F'(x_1^*)=2-r.
$$

For $1<r<3$, its magnitude is less than one, giving local attraction. For $1<r<2$ the local multiplier is positive; for $2<r<3$ it is negative, so sufficiently small deviations generally alternate in sign. At $r=2$ the multiplier is zero, and the quadratic term dominates near the fixed point.

For $r>3$ the nonzero fixed point has multiplier magnitude greater than one and is unstable. At $r=1$ or $r=3$, the derivative test alone is not decisive.

### 15.14.3 A period-two orbit

Nontrivial period-two points satisfy $F(F(x))=x$ but $F(x)\ne x$. Factoring,

$$
F(F(x))-x
=x(rx-r+1)\left[-r^2x^2+r(r+1)x-(r+1)\right].
$$

This factorization includes the two fixed points and a quadratic factor. Solving that factor gives

$$
x_\pm=\frac{r+1\pm\sqrt{(r-3)(r+1)}}{2r}.
$$

For $r>3$ up to 4 these are distinct points in the unit interval and form a two-cycle. At $r=3$ they coincide with the nonzero fixed point.

The two-step multiplier is $F'(x_+)F'(x_-)$, which simplifies using the sum and product of the roots:

$$
m_2=-r^2+2r+4.
$$

At $r=3.2$, the two points are approximately 0.5130 and 0.7995, and $m_2=0.16$, giving local attraction. The multiplier reaches $-1$ at $r=1+\sqrt6\approx3.44949$. The period-two orbit is locally attracting for $3<r<1+\sqrt6$.

This example introduces **period doubling**: a regime in which a fixed point loses stability and a two-cycle becomes relevant. More general bifurcation analysis and critical-parameter behavior will be developed in Chapter 17.

### 15.14.4 Numerical trajectories and interpretation

Starting from $x_0=0.2$, examples include:

| $r$ | Typical observed regime for this initialization after transients |
|---:|---|
| 0.5 | Approach zero |
| 2.5 | Approach fixed point 0.6 |
| 3.2 | Approach two-cycle |
| 3.5 | Approach four-cycle |
| 4.0 | Irregular nonperiodic-looking transient in finite simulation |

A finite trajectory alone cannot prove chaos, invariant distribution or nonperiodicity. Floating-point implementation has a finite set of representable states and eventually repeats or reaches another numerical exceptional state if the deterministic update remains defined. That finite-precision behavior need not reproduce the infinite-time real-valued model.

At $r=4$ one exact identity gives insight. If $x_0=\sin^2\theta$, then

$$
x_k=\sin^2(2^k\theta)
$$

because $4\sin^2\theta\cos^2\theta=\sin^2(2\theta)$. Repeated angle doubling can produce strong sensitivity to initial conditions. Some special initial states are periodic or eventually land at zero, so it is not correct to say that every orbit at $r=4$ is chaotic.

The lesson is that deterministic dynamics do not imply simple or easily predictable long-term behavior.

---

## 15.15 Discrete dynamics versus discretized continuous dynamics

### 15.15.1 An inherently discrete model

If inventory is reconciled each day, a recurrence can describe the intended time-step law directly. The step is a feature of the model.

If a differential equation describes continuous dynamics, however, a recurrence may be an approximation used by a numerical method. Its properties may differ from those of the underlying equation.

For the continuous equation

$$
\dot x=-kx,\qquad k>0,
$$

the exact solution is $x(t)=e^{-kt}x(0)$. Sampling at step $h$ gives the exact transition

$$
x_{j+1}=e^{-kh}x_j.
$$

Forward Euler approximates the change over $h$ by the initial slope times $h$:

$$
x_{j+1}=x_j-hkx_j=(1-hk)x_j.
$$

### 15.15.2 Numerical stability restrictions

The continuous solution decreases toward zero for any $k>0$. The Euler map decays asymptotically only if

$$
|1-hk|<1
\quad\Longleftrightarrow\quad 0<hk<2.
$$

If $1<hk<2$, the numerical solution changes sign, even though a positive exact solution never becomes negative. Thus asymptotic numerical stability does not guarantee positivity or high accuracy.

For $hk>2$, Euler is unstable: the numerical error can grow while the true solution decays.

A numerical simulation of a stable process may display instability solely because of its time-step choice. In Chapter 16 we will study the differential-equation side of this relationship.

### 15.15.3 Logistic differential equation and discrete maps

Recall

$$
\dot N=r_cN(1-N/K)
$$

with continuous growth rate $r_c$ (inverse time). Set $y=N/K$ and use Euler with time step $h$:

$$
y_{k+1}=y_k+hr_c y_k(1-y_k)
=(1+a)y_k-a y_k^2,\quad a=hr_c.
$$

This is not the same formula as the canonical logistic map $x_{k+1}=r x_k(1-x_k)$ when one simply sets $x=y$. For $a>0$, the change of variables

$$
x_k=\frac{a}{1+a}y_k,\qquad r=1+a
$$

does produce the canonical quadratic map.

But the physical carrying-capacity interval $0\le y\le1$ corresponds to $0\le x\le a/(1+a)$, not the entire canonical unit interval. If an Euler trajectory leaves that physical range, one should check the time step and modelling interpretation before attributing the observed oscillation to biological dynamics.

The exact continuous logistic solution sampled at step $h>0$ evolves monotonically toward carrying capacity for positive initial population below $K$. The exact sampled transition is a rational function, not Euler's quadratic map:

$$
y_{k+1}=\frac{y_k}{y_k+(1-y_k)e^{-r_ch}}.
$$

This distinction is important in experiments: apparent bifurcations can be properties of a discretization rather than the continuous process being approximated.

---

## 15.16 Sensitivity and error propagation

### 15.16.1 Sensitivity to initial conditions

For differentiable autonomous $F$, let $J_k=J_F(x_k)$. The derivative of the state after $k$ steps with respect to $x_0$ is

$$
S_k=\frac{\partial x_k}{\partial x_0},
\qquad S_0=I.
$$

By the chain rule,

$$
S_{k+1}=J_kS_k,\qquad
S_k=J_{k-1}\cdots J_0.
$$

For a scalar map,

$$
\frac{\partial x_k}{\partial x_0}=\prod_{j=0}^{k-1}F'(x_j).
$$

A single derivative above one does not determine long-term sensitivity. The entire product matters.

A finite-time logarithmic growth estimate for a scalar trajectory is

$$
\ell_N=\frac1N\sum_{j=0}^{N-1}\ln|F'(x_j)|.
$$

When derivatives are nonzero, this equals $N^{-1}\ln|S_N|$. A positive estimate indicates amplification of infinitesimal perturbations over that trajectory interval; a negative estimate indicates contraction over the interval. A zero derivative requires special handling rather than taking an ordinary finite logarithm.

A limiting quantity of this type is related to Lyapunov exponents. Finite-time results do not prove the existence of a limit or establish chaos, and vector systems require appropriate direction and numerical normalization.

### 15.16.2 Sensitivity to parameters

Suppose

$$
x_{k+1}=F(x_k,u_k;\theta),
$$

with fixed input sequence and differentiable dependence. Let $P_k=\partial x_k/\partial\theta$. Differentiating,

$$
P_{k+1}=J_xF(x_k,u_k;\theta)P_k+J_\theta F(x_k,u_k;\theta).
$$

The initial condition is $P_0=\partial x_0/\partial\theta$. This is a driven linear recurrence for sensitivities along the nonlinear trajectory.

If $u_k=\pi(x_k;\theta)$ depends on the state and parameter, the total derivatives must include contributions through the policy via the chain rule. Nondifferentiable mode changes can invalidate the classical derivative at boundaries.

**Example.** For $x_{k+1}=a x_k+b$ and fixed $x_0$, the derivative with respect to $b$ satisfies $p_{k+1}=a p_k+1$, $p_0=0$. Thus $p_k=(1-a^k)/(1-a)$ for $a\ne1$. This matches differentiating the closed-form affine solution.

### 15.16.3 Accumulated errors

Let the exact trajectory be $x_{k+1}=F(x_k)$ and an implementation produce

$$
\widehat x_{k+1}=F(\widehat x_k)+\eta_k.
$$

If $F$ is Lipschitz with constant $L$ over a domain containing both trajectories, then

$$
e_{k+1}\le L e_k+\|\eta_k\|,\quad e_k=\|\widehat x_k-x_k\|.
$$

Repeated substitution gives

$$
e_k\le L^ke_0+\sum_{j=0}^{k-1}L^{k-1-j}\|\eta_j\|.
$$

For uniform update error $\|\eta_k\|\le\delta$:

- If $L<1$, accumulated error is bounded by a geometric expression with limiting upper bound $\delta/(1-L)$.
- If $L=1$, the bound is $e_0+k\delta$.
- If $L>1$, the bound grows geometrically in the worst case.

These are upper bounds, not exact predictions. A global Lipschitz constant can be conservative. For long nonlinear chaotic trajectories, floating-point and parameter errors can make pointwise prediction difficult even when statistical properties of a model are useful.

---

## 15.17 Case study — stateful inference capacity adaptation

Suppose we are studying when an inference runtime should adjust its execution mode in response to a changing workload. The aim is to illustrate state, control, transition ordering, resource constraints and switching overhead, not to produce a validated policy for a real accelerator.

### 15.17.1 State and observation

Let $q_k$ be aggregate waiting work at the start of slot $k$, $a_k$ newly offered work, $\widehat a_k$ a smoothed estimate of recent offered work, and $p_k\in\{0,1\}$ the previous execution mode.

Define

$$
x_k=(q_k,\widehat a_k,p_k),\quad w_k=a_k.
$$

The estimate and previous mode are state variables because they affect later decisions and costs. In particular, if two servers have the same queue but different previous modes, switching costs can differ.

Suppose current arrivals are observable before selecting mode $u_k$. The estimate is updated after the current slot:

$$
\widehat a_{k+1}=0.5\widehat a_k+0.5a_k.
$$

Hence $\widehat a_k$ represents preceding arrivals only. Using $\widehat a_{k+1}$ for the decision without specifying that new observation is already available would introduce an indexing inconsistency.

### 15.17.2 Feasible transition

Use buffer capacity $B=12$ work units and service capacities $c(0)=4$, $c(1)=8$ per slot. We assume admission before service and no explicit switching-induced capacity loss in the basic example.

$$
\begin{aligned}
w_k^{\rm adm}&=\min(B,q_k+a_k),\\
r_k&=q_k+a_k-w_k^{\rm adm},\\
d_k&=\min(w_k^{\rm adm},c(u_k)),\\
q_{k+1}&=w_k^{\rm adm}-d_k,\\
p_{k+1}&=u_k.
\end{aligned}
$$

This preserves nonnegative backlog and the workload conservation identity $q_k+a_k=q_{k+1}+r_k+d_k$. As Chapter 14 discussed, these are aggregate work units, not necessarily individual requests.

A mode-change penalty can appear in a stage cost; if switching also incurs execution stall, the service law must explicitly account for it. A cost term by itself does not reduce service.

### 15.17.3 Hysteresis policy

Let the pressure score be $s_k=q_k+a_k$, available before mode selection. Define a policy with separate switching thresholds:

$$
u_k=\begin{cases}
1,&p_k=0,\ s_k\ge9,\\
0,&p_k=1,\ s_k\le4,\\
p_k,&\text{otherwise}.
\end{cases}
$$

The interval $4<s_k<9$ preserves the previous mode. This is hysteresis: behavior depends not only on the current pressure score but also on history encoded by the previous mode.

By comparison, a single-threshold rule $u_k=\mathbf1\{s_k\ge7\}$ can switch back and forth when pressure crosses its threshold repeatedly.

The hysteresis rule is a deterministic policy, not the solution of a proven optimal control problem. The particular thresholds are synthetic choices.

### 15.17.4 Trace of hysteresis operation

Use $x_0=(0,0,0)$ and arrivals $(4,4,10,10,3,3,3,0)$.

| Slot | $q_k$ | $a_k$ | $s_k$ | Mode $u_k$ | Rejected | Completed | $q_{k+1}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 4 | 4 | 0 | 0 | 4 | 0 |
| 1 | 0 | 4 | 4 | 0 | 0 | 4 | 0 |
| 2 | 0 | 10 | 10 | 1 | 0 | 8 | 2 |
| 3 | 2 | 10 | 12 | 1 | 0 | 8 | 4 |
| 4 | 4 | 3 | 7 | 1 | 0 | 7 | 0 |
| 5 | 0 | 3 | 3 | 0 | 0 | 3 | 0 |
| 6 | 0 | 3 | 3 | 0 | 0 | 3 | 0 |
| 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

Total arrivals and completions both equal 37; no workload is rejected and final queue is zero. There are two switches.

The estimate evolves independently according to the moving-average equation: after the first two slots it is 3, after slot 2 it is 6.5, and after slot 3 it is 8.25. A future policy could use this estimate, which may be beneficial under noisy pressure measurements, but also lags sudden changes. In the present policy it is included to demonstrate state augmentation and is recorded rather than used.

### 15.17.5 Comparing objectives and schedules

Use the illustrative cost

$$
J=\sum_{k=0}^{N-1}\left[q_{k+1}+5r_k+2u_k+
3\mathbf1\{u_k\ne p_k\}\right]+2q_N.
$$

The terms are abstract comparable cost units, with one-second slots. Hysteresis incurs backlog sum 6, zero rejection, three high-mode slots and two switches, so $J=18$.

A full evaluation would compare low-mode, high-mode, single-threshold and hysteresis policies on multiple workload shapes; report backlog, rejected work, mode dwell time, switching count and the components of the cost separately; and investigate sensitivity to switching overhead.

A policy that minimizes this toy objective need not minimize per-request latency, energy usage or fairness. The state and cost must be expanded and validated for the intended research claim.

### 15.17.6 A connection to sequential decision problems

A finite-horizon controlled dynamical system may optimize

$$
\min_{u_{0:N-1}}\ \sum_{k=0}^{N-1}c_k(x_k,u_k)+c_N(x_N),
\quad
x_{k+1}=F_k(x_k,u_k,w_k),
\quad
u_k\in U_k(x_k).
$$

If future disturbances are unknown when decisions are taken, the decision rule must respect information timing. This leads to sequential policies and, once transition randomness is specified, to Markov decision processes.

Chapter 13 showed the contraction of a discounted Bellman operator. Here we define the state transitions that give such an operator its content. The mathematics of finding optimal policies belongs principally to Volumes IV and V.

---

## 15.18 Computational laboratory — a discrete-time simulation framework

Each code block below is a standalone Python experiment using the standard library. The models are educational and small enough to inspect by hand. They do not provide production numerical libraries or a validated inference simulator.

### 15.18.1 Transition, policy and invariant interfaces

A useful simulator separates the state dynamics from the policy, forcing data and invariant tests. A frozen dataclass helps avoid accidentally changing an old state while constructing the next one.

~~~python
from dataclasses import dataclass
from typing import Callable, TypeVar, Iterable, Generic

X = TypeVar("X")
U = TypeVar("U")
W = TypeVar("W")

@dataclass(frozen=True)
class Step(Generic[X,U,W]):
    k: int
    before: X
    action: U
    disturbance: W
    after: X

def simulate(initial: X, disturbances: Iterable[W],
             policy: Callable[[int,X,W],U],
             transition: Callable[[int,X,U,W],X],
             invariant: Callable[[Step[X,U,W]],bool]):
    state = initial
    trace = []
    for k,w in enumerate(disturbances):
        action = policy(k,state,w)
        after = transition(k,state,action,w)
        event = Step(k,state,action,w,after)
        if not invariant(event):
            raise ValueError(f"invariant failed at step {k}")
        trace.append(event)
        state = after
    return state,tuple(trace)

@dataclass(frozen=True)
class Queue:
    waiting: int
    estimate: float
    previous_mode: int
    rejected_total: int = 0
    completed_total: int = 0

def policy(k,x,a):
    score = x.waiting+a
    if x.previous_mode == 0 and score >= 9:
        return 1
    if x.previous_mode == 1 and score <= 4:
        return 0
    return x.previous_mode

def transition(k,x,u,a):
    if u not in (0,1) or not isinstance(a,int) or a < 0:
        raise ValueError("invalid action or arrivals")
    admitted = min(12,x.waiting+a)
    rejected = x.waiting+a-admitted
    completed = min(admitted,(4,8)[u])
    return Queue(admitted-completed,0.5*x.estimate+0.5*a,u,
                 x.rejected_total+rejected,x.completed_total+completed)

def invariant(t):
    x,y = t.before,t.after
    r = y.rejected_total-x.rejected_total
    d = y.completed_total-x.completed_total
    return (0 <= y.waiting <= 12 and
            r >= 0 and 0 <= d <= (4,8)[t.action] and
            x.waiting+t.disturbance == y.waiting+r+d and
            y.previous_mode == t.action and y.estimate >= 0)

def cost(trace):
    total = 0
    for e in trace:
        r = e.after.rejected_total-e.before.rejected_total
        total += e.after.waiting+5*r+2*e.action+3*(e.action!=e.before.previous_mode)
    return total+2*trace[-1].after.waiting if trace else total

arrivals = (4,4,10,10,3,3,3,0)
initial = Queue(0,0.,0)
final,trace = simulate(initial,arrivals,policy,transition,invariant)
assert [e.after.waiting for e in trace] == [0,0,2,4,0,0,0,0]
assert [e.action for e in trace] == [0,0,1,1,1,0,0,0]
assert final.completed_total == 37 and final.rejected_total == 0
assert cost(trace) == 18

for name,p in {
    "low": lambda k,x,a: 0,
    "high": lambda k,x,a: 1,
    "single_threshold": lambda k,x,a: int(x.waiting+a >= 7),
    "hysteresis": policy
}.items():
    final,t = simulate(initial,arrivals,p,transition,invariant)
    print(name,cost(t),final)
~~~

The policy sees the current disturbance because the model explicitly assumes that arrivals are observable before selection. For a decision made before observing arrivals, change the interface so the policy does not receive $w$; otherwise the experiment gives it information it should not have.

The generic simulator assumes immutable states or an implementation that returns fresh state values. Mutable objects shared between steps can corrupt historical traces unless copied or otherwise managed.

### 15.18.2 Exact affine and forced recurrence tests

Use rational arithmetic to validate algebraic identities without relying on a floating-point tolerance. This provides a strong regression test for indexing errors.

~~~python
from fractions import Fraction as Q
from random import Random

def iterate(a,x0,inputs):
    x = x0
    for u in inputs:
        x = a*x+u
    return x

def closed(a,x0,inputs):
    k = len(inputs)
    return a**k*x0+sum(
        (a**(k-1-j)*u for j,u in enumerate(inputs)),Q(0))

rng = Random(2027)
for _ in range(200):
    a = Q(rng.randint(-5,5),rng.randint(1,5))
    x0 = Q(rng.randint(-9,9),rng.randint(1,5))
    inputs = tuple(Q(rng.randint(-5,5),rng.randint(1,5))
                   for _ in range(rng.randrange(0,15)))
    assert iterate(a,x0,inputs) == closed(a,x0,inputs)

for a in (Q(-1),Q(0),Q(1),Q(1,2),Q(2)):
    for k in range(12):
        b = Q(3)
        x0 = Q(-2)
        expected = x0+k*b if a==1 else a**k*x0+b*(1-a**k)/(1-a)
        assert iterate(a,x0,(b,)*k) == expected

print("200 randomized recurrence trials passed")
~~~

Exact rational arithmetic is useful for small algebraic tests. It is not generally efficient for long real-valued simulation: numerator and denominator sizes can grow substantially.

### 15.18.3 Matrix evolution and independent verification

Compare iterative state updates, exponentiation by squaring and the explicit forced response. We again use rational values to test identities exactly.

~~~python
from fractions import Fraction as Q
from random import Random

def matmul(A,B):
    if not A or not B or len(A[0]) != len(B):
        raise ValueError("matrix dimensions")
    cols = tuple(zip(*B))
    return tuple(tuple(sum((a*b for a,b in zip(row,col)),Q(0))
                       for col in cols) for row in A)

def matvec(A,x):
    if any(len(row)!=len(x) for row in A):
        raise ValueError("vector dimensions")
    return tuple(sum((a*b for a,b in zip(row,x)),Q(0)) for row in A)

def add(x,y):
    if len(x)!=len(y):
        raise ValueError("vector dimensions")
    return tuple(a+b for a,b in zip(x,y))

def power(A,k):
    n=len(A)
    if k<0 or any(len(row)!=n for row in A):
        raise ValueError("expected square matrix and nonnegative power")
    result=tuple(tuple(Q(i==j) for j in range(n)) for i in range(n))
    while k:
        if k&1:
            result=matmul(result,A)
        A=matmul(A,A)
        k//=2
    return result

rng=Random(2027)
for _ in range(200):
    A=tuple(tuple(Q(rng.randint(-3,3),4) for _ in range(2)) for _ in range(2))
    x0=tuple(Q(rng.randint(-3,3)) for _ in range(2))
    inputs=tuple(tuple(Q(rng.randint(-3,3)) for _ in range(2))
                 for _ in range(rng.randrange(0,10)))
    direct=x0
    for u in inputs:
        direct=add(matvec(A,direct),u)
    k=len(inputs)
    expected=matvec(power(A,k),x0)
    for j,u in enumerate(inputs):
        expected=add(expected,matvec(power(A,k-1-j),u))
    assert direct==expected
print("200 matrix forced-response trials passed")

A=((Q(8,10),Q(1,10)),(Q(2,10),Q(9,10)))
x=(Q(30),Q(0))
for j in range(50):
    x=matvec(A,x)
    assert sum(x)==30 and min(x)>=0
assert abs(float(x[0])-10)<1e-6
print("conserved two-compartment state:",tuple(map(float,x)))
~~~

The input in this test already represents $Bu_k$, so the update is $Ax_k+u_k$ with $B=I$. To test arbitrary input matrices, compute each $Bu_k$ explicitly before summation.

The code expects rectangular, compatible matrices; it does not provide the comprehensive shape, arithmetic range, dtype and dimension validation required in a general library.

### 15.18.4 Logistic-map regimes and derivative test

The following experiment numerically observes fixed-point and periodic regimes and validates analytically derived two-cycle values.

~~~python
from math import sqrt, isclose, log

def logistic(r,x):
    return r*x*(1-x)

def orbit(r,x0,n):
    if not (0<=r<=4 and 0<=x0<=1 and n>=0):
        raise ValueError("outside model domain")
    x=x0
    out=[x]
    for _ in range(n):
        x=logistic(r,x)
        assert 0<=x<=1
        out.append(x)
    return out

def tail_period(xs,p,tol=1e-8,tail=40):
    # Empirical test only, not a proof of exact period.
    return len(xs)>=tail+p and max(
        abs(xs[-i]-xs[-i-p]) for i in range(1,tail+1))<tol

for r,p in [(0.5,1),(2.5,1),(3.2,2),(3.5,4)]:
    xs=orbit(r,0.2,1000)
    assert tail_period(xs,p)
    assert not any(tail_period(xs,d) for d in range(1,p))
    print(r,"last states",xs[-p:])

r=3.2
minus=(r+1-sqrt((r-3)*(r+1)))/(2*r)
plus=(r+1+sqrt((r-3)*(r+1)))/(2*r)
assert isclose(logistic(r,minus),plus,abs_tol=1e-12)
assert isclose(logistic(r,plus),minus,abs_tol=1e-12)
assert isclose(r*(1-2*minus)*r*(1-2*plus),-r*r+2*r+4,
               abs_tol=1e-12)

# A finite-time estimate of logarithmic derivative growth.
xs=orbit(4.,0.1234567,10000)
terms=[log(abs(4*(1-2*x))) for x in xs[:-1] if x!=0.5]
if len(terms)==10000:
    print("finite-time log growth",sum(terms)/len(terms))
else:
    print("zero derivative encountered; ordinary log undefined")
~~~

The observed periods are empirical tail tests. They agree with the elementary theoretical regimes established in the chapter for the fixed point and two-cycle, but do not prove that every initial value leads to the observed orbit. In particular, the unstable fixed points still exist.

### 15.18.5 Euler artifact versus exact sampled decay

~~~python
from math import exp, isclose

k=2.
for h in (0.1,0.75,1.0,1.25):
    x_exact=x_euler=1.
    for _ in range(10):
        x_exact*=exp(-k*h)
        x_euler*=1-k*h
    assert isclose(x_exact,exp(-10*k*h),rel_tol=1e-12)
    print("h",h,"exact",x_exact,"Euler",x_euler)
    if h>1:
        assert abs(x_euler)>1
    if h==1:
        assert x_euler==1.

# Two separately stable matrices with a growing alternating product.
A1=((0.5,2.),(0.,0.5))
A2=((0.5,0.),(2.,0.5))
def mv(A,x):
    return tuple(sum(a*b for a,b in zip(row,x)) for row in A)
x=(0.,1.)
for j in range(12):
    x=mv(A1 if j%2==0 else A2,x)
assert max(map(abs,x))>1000
print("alternating-mode state",x)
~~~

The first test distinguishes mathematical model evolution and numerical approximation. The second checks the switching example: each individual mode eventually decays if repeatedly applied alone, while a particular switching sequence amplifies the state.

### 15.18.6 Suggested engineering extensions

- Implement a Rust state-transition trait with immutable input state, explicit policy, action and disturbance types, and an event trace.
- Add a separate observation function so policies cannot access hidden parts of the state.
- Implement variable-duration steps and record physical timestamps: distinguish slot index, start time and end time.
- Add deterministic replay and reproducibility checks for external input traces.
- Extend the queue dynamics to include request-level states, memory reservations, and a transition for switching-induced stalls.
- Compare exact matrix solutions, iterative simulation and finite-precision quantized implementations.
- Use finite differences to verify trajectory sensitivity recurrences.
- Encode a finite-state transition map with Boolean logic and registers in a hardware description language. Specify what happens at reset, at an update edge and when arithmetic overflows.

In hardware, the transition map describes next-state combinational logic feeding state registers. In software, the same mathematical update may be implemented by structs and functions. The mathematical semantics should remain explicit regardless of implementation technology.

---

## 15.19 Debugging discrete-time systems

| Symptom | Possible cause | Diagnostic |
|---|---|---|
| Simulated sequence differs from hand calculation after one step | Incorrect update rule or initial condition | Trace the old state, input and new state |
| A coupled state differs only in one component | In-place sequential update | Compute all next-state coordinates from the same old state |
| Queue or inventory becomes negative | Missing feasibility rule or wrong state semantics | Check balance and invariance |
| A stable matrix produces a large transient | Nonnormal amplification | Inspect matrix powers or operator norm bounds |
| Stable individual modes yield unstable switching | Product of matrices behaves differently | Analyze ordered transition products |
| Feedback works without delay but oscillates with delay | Missing state history | Augment the state and examine characteristic roots |
| Numerical simulation predicts impossible negative population | Step too large or inconsistent model domain | Compare with exact solution and refine step |
| A fixed-point equation has several solutions | Nonlinearity or conserved quantities | Examine invariant sets and basins |
| Simulated orbit looks chaotic | Nonlinear sensitivity, numerical artifacts or insufficient transient removal | Use analytical properties, step/precision checks and carefully qualified diagnostics |
| Terminal cost seems too low | Unfinished work or stored resources omitted | Include explicit terminal state accounting |
| An online policy outperforms unrealistically | Future data leaked into decisions | Audit information available at each decision |

A disciplined analysis follows this order:

1. Identify the time index, state space and initial state.
2. Define the transition map and input timing.
3. Check domain invariance and conservation.
4. Look for an analytical solution or fixed point when possible.
5. Examine matrix eigenmodes or nonlinear local derivatives.
6. Check finite-horizon behavior separately from asymptotic behavior.
7. Implement the update and compare with known trajectories.
8. Examine sensitivity, numerical error and input uncertainty.
9. Draw conclusions only within the mathematical model and experimentally validated scope.

---

## 15.20 Exercises and mastery checks

Attempt the exercises in order. For implementation problems, test both expected behavior and boundary cases. Solutions are deliberately withheld.

### A. Difference equations and exact recurrences

**15.1.** Explain the difference between a discrete-time system and a discrete-valued state. Give an example of each possible combination.

**15.2.** Let $F(x)=2x+1$. Compute $F^2(x)$ and $F^3(x)$ by composition. Explain why they differ from pointwise powers of $F(x)$.

**15.3.** Solve $\Delta x_k=3k$ with $x_0=2$ by telescoping the differences.

**15.4.** Derive the formula for $x_k$ when $\Delta^2 x_k=4$, $x_0=1$ and $x_1=3$.

**15.5.** Explain why a second-order explicit recurrence requires two initial terms. Give an implicit recurrence for which one initial term does not uniquely determine the next value.

**15.6.** Solve $x_{k+1}=-0.4x_k$ with $x_0=5$. Describe its sign and convergence behavior.

**15.7.** Derive the exact solution of $x_{k+1}=0.8x_k+3$, $x_0=0$. Find its equilibrium and a sufficient iteration count for error below 0.01.

**15.8.** Solve $x_{k+1}=x_k+2$ and explain why the fixed-point formula using $1-a$ cannot be applied at $a=1$.

**15.9.** For a recurrence with geometric error factor 0.95 and step duration 20 ms, compute its equivalent positive exponential time constant.

**15.10.** Derive the forced-response formula for $x_{k+1}=ax_k+u_k$ using induction.

**15.11.** Compute the trajectory for $x_{k+1}=0.5x_k+u_k$, $x_0=0$, and inputs $(2,0,4,0)$ by direct update and the forced-response formula.

**15.12.** For $x_{k+1}=(1-\alpha)x_k+\alpha y_k$ with $\alpha=0.25$, $x_0=0$, and $y=(4,4,8,8)$, compute all estimates. Discuss lag after the input change.

**15.13.** Prove that the moving-average update preserves the interval $[m,M]$ when $x_0$ and all inputs lie in that interval.

**15.14.** Solve the homogeneous time-varying recurrence $x_{k+1}=a_kx_k$ where $a_{2j}=3$, $a_{2j+1}=1/6$. Explain the behavior of even and odd subsequences.

### B. Higher-order recurrences and linear state space

**15.15.** Solve $x_{k+2}=3x_{k+1}-2x_k$ with $x_0=2,x_1=3$ using characteristic roots.

**15.16.** Solve $x_{k+2}=x_{k+1}-0.25x_k$ with $x_0=2,x_1=3$. Verify the repeated-root formula directly.

**15.17.** Determine the complex characteristic roots of $x_{k+2}=-0.81x_k$, and express the solution for $x_0=1,x_1=0$ in sine/cosine form.

**15.18.** Find a constant particular solution for $x_{k+2}=0.4x_{k+1}+0.2x_k+6$. Determine whether the general solution converges to it.

**15.19.** Find a particular solution to $x_{k+2}-3x_{k+1}+2x_k=4^k$. Then repeat for forcing $2^k$ and explain resonance.

**15.20.** Convert the recurrence $x_{k+3}=2x_{k+2}-x_{k+1}+0.5x_k+u_k$ into a three-dimensional first-order state-space system. State the correct initial vector.

**15.21.** A system has four state variables, two inputs and three outputs. Specify the dimensions of $A,B,C,D$ and describe the condition for matrix multiplication to be valid.

**15.22.** For a two-compartment system, fractions $a$ and $b$ of each compartment transfer to the other per step. Derive the matrix and prove total amount is conserved. Find the equilibrium partition for positive $a,b$.

**15.23.** Explain with a numerical example how in-place sequential updates change a simultaneous state transition.

**15.24.** Compute $A^k x_0$ for $A=\begin{bmatrix}0.7&0.1\\0.1&0.7\end{bmatrix}$ and $x_0=(2,0)^T$ by eigenvector decomposition.

**15.25.** Derive the formula for the power of $A=\begin{bmatrix}a&c\\0&a\end{bmatrix}$ and handle $a=0$ separately.

**15.26.** Compute the first four states of $x_{k+1}=Ax_k+Bu_k$ with $A=\begin{bmatrix}0.5&0\\0.4&0.6\end{bmatrix}$, $B=(1,0)^T$, $x_0=0$, and $u=(1,0,2,0)$.

**15.27.** For the same $A,B$, find the equilibrium under constant input 1. Prove convergence to it from every initial state.

### C. Stability, switching and feedback

**15.28.** Prove that $\rho(A)<1$ implies $A^k\to0$ using Jordan blocks. Explain why a unit-circle eigenvalue prevents convergence of $A^k$ to zero.

**15.29.** Construct a stable two-by-two matrix whose one-step infinity norm exceeds one and demonstrate a transient that grows before decaying.

**15.30.** Prove the bounded-input state-error estimate when $\|A\|\le q<1$. Determine the limiting upper bound for $\|B\|=2$, $U=0.1$, $q=0.9$.

**15.31.** Given three transition matrices $A_0,A_1,A_2$, specify the state-transition product from step 0 to step 3. Explain why reversing the order generally changes the result.

**15.32.** Verify that the two stable mode matrices in Section 15.10 have an alternating product with spectral radius above one. Derive why this is insufficient evidence for stability of arbitrary switched systems.

**15.33.** For $x_{k+1}=1.3x_k+2u_k$, derive all feedback gains $K$ for which $u_k=-Kx_k$ gives asymptotically decaying errors.

**15.34.** For the preceding model, suppose $|u_k|\le1$. Determine a positive state above which no allowable action can make the state decrease in one step.

**15.35.** Compare delay-free feedback and one-step-delayed feedback for $a=b=1$, $K=1.1$. Use characteristic roots to justify the difference.

**15.36.** For $A=\begin{bmatrix}1&1\\0&1\end{bmatrix}$, $B=(0,1)^T$, calculate the reachability matrix and find a two-step input sequence reaching $(2,1)^T$ from zero.

**15.37.** For the same $A$, compute observability matrices for $C=(1,0)$ and $C=(0,1)$. Determine which measurements enable unique recovery of initial state.

### D. Nonlinear maps and discretization

**15.38.** For $F(x)=x^3$ on $[-1,1]$, identify all fixed points and the basin of attraction of zero.

**15.39.** Classify the fixed points of $F(x)=0.5x+0.5x^2$ on $[0,1]$ using derivative and invariance arguments.

**15.40.** Explain why the derivative test fails to classify zero for $F(x)=x-x^3$. Prove attraction for a sufficiently small neighborhood directly.

**15.41.** Verify that $F(x,y)=(0.4x+0.1y^2,0.2x+0.3y)$ maps the box $[-1,1]^2$ into itself. Derive a maximum-norm contraction bound there.

**15.42.** Find all fixed points of the logistic map and determine their local derivative multipliers for $r=0.8,2.2,3.2$.

**15.43.** Derive the logistic map's two-cycle points by factoring $F^2(x)-x$. Compute the multiplier for $r=3.4$ and classify local attraction.

**15.44.** Explain why a finite simulation of the logistic map at $r=4$ cannot prove nonperiodicity. Give a special initial state for which the orbit becomes constant.

**15.45.** For $\dot x=-5x$, find the exact sampled transition at step $h$ and the Euler update. Determine the range of $h$ giving asymptotic decay of Euler and the smaller range preserving nonnegative values from nonnegative initial conditions.

**15.46.** For the Euler approximation of the continuous logistic equation, derive the scaled relationship to the canonical quadratic map. Explain why its physically meaningful interval differs from the full canonical interval.

### E. Simulation and systems design

**15.47.** Derive and implement the parameter sensitivity recurrence for $x_{k+1}=\theta x_k+1$ with fixed $x_0=2$. Compare it with finite differences for several values of $\theta$ and horizons.

**15.48.** Extend the simulation framework to include observation delay: a policy can see only the previous slot's backlog and past arrivals. Compare against the original threshold policy using a synthetic burst trace, and explain the information difference.

**15.49.** Implement a discrete battery-storage or inventory model with explicit state and action types, delayed effects where appropriate, and conservation and capacity invariants. Verify at least 100 generated feasible traces and test at least three invalid actions.

**15.50.** Design a discrete dynamical model of an adaptive inference runtime. Specify time scale, state, observation map, decisions, exogenous inputs, transition ordering, feasibility constraints, workload conservation, switching overhead, latency and throughput metrics, and numerical verification tests. Compare at least two policies on a synthetic nonstationary workload. State which conclusions can be proved from the model and which require real measurements.

---

## 15.21 Chapter summary and connection to the next chapter

| Concept | Essential statement |
|---|---|
| Discrete dynamical system | $x_{k+1}=F_k(x_k,u_k,w_k)$ |
| Autonomous orbit | $x_k=F^k(x_0)$ by repeated composition |
| Forward invariant set | $F(S)\subseteq S$ |
| Forward difference | $\Delta x_k=x_{k+1}-x_k$ |
| Affine recurrence | $x_k=a^kx_0+b(1-a^k)/(1-a)$ for $a\ne1$ |
| Forced scalar response | $a^kx_0+\sum_{j<k}a^{k-1-j}u_j$ |
| Characteristic roots | Exponential, polynomial-exponential or oscillatory recurrence modes |
| State-space form | $x_{k+1}=Ax_k+Bu_k,\ y_k=Cx_k+Du_k$ |
| Matrix response | $x_k=A^kx_0+\sum_{j<k}A^{k-1-j}Bu_j$ |
| Matrix asymptotic decay | $A^k\to0$ iff $\rho(A)<1$ |
| Time-varying transition | $\Phi(k,j)=A_{k-1}\cdots A_j$ |
| Closed-loop linear map | $A-BK$ for state feedback $u=-Kx$ |
| Fixed point | $F(x^*)=x^*$ |
| Local nonlinear map | $e_{k+1}=J_F(x^*)e_k+o(\|e_k\|)$ |
| Periodic orbit | Returns after $p$ applications and not earlier |
| Logistic map | $x_{k+1}=r x_k(1-x_k)$ |
| Initial-state sensitivity | Product of transition Jacobians |
| Simulation verification | Compare trajectories with analytical solutions, domain and conservation invariants |

Discrete dynamical systems are the mathematical language of repeated state evolution. They connect recurrence relations, linear algebra, feedback mechanisms, numerical algorithms and computational state machines. Even simple rules can produce growth, convergence, oscillation, transient amplification and sensitivity, depending on their parameters and how the updates are composed.

**Chapter 16 — Continuous Dynamical Systems** will examine differential equations governing continuous-time evolution, analytical solutions, state-space representations and numerical approximation. Comparing the continuous and discrete viewpoints will help us understand when a difference equation represents the actual system and when it is merely an approximation to a continuous model.

> **Keynote:** Before blaming a system for unstable behavior, check whether your simulator accidentally used tomorrow's state to calculate today's decisions.

### References and further reading

The exposition, derivations, exercises, synthetic systems examples and executable laboratories are original instructional material. The following supplied references were consulted for orientation:

- Sandip Banerjee, *Mathematical Modeling: Models, Analysis and Applications*, 2nd ed., Chapman & Hall/CRC Press, 2022. Chapter 2, opening of §2.1 (printed pp. 35–37), on recurrence relations and homogeneous/affine equations, and §2.1.3.1 (printed p. 41), on equilibria of scalar linear difference equations.
- Stefan Heinz, *Mathematical Modeling*, Springer, 2011. §5.2.1 (printed pp. 167–168), on first-order linear difference equations, and §5.4.2 (printed p. 188), on nondimensional logistic difference equations.
- For complementary future study, the supplied L. Ridgway Scott, *Numerical Analysis*, Chapter 6 on operators and matrix powers, and Chapters 16–17 on differential-equation discretization.
