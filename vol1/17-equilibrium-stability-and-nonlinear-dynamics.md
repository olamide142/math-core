# Chapter 17 — Equilibrium, Stability and Nonlinear Dynamics

> Designing a policy is not enough. You must also understand the system that emerges when the policy is repeatedly applied.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Find equilibrium points of continuous dynamical systems and fixed points of discrete maps.
- State and distinguish Lyapunov, asymptotic, exponential, local and global stability.
- Analyze disturbances through phase lines, Jacobians, eigenvalues and perturbation equations.
- Recognize why an asymptotically stable system can exhibit dangerous transient amplification.
- Use a Lyapunov function and invariant sublevel sets to prove stability without solving the trajectories.
- Apply LaSalle's invariance principle in simple mechanical and engineering models.
- Interpret two-dimensional phase portraits, basins of attraction, separatrices, periodic orbits and limit cycles.
- Derive saddle-node, transcritical, pitchfork, Hopf and period-doubling bifurcations in representative models.
- Explain deterministic chaos, sensitivity to initial conditions and the limits of prediction.
- Compute Lyapunov exponent estimates for the logistic map and continuous-time systems.
- Analyze how feedback gains, measurement delays and policy switching can produce undesirable oscillations.
- Extend the MathCore dynamics module with reproducible stability and nonlinear-dynamics experiments.

**Prerequisites:** Chapters 6–8 (matrices, eigenvalues and matrix decompositions), Chapters 9–13 (analysis, differential calculus and convergence), Chapter 14 (model formulation), Chapters 15–16 (discrete and continuous dynamics).

**Scope:** We study finite-dimensional deterministic systems. Stochastic notions of stability, advanced control synthesis, formal verification of hybrid systems and numerical continuation algorithms are later topics. Engineering examples are synthetic, dimensionally specified where necessary, and intended for mathematical study.

---

## 17.1 Why stability matters

Imagine an inference runtime that dynamically adjusts the number of active requests to meet a latency target. If the measured latency is high, the runtime reduces admission; if it is low, it increases admission. Both individual decisions appear reasonable.

Now suppose every adjustment is too large or uses measurements from an earlier workload. The runtime alternates between overcrowding the accelerator and leaving it underutilized. A sensible rule has produced an undesirable system.

The problem is not necessarily a bug in either branch of the rule. It may be a property of the **closed-loop dynamics**.

In Chapters 15 and 16, we learned to describe how a state evolves:

$$
x_{k+1}=F(x_k)
$$

or

$$
\dot x=f(x).
$$

We can compute trajectories from these equations. This chapter asks a deeper set of questions:

- Is there a state at which the model remains unchanged?
- If the system moves away from that state, does it return?
- How quickly does it return? Can it overshoot before doing so?
- Is the final state determined by its initial condition?
- Can a system sustain oscillations even without periodic external input?
- Can changing one parameter fundamentally alter its long-term behavior?
- Can purely deterministic dynamics become practically unpredictable?

These questions are about the **structure** of a dynamical system, rather than one particular trajectory.

### 17.1.1 The relationship between a plant and a policy

Write a controlled continuous-time system as

$$
\dot x=f(x,u),\qquad u=\pi(x).
$$

Substitution produces the closed-loop vector field

$$
\dot x=g(x)=f(x,\pi(x)).
$$

The plant describes the evolution of the physical or computational state when given a command. The policy describes how a command is chosen. Stability is a property of the resulting closed-loop system, not simply a property of the policy evaluated on an isolated state.

For a discrete-time plant, the same idea is

$$
x_{k+1}=F(x_k,\pi(x_k)).
$$

If a policy depends on its previous action, a running average, an internal belief or a measurement delay, the complete state must also contain those quantities. Omitting a history-dependent component can make the supposed state insufficient.

### 17.1.2 Three distinct meanings of stability

These terms must not be conflated:

| Kind | Question |
|---|---|
| Dynamical stability | Do physical or modeled state disturbances remain controlled or disappear? |
| Numerical stability | Does the numerical method amplify perturbations or errors in an undesirable way? |
| Operational robustness | Does a real system satisfy relevant performance and safety requirements under specified uncertainty? |

An unstable numerical trajectory can be produced by a stable differential equation. A mathematically stable equilibrium can violate an operational constraint during a transient. A stable deterministic model may omit disturbances that dominate the behavior of the actual system.

A good stability analysis identifies exactly which of these questions it answers.

---

## 17.2 Equilibria and fixed points

### 17.2.1 Continuous time

Consider the autonomous system $\dot x=f(x)$ on a state domain $D\subseteq\mathbb R^n$. A point $x^*\in D$ is an equilibrium if

$$
\boxed{f(x^*)=0.}
$$

Starting exactly at an equilibrium produces the constant solution $x(t)=x^*$, assuming uniqueness.

For the one-node thermal model from Chapter 16,

$$
C\dot T=P-k(T-T_a),
$$

with constant $P$, equilibrium satisfies $P=k(T^*-T_a)$, so

$$
T^*=T_a+\frac Pk.
$$

When $k=10$ W/K, $P=120$ W and $T_a=300$ K, equilibrium temperature is 312 K. Notice that heat flow has not stopped. Heat input and output balance exactly. A steady state is not necessarily an inactive state.

### 17.2.2 Discrete time

For $x_{k+1}=F(x_k)$, a fixed point satisfies

$$
\boxed{F(x^*)=x^*.}
$$

Consider a smoothed queue estimate $x_{k+1}=0.7x_k+0.3a$, where $a$ is a constant target. The fixed point solves $0.3x^*=0.3a$, so $x^*=a$. The actual estimator may change every sampling interval before settling.

A fixed point of a map is not a root of the map itself. It is a root of $G(x)=F(x)-x$. This distinction matters when implementing an equilibrium finder.

### 17.2.3 Several equilibria and feasible equilibria

For the scalar model

$$
\dot x=x-x^3=x(1-x)(1+x),
$$

there are three equilibria: $-1$, $0$ and $1$. Finding them does not reveal their stability. The system may approach different equilibria depending on the initial state.

A model can have algebraically valid equilibria that violate physical constraints. For example,

$$
\dot q=a-bq,\qquad q\ge0
$$

has equilibrium $q^*=a/b$ if $b\ne0$. If $a<0$ and $b>0$, the algebraic equilibrium is negative and infeasible. A model of queue length must include the actual nonnegativity dynamics, not merely discard negative solutions afterwards.

Equilibria need not be isolated. In the system $\dot x=-x,\ \dot y=0$, every point $(0,y)$ is an equilibrium. A point in this family cannot attract all nearby states because states on the same equilibrium line remain where they started. The entire set can nevertheless be attractive in the sense that distance to the set tends to zero.

### 17.2.4 Equilibrium versus optimized decision

Optimization asks for a minimizer or maximizer of an objective under constraints. Equilibrium asks for a state at which the dynamics are stationary.

The concepts coincide in some systems. Gradient flow has

$$
\dot x=-\nabla J(x).
$$

Every differentiable stationary point of $J$ is an equilibrium. But a maximum and saddle of $J$ can also be equilibria. For $J(x)=x^4/4-x^2/2$, the equilibria are $-1,0,1$. The objective is minimized at $\pm1$ and has a local maximum at zero. The dynamics are the cubic equation above.

Thus even if a numerical root finder solves the first-order condition, it has not automatically found the desired minimum or an attracting fixed point. Volume II develops the optimality conditions and Volume V examines how learning dynamics interact with them.

---

## 17.3 Definitions of stability

We need precise definitions because informal statements such as "the system goes back to normal" conceal many different properties.

Let $\phi(t,x_0)$ denote the trajectory of a continuous autonomous system initialized at $x_0$ at time zero. Assume local existence and uniqueness. Let $\|\cdot\|$ be a norm, such as the Euclidean norm. Balls and neighborhoods below are understood relative to the feasible state domain.

### 17.3.1 Lyapunov stability

An equilibrium $x^*$ is stable in the sense of Lyapunov if

$$
\forall\varepsilon>0,\ \exists\delta>0:
\quad
\|x_0-x^*\|<\delta
\Rightarrow
\|\phi(t,x_0)-x^*\|<\varepsilon
\quad\forall t\ge0.
$$

The definition says that if we start sufficiently close to the equilibrium, the trajectory stays as close as we require for all future times. Existence for all relevant future times is part of the claim. The value of $\delta$ may depend on $\varepsilon$ but not on future time.

For a discrete map, replace $\phi(t,x_0)$ by $F^k(x_0)$ and quantify over integers $k\ge0$.

Consider $\dot x=0$. Every initial state remains unchanged. At zero, choosing $\delta=\varepsilon$ proves Lyapunov stability. But trajectories beginning elsewhere do not converge to zero.

### 17.3.2 Attraction and asymptotic stability

An equilibrium is locally attractive if there exists $r>0$ such that every trajectory starting within distance $r$ exists for all future times and

$$
\lim_{t\to\infty}\phi(t,x_0)=x^*.
$$

An equilibrium is **locally asymptotically stable** if it is both Lyapunov stable and locally attractive. Attraction describes the ultimate destination. Stability describes the excursion along the way. Both matter.

For $\dot x=-2x$, the solution is $x_0e^{-2t}$. Its magnitude never exceeds $|x_0|$, and it converges to zero. Both requirements hold for every real initial state: zero is globally asymptotically stable.

### 17.3.3 Exponential stability

Local exponential stability is stronger. There exist constants $M\ge1$, $\alpha>0$ and $r>0$ such that for all $\|x_0-x^*\|<r$,

$$
\|\phi(t,x_0)-x^*\|
\le M e^{-\alpha t}\|x_0-x^*\|
\quad\forall t\ge0.
$$

Here $M$ allows transient amplification and $\alpha$ gives a guaranteed rate of decay. The corresponding discrete version uses $M\rho^k$ with $0<\rho<1$.

A useful distinction is $\dot x=-x^3$. Separating variables produces

$$
x(t)=\frac{x_0}{\sqrt{1+2x_0^2t}}.
$$

It stays within its initial magnitude and converges to zero for every real initial condition. The decay is algebraic, approximately proportional to $1/\sqrt{t}$ for nonzero $x_0$, rather than exponential. For any fixed positive $\alpha$, $e^{\alpha t}/\sqrt{t}$ diverges. No uniform exponential upper bound of the specified form exists, even locally.

Suppose $x_0=0.1$. At $t=100$ the magnitude is $0.1/\sqrt{3}\approx0.0577$. A model can be globally asymptotically stable and still recover slowly enough to be operationally unacceptable.

### 17.3.4 Local versus global

The basin of attraction of an equilibrium is the set of initial states whose trajectories exist indefinitely and converge to it.

For $\dot x=x-x^3$:

- Initial states $x_0<0$ approach $-1$.
- Initial states $x_0>0$ approach $1$.
- The initial state $x_0=0$ remains exactly at zero.

The equilibria at $-1$ and $1$ are locally asymptotically stable, each with a separate basin. Neither is globally attractive on $\mathbb R$.

Global asymptotic stability means Lyapunov stability and attraction from every initial state in the declared domain. The domain must be stated: global on a physically invariant interval need not mean global on the entire real line.

### 17.3.5 Instability

The negation of stability has a precise form. There exists an $\varepsilon>0$ such that no matter how small a neighborhood $\delta>0$ is chosen, some admissible initial state within $\delta$ leaves the $\varepsilon$-neighborhood at some future time.

For $\dot x=x$, any positive initial value satisfies $x(t)=x_0e^t$. Given $\varepsilon>0$ and $0<x_0<\varepsilon$, the state reaches $\varepsilon$ after

$$
t=\log(\varepsilon/x_0).
$$

Making the perturbation smaller delays escape but does not prevent it.

An unstable equilibrium is not necessarily impossible to visit, and every trajectory need not leave it. In a saddle system, initial conditions on its stable manifold can converge exactly to the unstable equilibrium.

### 17.3.6 A comparison that answers common confusion

| Equation or map | Equilibrium at 0 | Reason |
|---|---|---|
| $\dot x=0$ | Stable, not attractive | Constant trajectories |
| $\dot x=-x$ | Globally exponentially stable | Exponential decay |
| $\dot x=-x^3$ | Globally asymptotically stable, not exponential | Algebraic decay |
| $\dot x=x$ | Unstable | Exponential growth |
| $x_{k+1}=-x_k$ | Stable, not attractive | Magnitude preserved, sign alternates |
| $x_{k+1}=0.5x_k$ | Globally exponentially stable | Geometric decay |

These conclusions are exact for the mathematical models. They do not require sampling a trajectory and guessing its long-term behavior.

---

## 17.4 Scalar phase lines and nonlinear feedback

For a scalar autonomous ODE $\dot x=f(x)$, the signs of $f$ between its zeros reveal the direction of trajectories. A positive sign means motion to the right; a negative sign means motion to the left.

For the cubic model $f(x)=x-x^3$, the phase line is

| Interval | Sign | Direction |
|---|---|---|
| $(-\infty,-1)$ | Positive | Right |
| $(-1,0)$ | Negative | Left |
| $(0,1)$ | Positive | Right |
| $(1,\infty)$ | Negative | Left |

Draw it as

~~~text
     →       ←       →       ←
--------●-------○-------●--------
       -1       0       1
~~~

Filled markers indicate attracting equilibria and the hollow marker indicates a repelling equilibrium in this example.

The signs establish stability and the basins: uniqueness prevents solutions crossing equilibria, and monotone bounded trajectories in each adjacent interval must approach the only possible bounding equilibrium. If a finite limiting value were not a zero of $f$, continuity would imply a nonzero speed nearby, contradicting convergence.

### 17.4.1 Slope test for smooth scalar ODEs

Near an equilibrium $x^*$, set $z=x-x^*$. Taylor expansion yields

$$
\dot z=f'(x^*)z+o(|z|).
$$

If $f'(x^*)<0$, then for sufficiently small $z\ne0$, $\dot z$ has the opposite sign from $z$. The trajectory returns toward zero. If $f'(x^*)>0$, the signs are the same and trajectories move away. This agrees with the exact solution of the linear approximation $\dot z=az$.

For the cubic, $f'(x)=1-3x^2$. At zero the derivative is 1; at both $\pm1$ it is -2. The signs agree with the phase line.

If the derivative vanishes, higher-order terms matter. Compare $\dot x=-x^3$ and $\dot x=x^3$, both with derivative zero at the origin. The former attracts, the latter repels. For $\dot x=x^2$, the origin attracts from the left and repels from the right, so it is not Lyapunov stable on the real line.

### 17.4.2 Worked example: nonlinear thermal feedback

A simplified thermal model is

$$
C\dot T=P(T)-k(T-T_a).
$$

Unlike Chapter 16, heat generation is permitted to depend on temperature through workload control or leakage power. At $T^*$, $P(T^*)=k(T^*-T_a)$. The slope of the temperature vector field is

$$
f'(T^*)=\frac{P'(T^*)-k}{C}.
$$

If $P'(T^*)<k$, a small temperature rise increases net cooling relative to heating and the equilibrium is locally exponentially stable. If $P'(T^*)>k$, a temperature rise increases net heating, generating positive feedback.

Take $T_a=300$ K, $C=100$ J/K, $k=8$ W/K, and a local heat-generation law $P(T)=80+a(T-310)$ W, where $a$ is in W/K. The equilibrium is 310 K for any $a$. At $a=3$, the perturbation decays at rate $0.05$ s$^{-1}$. At $a=10$, it grows at rate $0.02$ s$^{-1}$.

The equilibrium temperature alone did not characterize the design. The slope of heat generation changed its stability. The example is a local synthetic approximation; extending the linear heat law to all temperatures could produce negative or unrealistic power.

### 17.4.3 Discrete slope test

For $x_{k+1}=F(x_k)$ and a fixed point $x^*$,

$$
z_{k+1}=F'(x^*)z_k+o(|z_k|).
$$

If $|F'(x^*)|<1$, there is a neighborhood in which the map contracts distances to the fixed point at a geometric rate. If $|F'(x^*)|>1$, the fixed point is unstable. If the magnitude is exactly one, the test is inconclusive.

The sign gives additional information:

- $0<F'(x^*)<1$: nearby errors usually keep their sign and shrink.
- $-1<F'(x^*)<0$: nearby errors alternate sides and shrink.
- $F'(x^*)<-1$: nearby errors alternate sides and initially grow.

For a smooth nonlinear map, these are local conclusions. The final orbit after escaping a neighborhood might settle into a cycle rather than continue growing.

---

## 17.5 Linear systems: eigenvalue-based stability

The scalar tests extend to vectors through eigenvalues. Let $z=x-x^*$ be a perturbation of the equilibrium of a linear system.

### 17.5.1 Continuous-time systems

For

$$
\dot z=Az,\qquad z(t)=e^{At}z_0,
$$

the eigenvalues of $A$ determine asymptotic behavior:

| Eigenvalue condition | Stability of the origin |
|---|---|
| Every $\operatorname{Re}\lambda_i<0$ | Globally exponentially stable |
| At least one $\operatorname{Re}\lambda_i>0$ | Unstable |
| All real parts nonpositive, imaginary-axis eigenvalues semisimple | Lyapunov stable |
| All real parts nonpositive, a defective imaginary-axis eigenvalue | Unstable |

Semisimple means that the eigenvalue has no Jordan block of size larger than one. Such a block creates a polynomial factor multiplying the exponential. If the eigenvalue has negative real part, polynomial growth is eventually overwhelmed by exponential decay. If the real part is zero, the polynomial factor can grow without bound.

A matrix with all eigenvalues in the open left half-plane is called **Hurwitz**.

For a rigorous exponential estimate in finite dimensions, use the Jordan representation. Each block contributes terms $t^je^{\lambda t}/j!$. If every real part is at most $-\beta<0$, choose any $0<\alpha<\beta$. Each $t^je^{-(\beta-\alpha)t}$ is bounded on $[0,\infty)$, so a finite $M$ exists with $\|e^{At}\|\le Me^{-\alpha t}$. The transformation to the Jordan basis changes the constant, not the existence of the bound.

For an eigenvalue with positive real part, a real trajectory associated with its eigenmode (or complex conjugate pair) has an unbounded envelope. Arbitrarily scaling its initial condition gives instability.

### 17.5.2 Worked examples

1. $A=\operatorname{diag}(-1,-3)$ has two real negative eigenvalues. States decay along independent directions.
2. $A=\operatorname{diag}(-1,2)$ has one contracting direction and one expanding direction. The origin is a saddle.
3. $A=\begin{bmatrix}0&-2\\2&0\end{bmatrix}$ has eigenvalues $\pm2i$. Its trajectories rotate at fixed radius. The origin is stable, not attractive.
4. $A=\begin{bmatrix}0&1\\0&0\end{bmatrix}$ has repeated eigenvalue zero and a nontrivial Jordan block. Its solution is $(z_1(0)+tz_2(0),z_2(0))$. With any $z_2(0)\ne0$, the first component grows unbounded. The origin is unstable despite the absence of strictly positive real parts.

### 17.5.3 Discrete-time linear systems

For $z_{k+1}=Az_k$, the solution is $A^kz_0$. Modal factors are $\lambda_i^k$, so the strict stability criterion becomes

$$
\boxed{\rho(A)=\max_i|\lambda_i|<1.}
$$

The matrix is then called **Schur stable**. Any eigenvalue outside the unit disk makes the origin unstable. With all eigenvalues on or inside the unit disk, stability requires those on the boundary to be semisimple. A Jordan block with eigenvalue of modulus one leads to polynomial growth.

If $A=\operatorname{diag}(0.7,-0.4)$, every component decays, but the second changes sign each step. If $A=\operatorname{diag}(0.7,-1.2)$, the second component grows in magnitude and alternates sign.

### 17.5.4 Continuous and discrete stability are related, not interchangeable

For exact sampling of $\dot z=Az$ with interval $h>0$, the discrete transition is $A_d=e^{Ah}$. Its eigenvalues are $e^{h\lambda_i}$. Thus $|e^{h\lambda_i}|=e^{h\operatorname{Re}\lambda_i}$. Strict continuous decay corresponds exactly to strict discrete decay.

Euler replaces $A_d$ by $I+hA$. Its eigenvalues are $1+h\lambda_i$. Even if $A$ is Hurwitz, the Euler matrix can be unstable for a large step. This is numerical instability, not a physical change in the plant.

For $\dot x=-12x$, exact sampling at $h=0.2$ yields factor $e^{-2.4}\approx0.0907$, while Euler yields $-1.4$. An apparent alternating divergence in an Euler simulation must not be reported as a physical bifurcation.

---

## 17.6 Linearization of nonlinear vector systems

Let $\dot x=f(x)$, where $f$ is continuously differentiable near $x^*$ and $f(x^*)=0$. The Jacobian is

$$
J_f(x^*)=
\begin{bmatrix}
\frac{\partial f_1}{\partial x_1}&\cdots&\frac{\partial f_1}{\partial x_n}\\
\vdots&\ddots&\vdots\\
\frac{\partial f_n}{\partial x_1}&\cdots&\frac{\partial f_n}{\partial x_n}
\end{bmatrix}_{x=x^*}.
$$

For $z=x-x^*$, write

$$
\dot z=Az+r(z),\qquad A=J_f(x^*),\quad
\lim_{\|z\|\to0}\frac{\|r(z)\|}{\|z\|}=0.
$$

The remainder condition is essential. It is what permits the linear terms to dominate sufficiently close to the equilibrium when the linear system has a strict spectral margin.

The indirect Lyapunov method gives:

- If $A$ is Hurwitz, the nonlinear equilibrium is locally exponentially stable.
- If some eigenvalue of $A$ has positive real part, the nonlinear equilibrium is unstable.
- Otherwise, eigenvalues with zero real part make this test insufficient in general.

For a continuously differentiable discrete map, the analogous strict tests are spectral radius below one and an eigenvalue of modulus above one. At the unit-circle boundary, nonlinear terms can decide the result.

A hyperbolic equilibrium has no eigenvalues with zero real part for flows, or on the unit circle for maps. The Hartman–Grobman theorem, under standard smoothness and hyperbolicity assumptions, says that the nonlinear and linearized dynamics are locally topologically conjugate near the equilibrium. This preserves qualitative orbit structure, not Euclidean distances, exact rates, or global basins.

### 17.6.1 Example: coupling and local instability

Consider

$$
\dot x=-x+2y-x^3,\qquad
\dot y=x-y.
$$

At equilibrium $y=x$, so $0=x-x^3$. The equilibria are $(0,0)$, $(1,1)$ and $(-1,-1)$.

The Jacobian is

$$
J(x,y)=\begin{bmatrix}-1-3x^2&2\\1&-1\end{bmatrix}.
$$

At zero, characteristic equation is $(\lambda+1)^2-2=0$. Its roots $-1\pm\sqrt2$ have opposite signs; the origin is a saddle.

At $(\pm1,\pm1)$ along the diagonal, the Jacobian has trace -5 and determinant 2. Its eigenvalues are $(-5\pm\sqrt{17})/2$, both negative. Both nonzero equilibria are locally exponentially stable.

Each diagonal entry is negative even at the unstable origin. Examining component-wise negative feedback is therefore insufficient: coupling can dominate the individual damping.

### 17.6.2 Closed-loop Jacobian

For $\dot x=f(x,u)$ and feedback $u=\pi(x)$, apply the chain rule:

$$
A_{\mathrm{cl}}
=\frac{\partial f}{\partial x}(x^*,u^*)
+\frac{\partial f}{\partial u}(x^*,u^*)D\pi(x^*),
\quad u^*=\pi(x^*).
$$

The second term is the contribution of the feedback sensitivity. A small policy change can move eigenvalues across the stability boundary. For a policy composed of several differentiable decision blocks, differentiating the composition gives the local sensitivity of the whole policy.

Hard thresholds, argmax operations and saturation corners need care: classical derivatives may not exist at the switching surface. Analyze each smooth regime and the switching logic, or use a suitable nonsmooth/hybrid model. Averaging the Jacobians is not a generally valid stability proof.

---

## 17.7 Phase-plane analysis

For a planar system $\dot x=f(x,y)$, $\dot y=g(x,y)$, trajectories are curves in the phase plane. Nullclines are the sets where one component of the vector field vanishes. Intersections identify equilibria.

### 17.7.1 The trace-determinant diagram

For a real $2\times2$ matrix $A$, define $\tau=\operatorname{tr}A$ and $\Delta=\det A$. The characteristic polynomial is

$$
\lambda^2-\tau\lambda+\Delta=0,
$$

so

$$
\lambda_{\pm}=\frac{\tau\pm\sqrt{\tau^2-4\Delta}}{2}.
$$

This gives a rapid classification of the linear system.

| Conditions | Linear phase portrait |
|---|---|
| $\Delta<0$ | Saddle |
| $\Delta>0,\ \tau<0,\ \tau^2>4\Delta$ | Stable node |
| $\Delta>0,\ \tau>0,\ \tau^2>4\Delta$ | Unstable node |
| $\Delta>0,\ \tau<0,\ \tau^2<4\Delta$ | Stable spiral/focus |
| $\Delta>0,\ \tau>0,\ \tau^2<4\Delta$ | Unstable spiral/focus |
| $\Delta>0,\ \tau=0$ | Center (linear system) |
| $\Delta=0$ | At least one zero eigenvalue; inspect separately |
| $\tau^2=4\Delta$ | Repeated eigenvalue; inspect eigenspace |

In particular, $\tau<0$ and $\Delta>0$ are necessary and sufficient for a real two-dimensional continuous linear system to be Hurwitz. This follows because either the real roots have positive product and negative sum, or the conjugate roots have real part $\tau/2<0$.

For the nonlinear case, a linear center does not prove a nonlinear center; smaller nonlinear effects may produce inward or outward spirals.

### 17.7.2 Worked phase plane: a damped oscillator

Set $\dot x=v$, $\dot v=-4x-2v$. The nullclines are $v=0$ and $v=-2x$. They intersect at the origin. The matrix is

$$
A=\begin{bmatrix}0&1\\-4&-2\end{bmatrix}.
$$

Its trace is -2, determinant 4 and eigenvalues $-1\pm i\sqrt3$. The equilibrium is a stable spiral. At $(1,0)$ the vector is $(0,-4)$, pointing down. At $(0,-1)$ the vector is $(-1,2)$, pointing up and left. Trajectories rotate clockwise in the $(x,v)$ plane.

A phase portrait should use direction arrows to indicate the orientation of time, not just curves.

### 17.7.3 Stable and unstable manifolds

For the linear saddle $\dot x=x,\ \dot y=-y$, trajectories satisfy $x=x_0e^t$, $y=y_0e^{-t}$. Their product $xy=x_0y_0$ is constant. The stable manifold is the vertical axis: precisely the initial states that approach the origin in forward time. The unstable manifold is the horizontal axis: states approaching the origin in backward time.

For smooth hyperbolic nonlinear equilibria, stable and unstable manifolds are generally curved, tangent at the equilibrium to the corresponding eigenspaces. The stable manifold of a saddle can form part of a separatrix dividing different attraction basins. It is not true that every saddle manifold necessarily divides every domain into distinct basins.

One can sketch a nonlinear portrait by finding equilibria, classifying them, drawing nullclines, marking signs/directions in each region, using invariant curves and integrating selected initial conditions. To claim a basin boundary, however, sampling a few trajectories is not a proof.

---

## 17.8 Transient growth and the limits of eigenvalues

Eigenvalues determine eventual decay of a linear autonomous system, but do not bound every intermediate state.

Take

$$
A=\begin{bmatrix}-1&20\\0&-2\end{bmatrix},\qquad z_0=(0,1)^T.
$$

Both eigenvalues are negative. The exact solution is

$$
z_2=e^{-2t},\qquad z_1=20(e^{-t}-e^{-2t}).
$$

At $t=\log2$, $z_1=5$, $z_2=0.25$. The initial Euclidean norm was one; the current norm is $\sqrt{25+0.0625}\approx5.006$. Eventually both components vanish.

A system may therefore be exponentially stable and briefly amplify a perturbation by a factor greater than five. If the amplified component is a latency or thermal error, a deadline or limit may already have been violated.

### 17.8.1 Non-normal matrices

A real matrix $A$ is normal (over the complex numbers) if $AA^T=A^TA$; for complex matrices replace transpose by conjugate transpose. A normal matrix has an orthonormal eigenbasis over $\mathbb C$. For a normal Hurwitz matrix in the Euclidean norm,

$$
\|e^{At}\|_2=\max_i e^{t\operatorname{Re}\lambda_i}.
$$

Non-normal matrices can possess strongly nonorthogonal eigenvectors. Their modal contributions may initially cancel and later reinforce one another, permitting transient growth even with stable eigenvalues.

The instantaneous Euclidean energy derivative is

$$
\frac{d}{dt}\frac12\|z\|_2^2
=z^TAz
=z^T\frac{A+A^T}{2}z.
$$

If the symmetric part is negative definite, every nonzero state has decreasing Euclidean energy. The example above has symmetric part $\begin{bmatrix}-1&10\\10&-2\end{bmatrix}$, whose determinant is -98; it has a positive eigenvalue. There exist directions with initially increasing norm.

For finite-time amplification one studies $\|e^{At}\|_2$, the largest singular value of the transition, not merely its spectral radius. This connects Chapter 8's singular-value decomposition to actual disturbance analysis.

### 17.8.2 Disturbances that persist

For $\dot z=Az+d(t)$ with $\|e^{At}\|\le Me^{-\alpha t}$ and bounded $\|d(t)\|\le D$, variation of constants gives

$$
\begin{aligned}
\|z(t)\|&\le Me^{-\alpha t}\|z_0\|
+\int_0^t Me^{-\alpha(t-s)}D\,ds\\
&=Me^{-\alpha t}\|z_0\|
+\frac{MD}{\alpha}(1-e^{-\alpha t}).
\end{aligned}
$$

Even when the unforced system returns to zero, ongoing disturbances generally prevent exact convergence. The ultimate bound $MD/\alpha$ illustrates the link between decay rate and persistent error. It is an upper bound, not necessarily the exact worst-case achievable error.

For $\dot z=-2z+0.4$ with zero initial condition, $z(t)=0.2(1-e^{-2t})$. The displacement tends to 0.2, not zero. The forced system has a new equilibrium. Stability about the nominal equilibrium did not mean that a constant disturbance disappears.

---
## 17.9 Lyapunov's direct method

An exact trajectory is often unavailable. Instead of solving the differential equation, we can ask whether some scalar function of state always decreases along trajectories.

Think of a ball in a bowl with friction. Energy is minimized at the bottom. As energy is dissipated, the ball cannot climb above a level that its remaining energy cannot reach. The mathematics generalizes this idea to systems that have no literal mechanical energy.

### 17.9.1 Defining a candidate

Translate the equilibrium to $z=0$. A continuously differentiable function $V:D\to\mathbb R$ is positive definite on a neighborhood of zero if

$$
V(0)=0,\qquad V(z)>0\quad\text{for all nonzero }z\in D.
$$

For the system $\dot z=f(z)$, its derivative **along trajectories** is

$$
\dot V(z)=\nabla V(z)^Tf(z).
$$

This is the chain rule from Chapter 12. The gradient describes how $V$ changes with state; the vector field describes how state changes over time.

The basic direct-method conclusions, under local existence/uniqueness and the stated conditions on an open neighborhood, are:

- $V$ positive definite and $\dot V\le0$ imply Lyapunov stability.
- $V$ positive definite and $\dot V<0$ for all nonzero states in the neighborhood imply local asymptotic stability.
- If these strict conditions hold throughout $\mathbb R^n$ and $V$ is radially unbounded (proper), they imply global asymptotic stability for a locally Lipschitz vector field.

Radially unbounded means $V(z)\to\infty$ as $\|z\|\to\infty$. On a more general domain, use an appropriate compact-sublevel-set/invariance condition rather than automatically extending the theorem to the whole domain.

These are sufficient tests. Failure to find such a function does not establish instability.

### 17.9.2 Why sublevel sets give stability

Choose a small radius $\varepsilon>0$ with its closed ball inside the domain. On the sphere $\|z\|=\varepsilon$, continuity and positive definiteness give a positive minimum $m_\varepsilon$. By continuity at zero, choose $\delta>0$ small enough that initial states with $\|z\|<\delta$ have $V(z)<m_\varepsilon$.

Since $V$ cannot increase, the trajectory cannot reach the sphere: to reach it would require its value to become at least $m_\varepsilon$. So it stays inside the $\varepsilon$-ball. This proves Lyapunov stability.

The stricter case also establishes attraction. Within a compact invariant sublevel component, $V$ decreases and is bounded below. If a trajectory had an accumulation point other than zero, continuity of $V$ would give that point the limiting value of $V$ along the trajectory. By continuous dependence, its forward trajectory would consist of accumulation points and would have the same limiting value. But $\dot V<0$ at every nonzero point, a contradiction. Thus zero is the only accumulation point; compactness then implies convergence to zero. This is the reasoning generalized by LaSalle's invariance principle in Section 17.11.

The geometric point is powerful: a level set forms a barrier. We do not need to know the exact curve inside it.

### 17.9.3 Worked example: cubic damping and quantitative decay

Take $\dot z=-z-z^3$. Try $V=z^2/2$. Then

$$
\dot V=z(-z-z^3)=-z^2-z^4<0 \quad(z\ne0).
$$

The function is radially unbounded, so the origin is globally asymptotically stable.

Moreover $\dot V\le-2V$. Multiply by $e^{2t}$ and differentiate:

$$
\frac{d}{dt}(e^{2t}V(z(t)))\le0.
$$

Thus $V(z(t))\le e^{-2t}V(z_0)$, implying $|z(t)|\le e^{-t}|z_0|$. We have actually proven global exponential stability, with a decay rate of at least 1 in the absolute-value norm.

For $\dot z=-z^3$ the same candidate gives $\dot V=-z^4=-4V^2$. It proves convergence but not an exponential estimate. Integrating the inequality yields an algebraic bound, consistent with the exact solution earlier. A useful Lyapunov function can therefore describe not only stability but its speed.

### 17.9.4 General quantitative estimate

Suppose locally or globally that

$$
c_1\|z\|^2\le V(z)\le c_2\|z\|^2,\qquad
\dot V(z)\le-c_3\|z\|^2,
$$

for positive constants $c_1,c_2,c_3$. Then

$$
\dot V\le-\frac{c_3}{c_2}V
\Rightarrow
\|z(t)\|\le
\sqrt{\frac{c_2}{c_1}}e^{-c_3t/(2c_2)}\|z_0\|.
$$

This estimate holds while trajectories remain in the region in which the inequalities hold; in the local case choose initial states in a sufficiently small invariant sublevel set. The constants provide both a guaranteed decay rate and a possible amplification bound.

### 17.9.5 Estimating a region of attraction

For $\dot z=-z+z^3$, choose $V=z^2/2$. Then $\dot V=-z^2(1-z^2)<0$ when $0<|z|<1$.

Every sublevel set $\{V\le c\}$ with $0<c<1/2$ is compact, invariant and inside the basin of zero. Indeed any state in $(-1,1)$ converges to zero. But the full-space global conclusion is false: $\pm1$ are additional equilibria, and larger states move outward.

Suppose a constraint requires $|z|\le0.5$. The certified invariant sublevel $V\le0.125$ ensures the bound for future unforced trajectories starting in that sublevel. For a more complex system, a Lyapunov function can certify a conservative inner approximation to the basin or safe region without requiring its exact boundary.

---

## 17.10 Quadratic Lyapunov functions and the matrix equation

For $\dot z=Az$ a natural candidate is $V(z)=z^TPz$, where $P=P^T\succ0$. Positive definiteness means $z^TPz>0$ for every nonzero $z$, and is equivalent to strictly positive eigenvalues of the symmetric matrix.

Differentiate:

$$
\begin{aligned}
\dot V&=\dot z^TPz+z^TP\dot z\\
&=z^T(A^TP+PA)z.
\end{aligned}
$$

If $A^TP+PA=-Q$ for some $Q=Q^T\succ0$, then $V$ proves global exponential stability.

### 17.10.1 Why a stable matrix admits such a certificate

If $A$ is Hurwitz and $Q\succ0$, define

$$
P=\int_0^\infty e^{A^Tt}Qe^{At}\,dt.
$$

Exponential decay ensures the integral converges. Symmetry follows from symmetry of $Q$. For nonzero $z$ the integrand $(e^{At}z)^TQ(e^{At}z)$ is positive, therefore $P$ is positive definite.

To compute its equation, differentiate the integrand in time and integrate:

$$
A^TP+PA
=\left[e^{A^Tt}Qe^{At}\right]_0^\infty
=-Q.
$$

This is the continuous-time Lyapunov equation. For Hurwitz $A$, this solution is unique: if $A^TH+HA=0$, then $e^{A^Tt}He^{At}=H$ for all $t$, and the limit as $t\to\infty$ is zero, forcing $H=0$.

Conversely, existence of positive definite matrices satisfying this equation implies Hurwitz stability by the exponential estimate. The equation offers a bridge between eigenvalue-based stability and matrix-based certificates.

### 17.10.2 Numeric derivation

Let $A=\begin{bmatrix}-1&2\\0&-2\end{bmatrix}$ and $Q=I$. Set $P=\begin{bmatrix}p&r\\r&s\end{bmatrix}$. Compute

$$
A^TP+PA=
\begin{bmatrix}
-2p&2p-3r\\
2p-3r&4r-4s
\end{bmatrix}
=-I.
$$

Equating entries gives $p=1/2$, $r=1/3$, and $s=7/12$. The determinant is

$$
\frac7{24}-\frac19=\frac{13}{72}>0.
$$

With $p>0$ and positive determinant, $P$ is positive definite. Hence

$$
V=\frac12 z_1^2+\frac23 z_1z_2+\frac7{12}z_2^2,
\qquad
\dot V=-(z_1^2+z_2^2).
$$

The initial state $(0,1)$ gives $V=7/12$. Since it cannot increase, every later state lies inside the invariant ellipse $z^TPz\le7/12$. This ellipse accounts for coupling, unlike separate independent magnitude arguments for the two coordinates.

### 17.10.3 Discrete-time counterpart

For $z_{k+1}=Az_k$, let $V=z^TPz$. The change in a single step is

$$
V(z_{k+1})-V(z_k)=z_k^T(A^TPA-P)z_k.
$$

If $A$ is Schur stable, for $Q\succ0$ the series

$$
P=\sum_{j=0}^\infty(A^j)^TQA^j
$$

converges and satisfies $A^TPA-P=-Q$. Positivity follows from the $j=0$ term. As with continuous time, the strict decrease and norm equivalence prove exponential stability.

For $A=\operatorname{diag}(0.5,0.8)$ and $Q=I$, the diagonal entries of $P$ are $1/(1-0.25)=4/3$ and $1/(1-0.64)=25/9$. The off-diagonal entries vanish. A slow-decaying mode receives a larger weight from this particular cumulative-energy construction.

### 17.10.4 From linear certificates to nonlinear stability

Recall $\dot z=Az+r(z)$ with $\|r(z)\|=o(\|z\|)$. For a Hurwitz $A$, choose $P$ from $A^TP+PA=-Q$. Then

$$
\dot V=-z^TQz+2z^TPr(z).
$$

Use Cauchy–Schwarz and the induced matrix norm to bound the remainder:

$$
\dot V\le-\lambda_{\min}(Q)\|z\|^2+
2\|P\|\|z\|\|r(z)\|.
$$

For sufficiently small $z$, choose the neighborhood so that $\|r(z)\|/\|z\|\le \lambda_{\min}(Q)/(4\|P\|)$. Then $\dot V\le-\lambda_{\min}(Q)\|z\|^2/2$, and the quadratic estimate proves local exponential stability. This supplies a constructive proof of the strictly stable part of the linearization theorem.

### 17.10.5 Finding a useful Lyapunov function

There is no single universally convenient choice. Start with:

- Natural physical energy, when the state describes energy storage and dissipation.
- Squared Euclidean distance to the desired equilibrium for scalar and decoupled systems.
- Weighted quadratic distance for coupled systems.
- An objective gap for gradient-like dynamics.
- A constructed polynomial, piecewise function or norm-based bound for more complicated systems.

For nonlinear systems with known polynomial structure, searching for a certificate can itself be formulated as an optimization problem (e.g. sum-of-squares techniques). This preview illustrates why stability analysis and optimization belong in the same intellectual toolkit, without assuming a certificate always exists in the chosen finite family.

---

## 17.11 LaSalle's invariance principle and energy methods

Consider a damped spring:

$$
\dot x=v,\qquad m\dot v=-kx-cv,\quad m,k,c>0.
$$

The mechanical energy

$$
V(x,v)=\tfrac12kx^2+\tfrac12mv^2
$$

is positive definite. Its derivative is $\dot V=-cv^2\le0$. The strict Lyapunov test cannot immediately be applied because $\dot V=0$ at every state with $v=0$, including states with $x\ne0$.

Do those states actually remain there? At $(x,0)$ for $x\ne0$, acceleration is $-kx/m\ne0$. The trajectory immediately leaves the zero-derivative set. Only the origin can remain there forever.

### 17.11.1 The principle

For an autonomous continuous system with an appropriate locally Lipschitz vector field, assume $\Omega$ is a compact positively invariant set, $V$ is continuously differentiable on a neighborhood of $\Omega$, and $\dot V\le0$ on $\Omega$. Let

$$
E=\{z\in\Omega:\dot V(z)=0\}.
$$

Let $M$ denote the largest invariant subset of $E$. LaSalle's invariance principle says that trajectories starting in $\Omega$ approach $M$ in distance as time tends to infinity.

The conclusion is convergence to a set; it is not automatically convergence to a particular point. When $M=\{0\}$, it gives convergence to zero.

Why does this make sense? On a compact invariant set, a trajectory has accumulation points. As $V$ is nonincreasing and bounded, its value converges. On the limiting trajectory set, continuity and invariance imply that the value of $V$ must remain constant; otherwise it would decrease below its limit. Thus trajectories in that set stay within $\dot V=0$. This is the main idea behind the theorem.

For the spring system, every energy sublevel is compact and invariant. The only invariant subset of $v=0$ is the origin. This proves global asymptotic stability. Without damping ($c=0$), the entire energy curve is invariant, and the energy does not establish attraction.

### 17.11.2 Worked example: two thermal nodes

For the unforced perturbation dynamics from Chapter 16,

$$
C_d\dot\theta_d=-k_{ds}(\theta_d-\theta_s),\qquad
C_s\dot\theta_s=k_{ds}(\theta_d-\theta_s)-k_{sa}\theta_s,
$$

let

$$
V=\tfrac12 C_d\theta_d^2+\tfrac12 C_s\theta_s^2.
$$

Then

$$
\dot V=-k_{ds}(\theta_d-\theta_s)^2-k_{sa}\theta_s^2.
$$

If both conductances and capacities are positive, $\dot V<0$ except at $(0,0)$, giving global asymptotic stability (and exponential stability by the quadratic bound). The cross terms have combined into squares. This is more informative than inspecting the four matrix entries.

If $k_{sa}=0$, the total weighted excess temperature $C_d\theta_d+C_s\theta_s$ is conserved, and $\dot V=0$ whenever $\theta_d=\theta_s$. The nodes can equilibrate with one another without returning to ambient. The largest invariant set consists of equal-temperature states, not just zero. Missing heat exchange changes the long-term set.

The candidate $V$ has units J·K rather than joules; it is a weighted squared deviation, not literal internal energy. Dimensional consistency of the derivative still holds. Calling every Lyapunov function "energy" can obscure its actual physical interpretation.

---

## 17.12 Periodic orbits, limit cycles and attractors

An equilibrium is only one possible long-term behavior. A deterministic system can continue moving forever while repeatedly visiting the same closed trajectory.

### 17.12.1 Periodicity and attraction to an orbit

A continuous trajectory is periodic if there exists $T>0$ such that $x(t+T)=x(t)$ for all times in its domain. The smallest positive period of a nonconstant periodic trajectory is called its fundamental period.

A limit cycle is an isolated nonconstant periodic orbit of an autonomous system. Nearby trajectories need not be periodic. An attracting limit cycle draws nearby initial states toward it; a repelling cycle pushes them away. Attraction is to the **orbit as a set**, not necessarily to a particular time phase on that orbit. A perturbed state may eventually oscillate at the same amplitude and frequency but with shifted phase.

The undamped harmonic oscillator has an entire family of periodic ellipses: none is an isolated limit cycle. Conversely a damped linear oscillator has transient oscillations that disappear into an equilibrium. Neither is the same as a self-sustained attracting limit cycle.

### 17.12.2 Explicit nonlinear limit cycle

Consider the planar system

$$
\dot x=(1-x^2-y^2)x-y,\qquad
\dot y=x+(1-x^2-y^2)y.
$$

Use polar coordinates $x=r\cos\theta$, $y=r\sin\theta$. For $r>0$,

$$
\dot r=\frac{x\dot x+y\dot y}{r},\qquad
\dot\theta=\frac{x\dot y-y\dot x}{r^2}.
$$

Substitution yields

$$
\boxed{\dot r=r(1-r^2),\qquad \dot\theta=1.}
$$

The origin is an equilibrium. Every trajectory with $0<r<1$ moves outward, and every trajectory with $r>1$ moves inward. The radius tends to one, while the angle continues increasing. The unit circle is an attracting limit cycle of period $2\pi$.

At $r=1$, radial linearization gives $d[r(1-r^2)]/dr=-2$. Radial perturbations decay locally at rate 2. The trajectory keeps rotating because tangential phase does not decay. If $r_0=0.5$, the exact radial solution is obtained by setting $s=r^2$:

$$
\dot s=2s(1-s),\qquad
r(t)=\frac{1}{\sqrt{1+(r_0^{-2}-1)e^{-2t}}}.
$$

At $t=1$, the radius is approximately $0.8434$. Its angle has advanced one radian from its initial angle.

### 17.12.3 Return maps

A Poincaré section is a surface transverse to a flow. Record where a trajectory next intersects the section in the prescribed direction. This defines a discrete return map on part of the section.

The stable limit cycle above crosses the positive $x$-axis once per revolution. The radial perturbation multiplier after one revolution is $e^{-2(2\pi)}=e^{-4\pi}$, much smaller than one. The return map has an attracting fixed point at radius one.

This is a useful bridge: discrete fixed-point theory can describe continuous recurrent behavior. In higher dimensions, a return map Jacobian yields transverse multipliers; the trivial time-shift multiplier of the flow is not a sign of radial instability. A rigorous return map requires well-defined transverse recrossings, not just taking every zero of an arbitrary coordinate.

### 17.12.4 What planar geometry can and cannot show

For a smooth autonomous planar ODE, under appropriate compactness and regularity hypotheses, the Poincaré–Bendixson theorem says that a nonempty omega-limit set of a trajectory containing no equilibria is a periodic orbit. Other possibilities arise if equilibria are present. Thus in ordinary two-dimensional smooth autonomous flows, sustained complicated motion is strongly constrained; the usual Lorenz-type chaotic attractors require at least three state dimensions (or additional mechanisms, such as time forcing or switching).

A useful complementary result is the Bendixson criterion: if the divergence

$$
\nabla\cdot f=\frac{\partial f_1}{\partial x}+
\frac{\partial f_2}{\partial y}
$$

has one strict sign on a simply connected planar domain, there can be no nonconstant periodic orbit entirely inside that domain. By Green's theorem the integral of divergence over its enclosed region would be nonzero, whereas the velocity is tangent to the boundary and outward flux is zero. For the damped oscillator the divergence is -2 everywhere, consistent with no periodic orbit.

These results do not apply directly to discrete maps, nonsmooth systems or arbitrary high-dimensional flows.

### 17.12.5 Attractors and their basins

An attractor is, in a common introductory sense, an invariant long-term set that attracts states from a neighborhood. Precise definitions vary across dynamical-systems theory, particularly for chaotic and Milnor attractors. Examples include stable equilibria, stable periodic orbits and strange attractors.

An invariant set alone need not attract anything. The unstable equilibrium in the middle of a saddle is invariant but does not attract any open neighborhood. The undamped oscillator's energy curve is invariant but does not attract nearby curves.

The basin of an attracting limit cycle can be larger or smaller than that of an equilibrium. Multistability is the existence of multiple attracting states or sets. Identical parameters then do not guarantee identical final behavior: initial state, disturbances and history influence which basin the trajectory enters.

---

## 17.13 Bifurcation theory: when a parameter changes the dynamics

A bifurcation is a qualitative change in the organization of a dynamical system as parameters vary: the number or stability of equilibria or periodic orbits changes, or the geometry of invariant sets changes in an essential way.

We consider families $\dot x=f(x;\mu)$ with a scalar parameter $\mu$. The parameter is held fixed while analyzing each system. Slowly changing the parameter in real time is a different, nonautonomous problem.

### 17.13.1 Equilibrium branches and continuation

Equilibria satisfy $f(x^*;\mu)=0$. If the state Jacobian is invertible, the implicit function theorem gives a locally smooth branch in $\mu$. Differentiating,

$$
J_x f(x^*;\mu)\frac{dx^*}{d\mu}
+\frac{\partial f}{\partial\mu}=0.
$$

In particular, $dx^*/d\mu=-(J_x f)^{-1}f_\mu$ when the Jacobian is invertible. Close to singularity, equilibrium sensitivity can become large. Not every singularity is a bifurcation: additional conditions matter.

For example, exact roots can be computed for the simple families below. For realistic nonlinear vector systems, continuation methods track branches using previous solutions as initial guesses and adjust the parameter (or arc length). Ordinary parameter stepping can fail at a fold because the branch ceases to be single-valued in that parameter.

### 17.13.2 Saddle-node (fold) bifurcation

The normal form

$$
\dot x=\mu-x^2
$$

has no real equilibria for $\mu<0$, one at zero for $\mu=0$, and two ($x^*=\pm\sqrt\mu$) for $\mu>0$.

Since $f_x=-2x$, the positive branch is attracting and the negative branch repelling for $\mu>0$. At $\mu=0$, $\dot x=-x^2$, so zero attracts from the right but repels from the left and is not Lyapunov stable on $\mathbb R$.

A stable equilibrium and unstable equilibrium merge and disappear. Near the attracting branch, the linear decay rate $2\sqrt\mu$ tends to zero as $\mu\downarrow0$. Recovery from small perturbations slows down near the fold.

For $\mu=0.01$, equilibria lie at $\pm0.1$ and the local decay rate of the positive one is $0.2$ per time unit. Reducing $\mu$ to $0.0001$ brings the stable equilibrium to 0.01 and reduces decay rate to 0.02. The time constant grows from 5 to 50.

The equation can have solutions escaping to negative infinity in finite time on some initial states. This simple normal form is designed to understand behavior near the bifurcation, not to describe a globally physically feasible system.

### 17.13.3 Transcritical bifurcation

For

$$
\dot x=\mu x-x^2=x(\mu-x),
$$

the equilibria are $0$ and $\mu$ (coincident at $\mu=0$). The derivatives at those points are $\mu$ and $-\mu$. They exchange stability as $\mu$ crosses zero.

| Parameter | Stability of $0$ | Stability of $\mu$ |
|---|---|---|
| $\mu<0$ | Attracting | Repelling |
| $\mu>0$ | Repelling | Attracting |

Graph the two branches as a horizontal line $x^*=0$ and a diagonal $x^*=\mu$ that intersect at the origin of parameter-state space.

On a nonnegative physical domain, the negative branch is infeasible for $\mu<0$. Stability then must be interpreted relative to the feasible region. The mathematical branch exchange remains evident in the extended real-valued model.

### 17.13.4 Supercritical and subcritical pitchforks

Consider the symmetric equation

$$
\dot x=\mu x-x^3.
$$

For $\mu<0$, zero is the only equilibrium and is attracting. For $\mu>0$, zero is repelling and there are two attracting equilibria $x^*=\pm\sqrt\mu$. At either nonzero branch the derivative is $\mu-3\mu=-2\mu$. A small symmetry-breaking disturbance can select one of the two basins.

The symmetry $f(-x;\mu)=-f(x;\mu)$ is important: an arbitrary asymmetric perturbation can unfold the pitchfork into another pattern.

The subcritical normal form $\dot x=\mu x+x^3$ instead has nonzero equilibria for $\mu<0$. Their slopes are $\mu+3(-\mu)=-2\mu>0$, so they are repelling. The stable origin's local basin is bounded by these repellers and shrinks as $\mu$ approaches zero from below. Beyond zero the origin is unstable. The cubic model alone does not describe where trajectories settle far away; additional nonlinear terms may be required.

### 17.13.5 Hopf bifurcation: emergence of oscillation

Introduce $\mu$ into the radial model:

$$
\dot x=(\mu-x^2-y^2)x-\omega y,\qquad
\dot y=\omega x+(\mu-x^2-y^2)y,\quad\omega>0.
$$

The linearization at zero is $\begin{bmatrix}\mu&-\omega\\\omega&\mu\end{bmatrix}$ with eigenvalues $\mu\pm i\omega$. Their real parts cross zero as $\mu$ changes sign. In polar form,

$$
\dot r=\mu r-r^3,\qquad \dot\theta=\omega.
$$

For $\mu<0$, the origin is a stable spiral. At $\mu=0$, it is still asymptotically stable, but radial decay is algebraic. For $\mu>0$, the origin repels and the circle $r=\sqrt\mu$ attracts because its radial derivative is $-2\mu$. The cycle's period is $2\pi/\omega$.

This is an explicit supercritical Hopf normal form. In general a pair crossing the imaginary axis alone is not sufficient to prove Hopf: standard nondegeneracy, transverse crossing and isolation of the critical spectrum are necessary. The critical nonlinear coefficient determines whether small attracting or repelling cycles are created.

Take $\omega=2$, $\mu=0.04$. The attracting oscillation amplitude is 0.2 and the period is $\pi$. Raising $\mu$ to 0.16 doubles the amplitude to 0.4 without changing the period in this particular model. More general systems can exhibit amplitude-dependent frequency.

### 17.13.6 Why an engineer cares about bifurcations

A small parameter change can cause a change in the kind of behavior, not just its magnitude. A feedback gain, control delay, load, or thermal coefficient can move a system from decay to oscillation. Observing a system at one operating point therefore does not validate every point in its permitted range.

A fold can eliminate a desirable equilibrium; a pitchfork can create competing modes; a Hopf can create sustained oscillations. Real runtime and processor controllers often have discrete, piecewise and delayed dynamics, so one must identify the actual model before assigning a bifurcation label. The scalar and planar forms are reference patterns, not evidence that a given device obeys them.

---
## 17.14 The logistic map and period-doubling

The logistic map is a small discrete nonlinear system that demonstrates remarkably rich behavior:

$$
x_{k+1}=F_r(x_k)=rx_k(1-x_k),\qquad 0\le x_0\le1,\quad 0\le r\le4.
$$

It was introduced in Chapter 15 as an iterated map. Here we use it to study bifurcations and chaos. The variable is normalized to the interval $[0,1]$, and $r$ is a dimensionless control parameter. This is not identical to the continuous logistic differential equation, which has monotonic trajectories for nonnegative states under its usual assumptions.

The identity $x(1-x)=1/4-(x-1/2)^2$ establishes $0\le F_r(x)\le r/4\le1$. Hence $[0,1]$ is positively invariant.

### 17.14.1 Fixed points and first loss of stability

Solve $rx(1-x)=x$:

$$
x^*_0=0,\qquad x^*_1=1-\frac1r\quad(r>0).
$$

The second point is feasible for $r\ge1$. The derivative is $F_r'(x)=r(1-2x)$. At zero it equals $r$, and at the nonzero fixed point it equals $2-r$.

- For $0\le r<1$, zero is attracting.
- For $1<r<3$, the nonzero fixed point is locally attracting.
- For $r>3$, the nonzero fixed point is repelling.
- At $r=1$ and $r=3$ the strict derivative test is inconclusive.

The transition at $r=1$ is a transcritical bifurcation of the extended real map, with feasibility restricting one branch. At $r=3$ a multiplier passes through $-1$ and a stable two-cycle emerges generically in this logistic map. This is a flip or period-doubling bifurcation.

At $r=2.5$, $x^*=0.6$ and its multiplier is $-0.5$. Perturbations alternate and decrease geometrically at first order. At $r=3.2$, $x^*=0.6875$ and the multiplier is $-1.2$; nearby perturbations alternate and grow, until nonlinear effects matter.

### 17.14.2 A two-cycle derived explicitly

A point on a period-two orbit solves $F_r(F_r(x))=x$ but not $F_r(x)=x$. Expanding the second iterate and factoring gives

$$
F_r^2(x)-x
=-x(rx-r+1)
\left(r^2x^2-r(r+1)x+r+1\right).
$$

Here $F_r^2$ denotes composition, not a square of numerical output. Discard the two fixed-point factors. Solving the quadratic yields

$$
x_{\pm}=\frac{r+1\pm\sqrt{(r-3)(r+1)}}{2r},\qquad r>3.
$$

For $r=3.2$, the two points are approximately 0.5130 and 0.7995. They map into each other. The derivative of the second iterate at either point is $F_r'(x_+)F_r'(x_-)$. Using the sum and product of the roots,

$$
m_2=r^2(1-2(x_++x_-)+4x_+x_-)
=4+2r-r^2.
$$

The two-cycle attracts if $|m_2|<1$. For $r>3$, the multiplier decreases from 1 and reaches -1 at $r=1+\sqrt6\approx3.44949$. At $r=3.2$, $m_2=0.16$, so perturbations contract rapidly every two steps.

This is the method for a period-$p$ orbit: check the fixed-point multiplier of the $p$-fold composition,

$$
(F^p)'(x_0)=\prod_{j=0}^{p-1}F'(x_j),
$$

after confirming its minimal period really is $p$.

### 17.14.3 Bifurcation cascade

As $r$ rises past $1+\sqrt6$, the attracting period-two orbit loses stability and a period-four orbit emerges. Further doublings approach an accumulation value around $3.56995$. The parameter intervals between successive period doublings shrink; their ratio approaches the Feigenbaum constant approximately 4.6692 in the relevant universality class of smooth unimodal maps with quadratic critical points.

| Parameter example | Typical long-run behavior for generic initial states |
|---:|---|
| 0.8 | Zero |
| 2.8 | Nonzero fixed point |
| 3.2 | Period two |
| 3.5 | Period four |
| 3.55 | Period eight |
| 3.9 | Chaotic attractor |
| 4.0 | Chaotic for typical initial states, special orbits exist |

There are periodic windows beyond the cascade. In particular a period-three window occurs near $r=3.83$. It is wrong to say all parameters above the accumulation value are chaotic or that all initial states at chaotic parameters exhibit nonperiodic behavior. Unstable periodic points still exist.

A bifurcation diagram plots the long-run visited values $x$ vertically and the parameter $r$ horizontally after discarding a transient for each parameter. A single branch means a fixed point; multiple branches can reflect cycles; a spread of many visited values can indicate chaos. Finite burn-in, insufficient parameter resolution, long transients, initial conditions and floating-point artifacts all affect the picture. A diagram is empirical evidence, not a universal proof.

### 17.14.4 Cobweb interpretation

Draw $y=F_r(x)$ and $y=x$. Starting at $x_0$, move vertically to $(x_0,F_r(x_0))$ and horizontally to $(F_r(x_0),F_r(x_0))$. Repeat. Each horizontal position becomes the next input. Intersections of the curve and diagonal are fixed points.

When the graph's slope near a fixed point has magnitude below one, repeated steps shrink locally. A slope below -1 creates alternating divergence from that fixed point. The trajectory can remain bounded because the overall nonlinear map folds the domain back onto itself.

The combined mechanism of expansion and folding is central to understanding bounded chaotic dynamics.

---

## 17.15 Deterministic chaos and sensitivity

Determinism means that an exact initial state and evolution rule uniquely determine future states. It does not imply that a finite-precision observer can predict the trajectory indefinitely.

### 17.15.1 Chaotic versus random

An irregular time series can arise from random inputs, deterministic chaos, a periodically driven nonlinear system, switching logic, numerical error, or a mixture. Visual irregularity alone cannot discriminate them.

For a deterministic map there is no randomness in the evolution rule. For example, $x_{k+1}=4x_k(1-x_k)$ is fully specified. But its typical trajectories can be highly sensitive to perturbations.

There are several formal definitions of chaos. Devaney's definition for a continuous map on an appropriate metric space uses topological transitivity, density of periodic points and sensitivity to initial conditions (the sensitivity condition is redundant under usual nontrivial hypotheses). Transitivity means that for any two nonempty open sets, some forward iterate of the first intersects the second. Density of periodic points means every open set contains a periodic point. Sensitivity asks for a nonzero separation scale such that arbitrarily close initial states can separate to that scale after some number of steps.

Other definitions emphasize positive Lyapunov exponents, positive entropy or mixing. These notions have technical relationships but are not interchangeable in all dynamical systems. In applied simulation, no single finite diagnostic proves every form of chaos.

### 17.15.2 An exact source of unpredictability: the doubling map

Consider $D(\theta)=2\theta\bmod1$, for $\theta\in[0,1)$ with the endpoints identified as a circle. In binary, write $\theta=0.b_1b_2b_3\cdots$. Multiplication by two and reduction modulo one removes the first digit:

$$
D(\theta)=0.b_2b_3\cdots.
$$

Each step exposes another digit of the initial condition. If an observer knows the first $p$ binary digits, after approximately $p$ steps the uncertainty in later digits dominates. No randomness was added to the equation.

There is also a direct relationship to the logistic map at $r=4$. Define $x=\sin^2(\pi\theta)$. Then

$$
4x(1-x)=4\sin^2(\pi\theta)\cos^2(\pi\theta)
=\sin^2(2\pi\theta).
$$

Thus

$$
F_4(\sin^2(\pi\theta))=\sin^2(\pi D(\theta)).
$$

This is a semiconjugacy rather than an invertible coordinate transformation, since $\theta$ and $1-\theta$ map to the same $x$. It transfers useful intuition about expansion and folding into the logistic map.

The map has special exceptional orbits. For example $x_0=1/2$ gives $1,0,0,\ldots$ and $x_0=3/4$ remains fixed at $3/4$. A typical-orbit statement is not a claim about every individual starting state.

### 17.15.3 Prediction horizons

Suppose small errors grow approximately as

$$
\delta_k\approx \delta_0 e^{\Lambda k},
$$

where $\Lambda>0$ is an average expansion rate per iteration. If a useful prediction tolerates at most error $\varepsilon$, the logarithmic estimate of the time until that tolerance is crossed is

$$
k_{\mathrm{pred}}\approx\frac{\log(\varepsilon/\delta_0)}{\Lambda}.
$$

For $\Lambda=\log2$, initial uncertainty $10^{-9}$ and tolerance $10^{-2}$, the estimate is $\log(10^7)/\log2\approx23.25$ iterations. Improving precision by a factor of ten buys roughly $\log 10/\log2\approx3.32$ further iterations, not ten times the time horizon.

The exponential approximation is valid only while separations are small enough for tangent dynamics to describe them. In a bounded state space, errors cannot continue increasing exponentially forever; they saturate at the scale of the attractor.

The practical consequence is not that modeling becomes useless. One may predict short-term evolution, characterize invariant distributions, estimate aggregate behavior or design policies that tolerate uncertainty. Later volumes develop probabilistic and adaptive methods for doing so.

---

## 17.16 Lyapunov exponents: measuring sensitivity

A Lyapunov exponent quantifies the long-time exponential growth or decay of infinitesimal perturbations along a trajectory. It is not the same as a Lyapunov function, although both relate to stability.

### 17.16.1 One-dimensional discrete derivation

Let $x_{k+1}=F(x_k)$ and perturb the initial state by a small $\delta_0$. To first order,

$$
\delta_{k+1}\approx F'(x_k)\delta_k.
$$

Repeated substitution gives

$$
\frac{|\delta_N|}{|\delta_0|}
\approx\prod_{k=0}^{N-1}|F'(x_k)|.
$$

Products may overflow or underflow, so take logarithms:

$$
\boxed{\Lambda_N=\frac1N\sum_{k=0}^{N-1}\log|F'(x_k)|.}
$$

If a suitable limit exists as $N\to\infty$, it is the Lyapunov exponent for that orbit. A positive value means average tangent expansion, negative means average contraction, zero is marginal in this exponential sense. If a derivative is exactly zero, the tangent product vanishes and the log is $-\infty$; handle this case explicitly rather than silently replacing zero by an arbitrary floor.

For an attracting fixed point with nonzero multiplier $m$, its exponent equals $\log|m|$. At the logistic-map fixed point with $r=2.5$, $m=-0.5$ and $\Lambda=\log0.5\approx-0.6931$. For the $r=3.2$ two-cycle, $\Lambda=(1/2)\log0.16\approx-0.9163$ per iteration. The division by two matters, since the multiplier describes two steps.

A positive exponent alone need not imply a chaotic attractor: an unstable equilibrium of $\dot x=x$ has a positive exponent but trajectories simply escape. Boundary conditions, boundedness, invariant sets and the type of chaos claimed all matter.

### 17.16.2 Why the logistic map at four has exponent log 2

For typical initial $\theta$ under the uniform measure on the circle, the doubling map expands by exactly 2 at each step. Using the identity $x=\sin^2(\pi\theta)$, differentiate the $N$-step relation where the derivatives do not vanish:

$$
|(F_4^N)'(x_0)|
=2^N\left|\frac{\sin(2\pi\,2^N\theta_0)}{\sin(2\pi\theta_0)}\right|.
$$

Thus the exponent estimate equals $\log2$ plus a boundary term divided by $N$. For almost every uniform initial $\theta_0$, the boundary term tends to zero after division by $N$. For example, the probability of $|\sin(2\pi2^N\theta_0)|<e^{-\epsilon N}$ is bounded by a constant times $e^{-\epsilon N}$ for each fixed $\epsilon>0$. Summability implies these unusually small values occur only finitely often almost surely (the first Borel–Cantelli lemma, introduced conceptually here and revisited in the probability material). Therefore the exponent is $\log2$ almost everywhere under the measure induced on $x$ by a uniform $\theta$.

This is an almost-everywhere statement. Initial states exactly on special periodic or critical orbits can have different exponents. Finite-precision arithmetic can also alter which orbit is followed.

### 17.16.3 Vector systems and tangent dynamics

For $x_{k+1}=F(x_k)$ with $n$ state variables, an infinitesimal perturbation evolves through Jacobian products:

$$
z_{k+1}=J_F(x_k)z_k.
$$

The products depend on the complete trajectory. Simply averaging eigenvalues of the individual Jacobians is generally incorrect: matrices at different steps need not commute.

For continuous-time $\dot x=f(x)$, differentiating the flow with respect to its initial state gives the variational equation

$$
\dot z=J_f(x(t))z.
$$

The largest Lyapunov exponent can be estimated by evolving a tangent vector, periodically measuring its norm and renormalizing. Start with a unit vector $v_0$. Over each segment of duration $\Delta t$, evolve the state and tangent together, set $a_j=\|v_j^{\rm raw}\|$, and normalize $v_j=v_j^{\rm raw}/a_j$. The estimate over total duration $T$ is

$$
\Lambda_{\max}\approx\frac{\sum_j\log a_j}{T}.
$$

One generic initial direction tends to align with the fastest-growing tangent direction under suitable conditions. To estimate a full Lyapunov spectrum, evolve a basis of vectors and periodically apply QR factorization; the averaged logarithms of the absolute diagonal entries of the triangular factor estimate the exponents under suitable ergodic hypotheses. This connects Chapter 8's orthogonal decompositions to nonlinear analysis.

### 17.16.4 The Lorenz system

A classical example of continuous deterministic chaotic dynamics is the Lorenz system

$$
\dot x=\sigma(y-x),\quad
\dot y=x(\rho-z)-y,\quad
\dot z=xy-\beta z.
$$

With standard dimensionless parameters $\sigma=10,\ \rho=28,\ \beta=8/3$, generic trajectories in the attracting region have the characteristic irregular two-lobed behavior. This is a mathematical example, not a calibrated forecast for an actual atmosphere.

Find equilibria. From the first equation, $y=x$. The second gives $x(\rho-z-1)=0$. For $x=0$, the third gives $z=0$. For nonzero $x$, $z=\rho-1$ and $x^2=\beta(\rho-1)$. Hence for $\rho>1$,

$$
(x^*,y^*,z^*)=(0,0,0),\quad
(\pm\sqrt{\beta(\rho-1)},\pm\sqrt{\beta(\rho-1)},\rho-1),
$$

with matching signs. The Jacobian is

$$
J=\begin{bmatrix}
-\sigma&\sigma&0\\
\rho-z&-1&-x\\
y&x&-\beta
\end{bmatrix}.
$$

Its divergence is constant $-\sigma-1-\beta<0$. The determinant of a smooth flow's tangent matrix evolves according to Liouville's formula; therefore infinitesimal volumes contract exponentially at rate $\sigma+1+\beta$. Volume contraction does not imply every direction contracts. Expansion in one direction may coexist with stronger contraction in others.

The full proof of chaotic behavior of the Lorenz flow is well beyond this chapter. Laboratory 4 uses a finite-time tangent estimate and checks step-size sensitivity, not a mathematical proof of the attractor.

### 17.16.5 Numerical caveats

A finite-time exponent may differ from its asymptotic value, especially during transients or near bifurcations. In a numerical chaotic trajectory, two integration steps can lead eventually to different states even if each has a small local error. For the logistic map, a finite-precision computer has only finitely many representable states and therefore a deterministic orbit eventually repeats.

When studying chaos numerically:

- discard and document a transient, but check sensitivity to its duration;
- examine several initial conditions and time windows;
- check results across numerical precision or step sizes;
- avoid initial states on trivial orbits;
- compare distributions or finite-time exponent estimates rather than demanding identical long trajectories;
- distinguish a positive estimate of tangent expansion from a rigorous theorem of chaos.

---

## 17.17 Applied study: adaptive feedback and oscillating inference policies

The preceding mathematics applies directly to adaptive computing systems. In this section the model is deliberately simplified; its purpose is to isolate how feedback can destabilize a system, not to claim empirical results for any specific inference runtime.

### 17.17.1 A sampled controller without delay

Let $e_k$ represent the deviation of a measured workload or latency-related quantity from its target, in normalized units. Let $u_k$ be a signed corrective command deviation from a nominal operating point. The local plant is

$$
e_{k+1}=a e_k+b u_k,\qquad 0<a<1,\quad b>0.
$$

The policy $u_k=-g e_k$ applies negative feedback with gain $g\ge0$. Closing the loop gives

$$
e_{k+1}=(a-bg)e_k.
$$

The zero error is exponentially stable exactly when

$$
-1<a-bg<1.
$$

With $a=0.8$, $b=0.5$, this yields $-0.4<g<3.6$. For nonnegative gains:

- $g=1$: factor $0.3$, rapid monotone local correction.
- $g=2$: factor $-0.2$, rapid alternating correction.
- $g=3.5$: factor $-0.95$, very slow alternating correction.
- $g=4$: factor $-1.2$, alternating growth.

Increasing the gain does not monotonically improve recovery. The best gain for this ideal single-step local model, $g=a/b=1.6$, gives factor zero, which would cancel the initial error in one step. That result assumes exact parameters, zero delay, unconstrained commands and a valid linear model. It is not a recommendation for actual deployment.

### 17.17.2 One-sample measurement delay

Suppose the policy sees yesterday's sample rather than the current one:

$$
u_k=-g e_{k-1},\qquad e_{k+1}=a e_k-bg e_{k-1}.
$$

The state now must include history: $z_k=(e_k,e_{k-1})^T$.

$$
z_{k+1}=Bz_k,\qquad B=\begin{bmatrix}a&-bg\\1&0\end{bmatrix}.
$$

The characteristic polynomial is $\lambda^2-a\lambda+bg$. With $a=0.8,\ b=0.5$ and $g>0.32$, its roots are a complex conjugate pair of modulus $\sqrt{0.5g}$ (the discriminant is $0.64-2g$). The stability boundary is now $g=2$, not $3.6$. For $0\le g\le0.32$, the roots are real and both lie inside the unit circle; together the nonnegative stable range is $[0,2)$.

| Gain | No-delay multiplier | Delayed spectral radius | Consequence |
|---:|---:|---:|---|
| 1.0 | 0.30 | 0.7071 | Both stable |
| 1.8 | -0.10 | 0.9487 | Delayed recovery slow |
| 2.5 | -0.45 | 1.1180 | Delayed model unstable |

At $g=2.5$ the no-delay model looks excellent. Add just one sample of delay and the error grows in an oscillatory fashion. The issue is that correcting an earlier error changes a different current state.

Real inference serving has variable feedback latency, batching, integer knobs, saturation, workload shifts and coupled performance metrics. One should model those mechanisms explicitly, measure the actual response and verify local plant coefficients before using this kind of gain analysis.

### 17.17.3 Individually stable policies, unstable switching

Now consider two possible linear discrete modes

$$
A_1=\begin{bmatrix}0.5&2\\0&0.5\end{bmatrix},\quad
A_2=\begin{bmatrix}0.5&0\\2&0.5\end{bmatrix}.
$$

Each matrix has eigenvalues 0.5 and 0.5, so either fixed mode alone is asymptotically stable. But applying $A_1$ followed by $A_2$ gives

$$
A_2A_1=\begin{bmatrix}0.25&1\\1&4.25\end{bmatrix}.
$$

The trace is 4.5 and determinant is 0.0625. The larger eigenvalue is $(4.5+\sqrt{20})/2\approx4.4861>1$. Repeating these two modes creates an unstable two-step product.

The switching sequence matters, not merely the stability of each mode. This is directly relevant to composed or adaptive policies: independently tested static configurations may be stable when held fixed, yet alternating between them may amplify coupled states.

A sufficient condition for stability under arbitrary switching in a finite family is the existence of a common positive definite $P$ and a uniform $0<\rho<1$ such that

$$
A_i^TPA_i\preceq\rho^2 P
$$

for every mode. Then $V(z_{k+1})\le\rho^2V(z_k)$ regardless of the selected mode. This is a common quadratic Lyapunov certificate. Its nonexistence does not prove instability: more general certificates or restrictions on switching may suffice.

### 17.17.4 Threshold logic and hysteresis

Suppose a scheduler switches from high-throughput mode to latency-protecting mode whenever measured pressure exceeds a threshold $\theta$, and switches back whenever it falls below the same threshold. If measurements fluctuate near $\theta$, the policy may switch repeatedly. Costs include cache disruption, decision latency, transient queues and loss of opportunities during transition.

Hysteresis introduces two thresholds $\theta_{\rm low}<\theta_{\rm high}$. Keep the current mode inside the band; switch to the protective mode on crossing the high threshold, and return to the aggressive mode on crossing the low threshold. The current mode is now part of the state. A minimum dwell time further limits switching frequency, but may delay necessary responses. Neither rule proves arbitrary-system stability; their effectiveness depends on plant dynamics, regime persistence, uncertainty and constraints.

A serious experiment should compare policies under identical workload traces, charging switching costs and monitoring:

- tracking error and settling time after a regime shift;
- maximum excursion, constraint violations and time spent outside allowed bands;
- switching frequency and time spent in each mode;
- throughput/latency objective over a fixed horizon;
- performance over initial conditions, model parameter ranges and measured input delays.

Stability does not replace optimization. A stable controller can settle to an inferior operating point. Conversely, a greedy optimizer may repeatedly select locally favorable actions whose joint evolution is undesirable. The mature design problem involves both feasible performance and stable dynamics.

---
## 17.18 Computational laboratory

The following five standalone Python experiments extend MathCore's dynamics and verification work. They use only the standard library. Execute each code block independently and predict its outcome first. They are small numerical demonstrations, not replacements for established numerical software or rigorous proofs of general systems.

### Lab 1 — Classify spectra and verify a Lyapunov certificate

For real two-dimensional systems, calculate eigenvalues from the trace and determinant. Then verify the quadratic Lyapunov certificate derived in Section 17.10.

~~~python
import cmath
import math
import random

def eig2(A):
    a, b = A[0]
    c, d = A[1]
    trace = a + d
    det = a*d - b*c
    root = cmath.sqrt(trace*trace - 4*det)
    return (trace+root)/2, (trace-root)/2

def mul(A, B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))

def transpose(A):
    return tuple(zip(*A))

A = ((-1.0, 2.0), (0.0, -2.0))
P = ((0.5, 1/3), (1/3, 7/12))
assert max(v.real for v in eig2(A)) < 0
assert min(v.real for v in eig2(P)) > 0
left, right = mul(transpose(A), P), mul(P, A)
residual = max(abs(left[i][j]+right[i][j]+(i == j))
               for i in range(2) for j in range(2))
assert residual < 1e-14

def exact(t, z):
    a, b = math.exp(-t), math.exp(-2*t)
    return (a*z[0]+2*(a-b)*z[1], b*z[1])

def energy(z):
    x, y = z
    return 0.5*x*x + 2*x*y/3 + 7*y*y/12

rng = random.Random(17)
for _ in range(200):
    z = (rng.uniform(-10, 10), rng.uniform(-10, 10))
    values = [energy(exact(i*0.05, z)) for i in range(101)]
    assert all(v >= -1e-14 for v in values)
    assert all(b <= a+1e-12 for a, b in zip(values, values[1:]))
print("Lyapunov residual:", residual, "200 trajectory checks passed")
print("eigenvalues:", eig2(A))
~~~

The residual tests the algebraic matrix equation, while the trajectory checks test one implementation of the model's exact solution. Taking many samples is not a proof for every time or initial state; the analytical quadratic certificate supplies that proof.

**Extension:** replace $A$ with a strongly non-normal Hurwitz matrix and solve the three independent entries of the Lyapunov equation. Compare the resulting weighted norm to the Euclidean norm.

### Lab 2 — Hopf normal form, limit cycle and convergence

Use RK4 from Chapter 16, adapted to vector states, to simulate the radial normal form in Cartesian coordinates. Compare with the exact radial solution for several initial radii. This numerical lab verifies attraction to a cycle, not a fixed point.

~~~python
import math

def rk4(f, x, h):
    def add(z, k, scale):
        return tuple(a+scale*b for a, b in zip(z, k))
    k1 = f(x)
    k2 = f(add(x, k1, h/2))
    k3 = f(add(x, k2, h/2))
    k4 = f(add(x, k3, h))
    return tuple(a+h*(b+2*c+2*d+e)/6
                 for a,b,c,d,e in zip(x,k1,k2,k3,k4))

def flow(mu, omega=1.0):
    def f(z):
        x,y = z
        a = mu-x*x-y*y
        return (a*x-omega*y, omega*x+a*y)
    return f

def radius(mu, r0, t):
    if r0 == 0:
        return 0.0
    if mu == 0:
        return r0/math.sqrt(1+2*r0*r0*t)
    # s=r^2, s'=2*mu*s-2*s^2.
    # This formula is used here only with moderate arguments.
    return math.sqrt(mu/(1+(mu/(r0*r0)-1)*math.exp(-2*mu*t)))

def simulate(mu, r0, t, n):
    z = (r0, 0.0)
    f = flow(mu)
    for _ in range(n):
        z = rk4(f, z, t/n)
    return z

for mu in [-0.25, 0.0, 0.25]:
    for r0 in [0.15, 0.8, 1.2]:
        x, y = simulate(mu, r0, 10, 1000)
        assert abs(math.hypot(x,y)-radius(mu,r0,10)) < 1e-7

inside = simulate(0.25, 0.1, 50, 5000)
outside = simulate(0.25, 1.0, 50, 5000)
assert abs(math.hypot(*inside)-0.5) < 1e-7
assert abs(math.hypot(*outside)-0.5) < 1e-7
print("attracting cycle radii:", math.hypot(*inside), math.hypot(*outside))
~~~

The code integrates the Cartesian vector field while the analytical check uses polar coordinates. Independent representations are especially valuable when validating a simulator. The exact radial routine is not designed to avoid overflow or cancellation for all parameter extremes; that is an extension for a production-grade implementation.

### Lab 3 — Logistic bifurcations and discrete Lyapunov exponents

Estimate long-run orbit values and tangent exponents. A parameter sweep can be written to CSV for a later plot. The demonstration uses generic initial values and avoids claims that every finite-precision orbit is representative.

~~~python
import math

def logistic(r, x):
    if not (0 <= r <= 4 and 0 <= x <= 1):
        raise ValueError("outside invariant domain")
    return r*x*(1-x)

def estimate(r, x=0.231541, burn=3000, n=10000):
    for _ in range(burn):
        x = logistic(r, x)
    logs = []
    tail = []
    for k in range(n):
        derivative = abs(r*(1-2*x))
        logs.append(math.log(derivative) if derivative else -math.inf)
        x = logistic(r, x)
        if k >= n-32:
            tail.append(x)
    return math.fsum(logs)/n, tail

for r in [0.8, 2.5, 3.2, 3.5, 3.55, 3.83, 3.9, 4.0]:
    exponent, tail = estimate(r)
    print(f"r={r:.2f}, exponent={exponent:.5f}, "
          f"range=[{min(tail):.5f}, {max(tail):.5f}]")

lam, tail = estimate(2.5)
assert abs(lam-math.log(0.5)) < 1e-10
assert max(abs(x-0.6) for x in tail) < 1e-12
lam, tail = estimate(3.2)
assert abs(lam-0.5*math.log(0.16)) < 1e-10
assert all(abs(tail[i]-tail[i-2]) < 1e-12 for i in range(2,len(tail)))
lam, _ = estimate(4.0)
assert abs(lam-math.log(2)) < 0.03

# Sensitivity is initially exponential but saturates on the invariant interval.
a,b = 0.231541, 0.231541+1e-9
for k in range(45):
    if k % 5 == 0:
        print("step",k,"separation",abs(a-b))
    a,b = logistic(4,a),logistic(4,b)
    assert 0 <= a <= 1 and 0 <= b <= 1

# Optional rows for a bifurcation diagram: scatter parameter against state.
def bifurcation_rows():
    for j in range(401):
        r = 2.8 + 1.2*j/400
        x = 0.231541
        for _ in range(2000):
            x = logistic(r,x)
        for _ in range(100):
            x = logistic(r,x)
            yield (r,x)

# To export, uncomment:
# import csv
# with open("logistic_bifurcation.csv","w",newline="") as file:
#     writer = csv.writer(file)
#     writer.writerow(["r","x"])
#     writer.writerows(bifurcation_rows())
~~~

At the special critical point $F_r'(x)=0$, the tangent exponent sum may become negative infinity, as allowed in the estimate. The code checks expected values for stable orbits and the typical $r=4$ exponent. It does not classify all parameters in the sweep.

**Plotting task:** draw the bifurcation rows as small semitransparent scatter points. Add a second plot of $\Lambda_N$ against $r$ with a zero reference line. Compare periodic windows in the first plot with negative exponents in the second. Explain why a window might be missed by a coarse parameter grid.

### Lab 4 — Continuous Lyapunov exponent via tangent renormalization

Integrate the Lorenz system and a single tangent vector as one six-dimensional ODE. The tangent system must use the evolving state at each RK stage; evaluating the Jacobian only once for the whole segment is a different approximation.

~~~python
import math

sigma, rho, beta = 10.0, 28.0, 8/3

def combined(z):
    x,y,w,u,v,q = z
    return (
        sigma*(y-x),
        x*(rho-w)-y,
        x*y-beta*w,
        sigma*(v-u),
        (rho-w)*u-v-x*q,
        y*u+x*v-beta*q
    )

def rk4(f, x, h):
    def add(a,b,m):
        return tuple(v+m*w for v,w in zip(a,b))
    k1=f(x)
    k2=f(add(x,k1,h/2))
    k3=f(add(x,k2,h/2))
    k4=f(add(x,k3,h))
    return tuple(a+h*(b+2*c+2*d+e)/6
                 for a,b,c,d,e in zip(x,k1,k2,k3,k4))

def estimate(h, burn=20, measure=100, segment=0.1):
    n_per = round(segment/h)
    assert math.isclose(n_per*h, segment)
    z=(1.,1.,1.,1.,0.,0.)
    logs=[]
    nb=round(burn/segment)
    nm=round(measure/segment)
    for j in range(nb+nm):
        for _ in range(n_per):
            z=rk4(combined,z,h)
        a=math.sqrt(sum(v*v for v in z[3:]))
        assert a > 0 and math.isfinite(a)
        if j>=nb:
            logs.append(math.log(a))
        z=z[:3]+tuple(v/a for v in z[3:])
    return math.fsum(logs)/(nm*segment)

results=[estimate(h) for h in [0.01,0.005]]
print("finite-time largest exponent estimates:", results)
assert all(math.isfinite(a) and a>0 for a in results)
assert abs(results[0]-results[1]) < 0.3
~~~

The estimated exponents need not agree to many digits because the simulations diverge over time and sample different stretches of trajectory. The broad numerical check above is intentionally not an accuracy guarantee; vary the measurement horizon, initial conditions and step size. If results disagree substantially, diagnose transient length, numerical accuracy, and finite-time variability before drawing conclusions.

### Lab 5 — Feedback gain, delay and switching

Compare exact recurrences so that integration error is not involved. Check the observed qualitative behavior against spectral predictions.

~~~python
import cmath
import math

def run(g, delayed, steps=100, a=0.8, b=0.5):
    current = previous = 1.0
    values = [current]
    for _ in range(steps):
        signal = previous if delayed else current
        nxt = a*current - b*g*signal
        previous, current = current, nxt
        values.append(current)
    return values

def eig_delay(g, a=0.8, b=0.5):
    root = cmath.sqrt(a*a-4*b*g)
    return ((a+root)/2, (a-root)/2)

for g in [1.0, 1.8, 2.5]:
    plain = run(g, False)
    delayed = run(g, True)
    radius = max(map(abs,eig_delay(g)))
    print(g, "undelayed maximum:",max(map(abs,plain)),
          "delay radius:",radius,
          "delayed late peak:",max(map(abs,delayed[-20:])))
    assert abs(plain[-1]) < 1e-8
    if g<2:
        assert max(map(abs,delayed[-20:])) < 0.1
    else:
        assert max(map(abs,delayed[-20:])) > 100

A1=((0.5,2.0),(0.,0.5))
A2=((0.5,0.),(2.0,0.5))

def mv(A,z):
    return tuple(sum(a*b for a,b in zip(row,z)) for row in A)

def simulate(modes,n):
    z=(1.,1.)
    for k in range(n):
        z=mv(modes[k%len(modes)],z)
    return math.hypot(*z)

held1=simulate([A1],40)
held2=simulate([A2],40)
switched=simulate([A1,A2],40)
assert held1<1e-8 and held2<1e-8 and switched>1e12
print("held norms:",held1,held2,"alternating norm:",switched)
~~~

The instability here belongs to the selected discrete models themselves. Saturation of real commands may keep actual states bounded or produce cycles, but does not restore the original linear certificate. Explicitly model saturation and recompute its equilibria and switching behavior.

### Recorded verification results

The five examples were executed in Python during preparation of the manuscript. The following representative values are numerical results, not additional theorems.

| Laboratory | Observed result |
|---|---|
| Quadratic certificate | Maximum matrix-equation residual about $2.22\times10^{-16}$; 200 trajectory checks passed |
| Hopf normal form | Both initial radii approached 0.5 to within $10^{-7}$ |
| Logistic map | Exponents at $r=2.5,3.2,4.0$ were approximately -0.69315, -0.91629, 0.69317 |
| Lorenz tangent | Finite-time exponent estimates 0.90359 and 0.88055 at steps 0.01 and 0.005 |
| Switching | Either held mode gave final norm about $1.46\times10^{-10}$; alternating modes gave about $1.31\times10^{13}$ |

Reproduce these checks before changing the underlying algorithms. Chaotic trajectory statistics can differ across platforms and numerical implementations.

**MathCore design extension:** implement a discrete map and continuous vector-field interface, an equilibrium residual, a Jacobian evaluator, a two-dimensional spectral classifier that marks marginal cases inconclusive, Lyapunov-certificate residual checks, orbit and tangent integration, and a bifurcation-sweep iterator. Use Python as the reference, then reproduce key operations and invariants in Rust. Keep data collection, policies, simulation and numerical algorithms separate. Store parameter values, initial states, step sizes and burn-in alongside the outputs so experiments remain reproducible.

---

## 17.19 Debugging and misconceptions

| Observation or claim | What may actually be happening |
|---|---|
| Equilibrium was found, so the system is stable | Root-finding only identified a stationary state |
| Both diagonal feedback terms are negative | Coupling may introduce a positive eigenvalue |
| Every eigenvalue has negative real part, so norm never increases | Non-normal transient amplification |
| State tends to a point in one simulation | Other basins, long transients or unstable directions were not sampled |
| Some eigenvalues have zero real part | Nonlinearity or Jordan blocks may decide stability |
| Energy derivative is nonpositive | Stability may hold, attraction needs a strict or invariance argument |
| Persistent oscillation proves chaos | A periodic orbit or external forcing may explain it |
| Positive finite-time exponent proves chaos | Transient expansion or an unstable nonchaotic orbit may explain it |
| Exact sampled system and Euler have different stability | Numerical discretization may cause spurious divergence |
| Individually stable policies imply stable switching | Ordered matrix products can amplify disturbances |
| Small steady error implies acceptable behavior | Peak excursions and recovery deadlines may be violated |
| A bifurcation plot shows a cloud of points | Check transient lengths, grid resolution and floating-point precision |

A practical analysis sequence:

1. Establish the state and its feasible domain. Include hidden controller memory or a delay state.
2. Specify the time convention: continuous time, exact sampled plant, or discrete map.
3. Solve the equilibrium equations and discard infeasible roots with clearly documented constraints.
4. Derive analytic Jacobians and cross-check with finite differences in smooth regions.
5. Classify using spectral tests when strict; mark marginal cases inconclusive.
6. Use nonlinear phase geometry, Lyapunov functions, invariant sets and appropriate theorems to establish stronger guarantees.
7. Measure transient growth, disturbances, parameter sensitivity and operational constraints.
8. Sweep parameters and initial conditions; investigate qualitative changes rather than averaging incompatible regimes.
9. Verify numerical methods on exact solutions and convergence tests before interpreting numerical oscillations or chaos.
10. Validate the model against independent measurements. A proof about a simplified plant is not a proof about its real implementation.

An equilibrium finder should return a residual and domain status, not a stability claim. A classifier should state the tolerances used near spectral boundaries. A simulator should expose nonfinite states or invalid steps rather than quietly clipping errors. These distinctions are software engineering requirements as much as mathematical requirements.

---

## 17.20 Exercises

The exercises are intentionally unsolved. Work through the questions in each group, showing derivations and checking assumptions before writing code.

### A. Recall and explanation

**17.1.** State the equilibrium condition for a continuous autonomous ODE and the fixed-point condition for a discrete map. Explain the difference.

**17.2.** State the epsilon–delta definition of Lyapunov stability. Explain what changes for discrete time.

**17.3.** Give an example of a stable equilibrium that is not attractive, and an asymptotically stable equilibrium that is not exponentially stable.

**17.4.** Explain why two initial conditions need not converge to the same stable equilibrium in a nonlinear system.

**17.5.** Distinguish dynamical stability, numerical stability and operational robustness using a sampled computing-device model.

**17.6.** Explain why the absolute value of a discrete eigenvalue matters whereas the real part matters for a continuous flow.

**17.7.** Explain the distinction between a Lyapunov function and a Lyapunov exponent.

**17.8.** Explain why an energy method can prove stability without a closed-form trajectory.

**17.9.** Explain the difference between a periodic orbit and a limit cycle. Why is a linear oscillator with conserved energy not an attracting limit cycle?

**17.10.** Explain why a deterministic system can have a finite useful prediction horizon.

### B. Equilibria, phase planes and spectra

**17.11.** Find and classify all equilibria of $\dot x=x(4-x^2)$ on $\mathbb R$. Draw the phase line and determine their attraction basins.

**17.12.** Analyze $\dot x=-x^3$ directly using its solution, including local and global stability and whether exponential stability holds.

**17.13.** Consider $x_{k+1}=0.9x_k+3$. Find its equilibrium, derive its exact trajectory and classify the equilibrium.

**17.14.** Determine stability of the linear flow with $A=\begin{bmatrix}-2&3\\0&-1\end{bmatrix}$ and derive $e^{At}$ explicitly.

**17.15.** Classify $\dot z=Az$ for $A=\begin{bmatrix}1&2\\-2&1\end{bmatrix}$ and state its angular frequency and exponential rate.

**17.16.** Classify the linear continuous systems with $(\tau,\Delta)=(-3,2)$, $(-2,5)$, $(1,3)$, and $(0,-4)$ using trace and determinant.

**17.17.** Compare the stability of matrices $\operatorname{diag}(0,0)$ and $\begin{bmatrix}0&1\\0&0\end{bmatrix}$ as continuous generators. Compare $I$ and $\begin{bmatrix}1&1\\0&1\end{bmatrix}$ as discrete transitions.

**17.18.** Derive the Jacobian of $\dot x=2x-y-x^3$, $\dot y=x-2y$. Determine all equilibria and classify each with strict spectral tests where possible.

**17.19.** Draw the nullclines of $\dot x=y-x$, $\dot y=1-x^2-y$. Find equilibrium intersections and evaluate the vector field at three chosen points.

**17.20.** Derive stable and unstable manifolds of the linear saddle $\dot x=-2x$, $\dot y=3y$. Identify initial states whose trajectories are bounded forward in time.

**17.21.** For $\dot z=Az$ with $A=\begin{bmatrix}-1&40\\0&-2\end{bmatrix}$ and $z_0=(0,1)^T$, find the maximum of the first component and explain why it does not contradict exponential stability.

**17.22.** Given $\dot z=Az$ with eigenvalue $-4$, compare exact sampling and explicit Euler at $h=0.6$. Classify each sampled multiplier.

### C. Lyapunov methods

**17.23.** Use $V=x^2/2$ to analyze $\dot x=-2x-x^5$. Obtain an exponential bound.

**17.24.** Use $V=x^2/2$ for $\dot x=x^3-x$. Find a certified invariant sublevel set around zero that ensures $|x|\le0.7$.

**17.25.** For $\dot x=-x$, $\dot y=-2y$, solve the continuous Lyapunov equation with $Q=I$ and prove positivity of the solution.

**17.26.** Solve $A^TP+PA=-I$ for $A=\begin{bmatrix}-2&3\\0&-1\end{bmatrix}$ by equating entries of a symmetric unknown $P$. Check its determinant and diagonal entries.

**17.27.** Derive the discrete Lyapunov equation for $A=\operatorname{diag}(0.3,-0.7)$ and $Q=I$. Compute $P$.

**17.28.** Explain why $V=x^2+y^2$ for $\dot x=-x$, $\dot y=0$ proves Lyapunov stability but not attraction to a single equilibrium.

**17.29.** Use LaSalle's principle to analyze a nonlinear damped oscillator $\dot x=v,\ \dot v=-x-x^3-v$. Construct an energy with the correct potential term.

**17.30.** Derive a Lyapunov certificate for two coupled thermal nodes with positive thermal conductances and capacities. Explain what changes when the connection to ambient is removed.

**17.31.** Suppose $\dot V\le-3V$, and $2\|z\|^2\le V\le8\|z\|^2$. Derive an explicit bound on $\|z(t)\|$ during the validity of these inequalities.

### D. Bifurcations, periodicity and chaos

**17.32.** Sketch equilibrium branches and stability for $\dot x=\mu-4x^2$ as $\mu$ goes through zero.

**17.33.** Analyze the transcritical family $\dot x=\mu x-2x^2$. Discuss the interpretation if $x\ge0$.

**17.34.** Analyze $\dot x=2\mu x-x^3$. Determine the equilibria and stability across the critical parameter.

**17.35.** For $\dot r=\mu r-r^3$, $\dot\theta=3$, determine the attracting cycle radius and period when $\mu=0.09$.

**17.36.** Derive the polar form of the planar Hopf example without skipping the steps involving $x\dot x+y\dot y$ and $x\dot y-y\dot x$.

**17.37.** Explain the role of transverse and tangential perturbations to an attracting limit cycle. Sketch a Poincaré return map.

**17.38.** Determine the logistic-map fixed points and their multipliers for $r=1.5$, $2.7$, and $3.4$.

**17.39.** Derive the logistic-map two-cycle formula by factoring $F_r^2(x)-x$. Explain how to discard points of period one.

**17.40.** Find the stability interval of the logistic-map two-cycle using the multiplier $4+2r-r^2$. Do not infer the entire chaotic parameter range from this calculation.

**17.41.** Compute the discrete exponent for $x_{k+1}=-0.6x_k$ and interpret its sign and units.

**17.42.** Calculate the predictability estimate for initial error $10^{-8}$, tolerance $10^{-3}$ and exponent $0.4$ per step. State the assumptions behind your result.

**17.43.** Use Lab 3 to investigate a periodic window. Estimate its approximate parameter interval and report how resolution, burn-in and initial conditions affect the evidence.

**17.44.** Derive the Lorenz Jacobian and divergence. Explain why negative divergence does not imply all perturbations shrink.

**17.45.** Modify Lab 4 to use several initial states, measurement windows and time steps. Report the observed range of finite-time exponents and distinguish evidence from proof.

### E. Implementation and research

**17.46.** Derive the nonnegative gain interval for stability of $e_{k+1}=0.95e_k+0.2u_k$ with $u_k=-ge_k$. Identify which gains produce alternating errors.

**17.47.** Add a one-step measurement delay to Exercise 17.46. Derive the augmented state transition, its characteristic polynomial and stability range. Compare with the undelayed system.

**17.48.** Verify the spectra of the two individually stable matrices and their two-step product in Section 17.17. Explain precisely why independently testing each mode misses the instability.

**17.49.** Design a policy that applies hysteresis and a minimum dwell time to synthetic runtime pressure data. Specify the enlarged state, mode-transition conditions and switching-cost measurements. Compare against an instantaneous threshold baseline without claiming universal stability.

**17.50.** Build a small MathCore stability-analysis module with automated tests for scalar phase lines, stable and unstable matrices, Lyapunov residuals, logistic-map periods, and numerical versus true instability. Design an experiment in which a parameter moves through a stability boundary. Explain the observed behavior, the certificate or spectral condition, and the limitations of the model.

---

## 17.21 Chapter synthesis and onward reading

An equilibrium is a stationary state, not a guarantee of desirable behavior. Stability is the mathematical discipline of reasoning about deviations from a state or invariant set over time.

The central distinctions are:

- Lyapunov stability bounds departures from an equilibrium; attraction concerns convergence. Asymptotic stability requires both.
- Exponential stability provides a quantitative decay bound. Local guarantees do not automatically extend to an entire state space.
- Eigenvalues characterize linear asymptotic dynamics, and strict spectral conditions extend locally to smooth nonlinear systems by linearization.
- Non-normal dynamics and persistent disturbances can make transients operationally significant even when the equilibrium is attracting.
- Lyapunov functions establish stability through scalar inequalities and invariant sublevel sets. LaSalle's principle can handle nonstrict energy decrease.
- Nonlinear systems can have multiple equilibria, attracting cycles, basin boundaries and qualitative changes as parameters move.
- Bifurcations characterize these qualitative transitions, including the creation of periodic motion and period-doubling.
- Chaotic dynamics can be deterministic and bounded yet sensitive to initial conditions. Lyapunov exponents estimate infinitesimal expansion or contraction, but a finite numerical estimate is not a universal proof of chaos.
- Feedback, delay, saturation and switching may change the system itself. Composed policies must be analyzed in closed loop.

### Connection to the remaining volumes

| Volume | What this chapter contributes |
|---|---|
| II — The Mathematics of Optimization | Gradient-flow stability, stationary points, certificate search |
| III — Stochastic Systems | Deterministic baseline for studying noisy trajectories, stationary laws and stochastic stability |
| IV — Sequential Decision-Making | Closed-loop dynamics, stabilizing decisions and state augmentation |
| V — Adaptive Decision Systems | Gain sensitivity, delay, hysteresis, regime switching, robustness |
| VI — Computational Optimization | Stability of iterative algorithms, numerical integration, continuation and tangent-space methods |

Chapter 18, **Foundations of Probability**, introduces mathematical uncertainty. The distinction is important: a deterministic chaotic trajectory may be unpredictable because of sensitivity; a stochastic system explicitly represents uncertainty through probability. Probability lets us describe outcomes and make decisions when exact trajectory knowledge is unavailable.

### Chapter keynote

> The system may be stable. Your simulator may be stable. Your policy may look stable. Now check what happens when all three meet the workload.

### Selected source reading

The following project source was consulted for the chapter's foundational terminology and organization. References use printed pagination. Worked derivations, examples, experiments and exercises in this manuscript are independently developed teaching material.

- Sandip Banerjee, *Mathematical Modeling: Models, Analysis and Applications*, 2nd edition (2022). Chapter 2, §§2.5–2.6, pp. 75–82 (discrete bifurcations and chaos); Chapter 3, §§3.2–3.4, pp. 125–132 (equilibria, linearization, Lyapunov methods and phase-plane classification); §§3.6.1 and 3.6.2.5, pp. 167–169, 175–176 (one-dimensional bifurcations and Hopf bifurcation).
- For prerequisite material, revisit Volume I Chapters 8, 12, 13, 15 and 16. Chapter 8 provides the eigenvalues, eigenvectors and singular values needed for modal and transient analysis; Chapters 12–13 provide the differentiability, norms and convergence arguments behind the stability tests; Chapters 15–16 define the maps and continuous flows being analyzed.

Suggested further reading in the project sources: Banerjee, §2.4.5–2.4.6 (period-two dynamics), §3.8 (continuous chaos); Stefan Heinz, *Mathematical Modeling*, §§9.4–9.5 (pendulum dynamics and Lorenz systems). These are recommended follow-up sections, distinct from the passages used as source anchors for the draft.

---
