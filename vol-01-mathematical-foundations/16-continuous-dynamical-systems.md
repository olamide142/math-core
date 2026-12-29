# Chapter 16 — Continuous Dynamical Systems

> A differential equation does not tell us the future directly. It tells us how the present generates the future, one infinitesimal change at a time.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Formulate ordinary differential equations (ODEs) from physical balances and rate laws.
- Distinguish continuous-time trajectories, initial-value problems and boundary-value problems.
- Establish local existence and uniqueness under appropriate continuity and Lipschitz assumptions.
- Solve separable, first-order linear and second-order linear differential equations.
- Convert higher-order equations to first-order vector state-space models.
- Derive homogeneous and forced solutions using matrix exponentials.
- Interpret phase lines, phase portraits and local linearizations without confusing local and global behavior.
- Relate continuous-time models to sampled systems and numerical discretizations.
- Implement Euler, Heun and classical fourth-order Runge–Kutta methods and assess their convergence and stability.
- Introduce partial differential equations (PDEs) through diffusion, heat conduction and transport.
- Develop and verify simplified models of computing-device temperature and energy storage.

**Prerequisites:** Chapters 5–8 (vector spaces, linear systems and eigenvalues), Chapters 9–13 (analysis, differential and integral calculus, approximation and convergence), Chapter 14 (model formulation), Chapter 15 (discrete dynamical systems).

**Scope:** This chapter introduces deterministic continuous-time models. Detailed equilibrium classification, nonlinear stability, Lyapunov functions and bifurcations belong to Chapter 17. Advanced ODE/PDE solution theory, stochastic differential equations, optimal control and high-performance numerical solvers receive further treatment later. All device and energy examples are synthetic teaching models, not equipment specifications or operating recommendations.

---

## 16.1 Why continuous dynamical systems exist

Suppose an accelerator is executing inference requests. At the moment it starts, its temperature may be close to the ambient temperature. As power is consumed, the device warms. Heat is simultaneously transferred to the surroundings.

We might take a temperature reading every second and represent the measurements by a sequence $T_0,T_1,T_2,\ldots$. That is a discrete observation of a physical process, but it does not mean the temperature itself changes only once per second.

A continuous model could express the instantaneous thermal balance as

$$
C\frac{dT}{dt}=P(t)-k(T(t)-T_a),
$$

where:

- $T(t)$ is the device temperature in kelvins.
- $P(t)$ is the heating power in watts.
- $T_a$ is the ambient temperature.
- $C$ is effective thermal capacitance in joules per kelvin.
- $k$ is effective heat-transfer conductance in watts per kelvin.

The derivative $dT/dt$ describes the rate of temperature change. Its value depends on the present state and supplied power. It is not generally a fixed constant.

If $P$ is constant and $T$ is initially below the temperature at which input and heat loss balance, the device warms. As temperature increases, heat loss also increases. The rate of warming falls. The differential equation captures this mechanism without prescribing the full temperature curve beforehand.

### 16.1.1 From a state transition to a rate law

Chapter 15 studied

$$
x_{k+1}=F_k(x_k,u_k,w_k).
$$

The map determines the next state in one discrete step. A continuous-time counterpart is

$$
\boxed{\frac{dx(t)}{dt}=f(x(t),u(t),t;\theta).}
$$

Here $x(t)\in\mathbb R^n$ is the state, $u(t)$ the supplied or controlled input, $t$ time, and $\theta$ model parameters.

The right-hand side is a **vector field** or rate law. Its units must agree with the state components per unit time. It tells us the direction and speed of motion through state space.

One should distinguish:

| Concept | Discrete time | Continuous time |
|---|---|---|
| Time variable | Integer $k$ | Real $t$ |
| Evolution | Next-state map | Instantaneous rate |
| State equation | $x_{k+1}=F(x_k)$ | $\dot x=f(x)$ |
| Equilibrium condition | $F(x^*)=x^*$ | $f(x^*)=0$ |
| Typical solution | Orbit of repeated map | Continuous trajectory |
| Linear autonomous solution | $A^kx_0$ | $e^{At}x_0$ |

The same state can be modelled in either viewpoint depending on the resolution and mechanisms involved. A processor register is naturally updated at clock edges; the temperature of its package is often modelled as continuous. An inference scheduler may make discrete decisions that affect continuously evolving thermal state. Such a combined model is hybrid.

### 16.1.2 Why derivatives, rather than just curves?

One could directly propose a temperature function $T(t)=a+bt+ct^2$. But fitting a polynomial does not necessarily explain why the temperature changes or how it responds to a different power input.

A differential equation specifies mechanisms through local relationships. The resulting trajectory depends on initial conditions, parameter values and the inputs chosen over time.

This difference matters for decision-making. We may want to simulate multiple power schedules, determine whether a limit is exceeded or design a feedback policy. A rate law makes those counterfactual calculations possible within the model's assumptions.

---

## 16.2 Ordinary differential equations: vocabulary and formulation

### 16.2.1 What is an ODE?

An ordinary differential equation relates a function of one independent variable to one or more of its ordinary derivatives.

Examples include

$$
\dot x=-kx,
$$

$$
\ddot x+2\dot x+5x=0,
$$

and

$$
\dot x=t+x^2.
$$

The dot notation denotes differentiation with respect to time. Thus $\dot x=dx/dt$ and $\ddot x=d^2x/dt^2$.

A solution is a function with sufficient derivatives that satisfies the equation throughout an interval. It is not merely a value substituted at one point.

For instance, $x(t)=3e^{-2t}$ solves $\dot x=-2x$ because $\dot x=-6e^{-2t}=-2x$. It also satisfies $x(0)=3$.

### 16.2.2 Order and initial data

The order of a differential equation is the highest derivative appearing.

A first-order explicit equation $\dot x=f(t,x)$ typically requires an initial value $x(t_0)=x_0$ for a unique local solution under suitable regularity.

A second-order equation $\ddot x=f(t,x,\dot x)$ generally requires both $x(t_0)$ and $\dot x(t_0)$. The need for more initial data reflects the additional state: position alone does not determine the future acceleration and trajectory of a moving object if velocity is also relevant.

An order-$m$ equation in explicit form can often be converted to $m$ coupled first-order equations.

### 16.2.3 Linear versus nonlinear

A scalar linear differential equation of order $m$ has the form

$$
a_m(t)x^{(m)}+\cdots+a_1(t)\dot x+a_0(t)x=g(t),
$$

where the coefficients depend only on the independent variable, and the leading coefficient is nonzero on the interval under consideration.

The unknown function and its derivatives appear to the first power and are not multiplied together. For example,

$$
\dot x+t x=\sin t
$$

is linear, while $\dot x+x^2=\sin t$ and $\ddot x+x\dot x=0$ are nonlinear.

A linear equation is homogeneous when $g(t)=0$, nonhomogeneous otherwise. The homogeneous solution space is closed under linear combination. A nonhomogeneous equation's solutions generally form an affine family.

### 16.2.4 Autonomous versus nonautonomous equations

An autonomous system has no explicit time dependence:

$$
\dot x=f(x).
$$

Its direction field does not change with the clock time. An equation such as $\dot x=-kx+\sin t$ is nonautonomous.

A controlled system $\dot x=f(x,u,t)$ becomes an explicitly time-dependent model once a given input trajectory $u(t)$ is substituted. Under time-independent state feedback $u=\pi(x)$, the resulting system may instead be autonomous.

A nonautonomous system can formally be augmented with a clock variable $\dot s=1$ and $s(t_0)=t_0$, producing an autonomous equation on an enlarged space. The dynamics of that clock coordinate must be interpreted correctly; it is not a physical stabilizing state.

### 16.2.5 Ordinary versus partial differential equations

An ODE has one independent variable, although its state may contain many dependent components. A PDE involves partial derivatives with respect to multiple independent variables, such as time and one or more spatial coordinates.

For a lumped thermal model, $T(t)$ is a single temperature. For a device with spatial gradients, temperature may be $T(x,y,z,t)$. The latter requires a field equation and spatial boundary conditions. A vector-valued ODE obtained by spatial discretization is a finite approximation to that field equation, not the same mathematical object.

---

## 16.3 From differential equations to integral equations

### 16.3.1 The accumulated-change form

Consider an initial-value problem (IVP)

$$
\dot x(t)=f(t,x(t)),\qquad x(t_0)=x_0.
$$

Integrate from $t_0$ to $t$:

$$
\boxed{
x(t)=x_0+\int_{t_0}^{t} f(s,x(s))\,ds.
}
$$

If the integrand is continuous and the equation holds, the fundamental theorem of calculus shows that the integral formula is equivalent to the differential equation and initial condition.

The integral is implicit in the unknown function: $x(s)$ appears inside the integrand. That is why solving a general ODE is not simply a matter of finding an antiderivative of a known function.

For vector states the integral is evaluated componentwise.

### 16.3.2 A balance-law example

A reservoir has storage $E(t)$, net input rate $p(t)$ and proportional leakage $kE(t)$. Its model is

$$
\dot E=p(t)-kE,\qquad E(0)=E_0.
$$

The equivalent balance is

$$
E(t)-E_0=\int_0^t p(s)\,ds-k\int_0^t E(s)\,ds.
$$

The second term accounts for leakage accumulated over the trajectory. Approximating it by $kE_0t$ is only reasonable under an additional assumption that $E(s)$ changes little during the interval.

This is the bridge between Chapter 14's conservation equations and continuous dynamics.

### 16.3.3 A trajectory is not an algebraic root

If $f(t,x)=0$, the state has zero instantaneous rate at that point. Solving $f(x)=0$ identifies possible constant equilibria for autonomous systems. It does not usually determine the complete solution satisfying an arbitrary initial condition.

For $\dot x=-2x+6$, the equilibrium is $x^*=3$. With $x(0)=0$, the actual trajectory is $3(1-e^{-2t})$, not identically 3.

A root-finding method can be useful for an equilibrium problem. A time integrator is needed to calculate general transients.

---

## 16.4 Existence, uniqueness and continuous dependence

Before solving an ODE, ask whether the model actually determines a solution.

### 16.4.1 Local existence and uniqueness

**Picard–Lindelöf theorem (local form).** Suppose $f(t,x)$ is continuous on a neighborhood of $(t_0,x_0)$ and locally Lipschitz in the state variable uniformly for nearby times. Then the initial-value problem $\dot x=f(t,x)$, $x(t_0)=x_0$ has a unique solution on a sufficiently short interval about $t_0$.

A Lipschitz condition is

$$
\|f(t,x)-f(t,y)\|\le L\|x-y\|
$$

for nearby states $x,y$ and times $t$. A continuous state Jacobian supplies such a local bound on a sufficiently small convex compact neighborhood.

Continuity alone is enough for existence in a classical finite-dimensional local existence theorem (Peano), but it does not guarantee uniqueness.

### 16.4.2 Picard iteration and the contraction argument

Take a rectangular neighborhood $t\in[t_0,t_0+h_0]$, $\|x-x_0\|\le R$ contained in the domain. Assume $\|f(t,x)\|\le M$ and its state Lipschitz constant there is $L$.

Choose $h>0$ small enough that $h\le h_0$, $Mh\le R$ and $Lh<1$. Consider the closed set of continuous functions on $[t_0,t_0+h]$ with $\sup_t\|v(t)-x_0\|\le R$. It is complete in the uniform norm by Chapter 13.

Define an operator

$$
(\mathcal T v)(t)=x_0+\int_{t_0}^{t}f(s,v(s))\,ds.
$$

The bound on $f$ ensures

$$
\|(\mathcal T v)(t)-x_0\|\le Mh\le R,
$$

so the operator maps the set into itself. Also,

$$
\|\mathcal T v-\mathcal T w\|_\infty
\le Lh\|v-w\|_\infty.
$$

Since $Lh<1$, Banach's theorem supplies a unique fixed point of $\mathcal T$. That fixed point satisfies the integral equation, hence the ODE. Any local solution starting at $x_0$ stays in the rectangle for a sufficiently short time by continuity, giving local uniqueness.

This is a direct connection between the abstract convergence theorem in Chapter 13 and existence of dynamical trajectories.

### 16.4.3 Worked Picard iteration

For

$$
\dot x=x,\qquad x(0)=1,
$$

begin with $x^{(0)}(t)=1$. Successive approximations are

$$
x^{(1)}(t)=1+\int_0^t1\,ds=1+t,
$$

$$
x^{(2)}(t)=1+\int_0^t(1+s)\,ds=1+t+\frac{t^2}{2!},
$$

and by induction

$$
x^{(m)}(t)=\sum_{j=0}^m\frac{t^j}{j!}.
$$

The limit is $e^t$; the exponential series converges uniformly on bounded time intervals. Picard iteration has constructed the exact solution as the limit of simpler functions.

For general nonlinear equations one rarely gets such a convenient analytic expression, but the fixed-point perspective remains valuable.

### 16.4.4 Nonuniqueness: when the hypothesis fails

Consider

$$
\dot x=\sqrt{x},\qquad x(0)=0,\qquad x\ge0.
$$

The constant solution $x(t)=0$ satisfies the equation. For any $a\ge0$, another solution on $t\ge0$ is

$$
x_a(t)=\begin{cases}
0,&0\le t\le a,\\
(t-a)^2/4,&t>a.
\end{cases}
$$

At $t=a$, both one-sided derivatives are zero, so the function is continuously differentiable and satisfies the equation. The model allows the state to remain at zero for an arbitrary duration before growing.

The rate law is continuous but not Lipschitz near zero: $\sqrt{x}/x=1/\sqrt{x}$ is unbounded as $x\downarrow0$. Thus the uniqueness theorem does not apply.

A deterministic equation should ideally select one trajectory from specified data. A nonunique model may need additional physical information or a selection principle rather than simply a more precise solver.

### 16.4.5 Finite-time blow-up

A smooth vector field need not produce trajectories existing for all time. For

$$
\dot x=x^2,\quad x(0)=1,
$$

separation gives

$$
x(t)=\frac1{1-t}.
$$

The solution tends to infinity as $t\uparrow1$. The initial-value problem has a unique local solution, but it cannot be continued as a finite real-valued trajectory through time 1.

A globally Lipschitz rate law in $x$ with suitable continuity in time on every finite time interval supports global-in-time existence on those intervals. Local Lipschitz continuity alone does not.

In modelling, finite-time blow-up may indicate a genuine mathematical mechanism or the breakdown of a simplified model outside its intended operating range.

### 16.4.6 Dependence on initial conditions

Assume $f$ is Lipschitz in $x$ with constant $L$ on a region containing solutions $x(t)$ and $y(t)$ over $[0,T]$. Subtract the integral equations:

$$
\|x(t)-y(t)\|\le\|x(0)-y(0)\|+
L\int_0^t\|x(s)-y(s)\|\,ds.
$$

The integral form of Grönwall's inequality implies

$$
\boxed{\|x(t)-y(t)\|\le e^{Lt}\|x(0)-y(0)\|.}
$$

To understand the bound, let $g(t)=d_0+L\int_0^t\|x(s)-y(s)\|ds$. The distance is at most $g(t)$, so $g'(t)\le Lg(t)$ and $(e^{-Lt}g(t))'\le0$. Hence $g(t)\le d_0e^{Lt}$.

This gives continuous dependence over finite intervals. It is an upper bound, not necessarily the actual amplification, and does not establish long-term stability. A decaying system may have a positive Lipschitz constant because the absolute derivative ignores its sign.

---

## 16.5 Separable differential equations

A first-order equation is separable when

$$
\dot x=g(t)h(x).
$$

On a region where $h(x)\ne0$, rearrange

$$
\frac{dx}{h(x)}=g(t)\,dt.
$$

More formally, let $H'(x)=1/h(x)$. The chain rule gives $(H(x(t)))'=g(t)$, and integration yields

$$
H(x(t))-H(x_0)=\int_{t_0}^t g(s)\,ds.
$$

This derivation shows why separation is valid; the notation does not require treating differentials as ordinary numbers.

### 16.5.1 Exponential decay

For $\dot x=-kx$, $k>0$, with $x_0>0$,

$$
\frac{dx}{x}=-k\,dt,
\qquad
\ln x(t)-\ln x_0=-kt,
$$

and

$$
x(t)=x_0e^{-kt}.
$$

For negative $x_0$, use $\ln|x|$ and recover the sign from the initial condition. The equilibrium $x_0=0$ was excluded by division and must be included separately.

The half-life is $\ln2/k$: the time needed to reduce positive initial magnitude by a factor of two.

### 16.5.2 A nonlinear decay law

Consider

$$
\dot x=-a x^2,\qquad a>0,\quad x(0)=x_0>0.
$$

Separating,

$$
\int_{x_0}^{x(t)}x^{-2}\,dx=-at.
$$

This gives $-1/x(t)+1/x_0=-at$ and

$$
x(t)=\frac{x_0}{1+ax_0t}.
$$

Unlike exponential decay, the trajectory decays algebraically. Its half-life is $1/(ax_0)$, depending on the initial magnitude.

The two models $\dot x=-kx$ and $\dot x=-ax^2$ may both represent dissipation, yet predict very different long-time behavior. Selecting the rate law is a modelling decision requiring evidence.

### 16.5.3 Logistic growth revisited

For

$$
\dot N=rN(1-N/K),\qquad 0<N_0<K,
$$

divide by $N(1-N/K)$ and use partial fractions:

$$
\frac1{N(1-N/K)}=\frac1N+\frac1{K-N}.
$$

Integration yields

$$
\ln\frac{N}{K-N}=rt+\ln\frac{N_0}{K-N_0}.
$$

Solving,

$$
N(t)=\frac{K}{1+(K/N_0-1)e^{-rt}}.
$$

The equilibrium states $N=0,K$ are separate constant solutions. The formula for $N_0>0$ also works for $N_0>K$ on forward time, and such trajectories decrease toward $K$.

For $0<N_0<K$, the trajectory increases smoothly toward $K$ without oscillation or overshoot. This contrasts sharply with the discrete logistic map in Chapter 15.

### 16.5.4 When an implicit solution is enough

An integration result may take the form

$$
H(x)=G(t)+C
$$

where $H$ has no elementary inverse. Such an implicit relationship can still be a useful exact solution on a branch where $H$ is invertible. Numerical root-finding can evaluate $x$ at selected times.

One must check the domain, possible equilibrium solutions lost during division, and whether the implicit relation selects a unique branch through the initial condition.

---

## 16.6 First-order linear differential equations

A first-order scalar linear equation has the form

$$
\dot{x}+a(t)x=b(t).
$$

The unknown appears only to the first power, and its derivative is not multiplied by the unknown. The coefficients can still depend on time.

### 16.6.1 The integrating factor

Suppose we could find a function $\mu(t)$ satisfying $\dot{\mu}=a\mu$. Multiplying the equation by $\mu$ gives

$$
\mu\dot{x}+\dot{\mu}x=\mu b.
$$

The left-hand side is precisely the product rule:

$$
\frac{d}{dt}(\mu x)=\mu b.
$$

Choose $\mu(t)=\exp(\int_{t_0}^{t}a(s)\,ds)$, which satisfies $\mu(t_0)=1$. Integration now produces

$$
x(t)=\frac{x_0+\int_{t_0}^{t}\mu(s)b(s)\,ds}{\mu(t)}.
$$

This is not a formula to memorize without understanding: multiplying by the integrating factor turns two terms into one derivative that can be integrated.

### 16.6.2 Constant coefficients and forced response

For $\dot x=-kx+b$ with $k>0$ and constant $b$, the solution is

$$
x(t)=\frac{b}{k}+\left(x_0-\frac{b}{k}\right)e^{-k(t-t_0)}.
$$

The first term is the equilibrium, and the second is a transient. Their sum describes the entire trajectory. If $k$ has units of inverse seconds, then $1/k$ is the time constant in seconds. After one time constant, approximately 36.8% of the initial deviation remains.

For example, if $\dot x=-2x+6$ and $x(0)=1$, then

$$
x(t)=3-2e^{-2t}.
$$

At $t=0.5$, $x\approx2.2642$. Differentiation gives $\dot x=4e^{-2t}$, which equals $-2(3-2e^{-2t})+6$. Checking both the initial condition and the equation is a simple verification technique.

If $k=0$, we must not divide by $k$: the solution is $x_0+b(t-t_0)$. If $b=b(t)$, the same integrating-factor calculation gives

$$
x(t)=e^{-k(t-t_0)}x_0+\int_{t_0}^{t}e^{-k(t-s)}b(s)\,ds.
$$

The integral has a useful interpretation: every past input contributes to the present state, but its influence decays with age when $k>0$.

### 16.6.3 Worked example: cooling a device

Suppose an unpowered device has temperature $T=350$ K in ambient air at $T_a=300$ K. Its lumped cooling model is

$$
\dot T=-0.02(T-300).
$$

The temperature difference $\theta=T-300$ satisfies $\dot\theta=-0.02\theta$. Thus $T(t)=300+50e^{-0.02t}$, with time in seconds. To reach 310 K,

$$
10=50e^{-0.02t}
\quad\Rightarrow\quad
t=\frac{\log 5}{0.02}\approx80.47\text{ s}.
$$

The model approaches ambient temperature asymptotically. It does not reach exactly 300 K in finite time. This prediction is about the idealized differential equation, not thermometer resolution or actual thermal fluctuations.

---

## 16.7 Second-order differential equations

Second-order equations naturally arise when the rate of change of a quantity is itself a state. Position changes with velocity; velocity changes with acceleration. Eliminating velocity gives a second-order equation for position.

Consider the homogeneous constant-coefficient equation

$$
a\ddot y+b\dot y+cy=0,\qquad a\ne0.
$$

Try $y=e^{rt}$. Differentiating twice and substituting gives

$$
(ar^2+br+c)e^{rt}=0.
$$

Since the exponential never vanishes, the characteristic equation is $ar^2+br+c=0$.

| Roots | General real solution |
|---|---|
| Distinct real roots $r_1,r_2$ | $C_1 e^{r_1t}+C_2 e^{r_2t}$ |
| Repeated real root $r$ | $(C_1+C_2t)e^{rt}$ |
| Complex roots $\alpha\pm i\beta$ | $e^{\alpha t}(C_1\cos\beta t+C_2\sin\beta t)$ |

Why is the repeated-root solution different? Two copies of $e^{rt}$ are linearly dependent. Substituting $te^{rt}$ directly into the ODE shows that it supplies the missing independent solution when the characteristic polynomial and its derivative both vanish at $r$.

### 16.7.1 Worked example: damping and oscillation

A mass attached to a spring with viscous damping satisfies

$$
m\ddot y+c\dot y+ky=F(t).
$$

Here $m$ is mass, $c$ is damping coefficient, $k$ is spring stiffness, and $F$ is an external force. Set $m=1$, $c=2$, $k=5$ in consistent SI units, and $F=0$. With $y(0)=1$ m and $\dot y(0)=0$ m/s, the characteristic roots are $-1\pm2i$, so

$$
y=e^{-t}(C_1\cos2t+C_2\sin2t).
$$

At zero, $C_1=1$. Differentiation at zero gives $\dot y(0)=-C_1+2C_2=0$, hence $C_2=1/2$. The trajectory is

$$
y(t)=e^{-t}(\cos2t+\tfrac12\sin2t).
$$

Its oscillations decay because the real parts of the roots are negative. At $t=\pi/2$, $y=-e^{-\pi/2}\approx-0.2079$ m. This distinguishes a damped oscillator from a monotone first-order relaxation.

### 16.7.2 Energy as a consistency check

For the unforced spring-mass system define mechanical energy

$$
\mathcal E=\tfrac12m\dot y^2+\tfrac12ky^2.
$$

Differentiating and applying the ODE yields

$$
\dot{\mathcal E}=\dot y(m\ddot y+ky)=-c\dot y^2.
$$

When $c\ge0$, energy cannot increase. When $c=0$, it is conserved. This is an extremely useful modeling and numerical diagnostic: a candidate solution that creates energy in a passive damped model has either a mathematical error or a numerical artifact. With forcing the energy balance becomes $\dot{\mathcal E}=F\dot y-c\dot y^2$.

### 16.7.3 Nonhomogeneous equations and resonance

A linear nonhomogeneous equation has a solution $y=y_h+y_p$: any particular solution $y_p$ plus a homogeneous solution $y_h$. This works because the differential operator is linear.

For $\ddot y+4y=8$, a constant particular solution is $y_p=2$. The rest is sinusoidal. For $\ddot y+4y=\cos 2t$, however, a trial $A\cos2t+B\sin2t$ fails: both terms are homogeneous solutions. Try $y_p=Ct\sin2t$, for which $\ddot y_p+4y_p=4C\cos2t$. Thus $C=1/4$.

An undamped oscillator driven at its natural frequency exhibits growing oscillation amplitude. This ideal resonance example is not a prediction of unlimited physical movement: real systems have damping, nonlinearities, actuator limits and material constraints. The equation is useful precisely because it identifies the mechanism behind the growth.

---

## 16.8 Boundary-value problems

An initial-value problem specifies the state at one starting time. A boundary-value problem (BVP) specifies conditions at different points of the independent variable. That variable may be time, but is often a spatial coordinate.

### 16.8.1 A small exact problem

Solve

$$
y''(z)=-2,\quad y(0)=0,\quad y(1)=0.
$$

Integrating twice gives $y(z)=-z^2+C_1z+C_2$. The left boundary forces $C_2=0$, and the right boundary forces $C_1=1$. Therefore $y=z(1-z)$.

This describes, after suitable scaling, a steady temperature profile in a uniformly heated rod with fixed-temperature ends. Its maximum is at $z=1/2$, not at a boundary.

Existence and uniqueness for IVPs do not automatically extend to BVPs. For $y''+\pi^2 y=0$, all functions $y=C\sin\pi z$ satisfy the two zero boundary conditions on $[0,1]$. There are infinitely many solutions. If the right boundary condition is instead $y(1)=1$ while $y(0)=0$, there is no solution: every such trajectory ends at zero.

### 16.8.2 Shooting

Let $s=y'(0)$ be unknown. Start an IVP at $(y(0),y'(0))=(0,s)$, integrate to $z=1$, and define a residual $R(s)=y(1;s)-0$. Find a root of $R$.

For the previous quadratic problem $R(s)=s-1$, so the root is $s=1$. In a nonlinear BVP, the map $R$ may have several roots, no roots, or sensitive dependence on the shooting slope. A numerical IVP solver does not resolve these issues simply by producing trajectories. Multiple shooting and direct discretization are alternatives for difficult problems.

### 16.8.3 Finite differences

Divide the interval into $N$ equal subintervals of width $h=1/N$. Let $y_i$ approximate $y(ih)$. Taylor expansion around $ih$ produces

$$
y''(ih)=\frac{y_{i-1}-2y_i+y_{i+1}}{h^2}+O(h^2)
$$

if the fourth derivative is bounded. The interior unknowns satisfy

$$
-y_{i-1}+2y_i-y_{i+1}=2h^2,\qquad i=1,\ldots,N-1.
$$

For $N=4$, the three-by-three system is

$$
\begin{bmatrix}2&-1&0\\-1&2&-1\\0&-1&2\end{bmatrix}
\begin{bmatrix}y_1\\y_2\\y_3\end{bmatrix}
=\frac18\begin{bmatrix}1\\1\\1\end{bmatrix}.
$$

Its solution is $(3/16,1/4,3/16)^T$. Here the finite-difference result is exact at the grid nodes because the exact solution is quadratic. This exceptional property should not be generalized to arbitrary BVPs. In general the discrete problem has approximation error and its own conditioning. Notice how a differential equation becomes a linear algebra problem.

---

## 16.9 Systems of ordinary differential equations

Many interesting systems require several state variables. We collect them into a vector and write

$$
\dot{\mathbf x}(t)=\mathbf f(\mathbf x(t),\mathbf u(t),t),\qquad
\mathbf x(t_0)=\mathbf x_0.
$$

An output equation $\mathbf y=g(\mathbf x,\mathbf u,t)$ describes what can be measured or reported. A state need not be directly measurable: it must contain sufficient information, together with future inputs, for the model to predict its subsequent evolution.

### 16.9.1 Converting higher-order equations

For the mass-spring system define $x_1=y$, $x_2=\dot y$. Then

$$
\begin{bmatrix}\dot x_1\\\dot x_2\end{bmatrix}
=\begin{bmatrix}0&1\\-k/m&-c/m\end{bmatrix}
\begin{bmatrix}x_1\\x_2\end{bmatrix}
+\begin{bmatrix}0\\1/m\end{bmatrix}F(t).
$$

The first row is a kinematic identity. The second is Newton's law divided by the mass. Two initial conditions are required: position and velocity. General higher-order ODEs can often be converted this way to first-order systems whenever the highest derivative can be isolated.

### 16.9.2 Deriving the matrix exponential

For $\dot{\mathbf x}=A\mathbf x$ with constant square matrix $A$, define

$$
e^{At}=I+At+\frac{A^2t^2}{2!}+\frac{A^3t^3}{3!}+\cdots.
$$

Using a submultiplicative matrix norm, the norm of this series is bounded by the scalar series for $e^{\|A\||t|}$, so it converges absolutely. Termwise differentiation, justified by uniform convergence on bounded time intervals, gives

$$
\frac{d}{dt}e^{At}=Ae^{At}=e^{At}A.
$$

At zero, the exponential is the identity. Hence

$$
\boxed{\mathbf x(t)=e^{A(t-t_0)}\mathbf x_0.}
$$

For the same matrix $A$, $e^{At}e^{As}=e^{A(t+s)}$, and $(e^{At})^{-1}=e^{-At}$. These follow from the power series or uniqueness of the matrix initial-value problem.

The exponential is not obtained by exponentiating individual entries. For example, the exponential of the zero matrix is $I$, not an all-ones matrix.

### 16.9.3 Eigenvectors and independent modes

If $A=V\Lambda V^{-1}$ is diagonalizable, then $A^j=V\Lambda^jV^{-1}$. Substituting this into the series gives

$$
e^{At}=V\operatorname{diag}(e^{\lambda_1t},\ldots,e^{\lambda_nt})V^{-1}.
$$

In modal coordinates $\mathbf z=V^{-1}\mathbf x$, each component evolves independently according to $\dot z_i=\lambda_i z_i$. Negative real parts lead to decaying modes; positive real parts lead to growing modes. A nonorthogonal eigenbasis can cause transient amplification even when every mode eventually decays.

For example, let

$$
A=\begin{bmatrix}-1&1\\0&-2\end{bmatrix},\qquad \mathbf x_0=(0,1)^T.
$$

The second equation gives $x_2=e^{-2t}$. The first satisfies $\dot x_1+x_1=e^{-2t}$. Integration gives $x_1=e^{-t}-e^{-2t}$. For arbitrary initial states the transition matrix is

$$
e^{At}=\begin{bmatrix}e^{-t}&e^{-t}-e^{-2t}\\0&e^{-2t}\end{bmatrix}.
$$

The first component initially rises, even though the eigenvalues are both negative. It reaches $1/4$ at $t=\log2$ and eventually decays. Coupling can create a transient peak not predicted by looking at one eigenvalue in isolation.

### 16.9.4 Repeated and defective eigenvalues

A matrix need not have enough eigenvectors to diagonalize it. For the Jordan block $A=\begin{bmatrix}-1&1\\0&-1\end{bmatrix}$, write $A=-I+N$, where $N^2=0$. Because $-I$ and $N$ commute,

$$
e^{At}=e^{-t}(I+tN)
=e^{-t}\begin{bmatrix}1&t\\0&1\end{bmatrix}.
$$

The polynomial factor resembles the repeated-root solution of a second-order ODE. A repeated eigenvalue by itself does not imply defectiveness; for example, $-I$ is diagonalizable.

A rotation matrix generator $A=\begin{bmatrix}0&-\omega\\\omega&0\end{bmatrix}$ satisfies $A^2=-\omega^2 I$. Separating even and odd powers yields

$$
e^{At}=\begin{bmatrix}\cos\omega t&-\sin\omega t\\\sin\omega t&\cos\omega t\end{bmatrix}.
$$

An initially unit-length state rotates without changing length. Complex eigenvalues thus correspond to oscillatory real motion when paired as conjugates.

For general numerical matrix exponentials, one should prefer tested library implementations rather than computing a poorly scaled Taylor series or explicitly diagonalizing an ill-conditioned eigenvector matrix. Volume VI will revisit algorithms and error control.

---

## 16.10 Forced systems, inputs and state transitions

The linear time-invariant (LTI) state-space model is

$$
\dot x=Ax+Bu,\qquad y=Cx+Du.
$$

Here $A$ is $n\times n$, $B$ is $n\times m$, $C$ is $p\times n$, and $D$ is $p\times m$; the state, input and output have dimensions $n$, $m$ and $p$ respectively.

Multiply the state equation by $e^{-At}$ and differentiate the product. The terms involving $Ax$ cancel. Integrating gives the variation-of-constants formula:

$$
x(t)=e^{A(t-t_0)}x_0+\int_{t_0}^t e^{A(t-s)}Bu(s)\,ds.
$$

The first term is the free response to the initial state. The integral is the accumulated effect of the input. Linearity means that these contributions can be superposed. Nonlinear dynamics generally do not have this property.

For constant $u=\bar u$, an equilibrium $\bar x$ solves $A\bar x+B\bar u=0$. If $A$ is invertible, $\bar x=-A^{-1}B\bar u$ (in computational work solve the linear system rather than explicitly forming an inverse). If $A$ is singular, equilibrium may not exist or may not be unique.

### 16.10.1 Exact sampling under zero-order hold

Suppose a digital controller observes a plant every $h$ seconds and holds its command $u_k$ constant between samples. The exact sampled dynamics for an LTI plant are

$$
x_{k+1}=A_dx_k+B_du_k,\quad
A_d=e^{Ah},\quad B_d=\int_0^h e^{As}B\,ds.
$$

This is a direct bridge back to Chapter 15. If $A$ is invertible, $B_d=A^{-1}(e^{Ah}-I)B$. The integral form remains valid for singular $A$; for example, $A=0$ gives $A_d=I$, $B_d=hB$. An augmented matrix exponential can compute both blocks without requiring invertibility:

$$
\exp\left(h\begin{bmatrix}A&B\\0&0\end{bmatrix}\right)
=\begin{bmatrix}A_d&B_d\\0&I\end{bmatrix}.
$$

The lower blocks follow from the fact that the appended input state has zero derivative. Expand the exponential in powers to see that the upper-right block is exactly the integral.

For $\dot x=-2x+u$, with $x_0=1$, $u=6$, $h=0.1$, the exact next state is

$$
x_1=e^{-0.2}x_0+\frac{1-e^{-0.2}}2u
=3-2e^{-0.2}\approx1.36254.
$$

Euler instead gives $1+0.1(-2+6)=1.4$. The two maps share a first-order expansion but are not identical.

### 16.10.2 Time-varying systems

For $\dot x=A(t)x$, define the transition matrix $\Phi(t,s)$ by

$$
\partial_t\Phi(t,s)=A(t)\Phi(t,s),\qquad \Phi(s,s)=I.
$$

Then the forced response is $x(t)=\Phi(t,t_0)x_0+\int_{t_0}^t\Phi(t,s)B(s)u(s)\,ds$. Generally $\Phi(t,s)\ne\exp(\int_s^t A(r)\,dr)$: matrices at different times may not commute. The scalar case is simpler because scalar products commute.

Think of an inference system whose local linearization changes between workload regimes: the order in which different dynamics act can matter. Averaging matrices may lose information about the ordering of regimes.

### 16.10.3 Commands, policies and feedback

An input can be a predetermined function of time (open loop), or a policy $u=\pi(x,t)$ (feedback). The latter changes the vector field to $\dot x=f(x,\pi(x,t),t)$. The distinction matters: a plant and a policy form one closed-loop dynamical system.

For $ \dot x=-x+u$ and feedback $u=-kx$, the closed loop obeys $\dot x=-(1+k)x$. Its decay rate now depends on the policy. This simple example does not establish that larger gains are always desirable: actuators saturate, measurements are noisy, and delay can change the dynamics. Later volumes will study policy design as a decision problem.

---
## 16.11 Phase lines, phase portraits and geometric intuition

A closed-form solution is valuable, but dynamics can be understood geometrically even when it is unavailable. In an autonomous equation, time does not appear explicitly in the vector field. Thus $\dot x=f(x)$ assigns a velocity to each state.

### 16.11.1 Scalar phase lines

Consider the normalized population equation $\dot x=x(1-x)$. The zeros of the vector field are 0 and 1. Its signs are:

| Region | Sign of $f(x)$ | Direction |
|---|---|---|
| $x<0$ | Negative | Left |
| $0<x<1$ | Positive | Right |
| $x>1$ | Negative | Left |

The state moves toward 1 from either side nearby. It moves away from 0 on both sides nearby. In the intended population model, negative values are not physically meaningful; the mathematical extension is not a reason to interpret them as negative populations.

A phase line summarizes these conclusions without calculating a single trajectory. Under uniqueness, scalar trajectories cannot cross an equilibrium: after meeting it, their future would have to match the constant equilibrium solution.

### 16.11.2 A planar vector field

Consider the dimensionless model

$$
\dot x=1-x-y,\qquad \dot y=x-2y.
$$

The $x$-nullcline, where $\dot x=0$, is $y=1-x$. The $y$-nullcline is $y=x/2$. Their intersection is $(2/3,1/3)$ and is the equilibrium.

Evaluate the vector field at a few points:

| Point $(x,y)$ | Velocity $(\dot x,\dot y)$ |
|---|---|
| $(0,0)$ | $(1,0)$ |
| $(1,0)$ | $(0,1)$ |
| $(0,1)$ | $(0,-2)$ |
| $(1,1)$ | $(-1,-1)$ |

A nullcline does not mean that the entire state stops: on the $x$-nullcline only the horizontal component is instantaneously zero. In a phase portrait, draw those lines, evaluate arrows in each region and integrate selected trajectories. The time coordinate is implicit in the direction of arrows along each trajectory.

For the undamped oscillator $\dot x=v$, $\dot v=-\omega^2 x$, the conserved quantity $v^2+\omega^2x^2$ means phase trajectories lie on ellipses. Damping instead causes energy to decrease. These two pictures distinguish periodic motion from a decaying spiral.

### 16.11.3 Linearization

For differentiable $f:\mathbb R^n\to\mathbb R^n$ and equilibrium $\bar x$, let $\delta=x-\bar x$. Taylor's theorem gives

$$
\dot\delta=f(\bar x+\delta)=J_f(\bar x)\delta+r(\delta),
\qquad
\frac{\|r(\delta)\|}{\|\delta\|}\to0.
$$

The Jacobian $J_f$ is a local linear approximation, not necessarily the global model. For instance, $\dot x=-x+x^3$ has derivative $-1$ at zero, so small perturbations decay. Far away, for $x>1$, the derivative of the state is positive and the behavior is entirely different.

A zero eigenvalue can make linearization inconclusive. The equations $\dot x=-x^3$ and $\dot x=x^3$ share the same linearization at zero but have opposite local behavior. The next chapter will give systematic stability definitions, linearization theorems, Lyapunov analysis, bifurcations and nonlinear examples.

### 16.11.4 Invariance and physically valid states

A set is positively invariant if every trajectory starting inside remains inside for future times on its interval of existence. For scalar Lipschitz dynamics, an interval $[a,b]$ is invariant if $f(a)\ge0$ and $f(b)\le0$. With suitable regularity, the boundary vector field prevents escape.

Examples include nonnegative concentrations and normalized fractions in $[0,1]$. But introducing a min or max inside a model does not automatically enforce invariance: the vector field at the actual boundary must be analyzed, and the numerical method must also preserve the region or control violations.

---

## 16.12 Solving ordinary differential equations numerically

Most practical nonlinear differential equations do not admit accessible closed-form solutions. Numerical integration approximates the trajectory at selected times, often much more cheaply than symbolic manipulation.

Let $t_n=t_0+nh$, and let $x_n$ approximate $x(t_n)$. A one-step method uses $t_n,x_n,h$ and evaluations of $f$ to compute $x_{n+1}$.

### 16.12.1 Euler's method

By Taylor expansion,

$$
x(t_n+h)=x(t_n)+h\dot x(t_n)+O(h^2)
=x(t_n)+hf(t_n,x(t_n))+O(h^2).
$$

Dropping the remainder gives explicit Euler:

$$
\boxed{x_{n+1}=x_n+hf(t_n,x_n).}
$$

For $\dot x=-2x$, $x_0=1$ and $h=0.1$, the approximations are $1,0.8,0.64,0.512,\ldots$; the exact solution at $0.3$ is $e^{-0.6}\approx0.5488$. The difference accumulates with repeated steps.

Euler is first-order globally, despite the one-step defect being second order. To see why, suppose $f$ is Lipschitz with constant $L$, and the true solution has bounded second derivative. If $e_n=\|x(t_n)-x_n\|$, subtraction of the exact-step and Euler equations gives

$$
e_{n+1}\le(1+hL)e_n+Ch^2.
$$

Starting with $e_0=0$, the geometric sum yields

$$
e_n\le Ch^2\sum_{j=0}^{n-1}(1+hL)^j
\le \frac{Ch}{L}(e^{L(t_n-t_0)}-1)
$$

for $L>0$, with limiting bound $Ch(t_n-t_0)$ if $L=0$. On a fixed bounded interval and under these assumptions, the global error is $O(h)$. Taking roughly twice as many steps can reduce the asymptotic error by approximately half. This is a precise example of the convergence vocabulary from Chapter 13.

### 16.12.2 Heun's method

Euler treats the derivative as constant over a step. Heun's method estimates both its initial and final values:

$$
k_1=f(t_n,x_n),\qquad
k_2=f(t_n+h,x_n+hk_1),
$$

$$
x_{n+1}=x_n+\frac h2(k_1+k_2).
$$

The predicted endpoint is used only to estimate the second slope. For $\dot x=-2x$, $x_n=1$, $h=0.1$, the two slopes are $-2,-1.6$, producing $x_{n+1}=0.82$, closer to $e^{-0.2}\approx0.81873$ than Euler's $0.8$.

The Taylor expansion of $k_2$ is

$$
k_2=f+h(f_t+J_f f)+O(h^2),
$$

where $f_t$ is the partial derivative with respect to time and $J_f$ the state Jacobian. Substituting shows why the second-order term of the true solution is retained. Under sufficient smoothness, Heun has one-step defect $O(h^3)$ and global error $O(h^2)$.

### 16.12.3 Classical fourth-order Runge–Kutta

The classical RK4 method evaluates four slopes:

$$
\begin{aligned}
k_1&=f(t_n,x_n),\\
k_2&=f(t_n+h/2,x_n+hk_1/2),\\
k_3&=f(t_n+h/2,x_n+hk_2/2),\\
k_4&=f(t_n+h,x_n+hk_3),\\
x_{n+1}&=x_n+\frac h6(k_1+2k_2+2k_3+k_4).
\end{aligned}
$$

The weights and intermediate states are chosen to match the Taylor expansion through fourth order for sufficiently smooth ODEs. Each $k_i$ above is a derivative, not an increment: multiply by $h$ only where indicated.

For $\dot x=-2x$, $x_n=1$, $h=0.1$:

| Stage | Evaluation state | Slope |
|---|---:|---:|
| 1 | 1 | -2 |
| 2 | 0.9 | -1.8 |
| 3 | 0.91 | -1.82 |
| 4 | 0.818 | -1.636 |

The weighted update is $x_{n+1}=0.8187333333$, differing from the exact value by about $2.58\times10^{-6}$. RK4's global error is normally $O(h^4)$ on a fixed interval for sufficiently smooth problems, at four vector-field evaluations per step.

### 16.12.4 Accuracy versus numerical stability

Consider $\dot x=\lambda x$ with real $\lambda<0$. The exact trajectory always decays in magnitude. Euler produces $x_{n+1}=(1+h\lambda)x_n$. It decays only when $|1+h\lambda|<1$, or $0<h<-2/\lambda$.

Take $\lambda=-100$. With $h=0.03$, Euler multiplies by $-2$, causing alternating growth despite the exact decay. Increasing the order of an explicit method does not remove its finite stability region.

Backward Euler uses

$$
x_{n+1}=x_n+hf(t_{n+1},x_{n+1}).
$$

For the test equation the amplification factor is $1/(1-h\lambda)$, with magnitude below one for all $h>0$ if $\lambda<0$. At $h=0.03$ it is $1/4$. This does not mean the step is accurate: $e^{-3}\approx0.0498$ is much smaller than $0.25$. Stability and accuracy must be assessed separately.

In a general nonlinear system, backward Euler requires solving a nonlinear equation at each step. The additional cost can be worthwhile for stiff systems, where some rapidly decaying modes force explicit methods to use extremely small steps despite the quantities of interest changing slowly. Large thermal networks, chemical systems and discretized diffusion can exhibit stiffness.

### 16.12.5 Selecting steps and controlling error

With a method of order $p$, compute one step of size $h$ and two steps of size $h/2$. Under smoothness and in the asymptotic regime, their difference estimates the leading local discretization error. For the more accurate two-half-step result, a common error magnitude estimate is

$$
\frac{\|x_{h/2,h/2}-x_h\|}{2^p-1}.
$$

The next step can be adjusted according to a safety factor times $(\mathrm{tol}/\mathrm{err})^{1/(p+1)}$, with sensible limits and a special rule when the estimated error is zero. The estimate is heuristic when the leading error model fails, especially near discontinuities or nonsmoothness.

For a vector with components of different physical scales, compare errors using component-wise tolerances, for example

$$
r_i=\frac{|e_i|}{\mathrm{atol}_i+\mathrm{rtol}_i\max(|x_i|,|\tilde x_i|)}.
$$

Accept a step if an appropriate norm of the scaled residuals is at most one. Absolute tolerances protect components near zero; relative tolerances protect large components. Select tolerances according to the intended decision or observation, not merely the smallest number the solver accepts.

### 16.12.6 Events, discontinuities and constraints

A thermal emergency threshold, empty battery or change in a workload command can create an event. For a continuous event function $g(t,x)$, a common approach detects sign changes over a step and refines the root by interpolation or repeated integration. Grazing events that merely touch zero may not be detected by a sign-change test.

At a known discontinuity in an input, end the current integration segment at the known time and restart with the new input. For example, a controller may switch power exactly every minute; an RK4 step crossing such a switch can mix the wrong derivatives.

A solver may leave a physically invariant region. Silently clipping state after each step changes the numerical trajectory and can hide violations of conservation. Prefer suitable schemes, event handling, constraints and step sizes. If projection is intentionally part of the algorithm, document it and measure the correction.

---

## 16.13 From ODEs to partial differential equations

A lumped thermal model assigns one temperature to a whole chip. What if temperature differs across the die? The state becomes a function of space as well as time, $T(z,t)$, or $T(x,y,z,t)$ for a three-dimensional region.

A partial differential equation (PDE) relates partial derivatives of an unknown field. For instance

$$
u_t=\alpha u_{zz}
$$

says that the time derivative at a location depends on spatial curvature. The subscripts denote partial derivatives: $u_t=\partial u/\partial t$, $u_{zz}=\partial^2u/\partial z^2$.

Typical models include:

| Equation | Type (standard form) | Mechanism |
|---|---|---|
| $u_{zz}=0$ | Elliptic steady boundary problem (Laplace in 1D) | Steady spatial balance |
| $u_t=\alpha u_{zz}$, $\alpha>0$ | Parabolic | Diffusion |
| $u_t+c u_z=0$ | First-order hyperbolic | Transport |
| $u_{tt}=c^2u_{zz}$ | Hyperbolic | Wave propagation |

The classification above is introductory; the general theory distinguishes orders, dimensions and mathematical properties.

### 16.13.1 Initial and boundary data

On a rod $0\le z\le L$, an initial condition specifies $u(z,0)=u_0(z)$. Boundary conditions may be:

- Dirichlet: prescribe $u(0,t)$ or $u(L,t)$.
- Neumann: prescribe the normal derivative, often corresponding to a flux.
- Robin: prescribe a linear combination of field and normal derivative.

The correct boundary data depend on the PDE. A first-order transport equation with positive speed requires inflow data on the left, not independently imposed data at both ends. A second-order diffusion equation generally requires spatial boundary conditions at both ends, together with initial data. A second-order wave equation requires both initial displacement and initial velocity.

For classical smooth solutions, data must satisfy appropriate compatibility conditions; e.g., the initial temperature at a fixed-temperature boundary must agree with the boundary prescription at time zero. Weak solutions may accommodate less regular data.

---

## 16.14 Diffusion and transport

### 16.14.1 Conservation as the starting point

Let $u(z,t)$ be the amount of a conserved quantity per unit length and $J(z,t)$ its flux across a cross-section, oriented in the positive $z$ direction. Let $s(z,t)$ be its source per unit length per unit time. For an interval $[a,b]$,

$$
\frac{d}{dt}\int_a^b u(z,t)\,dz=J(a,t)-J(b,t)+\int_a^b s(z,t)\,dz.
$$

The fundamental theorem of calculus rewrites the flux difference as $-\int_a^b J_z\,dz$. Since the equality holds for arbitrary subintervals, assuming smoothness we obtain

$$
\boxed{u_t+J_z=s.}
$$

This is a local balance law. Physics enters through a constitutive relationship defining $J$.

For diffusion with constant diffusivity, $J=-\alpha u_z$. The minus sign means the quantity flows down its gradient. In the absence of sources,

$$
u_t=\alpha u_{zz}.
$$

If $z$ is measured in metres and time in seconds, $\alpha$ has units $\mathrm{m^2/s}$. For heat conduction at constant properties, this equation describes temperature after dividing the thermal energy balance by volumetric heat capacity; the thermal diffusivity is conductivity divided by volumetric heat capacity.

### 16.14.2 An exact solution and decay of modes

Consider a rod of length $L$ whose ends are maintained at zero excess temperature. Let

$$
u(z,0)=A\sin(\pi z/L).
$$

Because two spatial derivatives of the sine multiply it by $-(\pi/L)^2$, try $u(z,t)=a(t)\sin(\pi z/L)$. Substituting gives $\dot a=-\alpha(\pi/L)^2a$, hence

$$
u(z,t)=A e^{-\alpha(\pi/L)^2t}\sin(\pi z/L).
$$

For $L=1$ m, $\alpha=0.01$ m²/s and $A=10$ K, the centre temperature after 5 seconds is $10e^{-0.05\pi^2}\approx6.105$ K above the boundary temperature.

The same argument applies to modes $\sin(n\pi z/L)$, whose decay rates scale like $n^2$. If an initial profile admits a suitable sine series, superposition gives its solution mode by mode. Diffusion suppresses high spatial frequencies quickly, explaining why profiles smooth out.

With zero-flux boundaries and no sources the total integral is conserved, because its derivative equals boundary flux difference. Fixed-temperature boundaries generally exchange heat with the surroundings, so one must not expect conservation of the rod's energy alone.

### 16.14.3 A grid-based diffusion method

Let $z_i=i\Delta z$, $t_n=n\Delta t$, $U_i^n\approx u(z_i,t_n)$. Combine a forward time difference with a centred second spatial difference:

$$
\frac{U_i^{n+1}-U_i^n}{\Delta t}=\alpha\frac{U_{i-1}^n-2U_i^n+U_{i+1}^n}{(\Delta z)^2}.
$$

Writing $r=\alpha\Delta t/(\Delta z)^2$, the forward-time centred-space (FTCS) update is

$$
U_i^{n+1}=rU_{i-1}^n+(1-2r)U_i^n+rU_{i+1}^n.
$$

For $0\le r\le1/2$, each update is a convex combination of its three neighbors. Thus no new interior maximum or minimum can arise outside the previous grid range (including appropriately supplied boundary data). On a uniform 1D grid this is also the standard explicit diffusion stability restriction. A Fourier mode $e^{i\theta i}$ is amplified by $1-4r\sin^2(\theta/2)$, whose magnitude is at most one for every $\theta$ precisely in that range.

For $r=0.4$ and local values $(2,10,4)$, the new middle value is $0.4(2)+0.2(10)+0.4(4)=4.4$. With $r=0.6$ and a local peak $(0,10,0)$, the new middle value is $-2$, which is invalid for a nonnegative concentration. More generally, violating the restriction allows unstable high-frequency modes.

Halving $\Delta z$ requires quartering the explicit time step at fixed diffusivity and Courant-like diffusion number. This is one reason implicit methods and scalable linear solvers matter.

### 16.14.4 Transport and characteristics

If a quantity moves at constant speed $c$, its advective flux is $J=cu$. The source-free equation becomes

$$
u_t+c u_z=0.
$$

Let $z(t)=z_0+ct$. The chain rule gives

$$
\frac{d}{dt}u(z(t),t)=u_t+c u_z=0.
$$

Thus the quantity is constant along lines called characteristics. On the whole real line or a periodic domain, the exact solution is $u(z,t)=u_0(z-ct)$. Transport shifts a profile without smoothing it. In contrast, diffusion rounds sharp gradients.

For a finite domain and $c>0$, characteristics entering the domain originate at the left boundary after some time. The boundary data there determine their incoming values; the right is an outflow boundary.

### 16.14.5 Upwind discretization

For $c>0$, use an upstream spatial difference:

$$
\frac{U_i^{n+1}-U_i^n}{\Delta t}
+c\frac{U_i^n-U_{i-1}^n}{\Delta z}=0.
$$

The update is $U_i^{n+1}=(1-\nu)U_i^n+\nu U_{i-1}^n$ with $\nu=c\Delta t/\Delta z$. The Courant–Friedrichs–Lewy (CFL) restriction $0\le\nu\le1$ makes this a convex combination and ensures the correct dependence on upstream neighbors. For negative speed, reverse the stencil and use $|c|$ in the CFL number.

On a periodic grid, summing the updates cancels the flux differences, preserving discrete mass. For $\nu=1$ the profile shifts exactly one cell per step (in exact arithmetic). For $0<\nu<1$, upwind introduces numerical diffusion: repeated weighted averaging smears sharp fronts even though the continuous equation does not. Stability alone does not establish fidelity to every detail.

### 16.14.6 Combined mechanisms and the method of lines

A field may both advect and diffuse:

$$
u_t+c u_z=\alpha u_{zz}+s(z,t).
$$

With constant coefficients and a characteristic length $L$, the Péclet number $\mathrm{Pe}=|c|L/\alpha$ compares the relative strengths of transport and diffusion. High $\mathrm{Pe}$ means transport dominates at that scale; low $\mathrm{Pe}$ means diffusion dominates.

Spatial discretization yields an ODE system $\dot{\mathbf U}=F(\mathbf U,t)$: this is the method of lines. The diffusion matrix is tridiagonal in simple one-dimensional problems, and sparse in higher dimensions. Matrices, ODE solvers, storage layout, numerical stability and hardware performance now become parts of one computational system.

---
## 16.15 Applied project I: thermal dynamics of a computing device

A computing device turns much of its electrical power into heat. Its temperature depends not only on the current workload but also on past workload, ambient conditions, airflow and thermal mass. A static model $T=T_a+RP$ captures steady-state behavior but cannot predict when thermal throttling begins following a workload change.

### 16.15.1 Derive the lumped thermal model

Suppose the device is sufficiently well represented by a uniform temperature $T(t)$. Let $C$ be its effective heat capacity in J/K, $P(t)$ its heat generation in W, $k$ its thermal conductance to ambient in W/K, and $T_a$ its ambient temperature in K. The conservation of thermal energy, under constant parameter assumptions, gives

$$
C\dot T=P-k(T-T_a).
$$

The left side is a rate of energy accumulation, measured in J/s = W. The right side is the balance of heat input and heat loss. Divide by $C$ to obtain a first-order linear ODE.

With constant ambient and constant power,

$$
T_\infty=T_a+P/k,\qquad \tau=C/k,\qquad
T(t)=T_\infty+(T_0-T_\infty)e^{-t/\tau}.
$$

The equivalent thermal resistance is $R=1/k$, in K/W. Increasing cooling conductance decreases both the equilibrium temperature rise and the time constant. Increasing heat capacity affects how quickly temperature changes but does not change the steady temperature.

### 16.15.2 Workload steps and threshold prediction

Use the deliberately synthetic values $C=1000$ J/K, $k=10$ W/K and $T_a=300$ K. At $P=100$ W the steady temperature is 310 K. Suppose the device is initially at that steady condition and then a workload increases power to 200 W.

$$
T(t)=320-10e^{-t/100}.
$$

| Time after workload change (s) | Temperature (K) |
|---:|---:|
| 0 | 310.000 |
| 50 | 313.935 |
| 100 | 316.321 |
| 200 | 318.647 |
| 300 | 319.502 |

For an illustrative threshold of 315 K, crossing occurs at $t=100\log2\approx69.31$ s. This time is a dynamic prediction: steady-state analysis alone tells us the limit will be exceeded, not when.

Given a future duration $H>0$ and initial temperature $T_0$, rearranging the exact solution produces a bound on constant heat input that satisfies $T(H)\le T_{\max}$:

$$
P\le k\frac{T_{\max}-T_a-(T_0-T_a)e^{-H/\tau}}{1-e^{-H/\tau}}.
$$

If $T_0\le T_{\max}$, the constant-input trajectory is monotone (or constant), so checking both the initial and final temperatures suffices over this segment. For arbitrary time-varying inputs, checking only endpoints may miss a peak. With $T_0=310$ K, $H=50$ s and $T_{\max}=315$ K, the resulting upper bound is approximately 227.1 W. This calculation illustrates how a dynamical model gives rise to a feasible decision set. It is not a hardware operating recommendation: real limits require manufacturer specifications, measured parameters and validation.

### 16.15.3 A two-node model

One temperature may be inadequate when there is thermal lag between the die and a heat sink. Let $T_d,T_s$ denote their temperatures, $C_d,C_s$ their capacities, and $k_{ds},k_{sa}$ the conductances from die to sink and sink to ambient:

$$
\begin{aligned}
C_d\dot T_d&=P-k_{ds}(T_d-T_s),\\
C_s\dot T_s&=k_{ds}(T_d-T_s)-k_{sa}(T_s-T_a).
\end{aligned}
$$

Adding the equations eliminates internal heat transfer:

$$
C_d\dot T_d+C_s\dot T_s=P-k_{sa}(T_s-T_a).
$$

This cancellation is an energy-balance check: heat leaving the die appears at the sink.

Let $\theta_d=T_d-T_a$, $\theta_s=T_s-T_a$ for constant ambient. The model becomes

$$
\frac{d}{dt}\begin{bmatrix}\theta_d\\\theta_s\end{bmatrix}
=\begin{bmatrix}
-k_{ds}/C_d & k_{ds}/C_d\\
k_{ds}/C_s & -(k_{ds}+k_{sa})/C_s
\end{bmatrix}
\begin{bmatrix}\theta_d\\\theta_s\end{bmatrix}
+\begin{bmatrix}1/C_d\\0\end{bmatrix}P.
$$

At equilibrium, $\theta_s=P/k_{sa}$ and $\theta_d=\theta_s+P/k_{ds}$. For $P=100$ W, $k_{ds}=20$ W/K and $k_{sa}=10$ W/K, the sink rises 10 K while the die rises 15 K. The difference arises from thermal resistance between nodes.

Suppose $C_d=100$ J/K and $C_s=1000$ J/K. Then $A=\begin{bmatrix}-.2&.2\\.02&-.03\end{bmatrix}$. Its characteristic polynomial is $\lambda^2+.23\lambda+.002$. The eigenvalues are approximately $-0.22095$ and $-0.00905$ s$^{-1}$, corresponding to time scales about 4.53 and 110.45 seconds. A single-node model cannot simultaneously capture these two modes.

### 16.15.4 From model to engineering experiment

1. Define the state and what the available temperature sensors actually measure.
2. Collect safe workload-step data and record timestamps, power estimates, ambient measurements and fan behavior.
3. Fit positive parameters to a training segment. Chapter 13 introduced approximation error; Volume II will formalize the parameter-fitting optimization.
4. Compare predictions against different workload traces rather than only the fitting trace.
5. Quantify uncertainty in fitted parameters and measurement errors. Volume III will provide the probabilistic tools.
6. Use a decision policy to select feasible power levels or workload configurations. Include hysteresis or switching costs if policy changes themselves have consequences.

A thermal-aware inference scheduler would couple thermal dynamics to queue evolution and throughput. A thermal-aware processor could select execution configurations using predicted temperatures, not just current sensor readings. The ODE itself is the plant model; a scheduling policy is a separate mathematical object.

---

## 16.16 Applied project II: energy storage dynamics

A battery or storage device carries energy forward in time. A controller cannot independently choose charge and discharge decisions at every instant: today's state determines future feasible actions.

### 16.16.1 State, flows and units

Let $E(t)$ denote stored energy in kWh, $P_c(t)$ and $P_d(t)$ external charging and delivered discharging power in kW, $0<\eta_c,\eta_d\le1$ efficiencies, and $\lambda\ge0$ the proportional self-discharge rate per hour. Use hours as the time unit. Then

$$
\boxed{\dot E=\eta_c P_c-P_d/\eta_d-\lambda E.}
$$

The charging contribution is reduced by efficiency; the discharge contribution is divided by efficiency because more stored energy must be removed than is delivered. The units of every term are kWh per hour, i.e. kW.

Typical constraints are

$$
E_{\min}\le E(t)\le E_{\max},\quad
0\le P_c\le P_c^{\max},\quad
0\le P_d\le P_d^{\max}.
$$

If simultaneous charging and discharging is prohibited, impose $P_cP_d=0$ or an equivalent mode constraint. The energy equation alone does not enforce that operational rule. These assumptions are part of the model and should not be confused with empirical battery behavior, including temperature, ageing, voltage and state-of-charge limits.

### 16.16.2 An exact discrete transition

For constant powers on an interval of length $h$ hours, define $q=\eta_c P_c-P_d/\eta_d$. The scalar linear ODE gives

$$
E_{k+1}=e^{-\lambda h}E_k+\gamma_h q,
\qquad
\gamma_h=\begin{cases}
(1-e^{-\lambda h})/\lambda&\lambda>0,\\
h&\lambda=0.
\end{cases}
$$

In floating-point arithmetic, compute $\gamma_h=-\operatorname{expm1}(-\lambda h)/\lambda$ for nonzero $\lambda$ to avoid cancellation when $\lambda h$ is small. The formula is continuous as $\lambda\to0$.

For an idealized 10 kWh store initially at 4 kWh, let $\eta_c=0.9$, $\eta_d=0.8$, $\lambda=0$. Charge at 3 kW for 1 hour and then discharge 2 kW for 1 hour:

$$
E_1=4+0.9(3)=6.7,\qquad
E_2=6.7-2/0.8=4.2\text{ kWh}.
$$

The energy drawn from the grid during charging was 3 kWh, and energy delivered was 2 kWh. The remaining change in storage is 0.2 kWh; the difference of 0.8 kWh is the modeled conversion loss. With $\lambda=0.02$ per hour, the exact formula instead gives approximately 6.594 kWh and 3.988 kWh, since some stored energy is also lost.

### 16.16.3 Feasible power is state-dependent

If $\lambda=0$ and charging is absent, the constraint $E_{k+1}\ge E_{\min}$ implies

$$
P_d\le\eta_d(E_k-E_{\min})/h.
$$

Combine it with the physical discharge power limit. For $E_k=2.5$ kWh, $E_{\min}=2$ kWh, $\eta_d=0.8$ and a 30-minute interval, even a 3 kW rated discharge converter may deliver at most 0.8 kW constantly over the interval without violating the energy constraint.

For nonzero $\lambda$, the bound is instead

$$
P_d\le \eta_d\frac{e^{-\lambda h}E_k-E_{\min}}{\gamma_h}.
$$

If the numerator is negative, even zero discharge fails the lower energy requirement at the end of the interval; charging or a different plan is needed. Returning zero as a universally feasible action would hide this issue.

For piecewise-constant commands, the state is monotone or constant inside each segment, so feasible endpoints ensure the energy constraint across a segment. In more general models this need not be true.

### 16.16.4 A preview of optimization

Suppose the price $p(t)$ per kWh is known over a horizon. An illustrative operating objective is to minimize

$$
\int_0^H p(t)(P_c(t)-P_d(t))\,dt
$$

subject to the dynamics, energy and power constraints, and a terminal requirement such as $E(H)\ge E_{\mathrm{target}}$. Without the terminal requirement the optimization might discharge all convenient stored energy and leave an undesirable future state.

This is not an instruction to trade electricity; it is a mathematical formulation of a simulated resource-allocation problem. More realistic formulations include degradation costs, asymmetric buying and selling prices, uncertainty and grid constraints. The continuous model provides the state dynamics; the exact time discretization provides finite-dimensional constraints for subsequent optimization.

### 16.16.5 Compare the two projects

| Feature | Thermal device | Energy storage |
|---|---|---|
| State | Temperature or thermal-node temperatures | Stored energy |
| Input | Heat-generating workload and cooling | Charge/discharge powers |
| Accumulation | Heat capacity times temperature change | Internal energy change |
| Loss | Heat exchange with ambient | Self-discharge and conversion losses |
| Feasibility | Temperature limits | Energy and power limits |
| Decision | Workload or cooling command | Charge/discharge schedule |

Both are examples of dynamical constraints, not just static equations. In each, state ties a decision now to a feasible decision later. This is the central reason continuous dynamical systems are foundational to the remaining volumes.

---

## 16.17 Computational laboratory

All five experiments use only the Python standard library. They are deliberately small enough to inspect. The goal is not to replace established solvers but to understand what those solvers approximate and to develop regression tests for numerical models. Run each fenced block separately. Change parameters only after predicting the result.

### Lab 1 — Compare orders of convergence

We implement a scalar solver, isolate the derivative evaluations, and compare against an exact exponential. At sufficiently small step sizes but before floating-point error dominates, doubling the step count should reduce the global errors by approximately $2^p$.

~~~python
import math

def step(f, t, x, h, method):
    k1 = f(t, x)
    if method == "euler":
        return x + h * k1
    if method == "heun":
        k2 = f(t + h, x + h * k1)
        return x + h * (k1 + k2) / 2
    if method == "rk4":
        k2 = f(t + h / 2, x + h * k1 / 2)
        k3 = f(t + h / 2, x + h * k2 / 2)
        k4 = f(t + h, x + h * k3)
        return x + h * (k1 + 2*k2 + 2*k3 + k4) / 6
    raise ValueError("unknown method")

def integrate(f, x0, duration, n, method):
    if n <= 0 or duration <= 0:
        raise ValueError("invalid integration interval")
    h = duration / n
    x = x0
    for i in range(n):
        x = step(f, i*h, x, h, method)
        if not math.isfinite(x):
            raise ArithmeticError("nonfinite state")
    return x

expected = math.exp(-2)
for method, order in [("euler", 1), ("heun", 2), ("rk4", 4)]:
    errors = []
    for n in [10, 20, 40, 80]:
        actual = integrate(lambda t, x: -2*x, 1, 1, n, method)
        errors.append(abs(actual - expected))
    measured = math.log2(errors[-2] / errors[-1])
    print(method, "errors:", errors, "observed order:", measured)
    assert all(a > b for a, b in zip(errors, errors[1:]))
    assert abs(measured - order) < 0.15

assert abs(integrate(lambda t, x: -2*x, 1, 0.1, 1, "rk4")
           - math.exp(-0.2)) < 3e-6
~~~

The solver computes time from the step index instead of accumulating a floating-point clock. This is useful for fixed-step reproducibility. The test checks observed convergence on a well-behaved IVP, not the method's reliability on arbitrary stiff or nonsmooth equations.

**Extension:** use the test equation with $\lambda=-100$, compare the numerical results for stable and unstable Euler steps, then implement backward Euler for that specific equation. Separate absolute error from amplification.

### Lab 2 — Matrix exponential and exact discrete sampling

We use the analytical exponential of the triangular matrix in Section 16.9. The semigroup property should hold up to floating-point roundoff. We also test the composition of exact scalar state transitions under a constant input.

~~~python
import math
import random

def transition(t):
    a, b = math.exp(-t), math.exp(-2*t)
    return ((a, a-b), (0.0, b))

def matmul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))

def matvec(A, x):
    return tuple(sum(A[i][j]*x[j] for j in range(2))
                 for i in range(2))

def exact_scalar(x, u, k, h):
    if k == 0:
        return x + h*u
    return math.exp(-k*h)*x - math.expm1(-k*h)*u/k

rng = random.Random(16)
for _ in range(200):
    s, t = rng.uniform(0, 4), rng.uniform(0, 4)
    actual = matmul(transition(s), transition(t))
    expected = transition(s+t)
    assert max(abs(actual[i][j]-expected[i][j])
               for i in range(2) for j in range(2)) < 1e-14

    x, u = rng.uniform(-5, 5), rng.uniform(-5, 5)
    k = rng.choice([0.0, 1e-12, 0.1, 2.0, 10.0])
    split = exact_scalar(exact_scalar(x, u, k, s), u, k, t)
    combined = exact_scalar(x, u, k, s+t)
    assert math.isclose(split, combined, rel_tol=1e-12, abs_tol=1e-12)

at_peak = matvec(transition(math.log(2)), (0, 1))
assert all(math.isclose(v, 0.25) for v in at_peak)
print("200 matrix and scalar composition tests passed:", at_peak)
~~~

The composition test is a useful property test for time-invariant exact integration under the same held input. It should not be expected for the approximate Euler map with different step partitions.

### Lab 3 — Boundary conditions become a linear system

This example solves the BVP $y''=-2$ with zero endpoint data using a tridiagonal solver. We compare it with the shooting construction and the exact quadratic. The forward elimination and back substitution are special cases of Gaussian elimination for tridiagonal systems.

~~~python
import math

def shoot(s):
    # Exact IVP endpoint, y(0)=0 and y'(0)=s.
    return s - 1

lo, hi = 0.0, 3.0
assert shoot(lo) * shoot(hi) < 0
for _ in range(50):
    mid = (lo + hi) / 2
    if shoot(mid) <= 0:
        lo = mid
    else:
        hi = mid
assert abs((lo+hi)/2 - 1) < 1e-12

def solve_bvp(n):
    if n < 2:
        raise ValueError("at least two subintervals required")
    h = 1/n
    m = n - 1
    diagonal = [2.0]*m
    rhs = [2*h*h]*m
    # Lower and upper diagonals are -1.
    for i in range(1, m):
        factor = -1/diagonal[i-1]
        diagonal[i] -= factor*(-1)
        rhs[i] -= factor*rhs[i-1]
    y = [0.0]*m
    y[-1] = rhs[-1]/diagonal[-1]
    for i in range(m-2, -1, -1):
        y[i] = (rhs[i] + y[i+1])/diagonal[i]
    return [0.0] + y + [0.0]

for n in [4, 16, 64]:
    values = solve_bvp(n)
    error = max(abs(y - (i/n)*(1-i/n)) for i, y in enumerate(values))
    assert error < 1e-12
    print("grid intervals:", n, "maximum nodal error:", error)
~~~

The solver relies on the specific positive definite tridiagonal system with nonzero elimination pivots. General tridiagonal systems may require pivoting or other safeguards. Do not conclude that a BVP is well posed just because a discrete solver returns numbers.

### Lab 4 — Diffusion accuracy and transport conservation

Use an explicit diffusion grid with fixed zero boundary values and an upwind grid with periodic boundaries. Compare diffusion against the exact sine mode, then check the discrete maximum principle and periodic transport mass.

~~~python
import math

def diffusion(n, tf=0.5, alpha=0.1):
    dz = 1/n
    steps = math.ceil(tf*alpha/(0.4*dz*dz))
    dt = tf/steps
    r = alpha*dt/(dz*dz)
    assert 0 <= r <= 0.5
    u = [math.sin(math.pi*i/n) for i in range(n+1)]
    u[0] = u[-1] = 0.0
    for _ in range(steps):
        v = [0.0] + [r*u[i-1]+(1-2*r)*u[i]+r*u[i+1]
                     for i in range(1, n)] + [0.0]
        assert min(v) >= -1e-14 and max(v) <= max(u)+1e-14
        u = v
    exact = [math.exp(-alpha*math.pi**2*tf)*math.sin(math.pi*i/n)
             for i in range(n+1)]
    return max(abs(a-b) for a, b in zip(u, exact))

errors = [diffusion(n) for n in [20, 40, 80]]
assert errors[0] > errors[1] > errors[2]
print("diffusion errors:", errors)
print("observed grid order:", math.log2(errors[1]/errors[2]))

def upwind(u, nu):
    if not 0 <= nu <= 1:
        raise ValueError("CFL restriction violated")
    return [(1-nu)*value + nu*u[i-1] for i, value in enumerate(u)]

u = [1.0 if 10 <= i < 20 else 0.0 for i in range(60)]
mass = math.fsum(u)
assert upwind(u, 1.0) == u[-1:] + u[:-1]
for _ in range(100):
    u = upwind(u, 0.6)
    assert abs(math.fsum(u) - mass) < 1e-12
    assert 0 <= min(u) <= max(u) <= 1
print("transport mass:", math.fsum(u), "peak:", max(u))
~~~

In the diffusion experiment the time step scales approximately as $\Delta z^2$, so the first-order temporal error and the second-order spatial error are both $O(\Delta z^2)$ under refinement. The periodic transport peak decreases despite conservation: the scheme spreads the profile.

### Lab 5 — Exact thermal and storage segments

The last experiment implements state propagation for piecewise-constant inputs, as used in a simulator. It deliberately rejects infeasible states rather than masking them with clipping.

~~~python
import math

def affine_step(x, q, k, dt):
    if dt < 0 or k < 0:
        raise ValueError("invalid time or decay rate")
    gamma = dt if k == 0 else -math.expm1(-k*dt)/k
    return math.exp(-k*dt)*x + gamma*q

def thermal_step(T, P, dt, C=1000, k=10, Ta=300):
    if C <= 0 or k < 0 or P < 0:
        raise ValueError("invalid thermal parameters")
    return Ta + affine_step(T-Ta, P/C, k/C, dt)

T = 310.0
for duration, power in [(50, 200), (50, 200), (100, 100)]:
    T = thermal_step(T, power, duration)
    print("temperature:", round(T, 6), "K")
assert math.isclose(thermal_step(310, 200, 100*math.log(2)), 315)
assert math.isclose(thermal_step(310, 200, 100), 320-10/math.e)

def battery_step(E, pc, pd, h, decay=0.0,
                 lo=0.0, hi=10.0, ec=0.9, ed=0.8):
    if not (lo <= E <= hi and 0 < ec <= 1 and 0 < ed <= 1):
        raise ValueError("invalid initial state or efficiency")
    if pc < 0 or pd < 0 or (pc > 0 and pd > 0):
        raise ValueError("invalid charge/discharge mode")
    result = affine_step(E, ec*pc-pd/ed, decay, h)
    if not lo <= result <= hi:
        raise ValueError("infeasible energy trajectory")
    return result

for decay in [0.0, 0.02]:
    E = battery_step(4, 3, 0, 1, decay)
    E = battery_step(E, 0, 2, 1, decay)
    print("decay:", decay, "final energy:", E, "kWh")
    if decay == 0:
        assert math.isclose(E, 4.2)
        loss = (1-0.9)*3 + (1/0.8-1)*2
        assert math.isclose(E-4, 3-2-loss)

try:
    battery_step(2.5, 0, 1, 0.5, lo=2)
except ValueError:
    print("correctly rejected infeasible discharge")
else:
    raise AssertionError("expected infeasibility")
~~~

In practice, also check actuator power limits, input units, sensor definitions, interpolation of logged inputs, uncertainty and parameter validity. The battery lab models energy feasibility but does not enforce a rated hardware power limit; add that explicitly in the extension.

**Research extension:** build a shared simulator interface accepting an initial state, exogenous workload or market trace, policy, integration method and event schedule. Record the same observables and invariants for every run so that a change in the policy is distinguishable from a change in the simulator. Integrators should not contain policy logic.

---
## 16.18 Debugging differential-equation models

A numerical answer is not a model validation. Distinguish errors in the physical assumptions, the mathematical formulation, the analytical derivation, the computational approximation and the experimental measurement. Each requires a different diagnosis.

| Symptom | Possible cause | First diagnostic |
|---|---|---|
| State increases when it should decay | Sign error or unstable explicit step | Evaluate derivative and amplification factor |
| Correct shape but wrong time scale | Unit mismatch or incorrect constant | Check dimensions and time constants |
| Initial state correct but endpoint wrong | Integration error or wrong input schedule | Refine step, inspect event times |
| Negative physical concentration | Non-invariant model or numerical overshoot | Check vector field on boundary and grid stencil |
| Matrix exponential gives odd results | Entrywise exponential or ill conditioning | Check $e^{A0}=I$ and semigroup |
| BVP solver finds different solutions | Nonuniqueness or sensitive shooting | Check boundary residual and alternative initial guesses |
| Energy created without input | Incorrect flux sign or numerical drift | Derive and evaluate the energy balance |
| Stable numerical result at a large step | Excessive numerical damping possible | Compare against exact or converged reference |
| Solver extremely slow | Stiffness or tolerance scaling | Inspect time scales and rejected steps |
| Apparent equilibrium changes after refinement | Discretization artifact or model inconsistency | Refine time and space independently |

A disciplined process:

1. Write the state, units, input convention and initial or boundary conditions before implementing anything.
2. Differentiate candidate analytical solutions and verify the given data.
3. Identify equilibrium, invariants, expected monotonicity and qualitative phase behavior.
4. Test a minimal limiting case: zero input, zero coupling, constant field, no losses or zero decay.
5. Compare against a known exact trajectory where possible.
6. Perform a convergence study on a fixed physical interval. Do not accidentally change the duration as step size changes.
7. Track residuals, conservation, constraints and numerical exceptions separately from error norms.
8. Validate the actual model with independent data; a highly accurate solution to the wrong differential equation is still wrong.

### Formulation exercise before implementation

Imagine a runtime has a queue and a thermal model. A purely deterministic fluid approximation might have queue length $q(t)$ obeying

$$
\dot q=\lambda(t)-\mu(T,u)
$$

while the queue is positive, where $\lambda$ is the arrival rate and $\mu$ the service rate. At $q=0$, the actual departure rate cannot exceed arrivals. One can use $\dot q=\max(0,\lambda-\mu)$ there, as a simplified reflected fluid model, with nonnegative service and arrival rates. Meanwhile $C\dot T=P(u,q)-k(T-T_a)$. This forms a coupled, piecewise-defined model. It is not identical to a stochastic discrete request queue: it ignores individual arrival and completion events, service-time variance and many details of batching.

Before coding, ask: What determines $\mu$? What if the temperature exceeds a limit? Does idle power persist? How do departures relate to actual requests? Do units and conservation agree? Which quantities are inputs, observed states, latent states and decisions? What would show that the fluid approximation is inadequate?

The model may eventually be replaced by a hybrid event-and-continuous simulator. Model refinement is not failure; it is how one discovers which assumptions matter.

---

## 16.19 Exercises

Work these exercises in order within each group. Derive before simulating. For numeric problems, write the units and state the domain or interval of validity when relevant. Solutions are intentionally withheld to support active recall, implementation and independent verification.

### A. Recall and interpretation

**16.1.** Explain the distinction between a continuous state trajectory, a discrete-time recurrence and a sequence of numerical approximations to an ODE. Give a computing example of each.

**16.2.** What information must an IVP specify for a vector first-order ODE? What changes for a scalar third-order equation?

**16.3.** Explain why the equation $\dot x=f(t,x)$ can also be written as an integral equation. What assumptions justify differentiating the integral form back to the ODE?

**16.4.** Explain the difference between an autonomous equation and a nonautonomous equation. Convert a nonautonomous scalar equation into an autonomous two-state system by including time as a state.

**16.5.** Explain why existence, uniqueness and absence of finite-time blow-up are different properties. Give an example of each distinction.

**16.6.** Describe the physical meaning of a thermal time constant. Explain why heat capacity changes transient behavior but not steady temperature in the one-node model.

**16.7.** Explain why an ODE integrator and a decision policy should be separate components in a simulator.

**16.8.** Describe the difference between a phase trajectory, a nullcline and an equilibrium.

**16.9.** Why are Dirichlet conditions at both ends appropriate for some diffusion problems but generally not for a first-order advection problem with positive speed?

**16.10.** Explain the differences between consistency, numerical stability, convergence and physical model validation.

### B. Analytical scalar and second-order equations

**16.11.** Solve $\dot x=4x$, $x(0)=3$. Verify the answer by substitution and determine the doubling time.

**16.12.** Solve $\dot x=-x^2$, $x(0)=2$. Determine its largest interval of existence containing zero and the time needed to reach $x=0.5$.

**16.13.** Solve $\dot x=2x(1-x/10)$, $x(0)=1$ using separation of variables. Identify all equilibrium solutions before dividing.

**16.14.** Solve $y'+3y=9$ for $y(0)=5$. Find when the deviation from equilibrium is at most 1% of its initial magnitude.

**16.15.** Derive the integrating factor for $y'+2ty=2t$ and solve with $y(0)=0$.

**16.16.** Solve $y'+y=t$, $y(0)=2$. Express the free and forced responses separately.

**16.17.** Perform the first three Picard iterations for $\dot y=y$, $y(0)=1$. Compare the result with the exponential series.

**16.18.** Verify whether $f(x)=|x|$ is globally Lipschitz. Contrast it with $f(x)=x^2$ on the real line and on a bounded interval.

**16.19.** Solve $\ddot y+5\dot y+6y=0$ with $y(0)=1$, $\dot y(0)=1$.

**16.20.** Solve $\ddot y+4\dot y+4y=0$ with $y(0)=2$, $\dot y(0)=-1$. Explain why the repeated root requires a factor of $t$.

**16.21.** Solve $\ddot y+2\dot y+10y=0$ with $y(0)=0$, $\dot y(0)=3$. Identify the decay and angular oscillation rates.

**16.22.** Solve $\ddot y+9y=6$ with zero initial displacement and velocity. Then replace the right-hand side by $\cos3t$ and find a particular solution. Explain the different behavior.

**16.23.** Derive the mechanical energy balance for a mass-spring system with nonconstant force $F(t)$ and damping $c>0$. Under what condition can energy increase?

### C. Systems, geometry and boundary values

**16.24.** Convert $y'''+2y''+3y'+4y=u(t)$ into a first-order state-space system. Write its matrices and an output equation for $y$.

**16.25.** Compute the exponential of $A=\operatorname{diag}(-2,3)$ and use it to propagate the state $(2,1)^T$ to $t=1$.

**16.26.** Derive $e^{At}$ for $A=\begin{bmatrix}2&1\\0&2\end{bmatrix}$ using a nilpotent matrix. Verify the result by differentiation.

**16.27.** Find the trajectory of $\dot x=-3x+2y$, $\dot y=-y$ with $(x(0),y(0))=(0,1)$. Locate any interior maximum of $x$ for $t>0$.

**16.28.** For $A=\begin{bmatrix}0&-2\\2&0\end{bmatrix}$, derive the period of the resulting state trajectory starting at $(1,0)^T$. Verify norm conservation.

**16.29.** For $\dot x=-x+2u$, derive the exact sampled model with a held input and step $h$. Compare its coefficients with Euler to first order in $h$.

**16.30.** Find all equilibria of $\dot x=x(2-x)(x-1)$ and sketch a phase line. Which intervals contain solutions moving left or right?

**16.31.** Find both nullclines and all equilibria of $\dot x=2-x-y$, $\dot y=x-y$. Draw arrows at the points $(0,0)$, $(2,0)$ and $(0,2)$. Compute the Jacobian.

**16.32.** Solve $y''=6z$ on $[0,1]$ with $y(0)=2$, $y(1)=3$. Write its shooting residual as a function of the starting derivative.

**16.33.** For $y''+4\pi^2 y=0$ on $[0,1]$ with both endpoint values zero, discuss uniqueness. What happens if the right endpoint value becomes one?

### D. Numerical methods and PDEs

**16.34.** Compute three explicit Euler steps with $h=0.2$ for $\dot x=-x$, $x(0)=1$. Compare each with the exact state.

**16.35.** Compute a single Heun step and a single RK4 step for $\dot x=x+t$, $x(0)=0$, $h=0.2$. Show every intermediate derivative.

**16.36.** An integrator's errors on three successively halved time steps are $0.08$, $0.0204$, and $0.0051$. Estimate its observed order. State why this does not by itself prove the method has that order.

**16.37.** Determine the interval of positive step sizes for which Euler is asymptotically stable on $\dot x=-25x$. Compare with backward Euler.

**16.38.** Use Lab 1 to investigate the nonautonomous equation $\dot x=\cos t$ with zero initial state. Check order using the exact solution.

**16.39.** Derive the centred spatial second difference from Taylor expansions. Identify the leading truncation error under sufficient smoothness.

**16.40.** A diffusion grid has $\alpha=0.03$ m²/s and $\Delta z=0.05$ m. Derive the largest stable FTCS time step. Compute it again after halving the spatial step.

**16.41.** Solve the diffusion PDE on $[0,L]$ for the initial profile $\sin(\pi z/L)+3\sin(4\pi z/L)$ with zero boundary temperatures. Determine the ratio of the two decay rates.

**16.42.** Derive the exact periodic advection solution for $u(z,0)=\cos(2\pi z)$ and $c=3$. At what time has the initial profile completed one full period of spatial translation?

**16.43.** Change Lab 4 to use $\nu=0.25$, $0.5$ and $1$ while comparing at the same physical time on the same grid. Explain how conservation can hold even when the profiles differ.

### E. Modeling, design and research

**16.44.** Construct a dimensionally consistent one-node thermal model for a 500 J/K device with conductance 5 W/K and a time-varying ambient temperature. Describe how the equation changes if you use excess temperature as the state.

**16.45.** A device initially at 305 K receives a constant 150 W heat input, with $T_a=300$ K, $C=600$ J/K and $k=8$ W/K. Derive the trajectory and determine whether it crosses 315 K within one minute.

**16.46.** For the two-node thermal model, derive how its equilibrium changes if the sink-to-ambient conductance doubles. Explain which equilibrium quantities remain unaffected if power is fixed.

**16.47.** Propose a data-collection and parameter-identification experiment for a lumped thermal model. Identify at least two parameters that cannot be individually inferred from steady-state temperature data alone without further information.

**16.48.** A storage device has 20 kWh capacity, initially 8 kWh, charging efficiency 0.94, discharging efficiency 0.91 and no self-discharge. Compute the state after charging at 5 kW for 90 minutes, then discharging at 4 kW for two hours. Determine whether a 6 kWh minimum makes this schedule feasible.

**16.49.** Derive the feasible charging power interval for the exact battery transition with $\lambda>0$ when discharge is zero, taking both minimum and maximum endpoint energy into account. Intersect this with the rated power range.

**16.50.** Design a small simulated thermal-aware inference runtime with queue and temperature states. Specify the state, input, outputs, dynamics, exogenous signals, constraints, event rules, and validation metrics. Identify which assumptions require actual measurements. Implement two policy choices only after validating the underlying plant simulator.

---

## 16.20 Chapter synthesis and onward reading

Continuous dynamical systems turn qualitative descriptions of accumulation, flow and feedback into mathematical objects. The common abstraction is

$$
\dot x=f(x,u,t).
$$

The initial condition anchors a trajectory; the vector field determines how the state changes. A constant state satisfies a zero vector field. Boundary conditions replace or supplement starting data for problems formulated over a domain.

Remember the difference between solving and modeling:

- Integration, separation and integrating factors solve useful classes of scalar ODEs.
- Characteristic equations describe homogeneous constant-coefficient second-order dynamics.
- The matrix exponential gives the exact free response of constant linear state-space systems.
- Variation of constants incorporates external inputs and provides an exact bridge to sampled dynamics for held inputs.
- Phase portraits reveal qualitative motion even without closed-form solutions.
- Euler, Heun and RK4 approximate trajectories at different accuracy and cost; implicit methods address certain stability limitations.
- Conservation laws lead naturally to spatial models of diffusion and transport.
- Spatial discretization often turns PDEs into large coupled ODE systems.
- A physically meaningful dynamical model preserves the relevant units, balances, constraints and causal relationships.

The thermal and storage projects demonstrate how the very same mathematics can express two different engineering problems. The state carries consequences from the past into the future. This is why a decision cannot always be optimized independently of its timing.

### Connection to the rest of the series

| Volume | What Chapter 16 supplies |
|---|---|
| II — The Mathematics of Optimization | Dynamic equality constraints, feasibility, parameter fitting, trajectory objectives |
| III — Stochastic Systems | Deterministic drift and the distinction between state dynamics and uncertain forcing |
| IV — Sequential Decision-Making | State transitions, controlled trajectories and continuous-time decision models |
| V — Adaptive Decision Systems | Models of changing regimes, feedback, prediction and model identification |
| VI — Computational Optimization | Numerical integration, discretization, sparse systems, conditioning and solver design |

Chapter 17, **Equilibrium, Stability and Nonlinear Dynamics**, will focus on the questions that a trajectory formula alone does not settle: Will perturbations disappear? Can trajectories diverge? Can local behavior differ from global behavior? What changes when a model parameter passes a critical value?

### Chapter keynote

> The processor does not care that your ODE has a beautiful analytical solution. It cares whether you can evaluate the next state correctly before the deadline.

### Selected source reading

The following sources are available in the project reading material and were used as reference anchors for this chapter. Page numbers refer to printed pagination, not PDF viewer indices. The examples, projects, code and exercise sequence in this manuscript are original teaching constructions, not transcriptions of these books.

- Sandip Banerjee, *Mathematical Modeling: Models, Analysis and Applications*, 2nd edition, Chapter 3, §3.1, pp. 123–124: introductory continuous modeling and separable equations. Chapter 4, §4.1, pp. 243–244: introductory partial differential equations.
- L. Ridgway Scott, *Numerical Analysis*, Princeton University Press, 2011, Chapter 16, §§16.1–16.2, pp. 257–258: initial-value problems, integral reformulation, Lipschitz conditions and successive approximation.

Revisit Chapters 6–8 for matrices and eigenvalues, Chapters 9–12 for calculus and multivariable differentiation, Chapter 13 for approximation and convergence, Chapter 14 for model construction, and Chapter 15 for discrete dynamical systems. These are prerequisite tools rather than separate mathematical islands.

---
