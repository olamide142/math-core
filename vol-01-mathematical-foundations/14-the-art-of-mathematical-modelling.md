# Chapter 14 — The Art of Mathematical Modelling

> The hardest part of solving a mathematical problem is often deciding what the mathematical problem should be.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Translate an informal question about a system into a precise mathematical problem.
- Choose system boundaries, time scales, variables, parameters, inputs, outputs and states.
- Distinguish endogenous and exogenous quantities, and separate equations, constraints and objectives.
- Derive conservation and balance equations in continuous and discrete time, with physically meaningful event ordering.
- Apply dimensional analysis, the Buckingham Pi theorem, scaling and nondimensionalization.
- Choose between mechanistic, empirical and hybrid models and between static, dynamic, deterministic and stochastic representations.
- Simplify models without discarding mechanisms essential to the question being studied.
- Analyze sensitivity, parameter identifiability, estimation and uncertainty.
- Distinguish mathematical analysis, numerical verification, empirical validation and decision quality.
- Develop end-to-end models of battery storage, population growth, server workloads and inventory systems.
- Implement conservation-based simulations, parameter estimation and scenario comparisons, and test the assumptions underlying the resulting models.

**Prerequisites:** Chapters 1–13, particularly functions and logical statements, vectors and linear systems, differentiation, integration, multivariable calculus, approximation and convergence.

**Scope:** This chapter is about constructing models, not mastering every possible solver. Dynamical systems, optimization, probability, stochastic control and numerical methods are developed systematically in subsequent chapters and volumes. The case studies are idealized, synthetic research examples; they are not engineering specifications, deployable control policies or empirical claims about a real system.

---

## 14.1 Why mathematical modelling exists

Suppose an inference server receives a burst of incoming requests. Its queue grows, the attention cache fills, and the latency of urgent requests increases. An engineer might ask:

> What should the runtime do when the workload changes?

That sounds like one question. In fact, it conceals several different mathematical problems.

We might wish to predict the queue length five seconds into the future. We might wish to estimate the amount of memory that will be consumed by active requests. We might seek the batching policy that minimizes latency while respecting memory and power limits. We might wish to determine when switching from one scheduling policy to another has benefits large enough to justify the switching overhead.

These questions require different mathematical representations. A model designed only to predict total tokens per second may not contain the information required to optimize tail latency.

Mathematical modelling is the process of constructing a quantitative abstraction of a real or proposed system for an explicit purpose. Instead of reproducing everything, we select quantities, relationships and assumptions that allow the question to be investigated.

A **mathematical model** is not necessarily a single equation. It can consist of:

- a set of states and admissible inputs;
- relations governing their evolution;
- initial conditions and boundaries;
- constraints imposed by physics, software or resources;
- an observation mechanism;
- parameters representing unknown properties;
- an objective specifying a preferred outcome;
- a description of uncertainty.

A **solver** is a mathematical or computational method for answering a question posed by the model. A model can be useful without requiring optimization at all. Sometimes its most important result is that a target is infeasible, that two measurements are insufficient to identify a parameter, or that instability follows from an assumed feedback rule.

### 14.1.1 The model is not the system

Compare three representations of a queue receiving requests:

$$
Q_{k+1}=Q_k+A_k-D_k,
$$

$$
\dot q(t)=\lambda(t)-\mu(t),
$$

and a simulator that stores the arrival time, remaining tokens and allocated memory of every request.

The first is a discrete count balance. The second is a continuous fluid approximation and requires boundary handling to prevent negative workload. The third tracks individual events. Each can be appropriate for a different question.

A detailed simulator may be expensive to run, making it unsuitable for evaluating thousands of candidate decisions. A simple fluid model may be ideal for identifying overload but inadequate for predicting a percentile of request-level latency.

The aim is not maximum detail. The aim is **adequate fidelity for the intended use**.

### 14.1.2 Questions that determine the kind of model

| Question | Modelling task |
|---|---|
| How does the current system behave? | Description |
| What will happen at a future time? | Prediction |
| Which unseen mechanism explains observations? | Inference or system identification |
| Which changes are feasible? | Constraint analysis |
| What decision best satisfies a criterion? | Optimization |
| How does a state respond to feedback? | Dynamics and control |
| What happens when an assumption changes? | Sensitivity and scenario analysis |
| How reliable is a decision under uncertainty? | Uncertainty quantification |

Confusing these tasks leads to claims beyond the model's evidence. An accurate predictor is not automatically a causal explanation. A fitted association between GPU utilization and latency does not prove that increasing utilization causes latency to decrease. A simulator comparison under a particular workload is not a proof of superiority across every workload.

### 14.1.3 The modelling cycle

~~~text
     Question and intended use
                 |
                 v
   System boundary and abstractions
                 |
                 v
    Variables, laws and assumptions
                 |
                 v
    Mathematical model and solver
                 |
                 v
       Analysis and verification
                 |
                 v
     Compare with observations
                 |
           adequate for use?
          /                 \
        no                  yes
        |                    |
 revise assumptions       communicate,
 or collect data          decide, monitor
        |
        +----> System boundary and abstractions
~~~

This is an iterative process. Validation can reveal that a missing state matters. Sensitivity analysis can reveal that a parameter needs better measurement. Infeasibility may expose an unrealistic objective. Modelling, mathematics, computation and experiments inform one another.

An important discipline is to preserve traceability: each equation should be traceable to a physical law, an assumed mechanism, a definition, a fitted relationship or a deliberate simplification.

---

## 14.2 Defining the system and its boundary

### 14.2.1 Purpose before equations

Begin by writing a problem statement that identifies the system, decision or quantity of interest, operating conditions and success criterion.

For example:

> Given a known sequence of token arrivals, a fixed service capacity and a finite queue, determine whether the queue can accommodate the arrivals and estimate the cumulative backlog over a specified horizon.

This is more precise than "model inference systems." It identifies a workload, a service limit, a finite buffer and a performance quantity.

A good problem statement also distinguishes the model's intended use from a stronger claim. Predicting backlog in a synthetic token-fluid model is not the same as predicting per-request completion times in a production inference runtime.

### 14.2.2 System boundary

The boundary determines which mechanisms are represented inside the model and which are treated as external influences.

For a battery, the model might contain stored energy but not the external electrical grid. Electricity price, requested load and available photovoltaic generation are then inputs. If we expand the boundary to include the entire microgrid, generation, demand and grid exchanges may become jointly determined quantities.

For a server, the boundary might include only the queue, service engine and active memory allocations. Client request arrivals are external. If clients adapt their offered load to observed latency, however, treating arrivals as independent of server behavior can miss a significant feedback loop.

| Boundary | State represented | External influence |
|---|---|---|
| Single inference worker | Queue, active sequences, cache occupancy | Incoming requests, resource budget |
| Distributed serving cluster | Per-worker queues and routing state | Client demand, available hardware |
| Compute and power system | Cluster state and energy storage | Weather, external grid conditions |
| Full market-facing service | Workload, pricing and capacity decisions | Customer behavior not explicitly modelled |

Boundaries may be physical, logical, organizational or temporal.

### 14.2.3 Time scale and resolution

A model of GPU kernel execution may operate in microseconds. A model of request scheduling may use milliseconds. An energy dispatch model may use fifteen-minute or hourly intervals. Capacity planning may use months.

If the time step is larger than the time scale of an important mechanism, the model may hide it. For example, one-second averages of workload can conceal a burst lasting 10 milliseconds that causes a queue to overflow.

Conversely, simulating every clock cycle is unnecessary for deciding how much aggregate energy must be supplied over an hour.

A temporal abstraction is acceptable when it preserves the quantities and events needed for the intended decision.

### 14.2.4 Aggregation and loss of information

Suppose ten requests contain a total of 1,000 tokens. The aggregate count does not determine how those tokens are divided among requests. One request could contain 991 tokens and the other nine one token each; alternatively all ten could contain 100 tokens.

A model whose state is only remaining total tokens cannot recover individual completion times in general. It may still answer a throughput or backlog question.

The variables must be sufficient for the question posed. They do not need to be sufficient for every possible question.

---

## 14.3 Variables, parameters, inputs, outputs and states

### 14.3.1 A mathematical vocabulary

A quantity that can vary is a variable. A model parameter specifies a property of the equations and is commonly held fixed during a particular experiment, although it can be estimated or changed between experiments.

Consider a thermal model

$$
C\frac{dT}{dt}=P(t)-k(T(t)-T_a(t)).
$$

| Symbol | Meaning | Typical role | Unit |
|---|---|---|---|
| $T(t)$ | Component temperature | State | K |
| $P(t)$ | Supplied heating power | Input/control or disturbance | W |
| $T_a(t)$ | Ambient temperature | Exogenous input | K |
| $C$ | Effective thermal capacitance | Parameter | J/K |
| $k$ | Heat transfer coefficient in this lumped model | Parameter | W/K |
| $T(0)$ | Initial temperature | Initial condition | K |

The observed sensor reading might be an output

$$
y(t)=T(t)+\epsilon(t),
$$

where $\epsilon$ represents measurement error, in kelvins. The measurement is not necessarily equal to the state.

A variable's role depends on the modelling purpose. A processing frequency can be an externally given input in a performance model, a decision variable in an energy optimization problem, or a state of a slower hardware power-management loop.

### 14.3.2 State and memory

A state is a representation of information needed to determine subsequent model behavior under specified future inputs.

In a deterministic discrete-time model,

$$
x_{k+1}=F(x_k,u_k,w_k;\theta),
\qquad
y_k=H(x_k,u_k;\theta).
$$

Here $x_k\in\mathbb R^n$ is the state, $u_k\in\mathbb R^m$ a controlled input, $w_k$ an uncontrolled disturbance, $\theta$ a parameter vector and $y_k$ an output.

A state is not simply any observable variable. A queue length can be an adequate state for a homogeneous queue model, yet insufficient for a real inference scheduler when residual request lengths, cache occupancy and deadlines affect the next transition.

Similarly, position alone is not sufficient to determine the future of a second-order mechanical system. Position and velocity together provide a state:

$$
\dot x_1=x_2,\qquad
\dot x_2=f(x_1,x_2,u).
$$

Adding the missing variables makes the dynamics first order in state space.

A stochastic model generalizes this idea using conditional transition distributions. A state is Markov when the specified transition law, conditional on the current state and action, does not require additional history. This is a modelling assumption that may fail when hidden regimes or unobserved residual workloads matter.

### 14.3.3 Endogenous and exogenous quantities

- **Endogenous:** determined jointly within the model.
- **Exogenous:** supplied from outside the model for the chosen experiment.

For a battery schedule, the stored energy and charging decision can be endogenous, while a given load trace is exogenous. For a closed feedback system, the control $u_k=\pi(x_k)$ is endogenous, even if it was an externally supplied input in an open-loop simulation.

Endogeneity depends on the boundary, not on whether a quantity is physically controllable by someone.

### 14.3.4 Domains and feasible values

A model must specify the allowed types and ranges:

$$
x_k\in\mathbb R_{\ge0}^n,\quad
u_k\in\{0,1\},\quad
b_k\in\{1,\ldots,128\},\quad
E_k\in[0,E_{\max}].
$$

A queue count is an integer in an exact count model. A normalized utilization fraction is ordinarily constrained to $[0,1]$. A fluid workload can be a nonnegative real approximation to discrete work.

Replacing an integer variable by a continuous variable is a deliberate relaxation. It may facilitate calculus or optimization, but a fractional result is not automatically executable. Chapter 12 discussed how discrete branches can also destroy differentiability.

### 14.3.5 Constraints, equations and observations

Distinguish these statements:

$$
x_{k+1}=F(x_k,u_k),
$$

$$
g(x_k,u_k)\le0,
$$

$$
y_k=H(x_k,u_k)+\epsilon_k.
$$

The first describes evolution. The second limits feasibility. The third describes how observations relate to the internal model.

A measurement can violate a constraint because it is noisy or because the model is wrong. Silently clipping observations to force agreement changes the data; it must be a justified preprocessing step, not a substitute for investigating discrepancy.

---

## 14.4 Choosing a model class

Models can be categorized along several independent axes. These categories are not mutually exclusive.

### 14.4.1 Static versus dynamic

A static model relates variables without an explicit evolution law:

$$
y=f(x;\theta).
$$

A dynamic model represents change over time:

$$
\dot x=F(x,u,t;\theta)
\quad\text{or}\quad
x_{k+1}=F(x_k,u_k,k;\theta).
$$

A static cost curve might predict latency for a steady workload. A dynamic queue model describes how latency-related backlog builds and dissipates after a burst. Applying a steady-state model during transients can be misleading.

### 14.4.2 Discrete versus continuous

Discrete time uses an index $k$; continuous time uses a real variable $t$. Independently, state values may be discrete or continuous. For example, a discrete-time battery model has a real-valued energy state. A continuous-time event process can have integer-valued queue counts.

A hybrid model combines continuous dynamics with discrete jumps, switching modes or events. At a scheduling boundary, a runtime may change its policy instantaneously while workload, energy and temperature evolve continuously or between events.

### 14.4.3 Deterministic versus stochastic

A deterministic model gives the same trajectory for the same initial conditions and inputs. A stochastic model includes random quantities or transition laws. It describes a distribution of possible trajectories rather than only one.

Uncertainty does not always require probability. If only a bound on a quantity is known, an interval or uncertainty set may be more defensible than assigning an arbitrary distribution.

A deterministic scenario model can still study uncertainty by sweeping over possible input sequences. A stochastic formulation requires assumptions about distributions and dependence.

### 14.4.4 Mechanistic, empirical and hybrid

A **mechanistic** model encodes assumptions about the process, such as conservation or a heat-transfer law. A **data-driven** or empirical model fits statistical relationships. A **hybrid** model combines both.

For a processor power model, we might use

$$
P=P_{\mathrm{idle}}+\alpha f^3
$$

as a simplified empirical relationship between normalized or appropriately dimensioned frequency $f$ and dynamic power. The coefficient $\alpha$ has corresponding units. This is not a universal CPU or GPU law: voltage scaling, workload activity, leakage and discrete operating points can change the relationship.

A hybrid approach might forecast power empirically but enforce a physical energy balance exactly. This prevents a learned surrogate from inventing or destroying energy within the model boundary.

### 14.4.5 Linear versus nonlinear

A linear state-space system has the form

$$
x_{k+1}=Ax_k+Bu_k,
$$

with compatible matrices. Affine models add a constant vector. Nonlinear systems include products of states, saturation, thresholds, exponential functions and other nonlinear dependencies.

For example, a service rate capped at a physical capacity leads to

$$
Q_{k+1}=\max(0,Q_k+A_k-C_k).
$$

The maximum creates a piecewise affine but globally nonlinear map. Its nondifferentiability at the switching boundary does not make it invalid; it reflects a physical constraint.

### 14.4.6 Prescriptive versus descriptive

A descriptive model predicts a response. A prescriptive model also includes a decision criterion and feasible choices. For instance, a battery state equation alone does not specify when to charge. To answer that question one needs costs, load requirements, action constraints and an optimization or policy formulation.

Do not prematurely add a complicated objective. First ensure the system and its feasible transitions are correctly represented.

---

## 14.5 Conservation laws and balance equations

Many useful mathematical models begin with a remarkably simple principle:

$$
\text{change in stored quantity}
=\text{inflow}-\text{outflow}+\text{net internal generation}.
$$

The equation is a statement about accounting over the chosen boundary. What counts as a source, sink or flow depends on the quantity being stored.

### 14.5.1 Integrated balance

Let $X(t)$ denote a stored quantity, $r_{\mathrm{in}}(t)$ the inflow rate, $r_{\mathrm{out}}(t)$ the outflow rate, and $r_{\mathrm{gen}}(t)$ the signed internal generation rate. Over $[t_0,t_1]$,

$$
X(t_1)-X(t_0)=
\int_{t_0}^{t_1}
[r_{\mathrm{in}}(t)-r_{\mathrm{out}}(t)+r_{\mathrm{gen}}(t)]\,dt.
$$

Every integrand term must have units of quantity per time. The integral returns a quantity, consistent with Chapter 11.

If the rates are continuous and the storage is differentiable, the fundamental theorem of calculus yields

$$
\frac{dX}{dt}=r_{\mathrm{in}}-r_{\mathrm{out}}+r_{\mathrm{gen}}.
$$

For discontinuous rates or jumps, one must consider the appropriate piecewise or integral model. A differentiable flow equation does not itself represent an instantaneous jump unless an additional event rule or generalized formulation is supplied.

### 14.5.2 Discrete balance

If $I_k,O_k,G_k$ denote **amounts** accumulated during interval $k$, then

$$
X_{k+1}=X_k+I_k-O_k+G_k.
$$

If instead they denote constant rates over a step of length $\Delta t$, multiply by $\Delta t$:

$$
X_{k+1}=X_k+\Delta t\,(r_{\mathrm{in},k}-r_{\mathrm{out},k}+r_{\mathrm{gen},k}).
$$

The first equation is an exact accounting statement when the actual amounts are recorded. The second can be exact for genuinely constant rates, or an approximation when rates vary within the interval.

This distinction is essential: one can derive a correct physical balance and then produce a poor numerical method by approximating its flows incorrectly.

### 14.5.3 Example: an ideal reservoir

Let a tank contain $V(t)$ liters. Inflow is 12 L/min and outflow is 7 L/min. Assume capacity is sufficiently large over the time considered. With $V(0)=100$ L,

$$
\dot V=12-7=5,\qquad V(t)=100+5t.
$$

After 20 minutes, $V=200$ liters. Integrating each flow independently gives $100+240-140=200$.

The arithmetic becomes physically impossible if extrapolated beyond the tank's capacity. A model with capacity 180 liters needs an overflow mechanism after 16 minutes. Simply applying $\min(180,100+5t)$ computes the stored volume but hides the spilled amount unless the spill is explicitly recorded.

### 14.5.4 Conservation on a network

Consider three storage nodes $A,B,C$. Internal flow $f_1$ goes from A to B and $f_2$ from B to C. Let $s$ represent external net inflow at each node. The balance is

$$
\dot x=Bf+s,
\quad
B=\begin{bmatrix}-1&0\\1&-1\\0&1\end{bmatrix},
\quad
f=\begin{bmatrix}f_1\\f_2\end{bmatrix}.
$$

The incidence matrix has a minus sign at an edge's source and a plus sign at its destination. Every column sums to zero, so

$$
\frac{d}{dt}\mathbf 1^Tx=\mathbf 1^T Bf+\mathbf 1^Ts=\mathbf 1^Ts.
$$

Internal transfers do not change total storage across the larger boundary. This is why graph theory and linear algebra are useful in transport, energy and distributed computing.

The algebra assumes all internal edge flows represent the same conserved quantity without loss. If one transfer is lossy, account for the lost quantity in an appropriate sink or additional state.

### 14.5.5 Continuously distributed balance

A quantity may have density $\rho(x,t)$ rather than one aggregated state. With flux vector $J(x,t)$ and source density $s(x,t)$ on a fixed region $\Omega$,

$$
\frac{d}{dt}\int_\Omega\rho\,dV
=-\int_{\partial\Omega}J\cdot n\,dS+\int_\Omega s\,dV.
$$

The outward normal $n$ makes outward flux reduce stored quantity. Under suitable smoothness, the divergence theorem from Chapter 12 converts boundary flux into a volume integral. Localizing the balance over arbitrary subregions then gives

$$
\frac{\partial \rho}{\partial t}+\nabla\cdot J=s.
$$

To solve this equation, we still need a constitutive relationship for $J$ and initial/boundary conditions. For diffusion, a common assumption is $J=-D\nabla\rho$ with constant diffusion coefficient $D>0$. Substitution yields $\rho_t=D\Delta\rho+s$.

The conservation law alone does not uniquely determine the dynamics. Additional relationships describe the mechanism of flow.

## 14.6 Dimensional analysis: equations must make sense before they are solved

A dimensional error is often the earliest detectable symptom of a flawed model.

A physical dimension describes the kind of quantity. A unit is a choice of scale for that dimension. Length can be measured in meters, centimeters or kilometers; its dimension remains length.

### 14.6.1 Base and derived dimensions

For many mechanical and energy models, use mass $M$, length $L$ and time $T$ as base dimensions. Temperature and electrical quantities may require additional base dimensions. In computing models it is also useful to track semantic counts (requests, tokens, bytes), even though ordinary counts are formally dimensionless in the SI system.

| Quantity | Dimension | Example unit |
|---|---|---|
| Velocity | $LT^{-1}$ | m/s |
| Acceleration | $LT^{-2}$ | m/s² |
| Mass density | $ML^{-3}$ | kg/m³ |
| Force | $MLT^{-2}$ | N |
| Energy | $ML^2T^{-2}$ | J |
| Power | $ML^2T^{-3}$ | W |
| Frequency | $T^{-1}$ | Hz |
| Workload arrival rate | Semantic work per $T$ | tokens/s |
| Service capacity in a step | Semantic work | tokens |
| Energy price | Currency per energy | currency/kWh |

The notation $[X]$ means the dimension of $X$, not its numerical value.

### 14.6.2 Homogeneity

Terms added or subtracted must have the same dimensions. An equation must be dimensionally homogeneous: both sides should have identical dimensions.

For

$$
E(t+\Delta t)=E(t)+P(t)\Delta t,
$$

$[P\Delta t]=ML^2T^{-3}T=ML^2T^{-2}=[E]$. In contrast, $E(t+\Delta t)=E(t)+P(t)$ adds energy and power, which are different quantities.

Consider the expression

$$
P=P_0+k f^3.
$$

If $f$ is a frequency, $[f^3]=T^{-3}$, so $[k]=ML^2$ when $P$ is a physical power. If instead $f$ is a dimensionless normalized frequency, $k$ has units of power. The same visual formula can have different dimensional interpretations depending on the definition of its variables.

Arguments of $\exp$, $\log$, sine and similar mathematical functions are dimensionless (angles in radians are dimensionless). A cooling equation must therefore use a form such as $e^{-t/\tau}$, not $e^{-t}$ for dimensional time, unless a reference time scale is implicitly fixed and explicitly understood. Likewise logarithms of measured quantities should use ratios to reference quantities when the argument would otherwise carry dimensions.

### 14.6.3 Unit conversions in models

A common energy-storage error is mixing watts, kilowatts, seconds and hours. If a battery is charged at 2 kW for 30 minutes, the input energy is

$$
2\ \mathrm{kW}\times0.5\ \mathrm h=1\ \mathrm{kWh}.
$$

Using joules gives the same result:

$$
2000\ \mathrm W\times1800\ \mathrm s=3.6\times10^6\ \mathrm J.
$$

One kilowatt-hour is $3.6\times10^6$ joules. The conversion belongs in the model interface or unit system, not in an undocumented adjustment.

Likewise, requests per second and tokens per second are not interchangeable. To derive a work arrival rate from a request rate one needs the amount of work associated with each request. Under appropriate averaging assumptions, it may be approximated as request rate times expected work per request; burstiness and correlations may require more detail.

### 14.6.4 A dimensional check does not prove the model

Both

$$
d=\tfrac12at^2
\qquad\text{and}\qquad
d=7at^2
$$

are dimensionally valid displacement formulas. Only the first represents displacement from rest under constant acceleration.

Dimensional analysis constrains the *form* of admissible relationships. It does not determine all numerical constants, signs, nonlinear functions or mechanisms. These require theory, measurements or assumptions.

It is also possible to write a formally homogeneous but semantically meaningless equation: adding tokens to bytes without a conversion relationship is not meaningful even though both may be treated as counts.

---

## 14.7 Buckingham Pi theorem

When a phenomenon depends on many dimensional quantities, the dimensions can reduce the number of independent combinations that must be studied.

### 14.7.1 Simple example: a characteristic mechanical time

Suppose a characteristic oscillation time $P$ depends only on length $\ell>0$ and gravitational acceleration $g>0$. Assume a dimensionally invariant relation and no other relevant quantities.

Let

$$
P=C\ell^a g^b.
$$

The right-hand side has dimensions

$$
L^a(LT^{-2})^b=L^{a+b}T^{-2b}.
$$

Equating to $T$ gives $a+b=0$ and $-2b=1$, so $a=1/2$, $b=-1/2$. Hence

$$
P=C\sqrt{\ell/g}.
$$

The constant $C$ is dimensionless and is not determined by the dimensional argument.

For an ideal small-amplitude pendulum, the governing differential equation yields $C=2\pi$. At larger amplitudes the initial angle matters; it is a dimensionless variable, so the more complete relation can be written

$$
P\sqrt{g/\ell}=\Phi(\theta_0).
$$

Dimensional analysis cannot tell us the function $\Phi$. It also cannot tell us whether damping or other omitted factors should be included.

### 14.7.2 The theorem

Consider $n$ strictly positive dimensional variables $z_1,\ldots,z_n$. Suppose their dimension vectors are written relative to $r_0$ base dimensions, and the resulting $r_0\times n$ dimension matrix $D$ has rank $r$.

A physically meaningful relation that is invariant under rescaling the base units can, under the usual Buckingham Pi hypotheses, be expressed through $n-r$ independent dimensionless groups:

$$
\Phi(\Pi_1,\ldots,\Pi_{n-r})=0.
$$

Each group is a monomial of the form

$$
\Pi_j=\prod_{i=1}^n z_i^{a_{ij}}
$$

with exponent vector $a_j$ satisfying

$$
Da_j=0.
$$

By rank–nullity, $\dim\ker D=n-r$. A basis of the null space determines independent groups. They are not unique: different bases produce equivalent coordinates in log-space.

Strict positivity simplifies the use of arbitrary real powers and logarithms. For zero or signed variables one may need to handle signs, zero cases and domain restrictions separately.

### 14.7.3 Why the null space appears

Write the dimensions of $z_i$ as products of base dimensions with exponents $d_{ji}$. The product $\prod_i z_i^{a_i}$ has base-dimension exponents

$$
\sum_i d_{ji}a_i.
$$

For dimensionlessness every exponent must vanish. This is precisely $Da=0$.

For positive variables, set $v_i=\ln z_i$ using numerical values in chosen units. A unit rescaling changes the coordinate vector by a displacement in the range of $D^T$ (up to the sign convention for the rescaling factors). Every inner product $a^Tv$ with $Da=0$ remains unchanged under those displacements. Exponentiating yields the invariant product $\Pi$.

Conversely, an independent basis of $\ker D$ captures these invariant coordinates: two log-vectors with the same coordinates differ by a vector orthogonal to $\ker D$, hence in the range of $D^T$. This explains the dimensional reduction for relations invariant under unit changes. Full application assumes the chosen list includes all relevant variables and that no additional dimensional constants are hidden.

### 14.7.4 Worked example: drag scaling

Suppose drag force $F>0$ depends on fluid density $\rho>0$, speed $v>0$, characteristic length $\ell>0$ and dynamic viscosity $\mu>0$. The object shape is assumed fixed and other physical influences are deliberately omitted.

Their dimensions are

$$
[F]=MLT^{-2},\quad [\rho]=ML^{-3},\quad
[v]=LT^{-1},\quad[\ell]=L,\quad[\mu]=ML^{-1}T^{-1}.
$$

Using order $(F,\rho,v,\ell,\mu)$, the dimension matrix is

$$
D=\begin{bmatrix}
1&1&0&0&1\\
1&-3&1&1&-1\\
-2&0&-1&0&-1
\end{bmatrix}.
$$

Its rank is 3; one can verify that the columns corresponding to density, speed and length are linearly independent. Thus there are two independent dimensionless groups. Convenient choices are

$$
\Pi_1=\frac{F}{\rho v^2\ell^2},
\qquad
\Pi_2=\frac{\rho v\ell}{\mu}.
$$

Their exponent vectors are $(1,-1,-2,-2,0)^T$ and $(0,1,1,1,-1)^T$. Direct multiplication verifies that both lie in the null space and are independent.

The second group is the Reynolds number, ordinarily denoted $\mathrm{Re}$. If the dimensionless force is determined uniquely by $\mathrm{Re}$ in the specified regime, the relation becomes

$$
F=\rho v^2\ell^2\,\phi(\mathrm{Re}).
$$

We have reduced a five-variable relation to one between two dimensionless groups. An experiment can now focus on estimating $\phi$ rather than independently sampling every variable combination.

This is not a complete drag model. The function may depend on omitted shape parameters, compressibility, surface conditions or other effects. Fluid similarity requires the relevant dimensionless groups and boundary conditions to match, not merely Reynolds number in all circumstances.

### 14.7.5 Computational analogue: normalized load

Consider a homogeneous service model with offered work rate $\lambda$ and service rate $\mu>0$, both in tokens per second. Their ratio

$$
\rho=\lambda/\mu
$$

is dimensionless and expresses offered load relative to capacity.

If $\rho>1$ in a fluid model with continuously available fixed service and no rejection, workload accumulates whenever the positive balance persists. If $\rho<1$, excess capacity exists in the average rate sense; burstiness can still produce queues.

For queue capacity $Q_{\max}>0$ and time scale $\tau=Q_{\max}/\mu$, dimensionless groups include

$$
q/Q_{\max},\qquad t/\tau,\qquad\lambda/\mu.
$$

Scaling helps compare systems of different capacity. It does not make two heterogeneous workloads equivalent just because their average load ratio is the same.

---

## 14.8 Scaling and nondimensionalization

Dimensional analysis identifies admissible combinations. Nondimensionalization rewrites a chosen governing model in terms of dimensionless variables, revealing characteristic scales and parameter ratios.

### 14.8.1 General transformation

Suppose

$$
\frac{dx}{dt}=F(x,t;\theta).
$$

Choose positive reference state scale $X_0$ and time scale $\tau$. Let

$$
x=X_0 z,\qquad t=\tau s.
$$

Then by the chain rule,

$$
\frac{dx}{dt}=\frac{X_0}{\tau}\frac{dz}{ds}
$$

and

$$
\frac{dz}{ds}=\frac{\tau}{X_0}F(X_0z,\tau s;\theta).
$$

The scales should be physically or numerically meaningful. One may use characteristic capacity, equilibrium value, length, power, or response time. For vector states with distinct magnitudes or units, choose separate reference scales for each component.

### 14.8.2 Example: lumped thermal dynamics

Return to

$$
C\dot T=P-k(T-T_a).
$$

Assume constant ambient temperature $T_a$, constant $C,k>0$, and a nonnegative heating power input $P$. Let $P_0>0$ be a reference power, and choose

$$
\tau=C/k,\qquad
\Delta T_0=P_0/k.
$$

The time scale $\tau$ has units seconds, and $\Delta T_0$ has units kelvins. Define

$$
z=\frac{T-T_a}{\Delta T_0},\quad
s=t/\tau,\quad p(s)=P(\tau s)/P_0.
$$

Substituting,

$$
C\frac{\Delta T_0}{\tau}\frac{dz}{ds}
=P_0p-k\Delta T_0z.
$$

Both coefficients equal $P_0$, so

$$
\boxed{\frac{dz}{ds}=p(s)-z.}
$$

For constant $p$, the dimensionless equilibrium is $z^*=p$. Solving the original differential equation under constant input yields

$$
T(t)=T_a+\frac Pk+
\left(T(0)-T_a-\frac Pk\right)e^{-t/\tau}.
$$

The time scale determines how rapidly the temperature approaches equilibrium, while $P/k$ determines its steady temperature rise.

For example, take $C=1000$ J/K, $k=10$ W/K, $P=100$ W and $T_a=300$ K. Then $\tau=100$ s and the steady temperature is 310 K. Starting at 300 K, after one time constant the temperature rise is $10(1-e^{-1})\approx6.321$ K.

This simplified thermal model does not resolve hotspots, internal gradients, varying ambient conditions or temperature-dependent heat transfer. It is useful when a single lumped temperature state is adequate.

### 14.8.3 Logistic population as a scaling example

Consider

$$
\frac{dN}{dt}=rN\left(1-\frac NK\right),
$$

where $N$ is a continuous population approximation, $r>0$ is an intrinsic growth rate, and $K>0$ a carrying capacity. Set $x=N/K$ and $s=rt$. The equation becomes

$$
\frac{dx}{ds}=x(1-x).
$$

The two parameters disappear from the dimensionless evolution; they determine the scales at which solutions are interpreted. For this idealized model, populations with different $r,K$ but identical normalized initial population follow identical normalized trajectories.

If extra effects are added, e.g. a harvest rate or time-varying carrying capacity, new dimensionless parameters emerge. The scaling may expose which effects are small relative to others.

### 14.8.4 Scaling for numerical optimization

Suppose a model uses energy in joules with state values of $10^8$, and a probability varying between 0 and 1. A raw Euclidean norm of this vector is dominated by the numerical magnitude of energy, not necessarily its decision importance.

Define scaled variables $z=S^{-1}(x-x_{\mathrm{ref}})$ for a diagonal positive scaling matrix $S$. For a differentiable objective $J$,

$$
\nabla_z J=S^T\nabla_x J,
\qquad
H_z=S^TH_xS.
$$

The chain rule changes gradients and Hessians when coordinates change. Appropriate scaling can improve numerical conditioning, make tolerances comparable and assist interpretation. It does not change the physical optimum when all objectives and constraints are transformed consistently, but algorithms may follow different trajectories.

As an illustration, the quadratic $J(x)=10^6 x_1^2+x_2^2$ has Hessian condition number $10^6$. Set $x_1=10^{-3}z_1$, $x_2=z_2$. The transformed objective is $z_1^2+z_2^2$, whose Hessian condition number is 1. This ideal example shows the power of scaling, not a guarantee that diagonal scaling solves every ill-conditioned problem.

---

## 14.9 Relationships, closure and simplifying assumptions

### 14.9.1 The equation-counting trap

Suppose we know that a tank satisfies

$$
\dot V=q_{\mathrm{in}}-q_{\mathrm{out}}.
$$

If both flow rates are unknown functions, the equation is underdetermined. We need observations or additional relationships describing the inflow and outflow.

A **closure relation** expresses a quantity that is not specified by the conservation equation, often as a function of the state and parameters.

A simple linear outflow law might be

$$
q_{\mathrm{out}}=kV,
$$

where $k$ has units inverse time. For constant inflow $a$, the resulting closed model is $\dot V=a-kV$ with specified $V(0)$.

Without specifying the mechanism that relates outflow to the stored quantity, we cannot predict the trajectory.

Counting equations and unknowns is a starting diagnostic, not a solvability proof. A square system may be singular or inconsistent, and a nonlinear system may have multiple solutions. See Chapters 7 and 8.

### 14.9.2 Types of simplifying assumptions

Recognize whether an assumption:

- neglects a process (e.g., heat transfer through a minor path);
- treats a parameter as constant (e.g., efficiency independent of load);
- aggregates states (e.g., total workload instead of individual requests);
- replaces discreteness with continuity (e.g., fluid approximation);
- assumes equilibrium or stationarity;
- treats uncertain inputs as known or independent;
- linearizes a nonlinear response locally.

For each assumption ask: **what conclusion would change if it were false?**

A fixed capacity in a burst-response queue model may significantly distort predictions if actual throughput changes with cache pressure. On the other hand, a detailed hardware voltage model may be unnecessary if the question concerns queue length under an independently measured service trace.

### 14.9.3 Local linearization

For a smooth dynamical model $\dot x=F(x,u)$, suppose $(x^*,u^*)$ is an equilibrium, so $F(x^*,u^*)=0$.

Let $\delta x=x-x^*$ and $\delta u=u-u^*$. By Chapter 12,

$$
\delta\dot x=A\delta x+B\delta u+
o(\|(\delta x,\delta u)\|),
$$

where

$$
A=J_xF(x^*,u^*),\qquad B=J_uF(x^*,u^*).
$$

The linear model describes small perturbations near this operating point. It may be much easier to analyze using eigenvalues and linear algebra.

For $\dot x=r x(1-x/K)$, the derivative is $F'(x)=r(1-2x/K)$. At $x^*=K$, the local linearized deviation satisfies $\delta\dot x\approx-r\delta x$. At $x^*=0$, it satisfies $\delta\dot x\approx r\delta x$. The two operating points have different local behavior.

Full equilibrium and stability analysis is the subject of Chapters 15–17. A local approximation is not a global prediction of nonlinear motion.

### 14.9.4 Time-scale separation

Consider a coupled model

$$
\varepsilon \frac{dx}{ds}=f(x,y),\qquad
\frac{dy}{ds}=g(x,y),
$$

where $s$ is dimensionless time and $0<\varepsilon\ll1$. The $x$ variable may respond much faster than $y$.

A possible simplified model sets $f(x,y)=0$ and uses a branch $x=h(y)$, leaving

$$
\frac{dy}{ds}=g(h(y),y).
$$

Small $\varepsilon$ alone is not sufficient to justify this reduction. The fast dynamics must approach the chosen equilibrium branch under suitable conditions, and initial transients, branch loss and instability may matter. Treat this as a modelling hypothesis requiring analysis.

For an inference workload model, a fast kernel execution effect may be approximated by average processing capacity over a slower queue horizon, provided the average remains valid when state and policy change.

### 14.9.5 Model hierarchy

Rather than build one enormous model, construct a family of increasing fidelity:

| Level | Runtime representation | Questions it can address |
|---|---|---|
| 0 | Constant capacity, aggregate arrivals | Is average offered work above capacity? |
| 1 | Time-varying fluid backlog | How quickly does a burst form and drain? |
| 2 | Discrete arrivals and service, finite buffer | How much work is rejected or unfinished? |
| 3 | Requests with sizes, deadlines and active cache | How do scheduling decisions affect completion metrics? |
| 4 | Calibrated hardware and system simulator | How do modeled kernel, memory and policy choices interact? |

Compare overlapping quantities between levels. Level 0 can provide sanity checks for Level 4. A discrepancy reveals a mechanism to investigate, not necessarily a defect: a finer model may include behavior the coarse one deliberately omits.

A model hierarchy provides a useful research method: analyze a minimal model for intuition, extend it only when necessary, and document the additional hypotheses.

---

## 14.10 From a system model to a mathematical decision problem

It is important to separate the system equations from the preference criterion. The system does not naturally seek our objective unless a suitable control mechanism makes it do so.

### 14.10.1 Static optimization template

A generic constrained optimization model is

$$
\begin{aligned}
\min_{x\in X}\quad &J(x;\theta)\\
\text{subject to}\quad &h(x;\theta)=0,\\
&g(x;\theta)\le0.
\end{aligned}
$$

Here $x$ represents decisions, $\theta$ parameters, $X$ a domain, $J$ the objective, $h$ equality constraints and $g$ inequality constraints (componentwise).

Before selecting an algorithm, ask whether the feasible set is nonempty, bounded or closed; whether the objective is continuous; whether decisions are discrete or continuous; and whether the problem is convex.

These mathematical properties affect existence and solvability. For continuous $J$ on a nonempty compact feasible set, a global minimum exists by the extreme value theorem. Existence does not imply efficient computation.

### 14.10.2 Worked example: allocation of homogeneous work

Suppose identical work can be divided between two workers. At the time scale of interest, worker 1 can process at most 60 work units and worker 2 at most 50. We need to complete 80 units.

Let $x_1,x_2$ represent assigned work. Use the illustrative convex cost

$$
J(x_1,x_2)=2x_1^2+x_2^2
$$

in normalized cost units. The coefficients incorporate the corresponding inverse squared work-unit scale.

The model is

$$
\min J(x_1,x_2)
\quad\text{s.t.}\quad
x_1+x_2=80,\quad0\le x_1\le60,\quad0\le x_2\le50.
$$

Eliminate $x_2=80-x_1$. The feasible interval is $30\le x_1\le60$ and

$$
J(x_1)=2x_1^2+(80-x_1)^2
=3x_1^2-160x_1+6400.
$$

Its unconstrained stationary point is $x_1=80/3\approx26.67$, outside the feasible interval. The derivative is positive throughout $[30,60]$, so the constrained optimum is $x_1=30,x_2=50$, with cost $4300$. This conclusion is certified by the one-dimensional expression.

If work units represent indivisible jobs, an integer domain must be specified. Our particular solution happens to have integer components, but one cannot generally rely on this.

### 14.10.3 Dynamic decisions

For a finite time horizon, a general deterministic formulation is

$$
\begin{aligned}
\min_{u_0,\ldots,u_{N-1}}\quad &
\sum_{k=0}^{N-1}c_k(x_k,u_k)+c_N(x_N)\\
\text{s.t.}\quad&
x_{k+1}=F_k(x_k,u_k,w_k),\\
&u_k\in U_k(x_k),\\
&x_0\text{ given}.
\end{aligned}
$$

The stage costs and terminal cost have the same units. For a continuous cost rate sampled across time, multiply by $\Delta t$ when defining $c_k$.

The terminal term matters because a finite horizon can create artificial incentives. For example, an energy optimizer that ends with an empty battery may appear cheaper simply because it consumed initially stored energy. Requiring equal terminal energy or valuing terminal energy can improve comparability.

If disturbances are not known beforehand, choosing all decisions using their realized future values is a clairvoyant offline formulation. A deployable policy must use available information:

$$
u_k=\pi_k(\mathcal I_k),
$$

where $\mathcal I_k$ is the observation history or sufficient state information available at decision time.

This distinction between decisions chosen with perfect hindsight and nonanticipative policies is central to sequential decision-making.

### 14.10.4 Multiobjective formulation

In practice, latency, energy, throughput, fairness and risk may conflict. A weighted objective

$$
J=\alpha_1 L+\alpha_2 E-\alpha_3 R
$$

might penalize latency $L$, energy $E$, and reward throughput $R$. The coefficients must convert quantities to comparable objective units or operate on explicitly normalized quantities.

Choosing weights expresses preferences. It does not emerge automatically from the mathematics.

An alternative is to minimize one quantity subject to bounds on the others, such as energy minimization subject to a latency requirement and minimum completed throughput. A third approach studies nondominated tradeoffs (the Pareto frontier). A choice is Pareto efficient when no feasible choice improves at least one objective without worsening any other.

These ideas become systematic in Volume II. Here the important lesson is that objective design affects optimum selection just as much as the solver.

### 14.10.5 Hard constraints and penalties

Physical capacity, authorization boundaries and required service limits must not be confused with soft preference terms.

Suppose memory usage $m(x)$ must satisfy $m(x)\le M$. Replacing the constraint with a finite penalty

$$
\min_x J(x)+\beta\max(0,m(x)-M)^2
$$

does not generally guarantee feasibility. A large objective improvement may outweigh the penalty. Some penalty methods can approach constrained solutions under appropriate conditions, but the final executable decision must independently satisfy required constraints.

Model infeasibility is meaningful information. If requested demand exceeds service capacity and dropping work is forbidden, the model may have no feasible trajectory meeting all deadlines. Returning a number by silently relaxing constraints obscures that conclusion.

---

## 14.11 Parameter estimation and identifiability

A mechanistic equation may describe the structure of a system but contain unknown constants. Estimating those constants requires observations that actually inform them.

### 14.11.1 Forward and inverse problems

A forward problem predicts observations given parameters:

$$
y_i=h_i(\theta)+\epsilon_i.
$$

Here $h_i$ may be a direct formula or the result of a simulator run under specified experimental inputs. The inverse problem estimates $\theta$ from $y_i$.

A common estimator minimizes weighted squared residuals:

$$
\widehat\theta\in\arg\min_{\theta\in\Theta}
\frac12\sum_{i=1}^m w_i(h_i(\theta)-y_i)^2,
$$

where weights are nonnegative and have appropriate scales. If observations have different units, a reference standard deviation or error tolerance can help normalize them.

This objective alone does not guarantee that the estimated parameters are unique or physically realistic. The domain $\Theta$, model structure and data design matter.

### 14.11.2 Worked example: estimating service time

Let measured work processing time $\ell$ depend on work size $n$ through a simple affine model

$$
\ell(n)=a+bn.
$$

Here $a$ is fixed setup time (seconds) and $b$ is seconds per work unit. Given synthetic data

| Work units $n$ | Time $\ell$ (s) |
|---:|---:|
| 1 | 0.30 |
| 2 | 0.50 |
| 3 | 0.69 |
| 4 | 0.91 |

we wish to fit $a,b$.

The least-squares residual vector is $A\theta-y$, with rows $(1,n_i)$ in $A$ and $\theta=(a,b)^T$. The normal equations are

$$
\begin{bmatrix}4&10\\10&30\end{bmatrix}
\begin{bmatrix}a\\b\end{bmatrix}
=\begin{bmatrix}2.4\\7.01\end{bmatrix}.
$$

Solving yields $b=0.202$ s/work unit and $a=0.095$ s. Predictions are $0.297,0.499,0.701,0.903$ seconds. Residuals are $-0.003,-0.001,0.011,-0.007$ seconds and sum to zero. The residual squared sum is $0.000180$ s².

For latency prediction this model may be useful in the work-size range observed. It has not established that the relationship is affine for a much larger job or when hardware concurrency differs.

### 14.11.3 Structural identifiability

A parameter vector is globally identifiable for a specified ideal observation setup if distinct parameter values cannot produce identical observations under that setup. Formally, if $H(\theta_1)=H(\theta_2)$ implies $\theta_1=\theta_2$ on the parameter domain.

Consider

$$
y(t)=\alpha\beta t.
$$

Perfect observations for arbitrarily many $t$ values can determine the product $\alpha\beta$, but not generally $\alpha$ and $\beta$ separately. Every positive scaling $c$ gives the same output for $(c\alpha,\beta/c)$.

No numerical optimizer can uniquely recover information that the model and observations do not contain.

This is structural non-identifiability under the specified measurement model, not a failure caused by noisy data.

### 14.11.4 Local identifiability and Jacobian rank

For a differentiable observation map $H:\mathbb R^p\to\mathbb R^m$, first-order changes satisfy

$$
H(\theta+\delta\theta)-H(\theta)\approx J_H(\theta)\delta\theta.
$$

If $H$ is $C^1$ near an interior point and $J_H$ has full column rank there, one can select $p$ output coordinates with nonsingular Jacobian. The inverse function theorem yields local injectivity of that submap, and therefore of $H$ near the point.

A rank-deficient Jacobian indicates a direction invisible to first order. It does not by itself prove global or even local non-identifiability: the scalar map $H(\theta)=\theta^3$ is injective but has zero derivative at zero.

For $y_i=\alpha\beta t_i$,

$$
J_H=\begin{bmatrix}
\beta t_1&\alpha t_1\\
\vdots&\vdots\\
\beta t_m&\alpha t_m
\end{bmatrix}.
$$

The columns are proportional, so the matrix has rank at most one. The product invariance establishes the actual non-identifiability, and the Jacobian explains the first-order structure.

### 14.11.5 Practical identifiability

A parameter may be uniquely determined with ideal data but very difficult to estimate from noisy finite observations. This is practical identifiability.

In the affine service-time example, if all work sizes $n_i$ are nearly identical, the columns of $A$ are nearly proportional. The slope $b$ becomes sensitive to small errors.

For independent observations with equal weights, the two-column design matrix has

$$
\det(A^TA)=m\sum_i n_i^2-\left(\sum_i n_i\right)^2
=m\sum_i(n_i-\bar n)^2.
$$

If all $n_i$ are identical, the determinant vanishes. If they are tightly clustered compared with their magnitude, the problem may be poorly conditioned. Sampling a range of work sizes improves the information available about the slope, provided the affine model remains appropriate.

Singular values of the sensitivity or design matrix are useful diagnostics. Small singular values indicate parameter directions that make only small changes to the measured outputs in the chosen scales.

### 14.11.6 Thermal-model identifiability

Suppose a thermal step experiment begins at ambient temperature with known constant power $P$. The model predicts

$$
\Delta T(t)=\frac Pk(1-e^{-kt/C}).
$$

At equilibrium, the temperature rise gives $P/k$, allowing $k$ to be estimated if $P$ is known. It does not by itself determine $C$. The transient time scale $\tau=C/k$ provides additional information about $C$.

At very early times,

$$
\Delta T(t)\approx (P/C)t,
$$

so the initial slope primarily identifies $C$. At very late times the response is nearly insensitive to $C$.

Collecting transient and steady-state measurements under controlled conditions can make both parameters more informative. A more realistic model with multiple thermal states requires additional experimental design and may introduce ambiguity among parameters.

### 14.11.7 Estimation is not validation

After fitting parameters, evaluating error on the same observations only measures fit. A flexible model can match training data without predicting held-out conditions. To evaluate intended use, preserve independent test data, use chronological separation for time series where appropriate, and examine residuals by operating regime.

A parameter value is a solution within the chosen model. It should not automatically be interpreted as the true physical constant of a more complex system.

---

## 14.12 Sensitivity and uncertainty

Modelling requires an honest account of what is known, what is estimated and what remains uncertain.

### 14.12.1 Local parameter sensitivity

Let $y=f(\theta)$ be a scalar prediction. For a small perturbation,

$$
f(\theta+\delta\theta)-f(\theta)
\approx \nabla f(\theta)^T\delta\theta.
$$

The derivative measures local effect in the specified coordinates. A sensitivity may be large because variables use very small units, so normalized sensitivities can help compare scales.

For nonzero $\theta_i$ and $f(\theta)$, the dimensionless elasticity is

$$
S_i=\frac{\theta_i}{f(\theta)}\frac{\partial f}{\partial\theta_i}.
$$

For a positive quantity with a positive parameter, $S_i$ approximates the fractional output change per fractional parameter change, with other parameters fixed.

Example: if a thermal equilibrium rise is $\Delta T=P/k$,

$$
S_P=1,\qquad S_k=-1.
$$

Increasing $P$ by 1% locally raises the rise by 1%, while increasing $k$ by 1% locally reduces it by about 1%. For finite changes, the exact relationship need not be linear: replacing $k$ by $1.1k$ changes the output by a factor $1/1.1$, approximately a 9.09% reduction.

### 14.12.2 Sensitivity of trajectories

Suppose

$$
\dot x=F(x,t;\theta),\quad x(0)=x_0(\theta).
$$

Under appropriate smoothness and differentiability of the solution with respect to parameters, the sensitivity matrix $S(t)=\partial x(t)/\partial\theta$ satisfies

$$
\dot S=J_xF\,S+J_\theta F,\qquad S(0)=J_\theta x_0.
$$

Derive this by differentiating the original differential equation with respect to $\theta$ and applying the chain rule. A parameter can influence the trajectory both directly through $F$ and indirectly through the state.

For the scalar model $\dot x=-kx$ with $x_0$ independent of $k$, the solution is $x(t)=x_0e^{-kt}$ and sensitivity $S(t)=-tx_0e^{-kt}$. Substitution verifies $\dot S=-kS-x$ and $S(0)=0$.

This kind of sensitivity equation supports calibration and control design. Its validity near switching boundaries or nonsmooth constraints requires additional analysis.

### 14.12.3 Sources of uncertainty

| Source | Example |
|---|---|
| Parameter uncertainty | Unknown effective service capacity |
| Input uncertainty | Future request arrivals or renewable generation |
| Measurement uncertainty | Noisy latency or energy readings |
| Structural/model discrepancy | Simplified queue omits active request states |
| Numerical error | Finite time step or incomplete solver |

Sometimes uncertainty is described as aleatory (variability) or epistemic (limited knowledge). The boundary depends on the model and information available. A workload may appear random because the underlying client state is unobserved. Treating a process as stochastic is a representation choice, not proof that it is fundamentally random.

### 14.12.4 Interval and scenario analysis

Suppose that for a certain buffer the incoming rate is known only to lie in $[90,120]$ tokens/s and capacity in $[100,110]$ tokens/s. In a fluid balance away from an empty queue,

$$
r=\lambda-\mu\in[-20,20]\ \text{tokens/s}.
$$

This bound follows from interval endpoints. Some scenarios drain workload; others accumulate it. A prediction based on one midpoint would miss the possibility of overload.

If arrival and capacity vary together, the rectangular uncertainty set may contain combinations that never occur. It remains a conservative bound if it contains all feasible pairs, but dependence information can tighten it.

Under uncertainty, scenario evaluation can compare outcomes over selected possible input paths. It does not automatically establish a worst-case guarantee unless the scenario set exhausts the specified uncertainty set or a valid bound covers omitted scenarios.

### 14.12.5 A first-order uncertainty approximation

If a random parameter vector has mean $\bar\theta$ and covariance $\Sigma$, a local linearization gives

$$
f(\theta)\approx f(\bar\theta)+g^T(\theta-\bar\theta),
\quad g=\nabla f(\bar\theta).
$$

The approximate output variance is

$$
\operatorname{Var}(f(\theta))\approx g^T\Sigma g.
$$

This follows by expanding the variance of the linear term. It assumes the linear approximation adequately represents relevant fluctuations; strong nonlinearity, heavy tails, constraints or branching can invalidate it.

We introduce covariance here only as a preview. Chapters 18–19 and Volume III will develop uncertainty, dependence and probabilistic convergence rigorously.

### 14.12.6 Robustness versus precision

A policy that performs very well for a single estimated parameter value can perform poorly when the estimate changes slightly. It may be preferable to evaluate decisions over a range of plausible models.

For objectives $J(x,\theta)$ with $\theta$ in uncertainty set $\Theta$, a robust formulation could be

$$
\min_{x\in X}\sup_{\theta\in\Theta}J(x,\theta).
$$

If feasibility also depends on $\theta$, the relevant constraints must be enforced in the specified way over the uncertainty set. This formulation differs from minimizing expected cost and from optimizing under a nominal parameter. The uncertainty set itself is a modelling decision.

Robust optimization is developed in a later volume. Here we emphasize the distinction: an uncertain model is not repaired solely by selecting a more accurate numerical solver.

---

## 14.13 Verification, validation and model criticism

A numerical result can be wrong in at least three different ways: the equations do not represent the intended system, the algorithm solves those equations inaccurately, or the implementation fails to follow the algorithm.

### 14.13.1 Verification

Verification asks whether we solved the specified mathematical problem correctly.

Examples include:

- checking dimensions and sign conventions;
- deriving an analytical solution for a simplified case;
- testing conservation identities and state invariants;
- comparing independent implementations;
- checking time-step convergence;
- controlling residuals and numerical error;
- testing edge cases, such as zero arrivals, empty storage or zero capacity.

An exact accounting identity should hold at every discrete event when the implementation is faithful to its specified balance. Approximate continuous integration should satisfy a justified error tolerance.

A simulation that passes thousands of randomized conservation tests is more trustworthy with respect to that property, but those tests do not establish that its service model matches a real accelerator.

### 14.13.2 Validation

Validation asks whether the model represents the real system adequately for its purpose.

For a runtime workload model, relevant observations might include arrival counts, token lengths, service completions, queue occupancy, memory usage, scheduling decisions and latency. Model outputs must be compared with measurements using the same units, time windows and semantics.

For example, measured request completion latency is not identical to the waiting time inferred from total token backlog. If the model predicts only backlog, validation should first compare backlog. To make claims about latency distributions, extend the model or establish a justified relationship.

Validation is always relative to operating conditions and intended use. A model can be adequate for energy planning yet inadequate for deadline scheduling.

### 14.13.3 A reproducible validation protocol

1. Specify the intended decision and tolerable model error.
2. Determine what can actually be measured and how measurements are timestamped.
3. Define calibration and independent evaluation datasets.
4. Include steady, transient, near-saturation and boundary cases relevant to the intended use.
5. Select error metrics appropriate to the output.
6. Compare against simple baseline models.
7. Examine where residuals are structured rather than only their aggregate magnitude.
8. Document excluded mechanisms, input ranges and failure conditions.
9. Re-evaluate when hardware, workload, implementation or environment changes.

For time-dependent data, random splitting may leak later operating regimes into training. A chronological or regime-aware split is often more informative for forecasting under workload changes, depending on the question.

### 14.13.4 Error metrics and intended use

Suppose observations are $y_i$ and predictions are $\widehat y_i$. Useful summaries include

$$
\operatorname{MAE}=\frac1n\sum_i|\widehat y_i-y_i|,
$$

$$
\operatorname{RMSE}=
\sqrt{\frac1n\sum_i(\widehat y_i-y_i)^2},
$$

$$
E_{\max}=\max_i|\widehat y_i-y_i|.
$$

All have the same units as the output. RMSE emphasizes larger errors more than MAE; the sampled maximum reflects the worst observed discrepancy.

A small aggregate error may hide systematic underprediction under overload. Plot or tabulate residuals against utilization, sequence length, time and configuration. If the application is sensitive to tail events, measure relevant tail metrics on an appropriate sample and report uncertainty. A finite-sample maximum does not establish the worst possible error.

### 14.13.5 Manufactured or exact test solutions

For a differential equation $\dot x=f(x,t)$, verification can use a test law with known solution. For example $\dot x=-kx$ with $x(0)=x_0$ has exact solution $x_0e^{-kt}$. Compare a numerical integration method at decreasing time steps and observe its convergence order.

A more general manufactured solution chooses a desired smooth trajectory and constructs a forcing term so it satisfies the equations. This isolates numerical implementation error. The manufactured problem need not represent an actual system to be useful for verification.

Validation requires independently obtained real or appropriately justified reference observations. A synthetic test cannot substitute for that.

### 14.13.6 When to reject or revise a model

If predictions systematically violate observations, do not immediately increase model complexity or tune parameters until the discrepancy vanishes.

First check:

- data collection semantics and units;
- initialization and boundary conditions;
- whether the solver converged;
- whether an assumption fails in a particular regime;
- whether hidden variables or feedback are important;
- whether parameters are identifiable;
- whether the model's original intended use differs from the new task.

Some discrepancy is expected. The key question is whether it affects the decisions or explanations the model supports.

---

## 14.14 Case study I — battery energy storage

We now apply the modelling cycle to four systems. The first is a simplified energy-storage asset.

### 14.14.1 System, question and boundary

We wish to estimate stored energy and determine whether a proposed sequence of charging and discharging powers is feasible over several time intervals. The boundary includes the battery as an energy store, with external electrical power flows crossing the boundary. We ignore internal electrochemical state, temperature, state-of-health evolution and voltage dynamics.

This model is educational and unsuitable for designing or operating an actual battery without device-specific limits, protective controls and engineering validation.

### 14.14.2 Variables and equations

Define:

- $E_k$: stored energy at the beginning of interval $k$ (kWh);
- $\Delta t$: duration of each interval (h);
- $p_k^c,p_k^d$: external charging and discharging powers (kW), both nonnegative;
- $\eta_c,\eta_d\in(0,1]$: charging and discharging efficiencies;
- $E_{\min},E_{\max}$: allowable energy range (kWh);
- $P^c_{\max},P^d_{\max}$: charging and discharging power bounds (kW).

The charging efficiency means only $\eta_c p^c_k\Delta t$ reaches storage. The discharge efficiency means delivering $p_k^d\Delta t$ externally removes $p_k^d\Delta t/\eta_d$ from storage.

Ignoring standby losses, the balance is

$$
\boxed{
E_{k+1}=E_k+
\eta_c p_k^c\Delta t-\frac{p_k^d}{\eta_d}\Delta t.
}
$$

For nonnegative controls, require

$$
E_{\min}\le E_k\le E_{\max},\quad
0\le p_k^c\le P^c_{\max},\quad
0\le p_k^d\le P^d_{\max}.
$$

A model may prohibit simultaneous charging and discharging by $p_k^cp_k^d=0$ or a binary operating mode. Omitting this restriction is a relaxation and may admit unrealistic simultaneous flows, depending on the objective and system.

### 14.14.3 Worked feasible trajectory

Let $E_0=5$ kWh, $E_{\min}=1$, $E_{\max}=10$, $\Delta t=1$ h, $\eta_c=\eta_d=0.9$, and both power limits 3 kW.

Use the following hypothetical schedule:

| Step | Charge power (kW) | Discharge power (kW) | Stored energy afterward (kWh) |
|---:|---:|---:|---:|
| 0 | 2 | 0 | 6.8 |
| 1 | 0 | 1.8 | 4.8 |
| 2 | 3 | 0 | 7.5 |
| 3 | 0 | 2.7 | 4.5 |

Total external energy received is 5 kWh. Total energy delivered is 4.5 kWh. Charging losses total $5(1-0.9)=0.5$ kWh. Discharging removes 5 kWh from the battery and delivers 4.5 kWh externally, corresponding to another 0.5 kWh loss.

Check the total balance:

$$
E_4=E_0+5-4.5-0.5-0.5=4.5.
$$

Every state lies in the allowed interval. Stating the efficiency model in terms of external energy flows makes it possible to identify both losses and storage changes unambiguously.

### 14.14.4 Feasible action limits and cost

Given current energy $E$, the maximum charge power permitted by the energy upper bound over one time interval is

$$
p^c\le\min\left(P^c_{\max},
\frac{E_{\max}-E}{\eta_c\Delta t}\right)
$$

when discharge is zero. Similarly,

$$
p^d\le\min\left(P^d_{\max},
\frac{\eta_d(E-E_{\min})}{\Delta t}\right)
$$

when charge is zero. These follow by rearranging the balance equation. They are simple examples of state-dependent feasible action sets.

If $E=9.5$ kWh and the charging power limit is 3 kW, with $\eta_c=0.9$ and $\Delta t=1$ h, only $0.5/0.9\approx0.556$ kW may be charged within this simplified model. Clipping stored energy afterward to 10 kWh while pretending 3 kW entered would violate the accounting unless the rejected energy or losses were explicitly recorded.

For a hypothetical microgrid with nonnegative load $L_k$, nonnegative renewable generation $R_k$, and external grid purchases $g_k\ge0$, define a balance

$$
g_k+R_k^{\mathrm{used}}+p_k^d=L_k+p_k^c,\qquad
0\le R_k^{\mathrm{used}}\le R_k.
$$

A dispatch model can minimize an illustrative purchased-energy cost $\sum_k c_k g_k\Delta t$, with given price per kWh $c_k$, subject to storage and grid constraints and any chosen terminal-energy condition. It must explicitly account for renewable curtailment and whether export is allowed.

The balance equation specifies the physical accounting; the objective specifies what to prefer. This is an example of mathematical energy modelling, not a recommendation about an actual energy asset or financial transaction.

### 14.14.5 Validation plan

To validate this storage equation for a given application, collect measurements of external energy flows and stored-energy estimates under different powers and operating conditions. Check accumulated energy discrepancies, accuracy near boundaries, and whether constant efficiency is sufficient for the intended horizon. A battery model that omits degradation cannot quantify long-term asset wear unless an additional degradation relation is established and validated.

---

## 14.15 Case study II — population growth

Population models illustrate how changing the assumed mechanism changes both mathematical form and long-term predictions.

### 14.15.1 Start from a balance

Let $N(t)$ be population size, represented continuously for this example. If births occur at total rate $B(N)$ and deaths at total rate $D(N)$, with net migration rate $M(t)$,

$$
\dot N=B(N)-D(N)+M(t).
$$

The population balance does not tell us the rate functions. Different assumptions produce different models.

### 14.15.2 Exponential growth

Assume births and deaths are proportional to population, and migration is zero:

$$
B=bN,\quad D=dN,\quad r=b-d.
$$

Then $\dot N=rN$. With $N(0)=N_0>0$, separation of variables gives

$$
N(t)=N_0e^{rt}.
$$

The rate $r$ is net growth per unit time. If $r>0$, the doubling time is $\ln2/r$. If $r<0$, the model predicts exponential decline. Neither model accounts for limits in resources, changing conditions or age distribution.

### 14.15.3 Logistic growth

Introduce a density-dependent reduction of the net growth rate:

$$
\dot N=rN(1-N/K),\qquad r,K>0.
$$

For $0<N_0<K$, separate variables and integrate:

$$
\int\frac{dN}{N(1-N/K)}=rt+C.
$$

The partial fraction identity

$$
\frac1{N(1-N/K)}=\frac1N+\frac1{K-N}
$$

gives $\ln(N/(K-N))=rt+C$. Solving,

$$
N(t)=\frac{K}{1+(K/N_0-1)e^{-rt}}.
$$

The same explicit expression is valid for $N_0>0$ beyond $K$ for nonnegative time, as can be verified directly from the differential equation. The special initial state $N_0=0$ is an equilibrium.

The net growth rate $rN(1-N/K)$ is nonnegative on $[0,K]$, zero at both endpoints, and maximized at $N=K/2$ because differentiating gives $r(1-2N/K)=0$. Its maximum value is $rK/4$.

This does not imply growth rate or carrying capacity is necessarily constant in real ecosystems. The chosen nonlinear mechanism is a modelling hypothesis.

### 14.15.4 Compare predictions

Let $N_0=100$, $r=0.2$ yr$^{-1}$ and $K=1000$. The exponential and logistic models predict:

| Years | Exponential | Logistic |
|---:|---:|---:|
| 0 | 100.00 | 100.00 |
| 5 | 271.83 | 231.97 |
| 10 | 738.91 | 450.85 |
| 20 | 5459.82 | 858.49 |

The predictions differ increasingly with time. For $N/K\ll1$, the logistic rate approximately equals $rN$, explaining why both can describe low-density growth. Closer to capacity, their mechanisms differ.

Observations restricted to the earliest period may poorly identify $K$. A long-term forecast made by fitting early exponential growth has very different assumptions from a logistic forecast. Fitting accuracy alone over a narrow range cannot settle the choice.

### 14.15.5 Extension through discretization

Using forward Euler with time step $h$,

$$
N_{k+1}=N_k+hrN_k(1-N_k/K).
$$

This is a numerical approximation to the continuous-time model. It is not identical to adopting a discrete population-growth law as a fundamental model.

Large steps may produce negative populations or oscillations even when the exact continuous solution is nonnegative and monotone. For verification, compare Euler trajectories against the exact logistic solution and examine how error decreases with resolution.

The mathematical properties of discrete dynamical systems and their possible qualitative differences are developed in Chapter 15.

---

## 14.16 Case study III — inference workloads and scheduling

This case is closely aligned with inference execution policy research. We start at the lowest useful level of abstraction: aggregate workload accounting and finite capacity. All numerical values are fictional.

### 14.16.1 Model specification

Consider one worker dividing time into equal one-second slots. Let

- $Q_k$: work waiting at the start of slot $k$ (tokens of modeled work);
- $A_k$: offered work arriving at the start of the slot;
- $C_k$: maximum service work that can be completed in the slot;
- $B$: maximum workload buffer;
- $R_k$: rejected work at admission;
- $D_k$: completed work during service.

In this aggregate model, admission occurs before service. We count all admitted work, including work processed during the slot, against the instantaneous buffer limit before service.

It follows that

$$
W_k=\min(B,Q_k+A_k),
$$

$$
R_k=Q_k+A_k-W_k,
$$

$$
D_k=\min(W_k,C_k),
$$

$$
\boxed{Q_{k+1}=W_k-D_k=Q_k+A_k-R_k-D_k.}
$$

All quantities are nonnegative. If $Q_0\le B$, then $0\le Q_k\le B$ by construction.

This event ordering is a substantive assumption. If work can be serviced before admission, or arrives throughout the slot, rejection and backlog trajectories may differ. A correct simulator of one order is not a correct simulator of every order.

### 14.16.2 Numerical trace

Set $B=15$, $C_k=6$ for every slot, $Q_0=0$, and arrivals $(4,8,12,2,0)$.

| Slot $k$ | Starting queue | Arrivals | Rejected | Completed | Ending queue |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 4 | 0 | 4 | 0 |
| 1 | 0 | 8 | 0 | 6 | 2 |
| 2 | 2 | 12 | 0 | 6 | 8 |
| 3 | 8 | 2 | 0 | 6 | 4 |
| 4 | 4 | 0 | 0 | 4 | 0 |
| **Total** | | **26** | **0** | **26** | |

Apply the cumulative identity

$$
Q_N-Q_0=\sum_{k=0}^{N-1}A_k-\sum_{k=0}^{N-1}R_k-\sum_{k=0}^{N-1}D_k.
$$

Both sides equal zero. Had the buffer been 10 instead of 15, slot 2 would admit only eight of the twelve incoming work units (given two existing units), rejecting four. The remainder of the trace has end queues $0,2,4,0,0$ and total completions 22. Conservation holds again.

A real runtime normally rejects or admits requests, not arbitrary fractions of work. Partial work rejection here is an explicit fluid-like abstraction, not a concrete request admission algorithm.

### 14.16.3 Capacity and overload

Without a finite buffer, the model reduces to

$$
Q_{k+1}=\max(0,Q_k+A_k-C_k).
$$

If $A_k=a$, $C_k=c$ are constant and $a>c$, then $Q$ grows by $a-c$ per slot. If $a<c$, any backlog drains until zero, and capacity may remain unused thereafter.

Even if average arrival work is below average service ability, the temporal pattern matters. Compare two-step arrivals $(6,6)$ and $(12,0)$ with capacity six per step. Their total work is identical, but the second produces a temporary backlog of six units. Mean utilization is insufficient to predict peak occupancy.

If capacity depends on active sequences, token sizes, memory allocation or policy, write $C_k=C(x_k,u_k,w_k;\theta)$. This service relation is a closure law. It must be estimated or justified; it cannot be inferred from the queue identity alone.

### 14.16.4 Occupancy cost and latency

An aggregate backlog cost might be

$$
J_Q=\sum_{k=1}^N Q_k\Delta t.
$$

Its units in this model are tokens·seconds. This is a workload holding-cost proxy, not mean request latency. In a request-count model, integrating the number of requests present gives accumulated time spent in the system over the observation window, with careful treatment of boundary arrivals and departures. The two interpretations must not be confused.

To estimate latency percentiles, prefill and decode completion timing, or fairness, a richer simulator should track each request and define the measurement conventions (arrival, first token, completion, cancellation, etc.). The aggregate model cannot reconstruct request-level metrics that it never represented.

### 14.16.5 Add a policy-switching objective

Suppose the worker has two capacity modes $u_k\in\{0,1\}$ with capacities $C(0),C(1)$. An illustrative objective in common abstract cost units is

$$
J(\pi)=\sum_{k=0}^{N-1}
\left[c_QQ_{k+1}\Delta t+c_RR_k+c_u(u_k)\Delta t+
K\mathbf1\{u_k\ne u_{k-1}\}\right]
+c_TQ_N.
$$

The coefficients convert backlog, rejected work, mode cost rate and switching events into comparable costs; $c_T$ gives a cost per unit of unfinished work. The indicator equals one when the mode changes. Initial mode $u_{-1}$ must be specified.

If switching also delays processing, adjust capacity or introduce a delay state explicitly; a penalty alone does not alter completed work. Avoid counting the same physical loss twice unless the terms represent genuinely distinct consequences.

The policy $\pi$ maps available information to an action. Evaluating a finite set of predeclared schedules on a known trace is an offline comparison; a policy deployed under unknown future arrivals must obey the information constraints discussed in Section 14.10.

### 14.16.6 Compare three toy schedules

Use the arrivals $(4,8,12,2,0)$, buffer 10, initial queue zero, initial mode 0, capacities $C(0)=4$, $C(1)=8$, and the hypothetical cost

$$
J=\sum_k (Q_{k+1}+5R_k+2u_k+3\mathbf1\{u_k\ne u_{k-1}\})+2Q_N.
$$

These are normalized costs for one-second slots, not measured latency or energy units.

**Always low mode:** End queues $(0,4,6,4,0)$, rejected work $(0,0,6,0,0)$, no switches. The total cost is $14+30=44$.

**Always high mode:** End queues $(0,0,2,0,0)$, rejected work $(0,0,2,0,0)$, one switch at the beginning. The cost is $2+10+10+3=25$.

**Threshold mode:** Choose high mode if $Q_k+A_k>6$, assuming current arrivals are observable before the decision; otherwise choose low. The modes are $(0,1,1,0,0)$, end queues $(0,0,2,0,0)$, rejected work $(0,0,2,0,0)$, and two switches. Cost is $2+10+4+6=22$.

The threshold policy wins among these three on this one trace and objective. It has not been proved globally optimal on all schedules or under alternative traces. It also uses arrival information before admission; a different event order may invalidate that policy interface.

Why does always-high mode still reject work? Admission occurs before service under a finite buffer, and a burst of twelve arrives in one slot. Higher service capability afterward cannot retrospectively admit already rejected work.

### 14.16.7 Validation and extension

A next model level can represent:

$$
x_k=(Q_k,\mathcal R_k,M_k,u_{k-1},\ldots),
$$

where $\mathcal R_k$ is a collection of active and queued requests, $M_k$ cache allocation state, and the previous action determines switching overhead.

State transitions should account for arrivals, admission, memory reservation, scheduling, service, completion and release. Measured hardware execution time can be incorporated through a calibrated model of workload features.

Relevant experiments compare workload regimes, queue buildup, memory occupancy and per-request completion times. Establish baselines and use repeated independent workloads. The toy aggregate result is not evidence that the same threshold improves Ola-RT or any real system. Its purpose is to make assumptions, feasibility, timing and cost explicit before introducing richer mechanisms.

---

## 14.17 Case study IV — inventory and replenishment

Inventory management shows how a balance can support a decision while exposing the difference between lost sales, backorders and outstanding orders.

### 14.17.1 Lost-sales model

Let $I_k\ge0$ be on-hand inventory at the beginning of period $k$, $O_k$ orders placed, $A_k$ replenishments arriving, and $D_k$ customer demand during the period.

Assume replenishment arrives before demand. Available stock is $I_k+A_k$, sales are

$$
S_k=\min(I_k+A_k,D_k),
$$

unfilled demand is $L_k=D_k-S_k$, and

$$
I_{k+1}=I_k+A_k-S_k.
$$

Lost demand is not backlogged in this model. On-hand inventory cannot be negative.

### 14.17.2 Lead time and state augmentation

Suppose orders placed at the start of period $k$ arrive at the start of period $k+2$. Then $A_k=O_{k-2}$ for $k\ge2$, with initial pipeline orders specifying earlier arrivals.

The on-hand stock alone is not sufficient for prediction because replenishments already ordered can arrive later. Define the augmented state as on-hand stock plus the pipeline of outstanding orders. The controlled input is the new order quantity.

A common quantity is inventory position, defined here in a lost-sales model as on-hand inventory plus orders outstanding. In a backorder model, subtract outstanding customer backorders.

A base-stock policy may place

$$
O_k=\max(0,S-I_k^{\mathrm{pos}})
$$

for target stock position $S$. Specify whether arrivals have already been moved from pipeline to on-hand before computing this quantity. Also specify any integer, order-size or supplier capacity constraints.

### 14.17.3 Worked trace

Let $I_0=5$, initial pipeline empty, order sequence $(4,0,6,0,0)$, demand sequence $(3,4,2,5,1)$, and lead time two periods.

| Period | Starting on-hand | Arrivals | New order | Demand | Sold | Lost | Ending on-hand |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 5 | 0 | 4 | 3 | 3 | 0 | 2 |
| 1 | 2 | 0 | 0 | 4 | 2 | 2 | 0 |
| 2 | 0 | 4 | 6 | 2 | 2 | 0 | 2 |
| 3 | 2 | 0 | 0 | 5 | 2 | 3 | 0 |
| 4 | 0 | 6 | 0 | 1 | 1 | 0 | 5 |

Starting inventory plus arrivals equals $5+10=15$ units. Total sales are 10 units, leaving five. Total demand is 15, with five units lost. Both cumulative identities hold.

Orders placed are not necessarily arrivals during the horizon. If a period-4 order had been placed, it would still be outstanding at the end and should be included in a terminal accounting of obligations.

### 14.17.4 Backorder model

If unmet demand persists rather than disappearing, use a different state. Define net inventory $X_k$ as on-hand stock minus backlog, assuming outstanding demand is served before any residual stock remains. Then

$$
X_{k+1}=X_k+A_k-D_k.
$$

On-hand inventory is $I_{k+1}=\max(X_{k+1},0)$ and backorders $B_{k+1}=\max(-X_{k+1},0)$.

A negative *net inventory* is permissible and represents backlog; negative on-hand stock is not. Reusing a lost-sales equation while allowing negative physical on-hand inventory mixes two inconsistent interpretations.

### 14.17.5 Economic objective

An illustrative finite-horizon objective includes

$$
J=\sum_{k=0}^{N-1}
[c_oO_k+c_f\mathbf1\{O_k>0\}
+hI_{k+1}+pL_k]
+\text{terminal adjustment}.
$$

The order cost $c_o$ and lost-sales cost $p$ have units cost per unit, the fixed order cost $c_f$ is cost per order, and $h$ is cost per on-hand unit per period under this one-period convention.

The terminal adjustment may value remaining inventory and account for outstanding orders; the sign and magnitude depend on the intended accounting. Demand could be known for an offline schedule or uncertain for an actual replenishment policy. A stochastic demand law is not necessary for the balance but is needed for probability-based performance claims.

The similarity to a server queue is instructive. In both cases, the state stores outstanding quantity, inflows add to it, and outflows remove it. Yet stockouts and overloaded queues have different physical and decision semantics. Shared mathematics does not make systems interchangeable without checking assumptions.

---

## 14.18 Computational laboratory — from equations to executable models

The following Python experiments use the standard library. Each block is standalone. The goal is not to build a production simulator, but to encode the mathematical models in a way that makes assumptions and tests explicit.

### 14.18.1 Battery balance and feasibility

The data structure records external input, external output, loss and stored energy. The step function rejects an infeasible proposed action instead of silently clipping energy.

~~~python
from dataclasses import dataclass
from math import isfinite, isclose
from random import Random

@dataclass(frozen=True)
class Battery:
    emin: float = 1.0
    emax: float = 10.0
    cmax: float = 3.0
    dmax: float = 3.0
    eta_c: float = 0.9
    eta_d: float = 0.9
    dt: float = 1.0

    def __post_init__(self):
        vals = (self.emin,self.emax,self.cmax,self.dmax,
                self.eta_c,self.eta_d,self.dt)
        if not all(map(isfinite, vals)):
            raise ValueError("non-finite battery parameter")
        if not (0 <= self.emin < self.emax and
                self.cmax >= 0 and self.dmax >= 0 and
                0 < self.eta_c <= 1 and 0 < self.eta_d <= 1 and self.dt > 0):
            raise ValueError("invalid battery parameter")

    def step(self, e, charge, discharge):
        if not all(map(isfinite, (e,charge,discharge))):
            raise ValueError("non-finite state or action")
        if not self.emin <= e <= self.emax:
            raise ValueError("invalid initial energy")
        if not (0 <= charge <= self.cmax and 0 <= discharge <= self.dmax):
            raise ValueError("invalid power")
        if charge > 0 and discharge > 0:
            raise ValueError("simultaneous charge/discharge forbidden")
        ein, eout = charge*self.dt, discharge*self.dt
        loss = (1-self.eta_c)*ein + (1/self.eta_d-1)*eout
        new_e = e+ein-eout-loss
        if not self.emin <= new_e <= self.emax:
            raise ValueError("energy limit would be violated")
        return new_e,ein,eout,loss

model = Battery()
e = 5.0
for c,d in [(2,0),(0,1.8),(3,0),(0,2.7)]:
    before = e
    e,ein,eout,loss = model.step(e,c,d)
    assert isclose(e-before, ein-eout-loss, abs_tol=1e-12)
    print("energy", round(e,8), "loss",round(loss,8))
assert isclose(e,4.5,abs_tol=1e-12)

rng = Random(2027)
for _ in range(200):
    e = rng.uniform(1.1,9.9)
    # Draw strictly inside one of the simplified feasible action bounds.
    if rng.randrange(2):
        charge = rng.random()*min(model.cmax,(model.emax-e)/(model.dt*model.eta_c))
        discharge = 0.
    else:
        charge = 0.
        discharge = rng.random()*min(model.dmax,model.eta_d*(e-model.emin)/model.dt)
    nxt,ein,eout,loss = model.step(e,charge,discharge)
    assert model.emin <= nxt <= model.emax
    assert loss >= 0
    assert isclose(nxt-e,ein-eout-loss,abs_tol=1e-12)

try:
    model.step(9.5,3,0)
except ValueError:
    print("infeasible action correctly rejected")
else:
    raise AssertionError("expected infeasible action to fail")
print("200 randomized battery balance trials passed")
~~~

The model explicitly distinguishes the terminal energy state from delivered energy. It tests a mathematical efficiency abstraction, not device behavior. Strict floating-point comparison at the exact boundary may require careful numerical tolerance handling in real software; we sampled interior actions for the randomized checks.

### 14.18.2 Logistic model: exact solution versus Euler

Testing a numerical method against a known solution is a verification exercise. Observe that halving the Euler step approximately halves the global error at sufficiently fine resolution.

~~~python
from math import exp, log2

def logistic_exact(t,n0,r,K):
    return K/(1+(K/n0-1)*exp(-r*t))

def euler(n0,r,K,T,nsteps):
    h = T/nsteps
    n = n0
    for _ in range(nsteps):
        n += h*r*n*(1-n/K)
    return n

params = (100.,0.2,1000.)
n0,r,K = params
for t in (0,5,10,20):
    print(t, "exponential",n0*exp(r*t), "logistic",logistic_exact(t,*params))

T = 20.
reference = logistic_exact(T,*params)
previous = None
for nsteps in (20,40,80,160,320,640):
    estimate = euler(*params,T,nsteps)
    err = abs(estimate-reference)
    observed = None if previous is None else log2(previous/err)
    print(nsteps, "error",err, "order",observed)
    previous = err
assert 0.95 < observed < 1.05
assert abs(euler(*params,T,640)-reference) < 1.0

# Example of a discrete numerical approximation leaving the valid range.
assert euler(900.,0.2,1000.,10.,1) > 1000.
~~~

For the last test, the exact logistic trajectory starting at 900 remains below 1,000 for all finite positive times, but one large Euler step reaches 1,080. This demonstrates that an algorithm can violate a model's physical range even when the governing equation respects it.

### 14.18.3 Affine model calibration and identifiability

For the two-parameter service-time model, compute the least-squares slope using centered data. This avoids forming the explicit inverse of the normal-equation matrix.

~~~python
from math import fsum, isclose

def fit_affine(xs,ys):
    if len(xs) != len(ys) or len(xs) < 2:
        raise ValueError("invalid observation lengths")
    n = len(xs)
    xbar = fsum(xs)/n
    ybar = fsum(ys)/n
    sxx = fsum((x-xbar)**2 for x in xs)
    if sxx == 0:
        raise ValueError("slope not identifiable")
    sxy = fsum((x-xbar)*(y-ybar) for x,y in zip(xs,ys))
    b = sxy/sxx
    a = ybar-b*xbar
    return a,b

xs = (1.,2.,3.,4.)
ys = (0.30,0.50,0.69,0.91)
a,b = fit_affine(xs,ys)
residual = tuple(a+b*x-y for x,y in zip(xs,ys))
sse = fsum(r*r for r in residual)
print("parameters",a,b,"SSE",sse)
assert isclose(a,0.095,abs_tol=1e-12)
assert isclose(b,0.202,abs_tol=1e-12)
assert isclose(sse,0.000180,abs_tol=1e-12)
assert abs(fsum(residual)) < 1e-12
assert abs(fsum(x*r for x,r in zip(xs,residual))) < 1e-12

try:
    fit_affine((2.,2.,2.),(1.,1.1,0.9))
except ValueError:
    print("unidentifiable slope correctly rejected")
else:
    raise AssertionError("expected identifiability failure")
~~~

The residual orthogonality tests follow from the analytical normal equations. When the work-size inputs are the same, the estimator refuses to invent a separately identified slope. In a more general fitting package, near-singular design matrices require scale-aware rank and conditioning diagnostics rather than an exact zero test alone.

### 14.18.4 Workload simulator and policy comparison

Encode the admission-before-service event ordering explicitly. Policy functions receive only the current queue, the arrivals for the current slot, and previous action. We do not pass the future arrival sequence into the policy.

~~~python
from itertools import product
from random import Random

def simulate(arrivals, policy, B=10, q0=0, previous=0):
    if B < 0 or not 0 <= q0 <= B:
        raise ValueError("invalid buffer or initial queue")
    q = q0
    trace = []
    cost = 0
    for a in arrivals:
        if not isinstance(a,int) or a < 0:
            raise ValueError("expected nonnegative integer work")
        u = policy(q,a,previous)
        if u not in (0,1):
            raise ValueError("invalid capacity mode")
        c = (4,8)[u]
        admitted_queue = min(B,q+a)
        reject = q+a-admitted_queue
        done = min(admitted_queue,c)
        nxt = admitted_queue-done
        switched = int(u != previous)
        assert 0 <= nxt <= B
        assert q+a == reject+done+nxt
        trace.append((q,a,u,reject,done,nxt,switched))
        cost += nxt+5*reject+2*u+3*switched
        q,previous = nxt,u
    cost += 2*q
    assert q-q0 == sum(r[1]-r[3]-r[4] for r in trace)
    return trace,cost

arrivals = (4,8,12,2,0)
policies = {
    "low": lambda q,a,p: 0,
    "high": lambda q,a,p: 1,
    "threshold": lambda q,a,p: int(q+a > 6),
}
for label,policy in policies.items():
    trace,cost = simulate(arrivals,policy)
    print(label,[r[5] for r in trace],cost)
assert [simulate(arrivals,p)[1] for p in policies.values()] == [44,25,22]

# Offline enumeration: a clairvoyant benchmark for this fixed trace.
def offline_cost(modes):
    it = iter(modes)
    return simulate(arrivals,lambda q,a,p: next(it))[1]

best_cost,modes = min((offline_cost(m),m) for m in product((0,1),repeat=len(arrivals)))
print("offline optimum",best_cost,modes)
assert best_cost <= 22

rng = Random(2027)
for _ in range(200):
    arrivals_test = tuple(rng.randrange(0,21) for _ in range(20))
    B = rng.randrange(0,30)
    q0 = rng.randrange(B+1)
    simulate(arrivals_test,policies["threshold"],B,q0)
print("200 randomized workload balance trials passed")
~~~

Exhaustive enumeration considers every mode sequence for this short fixed trace, making it an exact offline optimum for the stated finite combinatorial problem. It does not yield a policy guaranteed to predict future arrivals online, and its exponential cost makes exhaustive search unsuitable for large horizons.

A useful extension is to compare online policies against an offline benchmark across multiple separately generated traces, report distributions and make the information asymmetry explicit.

### 14.18.5 Inventory simulator with delayed orders

The order pipeline is a separate state element. For a fixed positive lead time we model arrivals by indexing prior orders.

~~~python
from random import Random

def simulate_inventory(orders,demands,lead=2,initial=5):
    if not isinstance(lead,int) or lead < 1 or initial < 0:
        raise ValueError("invalid lead time or initial stock")
    if len(orders) != len(demands):
        raise ValueError("horizon lengths differ")
    if any(not isinstance(x,int) or x < 0 for x in tuple(orders)+tuple(demands)):
        raise ValueError("nonnegative integer order and demand required")
    holding = initial
    trace = []
    for k,(order,demand) in enumerate(zip(orders,demands)):
        arrival = orders[k-lead] if k >= lead else 0
        available = holding+arrival
        sell = min(available,demand)
        lost = demand-sell
        end = available-sell
        assert end >= 0 and sell+lost == demand
        trace.append((holding,arrival,order,demand,sell,lost,end))
        holding = end
    assert initial+sum(row[1] for row in trace)-sum(row[4] for row in trace) == holding
    # Every order either arrived or is still in the initial-empty pipeline.
    pending = sum(orders[len(orders)-min(lead,len(orders)):])
    assert sum(orders) == sum(row[1] for row in trace)+pending
    return trace,pending

trace,pending = simulate_inventory((4,0,6,0,0),(3,4,2,5,1))
for row in trace:
    print(row)
assert [row[6] for row in trace] == [2,0,2,0,5]
assert sum(row[5] for row in trace) == 5
assert pending == 0

rng = Random(2027)
for _ in range(200):
    n = rng.randrange(1,20)
    orders = tuple(rng.randrange(10) for _ in range(n))
    demands = tuple(rng.randrange(10) for _ in range(n))
    simulate_inventory(orders,demands,rng.randrange(1,8),rng.randrange(10))
print("200 randomized inventory and pipeline trials passed")
~~~

This model assumes initial outstanding orders are empty. If existing orders are in transit at the start of the horizon, the initial pipeline must be passed to the state rather than defaulted to zero. Ending orders that have not yet arrived remain liabilities or future replenishments; they have not disappeared.

### 14.18.6 Suggested extensions

- Implement a generic state-transition interface in Rust; separate parameters, observations, policy, feasible actions and trajectories.
- Extend the battery model with standby losses and test a revised energy balance.
- Implement an exact event-driven queue simulator and compare it with the aggregate discrete-slot model under identical arrivals.
- Add request lengths and track completed request count, time to first token and end-to-end latency using explicit timestamp conventions.
- Calibrate a power or service surrogate on synthetic training data, reserve unseen operating regimes for evaluation, and diagnose identifiability.
- Compare inventory lost-sales and backorder trajectories on the same sequence.
- Implement interval-valued input uncertainty or scenario generators and compare best, worst and average observed performance, without confusing sampled extremes with global bounds.
- Evaluate runtime policies in a synthetic regime-shifting workload with explicit switching cost and with and without observation delay.

The experiments use small, transparent equations rather than complex dependencies so that the mathematical target and implementation can be inspected together.

---

## 14.19 A modelling checklist for research and engineering

Use this checklist before treating a model as the basis of a conclusion.

| Item | Question |
|---|---|
| Purpose | What decision or prediction must this model support? |
| Boundary | Which entities are inside, and which influences are inputs? |
| State | Is the represented information sufficient for the evolution law? |
| Variables | Are states, controls, parameters and measurements distinguished? |
| Domain | Are types, units and allowed ranges defined? |
| Conservation | Can every change in stored quantity be explained by flows or sources? |
| Closure | Which additional assumptions determine rates and interactions? |
| Timing | What occurs first within each step or event? |
| Constraints | Are resource and physical restrictions enforced, rather than hidden by clipping? |
| Scaling | Are variables dimensionally valid and numerically well scaled? |
| Identification | Do observations inform the unknown parameters independently? |
| Uncertainty | Which quantities are estimated, bounded or random? |
| Solver | Is the method appropriate for the mathematical structure? |
| Verification | Do known solutions, invariants and convergence tests pass? |
| Validation | Does performance on independent observations meet the intended requirement? |
| Decision quality | Are objective, feasible set, information timing and baseline comparisons fair? |
| Limitations | Where should the model not be used? |

A model report should document assumptions and the evidence supporting them. If a model result depends strongly on an assumption that has not been tested, state the dependency clearly. Do not imply that a successful computational experiment settles an unresolved modelling question.

For an empirical study, separate the model specification, experimental protocol, computational implementation and results. A reader should be able to identify whether a conclusion follows from mathematical reasoning, simulation assumptions, or observations.

---

## 14.20 Exercises and mastery checks

Attempt these progressively. For modelling questions, more than one representation may be defensible. State the purpose, assumptions, dimensions, feasibility restrictions and how you would test the result. Solutions are intentionally withheld.

### A. System definition and balances

**14.1.** Explain the difference between a mathematical model and a solver. Give an example where a useful mathematical conclusion does not require optimization.

**14.2.** Write a model-purpose statement for predicting buffer overflow in a network service. Specify the time horizon, required outputs and what is deliberately excluded.

**14.3.** Draw two different system boundaries for a solar-powered computing cluster. Identify an endogenous quantity in one that becomes exogenous in the other.

**14.4.** Classify the state, input, parameter, output and initial condition of $\dot x=a u-bx$, $y=cx+\epsilon$. Explain how the role of $u$ changes when it is chosen by feedback.

**14.5.** Give two distinct distributions of request sizes with identical aggregate work but different completion-time characteristics. Explain what state is missing from an aggregate queue model.

**14.6.** A reservoir contains 40 L, has inflow 8 L/min and outflow 3 L/min. Derive its balance and determine whether it exceeds capacity 80 L within ten minutes. Model overflow explicitly.

**14.7.** Derive the cumulative discrete balance $\Delta X=\sum_k(I_k-O_k+G_k)$ by telescoping a sequence of one-step balances.

**14.8.** Construct the incidence matrix of a four-node directed cycle and prove that internal transfers leave total storage unchanged.

**14.9.** For the balance $\dot X=a-kX$, distinguish the conservation statement from the closure assumption. Determine the equilibrium and its physical interpretation.

**14.10.** Describe how a model can be deterministic, discrete-time and continuous-state simultaneously. Give an example.

### B. Dimensions, scaling and model reduction

**14.11.** Check the dimensions of $E_{k+1}=E_k+\eta P\Delta t$ and specify the units needed for a computation in kWh when $\Delta t$ is supplied in seconds.

**14.12.** If latency $L=a+bN+cN^2$ is in seconds and $N$ is work units, identify the units of $a,b,c$.

**14.13.** Explain why the equation $x(t)=x_0 e^{-t}$ is incomplete when $t$ is measured in seconds, and correct it using a characteristic time scale.

**14.14.** Assume a characteristic time $\tau$ depends only on length $L$ and speed $v$. Derive its dimensionally consistent form. Explain why dimensional analysis does not determine the multiplicative constant.

**14.15.** Construct the dimension matrix for the fluid variables $F,\rho,v,L,\mu$ in Section 14.7. Verify the proposed null-space vectors directly.

**14.16.** Suppose power $P$ depends on a force scale $F$, length scale $L$, and frequency $\omega$. Use Buckingham Pi reasoning to identify an independent dimensionless group and determine the corresponding expression for $P$.

**14.17.** Nondimensionalize $\dot x=a-bx$ with $a,b>0$, using equilibrium scale $a/b$ and time scale $1/b$.

**14.18.** Nondimensionalize $\dot N=rN(1-N/K)-H$ for constant harvest rate $H$. Identify and interpret the dimensionless harvest parameter.

**14.19.** For $J(x,y)=10^8x^2+0.01y^2$, propose diagonal scaling that gives a well-scaled quadratic in the transformed coordinates. Compute both Hessians and compare condition numbers.

**14.20.** Form a local linear approximation to $\dot x=x(1-x)$ near $x=1$. Specify why it need not predict behavior far from the chosen point.

### C. Decisions, identifiability and uncertainty

**14.21.** Formulate a continuous allocation optimization for three workers sharing 100 work units, with specified distinct capacities and quadratic costs of your choice. Ensure feasibility and solve a simple case analytically.

**14.22.** Give an example of a physically required capacity constraint for which a finite penalty allows a violating minimizer. Explain why a penalty and a hard constraint are not interchangeable.

**14.23.** Construct a dynamic objective containing a running cost, a switching cost and a terminal cost. State their units and the information available to a feasible policy.

**14.24.** Explain why a schedule that uses future realized arrivals is not a nonanticipative online policy. Describe a fair comparison between an offline benchmark and an online decision rule.

**14.25.** Fit $y=a+bx$ to the synthetic observations $(0,2),(1,4),(2,5),(3,8)$. Derive the normal equations and calculate the residuals.

**14.26.** For $y=abx^2$, prove that ideal observations at multiple nonzero $x$ values do not uniquely identify $a$ and $b$ separately on a positive parameter domain.

**14.27.** Compute the Jacobian of $H(a,b)=(a+b,2a+2b)^T$. Determine its rank and identify a parameter perturbation that is invisible to the output.

**14.28.** Construct an observation map that has zero derivative at a point but remains injective. Explain why rank deficiency alone cannot establish structural non-identifiability.

**14.29.** Describe an experiment that estimates both thermal capacitance and heat transfer coefficient under the constant-parameter thermal model. Explain what measurements provide information about which parameter.

**14.30.** Derive the elasticity of the characteristic time $\tau=C/k$ with respect to $C$ and $k$.

**14.31.** For $y=\sqrt{a/b}$, compute its first-order sensitivity to both positive parameters. Derive the approximate change if $a$ increases by 2% and $b$ decreases by 4%.

**14.32.** For independent intervals $\lambda\in[30,50]$ work units/s and $\mu\in[40,60]$ work units/s, bound the net rate. Give two admissible scenarios with opposing backlog behavior.

**14.33.** In an affine model $y=2\theta_1+\theta_2$ with parameter covariance $\begin{bmatrix}4&1\\1&9\end{bmatrix}$, determine the variance of the output. Explain how dependence contributes.

**14.34.** Distinguish an uncertain parameter, a stochastic input and structural model discrepancy using the battery example.

**14.35.** Propose a robust model for selecting between two capacity settings when service capability is uncertain within a specified interval. Identify the objective, uncertainty set and what must be feasible across scenarios.

### D. Sector case studies

**14.36.** A hypothetical battery has $E_0=3$ kWh, capacity range $[1,6]$, $\eta_c=0.8$, $\eta_d=0.9$ and half-hour intervals. Find its trajectory for charge powers $(2,0,4)$ and discharge powers $(0,1.8,0)$ in kW. Account for all losses.

**14.37.** For the same battery, derive the maximum feasible charge and discharge powers from $E=5.8$ kWh given a 4 kW hardware power limit. State the event assumptions.

**14.38.** Extend the battery balance to include constant fractional standby loss per hour in a discrete interval model. Define units and show which quantity is treated as lost energy. Explain why an arbitrarily large step could make a simple linear loss approximation invalid.

**14.39.** Derive the exact solution of $\dot N=rN$ and determine doubling time for $r=0.05$ per year.

**14.40.** Derive the logistic solution by partial fractions for $0<N_0<K$. Verify it by differentiation and the initial condition.

**14.41.** For logistic growth with $r=0.2$, $K=500$, determine the maximum instantaneous growth rate and the population where it occurs. Interpret the result.

**14.42.** A discrete aggregate queue has buffer 8, service capacity 3 per slot, $Q_0=1$ and arrivals $(2,7,0,4,0)$. Calculate admission, rejection, completions and ending queue in each slot using admission-before-service.

**14.43.** Repeat the preceding queue example with service-before-admission. Define the alternative transition law carefully and compare rejection and end queue. Explain why the difference is relevant to simulation.

**14.44.** Construct a pair of arrival traces with equal mean workload and equal service capacity but different peak queue occupancy. Explain which information a mean-only model loses.

**14.45.** For an inventory model with initial stock 2, lead time one period, orders $(5,0,3,0)$ and demands $(4,1,6,2)$, calculate sales, lost demand, on-hand stock and ending pipeline. Verify cumulative balance.

**14.46.** Repeat the inventory example under a backorder model. Explain how negative net inventory differs from negative physical inventory.

### E. Verification and research design

**14.47.** Implement a verification experiment for Euler integration of $\dot x=-2x$. Compare against the analytical solution at a fixed time over several step sizes, estimate observed order and explain what the experiment verifies.

**14.48.** Develop a calibration and held-out validation protocol for an inference runtime service-time surrogate. Declare the observation measurement conventions, varied features, error metrics and regime coverage.

**14.49.** Extend the workload simulator to separate the incoming requests, admitted active requests and queued work. Define request-completion metrics and at least five invariants, including conservation and memory limits.

**14.50.** Choose a system from energy storage, inference serving, inventory, or another safe engineering application of your choice. Produce a model specification containing purpose, boundary, state, controls, exogenous inputs, parameters, conservation equations, closure relations, domains, constraints, dimensional analysis, simplifications, estimation plan, uncertainty analysis, solver choice, verification cases and validation protocol. Explain one situation where the model would give an unsuitable decision despite being solved correctly.

---

## 14.21 Chapter summary and connection to the next chapter

| Concept | Essential idea |
|---|---|
| Model | Purpose-driven mathematical representation, not a copy of reality |
| Boundary | Determines what is internal and what is supplied externally |
| State | Information needed for future model evolution under specified inputs |
| Parameter | A property of the model, possibly unknown or estimated |
| Endogenous/exogenous | Determined within the model versus externally supplied |
| Balance law | Storage change equals net inflows plus generation |
| Closure relation | Additional law representing a mechanism not fixed by conservation |
| Dimensional homogeneity | Added terms and both equation sides have consistent dimensions |
| Buckingham Pi theorem | $n-r$ independent dimensionless groups from the dimension matrix's null space |
| Nondimensionalization | Rewrite dynamics using characteristic state and time scales |
| Local linearization | Approximate a smooth nonlinear model near an operating point |
| Objective | Represents a preference, distinct from physical evolution |
| Identifiability | Ability of the observation setup to distinguish parameters |
| Sensitivity | How outputs respond to changes in parameters or inputs |
| Model uncertainty | Incomplete knowledge of inputs, structure, parameters or measurements |
| Verification | Check that computations solve the specified mathematics |
| Validation | Check that the model is adequate for its intended real-world use |
| State-dependent feasibility | Allowed actions depend on the current system state |
| Information constraint | A decision must use only information available when it is taken |

This chapter brings together the mathematics developed so far. Linear algebra provides incidence matrices, identifiability diagnostics and dimension-matrix null spaces. Calculus describes instantaneous changes and sensitivity. Integration converts rates into accumulated quantities. Analysis establishes continuity, existence arguments and approximation bounds. Optimization connects system representations to decisions.

The central lesson is that mathematics is not merely a tool for solving equations; it provides a language for specifying what we believe about a system and how those beliefs can be tested.

**Chapter 15 — Discrete Dynamical Systems** will study how a state changes step by step through difference equations, matrix recurrences, nonlinear maps and fixed-point iterations. The battery, server workload and inventory equations introduced here are examples of that general structure.

> **Keynote:** A very accurate solution to the wrong model is still the wrong answer. It merely has more decimal places.

### References and further reading

This chapter is original instructional material, including its worked examples, fictional case-study data, exercises and computational laboratories. The following supplied references were consulted for the conceptual framework:

- Sandip Banerjee, *Mathematical Modeling: Models, Analysis and Applications*, 2nd ed., Chapman & Hall/CRC Press, 2022. Chapter 1, particularly §§1.1, 1.3, 1.5 and 1.6 (printed pp. 1, 4, 6–7), on the purpose, usefulness and limitations of mathematical models and measurement units.
- Stefan Heinz, *Mathematical Modeling*, Springer, 2011. §1.4.3 (printed pp. 20–21), on model evaluation and the explanatory role of model structure; §3.2.1 (beginning on printed pp. 77–78), on dimensional analysis and dimensionless quantities.
- Further connections: the supplied *Numerical Optimization* and *Numerical Analysis* texts, for subsequent study of solving formulated optimization problems, numerical approximation and stability.

