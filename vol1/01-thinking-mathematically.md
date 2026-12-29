# Chapter 1 — Thinking Mathematically

> A computer will happily calculate the answer to the wrong question. Our first responsibility is to make sure we have asked the right one.

*Mathematical Systems and Optimization — Volume I: Mathematical Foundations*

## Learning objectives

By the end of this chapter, you should be able to:

- Explain what a mathematical model represents and why abstraction is necessary.
- Distinguish a mathematical object from its notation and its computational representation.
- Identify variables, parameters, unknowns and decisions in a real-world problem.
- Express relationships using equations, inequalities and functions.
- Distinguish assumptions, definitions, axioms, theorems and empirical observations.
- Recognize necessary and sufficient conditions and test claims using counterexamples.
- Solve a simple model analytically and reproduce its solution computationally.
- Formulate, verify and critically evaluate a discrete model of a computing server.

Only elementary arithmetic and some school-level algebra are assumed. Formal set theory and proof techniques will be developed in Chapter 2; functions and number systems will receive a more comprehensive treatment in Chapter 3.

## 1.1 The problem mathematics solves

Imagine that you are responsible for a computing server. Requests arrive, the server processes them, and the completed responses are returned to clients. At first, everything works. Then the number of requests increases. Responses become slower, pending requests accumulate, and eventually the system can no longer meet the expectations of its users.

A number of questions arise.

- How fast are requests arriving?
- How many can the server complete each second?
- At what point does the system begin falling behind?
- How much work remains after a burst of traffic?
- Would adding capacity solve the problem?
- How quickly would the system recover after traffic returns to normal?

The server contains processors, memory, networking equipment, an operating system and software. Understanding every transistor will not, by itself, answer these questions. We need a description of the system at a level that makes these questions tractable.

Suppose, for the moment, that the server receives 120 requests every second and can complete at most 100 requests per second. Assume that every request takes one unit of service effort, requests are not lost, arrivals are available before service in each one-second interval, and every available service opportunity is used whenever there is work to do.

During the first second, 100 requests can be completed and 20 remain. During the next second, another 120 arrive and another 100 are completed. There are now 40 outstanding requests.

After three seconds, there are 60.

| Elapsed time (seconds) | Total arrivals | Total completions | Outstanding requests |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 1 | 120 | 100 | 20 |
| 2 | 240 | 200 | 40 |
| 3 | 360 | 300 | 60 |
| 4 | 480 | 400 | 80 |

If these conditions persist, we can predict the outstanding work at any whole-second time $t$:

$$
q_t = 20t.
$$

Here, $q_t$ is the number of outstanding requests after $t$ seconds.

The equation contains no information about the processor architecture, the programming language or the server's manufacturer. Nevertheless, it captures the consequence that matters: the server accumulates work faster than it removes it.

This is an example of a **mathematical model**: a representation of selected features of a system using mathematical objects and relationships.

The value of the model is not that it recreates the server. It is that it enables us to reason about the server.

### From arithmetic to reasoning

Knowing how to multiply $20$ by $t$ is arithmetic. Deciding that the excess of arrivals over completions determines the growth of the backlog is modelling. Explaining why the relationship must hold under the assumptions is mathematical reasoning.

These are complementary but distinct abilities. Someone may be proficient at computation and still struggle to construct the appropriate mathematical representation.

Throughout this series, we will repeatedly move among four activities:

1. **Represent:** decide what quantities and relationships matter.
2. **Analyze:** establish what follows from their mathematical properties.
3. **Compute:** evaluate solutions or approximations.
4. **Interpret:** translate results back into the original problem, including their limitations.

A formula is not the final destination. It is an intermediate object through which we investigate a question.

## 1.2 Abstraction and generalization

### 1.2.1 Choosing what to retain

A system can be described at many levels. Consider three descriptions of a server:

| Level | What is represented | Typical question |
|---|---|---|
| Electronic | Voltages, gates and switching circuits | Will a circuit meet a timing requirement? |
| Computational | Instructions, memory and processing operations | How much work does an algorithm require? |
| Operational | Arrivals, capacity and outstanding requests | Will requests accumulate? |

None is inherently the correct description. Each is useful for a different question.

**Abstraction** is the process of retaining characteristics relevant to a particular purpose while omitting details that are not required for that purpose.

In our backlog problem, request identifiers, network addresses and the content of each response can be omitted if requests are interchangeable with respect to service effort. If requests have substantially different processing demands, omitting those differences may no longer be reasonable.

The difficult part of abstraction is determining which information can be discarded without compromising the conclusion.

For example, two servers may each be handling ten requests, but on the first server all ten requests require one millisecond of processing, whereas on the second they require one second each. A model that represents workload solely by request count treats them as identical. For a question about time required to clear the workload, that abstraction may be inadequate.

A useful model therefore begins with a specific question, not a desire to describe everything.

### 1.2.2 Generalizing a relationship

Suppose we replace the numerical values $120$ and $100$ with symbols:

- $a$: number of requests arriving in each one-second interval;
- $c$: maximum number of requests that can be completed in each interval;
- $q_0$: outstanding requests at the beginning of the observation.

If $a>c$, service is fully utilized in each interval under our assumptions. The backlog increases by $a-c$ requests per interval.

Consequently, after $t$ intervals,

$$
q_t=q_0+t(a-c).
$$

We have generalized the original numerical example. This equation describes a whole family of systems rather than just one server configuration.

Substituting $q_0=0$, $a=120$, and $c=100$ recovers the original result.

The same underlying relationship appears in many applications. A warehouse accumulates stock when the inflow of goods exceeds the outflow. A reservoir accumulates water when inflow exceeds discharge. A work queue grows when jobs arrive faster than they can be completed.

| System | Stored quantity | Inflow | Outflow |
|---|---|---|---|
| Computing server | Outstanding requests | New requests | Completed requests |
| Warehouse | Items in stock | Deliveries | Shipments |
| Reservoir | Volume of water | Incoming water | Released water |
| Battery | Stored energy | Effective charging energy | Energy withdrawn |

All can be described using the general balance principle

$$
\text{new quantity}
=
\text{old quantity}
+
\text{inflow}
-
\text{outflow}.
$$

Their units, constraints and physical mechanisms differ. A battery, for example, introduces charging and discharging efficiencies, and a warehouse may impose storage limits. We must not infer that the complete mathematics of every system is identical. The reusable part is the balance relationship.

This capacity to recognize common mathematical structures across apparently unrelated domains is one of the most useful skills in applied mathematics.

## 1.3 Mathematical objects and structures

When we write mathematics, we are not merely rearranging symbols. The symbols refer to objects that have precise meanings and properties.

Consider the symbol $x$. By itself, it does not indicate whether we are discussing a number, a collection of numbers, a function or something else. We must specify what kind of object it represents.

| Object | Intuitive meaning | Example |
|---|---|---|
| Scalar | A single numerical quantity | Arrival count of 120 |
| Set | A collection of distinct objects | Available server configurations |
| Vector | An ordered collection of components | CPU, memory and backlog measurements |
| Matrix | A rectangular arrangement of entries | Processing capacities by worker and job type |
| Function | A rule assigning an output to each permitted input | Cost as a function of processing capacity |
| Sequence | An indexed collection of values | Backlog measured each second |
| Relation | A specified association among objects | A job is compatible with a particular worker |

These objects will be studied rigorously in later chapters. For now, we need to understand why choosing an object matters.

### A state represented by several quantities

Suppose we want to describe more than the backlog. We also need the number of active workers and the observed memory usage.

We can collect the three measurements into an ordered triple:

$$
s_t=(q_t,n_t,m_t),
$$

where $q_t$ is the backlog, $n_t$ is the number of workers, and $m_t$ is the memory usage in gigabytes.

At a particular observation time, the state might be

$$
s_t=(40,4,12).
$$

The order matters because the first component represents requests, the second represents workers and the third represents gigabytes. This is a preliminary example of representing a system state as a vector. It does not imply that adding or comparing arbitrary components is meaningful.

A **state** is a description of the system at a given instant containing the information required by a particular model. Whether a state is sufficient depends on the intended task. For predicting the future of a realistic server, the ages and remaining service demands of requests may also be necessary.

A mathematical structure includes more than a collection of objects: it specifies the relationships and operations available on them. A collection of numerical state variables might support addition, comparison and transformations, subject to the meaning of its coordinates.

Distinguish three levels:

- The real-world object: a server with ongoing processing.
- The mathematical object: an ordered triple of state quantities.
- The computational representation: a Python tuple, a Rust structure or another data representation.

The program's representation must preserve the relevant mathematical meaning. A field named `memory` could contain bytes, megabytes or gigabytes. The type alone does not tell us which.

## 1.4 Quantities, variables, parameters and unknowns

A common source of confusion in mathematics is treating every letter as the same kind of quantity. The role of a symbol depends on the question being investigated.

Consider the expression

$$
q_t=q_0+t(a-c).
$$

Here, $t$ is the interval index and $q_t$ is the corresponding backlog.

A **variable** is a quantity allowed to take different values. Time and backlog vary as we examine different intervals.

A **parameter** is a quantity that defines a particular instance of a model. If we compare server installations with different processing capacities, $c$ is a parameter. It remains fixed during a single experiment that assumes constant capacity but may differ between experiments.

An **unknown** is a quantity whose value we seek. If we know the server's capacity, the arrival count and the time, then $q_t$ may be unknown. If instead we observe a known backlog growth and seek to infer the server's capacity, $c$ becomes the unknown.

A **decision variable** is a quantity the decision-maker is permitted to choose. If we are free to specify the configured processing capacity, then capacity becomes a decision variable.

A **constant** is a value held fixed in the context of a particular mathematical statement. An explicitly chosen interval duration of one second is a constant in our first model.

| Symbol | Role in a prediction problem | Meaning |
|---|---|---|
| $t$ | Independent variable | Number of elapsed intervals |
| $q_t$ | Dependent variable; predicted unknown | Outstanding requests |
| $q_0$ | Initial condition | Starting outstanding requests |
| $a$ | Input parameter | Arrivals in each interval |
| $c$ | Capacity parameter | Maximum completions in each interval |

An **initial condition** specifies the starting value of an evolving quantity. Knowing how a system changes is not always enough to know its present value; we also need to know where it started.

### Worked example 1.1 — The same model, a different unknown

Suppose initially a server has 15 outstanding requests. During each second it receives 90 requests. After five seconds it has 65 outstanding requests.

Assume that capacity has been fully used throughout and all other conditions of the simple balance model hold. What is its completion capacity per second?

Start with

$$
q_t=q_0+t(a-c).
$$

Substitute the observations:

$$
65=15+5(90-c).
$$

Subtract 15 from both sides:

$$
50=5(90-c).
$$

Divide by 5:

$$
10=90-c.
$$

Therefore,

$$
c=80.
$$

The inferred service capacity is 80 requests per one-second interval.

Check the result: 90 arrive, 80 leave, so the backlog grows by 10 per interval. Five intervals produce 50 additional outstanding requests, taking the initial 15 to 65.

Notice that we did not require a different model. We used the same relationship but solved for a different unknown.

Two complementary problems have appeared:

- The **forward problem** predicts an outcome from a specified model and its parameters.
- The **inverse problem** infers unknown inputs or parameters from observed outcomes.

Inverse problems can be ambiguous. If only the backlog growth of 10 per interval were observed, it could result from $a=90,c=80$, from $a=150,c=140$, or many other combinations. The difference $a-c$ would be known but not the two quantities separately. Measurements or additional assumptions would be needed to distinguish them.

## 1.5 Equations, inequalities and identities

### 1.5.1 Equations and functions

An **equation** is a statement that two expressions have equal values. For instance,

$$
q_1=q_0+a-c
$$

states that, under conditions of full service utilization, the new backlog equals the initial backlog plus arrivals minus completions.

A **function** assigns exactly one output to every input in its specified domain. A domain is the collection of admissible inputs.

For our simple overloaded-server model, the function

$$
f(t)=q_0+t(a-c),\qquad t\in\{0,1,2,\ldots\},
$$

assigns a backlog to each nonnegative integer interval index. The symbol $\in$ means “is an element of.” We restrict time to whole interval counts because that is how the model was defined.

The same expression evaluated at $t=2.5$ may produce a number, but it is not a prediction about the half-second state of our discrete model. Such an interpretation would require a further assumption about events within intervals.

### 1.5.2 Inequalities and feasibility

Many statements about systems describe limits rather than exact values. A backlog cannot contain a negative number of requests:

$$
q_t\geq 0.
$$

If $d_t$ denotes the number of requests completed during interval $t$, the capacity limitation can be expressed as

$$
0\leq d_t\leq c.
$$

This does not claim that $c$ requests are always completed. It only gives a lower and upper bound.

If an operator imposes a backlog limit of 50 requests, we can express the operational requirement as

$$
q_t\leq 50.
$$

The requirement is not a law of the server. The system can violate it. Instead, it specifies what behavior we regard as acceptable.

In optimization, an assignment satisfying all imposed constraints is called **feasible**. Finding a feasible solution is not necessarily the same as finding the best feasible solution. We will develop this distinction throughout Volume II.

### 1.5.3 Identities and conditions

An **identity** is an equality that holds for every admissible value of the variables in its domain. For example,

$$
(x+y)^2=x^2+2xy+y^2
$$

holds for all real numbers $x$ and $y$.

An equation such as

$$
x^2=9
$$

is not an identity over the real numbers. It holds only for $x=3$ and $x=-3$.

Likewise, $q_{t+1}=q_t+a-c$ is not a universally valid balance rule. It is valid when exactly $c$ requests are completed during interval $t$. Assuming the server always completes $c$ requests can lead to a prediction of negative outstanding work when capacity exceeds demand.

We need to distinguish an algebraic identity from a mathematical consequence of particular model conditions.

### 1.5.4 Units and meaningful arithmetic

Assume a server can complete 100 requests per second and receives 120 requests per second. If we use rates rather than counts, their difference is a rate:

$$
120\ \frac{\text{requests}}{\text{second}}
-
100\ \frac{\text{requests}}{\text{second}}
=
20\ \frac{\text{requests}}{\text{second}}.
$$

Multiplying this difference by three seconds gives 60 requests. Adding 20 requests per second directly to a count of 40 requests would mix incompatible quantities.

Let $\lambda$ be the arrival rate, $\mu$ the service capacity rate, and $\Delta t$ the interval duration in seconds. With constant rates and full service utilization, the count balance is

$$
q_{t+1}=q_t+(\lambda-\mu)\Delta t,
$$

where we assume that the products represent whole counts. Here $t$ is still an interval index, not a physical duration. The corresponding elapsed time at index $t$ is $t\Delta t$.

In our original model, $\Delta t=1$ second and $a=\lambda\Delta t$, $c=\mu\Delta t$.

Units are an elementary but powerful check on a model. They do not guarantee correctness: an incorrect equation can have consistent units. Nevertheless, a model with inconsistent units requires correction or clearer definitions. Chapter 14 develops dimensional analysis more fully.

## 1.6 How mathematical knowledge is constructed

Mathematics offers a language for precise statements and a framework for determining their consequences. However, not all statements play the same role.

### Assumptions

An **assumption** is a condition accepted for the purpose of an argument or model.

In the server example, we assume arrivals in each interval are available for service during that interval. This is a choice about how the model represents events. We could choose instead to let arrivals become eligible only at the next interval boundary, producing a different rule.

Assumptions must be made explicit because the conclusions depend on them. A model may be internally correct and still fail to describe the environment in which we apply it.

### Definitions

A **definition** assigns a precise meaning to a term or mathematical object. We define $q_t$ as the outstanding request count at the start of interval $t$.

The definition determines what we are counting and when. It does not itself establish how the count changes.

Definitions should not introduce ambiguity. If outstanding work sometimes includes requests in service and sometimes excludes them, a conservation equation may be applied inconsistently.

### Axioms

An **axiom** is a foundational statement accepted within a mathematical system from which further statements can be derived. For example, the ordinary real numbers support addition and multiplication obeying algebraic laws such as $x+y=y+x$.

In applied modelling, the rules of the mathematical framework and assumptions about physical or operational phenomena are not the same thing. The laws of arithmetic provide a basis for reasoning; whether a server behaves according to a particular balance equation depends on how its operation is represented.

### Theorems and proofs

A **theorem** is a mathematical statement established by proof from definitions, axioms, hypotheses and previously established results.

A **proof** is a logically valid argument demonstrating that its conclusion follows from those premises. A worked numerical example can illustrate a theorem, but it does not establish a proposition for every possible input.

For instance, under full service utilization, if $a=c$ then

$$
q_{t+1}=q_t+a-c=q_t.
$$

Thus the backlog remains unchanged at every interval for which the assumptions hold.

The conclusion follows by substitution; it is not a claim that every real server with equal average arrival and service rates has a constant backlog. The distinction between rates that are identical in each interval and rates that are merely equal on average is crucial.

### Observations, hypotheses and conjectures

An **empirical observation** is a statement about measured behavior, for instance, that a particular server completed 97 requests in a measured second.

A **scientific hypothesis** is a proposed explanation or relationship that can be examined using observations and experiments. We might hypothesize that increasing worker count increases service capacity approximately proportionally across some operating range.

A **mathematical conjecture** is a statement believed to hold but not yet proved. Testing thousands of instances may provide evidence for it, but such evidence is not a proof over an infinite domain.

| Statement | Category |
|---|---|
| Let $q_t$ be the outstanding request count at the start of interval $t$. | Definition |
| All arrivals in an interval are available for service in it. | Model assumption |
| $x+y=y+x$ for real numbers $x,y$. | Algebraic law |
| The test server completed 97 requests in the measured interval. | Empirical observation |
| If counts are conserved and there is no inflow or outflow, the count remains unchanged. | Derived mathematical result |

A modeller must know whether a statement has been defined, assumed, proved or observed. Confusing these categories can turn a mathematically valid calculation into an unjustified claim about reality.

## 1.7 Necessary and sufficient conditions

Suppose someone claims:

> If there are more arrivals than the server can process in an interval, the backlog must grow during that interval.

What precisely does this statement mean? Under our model assumptions, the conclusion is correct. If 120 requests arrive, at most 100 leave, and all arrivals become outstanding or are completed, then the backlog increases by at least 20.

A **sufficient condition** is a condition that guarantees a stated conclusion. If condition $P$ is sufficient for conclusion $Q$, then whenever $P$ holds, $Q$ must hold as well.

A **necessary condition** is one that must hold for the conclusion to be true. If $P$ is necessary for $Q$, then whenever $Q$ holds, $P$ must also hold.

For example, having nonnegative backlog is necessary for a feasible count-based server state. It is not sufficient if a maximum of 100 outstanding requests is imposed: a backlog of 200 is nonnegative but violates that bound.

### Worked example 1.2 — A false converse

Suppose every server operating at insufficient service capacity develops a growing backlog under persistent arrivals and no losses. One might improperly reverse the initial claim:

> If the backlog grew, then arrivals must have exceeded the configured maximum capacity.

This is not generally true. Consider a server that could complete 100 requests during an interval but, because it paused for maintenance, completed only 50. If 80 arrived, the backlog increased by 30 although arrivals did not exceed the configured maximum.

A single admissible instance that contradicts a universal claim is called a **counterexample**.

The converse becomes valid if we impose the stronger service rule that the server always completes the smaller of its configured capacity and the work available. Under that rule, and only within this model, backlog grows in an interval exactly when arrivals exceed capacity.

This is an example of a necessary-and-sufficient condition. Chapter 2 will express such claims using formal logic and proof techniques.

An important habit is to ask:

1. What assumptions are required for a claim?
2. Does the proposed condition guarantee the result?
3. Must that condition hold whenever the result occurs?
4. Can a concrete counterexample disprove either direction?

These questions will become indispensable when we investigate feasibility, optimality, stability and convergence. It is easy to prove that an algorithm produces some improvement and then overstate the result as a guarantee that it produces the best possible solution. The two conclusions are not equivalent.


## 1.8 Building a model from the ground up

We have been using variations of a server-backlog equation. Let us now construct a more complete version without assuming that the server is always busy.

### Step 1 — Establish the purpose

We wish to predict the number of outstanding requests at discrete observation times, given the initial workload, the arrival counts and the service capacities.

We are not yet modelling the waiting time of individual requests, estimating the probability of failure or selecting an optimal scheduling policy. Those are different questions requiring more information.

### Step 2 — Draw a system boundary

Our system contains requests accepted by the server that have not yet completed. There are two categories of events that cross its boundary: newly accepted requests enter, and completed requests leave.

```text
                   System boundary
             +-----------------------+
             |                       |
  Arrivals   |   Outstanding work    |   Completions
  ---------> |   [ ][ ][ ][ ]        |  ----------->
      a_t    |         q_t           |       d_t
             |                       |
             +-----------------------+
                  Capacity c_t
```

*Figure 1.1 — A count-based server model. The system contains accepted but unfinished requests; capacity limits the number completed in an interval.*

There is no mechanism for rejected requests, cancellations or dropped work in this version. If those mechanisms occur, the boundary and balance must be extended to account for them.

### Step 3 — Specify time and quantities

Let $t=0,1,2,\ldots$ index consecutive intervals of equal duration. All the following quantities are nonnegative integers:

| Symbol | Quantity | When measured |
|---|---|---|
| $q_t$ | Outstanding requests | Start of interval $t$ |
| $a_t$ | Newly accepted requests | During interval $t$ |
| $c_t$ | Maximum possible completions | During interval $t$ |
| $d_t$ | Actual completed requests | During interval $t$ |
| $q_{t+1}$ | Outstanding requests | Start of next interval |

The quantities are counts per interval, not instantaneous rates. The time convention is important: $q_0$ is the starting backlog, and $q_1$ is the backlog after the first interval.

### Step 4 — State the assumptions

1. All arriving requests in an interval are available before service is allocated for that interval.
2. Each request requires one unit of service capacity; requests are interchangeable at this level of abstraction.
3. The server is work-conserving in the model: it uses as much of the specified capacity as possible when work is available.
4. There are no drops, cancellations, retries or other external changes to the count.
5. Arrival counts and capacities are specified independently of the model for the prediction being examined.

These are modelling assumptions, not facts about every real server. The first assumption in particular replaces within-interval arrival timing with a discrete convention.

### Step 5 — Derive the balance equation

At the start of an interval, $q_t$ requests are outstanding. Including new arrivals gives a total of $q_t+a_t$ requests available for service.

After $d_t$ completions, the remaining count is

$$
q_{t+1}=q_t+a_t-d_t. \tag{1.1}
$$

The server cannot complete more requests than are available or more than its specified capacity. Since it uses all possible capacity, we obtain

$$
d_t=\min(c_t,q_t+a_t). \tag{1.2}
$$

The minimum function returns the smaller of its arguments. Substituting Equation (1.2) into Equation (1.1) gives

$$
q_{t+1}=q_t+a_t-\min(c_t,q_t+a_t).
$$

There are two possibilities.

If $q_t+a_t\geq c_t$, service completes $c_t$ requests, leaving $q_t+a_t-c_t$.

If $q_t+a_t<c_t$, all available requests are completed, leaving zero.

We can express both cases using one equation:

$$
\boxed{q_{t+1}=\max(0,q_t+a_t-c_t).} \tag{1.3}
$$

The maximum function returns the greater of its arguments. It prevents a prediction of negative outstanding work, and the derivation explains why it appears. It is not an arbitrary correction appended to conceal an error.

Equation (1.3) is a **recurrence relation**: it expresses a value at the next index in terms of values at the current index. Given $q_0$ and the input sequences, we can repeatedly apply it to determine the evolution of the system.

### Worked example 1.3 — A burst and recovery

Let the initial backlog be zero. The server can complete 100 requests each interval. For the first three intervals, 120 requests arrive per interval. For the next four, arrivals decrease to 80 per interval.

| Interval $t$ | Starting backlog $q_t$ | Arrivals $a_t$ | Capacity $c_t$ | Completed $d_t$ | Ending backlog $q_{t+1}$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 120 | 100 | 100 | 20 |
| 1 | 20 | 120 | 100 | 100 | 40 |
| 2 | 40 | 120 | 100 | 100 | 60 |
| 3 | 60 | 80 | 100 | 100 | 40 |
| 4 | 40 | 80 | 100 | 100 | 20 |
| 5 | 20 | 80 | 100 | 100 | 0 |
| 6 | 0 | 80 | 100 | 80 | 0 |

During the overload, the backlog grows by 20 requests per interval. After the reduction in arrival count, the server drains the backlog by 20 per interval until it reaches zero.

```text
Backlog (requests)
60 |             *
40 |         *       *
20 |     *               *
 0 | *                       *   *
   +--------------------------------
     0   1   2   3   4   5   6   7
             Elapsed intervals
```

*Figure 1.2 — Predicted backlog during a sustained burst followed by recovery. Each plotted point is a discrete observation, not a statement about the trajectory within an interval.*

This illustrates a subtle point: removing the cause of congestion does not immediately remove the accumulated consequences of congestion. When demand falls below capacity, the server still needs time to process the work already outstanding.

## 1.9 Analytical and numerical solutions

Once a model is formulated, how should we solve it?

An analytical solution is a mathematical expression or characterization obtained through reasoning. A numerical solution is obtained using computational procedures that evaluate or approximate the solution for specified inputs. Numerical computation is not always approximate: when working with bounded or arbitrary-precision integers, the arithmetic involved in a count-based model can be exact.

### 1.9.1 Solving the constant-input model

Suppose $a_t=a$ and $c_t=c$ in every interval. If $a\geq c$, the backlog cannot decrease, so Equation (1.3) becomes

$$
q_{t+1}=q_t+(a-c).
$$

Expanding the first few steps,

$$
\begin{aligned}
q_1&=q_0+(a-c),\\
q_2&=q_0+2(a-c),\\
q_3&=q_0+3(a-c).
\end{aligned}
$$

The pattern suggests $q_t=q_0+t(a-c)$. We can check it for every nonnegative integer index by observing that it holds at $t=0$ and, whenever it holds at $t$, adding $a-c$ produces the claimed expression at $t+1$. This style of argument is mathematical induction, developed formally in Chapter 2.

If $a<c$, the backlog decreases by $c-a$ until it reaches zero. It then remains at zero, because arrivals can be handled within each interval. Combining both cases yields

$$
\boxed{q_t=\max(0,q_0+t(a-c)).} \tag{1.4}
$$

Equation (1.4) is an explicit formula, sometimes called a **closed-form solution**. It computes the backlog directly without calculating all preceding states. It is valid for the constant-input model with the stated discrete service convention.

### Recovery time

If $q_0>0$ and $c>a$, recovery occurs at the first integer index $t$ satisfying

$$
q_0-t(c-a)\leq 0.
$$

Rearranging,

$$
t\geq\frac{q_0}{c-a}.
$$

Therefore the number of intervals needed to empty the outstanding backlog is

$$
t_{\mathrm{clear}}
=
\left\lceil\frac{q_0}{c-a}\right\rceil,
$$

where $\lceil x\rceil$ denotes the smallest integer greater than or equal to $x$. If $q_0=65$ and $c-a=20$, the ratio is 3.25, so four intervals are required.

If $q_0=0$, the backlog is already empty at the initial observation. If $q_0>0$ and $c\leq a$, the constant-input model never drains the backlog to zero.

### 1.9.2 When computation is preferable

When arrivals and capacity vary from interval to interval, applying Equation (1.4) with average values need not reproduce the final state. For example, with $q_0=0$, capacities of 100 in both intervals and arrivals of 0 followed by 200, the final backlog is 100. Replacing the arrivals with their average of 100 in both intervals predicts zero. Unused service capacity in an early interval cannot be stored for later use.

We can still compute the exact discrete trajectory by applying Equation (1.3) repeatedly. More complex problems may require approximate numerical algorithms whose errors and convergence must be studied.

The important principle is not that analytical solutions are always superior. They often expose relationships and qualitative properties that a single computational run conceals; computational methods provide flexibility when direct formulas are unavailable or impractical.

## 1.10 Computational laboratory — A minimal server simulator

The first computational laboratory deliberately uses only standard Python. Its purpose is to implement an already-derived mathematical model, not to replace modelling with programming.

Save the following code as `server_backlog.py`.

```python
from collections.abc import Sequence


def simulate(
    arrivals: Sequence[int],
    capacities: Sequence[int],
    initial_backlog: int = 0,
) -> list[int]:
    """Return q_0, q_1, ..., q_T under the discrete count model."""
    if len(arrivals) != len(capacities):
        raise ValueError("One capacity count is required per interval.")

    for values in ([initial_backlog], arrivals, capacities):
        for value in values:
            if type(value) is not int or value < 0:
                raise ValueError("Request counts must be nonnegative integers.")

    backlog = initial_backlog
    history = [backlog]

    for arrived, capacity in zip(arrivals, capacities):
        available = backlog + arrived
        completed = min(capacity, available)
        backlog = available - completed
        history.append(backlog)

    return history


def constant_input_backlog(
    initial_backlog: int, arrivals: int, capacity: int, t: int
) -> int:
    """Equation (1.4), with nonnegative integer inputs."""
    for value in (initial_backlog, arrivals, capacity, t):
        if type(value) is not int or value < 0:
            raise ValueError("Inputs must be nonnegative integers.")

    return max(0, initial_backlog + t * (arrivals - capacity))


if __name__ == "__main__":
    arrivals = [120, 120, 120, 80, 80, 80, 80]
    capacities = [100] * len(arrivals)

    history = simulate(arrivals, capacities)

    for t, backlog in enumerate(history):
        print(f"{t}: {backlog}")

    assert history == [0, 20, 40, 60, 40, 20, 0, 0]

    # Boundary cases and comparison against the analytical solution.
    assert simulate([], [], 7) == [7]
    assert simulate([0, 0], [5, 5], 6) == [6, 1, 0]
    assert simulate([3, 4], [0, 0]) == [0, 3, 7]

    for q0 in range(6):
        for a in range(6):
            for c in range(6):
                trajectory = simulate([a] * 8, [c] * 8, q0)
                assert all(
                    q == constant_input_backlog(q0, a, c, t)
                    for t, q in enumerate(trajectory)
                )

    # The same total arrivals can create a different final backlog.
    assert simulate([0, 200], [100, 100])[-1] == 100
    assert simulate([100, 100], [100, 100])[-1] == 0

    print("All checks passed.")
```

Expected output:

```text
0: 0
1: 20
2: 40
3: 60
4: 40
5: 20
6: 0
7: 0
All checks passed.
```

The list `history` includes the initial state, which means a simulation over $T$ intervals returns $T+1$ values. Inside each loop iteration, `available` corresponds to $q_t+a_t$ and `completed` to $d_t$. The final assignment implements conservation of requests. The program does not require a numerical library or a solver.

For a simulation over $T$ intervals, the number of arithmetic operations grows proportionally to $T$, commonly written $O(T)$. The stored history also contains a number of entries proportional to $T$. If only the final backlog is needed, a variant can retain only the latest value rather than the entire sequence.

In contrast, Equation (1.4) requires a fixed number of arithmetic operations for constant inputs. Strictly, the cost of arithmetic on arbitrary-size integers can grow with their bit lengths; the comparison here counts arithmetic operations.

### Laboratory tasks

1. Run the simulator. Change the starting backlog to 25 and record the new trajectory.
2. Compare a capacity of 100 with a capacity of 110 over the original arrival sequence.
3. Extend the simulator to record completion counts and check the conservation relationship in each interval.
4. Implement the recurrence directly using `max(0, backlog + arrived - capacity)`. Compare its results to the original simulator across a collection of valid inputs.
5. Add an optional maximum queue size and an explicit count of rejected requests. Redefine the event ordering before changing the recurrence.

Do not begin the fifth task by modifying the code. Design the model first. Decide whether a request can be admitted when the queue is currently full but there will be service capacity later in the same interval. Different conventions produce different results.

## 1.11 Modelling as a scientific process

The work does not end when the expressions have been derived or the program has passed its tests.

A mathematical model is typically developed through an iterative process:

```text
  Real-world question
          |
          v
  Scope and assumptions <-----------------------+
          |                                     |
          v                                     |
  Mathematical formulation                      |
          |                                     |
          v                                     |
  Analysis and computation                      |
          |                                     |
          v                                     |
  Verification, validation and interpretation --+
          |
          v
  Conclusions within the model's domain of validity
```

*Figure 1.3 — The modelling cycle. Evidence of a weakness may require revising assumptions, mathematical relationships or the question itself.*

Banerjee [1, Chapter 1] discusses model construction, assumptions and the usefulness of schematic representations before formalization. Heinz [2, Chapter 1] examines model development and assessment against observations. The server formulation in this chapter applies those general practices to a discrete computing workload.

### Verification versus validation

**Verification** asks whether the mathematical or computational implementation is correct relative to its specification. For our simulator, a useful check is that the number of outstanding requests plus all completed requests equals the initial outstanding count plus all arrivals.

For a horizon of $T$ intervals,

$$
q_T+\sum_{t=0}^{T-1}d_t
=
q_0+\sum_{t=0}^{T-1}a_t.
$$

The summation symbol $\sum$ means to add the indicated quantities over the specified range of indices. This equation follows by adding Equation (1.1) across successive intervals: the intermediate backlog terms cancel. It is an example of an **invariant**, a property preserved in the evolution of the model.

**Validation** asks whether the model is suitable for the real system and intended purpose. For instance, we could obtain server logs recording accepted requests, actual completions and outstanding counts at interval boundaries, and compare measured backlog with its predicted counterpart.

Passing the simulator tests does not establish the validity of the model for a live server.

### An illustrative validation experiment

Suppose a separate monitoring experiment, with known initial backlog zero and specified capacities of 100 per interval, produced the following *hypothetical* measurements. They are synthetic teaching values rather than measurements of a deployed service.

| Elapsed intervals | Predicted backlog | Observed backlog |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | 20 | 23 |
| 2 | 40 | 47 |
| 3 | 60 | 71 |

Define the residual as the difference between the observation and model prediction:

$$
e_t=q_t^{\mathrm{obs}}-q_t^{\mathrm{pred}}.
$$

At the first three noninitial observations, the residuals are 3, 7 and 11 requests. Their mean absolute error is

$$
\operatorname{MAE}=\frac{3+7+11}{3}=7
$$

requests.

One possible explanation is that service capacity was overestimated. However, residuals alone do not identify the cause; the measured arrivals may differ from the assumed counts, measurement boundaries may be inconsistent, or requests may differ in service effort.

We could investigate these possibilities by collecting additional observations and estimating parameters using a calibration dataset. To evaluate a fitted model fairly, we should also test its predictions on separate data not used to fit its parameters. Volume III will study statistical estimation and model validation in depth.

### From modelling to optimization

Suppose we can rent processing capacity in increments of 10 requests per interval. For a planned four-interval workload of 120 arrivals per interval, starting from zero backlog, we may wish to find the smallest offered capacity satisfying an ending-backlog limit of 30.

Using the constant-input model,

$$
\max(0,4(120-c))\leq 30.
$$

This gives $c\geq112.5$. Because the offered capacities are multiples of 10, the smallest feasible choice is 120 requests per interval. A capacity of 110 would produce 40 outstanding requests and fail the requirement.

We have moved from predicting the behavior of a specified system to choosing a configuration that satisfies a requirement. If larger capacities cost more, minimizing feasible capacity could serve as a simple optimization objective.

More generally, optimization requires the specification of a measurable objective, variables that may be chosen, and constraints on those choices [3, Chapter 1]. The operational model tells us how decisions affect the quantity of interest; the optimization model uses that relationship to select a decision.

## 1.12 Limits, extensions and common mistakes

The simplicity of our server model is deliberate. Its limitations indicate how a more sophisticated representation might be built.

| Simplifying assumption | What it excludes | Possible extension |
|---|---|---|
| Identical request service effort | Heterogeneous requests | Remaining work measured in service units |
| Fixed time intervals | Precise arrival and completion times | Discrete-event or continuous-time model |
| Prespecified capacities | Workload-dependent processing performance | Capacity as a function of state and configuration |
| All arrivals accepted | Admission control and losses | Explicit accepted and rejected counts |
| No randomness in the inputs | Future arrival and service uncertainty | Stochastic arrival and service processes |
| Backlog as the sole dynamic state | Waiting-time distribution, priorities and active work | Augmented state and scheduling model |

We should not conclude that a richer model is automatically better. More parameters may be harder to estimate, additional state may increase computational cost, and extra details that do not affect the target question may obscure an otherwise useful structure.

Some common mistakes follow.

**Beginning with an algorithm.** Selecting a solver before formulating the system can encourage us to distort the real problem to fit the algorithm. Understand the question first.

**Treating assumptions as findings.** If a model assumes capacity is constant, a resulting simulation cannot by itself establish that capacity really is constant.

**Ignoring boundary cases.** An equation predicting negative request counts indicates that a constraint, mechanism or domain may have been omitted.

**Confusing test results with proofs.** Testing small input values can reveal defects and provide confidence, but generally cannot prove a claim about every possible input.

**Overinterpreting an aggregate quantity.** The outstanding count is useful for measuring congestion, but it does not determine an individual request's latency. Two request populations with the same count may have different waiting times and service demands.

These lessons transfer to financial markets, energy systems, networks and physical controllers. The disciplined construction of a model precedes the mathematical analysis of any of them.

## Chapter summary

A mathematical model is a purpose-built representation of selected features of a system. Abstraction enables reasoning by omitting irrelevant information, while generalization reveals structures that recur across applications. Variables, parameters, unknowns and decisions play roles determined by the question being investigated. Equations describe relationships; inequalities express bounds and requirements.

Mathematical conclusions derive their force from clear definitions and valid arguments under explicitly stated assumptions. Empirical conclusions require observations and cannot be obtained from symbolic reasoning alone. A model can be logically valid yet inadequate for the real problem.

The chapter's central example illustrates this progression: starting from conservation of accepted requests, we derived a recurrence that respects finite service capacity and nonnegative backlog, investigated constant and changing inputs, implemented a simulator, and considered its verification and validation.

## Exercises

The exercises are ordered roughly from conceptual understanding to formulation and investigation. Attempt them independently before consulting any accompanying solution material. Brief hints follow selected exercises.

### A. Concepts and interpretation

**1.1** Explain why knowing a server's processor architecture may not be necessary when studying aggregate backlog growth. Identify a question for which processor architecture could matter.

**1.2** Distinguish a variable, a parameter, an unknown and a decision variable. Using $q_t=q_0+t(a-c)$, describe a problem in which $c$ plays each of these latter three roles.

**1.3** Explain the difference between a mathematical object and its representation in a program. Give an example of an error that a programming language's type system might fail to catch.

**1.4** Classify each statement as a definition, assumption, empirical observation, identity or mathematical consequence:

a. Each accepted request requires one unit of service.  
b. The first interval contained 75 observed arrivals.  
c. $q_t$ denotes the outstanding count at the beginning of interval $t$.  
d. $(x-y)^2=x^2-2xy+y^2$ for all real $x,y$.  
e. If the initial count and every arrival count are zero, the server's backlog remains zero.

**1.5** Give a constraint that is necessary, but not sufficient, for a server state to be feasible.

### B. Calculation and derivation

**1.6** A server has 10 outstanding requests, receives 35 requests per interval and can complete 30. Determine the outstanding count after eight intervals.

**1.7** A server begins with 73 outstanding requests. Every subsequent interval has 45 arrivals and capacity 60. Calculate the first interval boundary at which the backlog reaches zero.

**1.8** Starting from Equation (1.1), derive Equation (1.3) by separating the cases where available work exceeds capacity and where capacity is sufficient.

**1.9** A server has initial backlog 20, arrivals $[5,100,10,40]$ and capacities $[30,50,30,20]$. Construct a trace of the backlog and completions.

**1.10** Suppose arrival and service capacity rates are respectively 40 and 35 requests per second. Derive the backlog change during a two-second interval under full service utilization. Explain what would be wrong with simply adding the difference of the rates to the backlog.

**1.11** Demonstrate using a counterexample why equality of average arrival and capacity counts over a finite horizon does not imply that the final backlog is zero.

### C. Reasoning and proof

**1.12** Show that Equation (1.3) preserves nonnegative backlog for all nonnegative initial counts and input counts.

**1.13** Under the work-conserving model, prove that the backlog grows between two successive observation times if and only if $a_t>c_t$.

**1.14** Derive the conservation invariant for a horizon of $T$ intervals by adding the per-interval balance equations.

**1.15** Under constant arrivals $a$ and capacity $c$, with $c>a$, prove that the backlog becomes zero after finitely many intervals and stays zero.

### D. Modelling

**1.16** Model a warehouse receiving daily deliveries and making daily shipments. Specify the stored quantity, units, assumptions and constraints. Explain how the model changes when storage capacity is finite.

**1.17** A server can process at most 50 requests per interval. Given a finite buffer of 80 outstanding requests, formulate a model with explicit rejected arrivals. State whether admission occurs before or after service, and account for all incoming work in the balance equation.

**1.18** A computing cluster has two worker groups with different capacities, and requests can be distributed between them. Propose a state representation and interval balance equations for both groups. Identify a constraint on the total number assigned.

### E. Implementation and investigation

**1.19** Extend the Python simulator to return both backlog and completed requests. Add tests for conservation and capacity bounds.

**1.20** Construct two arrival sequences with equal total arrivals but different final backlogs under the same constant capacity. Generalize your investigation to different initial backlog values.

**1.21** Generate a synthetic server trace where the service capacity changes midway through the experiment. Compare predictions from a constant-capacity model against the trace. Define a residual measure and discuss the conditions under which the simpler model is still useful.

### Selected hints

- **1.7:** Determine how much backlog is removed per interval, then consider the first *whole* number of intervals sufficient to remove the starting work.
- **1.11:** Place a burst near the end of one arrival sequence and near the beginning of another.
- **1.13:** Analyze Equation (1.3) separately for $a_t>c_t$ and $a_t\leq c_t$.
- **1.14:** Write out the sums of the balance equations for three intervals first. Which intermediate quantities cancel?
- **1.17:** Give rejected requests their own variable. A conservation expression must count them rather than silently discard them.

## Further reading

1. Banerjee, Sandip. *Mathematical Modeling: Models, Analysis and Applications*. 2nd ed., CRC Press, 2022. Chapter 1, especially Sections 1.1 and 1.10. For the purpose of modelling, assumptions and the model-building workflow.
2. Heinz, Stefan. *Mathematical Modeling*. Springer, 2011. Preface and Chapter 1, especially Section 1.2. For systematic model development, interpretation and comparison with observations.
3. Nocedal, Jorge and Stephen J. Wright. *Numerical Optimization*. Springer, 1999. Chapter 1. For the transition from model formulation to optimization algorithms and the assessment of their solutions.

The worked examples, diagrams, simulator and exercises in this chapter are constructed specifically for this series. The referenced texts provide broader study material rather than the source of the numerical examples.

## Looking ahead

Chapter 2 — *Sets, Logic and Proof* — will develop the formal foundations underlying several ideas introduced here. We will learn to specify collections of objects precisely, express mathematical claims using logic and quantifiers, and construct proofs using methods such as direct reasoning, contradiction and induction. These tools will allow us to move from intuitive arguments about particular systems to precise mathematical statements with clearly stated conditions.

