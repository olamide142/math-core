# Chapter 3 — Numbers and Functions

> A formula is not a function until we know where it is allowed to operate. A number is not a measurement until we know what it represents.

*Mathematical Systems and Optimization — Volume I: Mathematical Foundations*

## Learning objectives

By the end of this chapter, you should be able to:

- Explain why different number systems exist and select an appropriate numerical domain for a model.
- Manipulate algebraic expressions, equations, inequalities, powers, roots and logarithms while preserving their domains and solution sets.
- Interpret intervals, absolute values, bounds and distances on the real number line.
- Define functions rigorously using domains, codomains and unique outputs.
- Distinguish the image of a function from its codomain, and an inverse image from an inverse function.
- Establish injectivity, surjectivity and bijectivity, and construct inverse functions when they exist.
- Compose functions and distinguish linear, affine, nonlinear and piecewise-defined transformations.
- Recognize common functional families, including polynomial, rational, exponential, logarithmic and periodic functions.
- Represent observations, state transitions, constraints and policies as mathematical mappings.
- Distinguish exact mathematical numbers from finite computational representations and evaluate a composed decision model in Python.

Chapter 2 developed sets, relations, logical statements and proof techniques. In this chapter, these tools are applied to the objects that dominate mathematical modelling: numbers and functions. Calculus will subsequently explain local change, accumulation and limiting behavior. For now, our goal is to understand the objects to which those operations will be applied.

## 3.1 Why numbers and functions matter

Suppose we operate a computing cluster containing up to eight identical workers. We would like to determine how much computation the cluster can perform, how much power it consumes and how many workers should be active under a given demand.

Consider a simple hypothetical model. Each active worker can process 30 requests per interval. A shared resource limits total cluster throughput to 150 requests per interval. An idle cluster consumes 40 watts; each active worker adds 18 watts under the assumed operating conditions.

Let $n$ be the number of active workers. Then

$$
n\in\{0,1,2,3,4,5,6,7,8\}.
$$

The capacity and power models are

$$
Q(n)=\min(30n,150),
\qquad
P(n)=40+18n.
$$

Here $Q(n)$ is measured in requests per interval and $P(n)$ in watts.

| Active workers $n$ | Capacity $Q(n)$ | Power $P(n)$ (W) |
|---:|---:|---:|
| 0 | 0 | 40 |
| 1 | 30 | 58 |
| 2 | 60 | 76 |
| 3 | 90 | 94 |
| 4 | 120 | 112 |
| 5 | 150 | 130 |
| 6 | 150 | 148 |
| 7 | 150 | 166 |
| 8 | 150 | 184 |

We need to answer several distinct questions.

Can the number of workers equal 2.5? Not if it counts physical workers, although a continuous approximation might be useful in a different model.

Can capacity be negative? Not in this model.

Does increasing the worker count always increase capacity? No. After five workers, the shared bottleneck prevents additional throughput.

Can we recover worker count uniquely from a capacity observation? Not always. The observation of 150 requests per interval is compatible with four different worker counts.

Can we assign a worker count to a demand level? Yes, provided the demand lies within the supported range, and provided we specify a selection rule when multiple configurations are feasible.

Each question is mathematical. The first two concern numerical domains. The third concerns a property of a function. The fourth concerns invertibility. The fifth concerns decision mappings.

This example illustrates why mathematical sophistication does not begin with a complicated formula. It begins by selecting the correct domain and understanding what a relationship says about it.

## 3.2 The number systems

### 3.2.1 Natural numbers and integers

The natural numbers arise from counting. Throughout this volume, we use

$$
\mathbb N=\{1,2,3,\ldots\}
$$

and

$$
\mathbb N_0=\{0,1,2,3,\ldots\}.
$$

The distinction matters in modelling. A worker identifier might start at 1, while an outstanding-request count must be allowed to equal zero.

Natural numbers support addition and multiplication. For instance, adding two nonnegative request counts gives another nonnegative request count.

Subtraction presents a difficulty. Although $7-3=4$ is a nonnegative integer, $3-7=-4$ is not. We therefore introduce the integers:

$$
\mathbb Z=\{\ldots,-3,-2,-1,0,1,2,3,\ldots\}.
$$

Integers allow signed quantities. A change in inventory can be negative even when inventory itself must be nonnegative. If a queue decreases from 80 to 50 requests, its change is

$$
\Delta q=50-80=-30.
$$

The change belongs to $\mathbb Z$, while both queue counts belong to $\mathbb N_0$.

The difference demonstrates a useful principle: a quantity and a change in that quantity need not inhabit the same mathematical domain.

### 3.2.2 Rational numbers

Integers are closed under addition, subtraction and multiplication. This means that applying one of those operations to two integers produces another integer.

They are not closed under division. Dividing 5 by 2 gives 2.5, which is not an integer.

A **rational number** is a number that can be written as a ratio of two integers with a nonzero denominator:

$$
\mathbb Q=
\left\{\frac{p}{q}:p,q\in\mathbb Z,\ q\ne0\right\}.
$$

Examples include

$$
\frac34,\quad-\frac52,\quad0,\quad7.
$$

Every integer is rational because $n=n/1$.

The representation of a rational number is not unique. For instance,

$$
\frac12=\frac24=\frac{17}{34}.
$$

For nonzero denominators $b$ and $d$,

$$
\frac ab=\frac cd
\quad\Longleftrightarrow\quad
ad=bc.
$$

We generally simplify fractions to a form in which numerator and denominator have no common positive divisor greater than one, with positive denominator.

Rational numbers are useful whenever exact ratios matter. If 3 of 8 requests failed, the observed failure proportion is exactly $3/8$. Its decimal representation is $0.375$.

Other rational numbers have repeating decimal expansions. For example,

$$
\frac13=0.333\ldots.
$$

A finite approximation such as $0.333$ is not equal to $1/3$. The distinction between an exact object and its representation will matter when we study numerical algorithms.

### 3.2.3 Irrational and real numbers

Not every numerical magnitude can be represented by a ratio of integers.

Consider a square whose sides have length one. The Pythagorean relationship gives its diagonal length $d$ as

$$
d^2=1^2+1^2=2.
$$

Since length is nonnegative, $d=\sqrt2$.

We can prove that $\sqrt2$ is irrational using a proof technique from Chapter 2.

**Proposition 3.1.** There are no integers $p,q$ with $q\ne0$ such that $\sqrt2=p/q$.

**Proof.** Suppose the contrary. Choose a fraction $p/q$ in lowest terms, with $q>0$, representing $\sqrt2$. Squaring,

$$
p^2=2q^2.
$$

Thus $p^2$ is even, so $p$ is even by Proposition 2.4. Write $p=2k$ for some integer $k$. Then

$$
4k^2=2q^2,
\qquad q^2=2k^2.
$$

Consequently $q$ is also even. Both $p$ and $q$ have the common factor 2, contradicting the assumption that the fraction is in lowest terms. Hence $\sqrt2$ is irrational. $\square$

The real numbers, denoted by $\mathbb R$, include rational and irrational numbers. The familiar constants $\pi$ and $e$ are also irrational.

A real number may represent a measured length, voltage, latency, temperature, price or a theoretical numerical quantity. A real-valued model treats these magnitudes as belonging to a continuous number system, whether or not a measurement device can distinguish arbitrarily close values.

There is a deep distinction between the rationals and the reals. Both allow arithmetic, and there is a rational number between any two distinct real numbers. But the rational number system has gaps in the sense relevant to limits and bounds: a sequence of rational approximations can approach a value such as $\sqrt2$ that is not rational.

The real numbers satisfy a property called **completeness**. In one common formulation, every nonempty subset of $\mathbb R$ that is bounded above has a least upper bound in $\mathbb R$. We will examine its consequences later. This property is a central foundation of real analysis, not merely a consequence of having decimal representations.

### 3.2.4 Complex numbers

The real number system still does not contain solutions to every polynomial equation. Consider

$$
x^2+1=0.
$$

Every real square is nonnegative, so no real number solves this equation.

The complex numbers extend the real numbers by introducing an imaginary unit $i$ satisfying

$$
i^2=-1.
$$

A complex number has the form

$$
z=a+bi,\qquad a,b\in\mathbb R.
$$

The number $a$ is the real part, $b$ is the imaginary part, and $\mathbb C$ denotes the set of complex numbers.

Complex arithmetic follows from distributing ordinary operations and using $i^2=-1$. For example,

$$
\begin{aligned}
(2+3i)(1-2i)
&=2-4i+3i-6i^2\\
&=8-i.
\end{aligned}
$$

The complex conjugate of $z=a+bi$ is $\overline z=a-bi$. Multiplying gives

$$
z\overline z=a^2+b^2.
$$

Its modulus is

$$
|z|=\sqrt{a^2+b^2}.
$$

For example, $|3+4i|=5$. Geometrically, complex numbers can be represented as points in a plane, and their moduli are distances from the origin.

To divide two complex numbers, provided the denominator is nonzero, multiply numerator and denominator by the conjugate of the denominator. For example,

$$
\frac{3+i}{1-2i}
=\frac{(3+i)(1+2i)}{(1-2i)(1+2i)}
=\frac{1+7i}{5}.
$$

Complex numbers are important in applied mathematics, particularly in signal processing, differential equations, control theory and eigenvalue analysis. They do not generally have a natural numerical ordering analogous to the ordinary order of real numbers that is compatible with field arithmetic. We therefore cannot freely write inequalities such as $z_1<z_2$ without defining a comparison rule.

Higham [1, Article I.2, Section 2] develops the complex representation, conjugate and modulus in the wider language of applied mathematics. Here we introduce them only sufficiently to establish the numerical hierarchy.

### 3.2.5 The containment hierarchy

These number systems fit inside one another, using their standard identifications:

$$
\mathbb N\subsetneq\mathbb N_0
\subsetneq\mathbb Z
\subsetneq\mathbb Q
\subsetneq\mathbb R
\subsetneq\mathbb C.
$$

```text
Complex numbers
  Real numbers
    Rational numbers
      Integers
        Nonnegative integers
          Positive integers
```

*Figure 3.1 — Each collection contains all the elements of the collections nested within it, but also contains elements excluded from the smaller collections.*

| Domain | Useful for modelling | Representative example |
|---|---|---|
| $\mathbb N_0$ | Counts, discrete time, cardinalities | 120 jobs |
| $\mathbb Z$ | Signed counts and differences | −30 requests |
| $\mathbb Q$ | Exact fractional quantities and rates | $3/8$ failure proportion |
| $\mathbb R$ | Continuous quantities and mathematical analysis | Temperature, time, energy |
| $\mathbb C$ | Oscillatory and spectral models | Complex eigenvalue |

Choosing a broader domain is not always an improvement. If a problem requires a number of physical vehicles, an integer domain encodes a genuine restriction. Replacing it with the real numbers produces a different mathematical problem, called a relaxation in many optimization contexts. A relaxed solution can be valuable but may not itself be implementable.

### 3.2.6 Arithmetic structure

We often use arithmetic properties without naming them. Their validity depends in part on the domain.

Let $a,b,c\in\mathbb R$. Some fundamental properties are:

| Property | Addition | Multiplication |
|---|---|---|
| Closure | $a+b\in\mathbb R$ | $ab\in\mathbb R$ |
| Commutativity | $a+b=b+a$ | $ab=ba$ |
| Associativity | $(a+b)+c=a+(b+c)$ | $(ab)c=a(bc)$ |
| Identity | $a+0=a$ | $a\cdot1=a$ |
| Inverse | $a+(-a)=0$ | $a(1/a)=1$, if $a\ne0$ |

Distributivity connects the operations:

$$
a(b+c)=ab+ac.
$$

A set with suitably defined addition and multiplication satisfying the field axioms is called a **field**. In particular, $\mathbb Q$, $\mathbb R$ and $\mathbb C$ are fields, whereas $\mathbb Z$ is not a field: many nonzero integers lack multiplicative inverses within the integers.

The real numbers are an ordered field, meaning that the arithmetic is compatible with their ordinary ordering. The complex numbers cannot be ordered compatibly with the field operations in the same way. Indeed, in an ordered field every square is nonnegative, but $i^2=-1$ would violate that property.

These distinctions matter when we study vector spaces and linear algebra. A vector space must specify the field from which its scalars are drawn.

They also matter in computing: even though exact real addition is associative, floating-point addition can fail to satisfy associativity due to rounding. Section 3.11 returns to this issue.

## 3.3 Real numbers, intervals and inequalities

### 3.3.1 The number line

The real number line provides a geometric interpretation of order. Values increase from left to right, and the distance between two points is nonnegative.

```text
       -3      -2      -1       0       1       2       3
 <------+-------+-------+-------+-------+-------+-------+------>
                               origin
```

*Figure 3.2 — The real number line. The ordering and distance between points are distinct concepts.*

If $x<y$, then $x+c<y+c$ for any real $c$. Adding the same quantity preserves the ordering.

Multiplication has a sign-dependent effect. If $c>0$, then

$$
x<y\Rightarrow cx<cy.
$$

If $c<0$, then

$$
x<y\Rightarrow cx>cy.
$$

For $c=0$, both products are equal.

For example, solving

$$
-3x+5\leq11
$$

requires subtracting 5 and dividing by the negative number $-3$:

$$
-3x\leq6
\quad\Longleftrightarrow\quad
x\geq-2.
$$

Forgetting to reverse the inequality would produce the wrong feasible set.

### 3.3.2 Intervals

Intervals describe connected portions of the number line. For real numbers $a<b$:

| Notation | Set of real values | Endpoints |
|---|---|---|
| $[a,b]$ | $\{x:a\leq x\leq b\}$ | Both included |
| $(a,b)$ | $\{x:a<x<b\}$ | Neither included |
| $[a,b)$ | $\{x:a\leq x<b\}$ | Left included |
| $(a,b]$ | $\{x:a<x\leq b\}$ | Right included |
| $[a,\infty)$ | $\{x:x\geq a\}$ | Starts at $a$ |
| $(-\infty,b)$ | $\{x:x<b\}$ | Ends immediately before $b$ |

The symbol $\infty$ is not an ordinary real number. An unbounded interval does not contain infinity as an endpoint.

The distinction between strict and non-strict inequalities has practical implications. A voltage regulator with admissible output $[4.9,5.1]$ volts includes both extremes. If the specification instead uses $(4.9,5.1)$, those exact values are excluded.

An interval is a set of real numbers. If an integer count must fall between 0 and 8, the domain is $[0,8]\cap\mathbb Z$, not the entire interval $[0,8]$.

### 3.3.3 Absolute value and distance

For a real number $x$, its absolute value is

$$
|x|=
\begin{cases}
x,&x\geq0,\\
-x,&x<0.
\end{cases}
$$

It represents the distance between $x$ and zero. More generally, the distance between real numbers $x$ and $y$ is $|x-y|$.

Suppose a server's target latency is 20 ms and its measured latency is 23 ms. The signed error is $23-20=3$ ms, and the absolute error is $|23-20|=3$ ms.

If the measured latency is 17 ms, the signed error is $-3$ ms but the absolute error remains 3 ms.

For $r\geq0$,

$$
|x-a|\leq r
\quad\Longleftrightarrow\quad
a-r\leq x\leq a+r.
\tag{3.1}
$$

The inequality on the left specifies a distance from $a$; the right specifies an interval around $a$.

For example, requiring an output to remain within 0.2 volts of 5 volts is equivalent to requiring

$$
4.8\leq x\leq5.2.
$$

Absolute values satisfy the **triangle inequality**:

$$
|x+y|\leq |x|+|y|.
\tag{3.2}
$$

To establish this, observe that $-|x|\leq x\leq|x|$ and $-|y|\leq y\leq|y|$. Adding the two bounding inequalities yields

$$
-(|x|+|y|)\leq x+y\leq |x|+|y|.
$$

By Equation (3.1) with $a=0$, Equation (3.2) follows.

This inequality is useful when combining uncertainties or bounding numerical errors. If two additive sources of error have absolute values at most $0.3$ and $0.5$, then their combined absolute error cannot exceed $0.8$. The bound can be loose because their signs may differ.

We will generalize the idea of absolute value and distance to vectors using norms.

### 3.3.4 Bounds, minimum and maximum

Let $A$ be a nonempty subset of $\mathbb R$. A real number $u$ is an **upper bound** of $A$ when

$$
\forall x\in A,\quad x\leq u.
$$

Similarly, $l$ is a lower bound when every member is at least $l$.

A **maximum** is an upper bound that belongs to the set; a **minimum** is a lower bound that belongs to the set.

For $A=\{1,3,5\}$, 5 is the maximum and 1 is the minimum. The number 6 is also an upper bound, but it is not a maximum.

The **supremum**, $\sup A$, is the least upper bound, and the **infimum**, $\inf A$, is the greatest lower bound.

Consider the open interval $A=(0,1)$:

$$
\inf A=0,\qquad\sup A=1.
$$

Neither belongs to $A$, so the set has no minimum and no maximum.

```text
    inf A                         sup A
      0                             1
 -----o=============================o-----
      excluded                      excluded
```

*Figure 3.3 — A bounded set need not attain its bounds.*

Why does this matter? An optimization problem can have a finite best achievable bound without having a feasible decision that attains it. Chapter 2 gave a simple instance of this problem. Volume II will establish conditions under which an optimum is attained.

## 3.4 Algebra as a method of preserving relationships

Algebra is the manipulation of mathematical expressions under explicit rules. Its purpose in modelling is not merely to simplify notation, but to expose unknown quantities, derive constraints and establish consequences.

### 3.4.1 Expressions, equations and identities

An expression such as $3x+7$ denotes a quantity depending on $x$.

An equation such as

$$
3x+7=22
$$

asserts equality and may be satisfied only for certain values of $x$.

An **identity** holds for every permissible value of the variables. For instance,

$$
(a+b)^2=a^2+2ab+b^2.
$$

Expanding the left yields

$$
(a+b)(a+b)=a^2+ab+ba+b^2,
$$

and commutativity gives $ab=ba$.

The equation $x^2=9$, by contrast, is not an identity over $\mathbb R$: its solution set is $\{-3,3\}$.

The distinction matters when interpreting a mathematical model. A defining relationship is imposed by the model, an identity follows from algebraic properties, and a particular equation may represent a condition we need to solve.

### 3.4.2 Rearranging equations

To solve an equation, we generally apply operations to both sides that preserve equality and, when possible, preserve the complete solution set.

For an affine relationship

$$
y=ax+b,
$$

with $a\ne0$, subtract $b$:

$$
y-b=ax.
$$

Then divide by $a$:

$$
x=\frac{y-b}{a}.
$$

Consider a power model $P(n)=40+18n$. If measured power is exactly 112 watts under this model, then

$$
n=\frac{112-40}{18}=4.
$$

If measured power is 125 watts, the same rearrangement gives $85/18\approx4.722$. This is not a valid physical worker count in the original model. The equation has a real solution but no solution in the integer worker domain.

An algebraic answer must be checked against the domain of the original problem.

### 3.4.3 Cancellation and exceptional cases

Consider the equation

$$
x(x-2)=0.
$$

Dividing both sides by $x$ would give $x-2=0$, suggesting $x=2$. But the division is invalid when $x=0$, which is also a solution.

Instead, use the zero-product property of real numbers:

$$
x(x-2)=0
\quad\Longleftrightarrow\quad
x=0\ \lor\ x=2.
$$

Both cases must be retained.

Similarly,

$$
\frac{x^2-1}{x-1}=x+1
$$

holds whenever $x\ne1$, because $x^2-1=(x-1)(x+1)$. But the original expression is undefined at $x=1$. The simplified expression has a value there, so their maximal natural domains differ.

We can use $x+1$ as an extension of the original expression to $x=1$. We cannot silently claim the original fraction was defined at that point.

Operations such as multiplying both sides by an expression that might equal zero, squaring both sides, and applying non-injective functions can introduce additional solutions. Dividing by a potentially zero expression or restricting a domain can remove solutions.

For example, if $\sqrt{x}=x-2$, squaring gives

$$
x=(x-2)^2
\quad\Longleftrightarrow\quad
x^2-5x+4=0.
$$

Factoring yields $x=1$ or $x=4$. Substituting into the original equation shows that 1 fails because $1\ne-1$, while 4 satisfies it. The original equation requires $x\geq2$ since its left side is nonnegative.

When manipulating equations, explicitly distinguish an implication from an equivalence:

$$
\sqrt{x}=x-2\Rightarrow x=(x-2)^2.
$$

The reverse is not valid without additional restrictions.

### 3.4.4 Fractions and rational expressions

For nonzero denominators,

$$
\frac ab+\frac cd=\frac{ad+bc}{bd},
\qquad
\frac ab\frac cd=\frac{ac}{bd}.
$$

The first identity obtains a common denominator, while the second combines numerators and denominators separately.

Consider a cluster doing $w_1$ units of work at rate $r_1>0$ and then $w_2$ units of work at rate $r_2>0$. The total processing time is

$$
T=\frac{w_1}{r_1}+\frac{w_2}{r_2}
=\frac{w_1r_2+w_2r_1}{r_1r_2}.
$$

Its average rate over both stages, assuming positive total work, is

$$
\overline r=\frac{w_1+w_2}{T}.
$$

If each stage processes 100 units, the first at 50 units per second and the second at 25, the times are 2 and 4 seconds. The average rate is $200/6\approx33.33$ units per second, not $(50+25)/2=37.5$.

The appropriate way to combine rates follows from the relationship between quantity and time, not from the superficial fact that two numbers are both called rates.

### 3.4.5 Solving a quadratic equation

A quadratic equation has the form

$$
ax^2+bx+c=0,\qquad a\ne0.
$$

Divide by $a$ and move the constant term:

$$
x^2+\frac ba x=-\frac ca.
$$

Adding $(b/(2a))^2$ to both sides completes the square:

$$
\left(x+\frac{b}{2a}\right)^2
=\frac{b^2-4ac}{4a^2}.
$$

Setting $D=b^2-4ac$, the **discriminant**, gives the quadratic formula

$$
x=\frac{-b\pm\sqrt D}{2a}.
\tag{3.3}
$$

Over the real numbers, when $D>0$ there are two distinct solutions; when $D=0$ there is one; when $D<0$ there are none. Over the complex numbers, the square root of a negative real number can be represented using $i$.

For $x^2-5x+6=0$, the discriminant is 1, and the roots are

$$
x=\frac{5\pm1}{2}\in\{2,3\}.
$$

We will revisit polynomial roots when studying numerical methods. The existence of an exact mathematical formula does not necessarily make its direct computational evaluation numerically reliable.

## 3.5 Powers, roots, exponentials and logarithms

### 3.5.1 Integer and rational powers

For $x\in\mathbb R$ and a positive integer $n$, $x^n$ denotes the product of $n$ copies of $x$. For $x\ne0$, define $x^0=1$ and $x^{-n}=1/x^n$.

For positive bases and real exponents, the familiar rules are

$$
a^u a^v=a^{u+v},\qquad
\frac{a^u}{a^v}=a^{u-v},\qquad
(a^u)^v=a^{uv}.
$$

These rules hold more generally for suitable integer exponents and nonzero real bases, but arbitrary real powers require care with nonpositive bases. Unless explicitly specified otherwise, we use positive bases when discussing general real exponents.

A rational power such as $x^{1/2}$ represents the nonnegative square root when $x\geq0$. For even $n$, a real $n$th root of a negative number is not defined. For odd $n$, the corresponding real root exists for every real number.

Do not confuse

$$
\sqrt{x^2}=|x|
$$

with $\sqrt{x^2}=x$ for arbitrary real $x$. The latter is only valid when $x\geq0$.

For example, $\sqrt{(-3)^2}=3$, not $-3$.

### 3.5.2 Exponential growth and decay

A quantity can grow by repeated addition or by repeated multiplication.

Suppose a workload begins with 200 units and increases by 20 each interval. Its amount after $t$ intervals is

$$
w_t=200+20t.
$$

If it instead increases by 10 percent of its current amount per interval, it follows

$$
w_{t+1}=1.1w_t,
$$

and therefore

$$
w_t=200(1.1)^t.
$$

Here $t\in\mathbb N_0$. In the first model the increment is constant; in the second the multiplier is constant.

| Interval $t$ | Constant increment | Constant multiplier |
|---:|---:|---:|
| 0 | 200 | 200 |
| 1 | 220 | 220 |
| 2 | 240 | 242 |
| 3 | 260 | 266.2 |
| 4 | 280 | 292.82 |
| 5 | 300 | 322.102 |

These are illustrative continuous-valued amounts rather than necessarily integer request counts. If they represent actual counts, an additional integer-valued process or rounding model is required.

An **exponential function** has the form $f(t)=A b^t$ for positive base $b$. If $A>0$ and $b>1$, it grows as $t$ increases. If $0<b<1$, it decays.

The natural exponential $e^x$, with $e\approx2.71828$, plays a central role in calculus and differential equations. For a constant $k>0$,

$$
T(t)=T_0e^{-kt}
$$

describes exponential decay toward zero. The expression $kt$ must be dimensionless: if $t$ is measured in seconds, $k$ has units of inverse seconds.

We do not derive the calculus properties of $e^x$ in this chapter. We treat it as a defined exponential function, with $e^{u+v}=e^ue^v$. Later chapters will explain why its derivative is itself and why it emerges from models of continuous proportional change.

### 3.5.3 Logarithms reverse exponentiation

For $b>0$, $b\ne1$, and $x>0$, the logarithm $\log_b x$ is the unique real number $y$ for which

$$
b^y=x.
$$

Thus

$$
\log_2 8=3,\qquad \log_{10}1000=3.
$$

The natural logarithm uses base $e$:

$$
\ln x=\log_e x.
$$

For positive $u,v$, the rules follow from exponent laws:

$$
\log_b(uv)=\log_b u+\log_b v,
$$

$$
\log_b(u/v)=\log_b u-\log_b v,
$$

$$
\log_b(u^r)=r\log_b u.
$$

For example, write $u=b^p$ and $v=b^q$. Their product is $b^{p+q}$, so taking the logarithm produces $p+q$. This derives the product rule rather than treating it as an arbitrary algebraic instruction.

The change-of-base identity is

$$
\log_b x=\frac{\ln x}{\ln b}.
$$

It follows by taking the natural logarithm of $b^y=x$.

A crucial restriction is that real logarithms require positive arguments. There is no real value of $\ln0$ or $\ln(-1)$.

A second common mistake is assuming that logarithms turn addition into addition:

$$
\log_b(u+v)\ne\log_b u+\log_b v
$$

in general. The rule is about products, not sums.

### 3.5.4 Worked example: time to a threshold

Assume a hypothetical residual decreases according to

$$
r(t)=80e^{-0.2t},
$$

with $t$ measured in seconds and $r(0)=80$.

We want to determine when $r(t)$ first reaches 10.

Set

$$
80e^{-0.2t}=10.
$$

Divide by 80:

$$
e^{-0.2t}=\frac18.
$$

Apply the natural logarithm:

$$
-0.2t=\ln(1/8)=-\ln8.
$$

Therefore

$$
t=\frac{\ln8}{0.2}\approx10.3972
$$

seconds.

If the system only checks the threshold at whole-second boundaries, the first qualifying boundary is 11 seconds. At 10 seconds the residual is approximately 10.8268; at 11 seconds it is approximately 8.8643.

This example illustrates the interaction between a continuous-valued equation and a discrete operational decision.

## 3.6 Functions as mathematical objects

### 3.6.1 From a relation to a function

Chapter 2 defined a relation from $X$ to $Y$ as a subset of $X\times Y$. A **function** is a relation assigning exactly one element of $Y$ to every element of $X$.

We write

$$
f:X\to Y
$$

and read it as “$f$ maps $X$ into $Y$.”

The set $X$ is its **domain**, and $Y$ is its **codomain**. For each input $x\in X$, the notation $f(x)$ denotes the unique output in $Y$.

Formally, if a function is represented by its graph $G\subseteq X\times Y$, the defining condition is

$$
\forall x\in X,\ \exists! y\in Y,\ (x,y)\in G.
\tag{3.4}
$$

This condition has two parts: every input has an output, and that output is unique.

A relation associating each job with all compatible workers is not necessarily a function, since a job may have several compatible workers or none. A deterministic assignment rule that selects exactly one worker for every job in its domain is a function.

Functions need not be given by algebraic formulas. A table, a precise algorithm, a piecewise rule or an explicit graph can define a function if the defining property holds.

Higham [1, Article I.2, Section 4] treats functions as mappings with unique outputs and explains the importance of distinguishing a function from its evaluated value. We will use this perspective throughout the series.

### 3.6.2 Domain, codomain and image

Consider

$$
f:\mathbb R\to\mathbb R,\qquad f(x)=x^2.
$$

The domain and codomain are both $\mathbb R$. However, no real input produces a negative output.

The **image** or **range** of $f$ is

$$
f(X)=\{f(x):x\in X\}.
$$

For this function, $f(\mathbb R)=[0,\infty)$.

The image is therefore a subset of the codomain, perhaps a proper subset.

```text
     Domain X          Codomain Y
 +--------------+     +----------------+
 |  -2 ---------+---->| 4              |
 |   2 ---------+---->|                |
 |   0 ---------+---->| 0              |
 |              |     | -1 (not hit)   |
 +--------------+     +----------------+
```

*Figure 3.4 — Several inputs can map to the same output, and some codomain elements may have no corresponding input. This diagram illustrates selected values of the squaring function, not its entire graph.*

Compare the two specifications

$$
f:\mathbb R\to\mathbb R,\quad f(x)=x^2
$$

and

$$
g:[0,\infty)\to[0,\infty),\quad g(x)=x^2.
$$

They use the same formula but have different domains and codomains. These choices affect mathematical properties such as invertibility.

In this series, we treat a function specification as including its domain, codomain and graph. Some conventions identify functions with their graphs alone, in which case the codomain is not part of the identifying data; our declared convention makes the distinction explicit.

### 3.6.3 Determining permissible domains

When a real-valued formula is presented without a domain, its **natural domain** is commonly understood to be the set of real inputs for which its expression is defined. A modelling domain may be smaller.

| Expression | Natural real domain | Reason |
|---|---|---|
| $x^2+3x$ | $\mathbb R$ | Polynomial |
| $1/(x-4)$ | $\mathbb R\setminus\{4\}$ | Denominator cannot be zero |
| $\sqrt{x-2}$ | $[2,\infty)$ | Radicand must be nonnegative |
| $\ln(x+1)$ | $(-1,\infty)$ | Argument must be positive |
| $\sqrt{x}/(x-1)$ | $[0,\infty)\setminus\{1\}$ | Both restrictions apply |

Consider $f(x)=\sqrt{x-2}/(x-5)$. The root requires $x\geq2$ and the denominator requires $x\ne5$. The domain is

$$
[2,5)\cup(5,\infty).
$$

Suppose we use $f(n)=30n$ to represent worker capacity, with at most eight workers. Its formula can accept any real value, but the modelling domain is $\{0,1,\ldots,8\}$. More permissive arithmetic does not enlarge the actual system's capabilities.

### 3.6.4 Graphs and representations

For a scalar real function, its graph is the subset of the Cartesian plane

$$
G_f=\{(x,f(x)):x\in X\}.
$$

Plotting the graph makes relationships visible: whether values grow, decline, repeat or saturate.

A graph represents a function of $x$ precisely when each vertical line corresponding to an allowed input intersects it at exactly one point. The familiar “vertical-line test” is a geometric version of Equation (3.4).

For example, the equation

$$
x^2+y^2=1
$$

describes the unit circle. For $x=0$, both $y=1$ and $y=-1$ satisfy the equation. The circle as a whole is not a graph of a single real function of $x$.

Restricting to the upper half yields the function

$$
f:[-1,1]\to[0,1],\quad f(x)=\sqrt{1-x^2}.
$$

The lower half defines a different function.

### 3.6.5 Function versus equation, algorithm and measurement

A **function** is a mathematical mapping. An equation can specify a condition involving it. An **algorithm** is a procedure that computes or approximates it. A **measurement** is an observation that may be used to estimate its value.

Suppose the model $Q(n)=\min(30n,150)$ describes capacity. The question “For which worker counts is $Q(n)=120$?” is an equation involving that function.

The expression can be evaluated with a one-line program, a lookup table or equivalent branching logic. Those are different computational representations of the same mathematical mapping, assuming exact semantics.

A measured throughput that differs from 120 when four workers are active does not invalidate arithmetic. It suggests uncertainty, an implementation discrepancy or a limitation of the model's assumptions.

This distinction carries forward into numerical analysis: there may be many algorithms for evaluating an implicitly or explicitly defined mathematical quantity.

## 3.7 Images, inverse images and invertibility

### 3.7.1 Mapping subsets rather than individual points

Let $f:X\to Y$. For a subset $A\subseteq X$, its **image** under $f$ is

$$
f(A)=\{f(x):x\in A\}.
$$

For a subset $B\subseteq Y$, its **inverse image**, also called its preimage, is

$$
f^{-1}(B)=\{x\in X:f(x)\in B\}.
\tag{3.5}
$$

The inverse image of a set is well defined for every function, even if that function cannot be inverted.

Consider $f(x)=x^2$ for $x\in\mathbb R$. Then

$$
f(\{-2,-1,0,1,2\})=\{0,1,4\},
$$

and

$$
f^{-1}([1,4])=[-2,-1]\cup[1,2].
$$

Finding the inverse image of a desired output interval is common in constraint formulation.

Return to our cluster capacity model, $Q(n)=\min(30n,150)$, defined for $n\in\{0,1,\ldots,8\}$. The set of worker counts achieving a capacity of at least 120 is

$$
Q^{-1}([120,\infty))=\{4,5,6,7,8\}.
$$

This is the feasible configuration set for that demand requirement. No inverse function has been assumed.

The inverse-image operation preserves intersections:

$$
f^{-1}(B\cap C)=f^{-1}(B)\cap f^{-1}(C).
\tag{3.6}
$$

To verify the identity, take any $x\in X$. Membership of the left-hand side means that $f(x)\in B\cap C$, which is equivalent to $f(x)\in B$ and $f(x)\in C$. By definition, that is membership of the right-hand side.

A similar statement holds for unions and complements (the complement on each side is relative to its respective universe). These identities explain why multiple output constraints can be translated into intersections of feasible input sets.

### 3.7.2 Injectivity

A function $f:X\to Y$ is **injective**, or one-to-one, if distinct inputs always have distinct outputs. Equivalently,

$$
\forall x_1,x_2\in X,\quad
f(x_1)=f(x_2)\Rightarrow x_1=x_2.
\tag{3.7}
$$

To understand the definition, consider the following finite mapping.

```text
  Inputs             Outputs
    a ----------------> 1
    b ----------------> 2
    c ----------------> 3
                        4
```

*Figure 3.5 — An injective function. No two inputs share an output, although output 4 is unused.*

The function $f:\mathbb R\to\mathbb R$ with $f(x)=3x+7$ is injective. Indeed, if $f(x_1)=f(x_2)$, then

$$
3x_1+7=3x_2+7
\quad\Longrightarrow\quad
x_1=x_2.
$$

In contrast, $g:\mathbb R\to\mathbb R$ with $g(x)=x^2$ is not injective, because $g(2)=g(-2)=4$ despite $2\ne-2$.

The function $h:[0,\infty)\to[0,\infty)$ given by $h(x)=x^2$ *is* injective. If two nonnegative inputs have equal squares, then the factorization

$$
(x_1-x_2)(x_1+x_2)=0
$$

implies either $x_1=x_2$ or $x_1+x_2=0$. In the latter case nonnegativity forces both inputs to be zero, so they are equal in either case.

Injectivity captures whether an output identifies its input uniquely. This concept will matter in inverse problems, estimation and reconstructing hidden information from observations.

### 3.7.3 Surjectivity

A function $f:X\to Y$ is **surjective**, or onto, if every element of its codomain is attained by at least one input:

$$
\forall y\in Y,\ \exists x\in X,\quad f(x)=y.
\tag{3.8}
$$

Equivalently, its image is equal to its codomain.

```text
  Inputs             Outputs
    a ----------------> 1
    b ----------------> 2
    c ----------------> 2
```

*Figure 3.6 — A surjective function that is not injective. Every output is attained, but output 2 has two corresponding inputs.*

Consider $f:\mathbb R\to\mathbb R$, $f(x)=3x+7$. Let $y$ be any real number. Choosing

$$
x=(y-7)/3
$$

gives $f(x)=y$. Therefore the function is surjective.

The function $g:\mathbb R\to\mathbb R$, $g(x)=x^2$, is not surjective because no input produces $-1$.

However, $g:\mathbb R\to[0,\infty)$, $g(x)=x^2$, is surjective. For every nonnegative $y$, the real number $x=\sqrt y$ maps to $y$.

A function's surjectivity depends on its declared codomain; changing only the codomain can change whether the property holds.

### 3.7.4 Bijections and inverse functions

A function is **bijective** if it is both injective and surjective. Every element of the codomain then has exactly one corresponding input.

For a bijection $f:X\to Y$, there is an **inverse function**

$$
f^{-1}:Y\to X
$$

satisfying

$$
f^{-1}(f(x))=x\quad\text{for all }x\in X,
$$

$$
f(f^{-1}(y))=y\quad\text{for all }y\in Y.
$$

To understand why bijectivity is necessary, consider evaluating an inverse at an output $y$. Surjectivity guarantees that at least one original input maps to $y$. Injectivity guarantees that there is at most one. Together they guarantee the unique output required of a function.

For $f(x)=3x+7$ on $\mathbb R$, the inverse function is

$$
f^{-1}(y)=\frac{y-7}{3}.
$$

The notation $f^{-1}$ refers to reversing the mapping; it does not mean the reciprocal $1/f(x)$.

The squaring function on all real inputs cannot have a two-sided inverse, because $4$ corresponds to both 2 and $-2$. Restricting its domain and codomain to $[0,\infty)$ produces a bijection, whose inverse is the nonnegative square-root function.

Similarly, the natural exponential function $\exp:\mathbb R\to(0,\infty)$ is bijective, with inverse $\ln:(0,\infty)\to\mathbb R$.

| Original function | Domain | Codomain for bijection | Inverse |
|---|---|---|---|
| $ax+b$, $a\ne0$ | $\mathbb R$ | $\mathbb R$ | $(y-b)/a$ |
| $x^2$ | $[0,\infty)$ | $[0,\infty)$ | $\sqrt y$ |
| $x^3$ | $\mathbb R$ | $\mathbb R$ | $\sqrt[3]y$ |
| $e^x$ | $\mathbb R$ | $(0,\infty)$ | $\ln y$ |

A non-surjective but injective function can be inverted on its image by using that image as the codomain. A non-injective function may sometimes become injective after restricting its domain, but the restriction must be justified by the problem.

In applied mathematics, an observation can fail to uniquely identify a state even when the observation function is perfectly specified. This is a structural ambiguity, not necessarily a weakness of the numerical solver.

### 3.7.5 When the best decision is not an inverse

For the cluster capacity function $Q(n)=\min(30n,150)$, observing capacity 150 cannot identify the worker count uniquely. Its preimage is

$$
Q^{-1}(\{150\})=\{5,6,7,8\}.
$$

Moreover, even a capacity of 95 requests per interval does not belong to the image of $Q$; the available worker counts give capacities in multiples of 30 up to 150.

Yet if 95 is a demand, we can choose four workers, whose capacity is 120. We are solving

$$
n^*(d)=\min\{n\in\{0,\ldots,8\}:Q(n)\geq d\},
\tag{3.9}
$$

rather than inverting the capacity function exactly.

The minimum exists for $0\leq d\leq150$ because the feasible set is a nonempty finite set of integers. For $d>150$, there is no feasible configuration unless the model is changed.

The distinction between inverse problems and decision problems is fundamental. An inverse problem tries to recover a cause consistent with an observation. A decision problem selects a permitted input meeting a criterion. Both involve functions, but their conditions are different.

## 3.8 Composition and transformations

### 3.8.1 Function composition

Let $f:X\to Y$ and $g:Y\to Z$. Their **composition** is the function $g\circ f:X\to Z$ defined by

$$
(g\circ f)(x)=g(f(x)).
\tag{3.10}
$$

The output of the first function becomes the input of the second.

```text
     X                 Y                 Z
  input x -------> intermediate -------> output
          f            f(x)         g     g(f(x))
```

*Figure 3.7 — Composition is a chain of mappings. The intermediate value must belong to the next function's domain.*

Suppose $f(x)=2x+1$ and $g(x)=x^2$, both defined from $\mathbb R$ to $\mathbb R$. Then

$$
(g\circ f)(x)=(2x+1)^2
$$

while

$$
(f\circ g)(x)=2x^2+1.
$$

At $x=3$ the first gives 49, while the second gives 19.

Composition is generally not commutative. In a processing system, changing the order of normalization, clipping and scaling can produce different results.

By contrast, compatible function composition is associative:

$$
h\circ(g\circ f)=(h\circ g)\circ f.
$$

Both sides, evaluated on an arbitrary permissible input $x$, give $h(g(f(x)))$. The grouping does not change the order in which the mappings are applied.

The identity function on $X$, written $\operatorname{id}_X$, is defined by $\operatorname{id}_X(x)=x$. It satisfies

$$
f\circ\operatorname{id}_X=f,
\qquad
\operatorname{id}_Y\circ f=f.
$$

For a bijection $f:X\to Y$, the inverse equations can be written

$$
f^{-1}\circ f=\operatorname{id}_X,
\qquad
f\circ f^{-1}=\operatorname{id}_Y.
$$

### 3.8.2 Domain of a composed function

When functions are specified by formulas with natural domains, composition can introduce new restrictions.

Let $f(x)=x-3$ and $g(y)=1/y$. The natural domain of $f$ is all real numbers. That of $g$ excludes zero. The composition is

$$
(g\circ f)(x)=\frac1{x-3},
$$

so $x=3$ must be excluded.

More generally, if $f:X\to Y$ and $g$ is only defined on a subset $D\subseteq Y$, the composition is defined on $f^{-1}(D)$. Every retained input must map to a permissible argument of $g$.

This principle is analogous to composing typed software interfaces, but mathematical domains can express constraints not evident in ordinary types. For example, both the numerator and denominator of an arithmetic expression may be represented by the same floating-point type, despite the mathematical constraint that the denominator not be zero.

### 3.8.3 Operations on functions

For real-valued functions $f$ and $g$ defined on the same domain, we can define their sum, difference and product pointwise:

$$
(f+g)(x)=f(x)+g(x),
$$

$$
(f-g)(x)=f(x)-g(x),
$$

$$
(fg)(x)=f(x)g(x).
$$

For the quotient,

$$
\left(\frac fg\right)(x)=\frac{f(x)}{g(x)}
$$

on the restricted domain where $g(x)\ne0$.

Multiplication of functions is not the same as composition. If $f(x)=x+1$ and $g(x)=x^2$, then

$$
(fg)(x)=(x+1)x^2,
\qquad
(f\circ g)(x)=x^2+1.
$$

Both create new functions, but by different operations.

Pointwise function addition and scalar multiplication will later be used to construct vector spaces of functions. Mathematical objects need not be ordinary vectors of numerical entries to possess a linear structure.

### 3.8.4 Transforming a function

Several common operations transform the shape of a graph. Given $y=f(x)$:

| Transformation | New function | Interpretation |
|---|---|---|
| Vertical shift | $f(x)+b$ | Move outputs by $b$ |
| Horizontal shift | $f(x-a)$ | Move graph right by $a$ |
| Vertical scaling | $cf(x)$ | Multiply outputs by $c$ |
| Horizontal scaling, $c>0$ | $f(cx)$ | Compress horizontally if $c>1$ |
| Vertical reflection | $-f(x)$ | Reflect across horizontal axis |
| Horizontal reflection | $f(-x)$ | Reflect across vertical axis |

The domain must be transformed as appropriate. For example, if $f$ is defined on $[0,1]$, the horizontal shift $g(x)=f(x-2)$ has domain $[2,3]$.

A common mistake is interpreting $f(x-a)$ as moving left by $a$ when $a>0$. To see the correct direction, consider an input $x_0$ such that $f(x_0)$ is a particular output. The translated function reaches that output at $x=x_0+a$.

### 3.8.5 Composition as a decision pipeline

Consider the chain that maps a workload measurement into a cluster configuration, then evaluates its capacity and power.

Let $d$ be an observed demand, $p(d)$ a worker-selection policy, $Q(n)$ the capacity model and $P(n)$ the power model.

Then

$$
(Q\circ p)(d)=Q(p(d)),
$$

$$
(P\circ p)(d)=P(p(d)).
$$

The first tells us the supplied capacity under the chosen policy. The second tells us its modelled power consumption.

```text
                     +------ Q ------> supplied capacity
                     |
 demand ----- p ---->n
                     |
                     +------ P ------> modelled power
```

*Figure 3.8 — A decision policy is a mapping from demand to a configuration. Outcome models evaluate that configuration.*

This is a small example of compositional mathematical modelling. Rather than write one enormous formula, we define distinct mappings with explicit domains and responsibilities, then compose them.

In later volumes, a decision policy may depend on a state, a belief about hidden variables, a collection of parameters or the previous policy. A deterministic policy can still be represented as a function, provided each input produces one decision. Randomized decisions require additional representation, such as a mapping to a probability distribution.

## 3.9 Important classes and properties of functions

### 3.9.1 Linear and affine functions

A mapping $L$ between real vector spaces is **linear** if

$$
L(u+v)=L(u)+L(v),
$$

$$
L(\alpha u)=\alpha L(u)
$$

for all permissible vectors $u,v$ and all real scalars $\alpha$.

We will define vector spaces rigorously in linear algebra. For now, consider functions from $\mathbb R$ to $\mathbb R$. The two conditions say that the mapping preserves addition and scalar multiplication.

For $L(x)=ax$, they hold:

$$
L(u+v)=a(u+v)=au+av=L(u)+L(v),
$$

$$
L(\alpha u)=a\alpha u=\alpha L(u).
$$

Every linear mapping must send zero to zero because $L(0)=L(0\cdot x)=0L(x)=0$.

An **affine function** has the form

$$
f(x)=ax+b.
\tag{3.11}
$$

It consists of a linear mapping plus a constant translation. If $b\ne0$, it is not linear in the strict sense, since $f(0)=b\ne0$.

The number $a$ is its slope. For distinct inputs $x_1$ and $x_2$,

$$
\frac{f(x_2)-f(x_1)}{x_2-x_1}=a.
$$

The slope is constant, and its units are output units divided by input units. The constant $b$ is the intercept, representing the output at input zero.

The cluster power model $P(n)=40+18n$ is the restriction of an affine function to discrete worker counts. Its slope is 18 watts per additional worker, and its baseline is 40 watts.

Although introductory texts often call any straight-line function linear, the affine distinction will matter in optimization because linear maps, affine constraints and nonlinear functions have different structural properties.

### 3.9.2 Polynomial and rational functions

A polynomial of degree $n$ has the form

$$
p(x)=a_nx^n+a_{n-1}x^{n-1}+\cdots+a_1x+a_0,
$$

where $a_n\ne0$ and all exponents are nonnegative integers. The zero polynomial is a special case and need not be assigned an ordinary degree.

A quadratic function such as

$$
f(x)=x^2-4x+7
$$

can be rewritten by completing the square:

$$
f(x)=(x-2)^2+3.
$$

Since a square is nonnegative, the minimum is 3 at $x=2$. We established that conclusion through algebra, without differentiation.

A **rational function** is a quotient of polynomials:

$$
r(x)=\frac{p(x)}{q(x)},
$$

where $q$ is not identically zero and $q(x)\ne0$ on its domain.

For example,

$$
T(r)=\frac{600}{r},\qquad r>0,
$$

might describe the time in seconds to complete 600 units of work when the constant processing rate is $r$ units per second.

| Processing rate $r$ | Time $T(r)$ (s) |
|---:|---:|
| 25 | 24 |
| 50 | 12 |
| 100 | 6 |
| 200 | 3 |

Doubling the rate halves the time. This is not an affine relationship. It is an inverse proportionality.

If the total time also contains a fixed startup delay of two seconds, the model becomes $T(r)=2+600/r$. Increasing the processing rate reduces computation time, but cannot remove the fixed overhead.

### 3.9.3 Exponential and logarithmic functions

The functional families introduced in Section 3.5 can be compared directly.

| Input $x$ | $2^x$ | $x^2$ | $\log_2 x$ |
|---:|---:|---:|---:|
| 1 | 2 | 1 | 0 |
| 2 | 4 | 4 | 1 |
| 4 | 16 | 16 | 2 |
| 8 | 256 | 64 | 3 |
| 16 | 65,536 | 256 | 4 |

The exponential grows much faster than the polynomial for sufficiently large positive inputs, while the logarithm grows slowly. We will analyze asymptotic comparisons more rigorously after introducing limits.

In computing, such differences affect the scalability of algorithms. Enumerating all subsets of a set of $n$ elements requires considering $2^n$ possible subsets, as Chapter 2 established. Repeatedly halving an interval, by contrast, requires a number of reductions related to a logarithm.

An exponential model is appropriate for some processes with proportional growth or decay. A logarithm can be useful for transforming multiplicative relationships into additive ones. Neither family should be selected without considering what mechanism or empirical evidence motivates its form.

### 3.9.4 Trigonometric and periodic functions

Periodic functions repeat after fixed intervals. Formally, a real function $f$ defined on $\mathbb R$ is periodic if some $T>0$ satisfies

$$
f(x+T)=f(x)
$$

for every real $x$. Such a $T$ is a period.

On the unit circle, a point at angle $\theta$ measured counterclockwise from the positive horizontal axis has coordinates

$$
(\cos\theta,\sin\theta).
$$

The angle is measured in radians unless otherwise stated. A complete rotation equals $2\pi$ radians.

```text
                   (0,1)
                     *
                     |
        (-1,0) *-----+-----* (1,0)
                     |     positive horizontal axis
                     *
                   (0,-1)
```

*Figure 3.9 — The sine and cosine of an angle are the vertical and horizontal coordinates of the corresponding point on the unit circle.*

Because the point lies at distance one from the origin,

$$
\cos^2\theta+\sin^2\theta=1.
$$

At standard angles,

| $\theta$ | $\cos\theta$ | $\sin\theta$ |
|---|---:|---:|
| $0$ | 1 | 0 |
| $\pi/2$ | 0 | 1 |
| $\pi$ | −1 | 0 |
| $3\pi/2$ | 0 | −1 |
| $2\pi$ | 1 | 0 |

Both sine and cosine have period $2\pi$. The tangent is defined by $\tan\theta=\sin\theta/\cos\theta$ wherever the denominator is nonzero.

Suppose we want to model a hypothetical daily demand pattern. Let

$$
d(t)=100+20\sin\left(\frac{2\pi}{24}t\right),
\tag{3.12}
$$

where $t$ is time in hours and $d(t)$ is the demand rate in requests per second.

The model has baseline 100, amplitude 20 and period 24 hours. Demand varies between 80 and 120 requests per second. At $t=6$, the sine argument is $\pi/2$ and demand is 120. At $t=18$, demand is 80.

A more general sinusoidal model is $A\sin(\omega t+\phi)+b$, where $A$ controls amplitude, $\omega>0$ is angular frequency, $\phi$ is the phase and $b$ is the vertical offset. Its period is $2\pi/\omega$ if $A\ne0$.

A sinusoid is not automatically a good model of real computing workloads or energy demand. It describes a specific regular structure; abrupt changes, weekday differences and random variation need additional mechanisms.

Complex numbers and trigonometric functions will meet again in spectral analysis through the relationship between exponential functions and oscillations. The deeper development belongs to later chapters.

### 3.9.5 Piecewise-defined functions

Many systems behave differently in different regions of their domains.

The cluster capacity model

$$
Q(n)=\min(30n,150)
$$

can also be defined as

$$
Q(n)=
\begin{cases}
30n,&0\leq n\leq5,\\
150,&5<n\leq8,
\end{cases}
$$

for integer $n$.

In the first region, adding workers increases capacity. In the second, throughput is saturated by a shared bottleneck.

A piecewise definition must cover the intended domain, and overlapping conditions must not assign conflicting outputs. For example,

$$
f(x)=
\begin{cases}
0,&x<0,\\
1,&x\geq0
\end{cases}
$$

defines the unit step function. It assigns one output to every real input, including the threshold.

If both cases instead use strict inequalities, $x=0$ is omitted and the intended total function on $\mathbb R$ is not defined at that point.

Another useful example is clipping. For $a\leq b$, define

$$
\operatorname{clip}(x;a,b)=\min(b,\max(a,x)).
\tag{3.13}
$$

The lower bound prevents the output falling below $a$, and the upper bound prevents it exceeding $b$.

For $a=0$ and $b=10$, an input of $-3$ produces 0, 7 produces 7, and 15 produces 10.

This transformation appears in numerical computation, control systems and safety constraints. Clipping a proposed decision is sufficient to enforce an interval constraint, but it does not inherently enforce every other coupled constraint in a model.

### 3.9.6 Monotonicity

A real-valued function on a real domain is **nondecreasing** if

$$
x_1\leq x_2\Rightarrow f(x_1)\leq f(x_2).
$$

It is **strictly increasing** if $x_1<x_2$ implies $f(x_1)<f(x_2)$. Nonincreasing and strictly decreasing functions are defined by reversing the output inequality.

| Function | Domain | Monotonicity |
|---|---|---|
| $3x+1$ | $\mathbb R$ | Strictly increasing |
| $-2x+7$ | $\mathbb R$ | Strictly decreasing |
| $x^2$ | $\mathbb R$ | Neither globally |
| $x^2$ | $[0,\infty)$ | Strictly increasing |
| $\min(30x,150)$ | $[0,\infty)$ | Nondecreasing, not strictly |
| $600/x$ | $(0,\infty)$ | Strictly decreasing |

A strictly monotonic function on a subset of the real numbers is injective. To see this, take two distinct inputs. One is strictly smaller than the other. Strict monotonicity gives strictly ordered outputs, so the outputs cannot be equal.

The converse is not generally true for arbitrary functions: an injective function need not maintain the input ordering.

Monotonicity also supports useful decision reasoning. If resource capacity increases nondecreasingly with worker count, then once a configuration satisfies a minimum-capacity requirement, any larger permitted worker count also satisfies that particular requirement. Other constraints, such as energy limits, must be checked separately.

### 3.9.7 Symmetry and boundedness

On a domain symmetric about zero, a function is **even** if $f(-x)=f(x)$ for every input. It is **odd** if $f(-x)=-f(x)$.

The function $f(x)=x^2$ is even. The function $g(x)=x^3$ is odd. Cosine is even, while sine is odd.

Even symmetry corresponds to reflection across the vertical axis. Odd symmetry corresponds to a half-turn around the origin.

A real-valued function $f:X\to\mathbb R$ is bounded above if some $M\in\mathbb R$ satisfies $f(x)\leq M$ for all $x\in X$. Boundedness below is defined similarly, and boundedness refers to both conditions.

The sine function is bounded because $-1\leq\sin x\leq1$. The square function is bounded below by zero, but not bounded above on $\mathbb R$. On $[-2,2]$, it is bounded both below by 0 and above by 4.

Thus function properties depend on the domain. This fact will become particularly important when discussing continuity, differentiability, extrema and convexity.

## 3.10 Functions of several variables, sequences and state

### 3.10.1 Scalar- and vector-valued mappings

A function can take several inputs. Let

$$
P(n,u)=40+18nu,
$$

where $n\in\{0,\ldots,8\}$ is worker count and $u\in[0,1]$ is a utilization factor. Suppose this is an illustrative simplified power model, in which each worker's additional power is proportional to utilization.

The function can be specified as

$$
P:\{0,\ldots,8\}\times[0,1]\to\mathbb R.
$$

For four workers at utilization $u=0.75$,

$$
P(4,0.75)=40+18(4)(0.75)=94
$$

watts.

A **scalar-valued function** returns one numerical quantity. A **vector-valued function** returns an ordered collection of quantities.

For example,

$$
F(n)=\big(Q(n),P(n)\big)
$$

maps a worker count to a pair consisting of capacity and power. Its codomain can be specified as $\mathbb R^2$. This does not imply that the two components share the same physical units.

The Cartesian-product framework from Chapter 2 gives us the underlying domains and codomains for such mappings. Linear algebra and multivariable calculus will later describe their structure and rates of change.

### 3.10.2 Sequences

A **sequence** is a function indexed by the positive or nonnegative integers. For instance,

$$
a:\mathbb N_0\to\mathbb R,
\qquad a(t)=3\cdot2^t
$$

determines the sequence

$$
(a_t)_{t=0}^{\infty}=(3,6,12,24,48,\ldots).
$$

We write $a_t$ rather than $a(t)$ when viewing the values as an indexed sequence.

Unlike a set, a sequence retains order and multiplicity. The values of the constant sequence $a_t=1$ form the one-element set $\{1\}$, but the sequence itself has an entry for every index.

A sequence can be defined explicitly, as above, or recursively. The same sequence can be described by

$$
a_0=3,\qquad a_{t+1}=2a_t.
$$

The initial value and recurrence together determine the subsequent values. The explicit formula reveals the value at any index without stepping through each intermediate value.

The relationship can be proved by induction, as in Chapter 2.

### 3.10.3 Finite sums and products

Let $a_1,\ldots,a_n$ be a finite sequence. The sum and product are

$$
\sum_{k=1}^n a_k=a_1+\cdots+a_n,
\qquad
\prod_{k=1}^n a_k=a_1\cdots a_n.
$$

Here $k$ is an index, not an extra free variable in the resulting expression.

Finite summation distributes over addition and allows constant factors to be moved outside:

$$
\sum_{k=1}^n (\alpha a_k+b_k)
=\alpha\sum_{k=1}^n a_k+\sum_{k=1}^n b_k.
$$

These identities follow by expanding the sums and using associativity and distributivity.

The finite geometric sum satisfies

$$
\sum_{k=0}^{n-1}r^k=\frac{1-r^n}{1-r}
\quad (r\ne1).
\tag{3.14}
$$

To derive this, let $S=1+r+\cdots+r^{n-1}$. Multiplying by $r$ gives $rS=r+r^2+\cdots+r^n$. Subtracting,

$$
(1-r)S=1-r^n.
$$

Dividing by $1-r$ yields Equation (3.14). For $r=1$, the sum is $n$, requiring a separate case.

For instance, $1+2+4+8+16=(1-2^5)/(1-2)=31$.

Such expressions are useful when aggregating growing resource requirements or discounting future modelled outcomes. Infinite series require an additional theory of convergence, which we will develop when studying limits.

### 3.10.4 State-transition functions and fixed points

Recall Chapter 1's queue dynamics:

$$
q_{t+1}=\max(0,q_t+a_t-c_t).
$$

We can write the recurrence in terms of a state-transition function

$$
F(q,a,c)=\max(0,q+a-c).
$$

For fixed inputs $a$ and $c$, define $F_{a,c}:\mathbb N_0\to\mathbb N_0$ by

$$
F_{a,c}(q)=\max(0,q+a-c).
$$

Then under constant inputs,

$$
q_1=F_{a,c}(q_0),\quad
q_2=F_{a,c}(F_{a,c}(q_0)),
$$

and the subsequent trajectory is generated by repeatedly composing the same function with itself.

If $a_t,c_t$ vary with time, each step can instead use its corresponding mapping. This distinction is one early example of time-dependent and time-independent dynamics.

A **fixed point** of $F$ is a value $q^*$ that satisfies

$$
F(q^*)=q^*.
$$

In a system model, a fixed point of the state-transition function describes a state that remains unchanged under that transition rule.

For the constant-input queue model:

- If $a<c$, zero is the only fixed point. Positive backlogs decrease or reach zero.
- If $a=c$, every nonnegative integer is a fixed point.
- If $a>c$, every backlog increases by $a-c$, so there are no fixed points.

Existence of a fixed point does not by itself establish that every initial state approaches it or that it is stable under perturbations.

Scott [2, Chapter 1, Section 1.1] introduces fixed-point iteration in numerical root-finding. The same abstract idea—repeated evaluation of a mapping—appears both when simulating a dynamical system and when computing a mathematical solution. The interpretation, guarantees and purpose of the iterations can be quite different.

### 3.10.5 Functions, parameters and families

A function can depend on parameters that specify a model instance.

For example, a family of power models might be

$$
P_{b,w}(n)=b+wn,
$$

where $b$ is the baseline power and $w$ the additional power per worker.

Keeping $b$ and $w$ fixed produces a particular function of $n$. Varying those parameters produces a family of functions.

We can distinguish a model's inputs and parameters with notation such as $P(n;\theta)$, where $\theta=(b,w)$ is a parameter vector.

This separation matters in estimation and adaptive decision systems. A model may retain the same functional form while its parameters change as new observations become available. Alternatively, a system may change its entire functional form. Those are different kinds of adaptation.

## 3.11 Numbers in a computer

### 3.11.1 Mathematical numbers versus machine numbers

A mathematical real number can require infinitely many digits to express exactly. A computer working with a fixed amount of storage can represent only finitely many distinct bit patterns.

Consequently, ordinary fixed-size numerical representations cannot encode every real number exactly.

| Representation | Mathematical interpretation | Typical limitation |
|---|---|---|
| Fixed-width integer | Discrete integer | Finite representable range |
| Arbitrary-precision integer | Integer represented with expandable storage | Memory and execution cost grow |
| Rational pair | Ratio of integers | Numerator and denominator may become large |
| Fixed-point | Integer scaled by a fixed factor | Fixed resolution and range |
| Floating-point | Approximation with a significand and exponent | Rounding, finite precision and range |

If an unsigned integer uses 8 bits, its bit patterns represent the integers 0 through 255. The result of mathematically adding 1 to 255 is 256, outside that range. Depending on the machine operation and language semantics, an overflow may wrap, saturate, trap or require broader storage.

No contradiction has occurred in mathematics. The representation cannot express the mathematical result within its chosen range.

### 3.11.2 Exact and rounded arithmetic

In decimal notation, $0.1+0.2=0.3$ is exact. But common binary floating-point representations cannot store $1/10$ and $1/5$ exactly.

In normal Python floating-point arithmetic, the following experiment illustrates the issue:

```python
from fractions import Fraction
from math import isclose

print(0.1 + 0.2)
print(0.1 + 0.2 == 0.3)
print(isclose(0.1 + 0.2, 0.3, rel_tol=1e-12))
print(Fraction(1, 10) + Fraction(1, 5))
```

Typical output on a binary64 implementation:

```text
0.30000000000000004
False
True
3/10
```

The fractional computation is exact for these rational inputs. The floating-point computation approximates them.

We should distinguish three things:

1. The exact numerical quantity prescribed mathematically.
2. The representable approximation stored in memory.
3. The arithmetic operation used to combine such approximations.

Exact arithmetic properties do not always survive finite precision. For example:

```python
a, b, c = 1e16, -1e16, 1.0
print((a + b) + c)
print(a + (b + c))
```

On typical binary64 implementations, the first expression produces 1.0 and the second 0.0. The second evaluation loses the small contribution when adding it to a very large magnitude.

The lesson is not that floating-point arithmetic should be avoided. It is that numerical computations require reasoning about accuracy, representable ranges and algorithms, not merely symbolic equality.

### 3.11.3 Errors and tolerances

If $x$ is an exact quantity and $\widehat x$ is an approximation, the signed error is $\widehat x-x$. The **absolute error** is

$$
E_{\mathrm{abs}}=|\widehat x-x|.
$$

If $x\ne0$, the **relative error** is

$$
E_{\mathrm{rel}}=\frac{|\widehat x-x|}{|x|}.
$$

For exact value 200 and approximation 198, the absolute error is 2 and the relative error is $2/200=0.01$, or 1 percent.

The same absolute error of 2 is much more significant when the exact value is 4: it represents 50 percent.

Near zero, relative error alone can be misleading or undefined. A practical symmetric comparison of approximate values $a$ and $b$ may use a rule such as

$$
|a-b|\leq\max
\left(\varepsilon_{\mathrm{abs}},
\varepsilon_{\mathrm{rel}}\max(|a|,|b|)\right),
$$

where the two tolerances are nonnegative.

The tolerances are part of the numerical specification. They should reflect what errors are meaningful for the application rather than being arbitrary constants.

In particular, do not silently soften a genuine resource safety constraint by extending it with a tolerance. If an exact integer memory budget is available, integer comparison provides a clear specification. If values are measured with uncertainty, conservative margins and error bounds may be needed.

Scott [2, Chapter 1, Sections 1.1.1 and 1.5] discusses error and the effects of finite-precision arithmetic in numerical algorithms. Volume VI will examine those issues in much greater depth.

### 3.11.4 Floor and ceiling

The floor $\lfloor x\rfloor$ is the greatest integer less than or equal to $x$. The ceiling $\lceil x\rceil$ is the least integer greater than or equal to $x$.

| $x$ | $\lfloor x\rfloor$ | $\lceil x\rceil$ |
|---:|---:|---:|
| 2.3 | 2 | 3 |
| 4 | 4 | 4 |
| −2.3 | −3 | −2 |

The behavior for negatives distinguishes mathematical floor from truncation toward zero.

These functions are useful when a continuous quantity determines a discrete decision.

If each worker serves 30 requests per interval and demand is 95, the number of workers needed to cover demand in the absence of other bottlenecks is

$$
\left\lceil\frac{95}{30}\right\rceil=4.
$$

Rounding to the nearest integer would produce only three workers, failing the capacity requirement.

In an integer model with nonnegative demand $d$ and positive integer per-worker capacity $c$, the ceiling can be computed without floating-point division:

$$
\left\lceil\frac dc\right\rceil
=\left\lfloor\frac{d+c-1}{c}\right\rfloor.
\tag{3.15}
$$

To see this, write $d=cq+r$ with integers $q\geq0$ and $0\leq r<c$. If $r=0$, the fraction is $q$; if $r>0$, its ceiling is $q+1$. Substituting into the right-hand side yields precisely those two cases.

For integer resource calculations this preserves exactness. In a fixed-width language, even this expression requires care because $d+c-1$ could overflow. An integer quotient and remainder computation can avoid that particular intermediate sum.

## 3.12 Computational laboratory: composing capacity, power and policy

In this laboratory, we will build the hypothetical cluster model introduced in Section 3.1. Our goal is to specify mathematical mappings, prove a simple decision rule correct and implement the rule with explicit numerical domains.

This is a synthetic educational model, not benchmark data from a real inference system.

### 3.12.1 Formulate the problem

Let $N=\{0,1,\ldots,8\}$ be the worker-count domain. Define

$$
Q:N\to\mathbb N_0,\qquad Q(n)=\min(30n,150),
$$

$$
P:N\to\mathbb N_0,\qquad P(n)=40+18n.
$$

Capacity is measured in requests per interval, and power in watts. Let observed demand $d\in\mathbb N_0$ be the number of requests to serve during that interval, and let $W\in\mathbb N_0$ be a maximum allowed power in watts.

The feasible worker counts are

$$
\mathcal F(d,W)=
\{n\in N:Q(n)\geq d\ \land\ P(n)\leq W\}.
\tag{3.16}
$$

Among feasible configurations, our sole objective is to minimize power:

$$
n^*(d,W)\in\mathcal F(d,W),
\qquad
P(n^*(d,W))\leq P(n)
\quad\forall n\in\mathcal F(d,W).
\tag{3.17}
$$

If the feasible set is empty, Equation (3.17) has no solution. We want the implementation to report this explicitly, not to return a clipped configuration that violates constraints.

### 3.12.2 Derive the policy analytically

The capacity constraint is

$$
\min(30n,150)\geq d.
$$

The minimum of two values is at least $d$ if and only if both values are at least $d$. Hence

$$
30n\geq d
\quad\land\quad
150\geq d.
$$

The first inequality gives

$$
n\geq\left\lceil\frac d{30}\right\rceil
$$

because the worker count must be an integer. The second establishes a necessary demand bound independent of worker count.

The power constraint is

$$
40+18n\leq W
\quad\Longleftrightarrow\quad
n\leq\left\lfloor\frac{W-40}{18}\right\rfloor.
$$

Define

$$
L(d)=\left\lceil\frac d{30}\right\rceil,
\qquad
U(W)=\min\left(8,\left\lfloor\frac{W-40}{18}\right\rfloor\right).
$$

Since $d\geq0$, $L(d)\geq0$.

If $d\leq150$ and $L(d)\leq U(W)$, the feasible set is exactly

$$
\mathcal F(d,W)=\{L(d),L(d)+1,\ldots,U(W)}.
$$

Otherwise it is empty.

The power function is strictly increasing in $n$ because its slope is positive. Therefore the unique minimum-power configuration, whenever one exists, is

$$
p(d,W)=L(d).
\tag{3.18}
$$

We can combine the feasible and infeasible cases into a total decision mapping by introducing a special outcome $\bot$ distinct from every integer worker count:

$$
p:\mathbb N_0\times\mathbb N_0\to N\cup\{\bot\},
$$

$$
p(d,W)=
\begin{cases}
L(d),&d\leq150\ \land\ L(d)\leq U(W),\\
\bot,&\text{otherwise}.
\end{cases}
\tag{3.19}
$$

Here $\bot$ means no feasible configuration. It is different from zero workers, which is a legitimate configuration for zero demand when the power budget covers the baseline.

This is an analytically derived policy, not a learned model. The conclusion follows from the exact structure of the assumptions.

### 3.12.3 Work the numerical example

Let demand be $d=95$ requests per interval and power budget $W=120$ watts.

The lower bound is

$$
L(95)=\lceil95/30\rceil=4.
$$

The upper bound is

$$
U(120)=\min(8,\lfloor80/18\rfloor)=4.
$$

Thus $\mathcal F(95,120)=\{4\}$, and the chosen worker count is 4.

Evaluate the outcome mappings:

$$
Q(4)=\min(120,150)=120,
$$

$$
P(4)=40+18(4)=112.
$$

The modelled capacity slack is $120-95=25$ requests per interval. The remaining power headroom is $120-112=8$ watts.

For $d=95$ and $W=110$, the lower bound remains 4 but the upper bound becomes 3. The feasible set is empty. Choosing three workers would violate demand; choosing four would exceed the power limit.

For $d=160$ and $W=200$, the demand exceeds the cluster bottleneck even though many worker configurations fit in the power budget. Again no solution exists.

| Demand | Power budget (W) | Decision | Capacity | Power (W) |
|---:|---:|---|---:|---:|
| 0 | 40 | 0 workers | 0 | 40 |
| 30 | 60 | 1 worker | 30 | 58 |
| 31 | 60 | Infeasible | — | — |
| 95 | 120 | 4 workers | 120 | 112 |
| 95 | 110 | Infeasible | — | — |
| 150 | 130 | 5 workers | 150 | 130 |
| 160 | 200 | Infeasible | — | — |

If an infeasible pair occurs, a separate decision layer could choose whether to reject demand, relax a soft requirement or acquire more capacity. We have not included those actions in the current model.

### 3.12.4 Implement the mappings

We can now implement the mathematical model in Python. The functions are deliberately small; their names correspond to the mathematical objects they represent.

```python
MAX_WORKERS = 8
WORKER_CAPACITY = 30
CAPACITY_LIMIT = 150
BASE_POWER = 40
WORKER_POWER = 18


def require_nonnegative_int(x, name):
    if type(x) is not int:
        raise TypeError(f"{name} must be an integer")
    if x < 0:
        raise ValueError(f"{name} must be nonnegative")


def require_workers(n):
    require_nonnegative_int(n, "worker count")
    if n > MAX_WORKERS:
        raise ValueError("worker count exceeds cluster size")


def capacity(n):
    require_workers(n)
    return min(WORKER_CAPACITY * n, CAPACITY_LIMIT)


def power(n):
    require_workers(n)
    return BASE_POWER + WORKER_POWER * n


def choose_workers(demand, budget):
    require_nonnegative_int(demand, "demand")
    require_nonnegative_int(budget, "power budget")

    if demand > CAPACITY_LIMIT:
        return None

    lower, remainder = divmod(demand, WORKER_CAPACITY)
    lower += int(remainder != 0)
    upper = min(MAX_WORKERS, (budget - BASE_POWER) // WORKER_POWER)

    if lower > upper:
        return None
    return lower


def evaluate(demand, budget):
    workers = choose_workers(demand, budget)
    if workers is None:
        return None

    supplied = capacity(workers)
    consumed = power(workers)
    return {
        "workers": workers,
        "capacity": supplied,
        "power": consumed,
        "capacity_slack": supplied - demand,
        "power_headroom": budget - consumed,
    }


if __name__ == "__main__":
    print(evaluate(95, 120))
    print(evaluate(95, 110))
    print(evaluate(160, 200))
```

Expected output:

```text
{'workers': 4, 'capacity': 120, 'power': 112, 'capacity_slack': 25, 'power_headroom': 8}
None
None
```

The call to `divmod` returns the integer quotient and remainder. It allows the lower bound to be evaluated exactly. The expression `//` in Python performs integer floor division, including when the numerator is negative. This matters when the power budget is below the baseline.

The value `None` represents the mathematical outcome $\bot$. Checking `workers is None` is essential: checking simply `if not workers` would incorrectly treat zero workers as infeasible.

The function `evaluate` composes the decision rule with the outcome mappings. Since capacity and power are not defined for `None`, it must first check whether a feasible decision exists. This is precisely the domain condition for composition described in Section 3.8.

### 3.12.5 Verify properties by an independent method

For the small worker domain, the policy can be compared against exhaustive enumeration. We use the explicit definitions of capacity and power to check each possible worker count, rather than reuse the derived upper and lower bounds.

```python
def exhaustive_choice(demand, budget):
    require_nonnegative_int(demand, "demand")
    require_nonnegative_int(budget, "power budget")

    feasible = [
        n for n in range(MAX_WORKERS + 1)
        if capacity(n) >= demand and power(n) <= budget
    ]
    if not feasible:
        return None
    return min(feasible, key=power)


def test_policy():
    assert choose_workers(0, 39) is None
    assert choose_workers(0, 40) == 0
    assert choose_workers(30, 58) == 1
    assert choose_workers(31, 58) is None
    assert choose_workers(95, 120) == 4
    assert choose_workers(95, 110) is None
    assert choose_workers(150, 130) == 5
    assert choose_workers(151, 10_000) is None

    for demand in range(201):
        for budget in range(201):
            analytic = choose_workers(demand, budget)
            reference = exhaustive_choice(demand, budget)
            assert analytic == reference
            if analytic is not None:
                assert capacity(analytic) >= demand
                assert power(analytic) <= budget

    try:
        choose_workers(-1, 120)
    except ValueError:
        pass
    else:
        raise AssertionError("negative demand accepted")

    try:
        choose_workers(95.0, 120)
    except TypeError:
        pass
    else:
        raise AssertionError("noninteger demand accepted")


test_policy()
```

The comparison covers 40,401 pairs in a finite input grid. It provides evidence that the implementation agrees with an independently derived enumeration method on those inputs, but the mathematical correctness proof relies on the algebraic derivation in Section 3.12.2.

Both algorithms share the capacity and power evaluation functions; an error in either model implementation could affect both. The manually derived numerical cases therefore provide additional checks.

### 3.12.6 Analyse the policy as a function

Consider a sufficiently high fixed power budget, such as 200 watts. For integer demand between zero and 150, the policy has the following values:

| Demand interval (inclusive integer counts) | Worker count |
|---|---:|
| $0$ | 0 |
| $1$ to $30$ | 1 |
| $31$ to $60$ | 2 |
| $61$ to $90$ | 3 |
| $91$ to $120$ | 4 |
| $121$ to $150$ | 5 |

The policy is nondecreasing over its feasible demand domain, but not injective: different demand counts can produce the same decision.

The power model is strictly increasing on the worker domain, so $P\circ p$ is nondecreasing where the policy returns feasible worker counts.

At a threshold, however, the selected worker count changes abruptly. For example, moving from demand 90 to 91 increases the required worker count from three to four. The associated power increases from 94 to 112 watts.

This illustrates a general feature of discrete decision systems: smooth changes in a continuously approximated environment can induce abrupt changes in an integer-valued policy. Such decisions may introduce switching costs or other temporal effects not captured by a single-period model.

In a real system, we would need to decide whether those effects are important enough to incorporate into the mathematical representation.

### 3.12.7 Complexity and model limitations

The analytical policy evaluates a fixed number of integer arithmetic and comparison operations, independently of the number of permitted worker configurations. Under a unit-cost arithmetic model, this is constant time.

Exhaustive enumeration checks every permitted worker count. For a maximum worker count $n_{\max}$, its arithmetic-operation complexity is $O(n_{\max}+1)$.

The analytical shortcut works because the feasible set takes the form of an interval of integers and power is strictly increasing. These structural properties allowed us to derive the minimum directly.

If workers differ in capacity, if power depends nonlinearly on utilization, if capacity can decrease under contention, or if reconfiguration itself has a cost, the same simple policy may no longer be optimal.

| Assumption | Why it matters | Possible future extension |
|---|---|---|
| Identical workers | Capacity depends only on count | Heterogeneous configurations |
| Fixed additive worker power | Objective strictly increases with worker count | Utilization-dependent power |
| Fixed bottleneck | Capacity saturates at a known threshold | State-dependent capacity |
| Exact known demand | Policy can act on a definite input | Uncertain future demand |
| Independent intervals | No cost for configuration changes | Switching-cost-aware policies |
| Integer worker count | Feasible decisions are discrete | Mixed discrete-continuous decisions |

The laboratory is not intended to claim that real inference runtime scheduling is this simple. Its purpose is to demonstrate how functions, domains, monotonicity and composition produce a rigorous mathematical decision rule.

### Laboratory tasks

1. Reproduce the numerical table in Section 3.12.3 using Python. Identify precisely why the infeasible rows fail.
2. Replace the positive worker-power coefficient with zero. Reconsider whether the minimum-power configuration is unique. Decide how the selector should break ties.
3. Introduce a minimum worker count of one. Revise the formula for the lower bound, the domain and the boundary tests.
4. Add a previous worker count $n_0$ and a switching penalty $\lambda|n-n_0|$ where $\lambda\geq0$ is a cost per changed worker. Define an objective with consistent units, and investigate when the smallest feasible worker count ceases to minimize it. Use exhaustive enumeration, then reason about the structure.
5. Replace the capacity model with a lookup table that decreases for the last two worker counts due to contention. Determine which step of the analytical derivation fails and devise a correct replacement.
6. Model a sequence of integer demands as input to the policy. Record the number of changes in worker count, infeasible intervals and total energy, assuming constant interval duration and explicitly defining how infeasible intervals are handled. Explain why energy in joules is obtained by multiplying watts by seconds, rather than merely summing power values without accounting for duration.

## 3.13 Common mistakes and modelling principles

| Mistake | Consequence | Corrective question |
|---|---|---|
| Using the wrong number system | Fractional physical workers | What values can the real quantity actually take? |
| Ignoring zero denominators | Algebraic expressions with missing inputs | Was the divisor known to be nonzero? |
| Confusing $\sqrt{x^2}$ with $x$ | Incorrect negative-input results | Is the square root defined to be nonnegative? |
| Failing to reverse an inequality when dividing by a negative value | Wrong solution region | What is the sign of the factor? |
| Confusing codomain and image | Claiming unavailable outputs can be attained | Which values actually arise from inputs? |
| Treating every relation as a function | Underspecified output selection | Does every input have exactly one output? |
| Treating inverse images as inverse functions | Assuming a unique input without proving it | Is the original function injective? |
| Applying composition without checking domains | Undefined intermediate operations | Is the first output valid for the next mapping? |
| Calling every affine function linear | Incorrect structural assumptions | Does it preserve addition and send zero to zero? |
| Equating mathematical numbers with floats | Unexpected arithmetic or comparison errors | What representation and precision are used? |
| Rounding a lower-bound requirement to the nearest integer | Infeasible resource allocation | Do we need a ceiling, floor or another rule? |

These mistakes are not independent. Many arise from failing to distinguish a mathematical object from the way it is represented or computed.

As models become more sophisticated, the domains and functions we define will become increasingly important. An equation without its domain can describe the wrong system. A computational result without its error assumptions can misrepresent the intended mathematical quantity.

## Chapter summary

The number systems provide progressively richer forms of arithmetic. Natural numbers encode counting, integers allow signed changes, rational numbers encode exact ratios, real numbers support continuous models and analysis, and complex numbers extend arithmetic to quantities such as square roots of negative reals.

The domain of a numerical quantity is part of the model. Algebraic manipulation must preserve valid inputs and solution sets. Intervals, inequalities, absolute values and bounds enable us to express restrictions precisely.

A function assigns one output to every permitted input. Its domain, codomain and image are distinct. Injectivity ensures no output corresponds to two different inputs, while surjectivity ensures every declared codomain element is attained. A bijection admits a two-sided inverse, whereas inverse images of sets are defined even for noninvertible functions.

Composition joins mathematical mappings to form larger transformations. Different families of functions describe different structures: affine functions have constant slopes, exponential functions correspond to repeated proportional change, trigonometric functions model periodic patterns, and piecewise functions represent changes in operating rules. Sequences and state-transition functions extend this framework to indexed and dynamic systems.

Finally, a mathematical function and its computational implementation must be distinguished. Finite representations, integer constraints and rounding can affect results. Our cluster laboratory demonstrated that a well-defined feasible set, monotonic objective and analytical derivation can yield a correct decision function without using an optimization solver.

## Exercises

Attempt the following exercises before consulting the hints. For every proposed model or function, state the domain and relevant units. In proof exercises, use the techniques developed in Chapter 2.

### A. Number systems and arithmetic

**3.1** Classify each number into the smallest collection in the hierarchy from Section 3.2.5 that contains it: $0$, $-7$, $8$, $3/5$, $\sqrt{16}$, $\sqrt3$, $\pi$, and $2-3i$.

**3.2** Identify a mathematical operation under which $\mathbb N_0$ is not closed, and another under which $\mathbb Z$ is not closed. Give explicit examples.

**3.3** Prove that the sum of two rational numbers is rational, using the definition of a rational number and a nonzero common denominator.

**3.4** Prove that $\sqrt3$ is irrational. You may use the fact that if an integer square is divisible by 3, its base is divisible by 3; try to justify that fact by considering integer remainders modulo 3.

**3.5** Compute $(2+3i)+(4-i)$, $(2+3i)(4-i)$, the conjugate of $2+3i$, its modulus, and $(2+3i)/(4-i)$.

**3.6** Explain the mathematical distinction between a request count, a change in request count and an average request count over several observation times. Choose possible number domains for each.

### B. Intervals, bounds and algebra

**3.7** Write each condition as an interval or union of intervals: (a) $-2\leq x<5$; (b) $|x-4|\leq3$; (c) $|x|>2$.

**3.8** Solve $-5x+4>19$ for real $x$, then determine its integer solutions.

**3.9** Determine the minimum, maximum, infimum and supremum, where they exist, of (a) $[2,8)$; (b) $(-1,3)$; (c) $\{1,2,5\}$; (d) $[1,\infty)$.

**3.10** Solve $x(x-3)=0$ and explain why dividing by $x$ without a case split would be incorrect.

**3.11** Solve $\sqrt{x+1}=x-1$ over the real numbers, accounting for any solutions introduced by squaring.

**3.12** Rearrange $y=a/(b+x)$ to solve for $x$. State sufficient conditions on the parameters and $y$ for the rearrangement and resulting solution to be valid, and discuss the exceptional case $a=0$.

**3.13** Derive the roots of $2x^2-7x+3=0$ using the quadratic formula. Verify both roots in the original equation.

### C. Exponentials, logarithms and periodic functions

**3.14** Simplify $(a^3a^{-2})^2/a$ for $a>0$.

**3.15** Solve $3^{2x}=81$ and $e^{-0.5t}=0.2$ for real inputs.

**3.16** A modelled quantity begins at 500 and decays by 8 percent each interval. Write its sequence explicitly. Determine the first whole interval at which it is below 250.

**3.17** Show that the logarithm of a product equals the sum of logarithms for positive factors by using the definition of logarithm.

**3.18** A periodic model is $d(t)=80+15\cos(2\pi t/12)$ for time $t$ in hours. Determine its period, range and values at $t=0,3,6,9,12$.

### D. Functions and mappings

**3.19** Determine the natural real domains of $1/(x^2-4)$, $\sqrt{3-x}$, $\ln(2x-6)$ and $\sqrt{x+2}/(x-1)$.

**3.20** Let $X=\{-2,-1,0,1,2\}$ and $Y=\{0,1,2,3,4\}$. For $f:X\to Y$ with $f(x)=x^2$, determine its image and the preimage of $\{1,4\}$. Is it injective? Surjective?

**3.21** Prove that $f:\mathbb R\to\mathbb R$, $f(x)=5x-2$, is bijective, and derive and verify its inverse.

**3.22** Prove that $g:(-\infty,0]\to[0,\infty)$, $g(x)=x^2$, is bijective. Write its inverse.

**3.23** Construct a function between finite sets that is injective but not surjective, and another that is surjective but not injective.

**3.24** Let $f(x)=x+4$ and $g(x)=1/x$. Derive both compositions and determine their natural real domains. Are the results identical?

**3.25** Prove that if $f:X\to Y$ and $g:Y\to Z$ are injective, then $g\circ f$ is injective.

**3.26** Prove that the composition of two surjective functions with compatible domains is surjective.

### E. Properties, sequences and state

**3.27** Determine which of $f(x)=4x$, $g(x)=4x+1$, $h(x)=x^2$, and $k(x)=0$ are linear mappings from $\mathbb R$ to $\mathbb R$. Justify the answer using additivity and homogeneity or the zero condition.

**3.28** Establish whether $f(x)=1/x$ is strictly decreasing on $(0,\infty)$ using inequalities rather than derivatives.

**3.29** Consider $f(x)=|x-2|$. Determine its minimum and where it is attained. Give intervals on which the function is strictly increasing or decreasing.

**3.30** Prove that the product of two odd real-valued functions on a common domain symmetric about zero is even.

**3.31** For the recurrence $x_{t+1}=3x_t$ with $x_0=2$, derive an explicit formula and prove it by induction.

**3.32** Derive the sum $3+6+12+\cdots+3\cdot2^{n-1}$ for positive integer $n$.

**3.33** For $F(x)=0.5x+3$ on the real numbers, determine its fixed point. Compute the first four transitions starting at $x_0=0$. Without asserting convergence from the numerical trace alone, describe a possible method for investigating it.

### F. Numerical representation and modelling

**3.34** Calculate the floor and ceiling of $4.2$, $-4.2$ and $-4$. Explain why truncation is not the same operation as floor.

**3.35** A measured quantity is 19.98 and its exact reference value is 20. Compute both absolute and relative error.

**3.36** In Python, compare summing ten copies of the float 0.1 with summing ten copies of the exact rational $1/10$. Explain the expected difference and select a meaningful comparison tolerance for the floating-point result.

**3.37** A battery has maximum stored energy of 60 kWh. Define a transition function that clips an updated energy value to the interval $[0,60]$. Explain why the clipped value alone is insufficient to track wasted charging energy or unsatisfied demand.

**3.38** A service has a baseline cost of 10 cost units and an additional cost of 4 units per worker. Each worker supplies 15 requests per interval, with a total capacity bound of 70. At most six workers may be selected. Derive an analytical minimum-cost policy under demand and budget constraints, including infeasibility conditions.

**3.39** Suppose two different states $(q,m)$ can produce the same observation $y=q+m$ in a synthetic model with dimensionless coordinates. Is the observation mapping injective on the nonnegative integer pairs? Provide a counterexample and then impose a restriction under which an inverse becomes possible.

**3.40** Design a deterministic policy mapping a state $(d,W,n_0)$—current demand, power budget and previous worker count—to the next worker count or an infeasibility outcome. Specify its domain, feasibility function, objective, tie-breaking rule and treatment of invalid inputs. Use the laboratory as a starting point, but explain any new assumptions.

### Selected hints

- **3.3:** For $p/q$ and $r/s$, write the sum over denominator $qs$. Why must this denominator be nonzero?
- **3.4:** Every integer has remainder 0, 1 or 2 modulo 3. Square each remainder.
- **3.7:** Separate the cases for positive and negative values in absolute-value inequalities.
- **3.9:** A maximum or minimum must belong to the original set; a supremum or infimum need not.
- **3.11:** Before squaring, identify what the nonnegative square root implies about the right-hand side.
- **3.12:** First require a nonzero original denominator. Rearranging by division by $y$ requires $y\ne0$.
- **3.16:** Use a logarithm, reversing the inequality as appropriate when dividing by the negative logarithm of the decay factor.
- **3.20:** Enumerate the function outputs once, removing duplicate values when constructing the image.
- **3.25:** Assume that two compositions have equal outputs. Apply injectivity first to the outer function, then to the inner function.
- **3.26:** Choose an arbitrary output in the final codomain. Use surjectivity to find an intermediate witness, then use it again to find an original input.
- **3.28:** Multiply through by the product of two positive inputs so that you preserve the direction of inequalities.
- **3.31:** The recurrence multiplies the inductive hypothesis by 3.
- **3.33:** Try writing the update for the difference $x_t-x^*$ instead of $x_t$ itself.
- **3.38:** Separate the bottleneck condition from the per-worker requirement. Translate cost into an upper bound on the integer worker count.
- **3.40:** If equally good decisions are possible, a deterministic policy must specify how one is selected.

## Further reading

1. Higham, Nicholas J., ed. *The Princeton Companion to Applied Mathematics*. Princeton University Press, 2015. Article I.2, “The Language of Applied Mathematics,” especially Sections 1, 2, 4 and 6. For mathematical notation, complex numbers, functions, and bounds.
2. Scott, L. Ridgway. *Numerical Analysis*. Princeton University Press, 2011. Chapter 1, especially Sections 1.1, 1.1.1 and 1.5. For the relationship between mathematical functions, fixed-point iteration, numerical error and finite-precision arithmetic.

The model formulations, diagrams, numerical examples, proofs and laboratory in this chapter were constructed specifically for this series. The referenced books provide complementary treatments of the mathematical language and numerical concepts.

## Looking ahead

We can now specify mathematical domains, describe mappings between them, combine functions to represent transformations and determine whether a relationship can be reversed.

These skills prepare us for the next stage of mathematical foundations: understanding how quantities behave when their inputs change, how numerical relationships can be studied in greater dimensions, and how continuous structures support mathematical modelling. The notions of bounds, limits, rates of change and vector spaces will receive more rigorous treatment as the volume progresses.
