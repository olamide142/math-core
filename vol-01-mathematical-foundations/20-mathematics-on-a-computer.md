# Chapter 20 — Mathematics on a Computer

> The equation may be exact. The machine executing it is finite.

**Volume I — Mathematical Foundations**  
*Mathematical Systems and Optimization*

## Learning objectives

By the end of this chapter, you should be able to:

- Explain the difference between a mathematical object, its representation and an algorithm that computes with it.
- Derive integer ranges, two's-complement interpretation, overflow and modular arithmetic.
- Represent rational numbers exactly and determine when a fraction has a terminating expansion.
- Derive normalized binary floating-point representations and interpret IEEE 754 binary16, binary32 and binary64 fields.
- Distinguish precision from range, machine epsilon from unit roundoff, and normal numbers from subnormal numbers and exceptional values.
- Explain rounding, truncation, quantization, overflow, underflow and catastrophic cancellation.
- Design and verify signed fixed-point arithmetic, including widened intermediates and explicit rescaling.
- Derive basic floating-point error bounds and distinguish forward error, backward error, residual and conditioning.
- Identify numerically unstable formulas and rewrite selected algorithms to reduce avoidable error.
- Understand how representation, data movement, reductions and hardware arithmetic affect mathematical kernels.
- Create mathematical test oracles, invariants, tolerance policies and reproducible experiments.
- Use the final MathCore capstone to consolidate the twenty chapters of Volume I.

**Prerequisites:** Chapter 3 (numbers and functions), Chapters 5–8 (linear algebra), Chapters 9–13 (calculus, analysis and convergence), Chapters 14–17 (models and dynamical systems), Chapters 18–19 (probability, expectation and inference from samples).

**Scope:** This is a foundation for computational mathematics, not an entire numerical analysis course. We derive introductory representations, error models and algorithms; advanced solvers, sparse numerical linear algebra, rigorous error analysis, parallel implementations and accelerator optimization are developed in Volume VI. The MathCore repository structure is a proposed capstone specification; it is not a claim that the complete library already exists.

---

## 20.1 Why mathematics needs a computational layer

In the previous nineteen chapters, we worked with objects such as real numbers, vectors, matrices, functions, integrals, probability distributions and differential equations. Their definitions often assume exact mathematical operations. A computer is not a field of real numbers.

Suppose a program sums three real quantities. Mathematically,

$$
(a+b)+c=a+(b+c).
$$

Now let $a=10^{16}$, $b=-10^{16}$, and $c=1$. In ordinary binary64 arithmetic the first evaluation produces 1, while the second may produce 0 because adding 1 to $-10^{16}$ loses that small increment.

The real-number identity is not false. Each implementation rounded intermediate values to a finite representable set.

The lesson is not that computers cannot do mathematics. They can do an extraordinary amount of it when we choose suitable representations, algorithms and error controls. The lesson is that an algorithm is a separate mathematical object whose behavior must be analyzed.

### 20.1.1 The computational pipeline

~~~text
real system
    |
    v
assumptions + measurements
    |
    v
mathematical model: states, equations, objective, constraints
    |
    v
discretization / reformulation / numerical algorithm
    |
    v
representation + machine operations
    |
    v
computed result
    |
    v
verification + validation + interpretation
~~~

Each arrow can introduce a distinct error or limitation. A correct solver cannot rescue a physically inappropriate model. A good model and consistent discretization can still yield an incorrect output if arithmetic overflows. A reproducible answer is not necessarily correct, and a mathematically accurate implementation is not necessarily fast enough for its operational deadline.

### 20.1.2 Three meanings of "exact"

- **Exact mathematical object:** the real number $\sqrt2$, or an exact solution of a stated equation.
- **Exact representation:** a data structure representing an object without loss, such as numerator and denominator for $1/3$.
- **Exact arithmetic operation:** an operation whose represented result equals the mathematical result on its represented inputs.

A binary64 variable may represent 1/2 exactly. A subsequent division by 3 produces 1/6, which has no terminating binary expansion. Even with exact inputs, the result can require rounding.

A symbolic expression can store $\sqrt2$ exactly as an expression tree. That does not mean a comparison between arbitrary transcendental expressions can always be decided by a simple exact algorithm, nor that any real number can be stored exactly. Finite bit strings, even with unbounded lengths, form a countable set; the real numbers are uncountable.

---

## 20.2 Integer representation and modular arithmetic

### 20.2.1 Unsigned integers

With $w$ bits $b_{w-1},\ldots,b_0$ where $b_i\in\{0,1\}$, the unsigned interpretation is

$$
U=\sum_{i=0}^{w-1}b_i2^i.
$$

The minimum is 0. The maximum is the sum of all powers of two through $2^{w-1}$:

$$
\boxed{0\le U\le 2^w-1.}
$$

For an 8-bit word, the representable set is $\{0,\ldots,255\}$. The pattern 10110110 represents $128+32+16+4+2=182$.

Bit patterns themselves have no mathematical sign or unit. Interpretation belongs to the format and the surrounding software or circuit.

### 20.2.2 Two's-complement signed integers

The same $w$ bits can instead represent

$$
S=-b_{w-1}2^{w-1}+\sum_{i=0}^{w-2}b_i2^i.
$$

The most significant bit has negative weight, so

$$
\boxed{-2^{w-1}\le S\le 2^{w-1}-1.}
$$

For the pattern 10110110, the signed value is $-128+32+16+4+2=-74$. Equivalently, interpret it as unsigned 182 and subtract 256 because the high bit is set.

To encode $-x$ for positive representable $x$, negate modulo $2^w$. For instance, 13 is 00001101. Inverting every bit gives 11110010, then adding one gives 11110011, representing $-13$. The inverse-plus-one operation works because the bitwise complement has value $(2^w-1)-x$.

| Bits (8-bit) | Unsigned | Two's complement |
|---|---:|---:|
| 00000000 | 0 | 0 |
| 01111111 | 127 | 127 |
| 10000000 | 128 | -128 |
| 11111111 | 255 | -1 |

There is one more negative value than positive value. Negating the minimum signed value cannot be represented in the same width. For an 8-bit signed integer, $-(-128)=128$ exceeds the maximum of 127.

### 20.2.3 Addition and wraparound

An ideal $w$-bit adder retaining only the low $w$ result bits computes addition modulo $2^w$. For unsigned 8-bit values,

$$
250+20=270\equiv14\pmod{256}.
$$

For signed 8-bit interpretation, $120+20$ produces the bit pattern for 140 unsigned, interpreted as $-116$. This is not the integer sum in $\mathbb Z$; it is the wrapped result under the chosen word semantics.

Unsigned carry out and signed overflow are different concepts. Signed overflow occurs when adding operands of the same sign produces a result with the opposite sign. For 8-bit $-8+(-9)=-17$ there may be a carry out, but no signed overflow. For $120+20$ there is no unsigned carry out, but the signed result overflows.

If two $w$-bit unsigned inputs are added, $w+1$ bits suffice to store the exact sum. Two unsigned $w$-bit inputs multiplied may require $2w$ result bits. Signed multiplication can use a signed $2w$-bit result. A narrowed result is exact only when the true value fits or when the intended operation is modulo arithmetic.

### 20.2.4 Three overflow policies

| Policy | 8-bit signed result for $120+20$ | Interpretation |
|---|---:|---|
| Checked | Error | Reject unrepresentable mathematical result |
| Wrapping | -116 | Reduce modulo $2^8$ and decode |
| Saturating | 127 | Clamp to representable range |

These are different operations. Saturating addition loses algebraic properties: for signed 8-bit saturating addition, $(100+100)+(-100)=27$, while $100+(100+(-100))=100$. Wrapping addition is associative as an operation modulo $2^w$ but may violate the intended ordering of mathematical integers.

For memory-size calculations or resource reservations, checking overflow before use is generally important. Deliberate wrapping can be appropriate for modular counters and bit algorithms. Saturation may be useful for some signal-processing or quantized kernels when the model explicitly calls for it.

Language semantics matter: a hardware adder naturally exposes bit-level wraparound if only the low bits are retained; programming languages do not all define signed overflow in the same way. In C, overflowing a signed arithmetic expression generally has undefined behavior. In Rust use explicit checked, wrapping, saturating or overflowing operations when those semantics are required rather than relying on compilation settings. Python's ordinary integers instead grow in precision subject to memory constraints.

### 20.2.5 Integer division and shifts

Division of integers is not necessarily field division. With quotient toward zero, $-7/3$ yields $-2$ with remainder $-1$; floor division yields quotient $-3$ with remainder 2. Both satisfy $a=bq+r$ but use different remainder conventions.

A right shift of a signed two's-complement value that replicates its sign bit corresponds to floor division by a power of two, not truncation toward zero for negative nonmultiples. For example, arithmetic right shift of $-3$ by one bit gives $-2$. If a fixed-point multiply is supposed to truncate toward zero, or round to nearest, simply shifting a signed result is not necessarily correct.

When designing a hardware datapath, label every vector as signed or unsigned in its interpretation, specify result width and sign extension, and define the arithmetic mode. A bit-vector library is not automatically an implementation of the real-number expression you wrote in the model.

---

## 20.3 Exact arithmetic: arbitrary integers, rational numbers and decimal values

### 20.3.1 Arbitrary-precision integers

An arbitrary-precision integer stores as many machine words (limbs) as needed to represent its value, up to available memory. For example, Python can represent $2^{500}$ as an integer without using floating point. Operations become progressively more expensive as operands grow.

Exact integer arithmetic is valuable for counters, combinatorial calculations, exact finite enumeration, cryptographic primitives when appropriately implemented, and as a reference for testing. It does not make computations infinitely scalable.

### 20.3.2 Rational representations

Represent a rational number by a pair $(p,q)$ with integer numerator and nonzero denominator. Use a positive denominator and reduce by $\gcd(|p|,q)$ for canonical form.

$$
\frac ab+\frac cd=\frac{ad+bc}{bd},\quad
\frac ab\cdot\frac cd=\frac{ac}{bd}.
$$

For example, $1/6+1/15=(15+6)/90=21/90=7/30$. The answer is exact when integer operations are exact.

Rational arithmetic may have large intermediate denominators, and its cost can grow rapidly in matrix elimination or a long recurrence. Greatest-common-divisor reductions reduce size but have computational cost. It is often a superb small-test oracle rather than the best production representation for large numerical solvers.

### 20.3.3 When does a fraction terminate?

Let $a/b$ be in lowest terms, $b>0$. It has a finite expansion in base $\beta$ if and only if $b$ divides $\beta^k$ for some nonnegative integer $k$. Proof: if the expansion uses $k$ fractional digits, the value equals $m/\beta^k$ for an integer $m$. Since $\gcd(a,b)=1$, the denominator $b$ must divide $\beta^k$. Conversely if $b\mid\beta^k$, multiply numerator and denominator to obtain $m/\beta^k$.

Consequences:

- In base 2, the reduced denominator must be a power of 2.
- In base 10, the reduced denominator can contain only primes 2 and 5.

Thus $1/8$ terminates in both; $1/10$ terminates in decimal but repeats in binary; $1/3$ terminates in neither. There is no contradiction when the decimal-looking expression 0.1 is stored approximately in a binary floating-point variable.

Repeated doubling demonstrates the binary expansion of $0.1$:

~~~text
0.1 × 2 = 0.2  → bit 0
0.2 × 2 = 0.4  → bit 0
0.4 × 2 = 0.8  → bit 0
0.8 × 2 = 1.6  → bit 1, remainder 0.6
0.6 × 2 = 1.2  → bit 1, remainder 0.2
... repeat
~~~

The result is $0.0001100110011\ldots_2$.

### 20.3.4 Decimal arithmetic and integer ticks

A decimal floating-point or fixed-scale decimal value can exactly represent many finite decimal quantities, but its finite context precision can still require rounding. A rational calculation also may need rounding when converted to currency ticks or output decimals.

For prices expressed with two decimal places, use integer cents or an explicitly configured decimal type when exact decimal semantics matter. Parsing a decimal string into a decimal type preserves the intended decimal quantity; converting an already rounded binary floating-point value may preserve its binary approximation instead.

For example, Python's Fraction constructed from the string "0.1" represents exactly $1/10$. Constructing it from the binary float 0.1 represents the float's exact dyadic rational value, not the intended decimal fraction. That is a valuable distinction in testing: one oracle can answer "what was the intended real input?" and another can answer "what is the exact operation on the stored inputs?"

---

## 20.4 Floating-point representation

Fixed-width integers have uniform unit spacing and a bounded range. Floating-point is designed to represent both very large and very small magnitudes using a finite number of significant digits.

### 20.4.1 Scientific notation

In decimal scientific notation,

$$
1234.5=1.2345\times10^3.
$$

The significand describes significant digits, while the exponent shifts the scale. A binary normalized floating-point number follows the same structure:

$$
x=(-1)^s (1.f)_2 2^e.
$$

Here $s\in\{0,1\}$ is sign, $(1.f)_2$ is the binary significand consisting of a leading 1 and fractional bits, and $e$ is an integer exponent. A precision of $p$ binary digits includes the leading 1; $p-1$ fractional bits are stored in the normal-number encoding.

For example,

$$
6.5=(110.1)_2=(1.101)_2 2^2.
$$

If precision is at least four significant binary digits, this number is exactly representable. The exponent changes the magnitude without using more significand digits.

### 20.4.2 A toy floating-point system

Consider normalized positive binary values with precision $p=3$ and exponent $e\in\{-1,0,1,2\}$, plus zero and their negatives. Within the interval $[1,2)$, possible values are

$$
1.00_2=1,\quad1.01_2=1.25,\quad1.10_2=1.5,\quad1.11_2=1.75.
$$

At exponent 1 they become $2,2.5,3,3.5$; at exponent 2 they become $4,5,6,7$. Notice how spacing doubles with each exponent.

~~~text
[1,2):     1 -- 1.25 -- 1.5 -- 1.75 -- 2
[2,4):     2 ---- 2.5 ---- 3 ---- 3.5 ---- 4
[4,8):     4 -------- 5 -------- 6 -------- 7
~~~

A value such as 1.13 is not exactly representable; using nearest rounding it becomes 1.25, because 1.13 is 0.12 from 1.25 and 0.13 from 1.

Floating-point precision is approximately relative across normal magnitudes, unlike fixed-point's constant absolute step.

### 20.4.3 Binades and spacing

For a binary floating-point system with precision $p$, the positive interval $[2^e,2^{e+1})$ is a binade. Its normal representable numbers are

$$
x=2^e\left(1+\frac{k}{2^{p-1}}\right),\quad 0\le k<2^{p-1}.
$$

Successive values inside that binade are separated by

$$
\Delta_e=2^{e-(p-1)}.
$$

Near $2^e$ the gap immediately below may be half the gap above, because the preceding binade uses exponent $e-1$. This is relevant when counting ULPs (units in the last place) near powers of two.

For binary64, $p=53$. Around 1 the successor is $1+2^{-52}$. Around $2^{53}$ the gap above is 2, so $2^{53}+1$ cannot be exactly represented. Under round-to-nearest-even it rounds to $2^{53}$. Every integer from $-2^{53}$ to $2^{53}$ is exactly representable in binary64; not every larger integer is, although many multiples of powers of two still are.

This is why converting a large counter to floating point before incrementing or comparing identifiers can lose information even without overflow.

---

## 20.5 IEEE 754 binary floating-point formats

The IEEE 754 standard defines floating-point formats and arithmetic semantics. We focus on the common binary interchange formats and the default round-to-nearest, ties-to-even rounding. A language, compiler or accelerator may expose only a subset of modes, use different libraries for transcendental functions, enable subnormal flushing or permit arithmetic contraction and reassociation. A bit-level format does not by itself guarantee the entire program is evaluated in one particular way.

### 20.5.1 Field layout

| Format | Sign bits | Exponent bits | Stored fraction bits | Precision $p$ | Exponent bias |
|---|---:|---:|---:|---:|---:|
| binary16 | 1 | 5 | 10 | 11 | 15 |
| binary32 | 1 | 8 | 23 | 24 | 127 |
| binary64 | 1 | 11 | 52 | 53 | 1023 |

For exponent field $E$ in the normal range $1\le E\le2^k-2$, fraction field $F$ interpreted as an unsigned integer with $m$ bits, and sign $s$,

$$
\boxed{x=(-1)^s\left(1+\frac{F}{2^m}\right)2^{E-B}},
$$

where $B$ is the bias and $k$ is the exponent-field width. The leading 1 is implicit (hidden bit). Normalized binary numbers warrant that implicit digit; zero and subnormal numbers use a different rule.

For binary32:

~~~text
 bit 31       30 .. 23              22 .. 0
+------+-------------------+--------------------------+
| sign | biased exponent   | fraction (23 bits)       |
+------+-------------------+--------------------------+
~~~

An abstract bit layout specifies the bits inside a word. Endianness specifies byte order when that word is serialized into memory or a file, not a different mathematical encoding.

### 20.5.2 Encode an example

Encode $-6.5$ in binary32. Magnitude is $(1.101)_2 2^2$.

- Sign bit is 1.
- Unbiased exponent is 2; biased exponent $E=129=(10000001)_2$.
- Stored fractional bits are 101 followed by twenty zeros.

Thus the fields are

~~~text
1 | 10000001 | 10100000000000000000000
~~~

The 32-bit hexadecimal representation is C0D00000. Decoding: $F/2^{23}=0.625$, significand 1.625, exponent $129-127=2$, multiplied by negative sign gives -6.5.

### 20.5.3 Normal range and precision

For a format with exponent bits $k$ and bias $B$, the smallest normal exponent is $e_{\min}=1-B$, largest $e_{\max}=(2^k-2)-B$. Largest positive finite normal value is

$$
x_{\max}=(2-2^{-(p-1)})2^{e_{\max}}.
$$

| Format | Smallest positive normal | Largest finite (approx.) | Smallest positive subnormal |
|---|---|---:|---|
| binary16 | $2^{-14}$ | 65,504 | $2^{-24}$ |
| binary32 | $2^{-126}$ | $3.403\times10^{38}$ | $2^{-149}$ |
| binary64 | $2^{-1022}$ | $1.798\times10^{308}$ | $2^{-1074}$ |

The number of binary digits controls precision, whereas exponent bits control range. A format can have a wide exponent range yet relatively little precision. This distinction is especially important for neural-network kernels.

For perspective, binary32 has approximately seven reliable decimal significant digits for many normal operations, while binary64 has approximately 16. Exact round-trip conversion can require more decimal digits (commonly up to 9 and 17 respectively). These are different notions: decimal precision of an approximation and digits needed to uniquely recover a binary value.

### 20.5.4 Zero, subnormals and gradual underflow

If exponent field $E=0$, the implicit leading bit is zero rather than one. Nonzero fraction field gives

$$
x=(-1)^s\frac{F}{2^m}2^{1-B}.
$$

These are subnormal numbers. They fill the region between zero and the smallest normal magnitude with equally spaced steps of size $2^{1-B-m}$.

Subnormals sacrifice relative precision near zero but allow gradual underflow instead of abruptly jumping from the smallest normal magnitude to zero. The textbook relative roundoff bound for normal values must be modified in this region. Some execution modes flush subnormals to zero, changing near-zero behavior. Test the actual target configuration.

If $E=0,F=0$, the result is signed zero: +0 or -0. They compare equal numerically but carry different sign bits. Operations such as reciprocal under IEEE semantics can distinguish them by producing infinities of opposite sign. Language APIs may raise exceptions rather than expose some underlying IEEE operations directly.

### 20.5.5 Infinities and NaNs

If the exponent field is all ones:

- $F=0$ encodes positive or negative infinity.
- $F\ne0$ encodes a NaN (not a number).

In ideal nontrapping IEEE arithmetic, overflow can yield infinity depending on rounding mode, division by a zero finite denominator can yield signed infinity for a nonzero numerator, and invalid operations such as $0/0$ yield NaN. NaNs generally propagate through ordinary arithmetic and compare unordered (except a not-equal comparison is true). They may have payloads and signaling or quiet variants.

Do not rely on expressions such as $x=x$ as a validity check: NaN compares unequal to itself even though it is a bit pattern stored in a variable. Use explicit finite/NaN tests and a documented exception policy.

A model can use $+\infty$ intentionally as a mathematical sentinel, e.g. distance to an unreachable node in a shortest-path algorithm. A nonfinite state generated accidentally by overflow is a different situation and must be detected. Avoid silently converting every NaN to zero; doing so can hide failure.

---

## 20.6 Rounding, truncation and the floating-point error model

### 20.6.1 Rounding rules

When an exact input or operation result lies between representable numbers, a rounding rule chooses the stored result. Common rules include nearest (ties to even), toward zero, toward positive infinity, and toward negative infinity.

For a toy binary system with precision 3, the values near 1 are $1,1.25,1.5,1.75$. The exact midpoint 1.125 is halfway between 1.00 and 1.01 in binary significand notation. Ties-to-even chooses 1.00 (least significant significand bit zero). At 1.375, halfway between 1.01 and 1.10, it chooses 1.10.

Ties-to-even reduces systematic direction bias in many sequences of tie cases. It does not guarantee all roundoff errors are independent, centered, or random. They can be strongly correlated with the data or the algorithm.

### 20.6.2 Unit roundoff versus machine epsilon

For a radix-$\beta$ floating-point system with $p$ significant digits, rounding to nearest has unit roundoff

$$
u=\frac12\beta^{1-p}.
$$

For binary system $u=2^{-p}$. Under normal-range conditions, each rounding error is at most half the local spacing. Dividing by the magnitude (at least $2^e$ in a binade) yields relative error at most $u$.

The spacing immediately above 1 is $\epsilon_{\mathrm{mach}}=\beta^{1-p}$, twice $u$ for rounding to nearest. Literature sometimes calls either of these quantities machine epsilon; specify which meaning you use. In this chapter $\epsilon_{\mathrm{mach}}$ means the gap above 1.

| Format | Unit roundoff $u$ | Gap above 1 |
|---|---|---|
| binary16 | $2^{-11}\approx4.883\times10^{-4}$ | $2^{-10}$ |
| binary32 | $2^{-24}\approx5.960\times10^{-8}$ | $2^{-23}$ |
| binary64 | $2^{-53}\approx1.110\times10^{-16}$ | $2^{-52}$ |

These are bounds and spacing properties of the format. They are not universal recommended tolerances for every numeric comparison.

### 20.6.3 The standard model

For a normal finite nonzero exact result and round-to-nearest arithmetic,

$$
\operatorname{fl}(x)=x(1+\delta),\qquad|\delta|\le u.
$$

For an elementary correctly rounded operation $\circ\in\{+,-,\times,\div\}$ on represented inputs,

$$
\boxed{\operatorname{fl}(a\circ b)=(a\circ b)(1+\delta),\quad|\delta|\le u}
$$

under the usual assumptions excluding overflow, problematic subnormal results, invalid operations and division by zero. An exact zero result needs no relative error ratio. The operation model conditions on the already stored operands; it does not correct errors in the original mathematical inputs.

For a subnormal rounded with nearest rounding, an absolute-error bound on the order of half the subnormal gap can hold under gradual underflow, but uniform relative-error control fails close to zero. Overflow cannot be described by a small relative perturbation to a finite real value if the result becomes infinite.

The model is a tool for deriving worst-case bounds. It does not describe the statistical distribution of $\delta$. Do not assume errors cancel on average unless you have a justified statistical or algorithmic analysis.

### 20.6.4 Combining many rounding errors

Suppose $|\delta_i|\le u$ and $nu<1$. Then

$$
\prod_{i=1}^n(1+\delta_i)=1+\theta_n,\qquad
|\theta_n|\le\gamma_n=\frac{nu}{1-nu}.
$$

For the upper bound, $(1+u)^n\le1/(1-nu)$ (expand the binomial and compare with the geometric series). For the lower bound, Bernoulli's inequality gives $(1-u)^n\ge1-nu$. The product lies between these bounds. Thus $\gamma_n\approx nu$ when $nu$ is small.

This bound does not mean every expression consisting of $n$ operations has relative error $\gamma_n$; cancellation and conditioning matter. It is directly useful for products of factors and for expressing absolute error bounds of sums, dot products and other structured calculations.

For a binary32 product of 1000 represented factors, ignoring range violations, $\gamma_{1000}\approx5.961\times10^{-5}$. This is a conservative arithmetic bound for a sequential multiplication chain. Inputs may already be uncertain, and actual errors may be smaller.

---
## 20.7 Fixed-point representation and arithmetic

Floating-point dynamically changes the effective location of the radix point. Fixed-point fixes the scale in advance. This trades dynamic range and relative accuracy for a simpler integer-like datapath and uniform quantization.

### 20.7.1 Define the format

Use a signed two's-complement integer $q$ of width $w$, with $f$ fractional bits and scale $S=2^f$. Its real interpretation is

$$
\boxed{\hat x=q/S.}
$$

The range and resolution are

$$
-2^{w-1-f}\le\hat x\le2^{w-1-f}-2^{-f},
\qquad \Delta=2^{-f}.
$$

We specify $(w,f)$ explicitly, since Q-format conventions differ on whether the sign bit is included in the integer-bit count.

For $(w,f)=(8,4)$, range is -8 to 7.9375, resolution 0.0625. The integer code 28 represents 1.75; -20 represents -1.25. Both are exactly in the format.

To convert real input $x$ using nearest-even quantization,

$$
q=\operatorname{round}_{\mathrm{even}}(Sx)
$$

before applying the declared overflow policy. If no saturation or wrapping occurs, $|\hat x-x|\le\Delta/2$. This is an absolute error bound, not a constant relative error bound. The relative error becomes large for values close to zero.

### 20.7.2 Addition

For equal scales $S$, $(q_a/S)+(q_b/S)=(q_a+q_b)/S$. Addition of codes gives the exact sum of represented values when the result fits. No rescaling is required.

For different scales, align the fractional bits before adding. Shifting a code left can preserve the value with appropriate width and corresponding larger fractional count; shifting right to a coarser scale may discard representable detail. Decide which precision and width to use before the operation.

Example with $(8,4)$: $1.75+(-1.25)=0.5$. Codes 28 and -20 sum to 8, and $8/16=0.5$.

### 20.7.3 Multiplication and rescaling

For operands at the same scale $S$,

$$
\hat a\hat b=\frac{q_aq_b}{S^2}.
$$

The raw product has twice as many fractional bits. To return to the original scale, compute

$$
q_{\rm out}=\operatorname{round}(q_aq_b/S),
\qquad \hat c=q_{\rm out}/S.
$$

The intermediate multiplication must use sufficient width. For signed $w$-bit operands, use a $2w$-bit signed raw product; then round and apply the declared overflow policy when narrowing.

For $(8,4)$, $a=1.75$ and $b=-1.25$ give raw product $28(-20)=-560$ with scale $256$. Its real value is -2.1875, exactly representable at scale 16 since $-560/16=-35$.

A less convenient example: $a=1.375$ and $b=0.6875$, codes 22 and 11. Raw product 242 yields $242/256=0.9453125$. Rescaling to 4 fractional bits gives code round$(242/16)=15$, or 0.9375. Absolute multiplication rounding error is 0.0078125.

For negative intermediates, implement signed rounding explicitly. Given integer numerator $n$, positive divisor $d$, let $a=|n|$, $(q,r)=\operatorname{divmod}(a,d)$. Increment $q$ if $2r>d$, or if $2r=d$ and $q$ is odd. Restore the sign afterwards. This implements nearest-even symmetry, unlike blindly adding a positive half-step then using arithmetic right shift. Beware absolute value of the smallest fixed-width signed integer; perform the magnitude calculation in a sufficiently wide or unsigned representation.

### 20.7.4 Division

The quotient of represented values at equal scale is

$$
\frac{q_a/S}{q_b/S}=\frac{q_a}{q_b}.
$$

To return a code of scale $S$,

$$
q_{\rm out}=\operatorname{round}\left(\frac{Sq_a}{q_b}\right),
$$

if $q_b\ne0$. The numerator must be widened before shifting or multiplying by $S$. For $a=1.5$ (code 24) and $b=0.75$ (code 12), output code is $16(24)/12=32$, representing 2.

Fixed-point division may require a divider circuit or software routine. Multiplication by a precomputed reciprocal can be faster in some architectures, at the cost of additional approximation and range requirements. This is an implementation trade-off, not a universal replacement.

### 20.7.5 Multiply–accumulate kernels

For dot product expressed in represented values,

$$
s=\sum_{i=1}^n\frac{q_{a_i}q_{b_i}}{S^2},
$$

one can accumulate raw products at scale $S^2$, then quantize once at the output. Alternatively, rescale every product to $S$ before accumulation; this can discard information at each step.

If $n$ signed products each fit within $2w$ bits, a conservative sufficient signed accumulator width is $2w+\lceil\log_2 n\rceil$, assuming all products are interpreted consistently. To see why, the sum of $n$ signed numbers in $[-2^{2w-1},2^{2w-1}-1]$ lies within that wider range. Tighter bounds are possible when operand limits are known.

For $w=8,f=4,n=16$, raw product scale is $2^8$ and 20 signed bits suffice under the conservative bound. At the final output, rescale once and explicitly define overflow behavior. If the real dot product must exceed the small output-format maximum, a wider accumulator alone cannot solve an output-range problem; the output format must also be selected.

### 20.7.6 Hardware elaboration versus execution

Suppose an RTL design uses fixed fractional width $f=12$ and accumulator width 40.

At **elaboration time**, your Hardcaml or HDL code constructs signals, multiplication logic, sign extension, adders, registers and control paths. Fractional width is a design parameter that determines widths and static wiring. At **runtime**, bit vectors representing input codes flow through that fixed circuit. Changing input codes is not the same as changing the bit widths or creating a new circuit.

A combinational multiply-and-round stage computes outputs from current inputs. A sequential multiply–accumulate engine stores a running sum, using registers updated on clock edges under enable and reset conditions. Pipelining may increase throughput but introduces latency and control alignment.

A reference model should match the exact runtime behavior:

- signed interpretation and intermediate widths;
- rounding, rescaling and saturation;
- reset, valid and enable semantics;
- accumulation order;
- output latency and whether backpressure changes the sequence of accepted inputs.

Comparing an FPGA result only against a floating-point result with a generous tolerance can miss bit-level defects. Use an integer or rational bit-accurate oracle first, then measure approximation against the desired mathematical real result.

---

## 20.8 Precision and quantization for computing systems

### 20.8.1 Range versus resolution in reduced precision

Modern numerical hardware often supports several representations. In addition to IEEE binary16 and binary32, bfloat16 uses 8 exponent bits (bias 127) and 7 fraction bits with an implicit leading one for normals. It shares the normal exponent range of binary32 but has precision 8 binary digits, much less than binary16's 11.

| Format | Normal precision bits | Normal exponent range |
|---|---:|---|
| binary16 | 11 | -14 to 15 |
| bfloat16 | 8 | -126 to 127 |
| binary32 | 24 | -126 to 127 |
| binary64 | 53 | -1022 to 1023 |

Bfloat16's format is useful when wide range is valuable but lower significand precision is acceptable; actual arithmetic, widening rules and subnormal behavior depend on the implementation.

Int8 and int4 quantized values are often associated with scale factors, rather than representing an unscaled mathematical integer. A general affine quantization model is

$$
q=\operatorname{clip}(\operatorname{round}(x/s)+z,q_{\min},q_{\max}),
\qquad \hat x=s(q-z),
$$

with real scale $s>0$ and integer zero-point $z$. Symmetric quantization often uses $z=0$. If clipping does not occur and rounding is nearest, $|x-\hat x|\le s/2$. Clipping error outside the representable interval is not bounded by $s/2$.

### 20.8.2 A quantized dot product

Let real represented inputs be $\hat a_i=s_a(q_{a_i}-z_a)$ and weights $\hat b_i=s_b(q_{b_i}-z_b)$. Their dot product is

$$
\hat a^T\hat b=s_as_b\sum_i(q_{a_i}-z_a)(q_{b_i}-z_b).
$$

Thus the inner reduction can use integer multiply–accumulate with a sufficiently wide accumulator; apply the product of scales afterward. With nonzero zero-points, subtracting them changes operand bounds and may require extra width. Per-channel or block scales may prevent pulling a single scale outside the full sum; handle each group according to its law.

If quantization errors are $\Delta a_i=\hat a_i-a_i$ and $\Delta b_i=\hat b_i-b_i$, the mathematical difference before machine accumulation effects is

$$
\hat a^T\hat b-a^Tb
=a^T\Delta b+\Delta a^Tb+\Delta a^T\Delta b.
$$

Cauchy–Schwarz gives

$$
|\hat a^T\hat b-a^Tb|\le
\|a\|_2\|\Delta b\|_2+
\|\Delta a\|_2\|b\|_2+
\|\Delta a\|_2\|\Delta b\|_2.
$$

A separate accumulation error must be included if the sum is computed with rounded floating-point operations or truncated integer results.

Quantization can reduce storage and memory bandwidth, and supported hardware may execute it faster. But reduced precision is not automatically faster everywhere: packing, conversion, scales, inefficient kernel shapes and hardware availability may dominate. Benchmark on the actual architecture and compare output accuracy on the intended workload.

### 20.8.3 Mixed precision

A mixed-precision algorithm uses different formats at different stages: for instance, low-precision input storage and multiplication, higher-precision accumulation, perhaps a further rounding at output. This may preserve summation accuracy better than low precision at every step.

Do not assume that a machine's "fp16" operation necessarily accumulates in binary16 or binary32. The actual operation specification, hardware support, compiler settings and chosen kernel determine the behavior. Document input, intermediate and output formats separately.

Consider summing the small perturbations on top of a large baseline in a low-precision format. If the accumulator cannot represent the perturbations as increments, they can disappear. Accumulating in a wider format can prevent that loss, though it cannot recover digits already lost in quantized inputs.

---

## 20.9 Floating-point pitfalls and stable reformulation

### 20.9.1 Nonassociativity

The usual real identities are mathematical identities on exact inputs. In floating-point, addition need not be associative because each parenthesized order introduces different intermediate rounding:

$$
\operatorname{fl}(\operatorname{fl}(a+b)+c)
\ne\operatorname{fl}(a+\operatorname{fl}(b+c))
$$

in general. With binary64 and $a=10^{16}$, $b=-10^{16}$ and $c=1$, the first expression is 1 and the second is 0.

Changing execution order via vectorized reductions, threads, SIMD, GPU kernels or compiler reassociation can change the answer. That does not automatically mean any particular order is incorrect; assess it against mathematical accuracy requirements and reproducibility criteria.

### 20.9.2 Absorption and stagnation

Adding a number smaller than half a local spacing to a much larger magnitude can leave the stored value unchanged. In iterative algorithms, an update can stagnate even though the mathematical update is nonzero.

For binary64, $1+2^{-60}$ rounds to 1. A loop that continues until the next estimate differs from the previous one may stop because of finite representation rather than reaching the mathematical target. Track residuals, tolerances and progress; do not infer exact convergence from equality of consecutive floating-point iterates.

### 20.9.3 Catastrophic cancellation

Subtracting nearly equal approximations can expose their earlier errors. Suppose the true values are $a,b$ but the computed values are $a+e_a,b+e_b$. Their exact difference is

$$
(a+e_a)-(b+e_b)=(a-b)+(e_a-e_b).
$$

If $|a-b|$ is tiny compared with $|a|,|b|$, even small absolute input errors can cause large relative error in the difference.

It is often said that "subtraction is inaccurate." That is too imprecise. In radix-two arithmetic under suitable conditions, Sterbenz's lemma says that the difference of two nonnegative floating-point numbers within a factor of two of one another is exactly representable (assuming adequate subnormal support). The danger is not necessarily rounding of the subtraction itself, but the magnification of earlier errors relative to the small answer.

### 20.9.4 Quadratic roots

For $ax^2+bx+c=0$ with $a\ne0$, real roots have

$$
x_\pm=\frac{-b\pm\sqrt{b^2-4ac}}{2a}.
$$

For $a=1,b=-10^8,c=1$, the smaller positive root is approximately $10^{-8}$. The direct subtraction $(10^8-\sqrt{10^{16}-4})/2$ can lose much of the smaller root's accuracy. Use the identity that the product of the roots equals $c/a$.

A stable formulation for many real-root cases is

$$
q=-\frac12\left(b+\operatorname{sign}(b)\sqrt{b^2-4ac}\right),\qquad
x_1=q/a,\quad x_2=c/q,
$$

where $\operatorname{sign}(0)$ for this formula is taken as +1. The sum in $q$ combines same-sign contributions rather than subtracting nearly equal magnitudes. Handle $q=0$ separately (e.g. double zero root), validate the discriminant and scale coefficients when necessary to avoid overflow or underflow. Near repeated roots, the problem itself can be ill-conditioned; a stable formula does not eliminate sensitivity.

For the example, the large root is nearly $10^8$ and the small root is computed using $1/x_1$. The product is now near one, as required by the polynomial coefficients.

### 20.9.5 Avoid subtractive loss in special functions

For $x$ near zero, $e^x-1\approx x$. Direct evaluation may compute a rounded value of $e^x$ equal to one before subtracting, returning zero. Use a dedicated function such as expm1 for $e^x-1$. Similarly log1p computes $\log(1+x)$ accurately near zero.

Probability example: the at-least-one-event probability for $n$ independent Bernoulli trials is

$$
p_{\rm any}=1-(1-p)^n
=-\operatorname{expm1}\big(n\operatorname{log1p}(-p)\big)
$$

for $0\le p<1$, with $p=1$ handled appropriately and $n=0$ giving zero. At $p=10^{-18},n=100$ the target probability is close to $10^{-16}$. Computing it directly in binary64 may produce zero.

Another common reformulation uses

$$
\sqrt{1+x}-1=\frac{x}{\sqrt{1+x}+1}
$$

for $x\ge-1$. The right expression avoids subtracting nearly equal square roots. It derives from multiplication by the conjugate expression, not from a different mathematical function.

### 20.9.6 Overflow in intermediate values

Consider $\sqrt{x^2+y^2}$ for $x=y=10^{200}$. The mathematical result is about $1.4142\times10^{200}$ and fits in binary64, but computing squares may overflow before the square root.

Let $m=\max(|x|,|y|)$. If $m>0$,

$$
\sqrt{x^2+y^2}=m\sqrt{(x/m)^2+(y/m)^2}.
$$

The scaled magnitudes are at most one, avoiding intermediate overflow in the squares. Handle $m=0$ to return zero; special values need explicit treatment. A library hypot function is designed for accurate norm evaluation across varying magnitudes. For higher-dimensional norms, use a stable scaled sum-of-squares algorithm rather than direct squaring when inputs can span a large range.

Rescaling is often a powerful tool, but it cannot make an actually unrepresentable true result fit the output format. The goal is to avoid unnecessary intermediate failures.

---

## 20.10 Summation and dot products

### 20.10.1 Error in sequential summation

Let $s=\sum_{i=1}^n x_i$ for represented $x_i$. Sequential summation computes $\hat s=\operatorname{fl}(\cdots\operatorname{fl}(x_1+x_2)+\cdots+x_n)$. Using the standard model, each input is multiplied by a product of at most $n-1$ rounding factors (or fewer depending on when it enters the accumulator). Under the assumptions of Section 20.6,

$$
\boxed{|\hat s-s|\le\gamma_{n-1}\sum_i|x_i|.}
$$

For $s\ne0$ the relative bound is

$$
\frac{|\hat s-s|}{|s|}
\le\gamma_{n-1}\frac{\sum_i|x_i|}{|\sum_i x_i|}.
$$

The ratio measures sensitivity of summation to perturbations of terms. It is one for nonnegative data with nonzero sum, but can be huge if large positive and negative terms cancel. An absolute bound remains meaningful when the true sum is zero; a relative bound does not.

This is a conservative worst-case estimate. A particular order, data distribution or algorithm may produce much smaller errors.

### 20.10.2 Pairwise reduction

Sum independent pairs, then their pairwise sums. For $n=2^k$, the structure has depth $k$. Each term passes through at most $k$ rounded additions, giving a similar bound with $\gamma_k$. For arbitrary $n$, balanced pairwise structure has depth at most $\lceil\log_2n\rceil$.

~~~text
a   b   c   d   e   f   g   h
 \ /     \ /     \ /     \ /
  s1      s2      s3      s4
    \    /          \    /
       t1              t2
           \          /
               total
~~~

Total additions remain $n-1$. A tree exposes parallelism and reduces the worst-case depth of rounded addition. Different tree shapes can generate different numerical answers. Parallelism and numerical stability are therefore connected through reduction order.

### 20.10.3 Compensated summation

Kahan-style summation maintains a correction for low-order bits lost when adding a term. A common form is:

~~~text
s = 0
c = 0
for x:
    y = x - c
    t = s + y
    c = (t - s) - y
    s = t
return s
~~~

The correction tracks the discrepancy introduced by the last addition and subtracts it from the next term. It often greatly improves summation of small contributions to a large magnitude. It is not exact for arbitrary order and input. For instance, the sequence $10^{16},1,-10^{16}$ can still cause trouble for the classic Kahan form. Neumaier's variant handles the case where the next term is larger in magnitude than the current accumulated value.

A compiler's algebraic reassociation may simplify a correction expression to zero under an assumption of exact real identities, breaking the intended algorithm. Use suitable floating-point compilation semantics and verify the implementation.

### 20.10.4 Fused multiply-add (FMA)

An FMA computes

$$
\operatorname{fma}(a,b,c)=\operatorname{fl}(ab+c)
$$

with a single rounding of the exact product-plus-add result. Separate operations round the product first and then the sum. This can be both faster and more accurate when supported. It also means the fused and unfused variants can legitimately return different bit patterns.

Example in binary64: set $a=1+2^{-27}$, $b=1-2^{-27}$ and $c=-1$. Exact $ab+c=-2^{-54}$. The separately rounded product is one, so adding -1 gives zero. A correctly rounded FMA produces $-2^{-54}$.

For dot products, using an FMA for each accumulation step removes intermediate product rounding within that step, though input representation and previous accumulator errors remain. A hardware pipeline may implement fused operations or separate units; compare with the appropriate reference.

### 20.10.5 Dot-product error

A dot product is $\sum_i a_i b_i$. An error analysis can apply the product and summation models to derive a bound of the form

$$
|\operatorname{fl}(a^Tb)-a^Tb|\le\gamma_n\sum_i|a_i b_i|
$$

for standard sequential multiplication and summation under usual normal-range assumptions (each term experiences at most $n$ rounding factors; for an FMA chain this is also a useful conservative bound). Again, relative error depends on cancellation in the true dot product.

If $a^Tb$ is near zero because the vectors are nearly orthogonal, its absolute error may be small while relative error is large. This matters when testing orthogonality, checking convergence of gradients, or comparing alternative actions with nearly tied scores.

---

## 20.11 Error categories and diagnostics

Before measuring an error, identify its source. A numerical result can differ from a real observation for many reasons.

| Error type | Example |
|---|---|
| Model discrepancy | Treating variable service rate as constant |
| Input / measurement uncertainty | Noisy queue or temperature observation |
| Parameter estimation error | Fitting thermal conductance using limited data |
| Discretization / truncation | Approximating a derivative by a finite difference |
| Iterative solution error | Stopping a solver before the mathematical solution |
| Representation / rounding | Storing decimal 0.1 as binary64 |
| Implementation defect | Incorrect sign extension, indexing or branch logic |
| Statistical simulation error | Estimating an expectation from finitely many random draws |

A floating-point proof about a solver addresses only part of this table. A precise answer to an inadequate model is still inadequate for the intended decision.

### 20.11.1 Absolute and relative error

For exact target $x$ and approximation $\hat x$, define absolute error

$$
e_{\rm abs}=|\hat x-x|.
$$

When $x\ne0$, relative error is

$$
e_{\rm rel}=\frac{|\hat x-x|}{|x|}.
$$

For vector and matrix quantities, choose a norm suited to the problem. A relative error of $10^{-4}$ in a large quantity may be unacceptable if a small component controls feasibility. Consider componentwise tests or a physically meaningful weighted norm.

If $x=0$, relative error is undefined. Near zero, a very small absolute error can produce enormous relative error. Absolute and relative tolerances serve different purposes.

### 20.11.2 Truncation versus rounding

Consider approximating $f'(x)$ using a forward finite difference,

$$
D_h f(x)=\frac{f(x+h)-f(x)}h.
$$

If $f$ is twice differentiable near $x$, Taylor expansion gives $D_h f(x)=f'(x)+\frac h2f''(x)+o(h)$. This is truncation error from approximating a limit by finite $h$.

When using finite arithmetic, function values and the subtraction contain rounding errors. If the computed $f(x+h)$ and $f(x)$ each have absolute error bounded approximately by a constant times $u$ at the relevant scale, division by $h$ amplifies the error. A heuristic total bound is

$$
E(h)\lesssim C_1h+C_2u/h
$$

for positive constants depending on the function and arithmetic. The first term decreases with $h$, while the second increases for small $h$.

Minimize the model: $C_1-C_2u/h^2=0$ gives $h\sim\sqrt{C_2u/C_1}$. For central differences, truncation typically behaves like $O(h^2)$ with sufficient smoothness, giving an optimal scale roughly $u^{1/3}$ when the rounding term behaves like $u/h$.

This argument is a model, not a universal formula for choosing steps; scales, exact representability of $x+h$, function evaluation accuracy, nonsmoothness and noise alter the constants and regimes.

### 20.11.3 Convergence studies

Suppose an approximation has error $E_h\approx Ch^p$ in the asymptotic region. Compare errors at $h$ and $h/2$:

$$
\frac{E_h}{E_{h/2}}\approx 2^p,\qquad
p_{\rm obs}=\log_2(E_h/E_{h/2}).
$$

Repeat refinements over several scales. On a sufficiently fine grid, roundoff, solver tolerances or noisy reference data can dominate, causing convergence to plateau or reverse. Never infer an asymptotic order from one ratio alone.

For ODE experiments (Chapter 16), hold the final physical time fixed and change the step size, not the number of steps alone. For meshes, compare quantities at compatible spatial locations. For stochastic experiments, distinguish numerical discretization error from finite-sample uncertainty; common random numbers can help isolate the numerical difference.

---
## 20.12 Conditioning: sensitivity of the mathematical problem

A problem can be difficult even for an ideal algorithm because small input errors cause large output changes. Conditioning describes that intrinsic sensitivity. Stability describes how well an algorithm realizes the problem under computational perturbations. They are related but not interchangeable.

### 20.12.1 Scalar condition number

For a differentiable scalar function $y=f(x)$, a small perturbation $\Delta x$ leads to

$$
f(x+\Delta x)-f(x)\approx f'(x)\Delta x.
$$

The local absolute condition number is $|f'(x)|$. For $x\ne0$ and $f(x)\ne0$, define the relative condition number

$$
\boxed{\kappa_f(x)=\left|\frac{xf'(x)}{f(x)}\right|.}
$$

It approximates the amplification factor between relative input and relative output perturbations:

$$
\frac{|\Delta f|}{|f(x)|}\approx\kappa_f(x)\frac{|\Delta x|}{|x|}.
$$

For $f(x)=\sqrt x$ on $x>0$, $\kappa_f(x)=1/2$. Computing a root is relatively well-conditioned. For $f(x)=1/(x-1)$ with $x=1.0001$, the relative condition number is $|x/(x-1)|=10001$. Input relative error $10^{-8}$ can lead to output relative error of order $10^{-4}$ near that point.

Conditioning depends on what quantities are perturbed. If instead the independent input is $z=x-1$, computing $1/z$ has relative condition number one. This does not remove uncertainty in forming $z$ from uncertain $x$; changing the parametrization changes the perturbation model.

### 20.12.2 Cancellation as sensitivity

For $f(a,b)=a-b$, perturbations $\Delta a,\Delta b$ produce exactly $\Delta a-\Delta b$. If $|\Delta a|\le\epsilon|a|$ and $|\Delta b|\le\epsilon|b|$,

$$
\frac{|(\Delta a-\Delta b)|}{|a-b|}
\le\epsilon\frac{|a|+|b|}{|a-b|}.
$$

When $a$ and $b$ are close, the relative condition factor is large. No algorithm applied only to uncertain $a,b$ can generally reconstruct missing digits of their difference. However, if $a$ and $b$ arise jointly from an original better-conditioned expression, a reformulation may avoid separate approximate computation of those quantities.

Thus the quadratic example is not evidence that small roots are always intrinsically ill-conditioned. The cancellation occurs in the chosen formula, and the product relation can produce a much more reliable result for the same input coefficients.

### 20.12.3 Matrix condition numbers

For a nonsingular $n\times n$ matrix $A$, define

$$
\boxed{\kappa(A)=\|A\|\|A^{-1}\|}
$$

in a consistent induced norm. For the Euclidean norm, singular values give

$$
\kappa_2(A)=\frac{\sigma_{\max}(A)}{\sigma_{\min}(A)}
$$

with $\sigma_{\min}>0$. Singular matrices have infinite condition number in the inversion problem. The condition number is at least one by submultiplicativity and $\|I\|=1$.

For a diagonal matrix $\operatorname{diag}(1,10^{-6})$, its Euclidean condition number is $10^6$. A perturbation aligned with the weakly represented direction can be amplified by a factor of a million relative to the most strongly represented direction.

For the linear system $Ax=b$, with fixed invertible $A$, perturb only $b$ to $b+\Delta b$. Then $\Delta x=A^{-1}\Delta b$, and

$$
\frac{\|\Delta x\|}{\|x\|}
\le\kappa(A)\frac{\|\Delta b\|}{\|b\|}
$$

for $b\ne0$. The bound uses $\|b\|\le\|A\|\|x\|$; it is a worst-case bound, not a claim that every perturbation experiences that magnitude.

If both matrix and right-hand side are perturbed, define relative perturbations $\eta_A=\|\Delta A\|/\|A\|$ and $\eta_b=\|\Delta b\|/\|b\|$. Under $\kappa(A)\eta_A<1$, an analogous bound is

$$
\frac{\|\Delta x\|}{\|x\|}
\le \frac{\kappa(A)(\eta_A+\eta_b)}{1-\kappa(A)\eta_A}.
$$

To derive it, subtract $(A+\Delta A)(x+\Delta x)=b+\Delta b$ and $Ax=b$, giving $\Delta x=A^{-1}(\Delta b-\Delta A x-\Delta A\Delta x)$. Take norms, divide by $\|x\|$, and move the last term to the left. Small perturbations relative to the condition number are essential.

### 20.12.4 Worked ill-conditioned system

Take

$$
A=\begin{bmatrix}1&1\\1&1+\epsilon\end{bmatrix},\quad
b=\begin{bmatrix}2\\2+\epsilon\end{bmatrix},\quad\epsilon=10^{-6}.
$$

The solution is $(1,1)^T$. Change only the second right-hand side component by $10^{-7}$. Subtract the first equation from the second:

$$
\epsilon x_2=\epsilon+10^{-7}\Rightarrow x_2=1.1,\quad x_1=0.9.
$$

A change of roughly five parts in a hundred million in one component of $b$ leads to a 10% change in both solution components. The two equations nearly duplicate one another; their difference carries the information that distinguishes the variables. That information is weak.

For the infinity norm,

$$
\kappa_\infty(A)=\frac{(2+\epsilon)^2}{\epsilon}\approx4\times10^6.
$$

The inverse formula gives row sums $(2+\epsilon)/\epsilon$ and $2/\epsilon$, verifying the result. A stable solver may return an accurate solution to the given perturbed input but cannot guarantee recovery of an unknown underlying physical solution when measurements are insufficiently precise.

### 20.12.5 Scaling and preconditioning

Rescaling variables or equations can improve numerical behavior when magnitudes differ greatly. In linear algebra, a preconditioner transforms the system so an iterative method converges more efficiently or solves a better-scaled algebraic problem. Such transformations must be analyzed in the intended norms and perturbation model.

For example, a diagonal system with a coefficient measured in joules and another in gigajoules can become poorly scaled merely due to units. Scaling may remove that artificial disparity. But genuine near-linear dependence cannot be repaired by pretending the data are more informative. Regularization or changes to the model can stabilize inference, at the cost of introducing a different objective or estimand. State that change.

---

## 20.13 Forward error, backward error and residual

### 20.13.1 Forward error

If the exact mathematical solution of the given represented input is $x$, and the numerical algorithm returns $\hat x$, forward error is $\|\hat x-x\|$, or relative error when the norm of $x$ is nonzero. Usually the exact solution is unknown, so direct forward error is unavailable to the algorithm itself.

A high-precision or exact reference can approximate it for a verification problem. But even arbitrary-precision arithmetic requires sufficient precision and a valid reference method; merely choosing a large bit count does not establish correctness.

### 20.13.2 Residual

For a linear system, the residual of a computed approximation is

$$
r=b-A\hat x.
$$

If $\hat x=x$, then $r=0$. Conversely for an exactly invertible system and exact residual arithmetic, $r=0$ implies equality. A small nonzero residual does not by itself imply a small forward error, since

$$
x-\hat x=A^{-1}r.
$$

An ill-conditioned matrix can amplify a tiny residual into a substantial solution error. Relative scaling matters: a residual of $10^{-6}$ may be large for a tiny system and small for a system of millions of units.

Consider the previous nearly dependent system with exact input $b$. The approximation $\hat x=(0.9,1.1)^T$ has residual $(0,-10^{-7})^T$ but a solution error of $(0.1,-0.1)^T$. The residual is small because the equations weakly distinguish those states.

### 20.13.3 Backward error

Instead of asking how close $\hat x$ is to the correct answer, ask how much we would have to perturb the input to make $\hat x$ an exact answer.

For the system $Ax=b$, holding $A$ fixed, $\hat x$ exactly solves $A\hat x=b-r$. Therefore relative right-hand-side backward error is $\|r\|/\|b\|$ for $b\ne0$. When perturbations to both $A,b$ are allowed, a standard normwise scaled measure is

$$
\eta=\frac{\|b-A\hat x\|}{\|A\|\|\hat x\|+\|b\|},
$$

provided the denominator is positive. This quantity is a useful normalized residual, interpreted under a corresponding normwise perturbation model. Its precise characterization as an optimal backward error depends on the chosen norms and permitted perturbations.

An algorithm is backward stable in a suitable model if its result is the exact answer for inputs close to the specified inputs, with perturbations of the scale expected from rounding. Combining this property with conditioning yields forward-error estimates. In rough terms, a well-conditioned problem solved backward-stably has small forward error. An ill-conditioned problem may not.

### 20.13.4 Practical diagnostics

For each solver result consider recording:

| Diagnostic | Question answered |
|---|---|
| Residual norm | Does the result approximately satisfy the equations? |
| Relative scaled residual | Is the residual small relative to problem scale? |
| Condition estimate | Could the equations amplify perturbations? |
| Constraint violations | Does the result meet all modeled feasibility rules? |
| Iteration history | Is the algorithm progressing or stagnating? |
| Reference error (if available) | How close is the result to an independent oracle? |

A residual computed in the same low precision as the solver may itself be inaccurate, especially if cancellation occurs. Sometimes compute residuals in higher precision or via independent evaluation. Never claim a small displayed residual proves exact satisfaction of the modeled equations.

---

## 20.14 Numerical stability and algorithm choice

A mathematically convergent scheme can be unstable when evaluated with perturbations. A numerically stable scheme is not necessarily efficient, and an efficient scheme is not necessarily accurate for the chosen model. Analyze all three.

### 20.14.1 First example: fixed-point iteration

For $x_{k+1}=g(x_k)$ with fixed point $x^*$, consider perturbed computation

$$
\hat x_{k+1}=g(\hat x_k)+d_k,
$$

where $d_k$ represents numerical or model perturbation. If $g$ is Lipschitz with constant $0\le q<1$ on a region containing both sequences, and $|d_k|\le D$, then

$$
|\hat x_{k+1}-x_{k+1}|\le q|\hat x_k-x_k|+D.
$$

Repeated application gives

$$
|\hat x_k-x_k|\le q^k|\hat x_0-x_0|+
D\frac{1-q^k}{1-q}.
$$

Perturbations do not grow without bound under these assumptions. They can leave an error floor of order $D/(1-q)$. If $q$ is near one, even small recurring perturbations may be amplified by the geometric sum.

For $g(x)=0.9x+1$, fixed point is 10. With per-step absolute error at most $10^{-6}$ and same initial state, deviation from the exact trajectory is bounded by $10^{-5}$. For $g(x)=1.1x+1$, the fixed point exists but is repelling. A tiny deviation can grow.

This connects Chapter 17's discrete dynamical stability to algorithmic error propagation, while keeping the exact system and the arithmetic perturbations distinct.

### 20.14.2 Second example: Gaussian elimination

For

$$
\begin{bmatrix}\epsilon&1\\1&1\end{bmatrix}
\begin{bmatrix}x_1\\x_2\end{bmatrix}
=
\begin{bmatrix}1+\epsilon\\2\end{bmatrix},\quad \epsilon>0 \text{ small},
$$

the exact solution is $(1,1)^T$ and the matrix approaches a nonsingular matrix as $\epsilon\to0$. Yet naive elimination without pivoting begins by dividing by $\epsilon$, producing a very large multiplier. Intermediates become unnecessarily large, and back substitution can suffer cancellation.

Partial pivoting swaps the two rows, using the coefficient 1 instead of $\epsilon$ as the first pivot. The multiplier becomes $\epsilon$, avoiding the previous growth. Standard Gaussian elimination with partial pivoting is robust for many practical matrices, but error bounds depend on growth factors; it is not an unconditional promise of tiny forward error.

Compare this with the ill-conditioned system in Section 20.12. Here the problem is well-conditioned near zero but a poor algorithm creates avoidable trouble. In the earlier system, the problem itself is sensitive. These require different explanations and remedies.

### 20.14.3 Avoid explicit inverses for solving

Mathematically $x=A^{-1}b$ when $A$ is nonsingular. Computationally, solve $Ax=b$ using an appropriate factorization or iterative method rather than explicitly forming the inverse just to multiply by $b$. For a general dense system, elimination with pivoting and triangular solves uses the relevant structure. Forming an entire inverse adds work and roundoff operations; repeated right-hand sides can reuse a factorization.

When solving a least-squares problem, normal equations $A^TAx=A^Tb$ square the 2-norm condition number if $A$ has full column rank: $\kappa_2(A^TA)=\kappa_2(A)^2$. This follows from eigenvalues of $A^TA$ being squares of singular values of $A$. QR or SVD methods can be preferable when numerical sensitivity matters. Method selection also depends on problem dimension, sparsity, structure and cost; Volume VI develops it.

### 20.14.4 Convergence, consistency and stability in time discretization

The exact scalar ODE $\dot x=-100x$ decays. Explicit Euler has multiplier $1-100h$ and becomes explosive in magnitude for $h>0.02$ even though the continuous system is stable. This is stability of the **discretization**, not just rounding error.

Backward Euler for the same equation has multiplier $1/(1+100h)$, which is below one in magnitude for all positive $h$. But at a large step it may approximate decay inaccurately. Stability and accuracy are separate conditions.

A convergence result typically connects consistency of a method with appropriate stability and regularity of the problem. The precise theorem depends on the class of numerical methods. The analysis of numerical integration in Chapter 16 established this distinction with exact-solution comparisons.

---

## 20.15 Stable probability and optimization computations

### 20.15.1 Log-sum-exp and softmax

In probabilistic models and neural networks, exponentials can exceed the format range. The softmax probabilities of logits $\ell_1,\ldots,\ell_n$ are

$$
p_i=\frac{e^{\ell_i}}{\sum_j e^{\ell_j}}.
$$

Adding or subtracting a common constant from every logit leaves the probabilities unchanged. Let $m=\max_j\ell_j$. Compute

$$
p_i=\frac{e^{\ell_i-m}}{\sum_j e^{\ell_j-m}},\qquad
\log\sum_j e^{\ell_j}=m+\log\sum_j e^{\ell_j-m}.
$$

For finite logits, each shifted exponent is nonpositive and at least one is zero. This avoids overflow of the exponentials and assures a positive denominator. Very small probabilities may still underflow. Inputs containing NaNs, all negative infinities, or positive infinities require deliberate API semantics, not accidental propagation or undefined normalization.

For logits $(1000,1001,1002)$, the unshifted exponentials overflow in typical binary64 arithmetic; the shifted exponentials are approximately $(0.135335,0.367879,1)$. Normalization gives probabilities $(0.090031,0.244728,0.665241)$.

### 20.15.2 Stable online moments

Chapter 19 introduced Welford's mean/variance update. The formula $\operatorname{Var}(X)=E[X^2]-(E[X])^2$ is mathematically sound, yet evaluating the difference of two large computed raw moments can be unreliable when variation is tiny compared to the mean.

For observations $10^{12}-1,10^{12},10^{12}+1$, the centered squared deviations are small; summing squares of the raw values and subtracting the squared mean loses many relevant digits.

A streaming accumulator with count $n$, mean $m$ and sum of centered squared deviations $M_2$ can update

$$
\delta=x-m,\quad m'=m+\delta/(n+1),\quad
M_2'=M_2+\delta(x-m').
$$

The sample variance is $M_2'/(n)$ after adding one observation (for total count $n+1\ge2$). This approach reduces large cancellation; it remains susceptible to finite precision and very large counts or nonfinite observations. Use exact or independently centered references for tests.

To merge two summary states $(n_a,m_a,M_{2,a})$ and $(n_b,m_b,M_{2,b})$, let $n=n_a+n_b$ and $d=m_b-m_a$. For nonempty groups,

$$
m=m_a+d\frac{n_b}{n},\qquad
M_2=M_{2,a}+M_{2,b}+d^2\frac{n_an_b}{n}.
$$

The cross term is the between-group sum of squares, analogous to the total variance decomposition. This supports parallel reduction without storing all observations. Floating-point merge order can still alter the last bits.

### 20.15.3 Optimization and near-tied actions

Suppose a policy selects the feasible action maximizing expected score $J(a)$. The computed scores obey $|\hat J(a)-J(a)|\le\epsilon$ for every candidate. If the true gap between the best and second-best action is more than $2\epsilon$, the computed maximizer must equal the true one (assuming the same feasible set and deterministic tie rules).

Proof: let $a^*$ be the true best. For every other $a$,

$$
\hat J(a^*)-\hat J(a)\ge J(a^*)-J(a)-2\epsilon>0.
$$

If the gap is at most $2\epsilon$, the ranking is not certified. It may still be correct, but a small arithmetic difference could reverse it.

For scores $10.0000$ and $9.9999$ with per-score uncertainty up to $0.0001$, the gap is 0.0001 and cannot be certified by that bound. If switching policies is costly, near ties motivate explicit indifference handling rather than letting floating-point noise trigger arbitrary changes. A practical design needs cost-aware policy logic and validated error estimates, not just arbitrary tolerances.

Feasibility must also be robustly checked. If computed constraint usage $\hat g(a)$ has error at most $\eta$ and the mathematical requirement is $g(a)\le C$, checking $\hat g(a)+\eta\le C$ conservatively certifies feasibility. The band near $C$ can be treated according to a stated policy rather than quietly rounding away possible violations.

---

## 20.16 Mathematical testing and invariants

### 20.16.1 Three kinds of correctness

**Implementation verification:** Does the program implement the intended mathematical algorithm and arithmetic semantics?

**Numerical verification:** Does the computed approximation satisfy accuracy, stability and convergence requirements for the intended problem class?

**Model validation:** Does the problem represent the real system adequately for the intended purpose?

A unit test can verify implementation; an exact solution and refinement study can provide numerical evidence; independent measurements are needed for validation. None of these is a replacement for the others.

### 20.16.2 Exact test oracles

Use known mathematical values for small test cases:

- exact integer or Fraction arithmetic for finite counts and rational probabilities;
- closed-form solutions (e.g. scalar linear ODE, simple geometric sequences);
- matrix products computed with small integer entries and independently checked;
- reference values using higher precision when an exact rational representation is unavailable;
- known boundary cases, zero state, identity operators, degeneracies, all-negative inputs, minimum signed integer, maximum exponent, subnormal values.

Test assumptions as well as outputs. A distribution with negative probability mass is invalid even if its masses sum to one. A matrix may be square but singular. A fixed-point divider must detect zero denominators. A function outside its mathematical domain should not silently invent a value.

### 20.16.3 Property-based and metamorphic tests

Many mathematical properties can be tested across generated inputs.

| Object | Invariant or relation |
|---|---|
| Probability mass function | Nonnegative masses; total mass approximately or exactly one |
| CDF | Nondecreasing; values in $[0,1]$; declared boundary conventions |
| Covariance matrix | Symmetric; all tested quadratic forms nonnegative within error allowance |
| Matrix multiplication | $AI=A$ for compatible identity; associative mathematically up to roundoff |
| LU factorization | Reconstruction $PA\approx LU$ following the chosen permutation convention |
| ODE solution | Exact initial data, expected convergence order, conservation or dissipation when appropriate |
| Exact transition | $e^{A(t+s)}\approx e^{At}e^{As}$ |
| Fixed-point multiply | Output matches a bit-accurate integer reference |
| Graph traversal | Every returned path uses existing edges, total path cost matches the reported distance |
| Optimization preview | Candidate is feasible, objective matches independent evaluation |

A metamorphic test modifies inputs while predicting a relationship between outputs, even if the exact answer is not known. For example, softmax must be unchanged by adding a common constant to logits within representable input accuracy. Multiplying a right-hand side by a scalar in a linear system scales the exact solution by the same scalar. A normalized density must transform under a unit conversion with the correct Jacobian.

Random tests expand coverage but do not prove a property for every valid input. Small finite input spaces can sometimes be exhaustively tested. Mathematical proofs of invariants and error bounds complement empirical tests.

### 20.16.4 Tolerance design

A common scalar criterion is

$$
|\hat x-x|\le a_{\rm tol}+r_{\rm tol}|x|,
$$

where $x$ is the reference and both tolerances are nonnegative. Another symmetric convention uses the maximum magnitude of the two operands, and some tools take a maximum rather than a sum. Specify the chosen convention instead of assuming all is-close APIs use identical semantics.

Absolute tolerance protects near zero; relative tolerance adapts to scale. For an expected value zero, choose an absolute tolerance based on the problem. Do not multiply every tolerance by an arbitrary large factor just to make failing tests pass.

ULP-based checks may be useful for elementary functions in a specified format. For long algorithms, a fixed small ULP allowance can be inadequate near zero or for ill-conditioned problems. Use forward bounds, residuals and conditioning according to the target guarantee.

Check nonfinite values separately: $+\infty$ can be a legitimate expected value in a certain model, but NaN typically signals that an ordinary real comparison is not meaningful. A tolerance test should specify expected behavior for both.

### 20.16.5 A test ladder

1. Unit-test individual arithmetic and conversions.
2. Test exact small mathematical examples including edge cases.
3. Test mathematical invariants across varied valid inputs.
4. Compare against independent or higher-precision reference implementations.
5. Perform scaling and refinement experiments, including ill-conditioned cases.
6. Test integrated models at regime boundaries and extreme plausible inputs.
7. Benchmark with correctness checks enabled or separately documented.
8. Validate the modeled behavior against held-out real measurements if a real-world claim is made.

The test ladder does not end after one successful example. A kernel that works for a tiny matrix with positive entries can fail for a signed, poorly scaled or differently shaped matrix.

---

## 20.17 Reproducible computational experiments

A numerical experiment is part of a mathematical argument only when its assumptions, procedure and limitations are visible.

### 20.17.1 Record enough information to reconstruct the calculation

A useful run manifest includes:

- mathematical model and equations; units and parameter values;
- source code revision, input files or their content hashes;
- random generator and seed, sample sizes and experimental unit;
- numeric format, rounding/overflow semantics, libraries and versions;
- solver, convergence criteria, tolerances, step size or mesh;
- execution hardware, thread count, compiler flags, kernel choice and reduction order where relevant;
- output metrics, failure flags, reference error and timing protocol.

A seed alone is insufficient. Different random-number generators, parallel scheduling, library implementations and preprocessing can alter the sequences or computations.

### 20.17.2 Reproducibility versus determinism

**Repeatability** refers to obtaining compatible results under the same specified environment and procedure. **Reproducibility** aims at an independently repeatable conclusion under adequately documented conditions. They need not require bitwise equality across all platforms. For example, floating-point reductions may change low bits under parallel execution; chaotic simulations may produce divergent trajectories despite acceptable local error; stochastic experiments need distributional checks.

If bitwise repeatability is a requirement, record and constrain reduction order, deterministic algorithms, floating-point modes, library versions and hardware settings. Otherwise specify meaningful numerical or statistical acceptance criteria and describe expected sources of variation.

### 20.17.3 Accuracy and performance together

A fast kernel that returns inaccurate or infeasible decisions is not a useful optimization. When benchmarking two implementations, compare them at similar required accuracy, actual output representation, workload size and behavior at boundaries. Measure latency distributions and resource consumption, not only a single throughput number.

A well-formed benchmark separates setup, compilation, warm-up, input transfers, synchronization and steady-state kernel execution where appropriate. For an asynchronous GPU execution path, timing only enqueue may report launch latency rather than completion. For FPGA designs, distinguish cycle count, clock frequency, latency, throughput and resource use.

Do not extrapolate timings from a small CPU teaching lab to a GPU or FPGA accelerator. The math defines what must be computed; the architecture determines the implementation cost.

---

## 20.18 Computational laboratory

The following five standalone Python experiments use only the standard library. They verify the chapter's numerical statements using finite or analytical reference cases. They are teaching implementations, not production numerical libraries.

### Lab 1 — Integer semantics and IEEE encoding

~~~python
import math
import struct
from fractions import Fraction

def decode_signed(raw, bits):
    if bits <= 0 or not 0 <= raw < 1 << bits:
        raise ValueError("invalid bit vector")
    return raw-(1<<bits) if raw & (1<<(bits-1)) else raw

def signed_add(a,b,bits,mode):
    lo,hi=-(1<<(bits-1)),(1<<(bits-1))-1
    if not (lo<=a<=hi and lo<=b<=hi):
        raise ValueError("invalid operand")
    s=a+b
    if mode=="checked":
        if not lo<=s<=hi:
            raise OverflowError("sum outside range")
        return s
    if mode=="wrap":
        return decode_signed(s & ((1<<bits)-1),bits)
    if mode=="saturate":
        return min(hi,max(lo,s))
    raise ValueError("unknown mode")

assert signed_add(120,20,8,"wrap")==-116
assert signed_add(120,20,8,"saturate")==127
try:
    signed_add(120,20,8,"checked")
except OverflowError:
    pass
else:
    raise AssertionError("expected overflow")

raw=int.from_bytes(struct.pack(">f",-6.5),"big")
assert raw==0xC0D00000
s,e,f=(raw>>31)&1,(raw>>23)&255,raw&((1<<23)-1)
assert (-1)**s*(1+f/2**23)*2**(e-127)==-6.5

assert struct.unpack(">f",(1).to_bytes(4,"big"))[0]==2.0**-149
assert struct.unpack(">f",(0x7F800000).to_bytes(4,"big"))[0]==math.inf
assert math.isnan(struct.unpack(">f",(0x7FC00000).to_bytes(4,"big"))[0])

assert Fraction("0.1")==Fraction(1,10)
assert Fraction(0.1)!=Fraction(1,10)
assert float(2**53+1)==float(2**53)
print("binary32 -6.5:",hex(raw),"sign/exponent/fraction:",s,e,f)
print("stored 0.1:",Fraction(0.1))
print("successor gap at 1:",math.nextafter(1.,math.inf)-1.)
~~~

The byte packing explicitly uses big-endian serialization only to read the word conveniently. This does not assert that the host stores floating-point words in that byte order.

### Lab 2 — Bit-accurate signed fixed point

Implement a signed format with nearest-even rescaling and explicit saturation. Exhaustively check four-bit operand pairs and use selected eight-bit examples.

~~~python
from fractions import Fraction as F

def round_ratio_even(n,d):
    if d<=0:
        raise ValueError("positive divisor required")
    q,r=divmod(abs(n),d)
    if 2*r>d or (2*r==d and q%2==1):
        q+=1
    return -q if n<0 else q

def narrow(n,w):
    return min((1<<(w-1))-1,max(-(1<<(w-1)),n))

def multiply(a,b,w,f):
    lo,hi=-(1<<(w-1)),(1<<(w-1))-1
    if not (lo<=a<=hi and lo<=b<=hi):
        raise ValueError("operands outside word range")
    return narrow(round_ratio_even(a*b,1<<f),w)

# Verify against independent exact rational rounding.
for f in range(4):
    for a in range(-8,8):
        for b in range(-8,8):
            expected=narrow(round(F(a*b,1<<f)),4)
            assert multiply(a,b,4,f)==expected

assert multiply(28,-20,8,4)==-35
assert multiply(22,11,8,4)==15
assert round_ratio_even(-3,2)==-2
assert round_ratio_even(-5,2)==-2

# Raw accumulation followed by a single rescale keeps sub-step products.
a=b=[1]*16            # represented values 1/16
per_product=sum(multiply(x,y,8,4) for x,y in zip(a,b))
raw=sum(x*y for x,y in zip(a,b))
once=narrow(round_ratio_even(raw,16),8)
assert per_product==0 and once==1
print("1024 exhaustive operand/format checks passed")
print("per-product rounding vs wide accumulation:", per_product/16, once/16)
~~~

Both individual inputs have value 1/16; each product is 1/256 and rounds to zero in the output format. Sixteen raw products sum to 1/16, which survives a single final rescale. This is a useful test case for a future RTL multiply–accumulate engine.

### Lab 3 — Stable reformulations and cancellation

~~~python
import math
from fractions import Fraction

b=-1e8
disc=math.sqrt(b*b-4)
direct=(-b-disc)/2
q=-.5*(b+math.copysign(disc,b))
stable=1/q
target=1e-8
assert abs(stable-target)<1e-22
assert abs(direct-target)>1e-10
print("small root naive/stable:",direct,stable)

x=1e-18
assert math.exp(x)-1==0
assert math.expm1(x)>0
print("exponential difference:",math.expm1(x))

a=[1e16,1,-1e16]
def sequential(xs):
    s=0.
    for x in xs:
        s+=x
    return s

def neumaier(xs):
    s=c=0.
    for x in xs:
        t=s+x
        if abs(s)>=abs(x):
            c+=(s-t)+x
        else:
            c+=(x-t)+s
        s=t
    return s+c

assert sequential(a)==0
assert neumaier(a)==1
assert math.fsum(a)==1
assert sum(map(Fraction,a))==1

assert math.isinf(1e200*1e200)
assert math.isfinite(math.hypot(1e200,1e200))
print("sequential/compensated:",sequential(a),neumaier(a))
print("scaled norm:",math.hypot(1e200,1e200))
~~~

The exact small root is not precisely $10^{-8}$, but the difference is of order $10^{-24}$ for this example; the test uses a tolerance suitable for that reference approximation. A general root solver needs wider-domain cases and residual checks.

### Lab 4 — Conditioning and finite-difference error

~~~python
import math
from fractions import Fraction as F

e=F(1,10**6)
b0=(F(2),F(2)+e)
delta=F(1,10**7)

def solve_rhs(b):
    y=(b[1]-b[0])/e
    return b[0]-y,y

x=solve_rhs(b0)
xp=solve_rhs((b0[0],b0[1]+delta))
assert x==(1,1) and xp==(F(9,10),F(11,10))
r=(b0[0]-xp[0]-xp[1],b0[1]-xp[0]-(1+e)*xp[1])
assert r==(0,-delta)
cond=(2+e)**2/e
print("condition estimate:",float(cond),"residual:",r,"perturbed solution:",xp)

# f'(1)=cos(1); compare forward and central differences.
exact=math.cos(1)
rows=[]
for k in range(1,17):
    h=10.0**(-k)
    fwd=abs((math.sin(1+h)-math.sin(1))/h-exact)
    cen=abs((math.sin(1+h)-math.sin(1-h))/(2*h)-exact)
    rows.append((h,fwd,cen))
    print(f"{h:.0e} forward={fwd:.3e} central={cen:.3e}")
assert rows[2][2]<rows[2][1]
assert min(r[1] for r in rows)<rows[-1][1]
assert min(r[2] for r in rows)<rows[-1][2]
~~~

The exact rational linear system verifies conditioning without introducing floating-point elimination errors. The derivative experiment separately demonstrates the truncation-rounding balance. The smallest step is not generally the most accurate.

### Lab 5 — Stable softmax, invariants and reproducibility

~~~python
import math
import random
import json
import platform

def softmax(xs):
    if not xs or not all(math.isfinite(x) for x in xs):
        raise ValueError("finite nonempty logits required")
    m=max(xs)
    ws=[math.exp(x-m) for x in xs]
    total=math.fsum(ws)
    return [w/total for w in ws]

p=softmax([1000,1001,1002])
assert math.isclose(math.fsum(p),1,abs_tol=1e-15)
assert p==softmax([0,1,2])
assert all(x>=0 for x in p)

rng=random.Random(20)
for _ in range(200):
    xs=[rng.randint(-50,50) for _ in range(10)]
    shift=rng.randint(-10000,10000)
    a=softmax(xs)
    b=softmax([x+shift for x in xs])
    assert a==b
    assert math.isclose(math.fsum(a),1,abs_tol=1e-15)
    assert max(range(len(a)),key=a.__getitem__)==xs.index(max(xs))

manifest={
    "name":"softmax_shift_invariant",
    "seed":20,
    "trials":200,
    "python":platform.python_version(),
    "format":"host Python float; binary64 assumed for this lab",
    "absolute_tolerance":1e-15,
    "reference":"analytical shift invariance and normalization"
}
print(json.dumps(manifest,sort_keys=True))
print("probabilities:",p)
~~~

The integer logits and shifts in this test are exactly representable, and subtracting their maximum yields identical differences. With arbitrary floating-point logits, adding a huge shift can erase differences before softmax sees them; the theoretical invariance operates on exact inputs, not on values whose represented differences have already been destroyed.

---
### Laboratory verification note

All five Python laboratory blocks were executed successfully during preparation of this chapter. The fixed-point laboratory completed 1,024 operand/format cases, and the softmax laboratory completed 200 seeded shift-invariance trials. These results verify the stated examples in the tested environment, not the correctness of every possible input or every platform's numerical implementation.

---

## 20.19 The Volume I capstone: MathCore

The chapters of this volume have given us a language for describing systems. The capstone turns that language into reusable computational machinery.

MathCore is a proposed educational mathematical library and experimental environment. Its purpose is not to compete with industrial numerical libraries. Its purpose is to make every important assumption visible: the mathematical object, the representation, the algorithm, the error criterion and the evidence that the implementation satisfies its contract.

### 20.19.1 Architecture and repository

A reference implementation in Python provides an accessible environment in which mathematical experiments can be checked against exact arithmetic and established libraries. Selected computational kernels can subsequently be implemented in Rust. An optional hardware-oriented implementation can use the fixed-point contracts developed in this chapter.

A proposed repository organization is:

```text
mathcore/
├── python/
│   ├── mathcore/
│   │   ├── algebra/
│   │   ├── linalg/
│   │   ├── calculus/
│   │   ├── analysis/
│   │   ├── graphs/
│   │   ├── probability/
│   │   ├── dynamics/
│   │   ├── modelling/
│   │   └── numeric/
│   └── pyproject.toml
├── rust/
│   ├── Cargo.toml
│   ├── mathcore-numeric/
│   └── mathcore-kernels/
├── experiments/
├── notebooks/
├── tests/
│   ├── unit/
│   ├── properties/
│   ├── differential/
│   └── fixtures/
├── benchmarks/
└── docs/
```

This is a design specification, not a claim that the repository already exists. The Python labs in this chapter are independent prototypes; they are not an integrated implementation of MathCore.

| Module | Mathematical responsibility | First implementation | Useful evidence of correctness |
|---|---|---|---|
| Algebra | Functions, polynomials and sequences | Horner evaluation; recurrence | Exact rational oracle on small inputs |
| Linear algebra | Vectors, matrices, linear maps and decompositions | Dot product, matvec, small LU with pivoting | Shape checks, residuals, reconstruction |
| Calculus | Derivatives and integrals | Finite differences, composite trapezoidal rule | Errors against analytic solutions |
| Analysis | Approximation, norms, limits and convergence | Fixed-point iteration | Error histories and stopping contracts |
| Graphs | Relations and networks | Adjacency lists, traversal | Reachability and permutation tests |
| Probability | Distributions, expectation and sampling | Finite distribution, expectation, seeded sampling | Nonnegative masses, normalization, sampling uncertainty |
| Dynamics | Evolution of state | Recurrence, explicit Euler integration | Analytic solutions and step-size experiments |
| Modelling | State, parameters, observations and equations | Typed model interface | Units, valid domains, documented assumptions |
| Numeric | Representation and arithmetic policy | Checked integer and fixed-point operations | Boundary cases and exact oracles |

Each module owns its mathematical contract; the numeric layer owns the representation and error semantics. A graph module should not quietly introduce a new floating-point tolerance, nor should a probability module decide that overflow means saturation without documenting that choice.

### 20.19.2 A contract before a kernel

Suppose we want to add a dot product. Before implementing it, write a contract.

- **Domain:** two vectors of the same finite length with supported numerical entries.
- **Mathematics:** the sum of the pairwise products.
- **Representation:** binary64 in the default reference path; arbitrary rational numbers in an exact test oracle; selected fixed-point formats in a specialized path.
- **Failure behavior:** reject unequal lengths; define a policy for non-finite entries and representational overflow.
- **Accuracy objective:** document an error criterion in the scale and domain of the inputs, rather than promising a universal relative tolerance near zero.
- **Performance objective:** report input length, data type, accumulation type and execution environment.
- **Verification:** zero-length case if the API admits it, single-element vectors, signs, small exact cases, cancellation-heavy vectors, overflow boundaries, comparison with a high-accuracy reference.

This contract distinguishes the mathematical dot product from its implementation. It leaves room for a sequential sum, compensated sum, pairwise reduction, SIMD product or fixed-point multiply-accumulate circuit without pretending that their arithmetic behavior is identical.

One useful interface is a pure mathematical operation plus explicit diagnostic information at the boundary. For a solver, a result may contain a candidate solution, termination status, residual, iteration count and configured tolerance. For a fixed-point operation, it may contain a represented value and an overflow flag. An API should not return a plausible-looking number when it has detected a broken contract.

In Rust, use distinct types or clearly documented newtypes when a value represents bytes, tokens, time, or fixed-point raw storage. This does not replace mathematical verification, but it prevents a class of representation errors. Use checked integer arithmetic when wraparound is not part of the model. For floating-point kernels, explicit handling of non-finite values is still required; changing the implementation language does not eliminate ill-conditioning.

### 20.19.3 Integrating the volume: a finite decision calculation

Consider a synthetic execution system with two workload regimes, normal and overloaded. Let the probability of overload be $p$; normal has probability $1-p$. Two feasible execution policies have the following conditional costs in consistent abstract cost units.

| Action | Normal cost | Overload cost | Predicted token demand |
|---|---:|---:|---:|
| A | 10 | 35 | 96 |
| B | 12 | 20 | 80 |

We have a token budget $B_{\mathrm{cap}}=100$. These are invented numbers for the experiment, not measurements of a real runtime.

The mathematical model is a finite probability space with a deterministic cost conditional on the regime. Its expected costs are

$$
J_A(p)=10(1-p)+35p=10+25p,
$$

$$
J_B(p)=12(1-p)+20p=12+8p.
$$

These expressions are affine functions, so Chapters 3, 5 and 6 already supply useful tools for representing them. Chapters 18 and 19 justify the expectation. Chapter 14 asks whether the two-state workload model is appropriate in the first place.

At $p=1/10$ the exact rational calculations give

$$
J_A=\frac{25}{2}=12.5,\qquad J_B=\frac{64}{5}=12.8.
$$

Both actions satisfy the capacity constraint. The smaller expected cost belongs to A. At $p=9/10$ the costs are 32.5 and 19.2, so B is preferable. The exact threshold is obtained by solving

$$
10+25p=12+8p
\quad\Longrightarrow\quad
p=\frac{2}{17}.
$$

This is not a complete optimization or sequential decision model. It minimizes an immediate expected cost over two actions with one deterministic constraint. It is nevertheless a working example of the foundations on which those subjects are built.

Now suppose numerical computations yield estimates $\widehat J_A$ and $\widehat J_B$, each accompanied by a certified absolute error bound $\varepsilon_A$ and $\varepsilon_B$. A sufficient condition for the true cost of A to be lower than the true cost of B is

$$
\widehat J_A+\varepsilon_A
<
\widehat J_B-\varepsilon_B.
$$

Indeed, the left side is an upper bound on $J_A$, whereas the right side is a lower bound on $J_B$. At estimates 12.5 and 12.8 and bounds 0.02 for each, the intervals are disjoint and A is certified better. At the exact threshold, the true costs are equal and no strict inequality is possible under valid error bounds. If the intervals overlap, the certificate is inconclusive, not proof that the actions are equal.

The distinction matters because an argmin operation can be discontinuous at a tie even when the score functions are continuous. A tiny perturbation need not produce a tiny change in the selected discrete action.

Feasibility is different from approximate score ordering. If the budget has been reduced to 85 tokens, A is infeasible, regardless of its expected cost. The capacity computation should use checked integer arithmetic if it aggregates several token-demand components. It must not pass an overflowing sum through a comparison and accidentally mark an action as feasible.

An integrated reference calculation can therefore proceed as follows:

1. Validate the probability values and their normalization.
2. Validate costs, units, capacity and predicted demands.
3. Compute the feasible action set with safe arithmetic.
4. If the set is empty, return an explicit no-feasible-action result.
5. Compute each feasible expected cost with a specified representation.
6. Apply the documented tie-breaking rule; distinguish an exact tie from an uncertain ordering.
7. Report the scores, error certificates if available, and the assumptions behind the calculation.

If the overload probability is estimated with uncertainty, the arithmetic error certificate alone is insufficient. The model now has parameter uncertainty as well. A robust treatment must account for both sources rather than disguising uncertainty with additional decimal digits.

### 20.19.4 Implementation milestones

The project should be built incrementally, with each milestone adding a new capability and new verification obligations.

**Milestone 1 — Exact reference.** Implement rational scalar functions and small vectors, finite distributions and an exact decision oracle. The program should handle empty feasible sets and exact ties. Write tests before adding floating-point approximations.

**Milestone 2 — Floating-point reference.** Implement stable summation, dot products, norms, finite-difference routines and small linear systems. Compare them against exact or higher-precision oracles over reproducibly generated cases. Document input and output scales.

**Milestone 3 — Time evolution.** Add discrete and continuous simulation with explicit discretization parameters. Compare with known analytic trajectories. Separate numerical instability from instability of the mathematical model.

**Milestone 4 — Selected Rust kernels.** Port the fixed-point arithmetic contract and selected vector kernels. Exchange golden fixtures in a format that preserves representation, for example raw signed integers for fixed point and hexadecimal bit patterns for floating point. Specify exact equality where required and justified tolerances elsewhere. Keep the Python reference independent enough to detect implementation mistakes.

**Milestone 5 — Integration and benchmarking.** Assemble the synthetic decision calculation above, expose the diagnostics, and investigate what changes as representation, arithmetic order or workload parameters vary. Add a reproducible benchmark manifest. Compare algorithms only after validating that they solve the same mathematical problem under comparable contracts.

**Optional hardware extension.** Select one small kernel, such as a fixed-point weighted sum. Specify operand widths, fractional bits, signedness, intermediate product width, accumulator width, rounding policy and overflow rule. Compare the RTL simulation against the integer reference across exhaustive small-width cases and seeded full-width cases. Verify latency and throughput separately from arithmetic correctness: a pipeline may compute the right numerical answer on the wrong transaction.

The optional extension links this mathematics series to the separate processor series. No particular FPGA throughput or resource use is guaranteed by this chapter; such claims require synthesis and measurement on the intended target.

### 20.19.5 A definition of done

MathCore is successful as a Volume I capstone when the learner can explain a mathematical operation, predict its output on a small example, implement a reference, identify representational errors, design a counterexample, and measure the error or verify an invariant.

A passing benchmark is not a substitute for a passing mathematical test. A passing test is not a proof of arbitrary input correctness. A proof is not evidence that the compiler, execution environment or hardware satisfies its premises. The three forms of evidence complement one another.

---

## 20.20 Debugging numerical computations

When a result looks wrong, avoid changing several things simultaneously. Separate the problem into layers and identify the first layer at which the expected relationship fails.

| Observation | Possible explanation | Diagnostic experiment |
|---|---|---|
| Negative count after addition | Integer overflow | Check operands and operation against mathematical integers |
| Exact-looking decimal differs at the last digit | Binary representation or rounding | Inspect exact ratios and adjacent floating values |
| Tiny variance becomes negative | Cancellation in a moment formula | Compare centered computation with a rational oracle |
| A sum changes with reduction order | Approximate non-associativity | Compare high-accuracy, pairwise and sequential sums |
| An iterative simulation explodes as step grows | Numerical method outside stability region | Reduce the step and compare with a known trajectory |
| Small residual but large solution error | Poor conditioning or inappropriate scaling | Estimate conditioning and calculate forward error on a known case |
| Float32 and float64 select different actions | Near tie or accumulated error | Inspect scores, input conversion and uncertainty intervals |
| CPU and FPGA disagree by one raw unit | Different rounding or signed-shift semantics | Compare widened intermediate values and tie rules |
| Monte Carlo output varies across seeds | Sampling variation or algorithmic nondeterminism | Repeat independent trials and report uncertainty |
| Every assertion passes but an engineering metric is wrong | Tests encode the wrong contract or units | Revisit the mathematical specification and measurement definition |

### 20.20.1 Common misconceptions

**“More bits solve every numerical problem.”** Additional precision reduces some rounding effects but cannot fix an incorrect model, a non-identifiable parameter, an unsuitable discretization or an unstable procedure at every scale.

**“Floating-point arithmetic is random.”** Individual correctly rounded operations under a specified format and rounding mode are deterministic. Parallel scheduling, different operation sequences, compiler transformations and platform behavior may change the sequence or semantics of operations.

**“Fixed point is exact.”** Its representable values are exact multiples of a scale, but converting an arbitrary real value to that scale, rounding a product and handling overflow may introduce error. The word exact always requires a stated domain and operation.

**“A result that is close to zero is zero.”** The meaning of close depends on the quantity, units, scale, application and uncertainty. A small probability may be operationally significant; a tiny residual may or may not demonstrate an accurate solution.

**“The reference library must be right.”** A trusted library is useful for differential testing, but it may share a mistaken assumption with the candidate implementation. Analytic cases, exact arithmetic, invariants and independent algorithms furnish different evidence.

**“A reproducible result is automatically valid.”** An incorrect experiment can be entirely reproducible. Reproducibility supports inspection and comparison; model and algorithm validity must still be established.

### 20.20.2 A final checklist

Before accepting a computed value as a scientific or engineering result, ask:

- Is the mathematical problem explicit, including units, domains and constraints?
- Are model approximations distinguished from numerical approximations?
- Is the representation adequate for both range and resolution?
- Have overflow, underflow and non-finite quantities been considered?
- Are the mathematical problem's conditioning and the algorithm's stability understood?
- Are error criteria meaningful at zero and across the intended scales?
- Are independent references and invariants available?
- Can the experiment be repeated, including the algorithm settings and data?
- If the output controls a discrete decision, is its ranking reliable enough?
- If a claim concerns a particular physical machine, has that machine actually been tested?

This is the practical bridge between mathematical statements and trustworthy computing systems.

---

## 20.21 Exercises

Attempt the exercises without consulting a solution. Begin by defining the mathematical quantity and the representation; then perform the computation, check your answer and explain what it means. Several questions intentionally admit more than one reasonable design, provided the assumptions are justified.

### A. Recall and explanation

**20.1.** Explain the difference between a mathematical real number, its stored floating-point representation and the result of an arithmetic operation.

**20.2.** Define range, precision and resolution. Give a situation where increasing range does not improve resolution.

**20.3.** Explain why a rational number need not have a terminating binary expansion. Derive a criterion in terms of its reduced denominator.

**20.4.** Distinguish an unsigned integer representation from two's-complement signed representation, using the same four-bit pattern.

**20.5.** Explain the functions of the sign, exponent and fraction fields in a normal binary floating-point value.

**20.6.** Give one practical reason for subnormal values and explain why a uniform relative-error bound need not apply there.

**20.7.** Compare rounding to nearest, truncation and rounding toward negative infinity using both positive and negative inputs.

**20.8.** Explain the difference between overflow, underflow, infinity and NaN. Why should a model not necessarily treat all four as the same condition?

**20.9.** Explain conditioning without mentioning a programming language. Then explain numerical stability without assuming the mathematical problem is well-conditioned.

**20.10.** Distinguish forward error, backward error and residual. Give a reason a small residual cannot by itself certify an accurate solution.

### B. Representation and hand calculation

**20.11.** List all representable values in signed four-bit two's-complement arithmetic. Compute the mathematical and modular results of adding 7 and 3.

**20.12.** For an unsigned eight-bit counter that currently holds 250, determine the results of adding 20 under wrapping, saturation and checked arithmetic. Explain when each policy is appropriate.

**20.13.** Express $13/32$ in binary using repeated multiplication by two. Which of its binary fractional bits are nonzero?

**20.14.** Show that $1/5$ has a repeating binary expansion. Explain what happens if only eight fractional bits are available.

**20.15.** Decode the binary32 pattern `0x3f400000`. Show every field, unbiased exponent and significand.

**20.16.** Encode the real number $-2.75$ as binary32. Give the full bit pattern in hexadecimal.

**20.17.** Compute the gap between consecutive normal binary32 numbers at 1 and at 128. Explain the relationship.

**20.18.** Consider a signed eight-bit fixed-point format with four fractional bits. Find its resolution, minimum and maximum representable values.

**20.19.** Quantize $1.34375$ and $-1.34375$ to the format in Exercise 20.18 using round-to-nearest, ties-to-even. Give raw integer values and represented values.

**20.20.** Multiply the represented fixed-point numbers $1.25$ and $-0.75$ from the format in Exercise 20.18 using a widened product, then convert to the original scale. Compare separate rounding rules if the full product does not lie on the output grid.

**20.21.** A sum contains 32 signed eight-bit fixed-point products, each with eight fractional bits after multiplication. Determine a sufficient signed accumulator width for every possible pair of input raw integers. Show your bounds.

**20.22.** Construct an example in which two exact fixed-point products are individually rounded to zero but their exact sum rounds to a nonzero represented value.

### C. Numerical error and stability

**20.23.** For $x=0.0001$ and an approximation $\widehat x=0.00012$, calculate absolute and relative error. Discuss why the same absolute error has a different meaning near 1.

**20.24.** Analyze the relative conditioning of $f(x)=x^3$ for $x\ne0$. Interpret the result.

**20.25.** Analyze the relative conditioning of $f(x)=1/(1-x)$ for $x\ne1$, including its behavior as $x$ approaches 1 from below.

**20.26.** For $f(x,y)=x-y$, derive a first-order worst-case relative sensitivity bound under independent componentwise relative perturbations. Discuss nearly equal inputs.

**20.27.** Compute $\sqrt{1+x}-1$ directly and via rationalization for $x=10^{-16}$ in binary64. Explain any discrepancy using the representation near 1.

**20.28.** Construct a quadratic with roots close to $10^{-8}$ and $10^8$. Compare the standard quadratic formula with a cancellation-avoiding formulation, checking the residual of each returned root.

**20.29.** Compare sequential, reversed, pairwise and compensated summation on a sequence containing $10^{16}$, 1 and $-10^{16}$ repeated many times. Describe which exact sum your experiment targets.

**20.30.** Derive a scaled algorithm for the Euclidean norm of a finite vector. Handle the zero vector and discuss non-finite inputs.

**20.31.** Derive the forward-difference truncation error for a sufficiently smooth scalar function using Taylor's theorem. Explain why reducing the step indefinitely does not guarantee improvement in floating-point arithmetic.

**20.32.** Consider $y'=-10y$, $y(0)=1$. Derive the explicit Euler recurrence and its absolute stability condition. Simulate with step sizes on both sides of the boundary.

**20.33.** Solve the two-by-two system with rows $(1,1)$ and $(1,1+\delta)$ for a known exact solution of your choice. Investigate sensitivity when $\delta=10^{-2},10^{-6},10^{-10}$. Use exact rational arithmetic to establish an oracle.

**20.34.** Derive stable log-sum-exp for two arguments. Explain why the same shift must be added back after reduction.

**20.35.** Demonstrate the invariance of softmax to adding a common scalar in exact arithmetic. Construct a floating-point input where a sufficiently large shift destroys information before softmax is evaluated.

### D. Implementation, testing and hardware

**20.36.** Write an integer reference for fixed-point addition with checked, wrapping and saturation policies. Design boundary tests before implementing the function.

**20.37.** Implement ties-to-even rounding of the quotient of two integers, including negative numerators and exact halfway cases. Compare with an exact rational oracle.

**20.38.** Build a binary32 bit decoder that distinguishes zero, subnormal, normal, infinity and NaN. Test every category with explicit hexadecimal fixtures.

**20.39.** Implement a tolerance comparison for a length measurement in metres. Choose meaningful absolute and relative tolerances for a stated hypothetical instrument and explain why neither alone is sufficient.

**20.40.** Design metamorphic tests for matrix-vector multiplication. Identify which identities require approximate rather than bitwise agreement.

**20.41.** Implement a finite probability validator. Decide how to handle NaN, negative masses, an empty distribution and sums slightly different from 1. Explain why silent clipping is not a neutral modeling choice.

**20.42.** Implement a stable softmax for finite vectors. Specify the behavior on empty input, and design separate tests for its excluded inputs.

**20.43.** Port a fixed-point multiply-accumulate operation to Rust or another systems language. Specify all intermediate widths and create exact golden fixtures with an independent Python implementation.

**20.44.** Design an RTL interface for the operation in Exercise 20.43. Include clocked pipeline stages, valid signals and reset behavior. Explain how mathematical correctness differs from temporal correctness.

**20.45.** Create a reproducible benchmark of dot products with several vector lengths and accumulation formats. Report accuracy as well as timing, and control for data generation and warm-up.

### E. Research and integration

**20.46.** Design a MathCore experiment demonstrating the difference between the instability of a dynamical system and numerical instability of its integrator.

**20.47.** For the synthetic two-action model in Section 20.19, replace the overload probability with an interval. Determine a sufficient mathematical certificate for one action to have lower expected cost throughout that interval.

**20.48.** Extend the synthetic decision model to three actions and two integer resource constraints. Design an exact oracle and distinguish infeasible, tied, uncertain and strictly ordered results.

**20.49.** Propose an experiment comparing floating-point and fixed-point expected-cost calculations under increasingly small score margins. Choose an error metric and a separate decision-disagreement metric, and explain what each tells you.

**20.50.** Write a short engineering specification for a numerical kernel of your choice. State the mathematical contract, supported representations, error or overflow policy, invariants, oracle, test plan and benchmarking protocol. Defend your specification against at least three counterexamples.

---

## 20.22 Chapter synthesis and the end of Volume I

A computer is not a machine that manipulates arbitrary real numbers exactly. It manipulates finite descriptions of mathematical quantities under specified arithmetic rules. This does not diminish mathematics; it makes the relationship between abstraction and implementation a subject of engineering.

We have distinguished exact arithmetic from approximation, represented numbers as bits, used an error model with a stated domain of validity, separated problem sensitivity from algorithmic stability and developed tests for mathematical and numerical contracts. These principles extend beyond individual kernels. They determine whether the output of a model can justify a decision.

### The conceptual structure of the volume

| Earlier subject | Contribution to the computational layer |
|---|---|
| Sets, logic and proof | Specification, valid domains, assumptions and correctness arguments |
| Numbers and functions | Representation, mathematical operations and mapping inputs to outputs |
| Combinatorics and graphs | Discrete structure and finite test spaces |
| Vectors, matrices and linear systems | Numerical kernels and solvable relationships |
| Eigenvalues and decompositions | Structural information, sensitivity and stable computational methods |
| Real analysis, differentiation and integration | Error, approximation and numerical calculus |
| Norms and convergence | Meaningful accuracy measures and stopping criteria |
| Mathematical modelling | The distinction between the system and its representation |
| Dynamical systems and stability | Evolution, perturbations and simulation |
| Probability and expectation | Uncertainty, weighted outcomes and statistical evidence |
| Mathematics on a computer | The implementation contract that connects the preceding subjects |

The first volume has developed the mathematical language needed to represent a system. The next task is to choose actions within that system.

The subsequent volumes are organized around increasingly demanding questions:

- **Volume II — The Mathematics of Optimization:** How can a feasible decision be chosen to minimize cost or maximize value?
- **Volume III — Stochastic Systems:** How do uncertain systems evolve, and how can their behavior be characterized?
- **Volume IV — Sequential Decision-Making:** How should actions be chosen when their consequences unfold over time?
- **Volume V — Adaptive Decision Systems:** How should policies respond when conditions, observations or model assumptions change?
- **Volume VI — Computational Optimization:** How can mathematical algorithms be implemented, verified and executed efficiently?

The numerical lessons of this chapter will recur throughout those volumes. An optimization algorithm can terminate at a point that merely appears feasible under its tolerance. An estimated probability distribution can lose mass through rounding. A value iteration routine may appear to converge because its representation can no longer distinguish successive iterates. An adaptive policy may change decisions in response to numerical noise rather than an environmental change.

The mathematics is necessary, but the computation must preserve enough of its meaning for the decision to be defensible.

> **Chapter keynote:** The equation was innocent. The floating-point implementation had other plans.

### Sources and further reading

The explanations, derivations, synthetic examples, project specification and exercises are original instructional material prepared for this manuscript. The following readings informed the treatment of numerical arithmetic and error.

- Nicholas J. Higham, “Floating-Point Arithmetic,” in *The Princeton Companion to Applied Mathematics*, edited by Nicholas J. Higham, et al., Princeton University Press, 2015, section II.13, pp. 96–97. Consulted for finite representation, rounding, floating-point error, and cancellation.
- L. Ridgway Scott, *Numerical Analysis*, Princeton University Press, 2011, Chapter 1 (particularly pp. 1–4 and 9–10). Consulted for numerical accuracy, stability, error measures and cancellation. Chapter 18 is a suggested subsequent reading on floating-point arithmetic and error analysis.
- IEEE 754, *IEEE Standard for Floating-Point Arithmetic*. The standard itself is recommended as a normative reference when implementing or auditing the precise behavior of a floating-point system. The treatment here is introductory; it is not a conformance specification.

**Editorial status:** This completes the chapter sequence of Volume I. Cross-chapter integration, final notation harmonization, figure preparation and independent editorial review remain manuscript-level tasks. The MathCore repository and hardware extensions described here are proposed projects, not completed deliverables.
