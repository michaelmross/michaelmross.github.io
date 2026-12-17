# Forecasting the first successful multiplication-table cutoff

*Research note for review · Version 3 · Completed twin-root calculation near $10^{11}$*

The reciprocal sum over rows and the count of surviving table cells have slightly different thresholds. Both can be written using Buchstab's function. This suggests a small change to the finite forecast that leaves the discrete prime steps intact. In two complete twin-root windows, the table balance fluctuates by about 11% of a prime step after a linear trend is removed. The observed order of the cutoffs imposes an exact minimum of 29 errors in 215 cells for every nondecreasing forecast. A third window has similar scatter with zero errors for the revised rule. In a separate calculation near $10^{11}$, the whole interval first certifies four primes at 19,531. Three pieces at saved block boundaries suffice at 19,507. Section 4 gives an almost-all argument for relative accuracy. It gives no one-prime-step guarantee.

## 1. Two thresholds

For consecutive primes $p<q$, $p\ge3$, take the integer labels strictly between their squares. Write $I$ for this set and $H=q^2-p^2-1$. For $z<p^2$ and a consecutive block $J\subseteq I$ define

$$
S_z(J)=\#\{n\in J:P^-(n)>z\},\qquad
G_z(J)=\#\{(a,b):2\le a\le b,\ ab\in J,\ P^-(ab)>z\}.
$$

Here $P^-$ means least prime factor. The signed balance is $B_z=S_z-G_z$. Among the surviving labels a prime has weight 1, a semiprime has weight 0, and a squarefree product of $k$ primes has weight $2-2^{k-1}$. Indeed, its nonempty proper subsets of prime factors come in complementary pairs. For any composite the weight is $2-\lceil\tau(n)/2\rceil\le0$. Thus $B_z$ increases weakly with $z$ and never exceeds the number of primes. Let $z_4(p)$ be the first cutoff with $B_z(I)\ge4$, with infinity allowed if there is none. We allow the initial cutoff 0 and then the primes.

The row forecast uses

$$
R(p,z)=\sum_{\substack{2\le a\le p\\ P^-(a)>z}}\frac1a.
$$

Its original rule takes the first $z$ with $R(p,z)<1$. This sum stops at $p$ even when the actual table has further rows. Set $\theta=\log z/\log p$. The limiting reciprocal sum and the normalized balance coefficient near $\theta=0.39$ are

$$
\begin{aligned}
F(\theta)&=(1+1/\theta)\,\omega(1+1/\theta)-1,\\
D(\theta)&=u\left[\omega(u)-\int_1^{u/2}\omega(t)\omega(u-t)\,dt\right],
\qquad u=2/\theta.
\end{aligned}
$$

In the second formula the first term counts rough labels. The integral counts their unordered factorizations, with one rough factor on each side. In particular, the cofactor density changes with row size. Assigning every row the same cofactor density misses that change.

**Derivation.** Use the standard extension $\omega(t)=0$ for $t<1$ and $\omega(t)=1/t$ for $1\le t\le2$. For $t>2$, $(t\omega(t))'=\omega(t-1)$. For nonnegative $v$ set $J_0(v)=1$ and

$$
J_j(v)=\frac1{j!}\int_{\substack{t_i\ge1\\\sum t_i\le v}}\prod_{i=1}^j\frac{dt_i}{t_i}.
$$

With $f(t)=\mathbf1_{t\ge1}/t$ on the positive real axis, $J_j'(v)=f^{*j}(v)/j!$ in the interior of its support. On the face $\sum t_i=v$, writing $v=\sum t_i$ and using symmetry gives $vJ_j'(v)=J_{j-1}(v-1)$. Consequently $\omega(v)=\sum_{j\ge1}f^{*j}(v)/j!$ by the defining recursion. The sum is locally finite.

For $1/3<\theta<1/2$, the eligible rows are primes or products of two primes. The prime number theorem and partial summation yield

$$
F(\theta)=J_1(1/\theta)+J_2(1/\theta)=\int_1^{1/\theta}\omega(t)\,dt.
$$

Integrating the Buchstab equation gives the first displayed formula for $F$. For the table, the factor-pair density is $(\omega*\omega)(u)/2$. The coefficient of $f^{*k}(u)/k!$ in this half-convolution is $\tfrac12\sum_{i=1}^{k-1}\binom{k}{i}=2^{k-1}-1$. Subtraction gives exactly the squarefree weights above. The factor $u$ converts the density to units of $1/\log(p^2)$. In the range $5<u<6$ this becomes

$$
D(\theta)=1-2J_2(u-1)-6J_3(u-1)-14J_4(u-1).
$$

The convolution is a formula for the continuous coefficient. Section 4 justifies its use for almost all cells and bounds the effect of repeated prime factors.

## 2. A revised forecast

The first equation below determines the original exponent. The second determines the exponent of the signed balance.

| Equation | Numerical solution |
|---|---:|
| $F(\alpha)=1$ | $0.3897349091089\ldots$ |
| $D(\beta)=0$ | $0.3902675838294\ldots$ |

Here and below decimal values are numerical approximations. The integrals give $F'<0$, $D'>0$ near the roots. The original cutoff has $D(\alpha)\approx-0.00567850$. Even $D(0.390)\approx-0.00284867$, while $D(0.391)\approx0.00775755$.

Keep the discrete row sum and change its comparison value to

$$
\boxed{\widehat z(p)=\min\{z:R(p,z)<F(\beta)\}},\qquad
F(\beta)\approx0.998023226521878.
$$

This constant is derived from the two integrals without fitting any cells. Replacing $R$ by a smooth power loses the jumps at primes. The difference matters at accessible heights. At $p=1{,}000{,}000{,}007$, the continuous value $p^\beta$ is about 3,254. The original rule predicts 3,187. The revised one predicts 3,217, the observed cutoff. At $p=10{,}000{,}000{,}277$, the three values are about 7,992, 7,823 and 7,919. The measured cutoff was 7,907.

For comparison, a third rule takes the first prime $z$ with $\sum_{r\le z,\ r\ {\rm prime}}1/r\ge B_1+\log(\beta\log p)$, where $B_1\approx0.2614972128476428$ is the Meissel–Mertens constant. This simpler rule predicts 7,907 in the latter example.

## 3. Observations on twin-root cells

### 3.1. Measured exponents

These examples span several orders of magnitude. They illustrate the scale of the cutoff. The comparisons in Section 3.2 use complete windows of consecutive twin pairs. Section 3.5 scores a separate individual forecast.

| Lower root $p$ | First successful cutoff $z_4$ | $\log z_4/\log p$ |
|---:|---:|---:|
| 1,019 | 13 | 0.370305 |
| 100,151 | 83 | 0.383765 |
| 1,000,037 | 199 | 0.383141 |
| 10,000,139 | 521 | 0.388119 |
| 100,000,037 | 1,291 | 0.388866 |
| 1,000,000,007 | 3,217 | 0.389717 |
| 10,000,000,277 | 7,907 | 0.389801 |
| 100,000,000,817 | 19,531 | 0.390066 |

The measured exponent falls slightly between the second and third examples. The examples alone cannot distinguish the two nearby limiting exponents.

### 3.2. Balance scatter and forecast error

Two complete windows in *twin_window_crossovers.csv* contain 96 and 119 twin pairs. The third sample consists of the next 64 twin pairs after lower root 10,000,139, from 10,000,451 through 10,012,019. Its selection rule and the comparison $509\to521$ were specified before computing those balances. The first two windows are retrospective. Neither a model of independent observations nor random selection of window locations is assumed.

| Lower-root window | Cells | Measured cutoffs | Original matches | Revised matches | Mertens matches |
|---|---:|---|---:|---:|---:|
| $[100000,110000)$ | 96 | 79, 83 | 76 | 81 | 56 |
| $[1000000,1015000)$ | 119 | 199, 211 | 101 | 97 | 101 |
| Next 64 above 10,000,139 | 64 | 521 | 0 | 64 | 0 |

At each fixed cutoff $a$, fit $B_a(p)=b_0+b_1 p+e_p$ by ordinary least squares within the window. The residual scale is $\sqrt{\sum e_p^2/(n-2)}$. Divide it by the mean of $B_b-B_a$ for the adjacent prime cutoff $b$. Raw standard deviations use divisor $n-1$.

| Window | Step $a\to b$ | Raw SD at $a$ | Residual scale | Mean jump | Residual / jump |
|---|---|---:|---:|---:|---:|
| First | $79\to83$ | 198.3 | 97.5 | 911.9 | 10.69% |
| Second | $197\to199$ | 368.7 | 324.9 | 3,070.7 | 10.58% |
| Second, observed crossover | $199\to211$ | 361.6 | 323.0 | 2,852.7 | 11.32% |
| Third | $509\to521$ | 1,157.7 | 1,086.7 | 9,905.5 | 10.97% |

The first two step comparisons reproduce the reported scale after detrending. The third sample has comparable relative scatter, yet the revised rule makes no errors. The largest $B_{509}$ there is $-268$, still below four. An error rate depends on the location of the threshold within each jump. These data do not establish a universal scatter or error floor. All three samples span at most two adjacent observed cutoffs, which also limits what they tell us about misses of two or more steps.

### 3.3. An exact finite lower bound for monotone forecasts

**Proposition.** Every forecast nondecreasing in $p$ misses at least 13 of the 96 first-window cells and at least 16 of the 119 second-window cells. These bounds are attained simultaneously by a nondecreasing rule. Every common fixed-threshold rule $\min\{z:R(p,z)<c\}$ misses at least 30 of the 215 cells. This latter bound is also attained on this sample.

**Proof.** In a window containing just two actual cutoffs $\ell<h$, any nondecreasing forecast can be reduced to the two outputs by mapping values at most $\ell$ to $\ell$ and the rest to $h$. All exact matches are preserved. There is a single split after some $i$ roots. Its number of errors is

$$
E(i)=\#\{j\le i:z_4(p_j)=h\}+\#\{j>i:z_4(p_j)=\ell\}.
$$

Start at $i=0$. Moving a high outcome to the left adds one error and moving a low outcome to the left removes one. The minimum in the first window is 13 at $i=7,9$. In the second it is 16 at $i=111,117$. The two windows are ordered and their cutoff ranges are disjoint, so the separate optima can be combined. This proves the exact minimum $29/215=13.49\%$.

For fixed $z$, $R(p,z)$ is nondecreasing in $p$. A rule using a common $c$ selects a cutoff at most $\ell$ exactly when $R(p,\ell)<c$. Sort the two windows together by $R(p,79)$ in the first and $R(p,199)$ in the second. The same split calculation gives minimum 30 at $i=123,129$. This is a lower bound even if some forecasts fall outside the observed pair of cutoffs. The common value $c=0.99814$, chosen after inspecting the data, achieves 14 and 16 errors respectively. This completes the finite calculation.

The comparisons can use exact arithmetic. For these data every relevant row value is separated from the decision boundaries used to establish the lower bound, as checked by the reciprocal enclosures described in Section 5. The fitted constant is an in-sample example only. The analytic rule $c=F(\beta)$ remains unchanged. It gave 17 early and 20 late forecasts in the two windows.

### 3.4. How close is a forecast to changing by one prime?

Let $r=\widehat z(p)$ and let $r^-$ be the previous prime. Define the fractional location of the comparison value in the reciprocal step and its distance from the nearer end by

$$
t=\frac{R(p,r^-)-F(\beta)}{R(p,r^-)-R(p,r)},\qquad
d=\min(t,1-t).
$$

When $t$ is close to zero, the previous prime almost suffices under the rule. When $t$ is close to one, the forecast is close to moving to the following prime. Both numbers use the row forecast alone.

| Distance $d$ in the original two windows | Cells | Revised misses |
|---|---:|---:|
| $0\le d\le0.025$ | 34 | 17 |
| $0.025<d\le0.10$ | 64 | 13 |
| $0.10<d\le0.25$ | 70 | 7 |
| $0.25<d\le0.50$ | 47 | 0 |

This grouping is exploratory. In the subsequent 64 cells, $t$ ranged from 0.358 to 0.395. Their common successful forecast is consistent with being well inside the step. One cannot infer a sampling law for a remote root from these windows.

For $p=100{,}000{,}000{,}817$, the revised row rule gives $R(p,19531)\approx0.998025065911$ and $R(p,19541)\approx0.997951044068$. Thus $t\approx0.0248493$. The previous prime lay just 2.485% of a reciprocal step from the decision boundary.

### 3.5. Completed calculation near $10^{11}$

The calculation for $p=100{,}000{,}000{,}817$ and $q=p+2$ covered 400,000,003,271 interior integers. A private forecast record was made on December 14, 2026, after the computation began and before the first partial result was examined. The signed error below is the prime index of the forecast minus that of the actual first successful cutoff. The fourth entry was recorded as a separate alternative.

| Rule | Cutoff | Signed error in prime steps | Whole balance |
|---|---:|---:|---:|
| Original reciprocal sum | 19,309 | −26 | −43,633,721 |
| Prime harmonic sum | 19,507 | −1 | −1,383,760 |
| Revised reciprocal sum, primary | 19,541 | +1 | +1,971,443 |
| Preceding prime, alternative | 19,531 | 0 | +293,674 |

The primary forecast missed by one step. The two-candidate set contained the answer. The preceding prime 19,507 and the successful prime 19,531 are consecutive. Monotonicity therefore settles the first cutoff even though the run began at 19,000.

The program included both endpoint squares. Each contributes one label and one cell at these cutoffs, so subtracting two from both columns gives the open-interval counts. At 19,531 the closed counts were 22,718,578,396 labels and 22,718,284,722 cells. The step from 19,507 removed 1,162,889 labels and 2,840,323 cells, raising the balance by 1,677,434. At the last prime in the scan, 19,997, the balance was 77,883,039. Each positive balance certifies a lower bound for the prime count.

**Subdivision at saved boundaries.** The journal records cumulative counts over 50 consecutive blocks of integer labels. These blocks have different lengths at the edges. Every prefix ending at a saved boundary first crossed at 19,531. Individual blocks first crossed at 19,507 in two cases, 19,531 in 29 cases and 19,541 in 19 cases.

| Cutoff | Whole balance | Blocks certifying four | Sum of positive block balances |
|---|---:|---:|---:|
| 19,501 | −3,063,549 | 0 | 0 |
| 19,507 | −1,383,760 | 2 | 13,131 |
| 19,531 | 293,674 | 31 | 426,981 |
| 19,541 | 1,971,443 | 50 | 1,971,443 |

At 19,507 the greatest balance among nonempty proper prefixes was $-22{,}495$. Among nonempty proper suffixes it was $-4{,}276$. Thus no single cut at a saved boundary works. Isolating block 42 gives three consecutive pieces with balances $-1{,}192{,}104$, $+11{,}377$, $-203{,}033$. Three pieces are therefore necessary and sufficient under this restriction. Isolating both blocks 20 and 42 with five pieces gives $1{,}754+11{,}377=13{,}131$. At 19,501 every block has negative balance, so no grouping of the blocks succeeds at that or any earlier cutoff.

For reproducibility, let $b_j$ be the cumulative balance at block $j$ with $b_0=0$. The best certificate for exactly $k$ pieces through block $j$ is
$$
T(k,j)=\max_{k-1\le i<j}\{T(k-1,i)+\max(0,b_j-b_i)\},
$$
where $T(0,0)=0$ and impossible states have value $-\infty$. This follows by taking the last cut after block $i$. No optimization over arbitrary integer boundaries or equal subdivisions is claimed.

**A check at a higher cutoff without extending the scan.** Consider the proposed uniform target
$$
B_y(I)\ge \max\{4,S_y(I)(\log p)^2/p\},\qquad
y=\lfloor p^{9/20}\rfloor.
$$
For this root, $y=89{,}125$ by direct integer powers. Since $B$ is nondecreasing and $S$ is nonincreasing,
$$
B_y(I)\ge77{,}883{,}039,\qquad
S_y(I)\le22{,}664{,}650{,}440.
$$
The second bound removes the two endpoint squares. The required surplus is less than 146. An integer check uses $e>1957/720$ from the series through $1/6!$, $(1957/720)^{507}>p^{20}$, and hence $\log p<507/20$. Even the open label count at 19,531, multiplied by $(507/20)^2/p$, is less than 146. The proposed inequality therefore holds for this root. The exact counts at 89,125 were not computed, and uniformity over other roots remains open.

## 4. Relative accuracy for almost all roots

**Proposition for review.** Fix $A,C>0$. For lower prime roots $N\le p<2N$ with $q$ the next prime, except for $O_{A,C}(N/(\log N)^C)$ roots, we have

$$
\frac{z_4(p)}{p^\beta}=1+O_{A,C}((\log N)^{-A}),\qquad
\frac{z_4(p)}{\widehat z(p)}=1+O_{A,C}((\log N)^{-A}).
\tag{1}
$$

The same estimates apply separately to the family of **all odd integers** $p$ with $q=p+2$. They also apply if the first cutoff may use any equal partition into at most $(\log N)^K$ pieces, for any fixed $K$, summing the positive parts of the piece balances. In that case the constants may depend on $K$. The exponents and comparison values in this proposition are the exact roots and function values.

Two qualifications matter. First, an exceptional set of this size need not be negligible among twin primes without a lower bound for their population. Second, even $p^\beta/(\log p)^A$ tends to infinity for every fixed $A$. The proposition is silent about adjacent prime steps.

**Why the argument simplifies.** Every surviving semiprime contributes one label and exactly one multiplication-table cell. Its net contribution vanishes identically. In this cutoff range only primes and products of three to five prime factors can contribute to the signed balance. No short-interval asymptotic for semiprimes is required.

### 4.1. A uniform local main term

Set $X=N^2$, $L=\log X$. Take a fixed $Y$ with $|\log Y-\beta\log N|\le2$. All constants below are uniform in this range. For large $N$, every $Y$-rough integer up to $17X$ has at most five prime factors with multiplicity. For $k=3,4,5$ let $a_k(n)$ indicate squarefree products of $k$ primes all exceeding $Y$. With $h=X^{0.49}$, $\delta=X^{-0.51}$, use the averages

$$
U_1(t)=\frac{\pi(t+h)-\pi(t)}{h},\qquad
U_k(t)=\frac1{1-e^{-\delta}}\sum_{t<n\le te^\delta}\frac{a_k(n)}n.
$$

Put $V_1(t)=1/\log t$ and $V_k(t)=J_{k-1}(\log t/\log Y-1)/\log t$. For any fixed $M>0$ we claim

$$
\int_X^{16X}|U_j(t)-V_j(t)|\,dt\ll_M X L^{-M}
\quad(j=1,3,4,5).
\tag{2}
$$

Keeping $\log t$ here is essential. Replacing it early by $\log X$ would lose the precision needed to locate the cutoff up to a factor tending to one.

For primes use Languasco–Zaccagnini [1], equation (5) and Lemma 2 at $k=1$ on each of the four dyadic bands. The fixed $h$ is in their range since $0.49>1/6$. The mean square of $(\vartheta(t+h)-\vartheta(t))/h-1$ saves every fixed inverse power of $L$, where $\vartheta$ is the prime log sum. Divide by $\log t$ and use $\log r=\log t+O(h/X)$ throughout the window. Cauchy–Schwarz proves (2).

For products, first count ordered tuples divided by $k!$. Their coefficients are at most one. Integers divisible by a square of a prime above $Y$ number $O(X/Y)$ up to $17X$, by summing $17X/d^2$ for $d>Y$. Each integer contributes total mass one to its multiplicative average integrated over all starts with respect to $dt$. Thus repetition costs $O(X/Y)$ in (2).

Split each prime variable into intervals $(M_i,2M_i]$ with $M_i=2^jY$, $j\ge0$. Keep the $O(L^k)$ ordered boxes whose product ranges meet $[X,17X]$. In each, $\prod M_i\asymp X$. In the coordinate $v=\log t$, the prime measure with masses $1/r$ at $\log r$ and its continuous replacement have Fourier transforms

$$
P_M(s)=\sum_{M<r\le2M,\ r\ {\rm prime}}r^{-1-is},
\qquad
Q_M(s)=\int_M^{2M}\frac{x^{-1-is}}{\log x}\,dx .
$$

The averaging kernel is $\mathbf1_{[-\delta,0)}/(1-e^{-\delta})$ with multiplier $O(\min(1,1/(\delta |s|)))$. We show that replacing the product of the $P_{M_i}$ by the product of the $Q_{M_i}$ after averaging costs $O_B(L^{-B})$ in $L^2(dv)$ for every fixed $B$.

* For $|s|\le T_0=\exp(2L^{1/3})$, partial summation of the classical prime number theorem with error $O(x\exp(-c\sqrt{\log x}))$ gives $P_M-Q_M\ll(1+|s|)\exp(-c'\sqrt L)$. All factors are bounded. This suffices even after integration over the entire low-frequency range. Above $T_0$ the continuous product is negligible by integration by parts, since each $Q_M(s)\ll 1/|s|$ there.
* For $T_0<|s|\le X^{0.53}$ apply Teräväinen [2], Lemma 8 with a single prime variable, to a shortest factor. Its length $M$ satisfies $X^{0.19}\le M\ll X^{1/k}$ for large $X$, so the lemma covers this range and gives $|P_M(s)|\ll \exp(-cL^{1/10})$. The remaining product has indices $n\asymp W$ with $W\gg X^{1-1/k}\ge X^{2/3}$ and coefficients bounded by $(k-1)!$ before division by $n$. Its squared integral over $[-T,T]$ is $O_k(T/W+\log(2W))$. Indeed, expansion gives $O_k(T/W)$ on the diagonal, and $1/|\log(n/m)|\ll W/|n-m|$ off it. This proves the required saving in the middle range.
* For $|s|>X^{0.53}$ use the same mean-square bound on the full product with $W\asymp X$. Summing over dyadic $T\ge X^{0.53}$ gives
$$
\sum_T(\delta T)^{-2}(T/X+L)\ll X^{-0.04}L.
$$

Plancherel and the triangle inequality absorb the polynomial number of boxes by increasing $B$. The continuous product divided by $k!$ has density $J_{k-1}(v/\log Y-1)/v$ in the log coordinate, by the face identity in Section 1. Averaging this density changes it by $O(\delta)$, including the kernel normalization. Since $dt\asymp X\,dv$ on this fixed log interval, Cauchy–Schwarz now proves (2).

### 4.2. Locating the change of sign

Use the real interval $(m-1,n]$ to represent integer labels $m$ through $n$. For each $Y$ above, there is a nonnegative function $E_Y$ with $\int_X^{16X}E_Y(t)\,dt\ll_M XL^{-M}$ for every $M$ such that for every subinterval $J$ of a cell

$$
\left|B_Y(J)-\int_J D\left(\frac{2\log Y}{\log t}\right)\frac{dt}{\log t}\right|
\ll X^{0.49}+\int_J E_Y(t)\,dt.
\tag{3}
$$

Take $E_Y$ to be the sum of the absolute deviations in (2) and the multiplicative average for rough labels with repeated factors. Those labels have bounded weight and total mass $O(X/Y)$. For other labels the coefficients are $1,0,-2,-6,-14$ in order of increasing number of prime factors. The integrals of the averages count full mass one per label away from the endpoints. Only $O(X^{0.49})$ labels can be affected by either endpoint. This proves (3).

Choose a grid of spacing $L^{-A-1}$ in $\log Y$ covering $[\beta\log N-1,\beta\log(2N)+1]$. All its $O(L^{A+1})$ points are in the uniform range. Within each of the two root families the cells are disjoint and lie in $[X,16X]$, using Bertrand's postulate in the prime case. For any fixed $K$ take $M$ sufficiently large in (3). Outside $O_{A,C,K}(N/L^C)$ cells, simultaneously at every grid point,

$$
\int_I E_Y(t)\,dt\le N L^{-K-A-4}.
$$

Indeed the exceptional count is bounded by $O(L^{A+1} XL^{-M}/(NL^{-K-A-4}))$. Discard also cells with $q-p>N/L^{A+1}$, at most $O(L^{A+1})$ by summing gaps.

For each remaining cell take grid points $\log Y_\pm$ within $L^{-A-1}$ of $\beta\log p\pm L^{-A}$. Uniformly for $t$ in the cell,

$$
\frac{2\log Y_\pm}{\log t}
=\beta+\frac{\pm L^{-A}+O(L^{-A-1})}{\log p}.
$$

Since $D'(\beta)>0$, the main term in (3) on any $J$ with $|J|\ge N/L^K$ has the indicated sign and magnitude $\gg |J|L^{-A-2}$. Both errors are smaller. At $Y_-$ all such pieces have negative balance. At $Y_+$ the whole cell has balance exceeding four for large $N$. Every equal partition into at most $(\log N)^K$ pieces has pieces at least this large since $H\ge4N+3$. Monotonicity brackets either first cutoff between $Y_-$ and $Y_+$, proving the first assertion in (1).

Finally, uniformly in the same range, the prime number theorem gives $R(p,Y)=F(\log Y/\log p)+O_M(L^{-M})$ for every $M$. To see the two-factor part, sum $1/(rs)$ over ordered prime pairs $r,s>Y$ with $rs\le p$, halve, and restore half the diagonal of size $O(1/Y)$. Replace the inner reciprocal sum by $\log(\log(p/r)/\log Y)$ with arbitrary logarithmic accuracy for $Y<r\le p/Y$. The bounded monotone weight permits the same partial summation for the outer sum. This yields $J_2(\log p/\log Y)$. The one-factor part gives $J_1$. Hence $F'(\beta)<0$ brackets the revised row forecast by the same two cutoffs for **every** sufficiently large $p$. This proves (1).

The distinction is quantitative. The multiplicative conclusion $z_4/p^\beta\to1$ in density is stronger than convergence of the measured exponents alone. For example, $2p^\beta$ gives the same limiting exponent but a different ratio. The proof allows sparse exceptions and supplies no effective height at which its bounds take over.

### 4.3. What can be proved about the size of one jump?

There is a separate mean calculation at the scale of a single prime step. For either family of Section 4, let the same prime $r=r(N)\sim N^\beta$ be used throughout the band $N\le p<2N$. Let $r^-$ be the preceding prime. Write $\Delta_r(I)=B_r(I)-B_{r^-}(I)$ and $U=2/\beta$. Then

$$
\frac{\sum_p\Delta_r(I_p)}{\sum_p H_p}
\sim\frac{\lambda}{r\log r},
\qquad
\lambda=\frac{2J_1(U-2)+6J_2(U-2)+14J_3(U-2)}{U-1}
=\frac{\beta^2 D'(\beta)}2
\approx0.80962582 .
$$

**Proof.** The cells in either family tile a long interval from $A\sim N^2$ to $B\sim4N^2$, apart from $O(N)$ endpoint squares. For consecutive prime roots the endpoint asymptotics follow from the prime number theorem. The jump counts the negative of the weights of labels $rm$ having least prime $r$. The weights are bounded here. Discarding endpoint squares costs $O(N)$, negligible compared with $N^2/(r\log r)$. Discarding $r\mid m$ and repeated primes in the rough cofactor costs $O(N^2/r^2)$ by summing reciprocal squares.

For the remaining labels the cofactor $m$ lies in $(A/r,B/r)$ and is a squarefree product of primes exceeding $r$. Cofactors with one prime have weight zero. For $j=2,3,4$ prime factors in the cofactor the credits are respectively $2,6,14$. Their counts, before weighting, are

$$
\frac{B-A}{r}\left(\frac{J_{j-1}(U-2)+o(1)}{(U-1)\log r}\right).
$$

Indeed, count ordered prime tuples divided by $j!$. Replacing one prime sum at a time by $dx/\log x$ is valid by the ordinary prime number theorem. For fixed other variables of product $m'$, the range is an interval with endpoints between $r$ and $B/(rm')$ when nonempty. The replacement error is $o(B/(rm'\log r))$ uniformly. The remaining reciprocal sums are bounded since the primes range from $r$ to a fixed power of $r$, and likewise for the continuous measures. The continuous product density at $x$ is $J_{j-1}(\log x/\log r-1)/\log x$ by Section 1. On this full cofactor interval $\log x/\log r=U-1+o(1)$ uniformly, giving the stated count. Summing the credits proves the formula. Differentiation of $D$ gives the last expression for $\lambda$.

This is a length-weighted mean at a **fixed** prime step across a band. It supplies neither a variance estimate nor a mean restricted to twins. At the level of scale, the predicted jump in a twin-width cell is roughly $0.81H/(r\log r)$. For comparison, if the residual scale grew like $\sqrt{p/\log p}$, its ratio to the jump would have order $p^{\beta-1/2}\sqrt{\log p}$, tending to zero. This conditional calculation illustrates why the observed 11% scale should not be extrapolated as an asymptotic constant.

**Comparison with the completed run.** Using $\lambda=0.8096258168276182$ throughout, compare each observed jump $\Delta_r$ in Section 3.5 with $J_r=\lambda H/(r\log r)$. At 19,531 the formula gives 1,678,315 to the nearest integer, versus the observed 1,677,434. Across all 104 steps from the initial cutoff 19,000 through 19,997, the median of $100|\Delta_r-J_r|/J_r$ was 0.281% and the maximum was 0.657%. The comparison uses every step in this one interval. It illustrates the scale of individual jumps but does not bound the cumulative error in the location of a crossing.

## 5. Reproduction

Run these examples in a terminal from the root of the fast ribbon package. The path to each script starts with the code directory.

Use the companion script *ribbon_scatter.cjs* with the original *twin_window_crossovers.csv* and the new *ribbon_64_twins_10m.csv* in the data directory. Run the commands from the directory containing the HTML note. It runs in Node.js without additional packages.

~~~powershell
node code/ribbon_scatter.cjs --constants
node code/ribbon_scatter.cjs
node code/ribbon_scatter.cjs --near-tie
node code/ribbon_scatter.cjs --recount
~~~

The default command checks completeness, recomputes the forecasts and reports the split minima and residual scales. In the bins, the columns are the upper endpoint, cell count, total misses and early misses. The near-tie command recomputes the two largest reciprocal comparisons. The optional recount is slower. For the 215 input cells it sieves out primes through 41, then enumerates all surviving rows in order and assigns each label to the first row that hits it. This checks 14,190 integer balances at the 66 prime cutoffs from 41 through 397, as well as the prime counts. For the 64 additional cells it uses the profile method of *ribbon_range.cjs* and checks the adjacent cutoff, prime count and six balances per row. The integer arithmetic in the two finite table checks is within the exact range used by the script.

For the common-threshold proof, at each required cutoff compute $L=\sum_a\lfloor 2^{50}/a\rfloor$ over the eligible rows. If there are $n$ such rows, then $L\le2^{50}R\le L+n$. The script uses integer division and verifies strict separation of all adjacent enclosures after sorting the 215 values. It also certifies the forecast at $c=49907/50000$ by exact cross-multiplication at the lower observed cutoff and its two neighbors. The remaining forecast diagnostics use floating-point arithmetic. The constants are defined by integrals and evaluated numerically at three quadrature orders.

For the completed calculation in Section 3.5 use *ribbon_check11.cjs* and the 50-record journal. The bundled copy is in the data directory.

~~~powershell
node code/ribbon_check11.cjs data/check11.jsonl
node code/ribbon_check11.cjs data/check11.jsonl --blocks
node code/ribbon_check11.cjs data/check11.jsonl --steps
~~~

The first command audits 5,250 saved balances, scores the predictions, checks the integer inequalities and optimizes the partitions. The other commands print the 50 block rows and 104 changes in CSV format. The audit uses the recorded counts. An independent enumeration would require a fresh run of the multiplication-table program.

## References

1. A. Languasco and A. Zaccagnini, [A Diophantine problem with prime variables](https://arxiv.org/pdf/1206.0252), equation (5) and Lemma 2 at $k=1$.
2. J. Teräväinen, [Almost primes in almost all short intervals](https://arxiv.org/pdf/1510.06005), Lemma 8 at $k=1$.
3. E. W. Weisstein, [Buchstab Function](https://mathworld.wolfram.com/BuchstabFunction.html), for the defining equation. The choice of a value at the endpoint 1 does not affect the integrals.	   
