# B · Successive replacements, price slack and rare lotteries

## Two separate-test controls

For $\beta=1$ let $H$ and $J$ be the higher and lower raw optima, so $H\le m$. The M153F price recursion certifies $\alpha H-J\le s$ as follows. Before the last $h$ jobs, use reference reward $(\alpha L-\lambda)_+$, and on the last jobs use $\alpha L$. On the high system the scaled reward exceeds this reference in expectation by at most $k\lambda-\min(\lambda,\alpha h)$. Retaining an audit for the last segment costs an early price and retaining none forfeits the segment's conditional mean. On the low system, bound expected reference minus attainable reward by $v_h(y)=\alpha h-\min(h,y)$ on the final segment with $y$ units left. At each earlier date choose $u\le\min(1,y)$ nonnegative and spend $u$ above the price and $(u-\alpha)_+$ otherwise. The coefficient on $L$ in the shortfall is at most $\alpha-u$, so any such choice gives a new bound
$$
 v_{n+1}(y)=\alpha-u+\max(v_n(y-u)-\lambda,v_n(y-(u-\alpha)_+)).
$$
Fractionally mixing adjacent policies interpolates bounds and rounding cumulative audits by a single uniform offset is exact. The reference expectation is common, whence $s=v_m(k)+k\lambda-\min(\lambda,\alpha h)$. The implementation uses the existing integer rounding and a separate direct check.

The improvement uses **negative** slack. For $s<0$, $J/H\ge\alpha-s/m$. In each row $\alpha=a/g$, $\lambda=p/g$, and the final column gives $10^6 g s$.

| $m$ | $k$ | $g$ | $a$ | $p$ | $h$ | Scaled slack |
|---:|---:|---:|---:|---:|---:|---:|
| 200 |100|500|250|250|1|−25000000000|
| 300 |100|600|448|455|1|−499774697|

## A comparison using linked scores

Assume $m>k$, $\beta=1$, and denote $x=m/k$. Use the low score-only optimal value $J$. It is no greater than the low value with additional context. The clean conditional likelihood means persist when conditioning on score history alone, by the tower property. Let $Y$ be the nonnegative martingale in the finite dual, with $p=EY_0$ and $d=E\sum(L_t-Y_t)_+$, so $J=kp+d$. Because $Y$ is a function of the linked scores, every function of the joint score and price path transfers to the high system. Nothing requires $Y$ to be a martingale there.

Fix $e\in(0,1/2)$ and $c>0$. Write
$$
 E_0=\frac1{2ke(1-e)},\quad \gamma=c(1-e),\quad M=1/\gamma .
$$
Take a positive floor $f$ such that $A=1-c(1-2e-e/f)\in(0,1]$. Fix $T\ge f$. Start $k$ slots at value $T$ each. At date $t$ let
$$
 w=(Y_t-1)_+,\quad z=(Y_{t-1}-1)_+,\quad
 u=(\min(L_t,Y_t)-1)_+ .
$$
Replace a minimum slot of value $b$ by $u$ if $u>b$. The sum in the slots at the end dominates all sums of up to $k$ bonuses $u$. Hence even a policy with extra context has
$$
 H\le k(1+T)+d+ E\sum_t(u-b)_+ .
$$
This is an upper relaxation only.

### Charging a replacement

Let $\phi(y)=(y-1)_+^2-(y-1-M)_+^2$ and $D=\phi(Y_t)-\phi(Y_{t-1})-\phi'(Y_{t-1})(Y_t-Y_{t-1})$. Put $R_t=(A-b/u-\gamma u)_+$ on replacements and zero otherwise. We claim
$$
 (u-b)_+\le w R_t + c z L_t + \frac{c}{4e}D. \tag{1}
$$
On a replacement with $u\le M$, $D\ge (u-z)_+^2$ since $w\ge u$ and the divergence is increasing for upward jumps, with exact quadratic curvature up to $M$. The last two terms in (1) therefore dominate
$$
 c u(1+u)-ec(1+u)^2\ge \gamma u^2+(1-A)u
$$
by minimizing over $z$ and using $u\ge f$. For $u>M$, $z\ge M$ suffices by $cM\ge1$. For $z<M$, convexity and the linear extension past $M$ give $D\ge(M-z)^2+2(M-z)(u-M)\ge(u/M)(M-z)^2$. Then the last two terms are at least $(u/M)[c z M+c(M-z)^2/(4e)]\ge(u/M)\gamma M^2=u$. This proves (1) in all cases.

### Accounting for price declines

Suppose every increasing sequence of replacements in one slot has total $R_t$ at most $V$. Define $W_t=(Y_t-1)_+$, $q_t=E(1-Y_t)_+$. Thus $W$ is a submartingale in the score filtration, $E W_t=p-1+q_t$, and $q_t$ is nondecreasing. Conditional Jensen gives $q_{t-1}\le E(L_t-Y_t)_+$ for $1\le t\le m$.

Set $C_t=\min(kV-\sum_{i<t}R_i,(m-t+1)V)$, known before the current score. Then $C_t-C_{t+1}\ge R_t$, $C_{m+1}=0$, since each $R_t\le V$. Telescoping gives
$$
 E\sum_t W_t R_t
 \le kV E W_0+ E\sum_t C_t(W_t-W_{t-1})
 \le V\left[k(p-1)+\sum_{j=m-k+1}^{m}q_j\right]
 \le V[k(p-1)+d+1].
$$
The second inequality uses nonnegative conditional drift to replace $C_t$ by $\min(k,m-t+1)V$ and sums differences of $q_t$. The final one uses $q_m\le1$. This accounts for late price changes without reserving a block of jobs.

The remaining terms in (1) sum in expectation to at most $c[m(p-1)+d]+k E_0p$. Indeed $E z L_t=E z$ and the divergences telescope to at most $2M E W_m\le 2M p$. Write $v=J/k-1\ge0$ and $b_0=d/k$. Combining the inequalities gives
$$
 H/k\le 1+T+V/k+E_0+(V+cx+E_0)v+[1-c(x-1)-E_0]b_0 .
$$
For $E_0<1$ choose $c=(1-E_0)/(x-1)$. Then
$$
 \boxed{H/J\le\max(1+T+V/k+E_0,\ V+cx+E_0).} \tag{2}
$$

### Certifying the sequence bound

Rescale a replacement from $b$ to $u$ as a step from $s=\gamma b/A$ to $y=\gamma u/A$. Then $R_t\le A(1-s/y-y)_+$. In computing an upper, any zero-gain step may be deleted, since lowering the previous value increases the next gain. For $G=20$ use nodes $G/i$, $1\le i\le9000$. If the current value is at least $G/i$ and the next lies in $[G/j,G/(j-1))$, then the normalized gain before taking a positive part is at most $1-(j-1)/i-G/j$. The bin $j=1$ extends to infinity. The case $j=i$ cannot give positive gain, so every positive step moves to a strictly smaller index. In ticks $S=10^{12}$ set
$$
 D_i=\max\left(0,\max_{1\le j<i}\left[D_j+S-
 \lfloor SG/j\rfloor-\lfloor S(j-1)/i\rfloor\right]\right).
$$
Induction gives $V=A D_i/S$ for $T=\max(f,AG/(\gamma i))$ as a valid upper. The implementation tries rational parameters and uses a line envelope for this recurrence. Only the validity of the chosen indices matters. The independent check evaluates all predecessors and all 9,000 entries. The score-only price is used exclusively to derive a lower-system comparison. The high policy can use its complete public information throughout.

## Late revelation of a rare lottery

The two-regime witness targets the smallest plotted $x$ values at 100 audits. Take $k-1$ dates paying one. At launch draw a regime with probability $1/b$ for the first case and $1-1/b$ for the second, with $b\ge1$. Tell the high system at launch and the low system only when the final $f=m-k+1$ dates start. In the first case each subsequent likelihood is $b$ with probability $1/b$, zero otherwise. In the second it is $1/\epsilon$ with probability $\epsilon$, zero otherwise. Use fresh independent trials and the exact same likelihood path law. Both systems retain conditional mean one. The common clean product and likelihood tilt argument in the single-harm proof applies.

The low price martingale starts at one and jumps to $b$ in the first regime or zero in the second. It bounds the low raw payoff by $k+(1-1/b)f$ after charging all residual likelihood mass in the second regime. In that regime the high policy uses all $k-1$ early units and takes the first rare win. As $\epsilon\downarrow0$, its expected reward tends to $m$ by the binomial expansion. In the first regime it uses $k-j$ early units and takes the first $j$ wins, $1\le j\le k$. Thus for $Z\sim\mathrm{Bin}(f,1/b)$,
$$
 \Gamma_B\ge\frac{(1-1/b)m+(k-j)/b+E\min(j,Z)}
 {k+(1-1/b)f}.
$$
The finite search uses $b$ on a grid of tenths, summing exact binomial tails. The alternate check gives the same values. At $m=200,300$ the best tested $(b,j)$ are $(1.7,58)$ and $(1.9,100)$, giving ratios at least 1.15626 and 1.23600. The same design was weaker than the win ladder at 500 and 1,000 dates.

## What limited further tightening?

1. **One price for all slots.** Bounding every selected price by the running maximum only needs a crossing probability. It counts every visit to a new maximum as if all $k$ slots could be filled there. Successive replacements instead charge each slot only for its own increasing sequence.
2. **Unshifted replacements.** The same calculation with price $Y$ in place of $(Y-1)_+$ loses the blind baseline. In particular it charges the entire initial price for climbs that start at unit likelihood. The shifted calculation pays the explicit $+1$ in (2) but the sequence term multiplies only the low bonus up to a terminal error. This was especially useful on long calendars.
3. **Changing the time charge.** At constant $c$, reducing the penalty makes the sequence more profitable and retains a positive coefficient on $b_0$ once $c<(1-E_0)/(x-1)$. Increasing the late penalty alone also costs more when the price drops below one late. A sharper time-dependent comparison would need to track when the slot values and the expected price deficits change together. Simply removing the divergence charge would invalidate (1) on upward jumps.
4. **Changing the end of a ladder.** Switching to a rare lottery improves the two smallest tested calendars. At the next two the win-index ladder already earns more. The rare lottery contributes residual both to the high reward and to the low price bound, which limits how much ratio it can generate.

Neither a complete finite linked recursion at 100 audits nor a proof of a 1.10 factor for every configuration follows from these attempts.
