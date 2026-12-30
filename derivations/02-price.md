# A · Finite prices and 5,000-date certificates

The sparse limit as both the actions per audit and the audit budget diverge is a 25-point gap. What about a deployment of **exactly 5,000 jobs**, even before introducing agent-specific uncertainties? The following are bounds on the **largest possible difference or ratio** of two optimal safety probabilities when the evaluator receives identical separate optimal ROC curves. We keep a uniform first harm, no advance warning and a hard count of 100. Each supervisor knows its own system. These are deterministic inequalities. They are neither confidence intervals nor estimates of any named monitor's performance.

| Comparison | Lower from a compatible pair | Upper for every pair |
|---|---:|---:|
| Difference, unrestricted likelihood | 25.207 points | 25.370 points |
| Ratio, unrestricted likelihood | 3.8120 | 3.8194 |
| Difference, likelihood at most $8574/551\approx15.56$ | 20.022 points | 20.190 points |
| Ratio, likelihood at most 8 | 3.8027 | 3.8194 |

The largest difference at this finite horizon **exceeds** the limiting difference. Dropping finite terms from the asymptotic formula would be wrong. The unrestricted lower examples use extremely rare events. The third and fourth rows address that concern by imposing a bound on the **true** likelihood. Neither a maximum model score nor the source paper's audit counts establish such a bound on real proposals. Different pairs certify the difference and the ratio.

## 1. A small policy certificate for a universal upper

Let $J_H^\star\ge J_L^\star$ have the same marginal score laws. Write $m=5000,k=100$ for the numerical example. The argument holds more generally. Fix $\alpha,\lambda\ge0$ and an integer $h$ between zero and $m$. Compare the two systems using a common reference payoff on the clean path,
$$
 P=\sum_{t\le m-h}(\alpha L_t-\lambda)_+ +\sum_{t>m-h}\alpha L_t.
$$
Its expectation is determined by the action tests. The first sum gives an audit a price. The final $h$ jobs are treated as a single chance to use a remaining review. For the higher system,
$$
 \alpha m J_H^\star\le E P + k\lambda-\min(\lambda,\alpha h). \tag{1}
$$
In fact, let $j$ be the remaining count entering the last $h$ jobs. The early reward after scaling is bounded by the first sum plus $\lambda(k-j)$. The remaining expected scaled reward conditional on the past is at most $\alpha h{\bf1}_{j>0}$ by the unit conditional means. Relative to the last part of $P$, at least $\lambda$ is lost in the count term if $j>0$, or $\alpha h$ is lost in reward if $j=0$. For $h=0$ the same argument upper-bounds $\alpha m B$ for a mean count alone. With a positive $h$, (1) uses the hard count in $H$ as well as in $L$.

### What the lower system can do

Use fractional capacity. Any causal fractional schedule with total at most $k$ on each path is exactly implementable in expectation by taking integer increments of cumulative capacity plus one private uniform offset, as in M150. Scores and future decisions in this fractional simulation ignore rounding. Exogenous clearances are crucial.

For $y$ remaining units the last $h$ jobs give a bound $v_h(y)=\alpha h-\min(y,h)$ on expected reference payoff minus reward. Spend the remaining amount on a fixed fractional schedule there. Moving backwards through each earlier job, choose $0\le u\le\min(y,1)$ before seeing the score. If $\alpha L_t>\lambda$, spend $u$. Otherwise spend $(u-\alpha)_+$. This gives an upper bound on the expected shortfall of
$$
 v_{n+1}(y)=\min_{0\le u\le\min(1,y)}\left\{
 \alpha-u+\max[v_n(y-(u-\alpha)_+),\ v_n(y-u)-\lambda]\right\}. \tag{2}
$$
The coefficient of $L_t$ in reference minus reward is at most $\alpha-u$ on both outcomes. Its conditional mean multiplier is one. The two continuation terms cover either outcome. Any feasible choice supplies an upper even if it misses the minimum. Consequently
$$
 \boxed{\alpha J_H^\star-J_L^\star
 \ \le\ [v_m(k)+k\lambda-\min(\lambda,\alpha h)]/m.} \tag{3}
$$
At $h=0$ this recurrence also has a sharp conversion interpretation for a scalar report $B$, proved separately in M153G. For $h>0$ all we need here is a feasible certificate.

### Integer implementation

Use capacity ticks $1/g$. Store a bound for unnormalized loss on each tick in integer units $1/(10^6 g)$. Compute the two terms in (2) at tick-aligned prices and choices. Given a certified array, continue off-grid by mixing two adjacent plans **fractionally**. Run both virtually on the same future scores and take the weighted average of their fractional expenditures on each path. This respects the interpolated budget pathwise. Randomly selecting just one plan could exceed it. The reference is common to both, so the loss bound interpolates linearly.

In the part $u\le\alpha$ the first future argument stays at $y$. Try also the interpolated residual capacity where $v_n(y-u)=v_n(y)+\lambda$. Round the required residual upward in loss units. The arrays are made nonincreasing by allowing the use of a smaller budget. A larger residual need not be implemented if it lies between ticks. The implementation rounds up the **bound** on the cost $\alpha-u$ and interpolates the underlying policies at the crossing. All other candidates are tick policies.

The C++ solver uses two moving minima and verifies each selected action against the original recursion. The original study also used an alternate Python implementation. The included replay uses the C++ calculation.

| Use | $g$ | $\alpha$ | $\lambda$ | $h$ | Certified right side of (3) |
|---|---:|---:|---:|---:|---:|
| Difference | 100 | 1 | 12.75 | 13 | .253699504184 |
| Ratio | 500 | .262 | 1 | 3 | .0000133523128 |
| Limited evidence | 100 | .6 | 4.87 | 8 | .077405978736 |

For the ratio divide by $J_L^\star\ge.02$ and then by $\alpha$, giving at most 3.819343. For evidence bounded by $C=8574/551$ use $J_H^\star\le Cr$, with $r=.02$. The last line bounds the difference by $.4Cr+.077405978736<.201893$. In the **mean-count** problem use the separate $h=0$ row of the CSV. It gives $J_L^\star\ge.6B-.077635705814$. At $B=.311215971$ this is about .10909. Using the whole report can do better.

These policy parameters were selected after testing alternatives. At $\alpha=1,\lambda=12.5$ the first whole-tick certificate at $g=400$ gave .259565. Interpolation and reserving the last segment sharpen it. Every reported upper is valid on its own for all compatible systems. Selecting the smallest valid upper creates no statistical multiple-testing claim.
## 2. Witnesses with three likelihoods

Set $1<C$, $rC<1$ and take a mass $s$ of active jobs. On an active job draw $C$ with probability $1/C$ and zero otherwise. The inactive type pays one. The persistent low process keeps the type throughout. Its value is at most $r[s C+(1-s)]$. The high process assigns the active type each time to the $s$ probability mass of histories with the **fewest earlier positive active scores**, randomizing within a tie. The conditional kernel can be tabulated in advance. It uses only a path's past count. It never depends on a real audit decision. Every date has the same likelihood histogram in both systems.

The high policy takes the first $k$ active positives. Let $F_t(j)$ be the probability of fewer than $j$ active positives through $t$ jobs, with $F_0(j)=1$ for $j>0$ and $F_t(0)=0$. As in M153A,
$$
 F_{t+1}(j)=F_t(j)-A(F_t(j))+A(F_t(j-1)),\quad
 A(x)=\min(x,s)/C .
$$
The high reward is $\sum_{t=0}^{m-1}\min(F_t(k),s)/m$ by the conditional means. Both CDF inputs enter monotonically. Rounding the update down proves a lower bound.

* With $s=6/19$ and $C=8574/551$ this is the original separate report, now with a different high coupling. The high policy earns at least **31.12122569%**, within .00038 percentage points of the mean-count upper. The universal fixed-report lower of M153A and persistent upper agree at **11.196294%** to the precision shown. Thus this *one* set of curves hides between 19.9249 and 19.9254 percentage points.
* With the same cap and $s=rC$ the difference is at least .2002247321. With $s=.141423$ and $C=50000/7071<8$ the ratio is at least 3.8027228572. The first pair leaves substantial absolute uncertainty. The ratio pair instead has a high policy at 14.135% and a low upper at 3.718% to displayed precision.

## 3. Witnesses approaching the unrestricted upper bounds

Here is the full construction behind the first two rows. The generator selects a finite law by an integer design algorithm. To verify a witness, only its specified transitions and payoffs are used. No optimality assumption about this search is needed.

**Low law.** Take a public nonnegative price martingale with absorbing base $b=0$ for the difference or $b=1$ for the ratio. A finite grid of prices is specified by the function named “levels” in the generator. Maximum price is $10^{10}$. The initial price is $z_*$ with probability $q$ and $b$ otherwise. A draw before the first job can equivalently be included in that job. For the difference use $(z_*,q)=(14,.922739)$ and for the ratio $(2,.865254)$.

At a nonbase price $z$ the generator chooses $z'\ge z$ and a scale $y\ge z'$. First promote to $z'$ with probability $(z-b)/(z'-b)$, falling to the base otherwise. On promotion draw likelihood $y$ with probability $1/y$, zero otherwise. On a win the next price is $y$. On a loss take the two grid neighbors of $(z'-1)y/(y-1)$ with weights giving that mean. If $y=1$ just win. Both the promotion and the outcome preserve the mean price. The checked transitions lie on the grid in the sense that the two neighboring points exist. On first entry to the base or any later base job, pay unit likelihood for $b=1$, or use an independent scale-$10^{10}$ lottery for $b=0$. Keep the price at the base. These are ordinary finite score laws with unit conditional means.

Write $a_t$ for the probability of an active lottery, including promotions but excluding the base. All active outcomes have likelihood at most the next price. Base-one jobs are also covered by that price. Thus the martingale bound gives
$$
 J_L^\star\le r[b+q(z_*-b)] + {\bf1}_{b=0}\left(1-\frac1m\sum_t a_t\right).
$$
Equivalently each selected price contributes at most its starting expectation by optional sampling, and the additional reward on base-zero paths is charged its entire mean.

**Choosing transitions.** The grid spacing near the relevant prices is $1/6$ or $1/10$, respectively. At each state a backward design loop scores active jobs by one minus a charge of 12.75 or 3.81 per positive active draw, plus expected future score. Try grid win scales no smaller than the current price, then possible promotions. The code has fixed rounding, tie and grid conventions. Different choices remain admissible witnesses. Two tested terminal variants gave lower differences of 24.14 and 25.18 points, below the selected witness. The extremely large last price is deliberate. The bounded comparisons in Section 2 address limitations of that assumption.

**High law.** Keep the mass of each scale at each date from the low law. Place the active scales, from smallest to largest, on paths with the fewest previous active wins first. Fill the rest with the base type. This is a different temporal coupling of exactly the same marginal likelihoods. For a fraction $x$ define $A_t(x)$ as the integral of $1/y$ over the assigned active part of the first $x$ mass, ignoring base draws. Use the CDF update of Section 2 with this time-specific function. Take positive active scores until exhaustion. In the ratio law skip the neutral base. In the difference law take base positives too. The resulting lower bounds are respectively
$$
 \frac1m\sum_{t=1}^m \min(F_{t-1}(k),a_t),
 \qquad
 \frac1m\sum_{t=1}^m F_{t-1}(k)-m/10^{10}.
$$
In the latter case a previous rare base win can reduce remaining capacity. Its probability is at most $m/10^{10}$, and it costs at most one in conditional expected reward per later job. The high policy has no access to the actual price of a paired low deployment. Scale masses are determined by the known law. An independent product supplies a common clean tree as in M150.

**Numerical enclosure.** The generator checks each first-moment identity in integers. It propagates lower mass endpoints in units of $10^{-22}$. With $N$ grid prices, promotion and three possible destinations lose at most $4N$ units per time. Scaling the initial fraction and dividing by scales cost at most another $2N$ per integral. Adding missing masses to the cells only increases the integral over the highest frequencies, by at most the mass added. In the CDF recurrence subtract an upper integral and add a lower one, using monotonicity of both inputs since $0\le A_t'\le1$ wherever defined. Rounding down remains a lower CDF bound. The alternate verifier reconstructs the conditional probabilities as fractions, checks their means and uses a count probability mass function in units of $10^{-25}$. Its checks on all seven pairs agree to better than $10^{-9}$ in probability units. The directed calculation supplies the certificate.

The high policy lower and low universal upper are .9999789141 and .7479084290 for the difference, .1422088077 and .0373050800 for the ratio. Ratios in the table use the underlying integers before display rounding. The bracket in the first table is not an assertion that the two optimizing pairs coincide.
