# A · Exact dual and a reserved slot for rare wins

For one harm and $\beta=1$, use raw rewards and let $c$ be the candidate ratio. This section eliminates the M153G tag tree by dynamic programming. It keeps all public histories and all randomized policies in the original optimization.

## Why the reduction is sharp

At a date with $n$ jobs remaining, tag each node with $(j,i)$, the higher policy's pre-job remaining count and audit bit. Only tags feasible under an exactly filled schedule occur. Such a policy can achieve the optimum since whenever the remaining count equals the remaining horizon, taking every job maximizes the remaining reward. In the low process, independently simulate each current tag conditional on that date's likelihood, using the high system's kernel. The tag prefixes have masses $p_h$ and likelihood masses $x_h$. Each parent of mass $p$ has child $p_h$ summing to $p$ and child $x_h$ separately summing to $p$. At a given date, each $j$ has the same total in the two flows since it is predictable in the high process. Its clean mass equals the preceding clean mass moving into that state, with all mass initially at $k$.

On this unrestricted product of one-date tag sets the marked reward is $A=\sum i x_h$ and the low tag-only optimum $V$ is no larger than the actual low optimum. Conversely, any positive clean flow satisfying the constraints realizes the likelihoods $x_h/p_h$ in a low tag tree. At each high counter $j$, draw a fresh label $h$ from all current nodes ending at count $j$ with weights proportional to $p_h$. Issue the corresponding likelihood and update the counter by the tag, independently of audits actually performed. The count equations ensure unit conditional means, identical likelihood histograms, and feasibility of the recommended policy earning $A$. Independent unused public copies give a common clean reference. The likelihood tilts supply the harm laws. Boundary solutions are limits by mixing in the product of one-date tag marginals of a uniform $k$-subset schedule with unit scores. This has full support on the product and $V$ is continuous as a finite maximum. Consequently the minimum $c$ giving $\max(A-cV)\le0$ on the closed flow polytope is the exact supremum.

## Eliminate histories

Price the two count equations by arbitrary real numbers $q_{n,j},W_{n,j}$ with $W_{0,0}=0$. The resulting coefficients for the likelihood and clean flows are respectively
$$
 u_{ji}=i-q_{n,j},\qquad v_{ji}=q_{n,j}+W_{n-1,j-i}-W_{n,j}.
$$
The outer constant is $W_{m,k}$. These signs follow by telescoping along the clean count flow. Dualizing the count equations is exact by finite LP duality, since $V$ is a finite maximum of linear functions. The scaled low strategy has per-node bound $c$ and branch budget $ck$. Fractional decisions are exact since rounding their cumulative totals divided by $c$ using one private uniform offset realizes the corresponding marginal probabilities with the path cap. For fixed prices interchange the remaining flow maximum and policy minimum by finite bilinear minimax. The two child flows can now split independently.

Let $d_n(b)$ denote the minimized worst loss for $n$ remaining dates, branch budget $b\ge0$, per unit parent mass. It starts at $d_0=0$. Write $U=\max u$, $V_0=\max v$, and $H_j=\max(v+j u)$ over the current tags, with $j$ in $H_j$ now a real slope index. Bound the largest residual likelihood coefficient by $a$. The minimal necessary expenditure is $(u-a)_+$ for each tag, sufficient because continuation loss decreases with remaining budget. Thus
$$
 d_n(b)=\min_{a\ge U-\min(c,b)}
 \left[a+\max_{\rm tags}\{v+d_{n-1}(b-(u-a)_+)\}\right].
$$
If $d_{n-1}(b)=\max_s(D_s-sb)$ with $s=0$ or $s\ge1$, the objective is the maximum over $s$ of two lines in $a$,
$$
 D_s-sb+V_0+a,\qquad D_s-sb+H_s+(1-s)a.
$$
For $s=0$ these coincide. The first family increases with unit slope. The second for $s\ge1$ is nonincreasing. Minimizing takes the largest of the increasing family at the lower endpoint and all pairwise crossing heights between the two families. Indeed any height above those bounds allows $a$ equal to the largest permitted by the increasing family, simultaneously satisfying the endpoint and all nonincreasing lines.

Hence generate the following pairs of slope and intercept for $d_n$ from the preceding lines. Take their pointwise maximum.
$$
 (s,D_s+V_0+U-c),\qquad(s+1,D_s+V_0+U),
$$
$$
 \left(1+s(1-1/j),\ (1-1/j)(D_s+V_0)+(D_j+H_j)/j\right)
 \quad(j\ge1).
$$
This proves the slope induction. The full LP minimizes $c\ge0$ with every new intercept lower-bounded by the corresponding right sides, each price maximum represented by inequalities, and $D_s-sck+W_{m,k}\le0$ for every final slope. All slope sets are finite and rational independently of the optimizing prices. Monotonicity in preceding intercepts proves that epigraph inequalities are exact. The number of potential slopes can still grow rapidly.

## Certificates without enumerating all slopes

The solver starts with integer slopes and a subset of their generating inequalities. Omitting any of the full LP inequalities gives a **lower** bound on the exact ratio. For every trial price vector the recurrence above gives the full loss, retaining only the upper envelope on $b\ge0$ after each date. Dropping dominated lines at fixed prices is exact since the next recurrence only evaluates the preceding function on that domain. Add the inequalities defining surviving lines and repeat. Floating-point optimization proposes prices. The final restricted LP and the full-envelope test use fractions. No convergence assumption is needed when the two bounds meet.

The restricted LP uses nonnegative variables, splitting free prices into differences. For the lower side the code independently solves for multipliers of these rows, nonnegative on $\le$ rows and unrestricted on equations, and verifies that their combined coefficients dominate the negative objective and their combined right side is $-c$. Thus the lower side also has a rational certificate. At unrestricted activation the exact sweep adds $(6,2),(6,3),(8,1),(8,2),(8,4),(9,3),(10,1),(10,2),(12,3),(12,4),(16,1),(16,2)$. This method uses separate tests only. Retaining the entire likelihood sequence would invalidate the fresh-label reconstruction.


## Reserving a slot for rare wins

For $\beta=1$ use a mass $a$ of ordinary trials, each winning with chance $p$ and paying $1/p$. The rest are rare trials winning with probability $\epsilon$ and paying $1/\epsilon$. In the lower system the type is fixed, giving raw value at most $ak/p+(1-a)m$. The higher system assigns ordinary trials to those with fewest previous ordinary wins, regardless of realized audits. Take at most $k-1$ ordinary wins and the first rare win. If $F_t(j)$ denotes the probability of fewer than $j$ ordinary wins through $t$ jobs, the expected raw payoff in the limit $\epsilon\downarrow0$ is at least
$$
 \sum_{t=0}^{m-1}(1-a+\min(F_t(k-1),a)).
$$
Indeed any previous rare win has probability at most $m\epsilon$ and its effect on expected later rare reward vanishes. The ordinary win CDF obeys the M153F recurrence, initialized at one for $j>0$ and zero for $j=0$. Subtract $p[\min(F_t(j),a)-\min(F_t(j-1),a)]$ from $F_t(j)$ and floor the result to units of $10^{-16}$. Both input coefficients are nonnegative wherever differentiable and the update is continuous, hence rounding gives a lower bound. The code searches a small rational grid for $2\le k$, $m\le\min(1000,6k)$. Both witnesses preserve one-date histograms and unit conditional means. As above independent clean copies provide identical public clean laws and the likelihoods specify admissible harm tilts. No claim is made that these pairs match the linked report.

For exact reproduction of the rare trials, set $a_0$ to $(k-1)/m$ or $j/20$ for $8\le j\le18$, and take $p=\min(1,(k+i)/(m a_0))$ for $i=-1,0,1$. The implemented assignment mass is $a=10^{-16}\lfloor10^{16}a_0\rfloor$. This same rounded mass enters the low upper and high payoff.

## Acceleration and direct policy check

For larger horizons the solver restricts row generation to inequalities implicated at the current root budget and two nearby budgets. This does not alter either certificate. In the mixed term, first set $F(b)=d_{n-1}(b)+V_0$. Its envelope contribution is
$$
 F(b)-b+\max_{j\ge1}\{(D_j+H_j)/j-F(b)/j\}.
$$
Intersect the intervals for the active line of $F$ with those of this second envelope evaluated at $F(b)$. This eliminates the quadratic cross product of all slopes in one backward pass. Since the lower LP only uses a subset of the resulting valid inequalities, a poor numerical proposal can delay certification but cannot inflate the exact lower result.

For a direct upper test, at every rational knot $b$ of the proposed loss envelope $D$ take $a=D(b)-d_{n-1}(b)-V_0$. At each tag check that $y=(u-a)_+\le\min(c,b)$ and $a+v+d_{n-1}(b-y)\le D(b)$ by rational arithmetic. These are the original tag-policy inequalities before elimination of $a$. Interpolate expenditures and $a$ linearly between adjacent knots. Convexity of the previous bound preserves both inequalities, and for the final flat segment reuse the final policy while ignoring extra capacity. The root bound is checked separately. This verification does not rely on complete discovery of the active slopes.

The accelerated sparse verifier uses the solver's suggested support and active equations to reconstruct both prices and row multipliers. It eliminates shortest equations first and chooses the least frequent available pivot in each. All row inequalities, signs, dual inequalities and equality of objectives are tested in exact arithmetic. In particular the accelerated implementation also has no dependence on trusting a floating-point optimality tolerance.
