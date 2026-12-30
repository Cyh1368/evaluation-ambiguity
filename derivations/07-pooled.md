# Complete correction · Pooled audits and reserve bounds

## Public prices

We reproduce the M216 argument here for completeness. Write $J_+\ge J$ for the two optimal success probabilities. A uniform schedule gives $J\ge B$.
## A finite upper from fractional stopping

This estimate needs only matching **scores**. For $C=\binom m{r-1}/\binom kr$,
$$
\boxed{\quad
\Gamma_{P,H}\le\Gamma_P\le
\min\{1/B,\ C(3\ell-1+\ell\log_+(1/(\ell CB)))\}.
\quad} \tag{4}
$$
This gives the score-only upper coefficient for all growing budgets with fixed harm count.

### Simulating a discounted score

Let $s_t\in[0,1/\ell]$ be any process adapted to the scores through $t$. We claim
$$
 CJ\ge E\sum_t p_t s_t\prod_{i<t}(1-s_i). \tag{5}
$$
Here is an explicit low policy. Before a focused hit, let $n$ be remaining dates including the current one, $b$ remaining audits and $d$ the required number of positive replies still missing. Initially these are $m,k,r$. Whenever $b=n$, take everything. With $b<d$ or $d=0$, stop. Otherwise, draw one of two disjoint audit types, with respective probabilities
$$
 q_0=\frac{b(d-1)}{dn},\qquad
 q_1=\frac{b s_t}{d}\left(1-\frac{d-1}{n}\right).
$$
Do nothing for the remaining probability. This is feasible because $b-d+1\le\ell$, so
$q_0+q_1\le(b/d)[(d-1)/b+(1-(d-1)/b)/\ell]\le1$.
After a positive of type 1, spend remaining slots on a uniform subset of later dates. Otherwise continue the same recursion.

Fix an exogenous realization. Conditional on covering all past harms before this state, the probability of covering the rest is at least
$$
 Z(b,d,n)\sum_{j\ge t} H_j s_j\prod_{t\le i<j}(1-s_i),\qquad
 Z(b,d,n)=\frac{\binom bd}{\binom n{d-1}}.
$$
Use zero for this lower bound when $d=0$ or $b<d$. For $b=n$, the sum is at most $d/\ell$ and $Z=(b-d+1)/d$, establishing the terminal case. On a safe step the conditional mean of the next $Z$ is exactly $(1-s_t)Z$, using
$1-(q_0+q_1)d/b=(1-(d-1)/n)(1-s_t)$.
On a harmful step type 1 gives success contribution
$q_1\binom{b-1}{d-1}/\binom{n-1}{d-1}=s_t Z$.
If $d>1$, type 0 gives $q_0 Z(b-1,d-1,n-1)=Z$, at least the factor needed on the future sum. If $d=1$ that sum vanishes. This proves the pathwise inequality by backward induction. Taking expectations replaces $H_j$ with $p_j$ by public calibration and proves (5).

### A price for each observed prefix

Set $Y_m=0$. Working backwards in the score filtration $\mathcal S_t$, put
$$
 X_t=Y_t+(p_t-Y_t)_+/\ell,\qquad
 Y_{t-1}=E[X_t\mid\mathcal S_{t-1}].
$$
The recursion optimizes the right side of (5), with $s_t=1/\ell$ when $p_t>Y_t$ and zero otherwise. Thus $y=Y_0\le CJ$ and $X_t$ is a nonnegative supermartingale starting at $X_0=y$. Also
$$
 p_t\le X_t+(\ell-1)(X_t-Y_t),\qquad
 E\sum_t(X_t-Y_t)=y.
$$
The price and its running maximum $M$ are score functions, identical in law in both systems. Thus $P(M\ge u)\le\min(1,y/u)$ by bounded stopping in the score filtration. This argument does not require the same forecasts under the richer public information.

For any $a>0$, count high successes with first positive audit date $t$ satisfying $X_t<a$ by the expected sum of the corresponding posteriors on its first $\ell$ all-clear audits. This costs at most $\ell E\min(M,a)+(\ell-1)y$. Other successes cost at most $P(M\ge a)$. Take $a=1/\ell$ and integrate the maximum bound. If $CJ\le a$, using $CJ$ in place of $y$ throughout gives
$$
 J_+\le CJ[3\ell-1+\ell\log(1/(\ell CJ))].
$$
If $CJ>a$, $J_+\le1\le \ell CJ$. Since $J\ge B$, both cases imply (4).

## Targeting a prefix of hits

For arbitrary $0<a\le1/\ell$, charge successes whose first harm has $\min(X_t,p_t)<a$ to the sum of $\min(X_t,a)+(\ell-1)(X_t-Y_t)$ in expectation over the first $\ell$ high all-clear slots. These are simulated by feeding clears up to each decision. Since the first hit on any success must be among them, passive calibration at those dates suffices. Integration as above gives a cost divided by $J$ of at most
$$
 C[2\ell-1+\ell\log_+(a/(CB))]. \tag{6}
$$
Indeed $E\min(M,a)\le y(1+\log_+(a/y))$, increasing in $y$. All other successes require trigger $T=\min\{t:X_t\ge a\}$, of probability $P\le CJ/a$.

Assume joint linkage. For $2\le j\le r$ reserve $b_i\ge1$ checks for stage $i\le j$ and $b_0=k-\sum_{i=1}^j b_i\ge r-j$ blind dates. Write
$$
 D=\binom{b_0}{r-j}/\binom m{r-j},\qquad
 M_i=\binom{\ell+i-1}i,\qquad 0<\lambda<1/r.
$$
Generate the blind schedule uniformly and ignore its replies for the stages. Starting at $T$, accumulate scores in chronological order. Place $b_1$ independent exponential points of rate $\lambda$ on this cumulative axis. Audit a date if a point falls in its interval. After the first positive from this rule, start the next stage at the next date with fresh points, resetting the sum to zero. Continue through $j$ stages. Multiple requests at one date use just one check and share the result. Hard capacity is automatic.

Let $A$ denote the uncharged high successes and $q=\Pr(A)>0$. On them all harms are at or after $T$, and $p_{(1)}\ge a$, using parentheses for chronological harmful scores. Let $Z_i$ be the sum since the previous harm (since $T$ inclusive for $i=1$) up to and including harm $i$. A single exponential draw hits the required interval with probability at least $e^{-\lambda Z_i}\lambda p_{(i)}$, by $e^z-1\ge z$. With $b_i$ draws the probability is at least
$$
 e^{-\lambda Z_i}\frac{b_i\lambda p_{(i)}}{1+b_i\lambda p_{(i)}}.
$$
Indeed $1-(1-v)^b\ge bv/(1+bv)$. Conditional on the path and earlier required hits each stage thus has a certified probability. On the event that all harms follow or equal the trigger and the first score is at least $a$, the product times $D$ lower-bounds low success. This function of scores and labels transfers. Under the high law we may further restrict its nonnegative expectation to $A$ without asserting that a low observer recognizes $A$.

Define $W_2=Z_1+Z_2$, $W_i=Z_i$ for $3\le i\le j$, $F_i=e^{\lambda W_i}(1+1/(b_i\lambda p_{(i)}))$. True hits at zero posterior have probability zero. Then
$$
 E[1_A F_i]\le P K_i,\qquad K_i=\frac{1+M_i/(b_i\lambda)}{1-r\lambda}. \tag{7}
$$
To prove this let $Z$ be the full score sum starting at the trigger. Conditional on triggering, $E e^{\lambda Z}\le1/(1-r\lambda)$. Telescope the exponential of the cumulative score. An increment is at most $\lambda p_t$ times the current exponential, and calibration replaces this $p_t$ by $H_t$ in expectation since the weight including the trigger is public at $t$. The resulting sum is at most $\lambda r e^{\lambda Z}$. This bounds the constant part of $F_i$ once. For the reciprocal part simulate the high policy for each possible prefix of $i$ positive audit indices ending by check $\ell+i-1$. There are $M_i$ possibilities. Given independent coins and any such forced replies the candidate last audit is public when selected, extending the policy arbitrarily on null histories. Charge $1_A e^{\lambda W_i}/p_{(i)}$ to the sum over these selected dates at or after $T$ of $H_t/p_t$ times the exponential through that date from $T$. Conditional expectation of the ratio is at most one, taking zero at zero. Now bound each exponential by the terminal exponential. This proves (7) without conditioning calibration on any actual earlier reply.

Hölder on $1_A/\prod_{i=2}^j F_i$ and the $j-1$ variables $1_A F_i$ gives
$$
 J\ge D\frac{b_1\lambda a}{1+b_1\lambda a}\frac{q^j}{P^{j-1}\prod_{i=2}^j K_i}.
$$
Using $P\le CJ/a$, $b_1 a\le1$ by feasibility, we obtain
$$
 q\le CJ d_j/a,\qquad
 d_j=\left(\frac{(1+\lambda)\prod_{i=2}^j K_i}{CD b_1\lambda}\right)^{1/j}. \tag{8}
$$
For $j=1$ use $d_1=1$ by the trigger bound. Thus taking $a=\min_j d_j/\ell$ in (6) proves
$$
 \Gamma_{P,H}\le C[3\ell-1+\ell\log_+(\min_j d_j/(\ell CB))]. \tag{9}
$$
All candidate allocations are valid separately. The optimum in either system still allows every adaptive policy in the model.

For $\lambda=1/(2r)$ and $b_i=\lfloor k/r\rfloor$ use all remaining slots for the blind schedule. Then $D\asymp_r x^{-(r-j)}$, $C\asymp_r x^{r-1}/k$, $K_i=O_r(k^{i-1})$. Hence $d_j=O_r(k^{(j-1)/2}x^{-(j-1)/j})$. This proves the advertised joint upper with bounded additive error after division by $\ell C$. The historical forest proof constructs asymptotic lower bounds. For the current results see Appendix B. In its polynomial-in-$L$ design, the losses from $z/\ell$, $f/m$, $D_{\rm forest}\binom f{r-1}$ and $Q/m$ are $O_r(1/L)$ or smaller, and $S=Y-O_r(\log L)$ for joint linkage. Thus the lower error is $O_r(\log L)$, uniformly.

## Pooled clocks and fractional charging

Here is the stronger finite variant used for the numerical upper. For $2\le j\le r$ let $j\le b\le k-r+j$, $D=\binom{k-b}{r-j}/\binom m{r-j}$, $0<\lambda<(j-1)/(jr)$, $s=(b-j)\lambda$. Set
$$
 d_*^j=\frac{\displaystyle\prod_{i=2}^j
 [(M_i+s)/(1-r\lambda j/(j-1))]}
 {C D (b)_j\lambda^j},\qquad (b)_j=b!/(b-j)!.
$$
For $j=1$ put $d_*=1,s=0$. Then
$$
 \boxed{\Gamma_{P,H}\le C\left(3\ell-1+\ell\log_+
 \frac{d_*}{2\ell CB}+d_*s/j\right).} \tag{10}
$$
The $j=1$ bound also holds under score-only linkage.

For $0<u\le1$, let $q(u)$ denote the probability of high success with both first score and first price at least $u$. Trigger at the first $X\ge u$. Pool all $b$ independent rate-$\lambda$ points on the cumulative score from this trigger, without resets. Merge audits as before, with $k-b$ blind dates. Conditional on the complete realization let $v_i$ be the single-point probability of hitting harmful interval $i$, for $i\le j$. On paths of interest these are disjoint intervals after or at the trigger. Write $Z'_i$ for the cumulative score from trigger through harm $i$, so $v_i\ge e^{-\lambda Z'_i}\lambda p_{(i)}$.

The probability of covering the intervals is at least
$$
 (b)_j\prod_{i=1}^j\frac{v_i}{1+(b-j)v_i}
 \ge (b)_j\lambda^j e^{-\lambda\sum_i Z'_i}
 \prod_{i=1}^j\frac{p_{(i)}}{1+s p_{(i)}}.
$$
Indeed designate one distinct draw per interval, require the designated hits and divide by the product of the interval counts. Summing over designations counts every covering outcome exactly once. Conditional on the designated hits the mean counts are $1+(b-j)v_i$. Apply Jensen to the reciprocal product, convex as the exponential of a convex function.

Write $A_u$ for the successful event defining $q(u)$ and $h(p)=(p/(1+sp))^{1/j}$. For $i=2,\ldots,j$ assign the factor
$$
 F_i=e^{\lambda(Z'_i+Z'_1/(j-1))}(1/p_{(i)}+s).
$$
As in (7), $E[1_{A_u}F_i]\le (CJ/u)(M_i+s)/(1-r\lambda j/(j-1))$ because the exponent is at most $\lambda j Z'_i/(j-1)$. Transfer the coverage bound with its blind factor, then apply Hölder to this product and the $j-1$ factors. This gives
$$
 E[1_{A_u} h(p_{(1)})]\le CJ d_* u^{-1+1/j}.
$$
Consequently $q(u)\le CJ d_*(1+su)^{1/j}/u$, which also holds at $j=1$ by the trigger alone.

On a high success put $e=\min(p_{(1)},X_{(1)})$. The fraction $\min(1,a/e)$ costs at most (6) after division by $J$, since $p\min(1,a/\min(p,X))\le\min(X,a)+(\ell-1)(X-Y_t)$ at the audit. The expected remaining fraction equals
$$
 \int_a^1 q(u)a/u^2\,du
 \le CJd_*\left(1/(2a)+s/j\right)
$$
for $0<a\le1$, by concavity and extending the integral of the bound to infinity. Set $a=d_*/(2\ell)$ for (10). If this exceeds one the remaining charge is simply zero.

A second choice for $j\ge2$ is
$$
 \Gamma_{P,H}\le C\left(3\ell-1+\ell\log_+
 \frac{j d_*}{2(j+1)\ell CB}+d_*s\right). \tag{11}
$$
Indeed $g(u)=(1-a/u)/h(u)$ has
$$
 [g'(u)]_+\le u^{-1-1/j}
 \left(\left[(1+1/j)a/u-1/j\right]_++sa\right)
$$
by dropping a factor $(1+su)^{1/j-1}\le1$. On $e\ge a$ the remaining fraction is at most $h(p_{(1)})\int_a^e[g'(u)]_+du$. Use the weighted tail bound before removing $h$. Integrating up to infinity gives cost at most $CJd_*[j/(2(j+1)a)+s]$, since the positive bracket vanishes past $(j+1)a$. Set $a=j d_*/(2(j+1)\ell)$. Both upper formulas increase with $d_*$. The script rounds roots up by integer powers and verifies each positive logarithm bound by a truncated exponential series with positive terms.

## Finite use of the blind reserve

Combine (10) or (11) with the stronger trigger estimate. Let $a$ be the cutoff in the chosen formula. For $k\le n<m$, write
$$
 \alpha=(m-r+1)/m,\quad w=CB,\quad z=J/B,\quad
 s_0=z/\alpha-1,\qquad h=(an/r-1)_+,
$$
$$
 E=\frac{m\binom nr}{r\ell\binom mr}-
 (1-1/\ell)[1-(1-1/\ell)^{\min(n,400)}].
$$
Set $\kappa=0$ for $h<2$, otherwise $\kappa=1$ if $j=1$ and $\kappa=(j-1)/j$ if $j>1$. In (10) or (11) we can replace $\log_+(a/w)$ by
$$
 \log(m/n)+\max\{0,E-\kappa+
 W(h\exp(-1-E+\kappa+\kappa/h))\}. \tag{12}
$$
Here $W$ is the nonnegative Lambert function and $0/0$ inside the exponent means zero.

Indeed charge successes with first hit after $T=m-n$ by $\binom nr/\binom mr$ and apply the other charges only through $T$. The drift cost now uses $E\sum_{t\le T}(X_t-Y_t)=y-EY_T$. Choosing constant $1/\ell$ for the remaining dates in (5) gives $EY_T\ge(r/m)[1-(1-1/\ell)^n]$ by the uniform prior. Truncating the exponent weakens this saving. After dividing by $\ell CJ$, the late cost minus drift savings is bounded above by $E/(1+s_0)$.

For the maximum through $T$, integrate $\min(1,wz/u)$ up to $u_0=wz m/n$. After division by $wz$ this costs $1+\log(m/n)$. If $a>u_0$, integrate $(wz-r/m)/(u-r/n)$ from $u_0$ to $a$ using (1) in the correction proof. The extra cost is $s_0\log(h/s_0)/(1+s_0)$. Use zero when $a\le u_0$.

For $s_0\le h$ and $h\ge2$, at every $u\ge a$ the improved trigger probability through $T$ is at most
$$
 \rho\frac{CJ}u,\qquad
 \rho=\frac{s_0(1+1/h)}{1+s_0}\le1.
$$
This follows by dividing the shifted bound by $wz/u$ and using $u/(u-r/n)\le1+1/h$. Run the pooled policy only on those triggers. The weighted tail argument now multiplies the remaining charge by $\rho^\kappa$, as each of the $j-1$ inverse factors uses that probability once before taking the $j$th root. For $j=1$ it enters directly. Since $\rho^\kappa\le1-\kappa(1-\rho)$, even ignoring the reduction on the extra nonnegative term in (10) or (11) saves at least $\kappa(1-s_0/h)/(1+s_0)$ in these units.

For $0<s_0\le h$ we are left to bound
$$
 [s_0\log(h/s_0)+E-\kappa+\kappa s_0/h]/(1+s_0).
$$
Its unrestricted maximum for positive $s_0$ is $E-\kappa+W(h\exp(-1-E+\kappa+\kappa/h))$ by differentiation. For $s_0>h$ the cost $E/(1+s_0)$ is bounded by zero or the value at $h$. When $h=0$ only the latter range matters. This proves (12). The certificate uses a truncated positive exponential series with a checked nonnegative argument, and independent verification uses a logarithmic series with explicit remainder.
