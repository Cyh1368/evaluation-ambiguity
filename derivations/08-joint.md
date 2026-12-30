# Complete correction · Joint-label bounds for Figure 6

For the two four-harm priorities, values below are divided by $x^{r-1}$ and rounded to nearest. The exact fractions at the end of each CSV row govern. The worst factor fell from **5.73873 to 5.31185**. Both goals remain open. Seven comparisons favor the two-term formula, including all six rows through $x=4$ and $r=4,x=10$. Twenty remain unresolved. No classification changed.

|x|M217|Round 1|Round 2|Factor|Midpoint|
|---|---|---|---|---|---|
|1,000|4.87436–27.97263|4.87436–27.97263|5.15811–27.39906|5.31185|12.56170|
|1,000,000|8.99574–36.00717|8.99978–36.00717|9.06323–34.70031|3.82869|22.52200|

Round 1 narrowed 17 rows by refining rates in the silent prefix (J1) and decoupling the price cutoff from the tail coefficient (T1). Round 2 narrowed 21 relative to round 1 using incidence allocation and early branching (J2) and the clipped blind reserve (T2). Against M217, 15 lower and 21 upper endpoints improved. We use exactly the model in Theorem 3.2. In particular the high policy below is only a feasible lower witness. Low optimality follows against arbitrary adaptive policies. We retain every older bound including the exact $32,16,4$ row.

## Lower certificates

Use M217's silent prefix, with unit mass per uniform harm set. The JSON entries in each design are rate in millionths, width $w$, branching $b$ and future length $f$. Empty candidate arrays contribute zero. Before each ordinary window write $P$ for incoming mass, $n$ for original length less preceding window widths, $N_j=\binom wj\binom{n-w}{r-j}$, $M=\sum_{j=1}^rN_j$, $y=\binom{n-1}{r-1}$, $g=\ell y$. A flag of probability $a$ is visible to high alone. For unconditional flagged occupied masses $F_j$ require
$$
0\le F_j\le N_j,\quad F_r\ge ag,\quad \sum jF_j=awy,\quad
\sum F_j\le aP,\quad P'=P-M-aP+\sum F_j\ge0.
$$
On a flag put $ag$ on $\ell$ uniformly placed disjoint groups of $r$ dates in this window, equally weighted, with placements shown to high. Spread remaining flagged counts uniformly outside these groups. On no flag spread $N_j-F_j$ uniformly on the whole window. Fill missing dates uniformly in the remaining $n-w$ dates. Occupation ends activity. A flag with no occupation puts all labels in the silent prefix and ends activity. No flag and no occupation continues with $P'$. The last flag is certain.

Each grouped date has flagged incidence $ay$ even given placement. The remaining incidence is $a(w-r\ell)y$, uniform among ungrouped dates. No-flag incidence is $(1-a)y$ per date. Thus the active passive score is $y/P$ for both. By permutation symmetry every occupied set has unit mass after averaging. The high policy probes earliest group dates until a hit and completes that group, earning $ag$ with at most $\ell+r-1$ checks.

J1 uses the original shift of $a(g-N_r)_+$ to cell $r$ and deducts $r$ times this from cell one. J2 maximizes occupied mass for this rate and width. Reserve $ag$ in cell $r$, then use capacities in increasing $j$ until the remaining incidence $a(w-r\ell)y$ is exhausted. This maximizes total mass because a unit of incidence buys $1/j$ mass. If the result exceeds $aP$, interpolate with J1 to equality. The checker verifies both the starting allocation and the final mixture. This leaves more mass for later windows without changing today's passive score. At $x=1000$ the original terminal block needed 3,822 dates. The new first window uses 3,304 dates at rate .558639 with a 3,213-date terminal block. The second block's reward relative to a full static block falls to about .50 because $y$ falls cubically. At a million the corresponding widths are 561,610, 596,246 and 642,132. Loss there comes predominantly from reach and compulsory width even with incidence optimized.

### Optional early branching in J2

Only the first window may have $b>0$. Start it after $p=m-w-f\ge r$ silent dates. The $f$ later dates contain a silent gap followed by ordinary windows. Set $z=\ell+1-b$. On a flag, assign each window date singleton mass $ay$ with $r-1$ future labels. Give remaining mass $a(P-wy)$ uniformly to sets entirely in the initial $p$ dates. Check this does not exceed $\binom pr$ and $ay\le\binom f{r-1}$. On no flag take each occupied set's remaining mass by subtraction after averaging, continuing empty with $P'=P-M-a(P-wy)$. All quantities are nonnegative by replay.

High sees $z$ uniformly chosen roots, each with $b$ disjoint future groups of size $r-1$, all groups jointly disjoint and uniformly injected. Each root uses a uniform one of its groups. Put $A=w(r-1)/f$. For every other singleton draw a future subset of size $r-1$ with inclusion probabilities $(A-1/b)/(w-z)$ on group dates and $A/(w-z)$ elsewhere. The checker verifies these lie in $[0,1]$ and sum to $r-1$. For an explicit sampler, concatenate intervals of these lengths in uniformly permuted order and take intervals containing a randomly shifted unit lattice. Rational shifts on the common denominator suffice. Averaging restores a uniform future subset per singleton. Even given the placement each future date has the same total incidence $ay A$ over all singleton outcomes. After announcing the number of later labels at deactivation, the posterior therefore equals that count divided by $f$ under either system, also for the symmetric no-flag outcomes. High tests roots until a hit, then earliest dates in the corresponding groups and completes the hit group. Cost is at most $z+b+r-2=k$, reward $azy$.

On continuation both systems know there was no early flag. There is no signal during the gap. Distribute later prefix-only empty endings proportionally to residual weights on the union of initial prefix and gap, subtracting the initial flag's empty allocation on sets entirely within the initial prefix. These weights are nonnegative and total exactly the mass available by conservation. All other sets have already received unit mass. This adjustment does not alter any active score. On one shared label draw the entire posterior path thus agrees, including during the silent dates.

Low sees only activity at openings and termination after the terminating window with the number of strictly later harms. On success, until the first occupied window finishes every observed opening is active. Any earlier termination with no occupation can succeed only if all positives were already found in the silent prefix. Otherwise replies determine the first occupied window and all decisions through its close. The remaining count is forced by the positive replies. Fixing coins, each padded reply string with $r$ ones reconstructs at most one successful set of mass one. This proves low value exactly $\binom kr/\binom mr$ by blind attainability.

## Upper certificates

Use the passive price and pooled clocks of M217, (10)–(12). Keep their stage choice $j$, pooled draw count $b$, rate $q$, and upper-rounded $d_*$, certified again by the independent replay. For a reserve of the last $n\ge k$ dates let $D$ count its true labels. For $1\le t\le r$ put
$$
\lambda=E\min(D,t)/n,\quad \mu=t/n,\quad
E_0=\frac{P(D=r)-(r/m)\sum_{i=1}^{\min(n,400)}(1-1/\ell)^i}{\ell\lambda}.
$$
Here $D$ is hypergeometric by the exact prior. For a trigger event $A$ through $m-n$, the reserve payment in Appendix B (B4) on the complement in units of $1/C$ is at least
$E[D1_{A^c}]/n\ge\lambda-\mu P(A)$. Hence $(u-\mu)P(A)\le CJ-\lambda$. T1 uses $t=r$. T2 optimizes over smaller caps, with no independence assumption. The numerator of $E_0$ is the all-late exception less the guaranteed price drift on the remaining dates, using the constant hazard and unconditional mean $r/m$.

Use $a_0=d_*j/[2(j+1)\ell]$ for $j>1$ and $1/(2\ell)$ otherwise. Choose any $R>0$ with $a=a_0/R\le1$. The design tuple stores $n,t,10R$ and upper bounds for the Lambert root and logarithm below. Set
$$
 h=(a/\mu-1)_+,\qquad
 \kappa=\begin{cases}0&h=0,\\1&h>0,j=1,\\(j-1)/j&\text{otherwise}.\end{cases}
$$
With $s=CJ/\lambda-1\ge0$ the unshifted maximum charge through $\mu(1+s)$ is at most $1+\log(\mu/\lambda)$ in units of $CJ$. Integrating the shifted probability to $a$ adds $s\log(h/s)/(1+s)$ if $s<h$ and zero otherwise. For $0\le s\le h$ and $h>0$, every trigger probability above $a$ improves over $CJ/u$ by a multiplier at most $s(1+1/h)/(1+s)$. Therefore the principal residual $R$ in M217 (11), or (10) for $j=1$, saves at least $R\kappa(1-s/h)/(1+s)$ by the concave power tangent. Keep the extra nonnegative charge unchanged. Put $F=E_0-R\kappa(1+1/h)$ with the product taken as zero for $h=0$. The resulting upper for $\Gamma_{P,H}/(\ell C)$ is
$$
 2-1/\ell+\log(\mu/\lambda)+R+d_*(b-j)q/\ell
 +\max\{0,E_0-R\kappa+W(h e^{-1-F})\}.
$$
Indeed the interior remainder $[s\log(h/s)+E_0-R\kappa+R\kappa s/h]/(1+s)$ has derivative of sign $\log(h/s)-1-F-s$. Its unrestricted maximum is the indicated Lambert expression. For $s>h$ use zero or the boundary value $E_0/(1+h)$. When $h=0$ directly bound by $\max(0,E_0)$. The replay checks the derivative sign with an upward rational atanh series. At $k=r$ the drift sum vanishes and the proof still applies.

At both priorities the pooled method uses all 16 draws for four hits and no blind slots after triggering. The 91, 455 and 1,820 possible later prefixes each incur a separate inverse-score charge. This ignores joint feasibility and remains a major gap. In normalized units of $\ell C$ the common base and residual are $1.9231+.8$ before the small extra charge. T2's logarithm is .9191 and 1.9689 respectively with Lambert terms 2.8653 and 3.3970 before adding $E_0-.6$. Reassigning unused checks on early hits is already partially captured by pooling and merging. No additional credit for duplicate draws or blind overlaps was proved.

## Next term and replay

For fixed $k,r$ the eventual minimizing index is $r$. The explicit correction relative to $L/r$ is $c-\log(1+c)$ with $c=(r-1)\log k/2$. The unknown bounded error can absorb it. For $k\to\infty$ and $\log k=o(L)$ the same branch contributes $c-\log c+O(1/c)$ before the unknown bounded error. At an interior transition $\log k=2L/[j(j-1)]+u$ with bounded $u$, $Y$ has the exact shift $\min((j-1)u/2,(j-2)u/2)$ from its tie value for sufficiently large $L$. The log correction changes by $O_r(|u|/L)$ there. Rounding a diverging real budget to the nearest integer changes this explicit expression by $O_r(1/k)$ at fixed $m$. None of these expansions proves convergence of the remaining error. A sharper comparison controlling simultaneous inverse charges on branches sharing hits, and a matching lower reward with finite calendar cost, remain necessary.

The archived designs are verified from their recorded parameters. The locked rows use the M217 prefix checker or the flat disjoint groups ($m=32,r=3$ uses an announced uniform embedding of 30 dates). When $m$ is not divisible by $r$ and $r\ell+r\le m$, assign $\ell$ disjoint uniform groups mass $r/m$ each and spread the remainder uniformly over $r$-sets outside the groups, giving every date passive score $r/m$. Low sees no placement. The checker reuses earlier pooled and suffix audits and uses exact fractions for the new witnesses, including count incidences and uniform set completion. Predictions use correctly rounded Decimal logarithms at 55 digits with a $10^{-40}$ comparison guard, far exceeding rounding propagated over these inputs ($L<14,r\le4$ and normalized prefactor below 5). These are mathematical certificates with internal checks, not formal proofs or independent human review.
