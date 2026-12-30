# Complete correction · Delayed signals and low optimality

This construction achieves the **exact blind optimum** $J=B=\binom kr/\binom mr$ in the less informed system. It uses the joint score-label model. Write $\ell=k-r+1$ and $C=\binom m{r-1}/\binom kr$.

## Finite experiment

Choose a silent prefix of length $m-\sum_{i=1}^h w_i\ge r$ and $h$ consecutive later windows of lengths $w_i\ge r\ell+r$. There are no observations in the prefix apart from audit replies. Every date can be audited. The active sequence starts at the first window. Define
$$
 n_i=m-\sum_{u<i}w_u,\quad y_i=\binom{n_i-1}{r-1},\quad
 N_{ij}=\binom{w_i}j\binom{n_i-w_i}{r-j},\quad M_i=\sum_{j=1}^r N_{ij}.
$$
Here $n_i$ counts the prefix and all windows from $i$ onward. $N_{ij}$ counts the sets whose first occupied **window** is $i$, with $j$ harms in it. They can have additional harms in the silent prefix.

Use weights in units of one per harm set, starting with $P_1=\binom mr$. Take flag probabilities $0<a_i<1$ for $i<h$, $a_h=1$. For the current index drop subscripts and define $g=\ell y$, $\Delta=(g-N_r)_+$. Require
$$
 ag\le N_r,\quad N_1\ge r\Delta,\quad P\ge M-(r-1)\Delta,\quad
 P_{i+1}=(1-a)(P-M)-a(r-1)\Delta\ge0.
$$
The last $\Delta$ is zero and $P_{h+1}=0$.

An active window carries weight $P$. Toss the flag and reveal its outcome only to the high supervisor at the opening. Divide the following weights conditional on the flag decision by $P$ to obtain probabilities.

* **Flag.** Increase the total weight for $j=r$ by $\Delta$, decrease that for $j=1$ by $r\Delta$, and leave other positive counts unchanged. Use the remaining weight $P-M+(r-1)\Delta$ for no occupied window, placing all $r$ harms uniformly in the silent prefix. A flag terminates activity. To distribute positive counts, show the high supervisor $\ell$ disjoint uniform $r$-sets in the current window. Assign each group weight $y$ of being the entire harm set. The available weight at $j=r$ is at least $g$. For each positive count distribute the weight left over uniformly among subsets of the current window outside those groups, filling missing labels uniformly from the prefix and later windows.
* **No flag.** For $a<1$ take the opposite adjustment multiplied by $a/(1-a)$ on each positive count, starting from the same $N_j$. Thus the $j=r$ weight becomes $N_r-a\Delta/(1-a)\ge0$. Distribute each count uniformly within the current window and fill the rest uniformly from the prefix and later windows. Every positive count ends activity. The remaining weight $P_{i+1}/(1-a)$ continues empty to the next window.

Announce activity before each window. At deactivation, after the last decision in the terminating window, announce to both supervisors the number of harms **strictly later**. No other clues are provided. The complete experiment is drawn before the first audit. In particular, placing some labels in the silent prefix never changes them in response to audits.

## Prior, scores and policy values

Averaging the hidden groups restores uniformity within the window by permutation symmetry at every count. Averaging the two flag alternatives restores $N_j$ at every positive count. Consequently each set occupying any window has weight one. Total mass is conserved and all remaining mass is uniform over prefix-only sets. Thus the full prior is exactly uniform.

Before the first window each passive posterior is $r/m$. In an active window, the sum of label masses over current dates equals $\sum_{j=1}^r jN_j=wy$, since the adjustment leaves this sum unchanged. Without a flag uniformity gives weight $y$ at each date. With a flag, each grouped date has weight $y$ even conditional on the hidden groups. All ungrouped dates share the remaining $(w-r\ell)y$ equally. Every active score is therefore $y/P$ in both systems. After deactivation, conditional on the announced number of later harms the future subset is uniform even given the high clues, since the draw outside the window was symmetric. All passive scores coincide on the same draw with all labels.

The high policy waits for a flag, tests the earliest member of each group in chronological order until a hit and completes that group. It spends at most $\ell+r-1=k$ audits and its success mass is at least $\ell\sum_i a_i y_i$.

Fix any low policy and its private coins. Pad replies to $k$ bits with zeros. A success has exactly $r$ positives. Its reply string determines all positive locations in the silent prefix, since there are no other observations there. If all $r$ are found there the set is already determined. Otherwise there is a first later positive, which on a success must occur in the first occupied window. Every opening through that window displayed activity and no flag or group information was visible. Thus the policy's decisions and the locations of all positive replies through the end of that window are determined. Activity must end there. The announced later count equals $r$ minus the positives found so far. With no further clues all remaining locations are then determined as well. Each successful string represents at most one set **even across different realizations of the disclosures**. For any fixed set the total weight over all realizations is one. Hence low success is at most $B$, and a uniform schedule attains it. We obtain
$$
 \boxed{\Gamma_{P,H}\ge\ell\sum_i a_i y_i/\binom kr.} \tag{1}
$$
The search tries several window counts and flag profiles and the smallest widths meeting the group and space constraints. A bisection only proposes candidates. It need not find an optimal or even a feasible design at every size. All accepted witnesses are checked with exact rational arithmetic. Earlier bounds remain available independently.
