# B · Directed grid and wins before expiry

### Finer linked recursion

We re-evaluate M216's scalar conjugate and both directed recurrences at grid spacing $1/20000$, rounding in units $1/2000000$ and ending at 6. The unchanged argument only requires the end crossing, checked on each row. For clarity, for previous function $G$, the update takes the maximum of $G(a),1-a+G(a)$ and
$$
 \max_{0\le b\le a}\frac{G(b)}{1+G(b)}(1-a+b+G(a)).
$$
Start at zero for one date. Lower grid candidates use exact coordinates rounded down in value. For an upper, in each cell use the left endpoint for the nonincreasing $G$ and the right endpoint in the bracket, then round up. Nonpositive brackets cannot improve zero. Cross against $a-1$ from each side. Ticks stay below $2.05\cdot10^9$ for values, $1.21\cdot10^7$ for coordinates. In the independent program a numerator is smaller than $4.4\cdot10^{18}$ and the hull program's intersection products are below $3\cdot10^{35}$. These fit the signed 64 and 128 bit integers used respectively. The wrapper changes constants in temporary copies and compares every endpoint by monotone row search. At 1000 it gives **[4.1114, 4.11225]**. This is an enclosure of a supremum.

### Raising prices after wins

The new ladder uses wins as the clock. Let $0<c_1=\cdots=c_k\le\cdots\le c_n$, $1/c_i=0$ for $i>n$. Independently draw a terminal win index $N$ with $\Pr(N\ge i)=c_1/c_i$ and disclose it at launch to high only. For win $i$ run independent trials paying $1+c_i$ with probability $1/(1+c_i)$, zero otherwise. After win $N$ announce deactivation and pay one for the rest of the $m$ dates. The low learns continuation following each win, with no early terminal disclosure. Thus each likelihood has conditional mean one, and the entire likelihood law agrees.

Low bonuses are bounded by the price $c_i$ through the decision for win $i$, zero after deactivation. Its conditional mean on transition after a win with $i<n$ is $c_{i+1}c_i/c_{i+1}=c_i$ before learning continuation. After the last possible win it can drop to zero. This is a nonnegative supermartingale at decisions, giving raw low at most $k(1+c_1)$ by optional sampling. High takes wins $N-k+1$ through $N$ if reached. If $T_i$ is the time of win $i$ on the independent always-active trial tape, we obtain
$$
 \Gamma_B\ge\frac{c_1}{k(1+c_1)}
 \sum_{i=1}^n (1+c_i)\Pr(T_i\le m)(1/c_i-1/c_{i+k}).
$$
This is valid without any completion reward. With $F_i(t)=\Pr(T_i\le t)$, $F_0=1$ and $F_i(0)=0$ for $i>0$, update $F_i$ by adding $(F_{i-1}-F_i)/(1+c_i)$ using the previous row. Flooring each new entry preserves a lower bound by nonnegative coefficients. Cost is $O(mn)$ arithmetic and $O(n)$ memory. A normal approximation proposes the ladder only. The proof uses the integer replay.
