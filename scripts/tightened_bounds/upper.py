"""Multiple-harm upper from upper.md. Exact arithmetic, log bounded by a series."""
from fractions import Fraction as Q
from math import comb


def log_upper(x):
    """Upper bound for log_+(x), via range reduction and a geometric tail."""
    if x <= 1:
        return Q(0)
    exponent = max(0, x.numerator.bit_length() - x.denominator.bit_length())
    if 2**exponent > x:
        exponent -= 1

    def series(y):
        z = (y - 1) / (y + 1)
        return 2 * (sum(z**j / j for j in range(1, 35, 2))
                    + z**35 / (35 * (1 - z*z)))

    return exponent * series(Q(2)) + series(x / 2**exponent)


def upper(m, k, r):
    ell = k-r+1
    assert 2 <= r <= k <= m

    def coverage(a):
        b = k-a
        return (Q(a, ell) * Q(comb(b, r-1), comb(m, r-1))
                * Q(m-b, m-r+1))

    # Coverage is log-concave as a product of positive affine terms on this grid.
    left, right = 1, ell
    while left < right:
        middle = (left + right) // 2
        if coverage(middle) <= coverage(middle+1):
            left = middle+1
        else:
            right = middle
    return min(Q(comb(m, r), comb(k, r)),
               (2 + log_upper(Q(m, ell*r))) / coverage(left))


def dense_multiplier(m, k, r, N, w):
    """Upper on u P(N_u >= N)/J, by the dense threshold lemma."""
    D = N - (k-r)*((m+w-1)//w)
    assert D > 0 and w > 0
    return Q(N, D) * (Q(comb(m+k, r-1), comb(k, r))
                      + Q(w * comb(m, r-2), comb(k-2, r-2)))


def hazard(m, k, r):
    """Fractional stopping comparison. Applies even for scores-only matching."""
    ell = k-r+1
    C = Q(comb(m, r-1), comb(k, r))
    B = Q(comb(k, r), comb(m, r))
    return min(1/B, C * (3*ell-1 + ell*log_upper(1/(B*C*ell))))
