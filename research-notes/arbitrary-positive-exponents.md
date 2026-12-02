# Arbitrarily short shifts

**Open problem.** For every fixed η > 0, bound the total six-power contribution by N^η for all sufficiently large even N. With the current signed weight, even complete exceptional-set control would leave a positive cutoff constraint from terms proportional to 1/η.

## Pure-sixth-moment route

Delete the first o(L) exponents, with M ≍ log N remaining for any fixed η. For the ordered triple-sum multiplicities r₃(a), set W₃₃(h)=Σ_(a−b=h)r₃(a)r₃(b). The sixth moment expands exactly against W₃₃ and the prime-shift correlations. The zero shift has weight O(M³), negligible after sixth-moment normalization. A weighted nonzero-shift sieve multiplier of 3.94 in the global normalization gives a sufficient reflection budget with 0.006416 of headroom using the existing diagonal cap. It remains a target. The fixed ordinary linear-sieve multiplier is 4 divided by the distribution level exponent and stays at least 4. The refined local target requires its own matching residue weights and conditional density.

## Semiprime subtraction

On the same actual alignment and clipping, write P and Q for the prime and semiprime convolutions divided by M³. For the larger semiprime band with both prime factors above N^α and α fixed above 1/3, write d = log((1−α)/α). Project the two convolutions onto the same parity classes. Cauchy–Schwarz then gives normalized cross mass at least 2d − sqrt(4.87362704 V_Q) − o(1), where V_Q is the normalized variance of the semiprime convolution about that projection. This is a sufficient interface for a lower bound, not a proof of the required small variance. For a nonzero shift, two semiprimes sharing a large prime factor have that factor dividing the shift. Their weighted contribution is o(N), leaving a four-prime product equation with coprime products. This identifies the part where a sharp weighted variance or direct correlation bound is needed.

The semiprime lower bound and the leading upper sieve term are independent difficulties. Any subtraction must retain the identical sparse shift weights, clipped endpoints, and local normalization. A second route uses cubic minus quadratic weights and would require a genuine lower bound on the mixed moment. Neither route currently gives a proof for every fixed η.
