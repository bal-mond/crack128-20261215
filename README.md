# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/bal-mond/crack128-20261215/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/bal-mond/crack128-20261215/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)

Factors up to 128 integers below 2^62 into primes in pure Python
(standard library only), reading `/input/<id>.in` and writing
`/output/<id>.out`.

## Algorithm

- Chunked-gcd trial division by the primes below 1000: the primes are
  grouped into chunks whose product fits in 62 bits, so one C-level
  `gcd` per chunk replaces dozens of Python-level divisions, with an
  early exit once the remainder is provably prime.
- Deterministic Miller-Rabin for every n < 2^64 using the known
  seven-base set {2, 325, 9375, 28178, 450775, 9780504,
  1795265022}, so strong pseudoprimes and Carmichael numbers in the
  tests are never taken for primes.
- A perfect-square check (`math.isqrt`) before rho, so prime squares
  split instantly.
- Pollard p-1 stage 1 driven by the C-speed built-in `pow`, with
  staged bounds (500, then 2500, then 5000 as the number grows),
  gated by a single gcd against the primorial of the primes below
  10000 so the stages are only spent when rho would actually be slow.
  The exponents are precomputed hex literals because computing them
  at start-up would cost over a millisecond of the timed run.
- Pollard-Brent rho with batched gcd (batch 128, product reduced mod
  n every fourth step, inner loop unrolled by four) for whatever is
  left, with deterministic polynomial constants so two runs write
  identical bytes.
- Repeated input values are factored once (cache).

## Measured timings

Local machine, Python 3.12 (grader runs 3.13), wall time including
interpreter start, median of repeated runs; all four public examples
match the reference output byte for byte:

- ex1-brief: ~43 ms
- ex2-edges: ~81 ms
- p1-practice: ~85-94 ms
- p2-full: ~67-77 ms

Synthetic stress sets (128 numbers each, wall including start):
5 semiprimes of two ~31-bit primes plus 123 large primes ~111-119 ms;
11 semiprimes with ~26-bit smallest factor plus 117 large primes
~87-89 ms; 128 primes near 2^62 ~45 ms; 128 uniform values below
2^62 ~103-105 ms. All well under the 0.75 s per-test cap.
