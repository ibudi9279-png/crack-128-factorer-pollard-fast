# Build log — crack-128-factorer-pollard-fast

Competition: u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb
(Crack 128 Big Numbers: Fastest Python Factorer). Kit downloaded from
https://make.fun/c/<slug>/kit, unpacked to kit/crack128-kit-20261217;
all 19 kit.json file sha256/size verified, cli/makefun.mjs hash matches.

## Candidates considered (benchmarked before choosing)

1. Reference clone: trial division by primes < 1000, 7-base Miller-Rabin,
   Pollard-Brent gcd every 128 steps, one number at a time. Correct but
   leaves the batch structure of the problem unused.
2. Floyd rho with gcd every 64 steps — slower per hard semiprime.
3. Trial division to 8192 / primorial gcd to 10^5–10^6 — gcd against a
   144k-bit primorial cost more than the rho walks it saves (medium
   factors fall to rho in ~sqrt(p) steps anyway); primorial < 1000 kept.
4. Pollard p-1 via built-in pow with lcm exponent — B=1000 costs ~0.27 ms
   per number for a low smoothness hit rate on random 31-bit primes;
   B=10^4 costs ~2.9 ms. Rejected.
5. Barrett/Montgomery reduction for the rho walk — slower than built-in
   % at these sizes in CPython. Rejected.
6. CRT-batched Pollard-Brent (chosen): several composite residuals share
   one walk modulo their product; the walk reduces mod each residual to
   that residual's own rho walk while multiply/mod runs in C. Group size
   tuned by modulus bits: 372 bits beat 186/248/310/434/496 and
   one-at-a-time (~30% faster on 24 hard 31x31-bit semiprimes; q reduced
   every second step beat every step and deferring 4/8/16).

## Final design

- Strip factors < 1000 with one gcd vs the primorial, identify via
  16-prime chunk gcds.
- Deterministic Miller-Rabin: bases (2,7,61) below 2^32, else the seven
  bases proven below 2^64 (catches the pseudoprime/Carmichael cases).
- isqrt split for perfect squares before rho; duplicates factored once;
  primality results cached across shared subfactors (revision after
  first test, together with an early exit when stripping reaches 1).
- Composite residuals sorted largest-first, grouped to ~372 modulus
  bits, split in one Brent walk (gcd batched every 128 steps, backtrack
  per value when gcd returns the whole value, fresh polynomial if a
  walk ever sticks); resolved values drop out of the modulus.

## Tests (local VM, CPU shared with parallel builders — times inflated)

- All 4 kit examples (ex1-brief, ex2-edges, p1-practice, p2-full):
  byte-identical to reference outputs, twice each, identical across runs.
  p2-full best local wall time ~70 ms including Python startup.
- Brute-force cross-check for all numbers 2..299 plus randoms to 10^12.
- Constructed batches verified by product + primality + sorted order:
  128 hard 31x31-bit semiprimes, 5 hard + 123 primes near 2^62,
  128 primes near 2^62, 128 uniform < 2^62, small-x-large products,
  smooth powers (2^k, 3^k), prime squares/cubes, strong pseudoprimes
  and Carmichael numbers.
- Guard rejects (exit 1): wrong count, X=1, X=2^62, N=0, N=129.
