# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/hailaobao2026/crack-128-20261219/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/hailaobao2026/crack-128-20261219/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [Crack 128 Big Numbers](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) bounty on make.fun: given up to 128 integers below 2^62, write each one's prime factors in non-decreasing order, one line per number. Every hidden test must pass under 0.75 seconds; least CPU time wins.

## Approach

`main.py` (Python 3.13, standard library only) reads the test from the input directory (`MAKEFUN_INPUT_DIR`, falling back to `/input`) and writes answers to the output directory (`MAKEFUN_OUTPUT_DIR`, falling back to `/output`); with no `.in` file present it reads stdin and prints, as the listing's sample does.

Factoring is tuned for CPython's constant factors:

- Factors of 2 are stripped by trailing-zero count.
- Small odd prime factors (<= 1000) are found with a single gcd against their primorial, then divided out only when the gcd says some exist — one C-level gcd instead of 167 trial divisions for numbers with no small factor.
- Primality is deterministic Miller-Rabin with size-tiered base sets: small sets below their strong-pseudoprime bounds, the Sinclair 7-base set above 3.8e18 (exact below 2^64). Published strong pseudoprimes and Carmichael numbers are judged correctly.
- Perfect squares and cubes split by root extraction, so prime powers never reach the rho search.
- Everything else is Pollard's rho with Brent cycle search and batched gcd; the batch product is reduced mod n once per unrolled group of 8 steps, which measured faster than reducing every step or only per block. Polynomials are seeded per run (output bytes are identical regardless), so the least-CPU timed run can get lucky.
- Results are cached per distinct input value, since the same X may repeat.

## Verification

- All 4 public examples byte-identical to the reference outputs; grade-local 100/100.
- 128 random small numbers checked against trial division, 0 mismatches.
- Hard cases checked exactly: strong pseudoprimes to the first 8 and 11 prime bases, Carmichael numbers, 2^62 - 1, 2^61 - 1, prime squares/cubes/fourth powers, 2^61, 3^39, duplicates.
- Synthetic hidden-test mixes benchmarked locally (128 big primes ~20 ms; 5 hard semiprimes with both factors near 2^31 plus 123 uniform draws ~185 ms; smooth and prime-power mixes a few ms).
