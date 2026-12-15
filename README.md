# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ciqqqs-stack/makefun-dec15-crack128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ciqqqs-stack/makefun-dec15-crack128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 into sorted prime factors, in pure
Python 3.13 (standard library only). Reads the single file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file
in `$MAKEFUN_OUTPUT_DIR` (default `/output`); with no input file it falls
back to stdin/stdout for the brief's sample:

```
$ printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
2 2 2 3 3 5
999999937
1000000007 1000000009
```

## Algorithm

The reference approach (trial division by primes < 1000, 7-base
Miller-Rabin, Pollard-Brent per number) spends most of its time in
Python-level loops. This entry moves work into C and shares loops across
numbers:

1. **Primorial gcd instead of trial division.** One `gcd(n, primorial_1000)`
   (a 1380-bit constant built at startup) decides whether `n` has any prime
   factor <= 1000. If it does, only the gcd itself is factored (its prime
   factors are <= 1000, so the trial loop stops as soon as it is exhausted)
   and those primes are divided out of `n` with multiplicity. This replaces
   168 Python trial divisions per number with one C gcd.
2. **Deterministic Miller-Rabin.** Bases (2, 7, 61) below 4,759,123,141,
   otherwise Sinclair's 7-base set for n < 2^64, so strong pseudoprimes and
   Carmichael numbers are judged correctly. A leftover below 10^6 with no
   factor <= 1000 is prime without any test.
3. **Perfect-power shortcuts.** `isqrt` and a float cube root (adjusted and
   verified exactly) split squares and cubes of large primes instantly
   instead of spending ~sqrt(p) rho steps on them.
4. **Simultaneous Pollard-Brent.** Remaining composites are grouped so each
   group's product is ~256 bits (four 62-bit numbers, or more smaller ones)
   and one Brent walk modulo the product advances every number in the group
   at once: the Python loop overhead is paid once per group instead of once
   per number, while the mulmod cost grows sub-linearly. Batch gcd every 32
   steps; a number that splits is removed and the rest keep walking from
   the same state (no restarted steps). When one number remains, the inner
   loop unrolls 4x and defers the product reduction. A batch that captures
   both factors of a number is replayed step by step modulo that number;
   the rare polynomial failure retries with the next `c`, deterministically.
5. **Deduplication** of repeated inputs.

## Benchmarks

Local machine (Python 3.12, shared/throttled CPU, ~27 ms interpreter
startup included in every figure; min of 5-7 runs). Public examples match
the reference outputs byte for byte:

| case | time |
|---|---|
| ex1-brief (3 numbers) | 43 ms |
| ex2-edges (15 edge numbers) | 73 ms |
| p1-practice (89 mixed) | 79 ms |
| p2-full (128 mixed) | 76 ms |
| synthetic: 128 primes near 2^62 | 47 ms |
| synthetic: 128 smooth numbers | 31 ms |
| synthetic: 128 semiprimes, 20-bit x 42-bit factors | 117 ms |
| synthetic: 5 semiprimes with 31-bit factors + 123 large primes | 211 ms |
| synthetic hidden-like mix (110 numbers, 5 hardest semiprimes) | 190 ms |

Against a local reimplementation of the reference algorithm (trial
division < 1000, same Miller-Rabin, per-number Pollard-Brent with batch
128) on the same machine, this entry was ~1.1-1.4x faster on the mixed
examples and synthetic semiprime sets, and ~20x faster on prime powers
(squares/cubes of large primes). Correctness was fuzz-checked on 1,532
random numbers across all kinds (small, uniform, primes, semiprimes,
prime powers, smooth, triples, duplicates) plus published strong
pseudoprimes (2047, 3215031751, 3825123056546413051, ...) and Carmichael
numbers: every output's factors multiply back to the input, are sorted,
and are prime under the deterministic test.

## License

MIT
