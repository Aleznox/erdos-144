# Erdős Problem #144: exact census of integers with no close divisors, to 10^9

## Claim (finite partial advance; #144 itself was settled by Maier–Tenenbaum)

Call `n` an *exception* if it has no two divisors `d < e < 2d`, and let
`E(x)` count exceptions `n <= x`. Exactly:

| x | E(x) |
|---|---|
| 10 | 9 |
| 100 | 68 |
| 1,000 | 608 |
| 10,000 | 5,688 |
| 100,000 | 54,262 |
| 1,000,000 | 523,847 |
| 10,000,000 | 5,088,270 |
| 100,000,000 | 49,640,234 |
| 200,000,000 | 98,625,991 |
| 500,000,000 | 244,590,789 |
| 1,000,000,000 | **486,317,085** |

The largest exception `<= 10^9` is **999,999,998**. The FNV-1a 64-bit
hash of the good/exception indicator bytes for `1..10^9` is
`c8ff7064895c3a9c`. Full output in `results.txt`.

This extends the verified census to `10^8` (see Prior work) by a factor
of 10. It is an exact finite census only: the density statement of #144
was proved by Maier and Tenenbaum (1984), and these counts, with
exception density still 0.486 at `10^9`, do not test the asymptotic.

## Prior work and credit

- David Balsa, Erdős Problem a Day submission **bs6wca** (VERIFIED
  2026-12-26): exact census to `10^8`, `E(10^8) = 49,640,234`, largest
  exception 99,999,997. Our program reproduces his `10^8` figure
  exactly as a positive control. The exception set is OEIS A174905.
- Iban Ameztoy, submission **9uokp7** (VERIFIED 2026-12-28): a
  structural theorem on minimal divisors carrying a close pair, for a
  restricted family; no census beyond `10^8` was located there or in
  web/GitHub searches on 2026-12-29.
- Maier–Tenenbaum (Invent. Math. 76, 1984) settled the density question.

## Method

Lemma: `n` has a close divisor pair iff some *kernel* `k = a*b`
divides `n`, where `a < b < 2a` and `gcd(a,b) = 1`. Indeed, from a
close pair `d < e < 2d` with `g = gcd(d,e)`, `a = d/g`, `b = e/g` are
coprime with `a < b < 2a` and `a*b` divides `lcm(d,e)/g`, hence `n`;
conversely `a` and `b` are themselves a close pair of divisors of any
multiple of `a*b`.

So it suffices to mark multiples of the *minimal* kernels (kernels
with no proper divisor that is a kernel; every kernel is a multiple of
a minimal one). `census144.c` enumerates all kernels `<= N`
(`a < sqrt(N)`), extracts the 29,787,708 minimal ones `<= 10^9`, marks
their multiples in disjoint ranges, and counts the unmarked integers.
Integer arithmetic only; about 60 s and about 2.3 GB RAM at `N = 10^9`
(two runs with different thread counts gave identical output and hash).

## Reproduce

    gcc -O3 -fopenmp -Wall -Wextra -o census144 census144.c
    OMP_NUM_THREADS=4 ./census144 1000000000
    python3 verify144.py

`verify144.py` (standard library only, a few seconds) brute-forces the
definition to `10^5`, checks the largest exception and its neighbours
from their divisor lists, and validates `results.txt` including the
Balsa `10^8` control, with a perturbed-count negative control.
