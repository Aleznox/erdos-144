#!/usr/bin/env python3
"""Independent checks for the Erdős #144 census package.

1. Brute force from the definition (full divisor lists) to 10^5,
   compared with the census checkpoint E(10^5) = 54262.
2. The largest claimed exception 999999998 is checked from its
   divisor list; its two neighbours are shown good by explicit
   close divisor pairs.
3. results.txt checkpoints are checked against the expected table,
   including David Balsa's verified E(10^8) = 49640234 as a
   positive control, and a perturbed table is rejected.
"""
import re
import sys

EXPECTED = {
    10: 9, 100: 68, 1000: 608, 10000: 5688, 100000: 54262,
    1000000: 523847, 10000000: 5088270, 100000000: 49640234,
    200000000: 98625991, 500000000: 244590789, 1000000000: 486317085,
}

def divisors(n):
    ds = []
    d = 1
    while d * d <= n:
        if n % d == 0:
            ds.append(d)
            if d * d != n:
                ds.append(n // d)
        d += 1
    return sorted(ds)

def is_exception(n):
    ds = divisors(n)
    return all(e >= 2 * d for d, e in zip(ds, ds[1:]))

def brute_count(N):
    # divisor-list sieve, straight from the definition
    divs = [[] for _ in range(N + 1)]
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            divs[m].append(d)
    exc = 0
    for n in range(1, N + 1):
        ds = divs[n]
        if all(e >= 2 * d for d, e in zip(ds, ds[1:])):
            exc += 1
    return exc

def check_table(table):
    return table == EXPECTED

def main():
    got = brute_count(100000)
    assert got == EXPECTED[100000], (got, EXPECTED[100000])
    print(f"brute force to 10^5: E = {got} OK")

    assert is_exception(999999998), divisors(999999998)
    print("999999998 divisors:", divisors(999999998), "-> exception OK")
    for n in (999999999, 1000000000):
        assert not is_exception(n), n
        ds = divisors(n)
        pair = next((d, e) for d, e in zip(ds, ds[1:]) if e < 2 * d)
        print(f"{n} good, close pair {pair} OK")

    text = open("results.txt").read()
    table = {int(a): int(b) for a, b in
             re.findall(r"E\((\d+)\) = (\d+)", text)}
    assert check_table(table), table
    assert "largest exception <= 1000000000: 999999998" in text
    assert "c8ff7064895c3a9c" in text
    print("results.txt checkpoints OK (incl. Balsa E(10^8) control)")

    bad = dict(table)
    bad[1000000000] += 1
    assert not check_table(bad)
    print("negative control (perturbed count) rejected OK")
    print("PASS")
    return 0

if __name__ == "__main__":
    sys.exit(main())
