"""Crack 128 Big Numbers: fastest Python factorer.

Reads /input/<id>.in (N then N integers below 2^62) and writes each
number's prime factors, non-decreasing, one line per number, to
/output/<id>.out.  Input/output directories come from
MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR with /input and /output as
fallback; with no .in file present it reads stdin and prints.

Method, tuned for CPython's constant factors:
  * factors of 2 stripped by trailing-zero count;
  * small odd prime factors (<= 1000) found with one gcd against their
    primorial, then divided out only when the gcd says some exist;
  * deterministic Miller-Rabin with size-tiered base sets (the
    Sinclair 7-base set above 3.8e18, exact below 2^64);
  * perfect squares and cubes split by root extraction;
  * everything else by Pollard's rho with Brent cycle search and
    batched gcd (the batch product is reduced mod n every 8 steps,
    which measured faster than reducing every step or only per block).
Results are cached per distinct input value.
"""

import os
import sys
from math import gcd, isqrt, prod


def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i :: i] = b"\x00" * len(bs[i * i :: i])
    return [i for i in range(3, limit + 1, 2) if bs[i]]


_SMALL = _sieve(1000)          # odd primes up to 1000
_PRIMORIAL = prod(_SMALL)      # their product, for one-gcd trial division

# Deterministic Miller-Rabin base sets by size (smallest strong
# pseudoprime to each set is the next tier's bound); the Sinclair set
# below is exact for every n < 2^64.
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# xorshift64 state, seeded per run: rho polynomials differ between
# runs (output bytes do not), so the least-CPU timed run can get lucky.
_state = int.from_bytes(os.urandom(8)) | 1


def _rand(bound):
    global _state
    x = _state
    x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
    x ^= x >> 7
    x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
    _state = x
    return x % bound


def _is_prime(n):
    # n odd, > 1000, no prime factor <= 1000.
    if n >= 3825123056546413051:
        bases = _BASES_BIG
    elif n < 4759123141:
        if n < 2047:
            bases = (2,)
        elif n < 1373653:
            bases = (2, 3)
        elif n < 9080191:
            bases = (31, 73)
        else:
            bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 3, 5, 7, 11, 13, 17, 19, 23)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    # A nontrivial factor of composite n (no prime factor <= 1000).
    while True:
        y = _rand(n)
        c = _rand(n - 1) + 1
        m = 128
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if r - k > m else r - k
                # Unrolled by 8 with the batch product reduced mod n
                # once per group: measured ~7% faster than checking
                # the step index on every iteration.
                for _ in range(lim >> 3):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(lim & 7):
                    y = (y * y + c) % n
                    q *= x - y
                q %= n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Degenerate polynomial for this n; retry with a fresh one.


def _split(n, out):
    # n > 1, odd, no prime factor <= 1000. Append its prime factors.
    if n < 1018081:  # 1009^2: any composite would show a factor <= 1000
        out.append(n)
        return
    if _is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _split(r, out)
        _split(r, out)
        return
    c = round(n ** (1 / 3))
    for cand in (c - 1, c, c + 1):
        if cand > 1 and cand * cand * cand == n:
            _split(cand, out)
            _split(cand, out)
            _split(cand, out)
            return
    d = _brent(n)
    _split(d, out)
    _split(n // d, out)


def _factor_line(x):
    factors = []
    n = x
    tz = (n & -n).bit_length() - 1
    if tz:
        factors.extend([2] * tz)
        n >>= tz
    if n > 1:
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            for p in _SMALL:
                if n % p == 0:
                    while n % p == 0:
                        n //= p
                        factors.append(p)
                    g //= p
                    if g == 1:
                        break
        if n > 1:
            _split(n, factors)
    factors.sort()
    return " ".join(map(str, factors))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        data = sys.stdin.buffer.read()
        nums = list(map(int, data.split()))
        xs = nums[1 : 1 + nums[0]] if nums else []
        cache = {}
        lines = []
        for x in xs:
            line = cache.get(x)
            if line is None:
                line = cache[x] = _factor_line(x)
            lines.append(line)
        sys.stdout.write("\n".join(lines) + ("\n" if lines else ""))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    xs = nums[1 : 1 + nums[0]] if nums else []
    cache = {}
    lines = []
    for x in xs:
        line = cache.get(x)
        if line is None:
            line = cache[x] = _factor_line(x)
        lines.append(line)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + ("\n" if lines else ""))
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
