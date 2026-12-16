import os
import sys
from math import gcd, isqrt

# Primes below 100, trial-divided out before anything heavier runs. Their
# product lets one C-level gcd skip the whole loop when n shares no factor
# with any of them (the common case for large primes and hard semiprimes).
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
         67, 71, 73, 79, 83, 89, 97)
PRIMORIAL = 2305567963945518424753102147331756070  # product of SMALL


def is_prime(n):
    # Deterministic Miller-Rabin. Below the known thresholds the first few
    # prime bases already decide primality; above them the known seven-base
    # set decides every n < 2^64, so strong pseudoprimes and Carmichael
    # numbers are still caught.
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        if a % n == 0:
            continue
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


def pollard(n):
    # Brent's Pollard rho. If a cycle closes without splitting n (this
    # happens for x^2 + 1 from 2 on some inputs), retry with the next
    # constant.
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(128 if r - k > 128 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    # Perfect squares (squares of large primes, fourth powers, ...) would
    # make rho crawl; factoring the root and doubling exponents is exact
    # and instant. isqrt is exact, so close-prime products are not fooled.
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    # Same idea for cubes of primes, checked only once n is known composite
    # so primes never pay for the float cube root. The float value only
    # nominates candidates; the exact cube check decides.
    cr = round(n ** (1 / 3))
    for cand in (cr - 1, cr, cr + 1):
        if cand > 1 and cand * cand * cand == n:
            sub = {}
            factor(cand, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 3 * e
            return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    out = {}
    if gcd(n, PRIMORIAL) > 1:
        for p in SMALL:
            if p * p > n:
                break
            while n % p == 0:
                out[p] = out.get(p, 0) + 1
                n //= p
        else:
            p = SMALL[-1]
    else:
        p = SMALL[-1]
    if n > 1:
        if p * p > n:
            # Trial division covered every prime up to sqrt(n): leftover is
            # prime (this also covers a leftover square of a small prime,
            # whose root was trial-divided out above).
            out[n] = out.get(n, 0) + 1
        else:
            factor(n, out)
    total = 1
    for p, e in out.items():
        total *= p + 1 if e == 1 else (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    if names:
        with open(os.path.join(in_dir, names[0]), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    cache = {}
    answers = []
    for x in nums[1:1 + nums[0]]:
        ans = cache.get(x)
        if ans is None:
            ans = cache[x] = sigma(x)
        answers.append(str(ans))
    text = "\n".join(answers) + "\n"
    if names:
        os.makedirs(out_dir, exist_ok=True)
        name = names[0][:-3] + ".out" if names[0].endswith(".in") else names[0] + ".out"
        with open(os.path.join(out_dir, name), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
