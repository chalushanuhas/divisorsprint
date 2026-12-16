import os
import sys
from math import gcd, isqrt, prod


def _primes(limit):
    bs = bytearray(b"\x01") * limit
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i :: i] = b"\x00" * len(bs[i * i :: i])
    return [i for i in range(limit) if bs[i]]


PRIMES = _primes(1000)
PRIMORIAL = prod(PRIMES)
_P1_EXP = None


def _p1_exponent():
    # lcm(1..5000) from prime powers, built lazily on first hard composite.
    global _P1_EXP
    if _P1_EXP is None:
        exp = 1
        for p in _primes(5000):
            q = p
            while q * p <= 5000:
                q *= p
            exp *= q
        _P1_EXP = exp
    return _P1_EXP


def _jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _lucas_strong(n):
    # Strong Lucas test with Selfridge parameters (P = 1, D = 5, -7, 9, ...).
    d_param = 5
    while True:
        g = gcd(d_param, n)
        if 1 < g < n:
            return False
        if _jacobi(d_param, n) == -1:
            break
        d_param = -(d_param + 2) if d_param > 0 else -(d_param - 2)
    q_param = (1 - d_param) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    u, v, qk = 1, 1, q_param
    for bit in bin(d)[3:]:
        u = u * v % n
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if bit == "1":
            u, v = u + v, d_param * u + v
            if u & 1:
                u += n
            if v & 1:
                v += n
            u = u // 2 % n
            v = v // 2 % n
            qk = qk * q_param % n
    if u == 0 or v == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if v == 0:
            return True
    return False


def is_prime(n):
    if n < 2:
        return False
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2,)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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
    if len(bases) > 1:
        return True
    # Large n: Miller-Rabin base 2 plus strong Lucas (Baillie-PSW, exact
    # below 2^64) beats the seven-base deterministic set on CPU time.
    r = isqrt(n)
    if r * r == n:
        return False
    return _lucas_strong(n)


def pollard(n):
    c = 1
    tried_p1 = False
    while True:
        y, r, q, g = 2, 1, 1, 1
        ys = y
        while g == 1:
            if r == 4096 and not tried_p1:
                # ~8000 Brent steps found nothing, so the smallest factor is
                # probably large: one Pollard p-1 shot (a single C-level
                # pow) is worth trying before rho grinds on.
                tried_p1 = True
                exp = _p1_exponent()
                for a in (2, 3):
                    g = gcd(pow(a, exp, n) - 1, n)
                    if 1 < g < n:
                        return g
                    if g == 1:
                        break
                g = 1
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(256 if r - k > 256 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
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
    g = gcd(n, PRIMORIAL)
    if g > 1:
        rest = g
        for p in PRIMES:
            if p * p > rest:
                break
            if rest % p == 0:
                while rest % p == 0:
                    rest //= p
                while n % p == 0:
                    out[p] = out.get(p, 0) + 1
                    n //= p
        if rest > 1:
            while n % rest == 0:
                out[rest] = out.get(rest, 0) + 1
                n //= rest
    if n > 1:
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
    for x in nums[1 : 1 + nums[0]]:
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
