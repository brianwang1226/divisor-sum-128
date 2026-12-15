import os
from math import gcd, isqrt

# Primes below 1000, grouped so one gcd against their product finds
# whether a number has a small factor at all (one C call instead of a
# 168-step Python trial-division loop); group gcds pinpoint which.
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1000:_i] = b"\x00" * len(range(_i * _i, 1000, _i))
_PRIMES = [i for i in range(1000) if _sieve[i]]
_GROUPS = []
_PRIMORIAL = 1
for _i in range(0, len(_PRIMES), 21):
    _chunk = _PRIMES[_i:_i + 21]
    _prod = 1
    for _p in _chunk:
        _prod *= _p
    _GROUPS.append((_prod, _chunk))
    _PRIMORIAL *= _prod

_cache = {}


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64: bases 2, 7, 61 decide
    every n below 4759123141, and the seven bases below decide every
    n below 2^64, so strong pseudoprimes are still called composite.
    """
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = (2, 7, 61) if n < 4759123141 else (
        2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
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


def _rho(n):
    """One nontrivial factor of composite n, by Pollard's rho with
    Brent's cycle search and a gcd every 128 steps. A walk that runs
    far past the expected collision length is abandoned for the next
    polynomial, which also covers walks that end without a factor.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    limit = int(n ** 0.25) * 4 + 1024
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1 and r <= limit:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                main = lim & ~7
                for _ in range(0, main, 8):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim - main):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it slowly.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1
        if c == n - 2:
            c += 1


def _merge(out, sub, mult):
    for p, e in sub.items():
        out[p] = out.get(p, 0) + e * mult


def _fac(n):
    """Prime factorization of n as {prime: exponent}. Cached dicts are
    never mutated by callers; merges copy exponents out of them.
    """
    hit = _cache.get(n)
    if hit is not None:
        return hit
    m = n
    out = {}
    g = gcd(m, _PRIMORIAL)
    if g > 1:
        for prod, chunk in _GROUPS:
            if gcd(g, prod) == 1:
                continue
            for p in chunk:
                if g % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    out[p] = e
            if m == 1:
                break
    if m > 1:
        if m < 1018081:
            # No factor below 1000, and a composite here would need
            # two factors above 1000, whose product is at least
            # 1009 * 1009. So what is left is prime; skip the test.
            out[m] = 1
        else:
            # A square (say of a prime near 2^31) would cost rho a
            # full search; isqrt settles it at once. Same for a cube.
            root = isqrt(m)
            if root * root == m:
                _merge(out, _fac(root), 2)
            elif is_prime(m):
                out[m] = 1
            else:
                root = round(m ** (1.0 / 3.0))
                while (root + 1) ** 3 <= m:
                    root += 1
                while root ** 3 > m:
                    root -= 1
                if root ** 3 == m:
                    _merge(out, _fac(root), 3)
                else:
                    d = _rho(m)
                    _merge(out, _fac(d), 1)
                    _merge(out, _fac(m // d), 1)
    _cache[n] = out
    return out


def sigma(n):
    """Sum of all positive divisors of n, from its factorization:
    the product over prime powers p^e of (p^(e+1) - 1) / (p - 1).
    """
    total = 1
    for p, e in _fac(n).items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out_name = name[:-3] + ".out"
    else:
        # Local sample runs only; grading always mounts /input and
        # closes standard input, so this path is never taken there.
        import sys

        data = sys.stdin.buffer.read()
        out_name = None
    nums = list(map(int, data.split()))
    if not nums:
        return
    lines = [str(sigma(x)) for x in nums[1:1 + nums[0]]]
    text = "\n".join(lines) + "\n"
    if out_name is None:
        import sys

        sys.stdout.write(text)
    else:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
