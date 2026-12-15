"""Sigma(X) for up to 128 integers below 2^62.

Each X is factored, then sigma is the product over its prime powers
p^e of 1 + p + ... + p^e. Factoring layers, cheapest first:

* one gcd against the product of all primes below 1000 reveals any
  small factor; gcds against group products say which ones;
* a leftover below 1009^2 with no small factor must itself be prime;
* perfect squares and cubes fall to integer roots, not rho;
* primality is deterministic Miller-Rabin for the 64-bit range;
* anything else goes to Pollard's rho (Brent cycle search, batched
  gcds), restarting with a new polynomial if a walk finds nothing.

Factorizations are memoized, so a repeated X is factored once.
"""

import os
from math import gcd, isqrt


def _small_primes():
    sieve = bytearray(b"\x01") * 1000
    sieve[0] = sieve[1] = 0
    for i in range(2, 32):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:1000:step] = bytes(len(range(start, 1000, step)))
    return [i for i, flag in enumerate(sieve) if flag]


_PRIMES = _small_primes()
_GROUPS = []
_PRIMORIAL = 1
for _start in range(0, len(_PRIMES), 21):
    _chunk = _PRIMES[_start:_start + 21]
    _product = 1
    for _prime in _chunk:
        _product *= _prime
    _GROUPS.append((_product, _chunk))
    _PRIMORIAL *= _product

_factorizations = {}


def is_prime(n):
    # Deterministic below 2^64. The short base set is proven below
    # 4759123141; the long one is the known seven-base set for the
    # full range, so strong pseudoprimes do not slip through.
    if n < 2 or n % 2 == 0:
        return n == 2
    odd_part = n - 1
    twos = (odd_part & -odd_part).bit_length() - 1
    odd_part >>= twos
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for base in bases:
        base %= n
        if base == 0:
            continue
        value = pow(base, odd_part, n)
        if value in (1, n - 1):
            continue
        for _ in range(twos - 1):
            value = value * value % n
            if value == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a nontrivial divisor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # A walk needing far more steps than the expected collision
    # length for a factor near sqrt(n) is abandoned, not endured.
    step_cap = 4 * int(n ** 0.25) + 1024
    constant = 1
    while True:
        walker = 2
        span = 1
        accumulator = 1
        divisor = 1
        anchor = batch_start = 0
        while divisor == 1 and span <= step_cap:
            anchor = walker
            for _ in range(span):
                walker = (walker * walker + constant) % n
            done = 0
            while done < span and divisor == 1:
                batch_start = walker
                for _ in range(min(128, span - done)):
                    walker = (walker * walker + constant) % n
                    accumulator = accumulator * (anchor - walker) % n
                divisor = gcd(accumulator, n)
                done += 128
            span *= 2
        if divisor == n:
            # Both factors landed in one batch; replay it step by
            # step to separate them.
            divisor = 1
            while divisor == 1:
                batch_start = (batch_start * batch_start + constant) % n
                divisor = gcd(anchor - batch_start, n)
        if 1 < divisor < n:
            return divisor
        constant += 1
        if constant == n - 2:
            constant += 1


def _absorb(target, source, multiplier):
    for prime, exponent in source.items():
        target[prime] = target.get(prime, 0) + multiplier * exponent


def _factorize(n):
    """{prime: exponent} for n. Cached dicts are read, never mutated."""
    cached = _factorizations.get(n)
    if cached is not None:
        return cached
    rest = n
    result = {}
    shared = gcd(rest, _PRIMORIAL)
    if shared > 1:
        for product, chunk in _GROUPS:
            if gcd(shared, product) == 1:
                continue
            for prime in chunk:
                if shared % prime:
                    continue
                exponent = 0
                while rest % prime == 0:
                    rest //= prime
                    exponent += 1
                result[prime] = exponent
            if rest == 1:
                break
    if rest > 1:
        if rest < 1009 * 1009:
            result[rest] = 1
        else:
            root = isqrt(rest)
            if root * root == rest:
                _absorb(result, _factorize(root), 2)
            elif is_prime(rest):
                result[rest] = 1
            else:
                cube_root = round(rest ** (1.0 / 3.0))
                while (cube_root + 1) ** 3 <= rest:
                    cube_root += 1
                while cube_root ** 3 > rest:
                    cube_root -= 1
                if cube_root ** 3 == rest:
                    _absorb(result, _factorize(cube_root), 3)
                else:
                    divisor = _pollard_brent(rest)
                    _absorb(result, _factorize(divisor), 1)
                    _absorb(result, _factorize(rest // divisor), 1)
    _factorizations[n] = result
    return result


def sigma(n):
    total = 1
    for prime, exponent in _factorize(n).items():
        if exponent == 1:
            total *= prime + 1
        else:
            total *= (pow(prime, exponent + 1) - 1) // (prime - 1)
    return total


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        inputs = sorted(f for f in os.listdir(input_dir)
                        if f.endswith(".in"))
    except OSError:
        inputs = []
    if inputs:
        with open(os.path.join(input_dir, inputs[0]), "rb") as handle:
            payload = handle.read()
    else:
        # Local runs only: grading mounts /input and closes stdin.
        import sys

        payload = sys.stdin.buffer.read()
    numbers = list(map(int, payload.split()))
    if not numbers:
        return
    answers = "\n".join(str(sigma(x)) for x in numbers[1:1 + numbers[0]])
    answers += "\n"
    if inputs:
        os.makedirs(output_dir, exist_ok=True)
        out_path = os.path.join(output_dir, inputs[0][:-3] + ".out")
        with open(out_path, "w") as handle:
            handle.write(answers)
    else:
        import sys

        sys.stdout.write(answers)


if __name__ == "__main__":
    main()
