import sys
from math import gcd, isqrt

# Product of every prime up to 1000: one C-speed gcd strips small factors.
PRIMORIAL = 19590340644999083431262508198206381046123972390589368223882605328968666316379870661851951648789482321596229559115436019149189529725215266728292282990852649023362731392404017939142010958261393634959471483757196721672243410067118516227661133135192488848989914892157188308679896875137439519338903968094905549750386407106033836586660683539201011635917900039904495065203299749542985993134669814805318474080581207891125910
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
# Deterministic Miller-Rabin bases for every integer below 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def brent(n, c):
    """One Pollard-Brent search; returns a factor, possibly n itself."""
    y = 2
    r = 1
    q = 1
    g = 1
    ys = y
    x = y
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            step = 128 if r - k > 128 else r - k
            for _ in range(step):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += step
        r <<= 1
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                return g
    return g


def split(n, out):
    """Append the prime factors of a hard remainder (no factor <= 1000)."""
    if n == 1:
        return
    if n < 1000000:
        # A Brent divisor this small with no factor <= 1000 is prime.
        out.append(n)
        return
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        split(root, out)
        split(root, out)
        return
    c = 3
    d = n
    while d == n:
        d = brent(n, c)
        c += 1
    split(d, out)
    split(n // d, out)


def factor(n):
    out = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                while g % p == 0:
                    g //= p
        if g > 1:
            while n % g == 0:
                out.append(g)
                n //= g
    if n > 1:
        # No prime factor up to 1000 survived the primorial gcd, so a
        # remainder below 1000^2 cannot be composite: it is prime, and
        # Miller-Rabin would only spend seven pow() calls proving it.
        if n < 1000000:
            out.append(n)
        else:
            split(n, out)
    out.sort()
    return out


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    cache = {}
    lines = []
    for n in nums[1:1 + count]:
        hit = cache.get(n)
        if hit is None:
            hit = " ".join(map(str, factor(n)))
            cache[n] = hit
        lines.append(hit)
    return "\n".join(lines) + "\n"


def main():
    import os
    try:
        names = sorted(os.listdir("/input"))
    except OSError:
        names = []
    cases = [name for name in names if name.endswith(".in")]
    if cases:
        os.makedirs("/output", exist_ok=True)
        for name in cases:
            with open("/input/" + name, "rb") as fh:
                result = solve(fh.read())
            with open("/output/" + name[:-3] + ".out", "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
