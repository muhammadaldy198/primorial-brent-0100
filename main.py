import os
from math import gcd, isqrt, prod


def _primes_upto(m):
    s = bytearray(b"\x01") * (m + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, isqrt(m) + 1):
        if s[i]:
            step = s[i * i :: i]
            s[i * i :: i] = b"\x00" * len(step)
    return [i for i in range(m + 1) if s[i]]


SMALL = _primes_upto(1000)
PRIMORIAL = prod(SMALL)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # Exact for n < 2^64: the seven bases decide every such n.
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def brent(n):
    # Pollard rho with Brent cycle search; gcd batched every 512 steps,
    # the batch product reduced only every 8 steps.
    c = 1
    while True:
        y = 2
        g = 1
        r = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = 512 if 512 < r - k else r - k
                i = 0
                while i + 8 <= lim:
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
                    i += 8
                while i < lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i += 1
                g = gcd(q, n)
                k += 512
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


MEMO = {}


def factor(n, out):
    hit = MEMO.get(n)
    if hit is not None:
        out.extend(hit)
        return
    start = len(out)
    _factor(n, out)
    MEMO[n] = out[start:]


def _factor(n, out):
    while n > 1:
        g = gcd(n, PRIMORIAL)
        if g == 1:
            break
        for p in SMALL:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
    if n == 1:
        return
    s = isqrt(n)
    if s * s == n:
        factor(s, out)
        factor(s, out)
        return
    if is_prime(n):
        out.append(n)
        return
    # Close-prime products fall to a few Fermat steps; random ones do not,
    # so the cap stays tiny and Brent does the real work.
    d = None
    s += 1
    for _ in range(16):
        t2 = s * s - n
        t = isqrt(t2)
        if t * t == t2 and s - t > 1:
            d = s - t
            break
        s += 1
    if d is None:
        d = brent(n)
    factor(d, out)
    factor(n // d, out)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1 : 1 + count]:
        n = int(token)
        line = cache.get(n)
        if line is None:
            out = []
            factor(n, out)
            out.sort()
            line = " ".join(map(str, out))
            cache[n] = line
        lines.append(line)
    payload = ("\n".join(lines) + "\n").encode()
    fd = os.open(os.path.join(out_dir, name[:-3] + ".out"),
                 os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    os.write(fd, payload)
    os.close(fd)
    os._exit(0)


main()
