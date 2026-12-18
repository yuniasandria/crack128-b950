import os
import sys
from math import gcd, isqrt

# Small primes to 10000, packed into primorial chunks for batch stripping:
# one gcd per chunk tells whether any prime in that chunk divides n.
_lim = 10000
_sv = bytearray(b"\x01") * (_lim + 1)
_sv[0:2] = b"\x00\x00"
for _i in range(2, isqrt(_lim) + 1):
    if _sv[_i]:
        _sv[_i * _i :: _i] = b"\x00" * ((_lim - _i * _i) // _i + 1)
CHUNKS = []
_prod = 1
_grp = []
for _p in range(2, _lim + 1):
    if not _sv[_p]:
        continue
    if _prod.bit_length() > 3000:
        CHUNKS.append((_prod, _grp))
        _prod = 1
        _grp = []
    _prod *= _p
    _grp.append(_p)
if _grp:
    CHUNKS.append((_prod, _grp))

# Deterministic Miller-Rabin bases for n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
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


def brent(n):
    """One nontrivial factor of composite n (Pollard-Brent, batched gcd)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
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
        c += 1


def factor_all(vals):
    results = []
    work = []
    for i, n in enumerate(vals):
        out = []
        m = n
        for prod, grp in CHUNKS:
            if m == 1:
                break
            if gcd(m, prod) > 1:
                for p in grp:
                    while m % p == 0:
                        out.append(p)
                        m //= p
                    if m == 1 or p * p > m:
                        break
        results.append(out)
        if m > 1:
            work.append((i, m))
    while work:
        nxt = []
        for i, m in work:
            # Cheap Fermat screen first: composites skip the full MR test.
            if m == 2 or (pow(2, m - 1, m) == 1 and is_prime(m)):
                results[i].append(m)
            else:
                d = brent(m)
                nxt.append((i, d))
                nxt.append((i, m // d))
        work = nxt
    for out in results:
        out.sort()
    return results


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        with open("/input/" + names[0], "rb") as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    vals = nums[1 : 1 + nums[0]]
    lines = [" ".join(map(str, f)) for f in factor_all(vals)]
    text = "\n".join(lines) + "\n"
    if names:
        out_name = names[0].rsplit(".", 1)[0] + ".out"
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + out_name, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
