import os
from math import gcd, isqrt, prod

# Primes up to 1000 and their product (primorial). One gcd against the
# primorial tells whether a number has any prime factor <= 1000, which
# replaces 168 trial divisions with a single C-level gcd.
_sieve = bytearray(b"\x01") * 1001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i::_i] = b"\x00" * len(_sieve[_i * _i::_i])
PRIMES = [i for i in range(1001) if _sieve[i]]
PRIMORIAL = prod(PRIMES)

# Deterministic Miller-Rabin bases for n < 2**64 (Sinclair's set).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # n odd, no prime factor <= 1000, n >= 10**6.
    if n < 4759123141:
        bases = (2, 7, 61)  # deterministic below 4,759,123,141
    else:
        bases = BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    out_path = None
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open(os.path.join(in_dir, name), "rb") as f:
                data = f.read()
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            break
    if data is None:  # local sample usage: stdin -> stdout
        import sys
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    values = nums[1:1 + nums[0]]

    # Dedupe, preserving first-seen order.
    uniq = []
    seen = set()
    for v in values:
        if v not in seen:
            seen.add(v)
            uniq.append(v)
    factors = {v: [] for v in uniq}
    queue = []  # (value, owner, multiplicity): composite, no factor <= 1000

    def classify(m, owner, mult, known_composite=False):
        # m > 1, no prime factor <= 1000.
        if m < 1000000:
            factors[owner].extend([m] * mult)
        elif not known_composite and is_prime(m):
            factors[owner].extend([m] * mult)
        else:
            r = isqrt(m)
            if r * r == m:
                classify(r, owner, mult * 2)
                return
            # A cube here has root > 1000 (no prime factor <= 1000), so
            # m > 10**9; skip the float cube root for smaller composites.
            if m > 1000000000:
                r = round(m ** (1.0 / 3.0))
                while (r + 1) ** 3 <= m:
                    r += 1
                while r ** 3 > m:
                    r -= 1
                if r * r * r == m:
                    classify(r, owner, mult * 3)
                    return
            queue.append((m, owner, mult))

    for n in uniq:
        m = n
        g = gcd(n, PRIMORIAL)
        if g > 1:
            # Factor g (its prime factors are <= 1000) instead of trial
            # dividing n: the loop stops as soon as g is exhausted.
            gg = g
            for p in PRIMES:
                if p * p > gg:
                    break
                if gg % p == 0:
                    if p == 2:
                        tz = (m & -m).bit_length() - 1
                        factors[n].extend([2] * tz)
                        m >>= tz
                    else:
                        while m % p == 0:
                            m //= p
                            factors[n].append(p)
                    while gg % p == 0:
                        gg //= p
                    if gg == 1:
                        break
            if gg > 1:
                p = gg  # prime: a composite gg would have a factor <= sqrt(gg)
                while m % p == 0:
                    m //= p
                    factors[n].append(p)
        if m > 1:
            classify(m, n, 1)

    # Simultaneous Pollard-Brent: groups of up to 4 composites share one
    # polynomial walk modulo their product, so a single Python-level
    # iteration advances every number in the group at once. A number that
    # splits is removed and the rest keep walking from the same state.
    attempt = 0
    while queue:
        queue.sort(reverse=True)
        pending = queue
        queue = []
        attempt += 1
        c = attempt  # 1, then 2, ... on the rare retry round
        # Pack groups by total size: ~256 bits of modulus (four 62-bit
        # numbers, or more smaller ones) is the sweet spot for mulmod cost.
        groups = []
        cur = []
        cur_bits = 0
        for it in pending:
            b = it[0].bit_length()
            if cur and cur_bits + b > 256:
                groups.append(cur)
                cur = []
                cur_bits = 0
            cur.append(it)
            cur_bits += b
        if cur:
            groups.append(cur)
        for items in groups:
            mod = 1
            for v, _, _ in items:
                mod *= v
            y = 2 % mod
            r = 1
            q = 1
            while items:
                x = y
                for _ in range(r >> 2):
                    y = (y * y + c) % mod
                    y = (y * y + c) % mod
                    y = (y * y + c) % mod
                    y = (y * y + c) % mod
                for _ in range(r & 3):
                    y = (y * y + c) % mod
                k = 0
                while k < r and items:
                    ys = y
                    batch = r - k
                    if batch > 32:
                        batch = 32
                    if mod < 18446744073709551616:
                        # Single number left: defer q's reduction, unroll 4x.
                        for _ in range(batch >> 2):
                            y = (y * y + c) % mod
                            q *= x - y
                            y = (y * y + c) % mod
                            q *= x - y
                            y = (y * y + c) % mod
                            q *= x - y
                            y = (y * y + c) % mod
                            q = q * (x - y) % mod
                        for _ in range(batch & 3):
                            y = (y * y + c) % mod
                            q = q * (x - y) % mod
                    else:
                        for _ in range(batch):
                            y = (y * y + c) % mod
                            q = q * (x - y) % mod
                    if gcd(q, mod) > 1:
                        rest = []
                        for v, owner, mult in items:
                            d = gcd(q, v)
                            if d == 1:
                                rest.append((v, owner, mult))
                                continue
                            if d == v:
                                # Both factors landed in one batch (or
                                # x == y mod v): replay it modulo v.
                                yy = ys % v
                                xx = x % v
                                d = 1
                                for _ in range(batch):
                                    yy = (yy * yy + c) % v
                                    d = gcd(xx - yy, v)
                                    if d > 1:
                                        break
                            if 1 < d < v:
                                classify(d, owner, mult)
                                classify(v // d, owner, mult)
                            else:
                                queue.append((v, owner, mult))  # retry, new c
                        items = rest
                        if items:
                            mod = 1
                            for v, _, _ in items:
                                mod *= v
                            y %= mod
                            x %= mod
                            q = 1
                    k += batch
                r <<= 1
                if r > 1 << 24:
                    queue.extend(items)
                    break

    out = "\n".join(
        " ".join(map(str, sorted(factors[v]))) for v in values
    ) + "\n"
    if out_path is None:
        import sys
        sys.stdout.write(out)
    else:
        with open(out_path, "w") as f:
            f.write(out)


main()
