import sys, glob, os
from math import gcd, isqrt

# Primes up to 1000 for cheap trial division.
SMALL = []
_sieve = bytearray(b'\x01') * 1001
for _i in range(2, 1001):
    if _sieve[_i]:
        SMALL.append(_i)
        _sieve[_i * _i:: _i] = b'\x00' * len(_sieve[_i * _i:: _i])
del _sieve, _i

def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Deterministic Miller-Rabin bases for n < 2^64.
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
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

def rho(n):
    # Brent's Pollard rho, batched GCD, deterministic polynomial sequence.
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                i = 0
                while i < lim:
                    step = lim - i
                    if step > 8:
                        step = 8
                    for _ in range(step):
                        y = (y * y + c) % n
                        q *= x - y
                    q %= n
                    i += step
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
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n == 1:
        return
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)

def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ''
    out = []
    for n in nums[1:1 + nums[0]]:
        fac = []
        factor(n, fac)
        fac.sort()
        out.append(' '.join(map(str, fac)))
    return '\n'.join(out)

def main():
    paths = sorted(glob.glob('/input/*.in'))
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'rb') as fh:
            sys.stdout.write(solve(fh.read()) + '\n')
    elif paths:
        os.makedirs('/output', exist_ok=True)
        for p in paths:
            with open(p, 'rb') as fh:
                result = solve(fh.read())
            name = os.path.basename(p)[:-3] + '.out'
            with open(os.path.join('/output', name), 'w') as fh:
                fh.write(result + ('\n' if result else ''))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()) + '\n')

if __name__ == '__main__':
    main()
# Revision: Brent cycle detection keeps it fast.
