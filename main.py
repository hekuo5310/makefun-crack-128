# Crack 128 Big Numbers: factor up to 128 integers below 2^62, least CPU wins.
# Trial division by small primes first (most inputs shed small factors), then
# deterministic Miller-Rabin for < 2^64, then Pollard's rho with Brent's
# cycle detection and batched gcd for the hard semiprime remainders.
# Reads the single file in /input, writes the matching file in /output;
# falls back to stdin/stdout when /input is absent (the public sample).
import os
import sys
from math import gcd

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
         61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131,
         137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197,
         199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271,
         277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353,
         359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433,
         439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
         521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
         607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677,
         683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769,
         773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859,
         863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953,
         967, 971, 977, 983, 991, 997]
# Deterministic Miller-Rabin bases for n < 2^64.
BASES = [2, 325, 9375, 28178, 450775, 9780504, 1795265022]


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
        if p * p > n:
            return True
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Deterministic seeds: same input, same run.
    seed = 1
    while True:
        y = seed + 1
        c = seed * 7 + 1
        m = 256  # larger gcd batches: fewer gcd calls on hard semiprimes
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        seed += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def solve(data):
    nums = data.split()
    if not nums:
        return ''
    count = int(nums[0])
    lines = []
    for tok in nums[1:1 + count]:
        n = int(tok)
        facs = []
        for p in SMALL:
            if p * p > n:
                break
            while n % p == 0:
                facs.append(p)
                n //= p
            if n == 1:
                break
        if n > 1:
            factor(n, facs)
        facs.sort()
        lines.append(' '.join(map(str, facs)))
    return '\n'.join(lines) + ('\n' if lines else '')


def main():
    in_dir = '/input'
    if os.path.isdir(in_dir):
        names = [f for f in os.listdir(in_dir) if f.endswith('.in')]
        if names:
            name = sorted(names)[0]
            with open(os.path.join(in_dir, name), 'rb') as fh:
                data = fh.read()
            os.makedirs('/output', exist_ok=True)
            out_name = name[:-3] + '.out'
            with open(os.path.join('/output', out_name), 'w') as fh:
                fh.write(solve(data))
            return
    sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == '__main__':
    main()
