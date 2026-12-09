"""Common denominator of the series solution from a lift.c DUMP file (random combinations of x'(t)).
python3 pade.py dumpfile p w0  -> prints degree of D and writes D(w) mod p (monic) as JSON."""
import sys, json
f, p, w0 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
series = [list(map(int, l.split())) for l in open(f)]


def trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def sub(a, b):
    n = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)])


def mul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    return r


def divmod_(a, b):
    a = a[:]; q = [0] * max(0, len(a) - len(b) + 1); inv = pow(b[-1], -1, p)
    while len(a) >= len(b):
        c = a[-1] * inv % p; d = len(a) - len(b); q[d] = c
        for i, y in enumerate(b):
            a[i + d] = (a[i + d] - c * y) % p
        trim(a)
    return trim(q), a


def pade(s):
    N = len(s)
    r0, r1 = [0] * N + [1], trim(s[:])
    t0, t1 = [], [1]
    while len(r1) - 1 >= N // 2:
        q, r = divmod_(r0, r1)
        r0, r1 = r1, r
        t0, t1 = t1, sub(t0, mul(q, t1))
    return t1, len(r1) - 1


def monic(a):
    inv = pow(a[-1], -1, p)
    return [x * inv % p for x in a]


def gcd(a, b):
    while b:
        a, b = b, divmod_(a, b)[1]
    return monic(a)


L = [1]
for s in series:
    den, dnum = pade(s)
    den = monic(den)
    print('denominator degree', len(den) - 1, 'numerator degree', dnum)
    g = gcd(L, den)
    L = monic(mul(L, divmod_(den, g)[0]))
# shift t -> w - w0
D = [0] * len(L)
from math import comb
for d, c in enumerate(L):
    for l in range(d + 1):
        D[l] = (D[l] + c * comb(d, l) * pow(-w0, d - l, p)) % p
D = monic(trim(D))
print('lcm degree', len(D) - 1)
json.dump(D, open(f + '.D.json', 'w'))
