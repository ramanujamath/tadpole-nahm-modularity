"""Search box for the companion certificates: the candidate monomials of P_1, ..., P_2k.

For operator i (1 <= i <= 2k) the exponent of a_j is at most
    0 for j = i,   1 for j = i +- 1,   1 for j = 0 (0 if i = 1),
    min(k, 3 + max(0, (i-3)//2)) for j = 2k,   2 otherwise,
and the total degree is at most i + dadd.  The caps were read off the k = 3, 4, 5 solutions;
dadd = 4 suffices for k <= 5, and the k = 6 supports lie in the box with dadd = 5.
    python3 box.py k dadd [outfile]   (prints the number of columns)
"""
import itertools, sys
from functools import lru_cache


def caps_for(k, i, dadd=4):
    n = 2 * k + 1; c = []
    for j in range(n):
        if j == n - 1:
            c.append(min(k, 3 + max(0, (i - 3) // 2)))
        elif j == 0:
            c.append(0 if i == 1 else 1)
        elif j == i:
            c.append(0)
        elif abs(j - i) == 1:
            c.append(1)
        else:
            c.append(2)
    return c, i + dadd


def count(caps, D):
    @lru_cache(None)
    def f(i, d):
        if i == len(caps):
            return 1
        return sum(f(i + 1, d - e) for e in range(min(caps[i], d) + 1))
    return f(0, D)


def write_box(k, path, dadd=4):
    tot = 0
    with open(path, 'w') as f:
        for i in range(2 * k, 0, -1):
            caps, D = caps_for(k, i, dadd)
            for b in itertools.product(*[range(x + 1) for x in caps]):
                if sum(b) <= D:
                    f.write(f"{i} {' '.join(map(str, b))}\n"); tot += 1
    return tot


if __name__ == '__main__':
    k, dadd = int(sys.argv[1]), int(sys.argv[2])
    if len(sys.argv) > 3:
        print(write_box(k, sys.argv[3], dadd))
    else:
        print(sum(count(*caps_for(k, i, dadd)) for i in range(1, 2 * k + 1)))
