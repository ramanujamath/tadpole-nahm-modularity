"""Shared helpers: exact polynomials as JSON term lists, coordinate changes.

A polynomial is stored as a list of terms [exponent_vector, coefficient], where the
coefficient is an integer or a string "num/den".  Everything is exact (python-flint
fmpq_mpoly / fmpz_mpoly); no floating point is used.
"""
import json
from fractions import Fraction
import flint

def ctx_for(names, order='lex'):
    return flint.fmpq_mpoly_ctx.get(tuple(names), order)

def coef_str(c):
    c = Fraction(int(c.p), int(c.q)) if isinstance(c, flint.fmpq) else Fraction(c)
    return int(c) if c.denominator == 1 else f"{c.numerator}/{c.denominator}"

def coef_parse(s):
    if isinstance(s, int):
        return flint.fmpq(s)
    a, b = s.split('/')
    return flint.fmpq(int(a), int(b))

def to_terms(p):
    return [[list(map(int, m)), coef_str(c)] for m, c in sorted(p.to_dict().items(), reverse=True)]

def from_terms(ctx, terms):
    return ctx.from_dict({tuple(m): coef_parse(c) for m, c in terms})

def from_fr_dict(ctx, d):
    """dict exponent-tuple -> Fraction  ->  fmpq_mpoly"""
    return ctx.from_dict({tuple(k): flint.fmpq(v.numerator, v.denominator) for k, v in d.items() if v})

def primitive(p):
    """Clear denominators, remove integer content; sign: leading coefficient (lex) positive."""
    d = p.to_dict()
    if not d:
        return p
    from math import gcd, lcm
    den = 1
    for c in d.values():
        den = lcm(den, int(c.q))
    nums = {k: int(c.p) * (den // int(c.q)) for k, c in d.items()}
    g = 0
    for v in nums.values():
        g = gcd(g, v)
    lead = nums[max(nums)]
    if lead < 0:
        g = -g
    return p.context().from_dict({k: flint.fmpq(v // g) for k, v in nums.items()})

def dump(obj, path):
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
        f.write('\n')

def load(path):
    with open(path) as f:
        return json.load(f)
