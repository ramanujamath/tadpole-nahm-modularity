"""Independent verification of Lemmas A.1-A.3 and Theorems 3.2-3.4 (ranks 3, 4, 5).

Reads rank{r}/obstructions.json and rank{r}/certificate.json and checks, in exact
rational arithmetic (python-flint; no Singular, no floating point):
  * every certificate identity  sum_i A_i E_i = G_j  by exact expansion, and the degree bound;
  * the reverse containment: every E_i reduces to zero modulo the displayed generators;
  * (ranks 4, 5) the displayed generators form a lex Groebner basis (all S-polynomials
    reduce to zero), and the standard monomials give the stated quotient dimension;
  * the listed rational zeros, and the values of C.
Usage: python3 verify_low.py
"""
import os, sys, itertools
from fractions import Fraction as Fr
import flint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
from polyio import ctx_for, from_terms, load
from groebner_q import normal_form, is_groebner, standard_monomials

HERE = os.path.dirname(os.path.abspath(__file__))
Q = flint.fmpq

def load_rank(r):
    d = load(os.path.join(HERE, f'rank{r}', 'obstructions.json'))
    ctx = ctx_for(d['variables'])
    E = [from_terms(ctx, t) for t in d['polynomials']]
    c = load(os.path.join(HERE, f'rank{r}', 'certificate.json'))
    return d, ctx, E, c

def check_certs(ctx, E, c):
    zero = ctx.from_dict({})
    for entry in c['certificates']:
        G = from_terms(ctx, entry['target'])
        A = [from_terms(ctx, m) for m in entry['multipliers']]
        assert len(A) == len(E)
        assert sum((a * e for a, e in zip(A, E)), zero) == G, 'certificate identity fails'
        assert all(a.is_zero() or (a * e).total_degree() <= c['degree_bound'] for a, e in zip(A, E))
    return [from_terms(ctx, e['target']) for e in c['certificates']]

def ev(p, pt):
    """exact value of p at a rational point"""
    tot = Q(0)
    for m, c in p.to_dict().items():
        t = c
        for x, e in zip(pt, m):
            t *= Q(x.numerator, x.denominator) ** e
        tot += t
    return tot

def rank3():
    d, ctx, E, c = load_rank(3)
    u, v, z = ctx.gens()
    assert [int(e.total_degree()) for e in E] == [2, 3, 3, 4, 4]
    check_certs(ctx, E, c)                                  # (A.1): sum A_i E_i = u
    E0u = E[0].compose(ctx.from_dict({}), v, z)
    E1u = E[1].compose(ctx.from_dict({}), v, z)
    assert E0u == v * (v - 1)
    assert E1u == -48 * v * (v - 1) - 25 * z * (4 * z**2 - 1)
    J = [u, v**2 - v, 4 * z**3 - z]
    assert is_groebner(J)
    assert all(normal_form(e, J).is_zero() for e in E)        # reverse containment
    zeros = [(Fr(0), Fr(vv), Fr(zz)) for vv in (0, 1) for zz in (Fr(-1, 2), 0, Fr(1, 2))]
    C0 = from_terms(ctx, d['C0'])
    table = {(0, 0, 0): Fr(-7, 80), (0, 0, Fr(1, 2)): Fr(1, 40), (1, -1, Fr(1, 2)): Fr(9, 40),
             (-1, 1, 0): Fr(17, 80), (-1, 1, Fr(-1, 2)): Fr(9, 40), (-2, 2, Fr(-1, 2)): Fr(41, 40)}
    got = {}
    for (uu, vv, zz) in zeros:
        B = (uu - vv + 2 * zz, vv - 2 * zz, zz)
        got[B] = ev(C0, (uu, vv, zz))
    assert {k: Q(x.numerator, x.denominator) for k, x in table.items()} == got
    print('rank 3: Lemma A.1 certificate, substitutions and reverse division verified; 6 pairs (B,C) as in Theorem 3.2')

def rank4():
    d, ctx, E, c = load_rank(4)
    G = check_certs(ctx, E, c)
    assert [int(e.total_degree()) for e in E] == [2, 3, 3, 4, 4, 5, 5]
    assert all(normal_form(e, G).is_zero() for e in E)
    assert is_groebner(G)                                     # 45 S-polynomials
    S = standard_monomials(G, 4)
    assert sorted(S) == sorted([(0,0,0,0),(0,0,0,1),(0,0,0,2),(0,0,1,0),(0,0,2,0),(0,1,0,0),(0,1,0,1),(1,0,0,0)])
    table = [((0,0,0,0),Fr(-1,8)),((0,-1,1,0),Fr(5,24)),((0,0,0,Fr(1,2)),Fr(0)),((1,-1,1,0),Fr(3,8)),
             ((1,-1,1,Fr(-1,2)),Fr(1,3)),((2,-2,1,Fr(-1,2)),Fr(5,4)),((Fr(3,2),Fr(-3,2),Fr(1,2),0),Fr(9,16)),((1,-1,0,Fr(1,2)),Fr(1,4))]
    C4 = from_terms(ctx, d['C0'])
    for B, C in table:
        B = tuple(Fr(b) for b in B)
        assert all(ev(e, B) == 0 for e in E)
        assert ev(C4, B) == Q(C.numerator, C.denominator)
    assert len(set(B for B, _ in table)) == 8
    print('rank 4: Lemma A.2 (10 certificates, reverse division, 45 S-polynomials, quotient dim 8) and Theorem 3.3 table verified')

def rank5():
    d, ctx, E, c = load_rank(5)
    G = check_certs(ctx, E, c)
    u, v, x, y, z = ctx.gens()
    assert [int(e.total_degree()) for e in E] == [2, 2, 3, 3, 3, 4, 4, 4]
    assert all(normal_form(e, G).is_zero() for e in E)
    assert is_groebner(G)                                     # 15 S-polynomials
    S = standard_monomials(G, 5)
    assert len(S) == 9
    C0 = from_terms(ctx, d['C0'])
    target = (72 * x + 120 * y - 336 * z * (x + y) + 756 * z**2 - 55) / 336
    assert normal_form(C0 - target, G).is_zero()             # (3.x) formula for C
    pts = [(Fr(0), Fr(0), Fr(a), Fr(b), Fr(cz)) for a, b in ((0,0),(0,1),(1,1)) for cz in (Fr(-1,2),0,Fr(1,2))]
    table = {(0,0,0):Fr(-55,336),(1,1,Fr(1,2)):Fr(67,168),(-1,-1,0):Fr(137,336),(0,0,Fr(1,2)):Fr(-5,168),
             (0,-1,0):Fr(65,336),(1,0,Fr(1,2)):Fr(43,168),(-1,-1,Fr(-1,2)):Fr(67,168),(-2,-2,Fr(-1,2)):Fr(331,168),(-1,-2,Fr(-1,2)):Fr(211,168)}
    got = {}
    for P in pts:
        assert all(ev(e, P) == 0 for e in E)
        uu, vv, xx, yy, zz = P
        B = (uu - xx + 2*zz, xx - 2*zz, vv - yy + 2*zz, yy - 2*zz, zz)
        assert B[1] == -B[0] and B[3] == -B[2]
        got[(B[0], B[2], B[4])] = ev(C0, P)
    assert got == {k: Q(x.numerator, x.denominator) for k, x in table.items()}
    print('rank 5: Lemma A.3 (6 certificates, reverse division, 15 S-polynomials, quotient dim 9), C formula and Theorem 3.4 table verified')

if __name__ == '__main__':
    rank3(); rank4(); rank5()
