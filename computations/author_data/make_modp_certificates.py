#!/usr/bin/env python3
"""Produce the mod-p cofactor certificates for the eliminations in ranks 2 and 6.

    python3 make_modp_certificates.py 2 6        (needs Singular; about 1 s)

For rank r the obstructions f_1..f_s are read from rank{r}/obstructions.json and reduced mod p.
Singular (liftstd) computes a Groebner basis g_1..g_t of I-bar for the degree reverse lexicographic
order together with a cofactor matrix T, g_j = sum_i T_ij f_i over F_p.
The result is written to rank{r}/modp_certificate.json; verify_modp.py checks it without Singular.
"""
import os, sys, json, re, subprocess, time
from polyio import load

HERE = os.path.dirname(os.path.abspath(__file__))
PRIME = {2: 1000003, 6: 1000003, 7: 1000003, 9: 1000033}


def coef_modp(c, p):
    if isinstance(c, int):
        return c % p
    a, b = map(int, c.split('/'))
    return a * pow(b, -1, p) % p


def poly_str(terms, names, p):
    out = []
    for m, c in terms:
        c = coef_modp(c, p)
        if c == 0:
            continue
        mono = '*'.join(f'{v}^{e}' for v, e in zip(names, m) if e)
        out.append(f'{c}*{mono}' if mono else f'{c}')
    return '+'.join(out) if out else '0'


TERM = re.compile(r'([+-]?)([^+-]+)')


def parse_singular(s, names, p):
    """Parse a Singular polynomial string over F_p into {exponent tuple: coefficient mod p}."""
    s = s.replace(' ', '').replace('\n', '')
    idx = {v: i for i, v in enumerate(names)}
    out = {}
    if s == '0':
        return out
    for sign, body in TERM.findall(s):
        c = 1; e = [0] * len(names)
        for f in body.split('*'):
            if f[0].isdigit():
                c *= int(f)
            else:
                v, _, k = f.partition('^')
                e[idx[v]] += int(k) if k else 1
        if sign == '-':
            c = -c
        key = tuple(e)
        out[key] = (out.get(key, 0) + c) % p
    return {k: v for k, v in out.items() if v}


def jgens(names, m):
    U = names[0:m]; X = names[m:2 * m]; z = names[2 * m]
    g = list(U) + [f'{x}^2-{x}' for x in X]
    g += [f'{X[i]}*{X[j]}-{X[i]}' for i in range(m) for j in range(m) if i != j]
    return g + [f'4*{z}^3-{z}']


def run(r):
    t0 = time.time()
    d = load(os.path.join(HERE, f'rank{r}', 'obstructions.json'))
    names = d['variables'] if isinstance(d['variables'], list) else d['names']
    F = d['polynomials']
    p = PRIME[r]
    s = f'ring R={p},({",".join(names)}),dp;\noption(redSB);\n'
    s += 'ideal I=' + ',\n'.join(poly_str(f, names, p) for f in F) + ';\n'
    s += 'matrix T;\nideal G=liftstd(I,T);\nint i;int j;\n'
    s += 'print("NG "+string(ncols(G)));\n'
    s += 'for(j=1;j<=ncols(G);j++){print("G "+string(G[j]));}\n'
    s += 'for(j=1;j<=ncols(G);j++){for(i=1;i<=nrows(T);i++){print("T "+string(i)+" "+string(j)+" "+string(T[i,j]));}}\n'
    s += 'quit;\n'
    out = subprocess.run(['Singular', '-q', '--no-warn'], input=s, capture_output=True, text=True, check=True).stdout
    G, T = [], {}
    for line in out.splitlines():
        if line.startswith('G '):
            G.append(parse_singular(line[2:], names, p))
        elif line.startswith('T '):
            _, i, j, poly = line.split(' ', 3)
            T[(int(i) - 1, int(j) - 1)] = parse_singular(poly, names, p)
    enc = lambda P: [[list(k), v] for k, v in sorted(P.items(), reverse=True)]
    cert = {'rank': r, 'p': p, 'variables': names, 'order': 'degrevlex (Singular dp) in the listed variable order',
            'generators': [enc(g) for g in G],
            'cofactors': [[enc(T.get((i, j), {})) for i in range(len(F))] for j in range(len(G))],
            'description': 'generators[j] = sum_i cofactors[j][i] * obstruction_i (mod p), obstructions as in obstructions.json'}
    path = os.path.join(HERE, f'rank{r}', 'modp_certificate.json')
    with open(path, 'w') as f:
        json.dump(cert, f, separators=(',', ':'))
    nterms = sum(len(c) for row in cert['cofactors'] for c in row)
    print(f'rank {r}: {len(G)} generators, {nterms} cofactor terms, {os.path.getsize(path) / 1e6:.1f} MB, {time.time() - t0:.0f}s')


if __name__ == '__main__':
    for a in sys.argv[1:]:
        run(int(a))
