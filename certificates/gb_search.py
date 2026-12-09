#!/usr/bin/env python3
"""Traced Groebner-basis search over F_p for the eliminations of ranks 2, 6, 7 and 9.

    gcc -O2 -o trace_gb trace_gb.c -lflint
    python3 gb_search.py 2 6 7 9
    python3 gb_search.py 2 6 7 9 --top

Reads rank{r}/obstructions.json, reduces mod p, runs trace_gb (Buchberger with Gebauer-Moeller
criteria, FLINT arithmetic) and keeps only the steps that the final basis depends on.
Writes rank{r}/gb_trace.txt.xz, checked by verify_trace.py.  With --top the same is done for the
highest homogeneous parts of the obstructions ("top parts"), writing rank{r}/gb_trace_top.txt.xz;
that certificate shows that the top parts have a finite quotient (the hypothesis of Lemma 2.3).

Trace format (text, after a header line "TRACE r p n s"):
    N k a b c / M m_a / M m_b / Q l t + t term lines "e_1 .. e_n coeff" / ... / E
meaning B_k = c (m_a B_a - m_b B_b - sum_l q_l B_l), B_i (i < s) = obstruction i made monic;
the last line "A ..." lists the indices of the final basis.
"""
import os, sys, json, lzma, subprocess, time

HERE = os.path.dirname(os.path.abspath(__file__))
PRIME = {2: 1000003, 6: 1000003, 7: 1000003, 9: 1000033}


def cmod(c, p):
    if isinstance(c, int):
        return c % p
    a, b = map(int, c.split('/'))
    return a * pow(b, -1, p) % p


def parse_trace(path):
    steps, final = [], []
    with open(path) as f:
        lines = iter(f.read().split('\n'))
    for line in lines:
        if line.startswith('N '):
            _, k, a, b, c = line.split()
            st = {'k': int(k), 'a': int(a), 'b': int(b), 'c': int(c), 'lines': [line]}
            st['lines'].append(next(lines)); st['lines'].append(next(lines))
            deps = {st['a'], st['b']}
            while True:
                l = next(lines)
                st['lines'].append(l)
                if l == 'E':
                    break
                if l.startswith('Q '):
                    _, idx, t = l.split(); deps.add(int(idx))
                    for _ in range(int(t)):
                        st['lines'].append(next(lines))
            st['deps'] = deps
            steps.append(st)
        elif line.startswith('A'):
            final = [int(x) for x in line.split()[1:]]
    return steps, final


def top_part(f):
    D = max(sum(m) for m, c in f)
    return [[m, c] for m, c in f if sum(m) == D]


def run(r, top=False):
    t0 = time.time()
    d = json.load(open(os.path.join(HERE, f'rank{r}', 'obstructions.json')))
    n = len(d['variables']); p = PRIME[r]; F = d['polynomials']; s = len(F)
    if top:
        F = [top_part(f) for f in F]
    tag = '_top' if top else ''
    inp = f'/tmp/gbin_r{r}{tag}.txt'; raw = f'/tmp/gbtrace_r{r}{tag}.txt'
    with open(inp, 'w') as fo:
        fo.write(f'{n} {p} {s}\n')
        for f in F:
            terms = [(m, cmod(c, p)) for m, c in f if cmod(c, p)]
            assert terms, 'polynomial vanishes mod p'
            fo.write(f'{len(terms)}\n')
            for m, c in terms:
                fo.write(' '.join(map(str, m)) + f' {c}\n')
    subprocess.run([os.path.join(HERE, 'trace_gb'), inp, raw], check=True)
    t1 = time.time()
    steps, final = parse_trace(raw)
    # keep ancestors of the final basis
    byk = {st['k']: st for st in steps}
    need, stack = set(), [k for k in final if k >= s]
    while stack:
        k = stack.pop()
        if k in need:
            continue
        need.add(k)
        stack.extend(j for j in byk[k]['deps'] if j >= s and j not in need)
    kept = [st for st in steps if st['k'] in need]
    path = os.path.join(HERE, f'rank{r}', f'gb_trace{tag}.txt.xz')
    with lzma.open(path, 'wt', preset=9) as fo:
        fo.write(f'TRACE{tag.upper()} {r} {p} {n} {s}\n')
        for st in kept:
            fo.write('\n'.join(st['lines']) + '\n')
        fo.write('A ' + ' '.join(map(str, final)) + '\n')
    qterms = sum(sum(1 for l in st['lines'] if l and l[0].isdigit()) for st in kept)
    print(f'rank {r}{" (top parts)" if top else ""}: search {t1 - t0:.1f}s; {len(steps)} new elements, {len(kept)} needed by the final basis '
          f'({len(final)} elements); {qterms} quotient terms kept; {os.path.getsize(path) / 1e6:.2f} MB')


if __name__ == '__main__':
    top = '--top' in sys.argv
    for a in sys.argv[1:]:
        if a != '--top':
            run(int(a), top)
