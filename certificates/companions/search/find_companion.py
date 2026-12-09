#!/usr/bin/env python3
"""Find a companion certificate for identity (6.5) at u = 1 or u = w, in one run.

    gcc -O3 -o ech ech.c && gcc -O3 -o lift lift.c
    python3 find_companion.py k u out.jsonl.xz [--support FILE] [--dadd D] [--work DIR]

  k        index (4, 5, 6 are used in the paper)
  u        1 (v = 0) or w (v = 1/2)

Pipeline (all arithmetic modulo 61-bit primes; nothing here is trusted by the verifier):
  1. Support.  Unless --support is given, the unknown coefficients of P_1..P_2k are taken in the
     box of box.py (exponent caps read off the k = 3, 4, 5 solutions) and the linear system is
     solved once at a random point w0 by `ech` (sparse column echelon).  The columns where this
     basic solution is nonzero are linearly independent, so on them the solution is unique.
  2. Multiplier.  `lift` builds the echelon at w0 once and computes the power series of the
     solution in t = w - w0.  Pade approximation of four random combinations (pade.py) gives the
     common denominator D(w) mod p; three primes and rational reconstruction give D in Z[w].
  3. Numerators.  `lift` multiplies the series by D(w0 + t), checks that it terminates
     (at least 20 vanishing orders) and shifts back to powers of w, for three primes.
  4. Integers.  CRT with rational reconstruction (crt.py); a common denominator s of the
     reconstructed coefficients is absorbed into the multiplier, which becomes s*D.
Every step reports its time.  Check the result with ../verify_companions_stream.py.
"""
import os, sys, json, subprocess, time, random, shutil
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
PRIMES = [2305843009213693951, 2305843009213693921, 2305843009213693907]


def run(cmd, env=None, log=None):
    r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if log:
        open(log, 'a').write(' '.join(cmd) + '\n' + r.stderr + r.stdout)
    if r.returncode:
        raise RuntimeError(f'{cmd[0]} failed ({r.returncode}): {r.stderr[-400:]}')
    return r


def crt(res, ps):
    x, M = 0, 1
    for r, p in zip(res, ps):
        t = ((r - x) * pow(M, -1, p)) % p
        x += M * t; M *= p
    return x % M, M


def ratrec(a, M):
    r0, r1, t0, t1 = M, a % M, 0, 1
    while r1 * r1 * 2 > M:
        q = r0 // r1; r0, r1 = r1, r0 - q * r1; t0, t1 = t1, t0 - q * t1
    return Fraction(r1, t1)


def integer_D(Ds):
    """monic D mod p_i (lists, ascending) -> primitive integer D, positive leading coefficient"""
    assert len({len(d) for d in Ds}) == 1, 'denominator degrees differ between primes'
    def rec(ds, ps):
        return [ratrec(*crt([d[i] for d in ds], ps)) for i in range(len(ds[0]))]
    full, part = rec(Ds, PRIMES), rec(Ds[:2], PRIMES[:2])
    assert full == part, 'denominator not stable from two to three primes'
    from math import lcm, gcd
    L = 1
    for c in full:
        L = lcm(L, c.denominator)
    D = [int(c * L) for c in full]
    g = 0
    for c in D:
        g = gcd(g, c)
    return [c // g for c in D]


def main():
    a = sys.argv[1:]
    opt = {}
    while any(x.startswith('--') for x in a):
        j = next(i for i, x in enumerate(a) if x.startswith('--'))
        opt[a[j][2:]] = a[j + 1]; del a[j:j + 2]
    k, u, out = int(a[0]), a[1], os.path.abspath(a[2])
    umode = {'1': 0, 'w': 1}[u]
    work = os.path.abspath(opt.get('work', f'work_k{k}_{"zero" if umode == 0 else "half"}'))
    os.makedirs(work, exist_ok=True)
    log = os.path.join(work, 'log.txt')
    ech, lift = os.path.join(HERE, 'ech'), os.path.join(HERE, 'lift')
    rng = random.Random(1000 * k + umode)
    T0 = time.time()

    # 1. support
    sup = os.path.join(work, 'support.txt')
    if 'support' in opt:
        src = opt['support']
        if src.endswith('.xz'):
            import lzma
            open(sup, 'w').write(lzma.open(src, 'rt').read())
        else:
            shutil.copy(src, sup)
        print(f'support: {sum(1 for _ in open(sup))} columns (given)', flush=True)
    else:
        sys.path.insert(0, HERE)
        from box import write_box
        boxf = os.path.join(work, 'box.txt')
        nbox = write_box(k, boxf, dadd=int(opt.get('dadd', 4)))
        p = PRIMES[0]; w0 = rng.randrange(2, p - 1)
        t = time.time()
        r = run([ech, str(k), '0', '0', '0', str(w0), str(w0 if umode else 1), str(p), boxf], log=log)
        if r.stdout.startswith('NOSOL'):
            raise SystemExit(f'no solution in the box of {nbox} columns; increase --dadd')
        cols = [l.split()[:-1] for l in r.stdout.split('\n') if l.strip() and int(l.split()[-1])]
        with open(sup, 'w') as f:
            for c in cols:
                f.write(' '.join(c) + '\n')
        print(f'support: box of {nbox} columns solved in {time.time() - t:.1f}s; '
              f'{len(cols)} independent columns carry the solution', flush=True)

    # 2. multiplier
    one = os.path.join(work, 'one.D'); open(one, 'w').write('0 1\n')
    Nt = int(opt.get('Nt', 64))
    while True:
        Ds = []; ok = True; t = time.time()
        for i, p in enumerate(PRIMES):
            w0 = rng.randrange(2, p - 1)
            pre = os.path.join(work, f'p{i}')
            json.dump([1], open(one + '.json', 'w'))
            run([sys.executable, os.path.join(HERE, 'prep.py'), str(k), str(umode), str(p), one + '.json', pre], log=log)
            dump = pre + '.dump'
            env = dict(os.environ, DUMP=dump)
            run([lift, str(k), str(w0), str(umode), str(p), sup, pre + '.tgt', pre + '.D', str(Nt), pre + '.out'], env=env, log=log)
            r = run([sys.executable, os.path.join(HERE, 'pade.py'), dump, str(p), str(w0)], log=log)
            degs = [tuple(int(x) for x in l.split()[2::3][:2]) for l in r.stdout.split('\n') if l.startswith('denominator')]
            if any(dd + dn + 20 >= Nt for dd, dn in degs):
                ok = False; break
            Ds.append(json.load(open(dump + '.D.json')))
        if ok:
            break
        Nt *= 2
        print(f'  Pade needs more terms; Nt = {Nt}', flush=True)
    D = integer_D(Ds)
    Dfile = os.path.join(work, 'D.json'); json.dump(D, open(Dfile, 'w'))
    print(f'multiplier: degree {len(D) - 1}, from {Nt} series terms ({time.time() - t:.1f}s)', flush=True)

    # 3. numerators
    outs = []; t = time.time()
    degmax = 0
    for i, p in enumerate(PRIMES):
        w0 = rng.randrange(2, p - 1)
        pre = os.path.join(work, f'q{i}')
        run([sys.executable, os.path.join(HERE, 'prep.py'), str(k), str(umode), str(p), Dfile, pre], log=log)
        Ntn = Nt
        while True:
            try:
                run([lift, str(k), str(w0), str(umode), str(p), sup, pre + '.tgt', pre + '.D', str(Ntn), pre + '.out'], log=log)
                break
            except RuntimeError as e:
                if 'increase Nt' not in str(e) and '(7)' not in str(e):
                    raise
                Ntn *= 2
        outs.append(pre + '.out')
    print(f'numerators: 3 primes ({time.time() - t:.1f}s)', flush=True)

    # 4. integers
    t = time.time()
    r = run([sys.executable, os.path.join(HERE, 'crt.py'), sup] + outs +
            ['--write', out, '--k', str(k), '--u', u, '--D', Dfile, '--scale', 'auto'], log=log)
    print(r.stdout.strip().split('\n')[-1])
    print(f'wrote {out} ({os.path.getsize(out) / 1e6:.2f} MB); total {time.time() - T0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
