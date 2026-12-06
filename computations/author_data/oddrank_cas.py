"""Theorems 3.6 and 3.8 (ranks 7 and 9): the finite-field computations with Singular and msolve
(two independent implementations).  Writes into rank{r}/:
  singular_input.sing, singular_output.txt   std of I mod p, vdim, comparison with J,
                                             Hilbert series of the ideal of top parts
  msolve_input.ms, msolve_output.txt         reduced Groebner basis of I mod p (F4, msolve)
verify_oddrank.py re-checks the assertions without either program.
Usage: python3 oddrank_cas.py 7|9
"""
import os, sys, time, subprocess
from polyio import ctx_for, from_terms, load
import singular

HERE = os.path.dirname(os.path.abspath(__file__))
PRIME = {7: 1000003, 9: 1000033}
MSOLVE = os.environ.get('MSOLVE', '/opt/cas/sage_wheels/bin/msolve')

def jgens(names, m):
    U = names[0:m]; X = names[m:2 * m]; z = names[2 * m]
    g = list(U) + [f'{x}^2-{x}' for x in X]
    g += [f'{X[i]}*{X[j]}-{X[i]}' for i in range(m) for j in range(i + 1, m)]
    g.append(f'4*{z}^3-{z}')
    return g

def main(r):
    m = (r - 1) // 2; P = PRIME[r]
    d = load(os.path.join(HERE, f'rank{r}', 'obstructions.json'))
    names = d['variables']; ctx = ctx_for(names)
    E = [from_terms(ctx, t) for t in d['polynomials']]
    s = f"ring R={P},({','.join(names)}),dp;\noption(redSB);\n"
    s += 'ideal I=' + ',\n '.join(singular.poly_str(e, names) for e in E) + ';\n'
    s += 'ideal J=' + ','.join(jgens(names, m)) + ';\n'
    s += '''ideal SI=std(I); ideal SJ=std(J);
print("vdim(I mod p) = " + string(vdim(SI)));
print("vdim(J mod p) = " + string(vdim(SJ)));
print("J in I: " + string(size(reduce(J,SI))==0));
print("I in J: " + string(size(reduce(I,SJ))==0));
print("reduced std(I) = std(J): " + string(size(reduce(SI,SJ))==0 and size(reduce(SJ,SI))==0));
ideal T; int k;
for (k=1; k<=ncols(I); k++) { T[k]=jet(I[k],deg(I[k]))-jet(I[k],deg(I[k])-1); }
ideal ST=std(T);
print("top parts: dim = " + string(dim(ST)) + ", vdim = " + string(vdim(ST)));
print("first Hilbert series of the top-part ideal:"); print(hilb(ST,1));
print("second Hilbert series (h-vector):"); print(hilb(ST,2));
'''
    open(os.path.join(HERE, f'rank{r}', 'singular_input.sing'), 'w').write(s + 'quit;\n')
    t = time.time()
    out = singular.run(s)
    open(os.path.join(HERE, f'rank{r}', 'singular_output.txt'), 'w').write(out)
    print(out, f'(Singular {time.time()-t:.0f}s)', flush=True)
    if True:
        ms = ','.join(names) + f'\n{P}\n' + ',\n'.join(singular.poly_str(e, names).replace('(', '').replace(')', '').replace('+-', '-') for e in E) + '\n'
        fin = os.path.join(HERE, f'rank{r}', 'msolve_input.ms'); fout = os.path.join(HERE, f'rank{r}', 'msolve_output.txt')
        open(fin, 'w').write(ms)
        t = time.time()
        subprocess.run([MSOLVE, '-f', fin, '-g', '2', '-o', fout], check=True)
        print(open(fout).read()[:3000], f'(msolve {time.time()-t:.0f}s)')

if __name__ == '__main__':
    main(int(sys.argv[1]))
