/* Traced Buchberger algorithm over F_p (FLINT nmod_mpoly, degrevlex).
 *
 * usage: trace_gb input.txt trace.txt
 * input:  "n p s" then s polynomials, each "nterms" followed by nterms lines "e_1 ... e_n coeff".
 * output: for every new basis element k (k >= s):
 *     N k a b c
 *     M e_1..e_n            (m_a)
 *     M e_1..e_n            (m_b)
 *     Q l nterms  followed by nterms lines "e_1..e_n coeff"   (one block per nonzero quotient)
 *     E                     (end of element)
 *   meaning  B_k = c * ( m_a B_a - m_b B_b - sum_l q_l B_l ),
 *   where B_i (i < s) is input i divided by its leading coefficient; B_k is monic.
 *   Finally "A i_1 i_2 ..." lists the final (minimal) basis.
 * Pair handling: Gebauer-Moeller criteria; normal selection strategy (smallest lcm degree first).
 * Reduction: nmod_mpoly_divrem_ideal by the current minimal basis (full reduction).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/nmod_mpoly.h>

static int n; static ulong P;
static nmod_mpoly_ctx_t ctx;
static nmod_mpoly_struct *B = NULL; static ulong *LT = NULL; static int nB = 0, capB = 0;
static int *active = NULL; static int nact = 0;
typedef struct { ulong *l; int a, b; ulong deg; } Pair;
static Pair *pairs = NULL; static int npairs = 0, cappairs = 0;

static ulong *lt_of(int i) { return LT + (size_t)i * n; }
static int divides(const ulong *a, const ulong *b) { for (int i = 0; i < n; i++) if (a[i] > b[i]) return 0; return 1; }
static int coprime(const ulong *a, const ulong *b) { for (int i = 0; i < n; i++) if (a[i] && b[i]) return 0; return 1; }
static void lcm(ulong *o, const ulong *a, const ulong *b) { for (int i = 0; i < n; i++) o[i] = a[i] > b[i] ? a[i] : b[i]; }
static int eq(const ulong *a, const ulong *b) { return memcmp(a, b, n * sizeof(ulong)) == 0; }
static ulong tdeg(const ulong *a) { ulong d = 0; for (int i = 0; i < n; i++) d += a[i]; return d; }

static int addB(nmod_mpoly_t f) {
    if (nB == capB) {
        capB = capB ? 2 * capB : 64;
        B = realloc(B, capB * sizeof(nmod_mpoly_struct));
        LT = realloc(LT, (size_t)capB * n * sizeof(ulong));
    }
    nmod_mpoly_init(B + nB, ctx); nmod_mpoly_swap(B + nB, f, ctx);
    nmod_mpoly_get_term_exp_ui(lt_of(nB), B + nB, 0, ctx);
    return nB++;
}
static void addpair(const ulong *l, int a, int b) {
    if (npairs == cappairs) { cappairs = cappairs ? 2 * cappairs : 256; pairs = realloc(pairs, cappairs * sizeof(Pair)); }
    pairs[npairs].l = malloc(n * sizeof(ulong)); memcpy(pairs[npairs].l, l, n * sizeof(ulong));
    pairs[npairs].a = a; pairs[npairs].b = b; pairs[npairs].deg = tdeg(l); npairs++;
}

/* Gebauer-Moeller update with the new element k */
static void update(int k) {
    const ulong *h = lt_of(k);
    int m = nact;
    ulong *C = malloc((size_t)(m ? m : 1) * n * sizeof(ulong));
    for (int t = 0; t < m; t++) lcm(C + (size_t)t * n, lt_of(active[t]), h);
    char *keep = calloc(m ? m : 1, 1);
    for (int t = 0; t < m; t++) {
        if (coprime(lt_of(active[t]), h)) { keep[t] = 2; continue; }   /* product criterion: no pair */
        int drop = 0;
        for (int u = 0; u < m && !drop; u++) {
            if (u == t) continue;
            if (divides(C + (size_t)u * n, C + (size_t)t * n)) {
                if (!eq(C + (size_t)u * n, C + (size_t)t * n) || u < t) drop = 1;
            }
        }
        keep[t] = drop ? 0 : 1;
    }
    /* B-criterion on old pairs */
    int w = 0; ulong *tmp = malloc(n * sizeof(ulong)), *tmp2 = malloc(n * sizeof(ulong));
    for (int t = 0; t < npairs; t++) {
        Pair *pp = pairs + t;
        int del = 0;
        if (divides(h, pp->l)) {
            lcm(tmp, lt_of(pp->a), h); lcm(tmp2, lt_of(pp->b), h);
            if (!eq(tmp, pp->l) && !eq(tmp2, pp->l)) del = 1;
        }
        if (del) free(pp->l); else pairs[w++] = *pp;
    }
    npairs = w;
    for (int t = 0; t < m; t++) if (keep[t] == 1) addpair(C + (size_t)t * n, active[t], k);
    /* new active set */
    int na = 0;
    for (int t = 0; t < m; t++) if (!divides(h, lt_of(active[t]))) active[na++] = active[t];
    active[na++] = k; nact = na;
    free(C); free(keep); free(tmp); free(tmp2);
}

static void write_poly_terms(FILE *o, const nmod_mpoly_t f) {
    ulong *e = malloc(n * sizeof(ulong));
    slong len = nmod_mpoly_length(f, ctx);
    for (slong t = 0; t < len; t++) {
        nmod_mpoly_get_term_exp_ui(e, f, t, ctx);
        for (int i = 0; i < n; i++) fprintf(o, "%lu ", e[i]);
        fprintf(o, "%lu\n", nmod_mpoly_get_term_coeff_ui(f, t, ctx));
    }
    free(e);
}

int main(int argc, char **argv) {
    FILE *in = fopen(argv[1], "r"); FILE *o = fopen(argv[2], "w");
    int s;
    if (fscanf(in, "%d %lu %d", &n, &P, &s) != 3) return 2;
    nmod_mpoly_ctx_init(ctx, n, ORD_DEGREVLEX, P);
    active = malloc(sizeof(int) * 1000000);
    ulong *e = malloc(n * sizeof(ulong));
    for (int i = 0; i < s; i++) {
        int nt; if (fscanf(in, "%d", &nt) != 1) return 3;
        nmod_mpoly_t f; nmod_mpoly_init(f, ctx);
        for (int t = 0; t < nt; t++) {
            for (int j = 0; j < n; j++) if (fscanf(in, "%lu", e + j) != 1) return 3;
            ulong c; if (fscanf(in, "%lu", &c) != 1) return 3;
            nmod_mpoly_set_coeff_ui_ui(f, c % P, e, ctx);
        }
        nmod_mpoly_make_monic(f, f, ctx);
        addB(f); nmod_mpoly_clear(f, ctx);
    }
    for (int i = 0; i < s; i++) update(i);
    long done = 0, zero = 0;
    ulong *ma = malloc(n * sizeof(ulong)), *mb = malloc(n * sizeof(ulong));
    nmod_mpoly_t S, T, R; nmod_mpoly_init(S, ctx); nmod_mpoly_init(T, ctx); nmod_mpoly_init(R, ctx);
    while (npairs) {
        int best = 0;
        for (int t = 1; t < npairs; t++) if (pairs[t].deg < pairs[best].deg) best = t;
        Pair pr = pairs[best]; pairs[best] = pairs[--npairs];
        int a = pr.a, b = pr.b; done++;
        for (int i = 0; i < n; i++) { ma[i] = pr.l[i] - lt_of(a)[i]; mb[i] = pr.l[i] - lt_of(b)[i]; }
        nmod_mpoly_zero(S, ctx); nmod_mpoly_zero(T, ctx);
        nmod_mpoly_set_coeff_ui_ui(S, 1, ma, ctx); nmod_mpoly_mul(S, S, B + a, ctx);
        nmod_mpoly_set_coeff_ui_ui(T, 1, mb, ctx); nmod_mpoly_mul(T, T, B + b, ctx);
        nmod_mpoly_sub(S, S, T, ctx);
        free(pr.l);
        int na = nact;
        nmod_mpoly_struct **Qp = malloc(na * sizeof(nmod_mpoly_struct *));
        nmod_mpoly_struct *Q = malloc(na * sizeof(nmod_mpoly_struct));
        const nmod_mpoly_struct **Bp = malloc(na * sizeof(nmod_mpoly_struct *));
        for (int t = 0; t < na; t++) { nmod_mpoly_init(Q + t, ctx); Qp[t] = Q + t; Bp[t] = B + active[t]; }
        nmod_mpoly_divrem_ideal(Qp, R, S, (nmod_mpoly_struct * const *)Bp, na, ctx);
        if (nmod_mpoly_is_zero(R, ctx)) { zero++; }
        else {
            ulong lc = nmod_mpoly_get_term_coeff_ui(R, 0, ctx);
            ulong c = n_invmod(lc, P);
            int k = nB;
            fprintf(o, "N %d %d %d %lu\nM", k, a, b, c);
            for (int i = 0; i < n; i++) fprintf(o, " %lu", ma[i]);
            fprintf(o, "\nM");
            for (int i = 0; i < n; i++) fprintf(o, " %lu", mb[i]);
            fprintf(o, "\n");
            for (int t = 0; t < na; t++) if (!nmod_mpoly_is_zero(Q + t, ctx)) {
                fprintf(o, "Q %d %ld\n", active[t], (long)nmod_mpoly_length(Q + t, ctx));
                write_poly_terms(o, Q + t);
            }
            fprintf(o, "E\n");
            nmod_mpoly_t F; nmod_mpoly_init(F, ctx); nmod_mpoly_scalar_mul_ui(F, R, c, ctx);
            addB(F); nmod_mpoly_clear(F, ctx);
            update(k);
            if ((nB - s) % 25 == 0)
                fprintf(stderr, "  %d new elements, %ld pairs reduced (%ld to zero), %d pending, degree %lu, active %d\n",
                        nB - s, done, zero, npairs, pr.deg, nact);
        }
        for (int t = 0; t < na; t++) nmod_mpoly_clear(Q + t, ctx);
        free(Q); free(Qp); free(Bp);
    }
    fprintf(o, "A");
    for (int t = 0; t < nact; t++) fprintf(o, " %d", active[t]);
    fprintf(o, "\n");
    fclose(o);
    fprintf(stderr, "done: %d elements (%d new), %ld pairs reduced (%ld to zero), final basis %d\n", nB, nB - s, done, zero, nact);
    return 0;
}
