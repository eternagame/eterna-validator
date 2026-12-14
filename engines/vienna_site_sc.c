/* MFE fold with Eterna's ligand binding-site bonus, on an UNPATCHED ViennaRNA 2.4 or later:
 * the bonus is a soft constraint on the one interior loop (i,j)->(p,q).
 *
 * usage: vienna_site_sc [-d DANGLES] [-P PARAMFILE]
 * stdin, one job per line:   SEQUENCE [i p j q bonus]      (1-based; bonus in 0.01 kcal/mol)
 * stdout, one line per job:  STRUCTURE ENERGY
 * Build: see README.md in this folder.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ViennaRNA/model.h>
#include <ViennaRNA/fold_compound.h>
#include <ViennaRNA/mfe.h>
#include <ViennaRNA/constraints/soft.h>
#include <ViennaRNA/params/io.h>

typedef struct { int i, p, j, q, bonus; } site_t;

static int site_cb(int i, int j, int k, int l, unsigned char d, void *data) {
    site_t *s = (site_t *) data;
    if (d == VRNA_DECOMP_PAIR_IL && i == s->i && j == s->j && k == s->p && l == s->q)
        return -s->bonus;
    return 0;
}

int main(int argc, char **argv) {
    static char line[100000], seq[50000];
    vrna_md_t md;
    if (argc % 2 == 0) { fprintf(stderr, "options take one value each\n"); return 1; }
    for (int a = 1; a + 1 < argc; a += 2) {
        if (!strcmp(argv[a], "-d")) dangles = atoi(argv[a + 1]);     /* the library global */
        else if (!strcmp(argv[a], "-P")) read_parameter_file(argv[a + 1]);
        else { fprintf(stderr, "unknown option %s\n", argv[a]); return 1; }
    }
    set_model_details(&md);                  /* as RNAfold does: picks up the globals above */
    while (fgets(line, sizeof line, stdin)) {
        site_t s = {0, 0, 0, 0, 0};
        int n = sscanf(line, "%49999s %d %d %d %d %d", seq, &s.i, &s.p, &s.j, &s.q, &s.bonus);
        if (n < 1) continue;
        if (n != 1 && n != 6) { fprintf(stderr, "bad line: %s", line); return 1; }
        char *structure = (char *) malloc(strlen(seq) + 1);
        vrna_fold_compound_t *fc = vrna_fold_compound(seq, &md, VRNA_OPTION_MFE);
        if (n == 6) {
            vrna_sc_add_data(fc, &s, NULL);
            vrna_sc_add_f(fc, &site_cb);
        }
        float e = vrna_mfe(fc, structure);
        printf("%s %.2f\n", structure, e);
        fflush(stdout);
        vrna_fold_compound_free(fc);
        free(structure);
    }
    return 0;
}
