/* MFE fold with Eterna's ligand binding-site bonus, for ViennaRNA 1.8.5 or 2.1.8 carrying
 * the EternaJS patch (lib/Vienna1/vienna1-eterna.patch or lib/Vienna2/vienna2-eterna.patch).
 * Mirrors EternaJS FullFoldWithBindingSite (emscripten/FullFold.cpp under lib/Vienna1 and lib/Vienna2).
 *
 * stdin, one job per line:   SEQUENCE [i p j q bonus]
 *   i,p,j,q  1-based: the interior loop closed by pair (i,j) with inner pair (p,q)
 *   bonus    integer, in 0.01 kcal/mol, subtracted from that loop's energy
 * stdout, one line per job:  STRUCTURE ENERGY
 * Build: see validator/engines/README.md
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fold.h"
#include "fold_vars.h"
#include "utils.h"

#ifdef VIENNA2
extern float fold_with_binding_site(const char *, char *, int, int, int, int, int);
#endif

int main(void) {
    static char line[100000], seq[50000];
    while (fgets(line, sizeof line, stdin)) {
        int i = 0, p = 0, j = 0, q = 0, bonus = 0;
        int n = sscanf(line, "%49999s %d %d %d %d %d", seq, &i, &p, &j, &q, &bonus);
        if (n < 1) continue;
        char *structure = (char *) space(strlen(seq) + 1);
        float e;
        fold_constrained = 0;
        if (n == 6) e = fold_with_binding_site(seq, structure, i, p, j, q, bonus);
        else if (n == 1) e = fold(seq, structure);
        else { fprintf(stderr, "bad line: %s", line); return 1; }
        printf("%s %.2f\n", structure, e);
        fflush(stdout);
        free_arrays();
        free(structure);
    }
    return 0;
}
