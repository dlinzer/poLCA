#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* .C calls */
extern void d2lldbeta2(double *rgivy, double *prior, double *x, int *obs, int *classes, int *xcols, double *grad, double *hess);
extern void postclass(double *prior, double *probs, int *y, int *items, int *obs, int *numChoices, int *classes, double *posterior);
extern void probhat(int *y, double *post, int *items, int *obs, int *numChoices, int *classes, double *probhat);
extern void ylik(double *probs, int *y, int *obs, int *items, int *numChoices, int *classes, double *lik);

static const R_CMethodDef CEntries[] = {
    {"d2lldbeta2", (DL_FUNC) &d2lldbeta2, 8},
    {"postclass",  (DL_FUNC) &postclass,  8},
    {"probhat",    (DL_FUNC) &probhat,    7},
    {"ylik",       (DL_FUNC) &ylik,       7},
    {NULL, NULL, 0}
};

void R_init_poLCA(DllInfo *dll)
{
    R_registerRoutines(dll, CEntries, NULL, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
