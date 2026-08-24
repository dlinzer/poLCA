#include <stdlib.h> // for NULL
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

/* .C calls */
extern void d2lldbeta2(void *, void *, void *, void *, void *, void *, void *, void *);
extern void postclass(void *, void *, void *, void *, void *, void *, void *, void *);
extern void probhat(void *, void *, void *, void *, void *, void *, void *);
extern void ylik(void *, void *, void *, void *, void *, void *, void *);
extern SEXP rmulti_call(SEXP, SEXP, SEXP);
extern SEXP postclass_probhat_s1_call(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP postclass_probhat_call(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CMethodDef CEntries[] = {
    {"d2lldbeta2", (DL_FUNC) &d2lldbeta2, 8},
    {"postclass",  (DL_FUNC) &postclass,  8},
    {"probhat",    (DL_FUNC) &probhat,    7},
    {"ylik",       (DL_FUNC) &ylik,       7},
    {NULL, NULL, 0}
};

static const R_CallMethodDef CallEntries[] = {
    {"rmulti_call", (DL_FUNC) &rmulti_call, 3},
    {"postclass_probhat_s1_call", (DL_FUNC) &postclass_probhat_s1_call, 8},
    {"postclass_probhat_call", (DL_FUNC) &postclass_probhat_call, 8},
    {NULL, NULL, 0}
};

void R_init_poLCA(DllInfo *dll)
{
    R_registerRoutines(dll, CEntries, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
