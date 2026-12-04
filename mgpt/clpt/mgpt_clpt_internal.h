#ifndef MGPT_CLPT_INTERNAL_H
#define MGPT_CLPT_INTERNAL_H

#include "mgpt.h"

/* Run-owned work memory and errors; no fkPT2 library or global state. */
void *mgpt_clpt_alloc(const struct mgpt *, size_t, size_t);
void mgpt_clpt_release(const struct mgpt *, void *);
double *mgpt_clpt_vector(const struct mgpt *, int);
double **mgpt_clpt_matrix(const struct mgpt *, int, int);
void mgpt_clpt_error(const struct mgpt *, const char *, ...)
    __attribute__((noreturn, format(printf, 2, 3)));
double *mgpt_clpt_alloc_table(struct mgpt *, const char *, size_t, int,
                              const char *const *);
void mgpt_clpt_for(int, int, void (*)(void *, int), void *);
int gsm_validate(struct mgpt *);
int gsm_compute(struct mgpt *, struct mgpt *, struct mgpt *);

#endif
