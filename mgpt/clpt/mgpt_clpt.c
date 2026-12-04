#include "clpt.h"
#include <setjmp.h>
#include <stdarg.h>
#include <stdint.h>
#include <limits.h>

struct work_block { void *pointer; struct work_block *next; };
struct workspace { jmp_buf failure; struct work_block *blocks; };

void mgpt_clpt_error(const struct mgpt *p, const char *format, ...)
{
    va_list args;
    va_start(args, format);
    vsnprintf(((struct mgpt *)p)->error_message, _ERRORMSGSIZE_, format, args);
    va_end(args);
    longjmp(((struct workspace *)p->clpt_workspace)->failure, 1);
}

void *mgpt_clpt_alloc(const struct mgpt *p, size_t count, size_t size)
{
    struct workspace *work = p->clpt_workspace;
    if (!size || count > SIZE_MAX / size)
        mgpt_clpt_error(p, "CLPT allocation size overflow");
    struct work_block *block = malloc(sizeof(*block));
    void *data = calloc(count, size);
    if (!block || !data) {
        free(block);
        free(data);
        mgpt_clpt_error(p, "CLPT could not allocate work memory");
    }
    *block = (struct work_block){data, work->blocks};
    work->blocks = block;
    return data;
}

void mgpt_clpt_release(const struct mgpt *p, void *data)
{
    struct workspace *work = p->clpt_workspace;
    struct work_block **link = &work->blocks;
    while (*link && (*link)->pointer != data) link = &(*link)->next;
    if (*link) {
        struct work_block *block = *link;
        *link = block->next;
        free(block->pointer);
        free(block);
    }
}

double *mgpt_clpt_vector(const struct mgpt *p, int size)
{
    return mgpt_clpt_alloc(p, (size_t)size + 1, sizeof(double));
}

double **mgpt_clpt_matrix(const struct mgpt *p, int columns, int rows)
{
    double **matrix = mgpt_clpt_alloc(p, columns, sizeof(*matrix));
    for (int i = 0; i < columns; ++i) matrix[i] = mgpt_clpt_vector(p, rows);
    return matrix;
}

void mgpt_clpt_for(int size, int threads, void (*callback)(void *, int), void *state)
{
    /* The host growth solver mutates its run. Keep error unwinding on this
       thread; each independent Class instance owns all of its work memory. */
    (void)threads;
    for (int i = 0; i < size; ++i) callback(state, i);
}

double *mgpt_clpt_alloc_table(struct mgpt *p, const char *name, size_t rows,
                              int columns, const char *const *names)
{
    if (p->clpt_table_count >= 4 || rows > INT_MAX ||
        rows > SIZE_MAX / (size_t)columns / sizeof(double))
        mgpt_clpt_error(p, "CLPT result table size overflow");
    double *data = calloc(rows * columns, sizeof(double));
    if (!data) mgpt_clpt_error(p, "CLPT could not allocate result table");
    p->clpt_tables[p->clpt_table_count++] =
        (struct mgpt_clpt_table){name, (int)rows, columns, data, names};
    return data;
}

void mgpt_clpt_free(struct mgpt *p)
{
    for (int i = 0; i < p->clpt_table_count; ++i) free(p->clpt_tables[i].data);
    memset(p->clpt_tables, 0, sizeof(p->clpt_tables));
    p->clpt_table_count = 0;
}

int mgpt_clpt_validate(struct mgpt *p)
{
    const double finite_values[] = {
        p->rmin, p->rmax, p->clpt_kmin, p->clpt_kmax, p->clpt_pmax,
        p->clpt_b1, p->clpt_b2, p->clpt_bs2, p->clpt_b01,
        p->c1eft, p->c2eft, p->s2eft,
    };
    for (size_t i = 0; i < sizeof(finite_values)/sizeof(*finite_values); ++i)
        class_test(!isfinite(finite_values[i]), p->error_message,
                   "CLPT requires finite ranges, biases and EFT coefficients.");
    class_test(p->ngausslegpoints < 2 || p->nquadSteps < 2, p->error_message,
               "CLPT requires ngausslegpoints and nquadSteps >= 2.");
    class_test(p->has_mgpt_type && p->has_mgpt_clpt, p->error_message,
               "Use clpt=true or the legacy MGPT CLPT postprocessor separately.");
    if (p->gsm) {
        class_test(!isfinite(p->smin) || !isfinite(p->smax) || !isfinite(p->gsm_width),
                   p->error_message, "GSM requires finite separation limits and gsm_width.");
        return gsm_validate(p);
    }
    return clpt_validate(p);
}

int mgpt_clpt_compute(struct mgpt *p)
{
    /* Prepare the large-scale displacement coefficients independently of the
       Fourier-space output mode. Always use LCDM for their zero-k limit. */
    const int model = p->model_int_flag;
    p->model_int_flag = LCDM;
    p->f0 = f_growth_LCDM(p);
    global_D2v2_ptr second = DsSecondOrder_func(1e-20, 1e-20, 1e-20, p);
    const double norm = (3.0 / 7.0) * Dpk1D2(second) * Dpk2D2(second);
    p->KA_LCDM = DA2D2(second) / norm;
    p->KAp_LCDM = DA2primeD2(second) / norm - 2.0 * p->f0 * p->KA_LCDM;
    free(second);
    global_D3v2_ptr third = DsThirdOrder_func(1e-7, 1e-20, 1e-20, p);
    const double d3 = DpkD3(third) * DppD3(third) * DppD3(third);
    p->KR1_LCDM = (21.0 / 5.0) * D3symmD3(third) / d3;
    p->KR1p_LCDM = (7.0 / 5.0) * D3symmprimeD3(third) / (p->f0 * d3);
    free(third);
    p->model_int_flag = model;
    class_test(p->integration_status == _FAILURE_, p->error_message,
               "CLPT large-scale growth integration failed.");
    p->sigma2L = sigma2L_function(p);

    struct workspace *work = calloc(1, sizeof(*work));
    class_test(work == NULL, p->error_message, "CLPT could not allocate workspace.");
    p->clpt_workspace = work;
    int status;
    if (setjmp(work->failure)) status = _FAILURE_;
    else status = p->gsm ? gsm_compute(p, p, p) : clpt_compute(p, p, p, NULL);
    while (work->blocks) mgpt_clpt_release(p, work->blocks->pointer);
    free(work);
    p->clpt_workspace = NULL;
    if (status == _FAILURE_) mgpt_clpt_free(p);
    return status;
}

int mgpt_clpt_output(struct mgpt *p, struct output *out)
{
    for (int t = 0; t < p->clpt_table_count; ++t) {
        const struct mgpt_clpt_table *table = &p->clpt_tables[t];
        char path[MGPT_PATH_SIZE];
        int length = snprintf(path, sizeof(path), "%sz%g_%s.dat", out->root, p->zout, table->name);
        class_test(length < 0 || (size_t)length >= sizeof(path), out->error_message,
                   "CLPT output path is too long.");
        FILE *file = fopen(path, "w");
        class_test(file == NULL, out->error_message, "Could not open CLPT output '%s'.", path);
        fprintf(file, "# z=%g; separations and v12 in Mpc/h; variances in (Mpc/h)^2\n#", p->zout);
        for (int j = 0; j < table->columns; ++j) fprintf(file, " %s", table->column_names[j]);
        fputc('\n', file);
        for (int i = 0; i < table->rows; ++i) {
            for (int j = 0; j < table->columns; ++j)
                fprintf(file, "%s%.15e", j ? " " : "", table->data[(size_t)i * table->columns + j]);
            fputc('\n', file);
        }
        const int failed = ferror(file);
        const int closed = fclose(file);
        class_test(failed || closed, out->error_message, "Could not write CLPT output '%s'.", path);
    }
    return _SUCCESS_;
}
