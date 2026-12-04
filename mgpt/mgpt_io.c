/* MGPT diagnostics and output directories. */
#include "mgpt.h"
#include <errno.h>

static int create_directory(const char *path, struct mgpt *pmgpt) {
    struct stat info;
    if (mkdir(path, 0777) == 0) return _SUCCESS_;
    class_test(errno != EEXIST || stat(path, &info) != 0 || !S_ISDIR(info.st_mode),
               pmgpt->error_message, "Cannot create MGPT directory '%s': %s", path, strerror(errno));
    return _SUCCESS_;
}

#define SET_PATH(destination, ...) do { \
    int length = snprintf(destination, sizeof(destination), __VA_ARGS__); \
    class_test(length < 0 || (size_t)length >= sizeof(destination), \
               pmgpt->error_message, "MGPT output path is too long."); \
} while (0)

int StartOutput(struct mgpt *pmgpt) {
    if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
        fprintf(pmgpt->outlog, "\n -- %s --\n -- %s --\n -- %s --\n",
                pmgpt->model_comment, pmgpt->integration_method_comment,
                pmgpt->quadraturemethod_comment);
        fprintf(pmgpt->outlog, "maxnsteps=%d etaini=%g deta=%g etaout=%g\n",
                pmgpt->maxnsteps, pmgpt->xnow, pmgpt->dx, pmgpt->xstop);
    }
    return _SUCCESS_;
}

int setFilesDirs_log(struct output *pop, struct mgpt *pmgpt) {
    char subdirectory[MGPT_PATH_SIZE];
    SET_PATH(pmgpt->tmpDir, "%stmp", pop->root);
    class_call(create_directory(pmgpt->tmpDir, pmgpt), pmgpt->error_message, pmgpt->error_message);
    SET_PATH(subdirectory, "%s/Input", pmgpt->tmpDir);
    class_call(create_directory(subdirectory, pmgpt), pmgpt->error_message, pmgpt->error_message);
    SET_PATH(subdirectory, "%s/saving_lin_ps", pmgpt->tmpDir);
    class_call(create_directory(subdirectory, pmgpt), pmgpt->error_message, pmgpt->error_message);
    SET_PATH(pmgpt->logfilePath, "%s/mgpt%s.log", pmgpt->tmpDir, pmgpt->suffixModel);
    return _SUCCESS_;
}

int setFilesDirs(struct output *pop, struct mgpt *pmgpt) {
    SET_PATH(pmgpt->clptDir, "%sOutput_mgpt", pop->root);
    class_call(create_directory(pmgpt->clptDir, pmgpt), pmgpt->error_message, pmgpt->error_message);
    SET_PATH(pmgpt->fpfnamekfun, "%s/kfunctions%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    SET_PATH(pmgpt->fpfnamekfun_nw, "%s/kfunctions_nw%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    SET_PATH(pmgpt->fpfnameSPTPowerSpectrum, "%s/SPTPowerSpectrum%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    SET_PATH(pmgpt->fpfnameqfunctions, "%s/qfunctions%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    SET_PATH(pmgpt->fpfnameclptfunctions, "%s/clpt%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    SET_PATH(pmgpt->fpfnamev12, "%s/v12%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    SET_PATH(pmgpt->fpfnamesigma12_parallel, "%s/sigma12_parallel%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    SET_PATH(pmgpt->fpfnamesigma12_perp, "%s/sigma12_perp%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    SET_PATH(pmgpt->fpfnamersd, "%s/rsd_multipoles%s.dat", pmgpt->clptDir, pmgpt->suffixModel);
    return _SUCCESS_;
}

int EndRun(struct mgpt *pmgpt) {
    if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
        fclose(pmgpt->outlog);
        pmgpt->outlog = NULL;
    }
    return _SUCCESS_;
}
#undef SET_PATH
