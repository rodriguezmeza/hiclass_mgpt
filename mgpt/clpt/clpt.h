/* Adapted from fkPT2; see README.md and LICENSE.fkpt2 in this directory. */
#ifndef FKPT2_CLPT_H
#define FKPT2_CLPT_H

#include "mgpt_clpt_internal.h"

enum clpt_velocity_column {
    CLPT_R, CLPT_XI, CLPT_V12, CLPT_SIGMA_PAR, CLPT_SIGMA_PERP,
    CLPT_VELOCITY_COLUMNS
};

struct clpt_velocity_grid {
    double min, max;
    int size;
    double *data;
};

int clpt_validate(struct mgpt *cmd);
int clpt_compute(struct mgpt *cmd, struct mgpt *gd,
                 struct mgpt *result, struct clpt_velocity_grid *grid);

#endif
