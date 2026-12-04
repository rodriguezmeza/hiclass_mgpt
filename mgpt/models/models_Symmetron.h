/* Fast/full Symmetron selection. Shared linear law lives in symmetron.c. */
local void set_Model_Symmetron(struct mgpt *pmgpt)
{
    pmgpt->symmetron.eta_ssb = log(pmgpt->symmetron_a_ssb);
    pmgpt->symmetron.strength = 2*pmgpt->symmetron_beta0*pmgpt->symmetron_beta0;
    strcpy(pmgpt->model_comment, pmgpt->model_int_flag == SYMMETRON
           ? "Symmetron (large-scale kernels)" : "SymmetronFull (full one-loop kernels)");
}
