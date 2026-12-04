/*==============================================================================
	HEADER: models.h			[model]
==============================================================================*/

#ifndef _models_h
#define _models_h

#define HS                          0
#define DGP                         3
#define LCDM                        2
#define SYMMETRON                   10
#define SYMMETRONFULL               11
//#define NEUTRIONS                   11
#define USERMODEL 100

#define EDSKERNELS 4
#define LCDMKERNELS 5

#define GSM 101
#define FKPT 102

// functions (mgpt_fns)
global real OmM(real eta, struct mgpt *pmgpt);
global real H(real eta, struct mgpt *pmgpt);
global real f1mgpt(real eta, struct mgpt *pmgpt);
global real f2mgpt(real eta, struct mgpt *pmgpt);
global real A0(real eta, struct mgpt *pmgpt);
//

// ==========================================
// Model global HEADERS
global real mu(real eta, real k, struct mgpt *pmgpt);
global real sourceA(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
global real sourceb(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
global real kpp(real x, real k, real p);
global real SD2(real eta, real x, real k, real p, struct mgpt *pmgpt);
global real S3I(real eta, real x, real k, real p, real Dpk, real Dpp,
                real D2f, real D2mf, struct mgpt *pmgpt);
global real S3II(real eta, real x, real k, real p, real Dpk, real Dpp,
                 real D2f, real D2mf, struct mgpt *pmgpt);
global real S3FL(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt);
global real S3dI(real eta, real x, real k, real p, real Dpk, real Dpp,
                 real D2f, real D2mf, struct mgpt *pmgpt);
// ==========================================

// User model :: reading/printing parameters (would be removed in the near future.)
global void ReadMGModelParameterFile(char *);
global void PrintMGModelParameterFile(char *, struct mgpt *pmgpt);

#endif // !_models_h
