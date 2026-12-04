/*==============================================================================
 MODULE: mgpt_fftlog.c		[class_mgpt]
 ==============================================================================*/

#include "mgpt.h"
#include <complex.h>

#ifndef _mgpt_fftlog_h
#define _mgpt_fftlog_h

//#define USING_FFTLOG        1
#define USING_FFTLOG        0

//complex double M22(complex double nu1, complex double nu2);
int M22M(double kmin, double kmax, int Nfftlog, double biasnu,
         complex double **M22matrix);
int M22Mbias(double kmin, double kmax, int Nfftlog, double biasnu,
         complex double **M22matrix);
int M13M(double kmin, double kmax, int Nfftlog, double biasnu,
         complex double *M13vector);
int M13Mbias(double kmin, double kmax, int Nfftlog, double biasnu,
         complex double *M13vector);

#endif // !_mgpt_fftlog_h
