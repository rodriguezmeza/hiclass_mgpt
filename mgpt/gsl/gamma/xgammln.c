
/* Driver for routine gammln */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NRANSI
#include "nr_nransi.h"
#include "nrutil_nransi.h"

// Header as in gamma.c
#include "config.h"
#include "gsl_math.h"
#include "gsl_errno.h"
#include "gsl_sf_exp.h"
#include "gsl_sf_log.h"
#include "gsl_sf_psi.h"
#include "gsl_sf_trig.h"
#include "gsl_sf_gamma.h"

#include "error.h"
#include "check.h"

#include "chebyshev.h"
#include "cheb_eval.c"
//

#define MAXSTR 80

int main(void)
{
    gsl_sf_result r;
    gsl_sf_result r1, r2;

	char txt[MAXSTR];
	int i,nval;
	float actual,calc,x;
    FILE *fp;
    FILE *fp2;

    if ((fp = fopen("fncval.dat","r")) == NULL) {
		nrerror("Data file fncval.dat not found\n");
    }

	fgets(txt,MAXSTR,fp);
	while (strncmp(txt,"Gamma Function",14)) {
		fgets(txt,MAXSTR,fp);
		if (feof(fp)) nrerror("Data not found in fncval.dat\n");
	}
	fscanf(fp,"%d %*s",&nval);
	printf("\n%s\n",txt);
	printf("%10s %21s %21s\n","x","actual","gammln(x)");
	for (i=1;i<=nval;i++) {
		fscanf(fp,"%f %f",&x,&actual);
		if (x > 0.0) {
//			calc=(x<1.0 ? gammln(x+1.0)-log(x) : gammln(x));
            gsl_sf_lngamma_e(x, &r);
//            printf("%12.2f %20.6f %20.6f\n",x,log(actual),calc);
            printf("%12.2f %20.6f %20.6f\n",x,log(actual),r.val);
		}
	}

    fp2 = fopen("gammln.dat","w!");
    fclose(fp);
    if ((fp = fopen("fncval.dat","r")) == NULL) {
        nrerror("Data file fncval.dat not found\n");
    }
    fgets(txt,MAXSTR,fp);
    while (strncmp(txt,"Gamma Function",14)) {
        fgets(txt,MAXSTR,fp);
        if (feof(fp)) nrerror("Data not found in fncval.dat\n");
    }
    fscanf(fp,"%d %*s",&nval);
    for (i=1;i<=nval;i++) {
        fscanf(fp,"%f %f",&x,&actual);
        if (x > 0.0) {
//            calc=(x<1.0 ? gammln(x+1.0)-log(x) : gammln(x));
            gsl_sf_lngamma_e(x, &r);
//            fprintf(fp2,"%12.2f %20.6f\n",x,calc);
            fprintf(fp2,"%12.2f %20.6f\n",x,r.val);
        }
    }

    fclose(fp);
    fclose(fp2);
	return 0;
}

#undef MAXSTR
#undef NRANSI
