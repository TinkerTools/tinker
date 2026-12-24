#pragma once

#include "macro.hh"

#ifdef __cplusplus
extern "C" {
#endif
extern int TINKER_MOD(ost, fli0);
extern int TINKER_MOD(ost, nflmda);
extern int TINKER_MOD(ost, nmetahist);
extern int TINKER_MOD(ost, nmethistsave);
extern int TINKER_MOD(ost, sizemetahist);
extern int* TINKER_MOD(ost, metaihist);
extern int* TINKER_MOD(ost, metanext);
extern int* TINKER_MOD(ost, metahead);
extern int* TINKER_MOD(ost, osthist);
extern int* TINKER_MOD(ost, ostnext);
extern int* TINKER_MOD(ost, osthead);
extern double TINKER_MOD(ost, hbias);
extern double TINKER_MOD(ost, maxwfhist);
extern double TINKER_MOD(ost, maxwlhist);
extern double TINKER_MOD(ost, ostbdgdfl);
extern double TINKER_MOD(ost, ostbdgdl);
extern double TINKER_MOD(ost, ostdgdl);
extern double TINKER_MOD(ost, ostgtempgamma);
extern double TINKER_MOD(ost, ostgthresh);
extern double TINKER_MOD(ost, ostltempgamma);
extern double TINKER_MOD(ost, ostlthresh);
extern double TINKER_MOD(ost, oststdev);
extern double TINKER_MOD(ost, wfhist);
extern double TINKER_MOD(ost, wflmda);
extern double TINKER_MOD(ost, wflmda2);
extern double TINKER_MOD(ost, wlhist);
extern double TINKER_MOD(ost, deltagkernel);
extern double TINKER_MOD(ost, deltagsample);
extern double* TINKER_MOD(ost, dvmetagrid);
extern double* TINKER_MOD(ost, metahhist);
extern double* TINKER_MOD(ost, metalhist);
extern double* TINKER_MOD(ost, metawhist);
extern double* TINKER_MOD(ost, ostghist);
extern double* TINKER_MOD(ost, osthhist);
extern double* TINKER_MOD(ost, ostwfhist);
extern double* TINKER_MOD(ost, ostwlhist);
extern double* TINKER_MOD(ost, fkernelmean);
extern double* TINKER_MOD(ost, fkernelsum);
extern double* TINKER_MOD(ost, fkernelwt);
extern double* TINKER_MOD(ost, fsamplemean);
extern double* TINKER_MOD(ost, fsamplesum);
extern double* TINKER_MOD(ost, fsamplewt);
extern double* TINKER_MOD(ost, gkernelmax);
extern double* TINKER_MOD(ost, gsamplemax);
extern double* TINKER_MOD(ost, vmetagrid);
extern double* TINKER_MOD(ost, gfkernel);
extern double* TINKER_MOD(ost, gkernel);
extern double* TINKER_MOD(ost, glfkernel);
extern double* TINKER_MOD(ost, glkernel);
extern int TINKER_MOD(ost, fastkernel);
extern int TINKER_MOD(ost, ostinterpol);
extern int TINKER_MOD(ost, ostoffset);
extern int TINKER_MOD(ost, ostsampmean);
extern int TINKER_MOD(ost, use_ostgtemp);
extern int TINKER_MOD(ost, use_ostltemp);
extern char TINKER_MOD(ost, metasavefile)[240];
#ifdef __cplusplus
}
#endif
