#pragma once

#include "macro.hh"

#ifdef __cplusplus
extern "C" {
#endif
extern int TINKER_MOD(tbias, ntbias);
extern int TINKER_MOD(tbias, ntgbias);
extern int TINKER_MOD(tbias, ntbterm);
extern int TINKER_MOD(tbias, tbiasint);
extern int TINKER_MOD(tbias, ntbsamp);
extern int TINKER_MOD(tbias, ntbbuf);
extern int TINKER_MOD(tbias, tbstep0);
extern int TINKER_MOD(tbias, tbnbin);
extern int TINKER_MOD(tbias, ntbwin);
extern int TINKER_MOD(tbias, tbwlast);
extern int* TINKER_MOD(tbias, tbwcnt);
extern int* TINKER_MOD(tbias, tbwslot);
extern int* TINKER_MOD(tbias, itbias);
extern int* TINKER_MOD(tbias, itgbias);
extern int* TINKER_MOD(tbias, tgnx);
extern int* TINKER_MOD(tbias, tgny);
extern int* TINKER_MOD(tbias, tbstep);
extern double TINKER_MOD(tbias, tbdt);
extern double TINKER_MOD(tbias, tbkt);
extern double TINKER_MOD(tbias, tbtime0);
extern double* TINKER_MOD(tbias, tbias1);
extern double* TINKER_MOD(tbias, tbias2);
extern double* TINKER_MOD(tbias, tbias3);
extern double* TINKER_MOD(tbias, tbias4);
extern double* TINKER_MOD(tbias, tbias5);
extern double* TINKER_MOD(tbias, tbias6);
extern double* TINKER_MOD(tbias, tgx);
extern double* TINKER_MOD(tbias, tgy);
extern double* TINKER_MOD(tbias, tgf);
extern double* TINKER_MOD(tbias, tgfx);
extern double* TINKER_MOD(tbias, tgfy);
extern double* TINKER_MOD(tbias, tgfxy);
extern double* TINKER_MOD(tbias, tblmda);
extern double* TINKER_MOD(tbias, tbener);
extern double* TINKER_MOD(tbias, tbvost);
extern double* TINKER_MOD(tbias, tbwlmda);
extern double* TINKER_MOD(tbias, tbwsum);
extern int TINKER_MOD(tbias, tbiasrun);
extern int TINKER_MOD(tbias, tbbinned);
extern char TINKER_MOD(tbias, tbiasfile)[240];
extern char (*TINKER_MOD(tbias, tbterm))[240];
#ifdef __cplusplus
}
#endif
