#pragma once

#include "macro.hh"

#ifdef __cplusplus
extern "C" {
#endif
extern int TINKER_MOD(pyramid, npyr);
extern int* TINKER_MOD(pyramid, ipyr);
extern int* TINKER_MOD(pyramid, pyrcen);
extern int* TINKER_MOD(pyramid, pyrtri);
extern int* TINKER_MOD(pyramid, pyrsym);
extern double* TINKER_MOD(pyramid, pyrqref);
extern double* TINKER_MOD(pyramid, pyrc);
extern double* TINKER_MOD(pyramid, pyrsc);
extern double* TINKER_MOD(pyramid, pyrudel);
extern double* TINKER_MOD(pyramid, pyrdm);
extern double* TINKER_MOD(pyramid, pyrdmr);
extern double* TINKER_MOD(pyramid, pyrdedu);
extern double* TINKER_MOD(pyramid, pyrdsv);
extern char (*TINKER_MOD(pyramid, pyrmeas))[1];
extern char (*TINKER_MOD(pyramid, pyraxo))[8];
extern int* TINKER_MOD(pyramid, pyrbnd);
extern int TINKER_MOD(pyramid, pyrsave);
extern int TINKER_MOD(pyramid, use_pyramid);
#ifdef __cplusplus
}
#endif
