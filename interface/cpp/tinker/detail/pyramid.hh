#pragma once

#include "macro.hh"

namespace tinker { namespace pyramid {
extern int& npyr;
extern int*& ipyr;
extern int*& pyrcen;
extern int*& pyrtri;
extern int*& pyrsym;
extern double*& pyrqref;
extern double*& pyrc;
extern double*& pyrsc;
extern double*& pyrudel;
extern double*& pyrdm;
extern double*& pyrdmr;
extern double*& pyrdedu;
extern double*& pyrdsv;
extern char (*&pyrmeas)[1];
extern char (*&pyraxo)[8];
extern int*& pyrbnd;
extern int& pyrsave;
extern int& use_pyramid;

#ifdef TINKER_FORTRAN_MODULE_CPP
extern "C" int TINKER_MOD(pyramid, npyr);
extern "C" int* TINKER_MOD(pyramid, ipyr);
extern "C" int* TINKER_MOD(pyramid, pyrcen);
extern "C" int* TINKER_MOD(pyramid, pyrtri);
extern "C" int* TINKER_MOD(pyramid, pyrsym);
extern "C" double* TINKER_MOD(pyramid, pyrqref);
extern "C" double* TINKER_MOD(pyramid, pyrc);
extern "C" double* TINKER_MOD(pyramid, pyrsc);
extern "C" double* TINKER_MOD(pyramid, pyrudel);
extern "C" double* TINKER_MOD(pyramid, pyrdm);
extern "C" double* TINKER_MOD(pyramid, pyrdmr);
extern "C" double* TINKER_MOD(pyramid, pyrdedu);
extern "C" double* TINKER_MOD(pyramid, pyrdsv);
extern "C" char (*TINKER_MOD(pyramid, pyrmeas))[1];
extern "C" char (*TINKER_MOD(pyramid, pyraxo))[8];
extern "C" int* TINKER_MOD(pyramid, pyrbnd);
extern "C" int TINKER_MOD(pyramid, pyrsave);
extern "C" int TINKER_MOD(pyramid, use_pyramid);

int& npyr = TINKER_MOD(pyramid, npyr);
int*& ipyr = TINKER_MOD(pyramid, ipyr);
int*& pyrcen = TINKER_MOD(pyramid, pyrcen);
int*& pyrtri = TINKER_MOD(pyramid, pyrtri);
int*& pyrsym = TINKER_MOD(pyramid, pyrsym);
double*& pyrqref = TINKER_MOD(pyramid, pyrqref);
double*& pyrc = TINKER_MOD(pyramid, pyrc);
double*& pyrsc = TINKER_MOD(pyramid, pyrsc);
double*& pyrudel = TINKER_MOD(pyramid, pyrudel);
double*& pyrdm = TINKER_MOD(pyramid, pyrdm);
double*& pyrdmr = TINKER_MOD(pyramid, pyrdmr);
double*& pyrdedu = TINKER_MOD(pyramid, pyrdedu);
double*& pyrdsv = TINKER_MOD(pyramid, pyrdsv);
char (*&pyrmeas)[1] = TINKER_MOD(pyramid, pyrmeas);
char (*&pyraxo)[8] = TINKER_MOD(pyramid, pyraxo);
int*& pyrbnd = TINKER_MOD(pyramid, pyrbnd);
int& pyrsave = TINKER_MOD(pyramid, pyrsave);
int& use_pyramid = TINKER_MOD(pyramid, use_pyramid);
#endif
} }
