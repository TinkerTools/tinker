#pragma once

#include "macro.hh"

namespace tinker { namespace tbias {
extern int& ntbias;
extern int& ntbterm;
extern int& tbiasint;
extern int& ntbsamp;
extern int& ntbbuf;
extern int& tbstep0;
extern int*& itbias;
extern int*& tbstep;
extern double& tbdt;
extern double& tbkt;
extern double& tbtime0;
extern double& tbmax;
extern double& tbsum;
extern double*& tbias1;
extern double*& tbias2;
extern double*& tbias3;
extern double*& tbias4;
extern double*& tbias5;
extern double*& tbias6;
extern double*& tblmda;
extern double*& tbener;
extern double*& tbvost;
extern int& tbiasrun;
extern char (&tbiasfile)[240];
extern char (*&tbterm)[240];

#ifdef TINKER_FORTRAN_MODULE_CPP
extern "C" int TINKER_MOD(tbias, ntbias);
extern "C" int TINKER_MOD(tbias, ntbterm);
extern "C" int TINKER_MOD(tbias, tbiasint);
extern "C" int TINKER_MOD(tbias, ntbsamp);
extern "C" int TINKER_MOD(tbias, ntbbuf);
extern "C" int TINKER_MOD(tbias, tbstep0);
extern "C" int* TINKER_MOD(tbias, itbias);
extern "C" int* TINKER_MOD(tbias, tbstep);
extern "C" double TINKER_MOD(tbias, tbdt);
extern "C" double TINKER_MOD(tbias, tbkt);
extern "C" double TINKER_MOD(tbias, tbtime0);
extern "C" double TINKER_MOD(tbias, tbmax);
extern "C" double TINKER_MOD(tbias, tbsum);
extern "C" double* TINKER_MOD(tbias, tbias1);
extern "C" double* TINKER_MOD(tbias, tbias2);
extern "C" double* TINKER_MOD(tbias, tbias3);
extern "C" double* TINKER_MOD(tbias, tbias4);
extern "C" double* TINKER_MOD(tbias, tbias5);
extern "C" double* TINKER_MOD(tbias, tbias6);
extern "C" double* TINKER_MOD(tbias, tblmda);
extern "C" double* TINKER_MOD(tbias, tbener);
extern "C" double* TINKER_MOD(tbias, tbvost);
extern "C" int TINKER_MOD(tbias, tbiasrun);
extern "C" char TINKER_MOD(tbias, tbiasfile)[240];
extern "C" char (*TINKER_MOD(tbias, tbterm))[240];

int& ntbias = TINKER_MOD(tbias, ntbias);
int& ntbterm = TINKER_MOD(tbias, ntbterm);
int& tbiasint = TINKER_MOD(tbias, tbiasint);
int& ntbsamp = TINKER_MOD(tbias, ntbsamp);
int& ntbbuf = TINKER_MOD(tbias, ntbbuf);
int& tbstep0 = TINKER_MOD(tbias, tbstep0);
int*& itbias = TINKER_MOD(tbias, itbias);
int*& tbstep = TINKER_MOD(tbias, tbstep);
double& tbdt = TINKER_MOD(tbias, tbdt);
double& tbkt = TINKER_MOD(tbias, tbkt);
double& tbtime0 = TINKER_MOD(tbias, tbtime0);
double& tbmax = TINKER_MOD(tbias, tbmax);
double& tbsum = TINKER_MOD(tbias, tbsum);
double*& tbias1 = TINKER_MOD(tbias, tbias1);
double*& tbias2 = TINKER_MOD(tbias, tbias2);
double*& tbias3 = TINKER_MOD(tbias, tbias3);
double*& tbias4 = TINKER_MOD(tbias, tbias4);
double*& tbias5 = TINKER_MOD(tbias, tbias5);
double*& tbias6 = TINKER_MOD(tbias, tbias6);
double*& tblmda = TINKER_MOD(tbias, tblmda);
double*& tbener = TINKER_MOD(tbias, tbener);
double*& tbvost = TINKER_MOD(tbias, tbvost);
int& tbiasrun = TINKER_MOD(tbias, tbiasrun);
char (&tbiasfile)[240] = TINKER_MOD(tbias, tbiasfile);
char (*&tbterm)[240] = TINKER_MOD(tbias, tbterm);
#endif
} }
