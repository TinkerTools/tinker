#pragma once

#ifdef __cplusplus
extern "C" {
#endif

#if defined(TINKER_GFORTRAN) && (__GNUC__ <= 7)
// https://gcc.gnu.org/onlinedocs/gfortran/Argument-passing-conventions.html
typedef int tinker_fchar_len_t;
#else
#include <string.h>
typedef size_t tinker_fchar_len_t;
#endif

typedef struct tinker_fchars_st { char* string; tinker_fchar_len_t capacity; } tinker_fchars;

void tinkerFortranRuntimeBegin(int, char**);
void tinkerFortranRuntimeEnd();

// active.f
void active_();
#define tinker_f_active active_
void saveonly_();
#define tinker_f_saveonly saveonly_
void msystem_();
#define tinker_f_msystem msystem_

// alterchg.f
void alterchg_();
#define tinker_f_alterchg alterchg_
void bndchg_(double* pdelta);
#define tinker_f_bndchg bndchg_
void angchg_(double* pdelta);
#define tinker_f_angchg angchg_

// alterpol.f
void alterpol_();
#define tinker_f_alterpol alterpol_
void altpol0a_();
#define tinker_f_altpol0a altpol0a_
void altpol0b_();
#define tinker_f_altpol0b altpol0b_
void rotexpl_(double* r, double* xr, double* yr, double* zr, double* p33i, double* p33k, double* ks2i, double* ks2k);
#define tinker_f_rotexpl rotexpl_

// analysis.f
void analysis_(double* energy);
#define tinker_f_analysis analysis_

// angles.f
void angles_();
#define tinker_f_angles angles_

// attach.f
void attach_();
#define tinker_f_attach attach_

// baoab.f
void baoab_(int* istep, double* dt);
#define tinker_f_baoab baoab_
void obabo_(int* istep, double* dt);
#define tinker_f_obabo obabo_
void oprep_(double* dt, double* vfric, double* vrand);
#define tinker_f_oprep oprep_

// barpair.f
void barpair_(int* nfrma, int* nfrmb, double* ua0, double* ua1, double* ub0, double* ub1, double* vola, double* volb, double* tempa, double* tempb, double* patm, int* nbst, int* verbose, double* dgfep, double* dgbar, int* nboot, double* sdu, double* uave, double* hbar, int* istat);
#define tinker_f_barpair barpair_
void barfep_(int* n, int* idx, double* uo, double* ut, double* vol, double* rt, double* pres, double* dg, double* dh, double* uave, double* vave);
#define tinker_f_barfep barfep_
void bariter_(int* na, int* ia, int* nb, int* ib, double* ua0, double* ua1, double* ub0, double* ub1, double* rta, double* rtb, double* cinit, int* maxiter, double* cnew, double* stdev, int* niter, double* hist, int* conv);
#define tinker_f_bariter bariter_
void barhbar_(int* na, int* ia, int* nb, int* ib, double* ua0, double* ua1, double* ub0, double* ub1, double* vola, double* volb, double* rta, double* rtb, double* pres, double* cbar, double* hbr);
#define tinker_f_barhbar barhbar_
void bootprep_(int* na, int* nb, double* ua0, double* ua1, double* ub0, double* ub1, double* vola, double* volb, double* rta, double* rtb, double* pres, double* cref, double* xmaxa, double* xmaxb, double* wa, double* hwa, double* wb, double* hwb, double* ea, double* eb);
#define tinker_f_bootprep bootprep_
void bootfep_(int* n, int* idx, double* uo, double* ut, double* vol, double* w, double* hw, double* xmax, double* rt, double* pres, double* dg, double* dh, double* uave, double* vave);
#define tinker_f_bootfep bootfep_
void bootiter_(int* na, int* ia, int* nb, int* ib, double* ea, double* eb, double* cref, double* rta, double* rtb, double* cinit, int* maxiter, double* cnew, int* conv);
#define tinker_f_bootiter bootiter_
void boothbar_(int* na, int* ia, int* nb, int* ib, double* ua0, double* ua1, double* ub0, double* ub1, double* vola, double* volb, double* ea, double* eb, double* cref, double* rta, double* rtb, double* pres, double* cbar, double* hbr);
#define tinker_f_boothbar boothbar_
void bootcheb_(int* nnode, double* node, double* wnode);
#define tinker_f_bootcheb bootcheb_
void bootcoef_(int* nnode, double* node, double* wnode, double* x, double* coef);
#define tinker_f_bootcoef bootcoef_
void boottab_(int* nnode, double* node, double* sgn, double* s0, int* nblk, int* boff, double* uo, double* ut, double* vol, double* w, double* e, double* pres, double* bsum, double* btab);
#define tinker_f_boottab boottab_
void bootpick_(int* nnode, int* nblk, int* boff, int* ndraw, int* icut, int* ncut, double* uo, double* vol, double* w, double* pres, double* bsum, double* btab, int* n, int* i1, int* i2, double* add, double* tsum, double* ttab, int* ok);
#define tinker_f_bootpick bootpick_
void bootfermi_(int* nnode, double* coef, double* es, double* ttab, int* i1, int* i2, double* add, double* uo, double* ut, double* vol, double* e, double* pres, int* nsum, double* fs, int* ok);
#define tinker_f_bootfermi bootfermi_
void bootbar_(int* nnode, double* node, double* wnode, double* s0, int* na, int* nb, int* ia1, int* ia2, int* ib1, int* ib2, double* adda, double* addb, double* ua0, double* ua1, double* ub0, double* ub1, double* vola, double* volb, double* ea, double* eb, double* hsuma, double* hsumb, double* taba, double* tabb, double* cref, double* rt, double* pres, double* cinit, int* maxiter, double* cnew, double* hbr, int* conv, int* ok);
#define tinker_f_bootbar bootbar_
void bootblock_(int* n, int* nblk, int* i, int* lo, int* hi);
#define tinker_f_bootblock bootblock_
void bootspan_(int* lo, int* hi, int* map, int* i1, int* i2);
#define tinker_f_bootspan bootspan_
void bootlist_(int* n, int* nblk, int* ndraw, int* icut, int* ncut, int* map, int* nlist, int* list);
#define tinker_f_bootlist bootlist_
void bootoff_(int* n, int* nblk, int* map, int* boff);
#define tinker_f_bootoff bootoff_
void bootncut_(int* n, int* nblk, int* icut, int* ncut, int* map, int* nfrm);
#define tinker_f_bootncut bootncut_
int barnbst_(int* n);
#define tinker_f_barnbst barnbst_
double barsd_(int* n, double* s, double* s2);
#define tinker_f_barsd barsd_

// basefile.f
void basefile_(char* string, tinker_fchar_len_t string_cap);
inline void tinker_f_basefile(tinker_fchars string) {
    return basefile_(string.string, string.capacity);
}

// beeman.f
void beeman_(int* istep, double* dt);
#define tinker_f_beeman beeman_

// bicubic.f
void bcuint_(double* y, double* y1, double* y2, double* y12, double* x1l, double* x1u, double* x2l, double* x2u, double* x1, double* x2, double* ansy);
#define tinker_f_bcuint bcuint_
void bcuint1_(double* y, double* y1, double* y2, double* y12, double* x1l, double* x1u, double* x2l, double* x2u, double* x1, double* x2, double* ansy, double* ansy1, double* ansy2);
#define tinker_f_bcuint1 bcuint1_
void bcuint2_(double* y, double* y1, double* y2, double* y12, double* x1l, double* x1u, double* x2l, double* x2u, double* x1, double* x2, double* ansy, double* ansy1, double* ansy2, double* ansy12, double* ansy11, double* ansy22);
#define tinker_f_bcuint2 bcuint2_
void bcucof_(double* y, double* y1, double* y2, double* y12, double* d1, double* d2, double* c);
#define tinker_f_bcucof bcucof_

// bitors.f
void bitors_();
#define tinker_f_bitors bitors_

// bonds.f
void bonds_();
#define tinker_f_bonds bonds_

// born.f
void born_();
#define tinker_f_born born_
void born1_();
#define tinker_f_born1 born1_
void tanhrsc_(double* ii, double* rhoi);
#define tinker_f_tanhrsc tanhrsc_
void tanhrscchr_(double* ii, double* rhoi, double* derival);
#define tinker_f_tanhrscchr tanhrscchr_

// bounds.f
void bounds_();
#define tinker_f_bounds bounds_

// calendar.f
void calendar_(int* year, int* month, int* day, int* hour, int* minute, int* second);
#define tinker_f_calendar calendar_

// center.f
void center_(int* n1, double* x1, double* y1, double* z1, int* n2, double* x2, double* y2, double* z2, double* xmid, double* ymid, double* zmid);
#define tinker_f_center center_
void compcent_(double* xcm, double* ycm, double* zcm);
#define tinker_f_compcent compcent_

// chkpole.f
void chkpole_();
#define tinker_f_chkpole chkpole_

// chkring.f
void chkring_(int* iring, int* ia, int* ib, int* ic, int* id);
#define tinker_f_chkring chkring_

// chksymm.f
void chksymm_(char* symmtyp, tinker_fchar_len_t symmtyp_cap);
inline void tinker_f_chksymm(tinker_fchars symmtyp) {
    return chksymm_(symmtyp.string, symmtyp.capacity);
}

// chkxyz.f
void chkxyz_(int* clash);
#define tinker_f_chkxyz chkxyz_

// cholesky.f
void cholesky_(int* nvar, double* a, double* b);
#define tinker_f_cholesky cholesky_

// clock.f
void settime_();
#define tinker_f_settime settime_
void gettime_(double* wall, double* cpu);
#define tinker_f_gettime gettime_

// cluster.f
void cluster_();
#define tinker_f_cluster cluster_

// column.f
void column_(int* nvar, int* hinit, int* hstop, int* hindex, int* cinit, int* cstop, int* cindex, int* cvalue);
#define tinker_f_column column_

// command.f
void command_();
#define tinker_f_command command_

// connect.f
void connect_();
#define tinker_f_connect connect_

// connolly.f
void connolly_(int* n, double* x, double* y, double* z, double* rad, double* exclude, double* reentrant, double* area, double* volume);
#define tinker_f_connolly connolly_
void nearby_();
#define tinker_f_nearby nearby_
void torus_();
#define tinker_f_torus torus_
void place_();
#define tinker_f_place place_
void inedge_(int* ien, int* itt);
#define tinker_f_inedge inedge_
void compress_();
#define tinker_f_compress compress_
void saddles_();
#define tinker_f_saddles saddles_
void gettor_(int* ia, int* ja, int* ttok, double* torcen, double* torad, double* torax);
#define tinker_f_gettor gettor_
void getprb_(int* ia, int* ja, int* ka, int* prbok, int* tb, double* bijk, double* hijk, double* uijk);
#define tinker_f_getprb getprb_
void ipedge_(int* ieq, int* ia);
#define tinker_f_ipedge ipedge_
void contact_();
#define tinker_f_contact contact_
void vam_(double* area, double* volume);
#define tinker_f_vam vam_
double depth_(int* ip, double* alt);
#define tinker_f_depth depth_
void measpm_(int* ifn, double* prism);
#define tinker_f_measpm measpm_
void measfq_(int* ifq, double* areaq, double* volq);
#define tinker_f_measfq measfq_
void measfs_(int* ifs, double* areas, double* vols, double* areasp, double* volsp);
#define tinker_f_measfs measfs_
void measfn_(int* ifn, double* arean, double* voln);
#define tinker_f_measfn measfn_
void projct_(double* pnt, double* unvect, int* icy, int* ia, double* spv, int* nedge, int* fail);
#define tinker_f_projct projct_
int ptincy_(double* pnt, double* unvect, int* icy);
#define tinker_f_ptincy ptincy_
void equclc_(double* spv, int* nedge, double* equ);
#define tinker_f_equclc equclc_
double rotang_(double* equ, int* nedge, double* unvect);
#define tinker_f_rotang rotang_
void vcross_(double* x, double* y, double* z);
#define tinker_f_vcross vcross_
double dot_(double* x, double* y);
#define tinker_f_dot dot_
double anorm_(double* x);
#define tinker_f_anorm anorm_
void vnorm_(double* x, double* xn);
#define tinker_f_vnorm vnorm_
double dist2_(double* x, double* y);
#define tinker_f_dist2 dist2_
double triple_(double* x, double* y, double* z);
#define tinker_f_triple triple_
double vecang_(double* v1, double* v2, double* axis, double* hand);
#define tinker_f_vecang vecang_
void cirpln_(double* circen, double* cirrad, double* cirvec, double* plncen, double* plnvec, int* cinsp, int* cintp, double* xpnt1, double* xpnt2);
#define tinker_f_cirpln cirpln_
void gendot_(int* ndots, double* dots, double* radius, double* xcenter, double* ycenter, double* zcenter);
#define tinker_f_gendot gendot_
void cerror_(char* string, tinker_fchar_len_t string_cap);
inline void tinker_f_cerror(tinker_fchars string) {
    return cerror_(string.string, string.capacity);
}

// control.f
void control_();
#define tinker_f_control control_

// cspline.f
void cspline_(int* n, double* xn, double* fn, double* b, double* c, double* d, double* h, double* du, double* dm, double* rc, double* rs);
#define tinker_f_cspline cspline_
void cytsy_(int* n, double* dm, double* du, double* cr, double* rs, double* x, int* iflag);
#define tinker_f_cytsy cytsy_
void cytsyp_(int* n, double* dm, double* du, double* cr, int* iflag);
#define tinker_f_cytsyp cytsyp_
void cytsys_(int* n, double* dm, double* du, double* cr, double* rs, double* x);
#define tinker_f_cytsys cytsys_

// cutoffs.f
void cutoffs_();
#define tinker_f_cutoffs cutoffs_

// damping.f
void dampewald_(int* rorder, double* r, double* r2, double* scale, double* dmpe);
#define tinker_f_dampewald dampewald_
void dampthole_(int* i, int* k, int* rorder, double* r, double* dmpik);
#define tinker_f_dampthole dampthole_
void damptholed_(int* i, int* k, int* rorder, double* r, double* dmpik);
#define tinker_f_damptholed damptholed_
void damppole_(double* r, int* rorder, double* alphai, double* alphak, double* dmpi, double* dmpk, double* dmpik);
#define tinker_f_damppole damppole_
void dampdir_(double* r, double* alphai, double* alphak, double* dmpi, double* dmpk);
#define tinker_f_dampdir dampdir_
void dampmut_(double* r, double* alphai, double* alphak, double* dmpik);
#define tinker_f_dampmut dampmut_
void damppot_(double* r, double* alphak, double* dmpk);
#define tinker_f_damppot damppot_
void damprep_(double* r, double* r2, double* rr1, double* rr3, double* rr5, double* rr7, double* rr9, double* rr11, int* rorder, double* dmpi, double* dmpk, double* dmpik);
#define tinker_f_damprep damprep_
void dampexpl_(double* r, double* preik, double* alphai, double* alphak, double* s2, double* ds2);
#define tinker_f_dampexpl dampexpl_
void dampdisp_(double* r, double* alphai, double* alphak, double* damp, double* ddamp);
#define tinker_f_dampdisp dampdisp_

// dcflux.f
void dcflux_(double* pot, double* dcfx, double* dcfy, double* dcfz);
#define tinker_f_dcflux dcflux_
void dcflux0_(double* pot, double* dcfx, double* dcfy, double* dcfz);
#define tinker_f_dcflux0 dcflux0_
void dcfluxadd_(double* pot, double* de, double* vir);
#define tinker_f_dcfluxadd dcfluxadd_
void dcfluxadd0_(double* dpot, double* de, double* vir);
#define tinker_f_dcfluxadd0 dcfluxadd0_

// deflate.f
void deflate_(int* n, int* nv, double* a, double* ev, double* vec);
#define tinker_f_deflate deflate_

// delete.f
void delete_(int* iatom);
#define tinker_f_delete delete_

// dexpol.f
void dexpol_();
#define tinker_f_dexpol dexpol_
void dexpol1a_();
#define tinker_f_dexpol1a dexpol1a_
void dexpol1b_();
#define tinker_f_dexpol1b dexpol1b_
void rotdexpl_(double* r, double* xr, double* yr, double* zr, double* ai, double* ak);
#define tinker_f_rotdexpl rotdexpl_

// diagq.f
void diagq_(int* n, int* nv, double* dd, double* ev, double* vec);
#define tinker_f_diagq diagq_

// diffeq.f
void diffeq_(int* nvar, double* y, double* x1, double* x2, double* eps, double* h1, double* hmin, int* nok, int* nbad, void (*gvalue)(double*, double*, double*));
#define tinker_f_diffeq diffeq_
void bsstep_(int* nvar, double* x, double* dydx, double* y, double* htry, double* eps, double* yscal, double* hdid, double* hnext, void (*gvalue)(double*, double*, double*));
#define tinker_f_bsstep bsstep_
void mmid_(int* nstep, double* htot, int* nvar, double* xs, double* dydx, double* y, double* yout, void (*gvalue)(double*, double*, double*));
#define tinker_f_mmid mmid_
void pzextr_(int* iest, int* nvar, double* xest, double* yest, double* yz, double* dy);
#define tinker_f_pzextr pzextr_
void gdastat_(int* nstep, double* beta, double* xx, char* status, tinker_fchar_len_t status_cap);
inline void tinker_f_gdastat(int* nstep, double* beta, double* xx, tinker_fchars status) {
    return gdastat_(nstep, beta, xx, status.string, status.capacity);
}

// dlambda.f
void refreshsublmda_();
#define tinker_f_refreshsublmda refreshsublmda_
void grpscale_(double* lmda, double* sc, double* dsc);
#define tinker_f_grpscale grpscale_
void grpvlmda_(int* ig, double* vlmd, double* vsgn);
#define tinker_f_grpvlmda grpvlmda_
void grpsoft_(double* pw, double* alpha, double* pm, double* pp, double* lsc, double* shf);
#define tinker_f_grpsoft grpsoft_
void grpsoft4_(double* pw, double* alpha, double* pm, double* pp, double* lsc, double* shf, double* a1, double* b1, double* a2, double* b2, double* c2);
#define tinker_f_grpsoft4 grpsoft4_
void grppcls_();
#define tinker_f_grppcls grppcls_
void grpvwt_(double* pw, double* wg, double* dwg, double* d2wg);
#define tinker_f_grpvwt grpvwt_
int lmdadrv_(int* use, double* dl, double* d2l);
#define tinker_f_lmdadrv lmdadrv_
void vdlflags_(int* dodl, int* dod2);
#define tinker_f_vdlflags vdlflags_
void chgdlflags_(int* dodl, int* dod2);
#define tinker_f_chgdlflags chgdlflags_
void pdlflags_(int* dodl, int* dod2);
#define tinker_f_pdlflags pdlflags_
void chgdlmda_(double* dq);
#define tinker_f_chgdlmda chgdlmda_
void dlprod_(double* si, double* sk, double* dsi, double* dsk, int* dod2, double* d1, double* d2);
#define tinker_f_dlprod dlprod_
void dlcscale_(double* qi, double* qk, double* dqi, double* dqk, int* mutd2, double* e, double* de, double* dc, double* dlambda, double* dlambda2, double* dlde, double* dldc);
#define tinker_f_dlcscale dlcscale_
void dlcpair_(int* i, int* k, double* xr, double* yr, double* zr, double* dldx, double* dldy, double* dldz, double* dfl, double* dvir);
#define tinker_f_dlcpair dlcpair_
void dlcvir_(double* xr, double* yr, double* zr, double* dldx, double* dldy, double* dldz, double* dvir);
#define tinker_f_dlcvir dlcvir_
void ctlmdasc_(int* dodl, double* sc, double* dsc, double* d2sc, int* live);
#define tinker_f_ctlmdasc ctlmdasc_
void eleclive_(int* live, int* doskip);
#define tinker_f_eleclive eleclive_
void mapsublmda_(double* lmda);
#define tinker_f_mapsublmda mapsublmda_
void sublmdamap_(double* lmda, char* map, int* nexp, int* invn, double* inveps, int* apmn, double* apmrho, double* qnt0, double* qnt1, double* sub, double* dsub, double* d2sub, tinker_fchar_len_t map_cap);
inline void tinker_f_sublmdamap(double* lmda, tinker_fchars map, int* nexp, int* invn, double* inveps, int* apmn, double* apmrho, double* qnt0, double* qnt1, double* sub, double* dsub, double* d2sub) {
    return sublmdamap_(lmda, map.string, nexp, invn, inveps, apmn, apmrho, qnt0, qnt1, sub, dsub, d2sub, map.capacity);
}
void maprelstage_(double* lmda);
#define tinker_f_maprelstage maprelstage_
void relstgcpl_(double* lmda, int* k2, int* k1, char* map, int* nexp, int* invn, double* inveps, int* apmn, double* apmrho, double* w, double* dw, double* d2w, tinker_fchar_len_t map_cap);
inline void tinker_f_relstgcpl(double* lmda, int* k2, int* k1, tinker_fchars map, int* nexp, int* invn, double* inveps, int* apmn, double* apmrho, double* w, double* dw, double* d2w) {
    return relstgcpl_(lmda, k2, k1, map.string, nexp, invn, inveps, apmn, apmrho, w, dw, d2w, map.capacity);
}
void relstgside_(double* lmda, double* s, double* ds);
#define tinker_f_relstgside relstgside_
void relstgloc_(double* lmda, double* s, double* ds);
#define tinker_f_relstgloc relstgloc_
void relstgpos_(int* k, double* lmda, double* s, double* ds);
#define tinker_f_relstgpos relstgpos_
void relstgtab_(char* name, tinker_fchar_len_t name_cap);
inline void tinker_f_relstgtab(tinker_fchars name) {
    return relstgtab_(name.string, name.capacity);
}
void lmdapwr_(double* x, double* a, int* do2, double* f, double* df, double* d2f);
#define tinker_f_lmdapwr lmdapwr_
void lmdaprd_(double* x, double* c, double* a, double* b, double* f);
#define tinker_f_lmdaprd lmdaprd_
void relneed_(double* w, double* dw, double* d2w, double* chain, double* d2chain, int* need0, int* need1);
#define tinker_f_relneed relneed_
void quintaper_(double* x, double* cut, double* off, double* taper, double* dtaper, double* d2taper);
#define tinker_f_quintaper quintaper_
void sublmdainvpower_(double* x, int* n, double* eps, double* lmda, double* dlmda, double* d2lmda);
#define tinker_f_sublmdainvpower sublmdainvpower_
void sublmdaapm_(double* x, int* n, double* rho, double* lmda, double* dlmda, double* d2lmda);
#define tinker_f_sublmdaapm sublmdaapm_
void lmdachain_();
#define tinker_f_lmdachain lmdachain_
void dlchain_(double* dl, double* d2l, double* de, double* d2e, double* df, double* dvir);
#define tinker_f_dlchain dlchain_
void avgstd_(double* list, int* begin, int* count, double* avg, double* std);
#define tinker_f_avgstd avgstd_
int depcriteria_(double* avg, double* std);
#define tinker_f_depcriteria depcriteria_
void rdbiashead_(int* ihis, char* histfile, char* title, tinker_fchar_len_t histfile_cap, tinker_fchar_len_t title_cap);
inline void tinker_f_rdbiashead(int* ihis, tinker_fchars histfile, tinker_fchars title) {
    return rdbiashead_(ihis, histfile.string, title.string, histfile.capacity, title.capacity);
}
void chkbiasset_(char* routine, char* setting, double* vkey, double* vfile, char* histfile, tinker_fchar_len_t routine_cap, tinker_fchar_len_t setting_cap, tinker_fchar_len_t histfile_cap);
inline void tinker_f_chkbiasset(tinker_fchars routine, tinker_fchars setting, double* vkey, double* vfile, tinker_fchars histfile) {
    return chkbiasset_(routine.string, setting.string, vkey, vfile, histfile.string, routine.capacity, setting.capacity, histfile.capacity);
}
void fmtbiashead_(char* title, char* label, int* nrec, char* record, tinker_fchar_len_t title_cap, tinker_fchar_len_t label_cap, tinker_fchar_len_t record_cap);
inline void tinker_f_fmtbiashead(tinker_fchars title, tinker_fchars label, int* nrec, tinker_fchars record) {
    return fmtbiashead_(title.string, label.string, nrec, record.string, title.capacity, label.capacity, record.capacity);
}
void prtbiashead_(int* ihis, char* title, char* label, tinker_fchar_len_t title_cap, tinker_fchar_len_t label_cap);
inline void tinker_f_prtbiashead(int* ihis, tinker_fchars title, tinker_fchars label) {
    return prtbiashead_(ihis, title.string, label.string, title.capacity, label.capacity);
}
void updbiashead_(int* ihis, char* title, char* label, tinker_fchar_len_t title_cap, tinker_fchar_len_t label_cap);
inline void tinker_f_updbiashead(int* ihis, tinker_fchars title, tinker_fchars label) {
    return updbiashead_(ihis, title.string, label.string, title.capacity, label.capacity);
}
int lmdabin_(double* lambda);
#define tinker_f_lmdabin lmdabin_
void rdrow_(char* record, int* nfield, int* iend, char* form, int* ni, int* nr, int* ival, double* rval, int* ok, tinker_fchar_len_t record_cap, tinker_fchar_len_t form_cap);
inline void tinker_f_rdrow(tinker_fchars record, int* nfield, int* iend, tinker_fchars form, int* ni, int* nr, int* ival, double* rval, int* ok) {
    return rdrow_(record.string, nfield, iend, form.string, ni, nr, ival, rval, ok, record.capacity, form.capacity);
}
void setlmdaphase_();
#define tinker_f_setlmdaphase setlmdaphase_
void elmdadyn_();
#define tinker_f_elmdadyn elmdadyn_
void lmdalangevin_();
#define tinker_f_lmdalangevin lmdalangevin_
double lmdatemp_();
#define tinker_f_lmdatemp lmdatemp_
void lmdalangstep_(double* gauss);
#define tinker_f_lmdalangstep lmdalangstep_
void elmdabias_(double* vbias, double* slope);
#define tinker_f_elmdabias elmdabias_
void lmdamonte_(double* epot);
#define tinker_f_lmdamonte lmdamonte_
int lmdanbin_(int* n);
#define tinker_f_lmdanbin lmdanbin_
void lmdathkey_();
#define tinker_f_lmdathkey lmdathkey_
void lmdathetamap_(double* theta, double* lmda, double* dldth);
#define tinker_f_lmdathetamap lmdathetamap_
void lmdathetainv_(double* lmda, double* theta);
#define tinker_f_lmdathetainv lmdathetainv_
double lmdathjac_(double* lmda, double* sig, double* cut);
#define tinker_f_lmdathjac lmdathjac_
void efreelmda_(double* lmda, double* eflmda, double* dfdl);
#define tinker_f_efreelmda efreelmda_
void efreeprof_(double* lmda, double* fprof, double* eflmda, double* dfdl);
#define tinker_f_efreeprof efreeprof_
double efreetot_();
#define tinker_f_efreetot efreetot_
int lmdabkeep_();
#define tinker_f_lmdabkeep lmdabkeep_
void efreebias_(double* lmda, double* eflmda, double* dfdl);
#define tinker_f_efreebias efreebias_
void efreefill_(double* lmda, double* fprof, double* fwt, double* eflmda, double* dfdl);
#define tinker_f_efreefill efreefill_
int lmdasampled_(int* ilmda);
#define tinker_f_lmdasampled lmdasampled_
void lmdafill_(int* nbin, double* fsamp, int* sampled, int* nreach, double* fbias);
#define tinker_f_lmdafill lmdafill_
void addlmdabias_(int* ihist);
#define tinker_f_addlmdabias addlmdabias_
void growlmdabias_(int* nsize);
#define tinker_f_growlmdabias growlmdabias_
void sublmdabias_(int* ihist);
#define tinker_f_sublmdabias sublmdabias_
void lmdabintot_(int* ilmda);
#define tinker_f_lmdabintot lmdabintot_
void addbinsample_(int* ilmda, double* f, double* g, int* weighted, double* fsum, double* fwt, double* gmax, double* fmean);
#define tinker_f_addbinsample addbinsample_
void addaggr_(double* s, double* w, double* g, double* f, double* gi, int* weighted);
#define tinker_f_addaggr addaggr_
void combaggr_(double* s1, double* w1, double* g1, double* s2, double* w2, double* g2, int* weighted, double* s, double* w, double* g);
#define tinker_f_combaggr combaggr_
void lmdadropupd_(int* full);
#define tinker_f_lmdadropupd lmdadropupd_
void clearlmdabias_();
#define tinker_f_clearlmdabias clearlmdabias_
void setlmdasched_(int* nwin, int* nwinset);
#define tinker_f_setlmdasched setlmdasched_
void initlmdawin_(int* nstep);
#define tinker_f_initlmdawin initlmdawin_
void lmdawinsize_(int* iwin, int* nlen, int* neq);
#define tinker_f_lmdawinsize lmdawinsize_
void lmdawinphase_(int* istep, int* iprod);
#define tinker_f_lmdawinphase lmdawinphase_
void lmdawindyn_(int* istep, double* epot);
#define tinker_f_lmdawindyn lmdawindyn_
void nextlmdawin_();
#define tinker_f_nextlmdawin nextlmdawin_
void lmdawinstep_(int* istep);
#define tinker_f_lmdawinstep lmdawinstep_

// dpyramid.f
void pyrgeom_(int* i, double* a, double* u, int* mode, double* dadr, double* dudr);
#define tinker_f_pyrgeom pyrgeom_
void pyrunit_(int* i, double* e, double* dl);
#define tinker_f_pyrunit pyrunit_
void pyrchk_();
#define tinker_f_pyrchk pyrchk_
void pyrqval_(char* meas, double* e, double* q, double* g, int* dog, double* dst, tinker_fchar_len_t meas_cap);
inline void tinker_f_pyrqval(tinker_fchars meas, double* e, double* q, double* g, int* dog, double* dst) {
    return pyrqval_(meas.string, e, q, g, dog, dst, meas.capacity);
}
void pyrsite_(int* i, double* a, double* u, double* inpole, double* sc, double* outpole, double* dmpole);
#define tinker_f_pyrsite pyrsite_
void pyrtorq_(int* i, double* trq, double* frcx, double* frcy, double* frcz, double* de);
#define tinker_f_pyrtorq pyrtorq_
void dpyradd_(double* dedu, double* de, double* vir);
#define tinker_f_dpyradd dpyradd_
void dpyraddl_(double* dedu, double* de, double* vir);
#define tinker_f_dpyraddl dpyraddl_
void dpyrsum_(double* dedu, double* de, double* vir, int* dosave);
#define tinker_f_dpyrsum dpyrsum_
double pyrdot_(double* phi, double* dm);
#define tinker_f_pyrdot pyrdot_
double pyrpe_(double* xr, double* yr, double* zr, double* pm, double* pk, double* ck, double* vk, double* rr3c, double* rr5c, double* rr3, double* rr5, double* rr7, double* rr9);
#define tinker_f_pyrpe pyrpe_
void pyrpair_(int* i, int* k, double* xr, double* yr, double* zr, double* fs, double* pmi, double* pmk, double* dm, double* ci, double* ck, double* vi, double* vk, double* rr3i, double* rr5i, double* rr3k, double* rr5k, double* rr3, double* rr5, double* rr7, double* rr9, double* dedu);
#define tinker_f_pyrpair pyrpair_
void dpyrfld_(double* ufld, double* dufld, double* de, double* vir);
#define tinker_f_dpyrfld dpyrfld_
void dpyrphi_(double* phi, double* dm, double* de, double* vir);
#define tinker_f_dpyrphi dpyrphi_
void pyrpe2_(int* i, int* k, double* xr, double* yr, double* zr, double* pmi, double* pmk, double* dm, double* ci, double* ck, double* vi, double* vk, double* rr3i, double* rr5i, double* rr3k, double* rr5k, double* rr3, double* rr5, double* rr7, double* rr9, double* pei, double* pek);
#define tinker_f_pyrpe2 pyrpe2_
void dpyradd4_(double* dedu, double* dldedu, double* esc, double* desc, double* de, double* vir, double* gdl, double* vdl);
#define tinker_f_dpyradd4 dpyradd4_
void pyrdtsnap_(int* k);
#define tinker_f_pyrdtsnap pyrdtsnap_
void pyrdtmix_(double* weight);
#define tinker_f_pyrdtmix pyrdtmix_

// eabf.f
void eabfbias_();
#define tinker_f_eabfbias eabfbias_
void abfdeposit_();
#define tinker_f_abfdeposit abfdeposit_
void addabfhist_(int* ihist);
#define tinker_f_addabfhist addabfhist_
void buildabfkernel_();
#define tinker_f_buildabfkernel buildabfkernel_
void resizeabfhist_();
#define tinker_f_resizeabfhist resizeabfhist_
void initabffile_();
#define tinker_f_initabffile initabffile_
void saveabf_();
#define tinker_f_saveabf saveabf_
void rdabf_();
#define tinker_f_rdabf rdabf_
void rdabfhist_(int* ihis, char* abffile, tinker_fchar_len_t abffile_cap);
inline void tinker_f_rdabfhist(int* ihis, tinker_fchars abffile) {
    return rdabfhist_(ihis, abffile.string, abffile.capacity);
}
void prtabf_(int* ihis);
#define tinker_f_prtabf prtabf_
void prtabfhist_(int* ihis, int* ifirst, int* ilast);
#define tinker_f_prtabfhist prtabfhist_

// eangang.f
void eangang_();
#define tinker_f_eangang eangang_

// eangang1.f
void eangang1_();
#define tinker_f_eangang1 eangang1_

// eangang2.f
void eangang2_(int* i);
#define tinker_f_eangang2 eangang2_
void eangang2a_(int* i, double* de);
#define tinker_f_eangang2a eangang2a_

// eangang3.f
void eangang3_();
#define tinker_f_eangang3 eangang3_

// eangle.f
void eangle_();
#define tinker_f_eangle eangle_

// eangle1.f
void eangle1_();
#define tinker_f_eangle1 eangle1_

// eangle2.f
void eangle2_(int* i);
#define tinker_f_eangle2 eangle2_
void eangle2a_(int* iatom);
#define tinker_f_eangle2a eangle2a_
void eangle2b_(int* i, double* de);
#define tinker_f_eangle2b eangle2b_

// eangle3.f
void eangle3_();
#define tinker_f_eangle3 eangle3_

// eangtor.f
void eangtor_();
#define tinker_f_eangtor eangtor_

// eangtor1.f
void eangtor1_();
#define tinker_f_eangtor1 eangtor1_

// eangtor2.f
void eangtor2_(int* i);
#define tinker_f_eangtor2 eangtor2_

// eangtor3.f
void eangtor3_();
#define tinker_f_eangtor3 eangtor3_

// ebond.f
void ebond_();
#define tinker_f_ebond ebond_

// ebond1.f
void ebond1_();
#define tinker_f_ebond1 ebond1_

// ebond2.f
void ebond2_(int* i);
#define tinker_f_ebond2 ebond2_

// ebond3.f
void ebond3_();
#define tinker_f_ebond3 ebond3_

// ebuck.f
void ebuck_();
#define tinker_f_ebuck ebuck_
void ebuck0a_();
#define tinker_f_ebuck0a ebuck0a_
void ebuck0b_();
#define tinker_f_ebuck0b ebuck0b_
void ebuck0c_();
#define tinker_f_ebuck0c ebuck0c_
void ebuck0d_();
#define tinker_f_ebuck0d ebuck0d_

// ebuck1.f
void ebuck1_();
#define tinker_f_ebuck1 ebuck1_
void ebuck1a_();
#define tinker_f_ebuck1a ebuck1a_
void ebuck1b_();
#define tinker_f_ebuck1b ebuck1b_
void ebuck1c_();
#define tinker_f_ebuck1c ebuck1c_
void ebuck1d_();
#define tinker_f_ebuck1d ebuck1d_

// ebuck2.f
void ebuck2_(int* i);
#define tinker_f_ebuck2 ebuck2_
void ebuck2a_(int* iatom);
#define tinker_f_ebuck2a ebuck2a_
void ebuck2b_(int* i);
#define tinker_f_ebuck2b ebuck2b_

// ebuck3.f
void ebuck3_();
#define tinker_f_ebuck3 ebuck3_
void ebuck3a_();
#define tinker_f_ebuck3a ebuck3a_
void ebuck3b_();
#define tinker_f_ebuck3b ebuck3b_
void ebuck3c_();
#define tinker_f_ebuck3c ebuck3c_
void ebuck3d_();
#define tinker_f_ebuck3d ebuck3d_

// echarge.f
void echarge_();
#define tinker_f_echarge echarge_
void echarge0a_();
#define tinker_f_echarge0a echarge0a_
void echarge0b_();
#define tinker_f_echarge0b echarge0b_
void echarge0c_();
#define tinker_f_echarge0c echarge0c_
void echarge0d_();
#define tinker_f_echarge0d echarge0d_
void echarge0e_();
#define tinker_f_echarge0e echarge0e_
void echarge0f_();
#define tinker_f_echarge0f echarge0f_
void echarge0g_();
#define tinker_f_echarge0g echarge0g_
void ecrecip_();
#define tinker_f_ecrecip ecrecip_

// echarge1.f
void echarge1_();
#define tinker_f_echarge1 echarge1_
void echarge1a_();
#define tinker_f_echarge1a echarge1a_
void echarge1b_();
#define tinker_f_echarge1b echarge1b_
void echarge1c_();
#define tinker_f_echarge1c echarge1c_
void echarge1d_();
#define tinker_f_echarge1d echarge1d_
void echarge1e_();
#define tinker_f_echarge1e echarge1e_
void echarge1f_();
#define tinker_f_echarge1f echarge1f_
void echarge1g_();
#define tinker_f_echarge1g echarge1g_
void ecself1_(int* dodl, int* dod2, double* dq);
#define tinker_f_ecself1 ecself1_
void ecrecip1_(int* dodl, int* dod2, double* dq);
#define tinker_f_ecrecip1 ecrecip1_

// echarge2.f
void echarge2_(int* i);
#define tinker_f_echarge2 echarge2_
void echarge2a_(int* i);
#define tinker_f_echarge2a echarge2a_
void echarge2b_(int* i);
#define tinker_f_echarge2b echarge2b_
void echarge2c_(int* i);
#define tinker_f_echarge2c echarge2c_
void echarge2r_();
#define tinker_f_echarge2r echarge2r_
void echarge2d_(int* i);
#define tinker_f_echarge2d echarge2d_
void echarge2e_(int* i);
#define tinker_f_echarge2e echarge2e_
void echarge2f_(int* i);
#define tinker_f_echarge2f echarge2f_

// echarge3.f
void echarge3_();
#define tinker_f_echarge3 echarge3_
void echarge3a_();
#define tinker_f_echarge3a echarge3a_
void echarge3b_();
#define tinker_f_echarge3b echarge3b_
void echarge3c_();
#define tinker_f_echarge3c echarge3c_
void echarge3d_();
#define tinker_f_echarge3d echarge3d_
void echarge3e_();
#define tinker_f_echarge3e echarge3e_
void echarge3f_();
#define tinker_f_echarge3f echarge3f_
void echarge3g_();
#define tinker_f_echarge3g echarge3g_
void ecrecip3_();
#define tinker_f_ecrecip3 ecrecip3_

// echgdpl.f
void echgdpl_();
#define tinker_f_echgdpl echgdpl_

// echgdpl1.f
void echgdpl1_();
#define tinker_f_echgdpl1 echgdpl1_

// echgdpl2.f
void echgdpl2_(int* i);
#define tinker_f_echgdpl2 echgdpl2_

// echgdpl3.f
void echgdpl3_();
#define tinker_f_echgdpl3 echgdpl3_

// echgtrn.f
void echgtrn_();
#define tinker_f_echgtrn echgtrn_
void echgtrn0a_();
#define tinker_f_echgtrn0a echgtrn0a_
void echgtrn0b_();
#define tinker_f_echgtrn0b echgtrn0b_
void echgtrn0c_();
#define tinker_f_echgtrn0c echgtrn0c_

// echgtrn1.f
void echgtrn1_();
#define tinker_f_echgtrn1 echgtrn1_
void echgtrn1a_();
#define tinker_f_echgtrn1a echgtrn1a_
void echgtrn1b_();
#define tinker_f_echgtrn1b echgtrn1b_

// echgtrn2.f
void echgtrn2_(int* iatom);
#define tinker_f_echgtrn2 echgtrn2_

// echgtrn3.f
void echgtrn3_();
#define tinker_f_echgtrn3 echgtrn3_
void echgtrn3a_();
#define tinker_f_echgtrn3a echgtrn3a_
void echgtrn3b_();
#define tinker_f_echgtrn3b echgtrn3b_
void echgtrn3c_();
#define tinker_f_echgtrn3c echgtrn3c_

// edipole.f
void edipole_();
#define tinker_f_edipole edipole_

// edipole1.f
void edipole1_();
#define tinker_f_edipole1 edipole1_

// edipole2.f
void edipole2_(int* i);
#define tinker_f_edipole2 edipole2_

// edipole3.f
void edipole3_();
#define tinker_f_edipole3 edipole3_

// edisp.f
void edisp_();
#define tinker_f_edisp edisp_
void edisp0a_();
#define tinker_f_edisp0a edisp0a_
void edisp0b_();
#define tinker_f_edisp0b edisp0b_
void edisp0c_();
#define tinker_f_edisp0c edisp0c_
void edreal0c_();
#define tinker_f_edreal0c edreal0c_
void edisp0d_();
#define tinker_f_edisp0d edisp0d_
void edreal0d_();
#define tinker_f_edreal0d edreal0d_
void edrecip_();
#define tinker_f_edrecip edrecip_
void dspslot_(int* dodl, int* dod2, int* nslot, int* gslot, double* ws, double* dws, double* d2ws, double* cpr, double* dcpr, double* d2cpr);
#define tinker_f_dspslot dspslot_
void dspsf_(int* nslot, double* za, double* ya, double* zb, double* sr, double* si);
#define tinker_f_dspsf dspsf_
double dspstruc_(int* nslot, double* w, double* sr, double* si);
#define tinker_f_dspstruc dspstruc_
void dspself_(int* deriv, int* part);
#define tinker_f_dspself dspself_

// edisp1.f
void edisp1_();
#define tinker_f_edisp1 edisp1_
void edisp1a_();
#define tinker_f_edisp1a edisp1a_
void edisp1b_();
#define tinker_f_edisp1b edisp1b_
void edisp1c_();
#define tinker_f_edisp1c edisp1c_
void edreal1c_();
#define tinker_f_edreal1c edreal1c_
void edisp1d_();
#define tinker_f_edisp1d edisp1d_
void edreal1d_();
#define tinker_f_edreal1d edreal1d_
void edrecip1_();
#define tinker_f_edrecip1 edrecip1_

// edisp2.f
void edisp2_(int* iatom);
#define tinker_f_edisp2 edisp2_

// edisp3.f
void edisp3_();
#define tinker_f_edisp3 edisp3_
void edisp3a_();
#define tinker_f_edisp3a edisp3a_
void edisp3b_();
#define tinker_f_edisp3b edisp3b_
void edisp3c_();
#define tinker_f_edisp3c edisp3c_
void edreal3c_();
#define tinker_f_edreal3c edreal3c_
void edisp3d_();
#define tinker_f_edisp3d edisp3d_
void edreal3d_();
#define tinker_f_edreal3d edreal3d_

// edspsc.f
void dspsc_(double* dlsc, double* dlsq);
#define tinker_f_dspsc dspsc_
void dspsc4_(double* dlsc, double* dlsq, double* dlsc1, double* dlsq1, double* dlsc2, double* dlsq2);
#define tinker_f_dspsc4 dspsc4_
void edspsc_(double* r, int* ig, double* dlsc, double* dlsq, double* soft, double* dsoft);
#define tinker_f_edspsc edspsc_
void edspsc4_(double* r, int* ig, double* dlsc, double* dlsq, double* dlsc1, double* dlsq1, double* dlsc2, double* dlsq2, double* soft, double* dsoft, double* dsdl, double* d2sdl2, double* d2sdldr);
#define tinker_f_edspsc4 edspsc4_
void dhalwt_(double* r, double* w, double* dw);
#define tinker_f_dhalwt dhalwt_

// efep.f
void efeptrial_(int* ntrial, double* ltrial, double* etrial, double* enative);
#define tinker_f_efeptrial efeptrial_
void initfepdyn_(int* nstep);
#define tinker_f_initfepdyn initfepdyn_
void prtfephead_();
#define tinker_f_prtfephead prtfephead_
void efepdyn_(int* istep);
#define tinker_f_efepdyn efepdyn_
void savefep_();
#define tinker_f_savefep savefep_

// egauss.f
void egauss_();
#define tinker_f_egauss egauss_
void egauss0a_();
#define tinker_f_egauss0a egauss0a_
void egauss0b_();
#define tinker_f_egauss0b egauss0b_
void egauss0c_();
#define tinker_f_egauss0c egauss0c_
void egauss0d_();
#define tinker_f_egauss0d egauss0d_

// egauss1.f
void egauss1_();
#define tinker_f_egauss1 egauss1_
void egauss1a_();
#define tinker_f_egauss1a egauss1a_
void egauss1b_();
#define tinker_f_egauss1b egauss1b_
void egauss1c_();
#define tinker_f_egauss1c egauss1c_
void egauss1d_();
#define tinker_f_egauss1d egauss1d_

// egauss2.f
void egauss2_(int* i);
#define tinker_f_egauss2 egauss2_
void egauss2a_(int* iatom);
#define tinker_f_egauss2a egauss2a_
void egauss2b_(int* iatom);
#define tinker_f_egauss2b egauss2b_

// egauss3.f
void egauss3_();
#define tinker_f_egauss3 egauss3_
void egauss3a_();
#define tinker_f_egauss3a egauss3a_
void egauss3b_();
#define tinker_f_egauss3b egauss3b_
void egauss3c_();
#define tinker_f_egauss3c egauss3c_
void egauss3d_();
#define tinker_f_egauss3d egauss3d_

// egeom.f
void egeom_();
#define tinker_f_egeom egeom_
void grpmolc_(int* m, double* xm, double* ym, double* zm);
#define tinker_f_grpmolc grpmolc_
void grpcent_(int* ig, double* xc, double* yc, double* zc);
#define tinker_f_grpcent grpcent_
void grpvec_(int* ia, int* ib, double* xr, double* yr, double* zr, int* intermol);
#define tinker_f_grpvec grpvec_
void grpchk_();
#define tinker_f_grpchk grpchk_
void fixvec_(int* ia, int* ib, double* xr, double* yr, double* zr);
#define tinker_f_fixvec fixvec_
double fixval_(int* ia, int* ib, int* ic, int* id);
#define tinker_f_fixval fixval_

// egeom1.f
void egeom1_();
#define tinker_f_egeom1 egeom1_

// egeom2.f
void egeom2_(int* i);
#define tinker_f_egeom2 egeom2_

// egeom3.f
void egeom3_();
#define tinker_f_egeom3 egeom3_

// ehal.f
void ehal_();
#define tinker_f_ehal ehal_
void ehal0a_();
#define tinker_f_ehal0a ehal0a_
void ehal0b_();
#define tinker_f_ehal0b ehal0b_
void ehal0c_();
#define tinker_f_ehal0c ehal0c_

// ehal1.f
void ehal1_();
#define tinker_f_ehal1 ehal1_
void ehal1a_();
#define tinker_f_ehal1a ehal1a_
void ehal1b_();
#define tinker_f_ehal1b ehal1b_
void ehal1c_();
#define tinker_f_ehal1c ehal1c_

// ehal2.f
void ehal2_(int* iatom);
#define tinker_f_ehal2 ehal2_

// ehal3.f
void ehal3_();
#define tinker_f_ehal3 ehal3_
void ehal3a_();
#define tinker_f_ehal3a ehal3a_
void ehal3b_();
#define tinker_f_ehal3b ehal3b_
void ehal3c_();
#define tinker_f_ehal3c ehal3c_

// ehalsc.f
void ehalsc_(double* rik, double* rv, double* eps, int* ig, double* lsc, double* shf, double* e, double* de);
#define tinker_f_ehalsc ehalsc_
void ehalsc4_(double* rik, double* rv, double* eps, int* ig, double* lsc, double* shf, double* a1, double* b1, double* a2, double* b2, double* c2, double* e, double* de, double* dlambda, double* dlambda2, double* dlde);
#define tinker_f_ehalsc4 ehalsc4_

// eimprop.f
void eimprop_();
#define tinker_f_eimprop eimprop_

// eimprop1.f
void eimprop1_();
#define tinker_f_eimprop1 eimprop1_

// eimprop2.f
void eimprop2_(int* i);
#define tinker_f_eimprop2 eimprop2_

// eimprop3.f
void eimprop3_();
#define tinker_f_eimprop3 eimprop3_

// eimptor.f
void eimptor_();
#define tinker_f_eimptor eimptor_

// eimptor1.f
void eimptor1_();
#define tinker_f_eimptor1 eimptor1_

// eimptor2.f
void eimptor2_(int* i);
#define tinker_f_eimptor2 eimptor2_

// eimptor3.f
void eimptor3_();
#define tinker_f_eimptor3 eimptor3_

// elj.f
void elj_();
#define tinker_f_elj elj_
void elj0a_();
#define tinker_f_elj0a elj0a_
void elj0b_();
#define tinker_f_elj0b elj0b_
void elj0c_();
#define tinker_f_elj0c elj0c_
void elj0d_();
#define tinker_f_elj0d elj0d_
void elj0e_();
#define tinker_f_elj0e elj0e_

// elj1.f
void elj1_();
#define tinker_f_elj1 elj1_
void elj1a_();
#define tinker_f_elj1a elj1a_
void elj1b_();
#define tinker_f_elj1b elj1b_
void elj1c_();
#define tinker_f_elj1c elj1c_
void elj1d_();
#define tinker_f_elj1d elj1d_
void elj1e_();
#define tinker_f_elj1e elj1e_

// elj2.f
void elj2_(int* i);
#define tinker_f_elj2 elj2_
void elj2a_(int* iatom);
#define tinker_f_elj2a elj2a_
void elj2b_(int* i);
#define tinker_f_elj2b elj2b_
void elj2c_(int* iatom);
#define tinker_f_elj2c elj2c_

// elj3.f
void elj3_();
#define tinker_f_elj3 elj3_
void elj3a_();
#define tinker_f_elj3a elj3a_
void elj3b_();
#define tinker_f_elj3b elj3b_
void elj3c_();
#define tinker_f_elj3c elj3c_
void elj3d_();
#define tinker_f_elj3d elj3d_
void elj3e_();
#define tinker_f_elj3e elj3e_

// eljsc.f
void eljsc_(double* rik, double* rik2, double* rv, double* eps, int* ig, double* lsc, double* shf, int* dograd, double* e, double* de);
#define tinker_f_eljsc eljsc_
void eljsc4_(double* rik, double* rik2, double* rv, double* eps, int* ig, double* lsc, double* shf, double* a1, double* b1, double* a2, double* b2, double* c2, double* e, double* de, double* dlambda, double* dlambda2, double* dlde);
#define tinker_f_eljsc4 eljsc4_

// embed.f
void embed_();
#define tinker_f_embed embed_
void kchiral_();
#define tinker_f_kchiral kchiral_
void triangle_();
#define tinker_f_triangle triangle_
void geodesic_();
#define tinker_f_geodesic geodesic_
void minpath_(int* root, double* upper, double* lower, int* start, int* stop, int* list);
#define tinker_f_minpath minpath_
void trifix_(int* p, int* q);
#define tinker_f_trifix trifix_
void grafic_(int* n, double* a, char* title, tinker_fchar_len_t title_cap);
inline void tinker_f_grafic(int* n, double* a, tinker_fchars title) {
    return grafic_(n, a, title.string, title.capacity);
}
void dstmat_(double* dmx);
#define tinker_f_dstmat dstmat_
void metric_(double* gmx, int* nneg);
#define tinker_f_metric metric_
void eigen_(double* evl, double* evc, double* gmx, int* valid);
#define tinker_f_eigen eigen_
void coords_(double* evl, double* evc);
#define tinker_f_coords coords_
void chksize_();
#define tinker_f_chksize chksize_
void majorize_(double* dmx);
#define tinker_f_majorize majorize_
void refine_(char* mode, double* fctval, double* grdmin, tinker_fchar_len_t mode_cap);
inline void tinker_f_refine(tinker_fchars mode, double* fctval, double* grdmin) {
    return refine_(mode.string, fctval, grdmin, mode.capacity);
}
void explore_(char* mode, int* nstep, double* dt, double* mass, double* temp_start, double* temp_stop, double* v, double* a, tinker_fchar_len_t mode_cap);
inline void tinker_f_explore(tinker_fchars mode, int* nstep, double* dt, double* mass, double* temp_start, double* temp_stop, double* v, double* a) {
    return explore_(mode.string, nstep, dt, mass, temp_start, temp_stop, v, a, mode.capacity);
}
void fracdist_(char* title, tinker_fchar_len_t title_cap);
inline void tinker_f_fracdist(tinker_fchars title) {
    return fracdist_(title.string, title.capacity);
}
void rmserror_(char* title, tinker_fchar_len_t title_cap);
inline void tinker_f_rmserror(tinker_fchars title) {
    return rmserror_(title.string, title.capacity);
}
void dmdump_(double* dmd);
#define tinker_f_dmdump dmdump_
double initerr_(double* xx, double* g);
#define tinker_f_initerr initerr_
double miderr_(double* xx, double* g);
#define tinker_f_miderr miderr_
double toterr_(double* xx, double* g);
#define tinker_f_toterr toterr_
double bnderr_(double* derivs);
#define tinker_f_bnderr bnderr_
double vdwerr_(double* derivs);
#define tinker_f_vdwerr vdwerr_
double locerr_(double* derivs);
#define tinker_f_locerr locerr_
double chirer_(double* derivs);
#define tinker_f_chirer chirer_
double torser_(double* derivs);
#define tinker_f_torser torser_

// emetal.f
void emetal_();
#define tinker_f_emetal emetal_

// emetal1.f
void emetal1_();
#define tinker_f_emetal1 emetal1_

// emetal2.f
void emetal2_(int* i);
#define tinker_f_emetal2 emetal2_

// emetal3.f
void emetal3_();
#define tinker_f_emetal3 emetal3_

// emm3hb.f
void emm3hb_();
#define tinker_f_emm3hb emm3hb_
void emm3hb0a_();
#define tinker_f_emm3hb0a emm3hb0a_
void emm3hb0b_();
#define tinker_f_emm3hb0b emm3hb0b_
void emm3hb0c_();
#define tinker_f_emm3hb0c emm3hb0c_

// emm3hb1.f
void emm3hb1_();
#define tinker_f_emm3hb1 emm3hb1_
void emm3hb1a_();
#define tinker_f_emm3hb1a emm3hb1a_
void emm3hb1b_();
#define tinker_f_emm3hb1b emm3hb1b_
void emm3hb1c_();
#define tinker_f_emm3hb1c emm3hb1c_

// emm3hb2.f
void emm3hb2_(int* iatom);
#define tinker_f_emm3hb2 emm3hb2_

// emm3hb3.f
void emm3hb3_();
#define tinker_f_emm3hb3 emm3hb3_
void emm3hb3a_();
#define tinker_f_emm3hb3a emm3hb3a_
void emm3hb3b_();
#define tinker_f_emm3hb3b emm3hb3b_
void emm3hb3c_();
#define tinker_f_emm3hb3c emm3hb3c_

// empole.f
void empole_();
#define tinker_f_empole empole_
void empole0a_();
#define tinker_f_empole0a empole0a_
void empole0b_();
#define tinker_f_empole0b empole0b_
void empole0c_();
#define tinker_f_empole0c empole0c_
void emreal0c_();
#define tinker_f_emreal0c emreal0c_
void empole0d_();
#define tinker_f_empole0d empole0d_
void emreal0d_();
#define tinker_f_emreal0d emreal0d_
void emrecip_();
#define tinker_f_emrecip emrecip_

// empole1.f
void empole1_();
#define tinker_f_empole1 empole1_
void empole1a_();
#define tinker_f_empole1a empole1a_
void empole1b_();
#define tinker_f_empole1b empole1b_
void empole1c_();
#define tinker_f_empole1c empole1c_
void emreal1c_();
#define tinker_f_emreal1c emreal1c_
void empole1d_();
#define tinker_f_empole1d empole1d_
void emreal1d_();
#define tinker_f_emreal1d emreal1d_
void emrecip1_();
#define tinker_f_emrecip1 emrecip1_

// empole2.f
void empole2_(int* i);
#define tinker_f_empole2 empole2_
void empole2a_(int* nlist, int* list);
#define tinker_f_empole2a empole2a_

// empole3.f
void empole3_();
#define tinker_f_empole3 empole3_
void empole3a_();
#define tinker_f_empole3a empole3a_
void empole3b_();
#define tinker_f_empole3b empole3b_
void empole3c_();
#define tinker_f_empole3c empole3c_
void emreal3c_();
#define tinker_f_emreal3c emreal3c_
void empole3d_();
#define tinker_f_empole3d empole3d_
void emreal3d_();
#define tinker_f_emreal3d emreal3d_
void emrecip3_();
#define tinker_f_emrecip3 emrecip3_

// empole4.f
void empole4_();
#define tinker_f_empole4 empole4_
void empole4a_();
#define tinker_f_empole4a empole4a_
void empole4b_();
#define tinker_f_empole4b empole4b_
void empole4c_();
#define tinker_f_empole4c empole4c_
void emreal4c_();
#define tinker_f_emreal4c emreal4c_
void empole4d_();
#define tinker_f_empole4d empole4d_
void emreal4d_();
#define tinker_f_emreal4d emreal4d_
void emrecip4_();
#define tinker_f_emrecip4 emrecip4_
void emflux4_(double* pot, double* dlpot);
#define tinker_f_emflux4 emflux4_

// energy.f
double energy_();
#define tinker_f_energy energy_

// eopbend.f
void eopbend_();
#define tinker_f_eopbend eopbend_

// eopbend1.f
void eopbend1_();
#define tinker_f_eopbend1 eopbend1_

// eopbend2.f
void eopbend2_(int* i);
#define tinker_f_eopbend2 eopbend2_
void eopbend2a_(int* i, double* de);
#define tinker_f_eopbend2a eopbend2a_

// eopbend3.f
void eopbend3_();
#define tinker_f_eopbend3 eopbend3_

// eopdist.f
void eopdist_();
#define tinker_f_eopdist eopdist_

// eopdist1.f
void eopdist1_();
#define tinker_f_eopdist1 eopdist1_

// eopdist2.f
void eopdist2_(int* i);
#define tinker_f_eopdist2 eopdist2_

// eopdist3.f
void eopdist3_();
#define tinker_f_eopdist3 eopdist3_

// eost.f
void eostbias_();
#define tinker_f_eostbias eostbias_
void eostvbias_(double* vbias);
#define tinker_f_eostvbias eostvbias_
void ostdeposit_();
#define tinker_f_ostdeposit ostdeposit_
void metadeposit_();
#define tinker_f_metadeposit metadeposit_
double ostvminimax_();
#define tinker_f_ostvminimax ostvminimax_
double metavminimax_();
#define tinker_f_metavminimax metavminimax_
double temperedheight_(double* vglobal, double* vlocal);
#define tinker_f_temperedheight temperedheight_
void emetabias_(double* lambda, double* vbias, double* dvdl);
#define tinker_f_emetabias emetabias_
void emetabiasinterpolate_(double* lambda, double* vbias, double* dvdl);
#define tinker_f_emetabiasinterpolate emetabiasinterpolate_
void addmetagrid_(int* ihist);
#define tinker_f_addmetagrid addmetagrid_
void buildmetaindex_();
#define tinker_f_buildmetaindex buildmetaindex_
double metadeltag_();
#define tinker_f_metadeltag metadeltag_
void resizemeta_();
#define tinker_f_resizemeta resizemeta_
void ensureflambda_(double* dudl);
#define tinker_f_ensureflambda ensureflambda_
void egkernel_(double* egbias, double* dgdl, double* dgdfl);
#define tinker_f_egkernel egkernel_
void egkernelpt_(double* lmda, double* dudl, int* maxhist, double* egbias, double* dgdl, double* dgdfl);
#define tinker_f_egkernelpt egkernelpt_
void egkernelinterpolate_(double* egbias, double* dgdl, double* dgdfl);
#define tinker_f_egkernelinterpolate egkernelinterpolate_
void egkernelinterppt_(double* lmda, double* dudl, double* egbias, double* dgdl, double* dgdfl);
#define tinker_f_egkernelinterppt egkernelinterppt_
int flambdabin_(double* dudl);
#define tinker_f_flambdabin flambdabin_
void resizeosthist_();
#define tinker_f_resizeosthist resizeosthist_
void buildostindex_();
#define tinker_f_buildostindex buildostindex_
void buildgkernel_();
#define tinker_f_buildgkernel buildgkernel_
void buildkernels_();
#define tinker_f_buildkernels buildkernels_
void addkernelhist_(int* ihist, int* dofkern);
#define tinker_f_addkernelhist addkernelhist_
void addkernelseq_(int* ihist, double* gwt, double* gfsum, double* gwsum, int* inrange);
#define tinker_f_addkernelseq addkernelseq_
void buildfkernel_();
#define tinker_f_buildfkernel buildfkernel_
double ostgdep_(int* ihist);
#define tinker_f_ostgdep ostgdep_
double ostlevel_(int* ihist, int* ilmda);
#define tinker_f_ostlevel ostlevel_
void addfsample_(int* ihist);
#define tinker_f_addfsample addfsample_
void addosthist_(int* ihist);
#define tinker_f_addosthist addosthist_
void ostmeanforce_();
#define tinker_f_ostmeanforce ostmeanforce_
void clearkernels_();
#define tinker_f_clearkernels clearkernels_
void allocostmean_();
#define tinker_f_allocostmean allocostmean_
void initostfile_();
#define tinker_f_initostfile initostfile_
void saveost_();
#define tinker_f_saveost saveost_
void rdost_();
#define tinker_f_rdost rdost_
void rdosthist_(int* ihis, char* ostfile, tinker_fchar_len_t ostfile_cap);
inline void tinker_f_rdosthist(int* ihis, tinker_fchars ostfile) {
    return rdosthist_(ihis, ostfile.string, ostfile.capacity);
}
void prtost_(int* ihis);
#define tinker_f_prtost prtost_
void prtosthead_(int* ihis);
#define tinker_f_prtosthead prtosthead_
void updosthead_(int* ihis);
#define tinker_f_updosthead updosthead_
void prtosthist_(int* ihis, int* ifirst, int* ilast);
#define tinker_f_prtosthist prtosthist_
void initmetafile_();
#define tinker_f_initmetafile initmetafile_
void rdmeta_();
#define tinker_f_rdmeta rdmeta_
void savemeta_();
#define tinker_f_savemeta savemeta_
void rdmetahist_(int* ihis, char* metafile, tinker_fchar_len_t metafile_cap);
inline void tinker_f_rdmetahist(int* ihis, tinker_fchars metafile) {
    return rdmetahist_(ihis, metafile.string, metafile.capacity);
}
void prtmeta_(int* ihis);
#define tinker_f_prtmeta prtmeta_
void prtmetahead_(int* ihis);
#define tinker_f_prtmetahead prtmetahead_
void updmetahead_(int* ihis);
#define tinker_f_updmetahead updmetahead_
void prtmetahist_(int* ihis, int* ifirst, int* ilast);
#define tinker_f_prtmetahist prtmetahist_
int nbincut_(double* cut, double* width);
#define tinker_f_nbincut nbincut_
void lmdaimgbin_(int* lcenter, int* lcount, int* nimg);
#define tinker_f_lmdaimgbin lmdaimgbin_
double lmdaimgsrc_(int* lcenter, int* img, double* lsrc);
#define tinker_f_lmdaimgsrc lmdaimgsrc_
void ij_to_k_(int* i, int* j, int* nrow, int* k);
#define tinker_f_ij_to_k ij_to_k_
void k_to_ij_(int* k, int* nrow, int* i, int* j);
#define tinker_f_k_to_ij k_to_ij_

// epitors.f
void epitors_();
#define tinker_f_epitors epitors_

// epitors1.f
void epitors1_();
#define tinker_f_epitors1 epitors1_

// epitors2.f
void epitors2_(int* i);
#define tinker_f_epitors2 epitors2_
void epitors2a_(int* i, double* de);
#define tinker_f_epitors2a epitors2a_

// epitors3.f
void epitors3_();
#define tinker_f_epitors3 epitors3_

// epolar.f
void epolar_();
#define tinker_f_epolar epolar_
void epolar0a_();
#define tinker_f_epolar0a epolar0a_
void epolar0b_();
#define tinker_f_epolar0b epolar0b_
void epolar0c_();
#define tinker_f_epolar0c epolar0c_
void epreal0c_();
#define tinker_f_epreal0c epreal0c_
void epolar0d_();
#define tinker_f_epolar0d epolar0d_
void epreal0d_();
#define tinker_f_epreal0d epreal0d_
void epolar0e_();
#define tinker_f_epolar0e epolar0e_
void eprecip_();
#define tinker_f_eprecip eprecip_
void epolar0f_();
#define tinker_f_epolar0f epolar0f_
void epolar0calc_();
#define tinker_f_epolar0calc epolar0calc_
void epolar0p_();
#define tinker_f_epolar0p epolar0p_

// epolar1.f
void epolar1_();
#define tinker_f_epolar1 epolar1_
void epolar1a_();
#define tinker_f_epolar1a epolar1a_
void epolar1b_();
#define tinker_f_epolar1b epolar1b_
void epolar1c_();
#define tinker_f_epolar1c epolar1c_
void epreal1c_();
#define tinker_f_epreal1c epreal1c_
void epolar1d_();
#define tinker_f_epolar1d epolar1d_
void epreal1d_();
#define tinker_f_epreal1d epreal1d_
void epolar1e_();
#define tinker_f_epolar1e epolar1e_
void eprecip1_();
#define tinker_f_eprecip1 eprecip1_
void epolar1f_();
#define tinker_f_epolar1f epolar1f_
void epolar1calc_();
#define tinker_f_epolar1calc epolar1calc_
void epolar1dt_(int* need0, int* need1, double* ep0, double* dep0, double* epvir0);
#define tinker_f_epolar1dt epolar1dt_
void epolar1p_();
#define tinker_f_epolar1p epolar1p_

// epolar2.f
void epolar2_(int* i);
#define tinker_f_epolar2 epolar2_
void epolar2a_(int* nlist, int* list, int* reinduce);
#define tinker_f_epolar2a epolar2a_

// epolar3.f
void epolar3_();
#define tinker_f_epolar3 epolar3_
void epolar3a_();
#define tinker_f_epolar3a epolar3a_
void epolar3b_();
#define tinker_f_epolar3b epolar3b_
void epolar3c_();
#define tinker_f_epolar3c epolar3c_
void epreal3c_();
#define tinker_f_epreal3c epreal3c_
void epolar3d_();
#define tinker_f_epolar3d epolar3d_
void epreal3d_();
#define tinker_f_epreal3d epreal3d_
void epolar3e_();
#define tinker_f_epolar3e epolar3e_
void eprecip3_();
#define tinker_f_eprecip3 eprecip3_
void epolar3f_();
#define tinker_f_epolar3f epolar3f_
void epolar3calc_();
#define tinker_f_epolar3calc epolar3calc_
void epolar3p_();
#define tinker_f_epolar3p epolar3p_

// epolar4.f
void epolar4_();
#define tinker_f_epolar4 epolar4_
void epolar4s_();
#define tinker_f_epolar4s epolar4s_
void epolar4f_();
#define tinker_f_epolar4f epolar4f_

// erepel.f
void erepel_();
#define tinker_f_erepel erepel_
void erepel0a_();
#define tinker_f_erepel0a erepel0a_
void erepel0b_();
#define tinker_f_erepel0b erepel0b_

// erepel1.f
void erepel1_();
#define tinker_f_erepel1 erepel1_
void erepel1a_();
#define tinker_f_erepel1a erepel1a_
void erepel1b_();
#define tinker_f_erepel1b erepel1b_

// erepel2.f
void erepel2_(int* i);
#define tinker_f_erepel2 erepel2_
void erepel2a_(int* nlist, int* list);
#define tinker_f_erepel2a erepel2a_

// erepel3.f
void erepel3_();
#define tinker_f_erepel3 erepel3_
void erepel3a_();
#define tinker_f_erepel3a erepel3a_
void erepel3b_();
#define tinker_f_erepel3b erepel3b_

// erepsc.f
void erepsc_(double* r, int* ig, double* rlsc, double* rshf, double* soft, double* dsoft);
#define tinker_f_erepsc erepsc_
void erepsc4_(double* r, int* ig, double* rlsc, double* rshf, double* a1, double* b1, double* a2, double* b2, double* c2, double* soft, double* dsoft, double* dsdl, double* d2sdl2, double* d2sdldr);
#define tinker_f_erepsc4 erepsc4_

// erf.f
double erf_(double* x);
#define tinker_f_erf erf_
double erfc_(double* x);
#define tinker_f_erfc erfc_
void erfcore_(double* arg, double* result, int* mode);
#define tinker_f_erfcore erfcore_
double erfinv_(double* x);
#define tinker_f_erfinv erfinv_

// erxnfld.f
void erxnfld_();
#define tinker_f_erxnfld erxnfld_
void erfik_(int* i, int* k, double* rpi, double* rpk, double* eik);
#define tinker_f_erfik erfik_
void rfindex_(int* n, int* m, int* ind_x, int* ind_y, int* ind_z, int* p_s, int* p_e);
#define tinker_f_rfindex rfindex_
void ijkpts_();
#define tinker_f_ijkpts ijkpts_
double d1d2_(int* n, double* x1, double* y1, double* z1, double* x2, double* y2, double* z2, double* d, double* r1sq, double* r2sq, int* i, int* j, int* k, int* s, int* t, int* u);
#define tinker_f_d1d2 d1d2_

// erxnfld1.f
void erxnfld1_();
#define tinker_f_erxnfld1 erxnfld1_

// erxnfld2.f
void erxnfld2_(int* i);
#define tinker_f_erxnfld2 erxnfld2_

// erxnfld3.f
void erxnfld3_();
#define tinker_f_erxnfld3 erxnfld3_

// esolv.f
void esolv_();
#define tinker_f_esolv esolv_
void egb0a_();
#define tinker_f_egb0a egb0a_
void egb0b_();
#define tinker_f_egb0b egb0b_
void egb0c_();
#define tinker_f_egb0c egb0c_
void egk_();
#define tinker_f_egk egk_
void egk0a_();
#define tinker_f_egk0a egk0a_
void epb_();
#define tinker_f_epb epb_
void ediff_();
#define tinker_f_ediff ediff_
void pbempole_();
#define tinker_f_pbempole pbempole_
void enp_(double* ecav, double* edisp);
#define tinker_f_enp enp_
void ewca_(double* edisp);
#define tinker_f_ewca ewca_
void ewcax_(double* edisp);
#define tinker_f_ewcax ewcax_
void ehpmf_(double* ehp);
#define tinker_f_ehpmf ehpmf_

// esolv1.f
void esolv1_();
#define tinker_f_esolv1 esolv1_
void egb1a_();
#define tinker_f_egb1a egb1a_
void egb1b_();
#define tinker_f_egb1b egb1b_
void egb1c_();
#define tinker_f_egb1c egb1c_
void egk1_();
#define tinker_f_egk1 egk1_
void egk1a_();
#define tinker_f_egk1a egk1a_
void epb1_();
#define tinker_f_epb1 epb1_
void epb1a_();
#define tinker_f_epb1a epb1a_
void ediff1a_();
#define tinker_f_ediff1a ediff1a_
void ediff1b_();
#define tinker_f_ediff1b ediff1b_
void enp1_(double* ecav, double* edisp);
#define tinker_f_enp1 enp1_
void ewca1_(double* edisp);
#define tinker_f_ewca1 ewca1_
void ehpmf1_(double* ehp);
#define tinker_f_ehpmf1 ehpmf1_

// esolv2.f
void esolv2_(int* i);
#define tinker_f_esolv2 esolv2_
void esolv2a_(int* i);
#define tinker_f_esolv2a esolv2a_
void esolv2b_(int* nlist, int* list, int* reborn, int* reinduce);
#define tinker_f_esolv2b esolv2b_
void egb2a_(int* i);
#define tinker_f_egb2a egb2a_
void egb2b_(int* i);
#define tinker_f_egb2b egb2b_

// esolv3.f
void esolv3_();
#define tinker_f_esolv3 esolv3_
void egb3a_();
#define tinker_f_egb3a egb3a_
void egb3b_();
#define tinker_f_egb3b egb3b_
void egb3c_();
#define tinker_f_egb3c egb3c_
void egk3_();
#define tinker_f_egk3 egk3_
void egk3a_();
#define tinker_f_egk3a egk3a_
void epb3_();
#define tinker_f_epb3 epb3_
void ediff3_();
#define tinker_f_ediff3 ediff3_
void enp3_(double* ecav, double* aecav, double* edisp, double* aedisp);
#define tinker_f_enp3 enp3_
void ewca3_(double* edisp, double* aedisp);
#define tinker_f_ewca3 ewca3_
void ewca3x_(double* edisp, double* aedisp);
#define tinker_f_ewca3x ewca3x_
void ehpmf3_(double* ehp, int* nehp, double* aehp);
#define tinker_f_ehpmf3 ehpmf3_

// estrbnd.f
void estrbnd_();
#define tinker_f_estrbnd estrbnd_

// estrbnd1.f
void estrbnd1_();
#define tinker_f_estrbnd1 estrbnd1_

// estrbnd2.f
void estrbnd2_(int* iatom);
#define tinker_f_estrbnd2 estrbnd2_

// estrbnd3.f
void estrbnd3_();
#define tinker_f_estrbnd3 estrbnd3_

// estrtor.f
void estrtor_();
#define tinker_f_estrtor estrtor_

// estrtor1.f
void estrtor1_();
#define tinker_f_estrtor1 estrtor1_

// estrtor2.f
void estrtor2_(int* i);
#define tinker_f_estrtor2 estrtor2_

// estrtor3.f
void estrtor3_();
#define tinker_f_estrtor3 estrtor3_

// etbias.f
void etbias_();
#define tinker_f_etbias etbias_

// etbias1.f
void etbias1_();
#define tinker_f_etbias1 etbias1_

// etbias3.f
void etbias3_();
#define tinker_f_etbias3 etbias3_

// ethrmint.f
void inittidyn_(int* nstep);
#define tinker_f_inittidyn inittidyn_
void settiblocks_();
#define tinker_f_settiblocks settiblocks_
void prttihead_();
#define tinker_f_prttihead prttihead_
void etidyn_(int* istep);
#define tinker_f_etidyn etidyn_
void saveti_();
#define tinker_f_saveti saveti_

// etors.f
void etors_();
#define tinker_f_etors etors_
void etors0a_();
#define tinker_f_etors0a etors0a_
void etors0b_();
#define tinker_f_etors0b etors0b_

// etors1.f
void etors1_();
#define tinker_f_etors1 etors1_
void etors1a_();
#define tinker_f_etors1a etors1a_
void etors1b_();
#define tinker_f_etors1b etors1b_

// etors2.f
void etors2_(int* i);
#define tinker_f_etors2 etors2_
void etors2a_(int* i);
#define tinker_f_etors2a etors2a_
void etors2b_(int* i);
#define tinker_f_etors2b etors2b_

// etors3.f
void etors3_();
#define tinker_f_etors3 etors3_
void etors3a_();
#define tinker_f_etors3a etors3a_
void etors3b_();
#define tinker_f_etors3b etors3b_

// etortor.f
void etortor_();
#define tinker_f_etortor etortor_
void chkttor_(int* ib, int* ic, int* id, double* sign, double* value1, double* value2);
#define tinker_f_chkttor chkttor_

// etortor1.f
void etortor1_();
#define tinker_f_etortor1 etortor1_

// etortor2.f
void etortor2_(int* i);
#define tinker_f_etortor2 etortor2_

// etortor3.f
void etortor3_();
#define tinker_f_etortor3 etortor3_

// eurey.f
void eurey_();
#define tinker_f_eurey eurey_

// eurey1.f
void eurey1_();
#define tinker_f_eurey1 eurey1_

// eurey2.f
void eurey2_(int* i);
#define tinker_f_eurey2 eurey2_

// eurey3.f
void eurey3_();
#define tinker_f_eurey3 eurey3_

// evcorr.f
void evcorr_(char* mode, double* elrc, tinker_fchar_len_t mode_cap);
inline void tinker_f_evcorr(tinker_fchars mode, double* elrc) {
    return evcorr_(mode.string, elrc, mode.capacity);
}
void evcorr1_(char* mode, double* elrc, double* vlrc, double* delrc, double* dvlrc, double* d2elrc, tinker_fchar_len_t mode_cap);
inline void tinker_f_evcorr1(tinker_fchars mode, double* elrc, double* vlrc, double* delrc, double* dvlrc, double* d2elrc) {
    return evcorr1_(mode.string, elrc, vlrc, delrc, dvlrc, d2elrc, mode.capacity);
}
void evcorrset_(int* dsp, double* wg, double* dwg, double* d2wg, int* nvt, int* ivt, int* jvt, int* avt, int* bvt);
#define tinker_f_evcorrset evcorrset_
double ehalpr_(double* r, double* rv, double* rv7, double* eps);
#define tinker_f_ehalpr ehalpr_
double evcorre_(int* dsp, double* r, double* cik, double* rv, double* rv2, double* rv6, double* rv7, double* eps);
#define tinker_f_evcorre evcorre_

// exfield.f
void exfield_(char* mode, double* exf, tinker_fchar_len_t mode_cap);
inline void tinker_f_exfield(tinker_fchars mode, double* exf) {
    return exfield_(mode.string, exf, mode.capacity);
}
void exfield1_(char* mode, double* exf, tinker_fchar_len_t mode_cap);
inline void tinker_f_exfield1(tinker_fchars mode, double* exf) {
    return exfield1_(mode.string, exf, mode.capacity);
}
void exfield3_(char* mode, double* exf, tinker_fchar_len_t mode_cap);
inline void tinker_f_exfield3(tinker_fchars mode, double* exf) {
    return exfield3_(mode.string, exf, mode.capacity);
}
void exfield4_(char* mode, tinker_fchar_len_t mode_cap);
inline void tinker_f_exfield4(tinker_fchars mode) {
    return exfield4_(mode.string, mode.capacity);
}
void exfdedu_(double* f, double* dedu);
#define tinker_f_exfdedu exfdedu_

// extra.f
void extra_();
#define tinker_f_extra extra_

// extra1.f
void extra1_();
#define tinker_f_extra1 extra1_

// extra2.f
void extra2_(int* i);
#define tinker_f_extra2 extra2_

// extra3.f
void extra3_();
#define tinker_f_extra3 extra3_

// fatal.f
void fatal_();
#define tinker_f_fatal fatal_

// fft3d.f
void fftsetup_();
#define tinker_f_fftsetup fftsetup_
void fftfront_(double* qg);
#define tinker_f_fftfront fftfront_
void fftback_(double* qg);
#define tinker_f_fftback fftback_
void fftclose_();
#define tinker_f_fftclose fftclose_

// fftpack.f
void cffti_(int* n, double* wsave, int* ifac);
#define tinker_f_cffti cffti_
void cffti1_(int* n, double* wa, int* ifac);
#define tinker_f_cffti1 cffti1_
void cfftf_(int* n, double* c, double* wsave, int* ifac);
#define tinker_f_cfftf cfftf_
void cfftf1_(int* n, double* c, double* ch, double* wa, int* ifac);
#define tinker_f_cfftf1 cfftf1_
void cfftb_(int* n, double* c, double* wsave, int* ifac);
#define tinker_f_cfftb cfftb_
void cfftb1_(int* n, double* c, double* ch, double* wa, int* ifac);
#define tinker_f_cfftb1 cfftb1_
void passf_(int* nac, int* ido, int* ip, int* l1, int* idl1, double* cc, double* c1, double* c2, double* ch, double* ch2, double* wa);
#define tinker_f_passf passf_
void passf2_(int* ido, int* l1, double* cc, double* ch, double* wa1);
#define tinker_f_passf2 passf2_
void passf3_(int* ido, int* l1, double* cc, double* ch, double* wa1, double* wa2);
#define tinker_f_passf3 passf3_
void passf4_(int* ido, int* l1, double* cc, double* ch, double* wa1, double* wa2, double* wa3);
#define tinker_f_passf4 passf4_
void passf5_(int* ido, int* l1, double* cc, double* ch, double* wa1, double* wa2, double* wa3, double* wa4);
#define tinker_f_passf5 passf5_
void passb_(int* nac, int* ido, int* ip, int* l1, int* idl1, double* cc, double* c1, double* c2, double* ch, double* ch2, double* wa);
#define tinker_f_passb passb_
void passb2_(int* ido, int* l1, double* cc, double* ch, double* wa1);
#define tinker_f_passb2 passb2_
void passb3_(int* ido, int* l1, double* cc, double* ch, double* wa1, double* wa2);
#define tinker_f_passb3 passb3_
void passb4_(int* ido, int* l1, double* cc, double* ch, double* wa1, double* wa2, double* wa3);
#define tinker_f_passb4 passb4_
void passb5_(int* ido, int* l1, double* cc, double* ch, double* wa1, double* wa2, double* wa3, double* wa4);
#define tinker_f_passb5 passb5_

// field.f
void field_();
#define tinker_f_field field_

// final.f
void final_();
#define tinker_f_final final_

// findnuc.f
void findnuc_();
#define tinker_f_findnuc findnuc_

// findpro.f
void findpro_();
#define tinker_f_findpro findpro_

// findseq.f
void findseq_();
#define tinker_f_findseq findseq_

// flatten.f
void flatten_();
#define tinker_f_flatten flatten_

// freeunit.f
int freeunit_();
#define tinker_f_freeunit freeunit_

// geometry.f
double geometry_(int* ia, int* ib, int* ic, int* id);
#define tinker_f_geometry geometry_

// getarc.f
void getarc_(int* iarc);
#define tinker_f_getarc getarc_

// getcart.f
void getcart_(int* ixyz);
#define tinker_f_getcart getcart_

// getdcd.f
void getdcd_(int* idcd);
#define tinker_f_getdcd getdcd_

// getfloat.f
void getfloat_(char* string, double* number, int* next, tinker_fchar_len_t string_cap);
inline void tinker_f_getfloat(tinker_fchars string, double* number, int* next) {
    return getfloat_(string.string, number, next, string.capacity);
}

// getint.f
void getint_();
#define tinker_f_getint getint_

// getkey.f
void getkey_();
#define tinker_f_getkey getkey_

// getmol.f
void getmol_();
#define tinker_f_getmol getmol_

// getmol2.f
void getmol2_();
#define tinker_f_getmol2 getmol2_

// getnumb.f
void getnumb_(char* string, int* number, int* next, tinker_fchar_len_t string_cap);
inline void tinker_f_getnumb(tinker_fchars string, int* number, int* next) {
    return getnumb_(string.string, number, next, string.capacity);
}

// getpdb.f
void getpdb_();
#define tinker_f_getpdb getpdb_

// getprm.f
void getprm_();
#define tinker_f_getprm getprm_

// getref.f
void getref_(int* iref);
#define tinker_f_getref getref_

// getstring.f
void getstring_(char* string, char* text, int* next, tinker_fchar_len_t string_cap, tinker_fchar_len_t text_cap);
inline void tinker_f_getstring(tinker_fchars string, tinker_fchars text, int* next) {
    return getstring_(string.string, text.string, next, string.capacity, text.capacity);
}

// gettext.f
void gettext_(char* string, char* text, int* next, tinker_fchar_len_t string_cap, tinker_fchar_len_t text_cap);
inline void tinker_f_gettext(tinker_fchars string, tinker_fchars text, int* next) {
    return gettext_(string.string, text.string, next, string.capacity, text.capacity);
}

// getword.f
void getword_(char* string, char* word, int* next, tinker_fchar_len_t string_cap, tinker_fchar_len_t word_cap);
inline void tinker_f_getword(tinker_fchars string, tinker_fchars word, int* next) {
    return getword_(string.string, word.string, next, string.capacity, word.capacity);
}

// getxyz.f
void getxyz_();
#define tinker_f_getxyz getxyz_

// ghmcstep.f
void ghmcstep_(int* istep, double* dt);
#define tinker_f_ghmcstep ghmcstep_
void ghmcterm_(int* istep, double* dt, double* alpha, double* beta);
#define tinker_f_ghmcterm ghmcterm_

// gradient.f
void gradient_(double* energy, double* derivs);
#define tinker_f_gradient gradient_

// gradrgd.f
void gradrgd_(double* energy, double* derivs);
#define tinker_f_gradrgd gradrgd_

// gradrot.f
void gradrot_(double* energy, double* derivs);
#define tinker_f_gradrot gradrot_

// groups.f
void groups_(int* proceed, double* weigh, int* ia, int* ib, int* ic, int* id, int* ie, int* ig);
#define tinker_f_groups groups_

// grpline.f
void grpline_();
#define tinker_f_grpline grpline_

// gyrate.f
void gyrate_(double* rg);
#define tinker_f_gyrate gyrate_

// hessian.f
void hessian_(double* h, int* hinit, int* hstop, int* hindex, double* hdiag);
#define tinker_f_hessian hessian_

// hessrgd.f
void hessrgd_(double* hrigid);
#define tinker_f_hessrgd hessrgd_

// hessrot.f
void hessrot_(char* mode, double* hrot, tinker_fchar_len_t mode_cap);
inline void tinker_f_hessrot(tinker_fchars mode, double* hrot) {
    return hessrot_(mode.string, hrot, mode.capacity);
}

// hybrid.f
void hybrid_();
#define tinker_f_hybrid hybrid_
void hatom_();
#define tinker_f_hatom hatom_
void hbond_();
#define tinker_f_hbond hbond_
void hangle_();
#define tinker_f_hangle hangle_
void hstrbnd_();
#define tinker_f_hstrbnd hstrbnd_
void himptor_();
#define tinker_f_himptor himptor_
void htors_();
#define tinker_f_htors htors_
void hstrtor_();
#define tinker_f_hstrtor hstrtor_
void hvdw_();
#define tinker_f_hvdw hvdw_
void hcharge_();
#define tinker_f_hcharge hcharge_
void hdipole_();
#define tinker_f_hdipole hdipole_

// image.f
void image_(double* xr, double* yr, double* zr);
#define tinker_f_image image_
void imager_(double* xr, double* yr, double* zr, int* i);
#define tinker_f_imager imager_
void imagen_(double* xr, double* yr, double* zr);
#define tinker_f_imagen imagen_

// impose.f
void impose_(int* n1, double* x1, double* y1, double* z1, int* n2, double* x2, double* y2, double* z2, double* rmsvalue);
#define tinker_f_impose impose_

// induce.f
void induce_();
#define tinker_f_induce induce_
void induce0a_();
#define tinker_f_induce0a induce0a_
void dfield0a_(double* field, double* fieldp);
#define tinker_f_dfield0a dfield0a_
void ufield0a_(double* field, double* fieldp);
#define tinker_f_ufield0a ufield0a_
void dfield0b_(double* field, double* fieldp);
#define tinker_f_dfield0b dfield0b_
void ufield0b_(double* field, double* fieldp);
#define tinker_f_ufield0b ufield0b_
void dfield0c_(double* field, double* fieldp);
#define tinker_f_dfield0c dfield0c_
void udirect1_(double* field);
#define tinker_f_udirect1 udirect1_
void udirect2a_(double* field, double* fieldp);
#define tinker_f_udirect2a udirect2a_
void udirect2b_(double* field, double* fieldp);
#define tinker_f_udirect2b udirect2b_
void ufield0c_(double* field, double* fieldp);
#define tinker_f_ufield0c ufield0c_
void umutual1_(double* field, double* fieldp);
#define tinker_f_umutual1 umutual1_
void umutual2a_(double* field, double* fieldp);
#define tinker_f_umutual2a umutual2a_
void umutual2b_(double* field, double* fieldp);
#define tinker_f_umutual2b umutual2b_
void induce0c_();
#define tinker_f_induce0c induce0c_
void dfield0d_(double* field, double* fieldp, double* fields, double* fieldps);
#define tinker_f_dfield0d dfield0d_
void ufield0d_(double* field, double* fieldp, double* fields, double* fieldps);
#define tinker_f_ufield0d ufield0d_
void induce0d_();
#define tinker_f_induce0d induce0d_
void dfield0e_(double* field, double* fieldp, double* fields, double* fieldps);
#define tinker_f_dfield0e dfield0e_
void ufield0e_(double* field, double* fieldp, double* fields, double* fieldps);
#define tinker_f_ufield0e ufield0e_
void ulspred_();
#define tinker_f_ulspred ulspred_
void uscale0a_(char* mode, double* rsd, double* rsdp, double* zrsd, double* zrsdp, tinker_fchar_len_t mode_cap);
inline void tinker_f_uscale0a(tinker_fchars mode, double* rsd, double* rsdp, double* zrsd, double* zrsdp) {
    return uscale0a_(mode.string, rsd, rsdp, zrsd, zrsdp, mode.capacity);
}
void uscale0b_(char* mode, double* rsd, double* rsdp, double* zrsd, double* zrsdp, tinker_fchar_len_t mode_cap);
inline void tinker_f_uscale0b(tinker_fchars mode, double* rsd, double* rsdp, double* zrsd, double* zrsdp) {
    return uscale0b_(mode.string, rsd, rsdp, zrsd, zrsdp, mode.capacity);
}

// inertia.f
void inertia_(int* mode);
#define tinker_f_inertia inertia_

// initatom.f
void initatom_();
#define tinker_f_initatom initatom_

// initial.f
void initial_();
#define tinker_f_initial initial_

// initneck.f
void initneck_();
#define tinker_f_initneck initneck_

// initprm.f
void initprm_();
#define tinker_f_initprm initprm_
void initmmff_();
#define tinker_f_initmmff initmmff_

// initres.f
void initres_();
#define tinker_f_initres initres_

// initrot.f
void initrot_();
#define tinker_f_initrot initrot_
int rotcheck_(int* base, int* partner);
#define tinker_f_rotcheck rotcheck_

// insert.f
void insert_(int* iatom);
#define tinker_f_insert insert_

// invbeta.f
double invbeta_(double* a, double* b, double* y);
#define tinker_f_invbeta invbeta_
double betai_(double* a, double* b, double* x);
#define tinker_f_betai betai_
double betacf_(double* a, double* b, double* x);
#define tinker_f_betacf betacf_
double gammln_(double* x);
#define tinker_f_gammln gammln_

// invert.f
void invert_(int* n, double* a);
#define tinker_f_invert invert_

// jacobi.f
void jacobi_(int* n, double* a, double* d, double* v);
#define tinker_f_jacobi jacobi_

// kangang.f
void kangang_();
#define tinker_f_kangang kangang_

// kangle.f
void kangle_();
#define tinker_f_kangle kangle_
void kanglem_();
#define tinker_f_kanglem kanglem_

// kangtor.f
void kangtor_();
#define tinker_f_kangtor kangtor_

// katom.f
void katom_();
#define tinker_f_katom katom_

// kbond.f
void kbond_();
#define tinker_f_kbond kbond_
void keneg_();
#define tinker_f_keneg keneg_
void kbondm_();
#define tinker_f_kbondm kbondm_

// kcharge.f
void kcharge_();
#define tinker_f_kcharge kcharge_
void kchargem_();
#define tinker_f_kchargem kchargem_

// kchgflx.f
void kchgflx_();
#define tinker_f_kchgflx kchgflx_

// kchgtrn.f
void kchgtrn_();
#define tinker_f_kchgtrn kchgtrn_

// kdipole.f
void kdipole_();
#define tinker_f_kdipole kdipole_

// kdisp.f
void kdisp_();
#define tinker_f_kdisp kdisp_
void kdsphal_(int* dspset);
#define tinker_f_kdsphal kdsphal_

// kewald.f
void kewald_();
#define tinker_f_kewald kewald_
void ewaldcof_(double* alpha, double* cutoff, double* eps);
#define tinker_f_ewaldcof ewaldcof_
void extent_(double* rmax);
#define tinker_f_extent extent_

// kexpol.f
void kexpol_();
#define tinker_f_kexpol kexpol_

// kextra.f
void kextra_();
#define tinker_f_kextra kextra_

// kfreeze.f
void kfreeze_();
#define tinker_f_kfreeze kfreeze_
void chkangle_(int* ia, int* ib, int* ic);
#define tinker_f_chkangle chkangle_

// kgeom.f
void kgeom_();
#define tinker_f_kgeom kgeom_

// kimprop.f
void kimprop_();
#define tinker_f_kimprop kimprop_

// kimptor.f
void kimptor_();
#define tinker_f_kimptor kimptor_

// kinetic.f
void kinetic_(double* eksum, double* ekin, double* temp);
#define tinker_f_kinetic kinetic_
void kinaux_(double* temp_aux, double* temp_auxp);
#define tinker_f_kinaux kinaux_

// kmetal.f
void kmetal_();
#define tinker_f_kmetal kmetal_

// kmpole.f
void kmpole_();
#define tinker_f_kmpole kmpole_

// kopbend.f
void kopbend_();
#define tinker_f_kopbend kopbend_
void kopbendm_();
#define tinker_f_kopbendm kopbendm_

// kopdist.f
void kopdist_();
#define tinker_f_kopdist kopdist_

// korbit.f
void korbit_();
#define tinker_f_korbit korbit_

// kpitors.f
void kpitors_();
#define tinker_f_kpitors kpitors_

// kpolar.f
void kpolar_();
#define tinker_f_kpolar kpolar_
void polargrp_();
#define tinker_f_polargrp polargrp_

// kpyramid.f
void kpyramid_();
#define tinker_f_kpyramid kpyramid_
void chkpyramid_();
#define tinker_f_chkpyramid chkpyramid_
void nopyramid_(char* program, tinker_fchar_len_t program_cap);
inline void tinker_f_nopyramid(tinker_fchars program) {
    return nopyramid_(program.string, program.capacity);
}
void pyrfitkey_();
#define tinker_f_pyrfitkey pyrfitkey_
int pyrkey_(char* record, tinker_fchar_len_t record_cap);
inline int tinker_f_pyrkey(tinker_fchars record) {
    return pyrkey_(record.string, record.capacity);
}

// krepel.f
void krepel_();
#define tinker_f_krepel krepel_

// ksolv.f
void ksolv_();
#define tinker_f_ksolv ksolv_
void ksa_();
#define tinker_f_ksa ksa_
void kgb_();
#define tinker_f_kgb kgb_
void kgk_();
#define tinker_f_kgk kgk_
void kpb_();
#define tinker_f_kpb kpb_
void ksurf_();
#define tinker_f_ksurf ksurf_
void knp_();
#define tinker_f_knp knp_
void khpmf_();
#define tinker_f_khpmf khpmf_
void setrad_(char* radtyp, tinker_fchar_len_t radtyp_cap);
inline void tinker_f_setrad(tinker_fchars radtyp) {
    return setrad_(radtyp.string, radtyp.capacity);
}

// kstrbnd.f
void kstrbnd_();
#define tinker_f_kstrbnd kstrbnd_
void kstrbndm_();
#define tinker_f_kstrbndm kstrbndm_

// kstrtor.f
void kstrtor_();
#define tinker_f_kstrtor kstrtor_

// ktbias.f
void ktbias_();
#define tinker_f_ktbias ktbias_
void tbiaskey_(int* ia, int* ib, int* ic, int* id, char* pt, tinker_fchar_len_t pt_cap);
inline void tinker_f_tbiaskey(int* ia, int* ib, int* ic, int* id, tinker_fchars pt) {
    return tbiaskey_(ia, ib, ic, id, pt.string, pt.capacity);
}
void kttbias_(int* np);
#define tinker_f_kttbias kttbias_

// ktors.f
void ktors_();
#define tinker_f_ktors ktors_
void ktorsm_();
#define tinker_f_ktorsm ktorsm_

// ktortor.f
void ktortor_();
#define tinker_f_ktortor ktortor_

// kundrot.f
void kundrot1_(int* n, double* x, double* y, double* z, double* rad, double* probe, double* dex);
#define tinker_f_kundrot1 kundrot1_
void kundrot2_(int* iatom, int* n, double* x, double* y, double* z, double* rad, double* probe, double* xhess, double* yhess, double* zhess);
#define tinker_f_kundrot2 kundrot2_

// kurey.f
void kurey_();
#define tinker_f_kurey kurey_

// kvdw.f
void kvdw_();
#define tinker_f_kvdw kvdw_

// lattice.f
void lattice_();
#define tinker_f_lattice lattice_

// lbfgs.f
void lbfgs_(int* nvar, double* x0, double* minimum, double* grdmin, double (*fgvalue)(double*, double*), void (*optsave)(int*, double*, double*));
#define tinker_f_lbfgs lbfgs_

// lights.f
void lights_(double* cutoff, int* nsite, double* xsort, double* ysort, double* zsort, int* unique);
#define tinker_f_lights lights_

// lusolve.f
void lusolve_(int* nvar, double* a, double* b);
#define tinker_f_lusolve lusolve_

// makeint.f
void makeint_(int* mode);
#define tinker_f_makeint makeint_
int adjacent_(int* i1, int* i2, int* mode, int* more, int* iz0, int* iz1);
#define tinker_f_adjacent adjacent_

// makeref.f
void makeref_(int* iref);
#define tinker_f_makeref makeref_

// makexyz.f
void makexyz_();
#define tinker_f_makexyz makexyz_

// maxwell.f
double maxwell_(double* mass, double* temper);
#define tinker_f_maxwell maxwell_

// mdinit.f
void mdinit_(double* dt);
#define tinker_f_mdinit mdinit_

// mdrest.f
void mdrest_(int* istep);
#define tinker_f_mdrest mdrest_
void xyzrest_();
#define tinker_f_xyzrest xyzrest_
void rgdrest_();
#define tinker_f_rgdrest rgdrest_

// mdsave.f
void mdsave_(int* istep, double* dt, double* epot, double* eksum);
#define tinker_f_mdsave mdsave_

// mdstat.f
void mdstat_(int* istep, double* dt, double* etot, double* epot, double* ekin, double* temp, double* pres);
#define tinker_f_mdstat mdstat_

// mechanic.f
void mechanic_();
#define tinker_f_mechanic mechanic_

// merge.f
void merge_(int* iref);
#define tinker_f_merge merge_

// molecule.f
void molecule_();
#define tinker_f_molecule molecule_

// moments.f
void moments_(char* mode, tinker_fchar_len_t mode_cap);
inline void tinker_f_moments(tinker_fchars mode) {
    return moments_(mode.string, mode.capacity);
}
void dmoments_(double* xm, double* ym, double* zm, double* xustc, double* yustc, double* zustc, double* xuind, double* yuind, double* zuind, double* xuchg, double* yuchg, double* zuchg);
#define tinker_f_dmoments dmoments_

// mutate.f
void mutate_();
#define tinker_f_mutate mutate_
void mutate_dlmda_();
#define tinker_f_mutate_dlmda mutate_dlmda_
void setdlmdaterms_();
#define tinker_f_setdlmdaterms setdlmdaterms_
void mutate_ost_();
#define tinker_f_mutate_ost mutate_ost_
void ostkeys_(char* keyword, char* record, int* next, tinker_fchar_len_t keyword_cap, tinker_fchar_len_t record_cap);
inline void tinker_f_ostkeys(tinker_fchars keyword, tinker_fchars record, int* next) {
    return ostkeys_(keyword.string, record.string, next, keyword.capacity, record.capacity);
}
void mutate_abf_();
#define tinker_f_mutate_abf mutate_abf_
void mutate_meta_();
#define tinker_f_mutate_meta mutate_meta_
void mutate_window_();
#define tinker_f_mutate_window mutate_window_
void mutate_ti_();
#define tinker_f_mutate_ti mutate_ti_
void mutate_fep_();
#define tinker_f_mutate_fep mutate_fep_
void mutate_check_();
#define tinker_f_mutate_check mutate_check_
void softchk_(double* alpha, double* pw, double* pm, double* pp, double* alpha0, double* pw0, double* pm0, double* pp0, double* ratio);
#define tinker_f_softchk softchk_
void dspsoftchk_(double* rs, double* pw, double* pq, double* cut);
#define tinker_f_dspsoftchk dspsoftchk_
void setligand_(int* j, int* igrp);
#define tinker_f_setligand setligand_
void altelec_();
#define tinker_f_altelec altelec_
void altemdt_(double* elmda);
#define tinker_f_altemdt altemdt_
void altpolr_();
#define tinker_f_altpolr altpolr_
void altgrpsc_(double* sc, int* dopole);
#define tinker_f_altgrpsc altgrpsc_
void altepdt_(double* plmda);
#define tinker_f_altepdt altepdt_
void altepset_(int* same);
#define tinker_f_altepset altepset_
void alteprst_();
#define tinker_f_alteprst alteprst_
void alttors_(int* ntbnd, int* itbnd);
#define tinker_f_alttors alttors_
void altsolv_();
#define tinker_f_altsolv altsolv_

// nblist.f
void nblist_();
#define tinker_f_nblist nblist_
void vlist_();
#define tinker_f_vlist vlist_
void vbuild_();
#define tinker_f_vbuild vbuild_
void vlight_();
#define tinker_f_vlight vlight_
void dlist_();
#define tinker_f_dlist dlist_
void dbuild_();
#define tinker_f_dbuild dbuild_
void dlight_();
#define tinker_f_dlight dlight_
void clist_();
#define tinker_f_clist clist_
void cbuild_();
#define tinker_f_cbuild cbuild_
void clight_();
#define tinker_f_clight clight_
void mlist_();
#define tinker_f_mlist mlist_
void mbuild_();
#define tinker_f_mbuild mbuild_
void mlight_();
#define tinker_f_mlight mlight_
void ulist_();
#define tinker_f_ulist ulist_
void ubuild_();
#define tinker_f_ubuild ubuild_
void ulight_();
#define tinker_f_ulight ulight_

// neck.f
void neck_(double* r, double* intstarti, double* desck, double* mixsn, double* neckval);
#define tinker_f_neck neck_
void neckder_(double* r, double* intstarti, double* desck, double* mixsn, double* neckderi);
#define tinker_f_neckder neckder_
void getbounds_(double* rho, int* below, int* above);
#define tinker_f_getbounds getbounds_
void interp2d_(double* x1, double* x2, double* y1, double* y2, double* x, double* y, double* fx1y1, double* fx2y1, double* fx1y2, double* fx2y2, double* val);
#define tinker_f_interp2d interp2d_
void neckcon_(double* rhdsd, double* rhdsg, double* aloc, double* bloc);
#define tinker_f_neckcon neckcon_

// nextarg.f
void nextarg_(char* string, int* exist, tinker_fchar_len_t string_cap);
inline void tinker_f_nextarg(tinker_fchars string, int* exist) {
    return nextarg_(string.string, exist, string.capacity);
}

// nexttext.f
int nexttext_(char* string, tinker_fchar_len_t string_cap);
inline int tinker_f_nexttext(tinker_fchars string) {
    return nexttext_(string.string, string.capacity);
}

// nose.f
void nose_(int* istep, double* dt);
#define tinker_f_nose nose_
void hoover_(double* dt, double* press);
#define tinker_f_hoover hoover_

// nspline.f
void nspline_(int* n, double* x0, double* y0, double* s1, double* s2, double* h, double* g, double* dy, double* dla, double* dmu);
#define tinker_f_nspline nspline_

// number.f
int number_(char* string, tinker_fchar_len_t string_cap);
inline int tinker_f_number(tinker_fchars string) {
    return number_(string.string, string.capacity);
}

// numeral.f
void numeral_(int* number, char* string, int* size, tinker_fchar_len_t string_cap);
inline void tinker_f_numeral(int* number, tinker_fchars string, int* size) {
    return numeral_(number, string.string, size, string.capacity);
}
void numexp_(double* value, int* ndec, char* string, tinker_fchar_len_t string_cap);
inline void tinker_f_numexp(double* value, int* ndec, tinker_fchars string) {
    return numexp_(value, ndec, string.string, string.capacity);
}

// numgrad.f
void numgrad_(double (*evalue)(), double* g, double* eps);
#define tinker_f_numgrad numgrad_

// ocvm.f
void ocvm_(int* nvar, double* x0, double* f0, double* grdmin, double (*fgvalue)(double*, double*), void (*optsave)(int*, double*, double*));
#define tinker_f_ocvm ocvm_

// openend.f
void openend_(int* iunit, char* name, tinker_fchar_len_t name_cap);
inline void tinker_f_openend(int* iunit, tinker_fchars name) {
    return openend_(iunit, name.string, name.capacity);
}

// optinit.f
void optinit_();
#define tinker_f_optinit optinit_

// optsave.f
void optsave_(int* ncycle, double* f, double* xx);
#define tinker_f_optsave optsave_

// orbital.f
void orbital_();
#define tinker_f_orbital orbital_
void piplane_();
#define tinker_f_piplane piplane_

// orient.f
void orient_();
#define tinker_f_orient orient_
void xyzrigid_();
#define tinker_f_xyzrigid xyzrigid_
void roteuler_(double* a, double* phi, double* theta, double* psi);
#define tinker_f_roteuler roteuler_
void rigidxyz_();
#define tinker_f_rigidxyz rigidxyz_

// orthog.f
void orthog_(int* m, int* n, double* a);
#define tinker_f_orthog orthog_

// overlap.f
void overlap_(int* atmnum1, int* atmnum2, double* rang, double* ovlap);
#define tinker_f_overlap overlap_
void slater_(int* na, int* la, double* za, int* nb, int* lb, double* zb, double* r, double* s);
#define tinker_f_slater slater_
void polyp_(double* c, int* ia, int* ib, int* max, double* d, int* iaa, int* ibb, int* n);
#define tinker_f_polyp polyp_
double cjkm_(int* j, int* k, int* m);
#define tinker_f_cjkm cjkm_
void aset_(double* alpha, int* n, double* a);
#define tinker_f_aset aset_
void bset_(double* beta, int* n, double* b);
#define tinker_f_bset bset_
double bmax_(double* beta, int* n);
#define tinker_f_bmax bmax_

// picalc.f
void picalc_();
#define tinker_f_picalc picalc_
void piscf_();
#define tinker_f_piscf piscf_
void pitilt_(double* povlap);
#define tinker_f_pitilt pitilt_
void pimove_(int* list, double* xr, double* yr, double* zr);
#define tinker_f_pimove pimove_
void pialter_();
#define tinker_f_pialter pialter_

// pmestuf.f
void getchunk_();
#define tinker_f_getchunk getchunk_
void moduli_();
#define tinker_f_moduli moduli_
void bspline_(double* x, int* n, double* c);
#define tinker_f_bspline bspline_
void dftmod_(double* bsmod, double* bsarray, int* nfft, int* order);
#define tinker_f_dftmod dftmod_
void bspline_fill_();
#define tinker_f_bspline_fill bspline_fill_
void bsplgen_(double* w, double* thetai);
#define tinker_f_bsplgen bsplgen_
void table_fill_();
#define tinker_f_table_fill table_fill_
void setchunk_(int* i, int* cid, int* off1, int* off2, int* off3);
#define tinker_f_setchunk setchunk_
void grid_pchg_();
#define tinker_f_grid_pchg grid_pchg_
void grid_pchg2_(double* dq);
#define tinker_f_grid_pchg2 grid_pchg2_
void grid_mpole_(double* fmp, double* qg);
#define tinker_f_grid_mpole grid_mpole_
void grid_mpole2_(double* fmp, double* lfmp, double* qg);
#define tinker_f_grid_mpole2 grid_mpole2_
void grid_uind_(double* fuind, double* fuinp);
#define tinker_f_grid_uind grid_uind_
void grid_disp_(double* qg, int* gpart);
#define tinker_f_grid_disp grid_disp_
void adjust_(int* offset, int* nfft, int* nchk, int* amin, int* amax, int* cmin, int* cmax);
#define tinker_f_adjust adjust_
void fphi_pchg_(double* fphi);
#define tinker_f_fphi_pchg fphi_pchg_
void fphi_pchg2_(double* fphi, double* lfphi);
#define tinker_f_fphi_pchg2 fphi_pchg2_
void fphi_mpole_(double* fphi, double* qg);
#define tinker_f_fphi_mpole fphi_mpole_
void fphi_mpole2_(double* fphi, double* lfphi, double* qg);
#define tinker_f_fphi_mpole2 fphi_mpole2_
void fphi_uind_(double* fdip_phi1, double* fdip_phi2, double* fdip_sum_phi);
#define tinker_f_fphi_uind fphi_uind_
void cmp_to_fmp_(double* cmp, double* fmp);
#define tinker_f_cmp_to_fmp cmp_to_fmp_
void cart_to_frac_(double* ctf);
#define tinker_f_cart_to_frac cart_to_frac_
void fphi_to_cphi_(double* fphi, double* cphi);
#define tinker_f_fphi_to_cphi fphi_to_cphi_
void frac_to_cart_(double* ftc);
#define tinker_f_frac_to_cart frac_to_cart_
void pmeopp_(int* k1, int* k2, int* k3, int* j1, int* j2, int* j3);
#define tinker_f_pmeopp pmeopp_
void pmesplit_(double* z, double* y, double* s1r, double* s1i, double* s2r, double* s2i);
#define tinker_f_pmesplit pmesplit_

// pmpb.f
void apbsinitial_(int* dime, double* grid, double* gcent, double* cgrid, double* cgcent, double* fgrid, double* fgcent, double* pdie, double* sdie, double* srad, double* swin, double* sdens, double* kelvin, int* ionn, double* ionc, int* ionq, double* ionr, char* pbtyp, int* pbtyplen, char* pbsoln, int* pbsolnlen, char* bcfl, int* bcfllen, char* chgm, int* chgmlen, char* srfm, int* srfmlen, tinker_fchar_len_t pbtyp_cap, tinker_fchar_len_t pbsoln_cap, tinker_fchar_len_t bcfl_cap, tinker_fchar_len_t chgm_cap, tinker_fchar_len_t srfm_cap);
inline void tinker_f_apbsinitial(int* dime, double* grid, double* gcent, double* cgrid, double* cgcent, double* fgrid, double* fgcent, double* pdie, double* sdie, double* srad, double* swin, double* sdens, double* kelvin, int* ionn, double* ionc, int* ionq, double* ionr, tinker_fchars pbtyp, int* pbtyplen, tinker_fchars pbsoln, int* pbsolnlen, tinker_fchars bcfl, int* bcfllen, tinker_fchars chgm, int* chgmlen, tinker_fchars srfm, int* srfmlen) {
    return apbsinitial_(dime, grid, gcent, cgrid, cgcent, fgrid, fgcent, pdie, sdie, srad, swin, sdens, kelvin, ionn, ionc, ionq, ionr, pbtyp.string, pbtyplen, pbsoln.string, pbsolnlen, bcfl.string, bcfllen, chgm.string, chgmlen, srfm.string, srfmlen, pbtyp.capacity, pbsoln.capacity, bcfl.capacity, chgm.capacity, srfm.capacity);
}
void apbsempole_(int* n, double* pos, double* rsolv, double* pbpole, double* pbe, double* apbe, double* pbep, double* pbfp, double* pbtp);
#define tinker_f_apbsempole apbsempole_
void apbsinduce_(double* indpole, double* pbeuind);
#define tinker_f_apbsinduce apbsinduce_
void apbsnlinduce_(double* inppole, double* pbeuinp);
#define tinker_f_apbsnlinduce apbsnlinduce_
void pbdirectpolforce_(double* indpole, double* inppole, double* directf, double* directt);
#define tinker_f_pbdirectpolforce pbdirectpolforce_
void pbmutualpolforce_(double* indpole, double* inppole, double* mutualf);
#define tinker_f_pbmutualpolforce pbmutualpolforce_
void apbsfinal_();
#define tinker_f_apbsfinal apbsfinal_

// polymer.f
void polymer_();
#define tinker_f_polymer polymer_

// predict.f
void predict_();
#define tinker_f_predict predict_
void auxinit_();
#define tinker_f_auxinit auxinit_

// pressure.f
void pressure_(double* dt, double* ekin, double* pres, double* stress);
#define tinker_f_pressure pressure_
void pressure2_(double* epot, double* temp);
#define tinker_f_pressure2 pressure2_
void pscale_(double* dt, double* pres, double* stress);
#define tinker_f_pscale pscale_
void pmonte_(double* epot, double* temp);
#define tinker_f_pmonte pmonte_

// prmkey.f
void prmkey_(char* text, tinker_fchar_len_t text_cap);
inline void tinker_f_prmkey(tinker_fchars text) {
    return prmkey_(text.string, text.capacity);
}
void potoff_();
#define tinker_f_potoff potoff_
void valoff_();
#define tinker_f_valoff valoff_
void nbondoff_();
#define tinker_f_nbondoff nbondoff_

// promo.f
void promo_(int* iunit);
#define tinker_f_promo promo_

// prtarc.f
void prtarc_(int* iarc, int* first);
#define tinker_f_prtarc prtarc_
void prtarcf_(int* iarc);
#define tinker_f_prtarcf prtarcf_
void prtarcb_(int* idcd, int* first);
#define tinker_f_prtarcb prtarcb_

// prtcif.f
void prtcif_(int* icif);
#define tinker_f_prtcif prtcif_

// prtdyn.f
void prtdyn_();
#define tinker_f_prtdyn prtdyn_

// prterr.f
void prterr_();
#define tinker_f_prterr prterr_

// prtint.f
void prtint_(int* izmt);
#define tinker_f_prtint prtint_

// prtmol2.f
void prtmol2_(int* imol2);
#define tinker_f_prtmol2 prtmol2_
void setmol2_(char* atmnam, char* atmtyp, double* atmchg, char* bndtyp, tinker_fchar_len_t atmnam_cap, tinker_fchar_len_t atmtyp_cap, tinker_fchar_len_t bndtyp_cap);
inline void tinker_f_setmol2(tinker_fchars atmnam, tinker_fchars atmtyp, double* atmchg, tinker_fchars bndtyp) {
    return setmol2_(atmnam.string, atmtyp.string, atmchg, bndtyp.string, atmnam.capacity, atmtyp.capacity, bndtyp.capacity);
}

// prtpdb.f
void prtpdb_(int* ipdb);
#define tinker_f_prtpdb prtpdb_

// prtprm.f
void prtprm_(int* itxt);
#define tinker_f_prtprm prtprm_

// prtseq.f
void prtseq_(int* iseq);
#define tinker_f_prtseq prtseq_

// prtxyz.f
void prtxyz_(int* ixyz);
#define tinker_f_prtxyz prtxyz_
void prtvec3_(int* iunit, char* mode, tinker_fchar_len_t mode_cap);
inline void tinker_f_prtvec3(int* iunit, tinker_fchars mode) {
    return prtvec3_(iunit, mode.string, mode.capacity);
}
void copyvec3_(double* print3n, char* mode, tinker_fchar_len_t mode_cap);
inline void tinker_f_copyvec3(double* print3n, tinker_fchars mode) {
    return copyvec3_(print3n, mode.string, mode.capacity);
}
void prtdcd_(int* idcd, int* first);
#define tinker_f_prtdcd prtdcd_
void prtdcdv3_(int* idcd, int* first, char* mode, tinker_fchar_len_t mode_cap);
inline void tinker_f_prtdcdv3(int* idcd, int* first, tinker_fchars mode) {
    return prtdcdv3_(idcd, first, mode.string, mode.capacity);
}

// qrsolve.f
void qrfact_(int* n, int* m, double* a, int* pivot, int* ipvt, double* rdiag);
#define tinker_f_qrfact qrfact_
void qrsolve_(int* n, int* np, double* r, int* ipvt, double* diag, double* qtb, double* x, double* sdiag, double* xpvt);
#define tinker_f_qrsolve qrsolve_

// quatfit.f
void quatfit_(int* n1, double* x1, double* y1, double* z1, int* n2, double* x2, double* y2, double* z2);
#define tinker_f_quatfit quatfit_

// random.f
double random_();
#define tinker_f_random random_
double normal_();
#define tinker_f_normal normal_
void ranvec_(double* vector);
#define tinker_f_ranvec ranvec_
void sphere_(int* ndot, double* dot);
#define tinker_f_sphere sphere_
void wiggle_(int* nxyz, double* xyz, double* eps);
#define tinker_f_wiggle wiggle_

// rattle.f
void rattle_(double* dt, double* xold, double* yold, double* zold);
#define tinker_f_rattle rattle_
void rattle2_(double* dt);
#define tinker_f_rattle2 rattle2_

// readcart.f
void readcart_(int* ixyz, int* first);
#define tinker_f_readcart readcart_

// readcif.f
void readcif_(int* icif);
#define tinker_f_readcif readcif_
void scancif_(int* icif);
#define tinker_f_scancif scancif_
void fixcif_(char* resname, char* atmname, tinker_fchar_len_t resname_cap, tinker_fchar_len_t atmname_cap);
inline void tinker_f_fixcif(tinker_fchars resname, tinker_fchars atmname) {
    return fixcif_(resname.string, atmname.string, resname.capacity, atmname.capacity);
}

// readdcd.f
void readdcd_(int* idcd, int* first);
#define tinker_f_readdcd readdcd_

// readdyn.f
void readdyn_(int* idyn);
#define tinker_f_readdyn readdyn_

// readgau.f
void readgau_();
#define tinker_f_readgau readgau_
void readgarc_(int* igau, char* string, char* word, int* length, int* next, tinker_fchar_len_t string_cap, tinker_fchar_len_t word_cap);
inline void tinker_f_readgarc(int* igau, tinker_fchars string, tinker_fchars word, int* length, int* next) {
    return readgarc_(igau, string.string, word.string, length, next, string.capacity, word.capacity);
}

// readgdma.f
void readgdma_(int* idma);
#define tinker_f_readgdma readgdma_
void match1_(int* i, char* record, tinker_fchar_len_t record_cap);
inline void tinker_f_match1(int* i, tinker_fchars record) {
    return match1_(i, record.string, record.capacity);
}
void match2_(int* i, char* record, tinker_fchar_len_t record_cap);
inline void tinker_f_match2(int* i, tinker_fchars record) {
    return match2_(i, record.string, record.capacity);
}
void match3_(int* i, char* record, tinker_fchar_len_t record_cap);
inline void tinker_f_match3(int* i, tinker_fchars record) {
    return match3_(i, record.string, record.capacity);
}

// readint.f
void readint_(int* izmt);
#define tinker_f_readint readint_

// readmbis.f
void readmbis_(int* ichg, int* imbis);
#define tinker_f_readmbis readmbis_

// readmol.f
void readmol_(int* imdl);
#define tinker_f_readmol readmol_

// readmol2.f
void readmol2_(int* imol2);
#define tinker_f_readmol2 readmol2_

// readpdb.f
void readpdb_(int* ipdb);
#define tinker_f_readpdb readpdb_
void scanpdb_(int* ipdb);
#define tinker_f_scanpdb scanpdb_
void fixpdb_(char* resname, char* atmname, tinker_fchar_len_t resname_cap, tinker_fchar_len_t atmname_cap);
inline void tinker_f_fixpdb(tinker_fchars resname, tinker_fchars atmname) {
    return fixpdb_(resname.string, atmname.string, resname.capacity, atmname.capacity);
}

// readprm.f
void readprm_();
#define tinker_f_readprm readprm_

// readseq.f
void readseq_(int* iseq);
#define tinker_f_readseq readseq_

// readxyz.f
void readxyz_(int* ixyz);
#define tinker_f_readxyz readxyz_

// replica.f
void replica_(double* cutoff);
#define tinker_f_replica replica_
void boxlim_(double* xlimit, double* ylimit, double* zlimit);
#define tinker_f_boxlim boxlim_

// respa.f
void vrespa_(int* istep, double* dt);
#define tinker_f_vrespa vrespa_
void brespa_(int* istep, double* dt);
#define tinker_f_brespa brespa_
void srespa_(int* istep, double* dt);
#define tinker_f_srespa srespa_
void gradfast_(double* energy, double* derivs);
#define tinker_f_gradfast gradfast_
void gradslow_(double* energy, double* derivs);
#define tinker_f_gradslow gradslow_

// rgdstep.f
void rgdstep_(int* istep, double* dt);
#define tinker_f_rgdstep rgdstep_
void rotrgd_(double* dfi, double* arot);
#define tinker_f_rotrgd rotrgd_
void linbody_(int* i, double* inert, double* wcp);
#define tinker_f_linbody linbody_

// richmond.f
void richmond_(int* n, double* x, double* y, double* z, double* rad, double* weight, double* probe, double* total, double* area);
#define tinker_f_richmond richmond_
void richmond1_(int* n, double* x, double* y, double* z, double* rad, double* weight, double* probe, double* total, double* area, double* darea);
#define tinker_f_richmond1 richmond1_

// rings.f
void rings_();
#define tinker_f_rings rings_

// rmsfit.f
double rmsfit_(double* x1, double* y1, double* z1, double* x2, double* y2, double* z2);
#define tinker_f_rmsfit rmsfit_

// rotlist.f
void rotlist_(int* base, int* partner);
#define tinker_f_rotlist rotlist_

// rotpole.f
void rotpole_(char* poltype, tinker_fchar_len_t poltype_cap);
inline void tinker_f_rotpole(tinker_fchars poltype) {
    return rotpole_(poltype.string, poltype.capacity);
}
void rotrpole_(char* poltype, tinker_fchar_len_t poltype_cap);
inline void tinker_f_rotrpole(tinker_fchars poltype) {
    return rotrpole_(poltype.string, poltype.capacity);
}
void rotmat_(int* i, double* a, int* planar);
#define tinker_f_rotmat rotmat_
void rotsite_(int* ii, double* a, int* planar, double* inpole, double* outpole);
#define tinker_f_rotsite rotsite_

// sdstep.f
void sdstep_(int* istep, double* dt);
#define tinker_f_sdstep sdstep_
void sdterm_(int* istep, double* dt, double* pfric, double* vfric, double* afric, double* prand, double* vrand);
#define tinker_f_sdterm sdterm_
void sdarea_(int* istep);
#define tinker_f_sdarea sdarea_

// search.f
void search_(int* nvar, double* f, double* g, double* x, double* p, double* f_move, double* angle, int* ncalls, double (*fgvalue)(double*, double*), char* status, tinker_fchar_len_t status_cap);
inline void tinker_f_search(int* nvar, double* f, double* g, double* x, double* p, double* f_move, double* angle, int* ncalls, double (*fgvalue)(double*, double*), tinker_fchars status) {
    return search_(nvar, f, g, x, p, f_move, angle, ncalls, fgvalue, status.string, status.capacity);
}

// server.f
void chksocket_(int* flag);
#define tinker_f_chksocket chksocket_
void createjvm_(int* flag);
#define tinker_f_createjvm createjvm_
void destroyjvm_();
#define tinker_f_destroyjvm destroyjvm_
void createserver_(int* flag);
#define tinker_f_createserver createserver_
void destroyserver_();
#define tinker_f_destroyserver destroyserver_
void createsystem_(int* n, int* nkey, int* flag);
#define tinker_f_createsystem createsystem_
void getmonitor_();
#define tinker_f_getmonitor getmonitor_
void releasemonitor_();
#define tinker_f_releasemonitor releasemonitor_
void createupdate_(int* n, int* mode, int* amoeba, int* flag);
#define tinker_f_createupdate createupdate_
void needupdate_(int* flag);
#define tinker_f_needupdate needupdate_
void setupdated_();
#define tinker_f_setupdated setupdated_
void setfile_(char* filename, tinker_fchar_len_t filename_cap);
inline void tinker_f_setfile(tinker_fchars filename) {
    return setfile_(filename.string, filename.capacity);
}
void setforcefield_(char* forcefield, tinker_fchar_len_t forcefield_cap);
inline void tinker_f_setforcefield(tinker_fchars forcefield) {
    return setforcefield_(forcefield.string, forcefield.capacity);
}
void setkeyword_(int* i, char* keyline, tinker_fchar_len_t keyline_cap);
inline void tinker_f_setkeyword(int* i, tinker_fchars keyline) {
    return setkeyword_(i, keyline.string, keyline.capacity);
}
void setatomtypes_(int* n, int* type);
#define tinker_f_setatomtypes setatomtypes_
void setatomic_(int* n, int* atomic);
#define tinker_f_setatomic setatomic_
void setmass_(int* n, double* mass);
#define tinker_f_setmass setmass_
void setcharge_(int* n, double* charge);
#define tinker_f_setcharge setcharge_
void setconnectivity_(int* n, int* b1, int* b2, int* b3, int* b4);
#define tinker_f_setconnectivity setconnectivity_
void setname_(int* i, char* name, tinker_fchar_len_t name_cap);
inline void tinker_f_setname(int* i, tinker_fchars name) {
    return setname_(i, name.string, name.capacity);
}
void setstory_(int* i, char* story, tinker_fchar_len_t story_cap);
inline void tinker_f_setstory(int* i, tinker_fchars story) {
    return setstory_(i, story.string, story.capacity);
}
void setcoordinates_(int* n, double* x, double* y, double* z);
#define tinker_f_setcoordinates setcoordinates_
void setstep_(int* ncycle);
#define tinker_f_setstep setstep_
void setmdtime_(double* time);
#define tinker_f_setmdtime setmdtime_
void setenergy_(double* energy);
#define tinker_f_setenergy setenergy_
void setgradients_(int* n, double* dx, double* dy, double* dz);
#define tinker_f_setgradients setgradients_
void setvelocity_(int* n, double* vx, double* vy, double* vz);
#define tinker_f_setvelocity setvelocity_
void setacceleration_(int* n, double* ax, double* ay, double* az);
#define tinker_f_setacceleration setacceleration_
void setinduced_(int* n, double* ux, double* uy, double* uz);
#define tinker_f_setinduced setinduced_

// setprm.f
void setprm_();
#define tinker_f_setprm setprm_

// settle.f
void settle_(double* dt, double* xold, double* yold, double* zold);
#define tinker_f_settle settle_
void settle2_(double* dt);
#define tinker_f_settle2 settle2_
void settleg_(double* derivs);
#define tinker_f_settleg settleg_
void solve3_(double* a, double* b, double* p);
#define tinker_f_solve3 solve3_
void watfour_(double* dt);
#define tinker_f_watfour watfour_
void watread_();
#define tinker_f_watread watread_
void watfour2_(double* derivs);
#define tinker_f_watfour2 watfour2_

// shake.f
void shake_(double* xold, double* yold, double* zold);
#define tinker_f_shake shake_
void shakeg_(double* derivs);
#define tinker_f_shakeg shakeg_

// sigmoid.f
double sigmoid_(double* beta, double* x);
#define tinker_f_sigmoid sigmoid_

// simplex.f
void simplex_(int* nvar, int* iter, int* ntest, double* x0, double* y0, double* step, double* toler, double (*fvalue)(double*));
#define tinker_f_simplex simplex_

// sktstuf.f
void sktdyn_(int* istep, double* dt, double* epot);
#define tinker_f_sktdyn sktdyn_
void sktopt_(int* ncycle, double* eopt);
#define tinker_f_sktopt sktopt_
void sktinit_();
#define tinker_f_sktinit sktinit_
void sktkill_();
#define tinker_f_sktkill sktkill_

// sort.f
void sort_(int* n, int* list);
#define tinker_f_sort sort_
void sort2_(int* n, double* list, int* key);
#define tinker_f_sort2 sort2_
void sort3_(int* n, int* list, int* key);
#define tinker_f_sort3 sort3_
void sort4_(int* n, int* list);
#define tinker_f_sort4 sort4_
void sort5_(int* n, int* list, int* m);
#define tinker_f_sort5 sort5_
void sort6_(int* n, char* list, tinker_fchar_len_t list_cap);
inline void tinker_f_sort6(int* n, tinker_fchars list) {
    return sort6_(n, list.string, list.capacity);
}
void sort7_(int* n, char* list, int* key, tinker_fchar_len_t list_cap);
inline void tinker_f_sort7(int* n, tinker_fchars list, int* key) {
    return sort7_(n, list.string, key, list.capacity);
}
void sort8_(int* n, int* list);
#define tinker_f_sort8 sort8_
void sort9_(int* n, double* list);
#define tinker_f_sort9 sort9_
void sort10_(int* n, char* list, tinker_fchar_len_t list_cap);
inline void tinker_f_sort10(int* n, tinker_fchars list) {
    return sort10_(n, list.string, list.capacity);
}

// square.f
void square_(int* n, int* m, double* xlo, double* xhi, double* xc, double* fc, double* gc, double* fjac, double* grdmin, void (*rsdvalue)(int*, int*, double*, double*), void (*lsqwrite)(int*, int*, double*, double*, double*));
#define tinker_f_square square_
void lmstep_(int* n, int* m, double* ga, double* a, int* ipvt, double* xscale, double* qtf, double* stpmax, double* delta, double* amu, int* first, double* sa, int* gauss);
#define tinker_f_lmstep lmstep_
void trust_(int* n, int* m, double* xc, double* fcnorm, double* gc, double* a, int* ipvt, double* sc, double* sa, double* xscale, int* gauss, double* stpmax, double* delta, int* icode, double* xp, double* xpprev, double* fc, double* fp, double* fpnorm, double* fpprev, int* bigstp, int* ncalls, double* xlo, double* xhi, int* nactive, double* stpmin, double* rftol, double* faketol, void (*rsdvalue)(int*, int*, double*, double*));
#define tinker_f_trust trust_

// suffix.f
void suffix_(char* string, char* extension, char* status, tinker_fchar_len_t string_cap, tinker_fchar_len_t extension_cap, tinker_fchar_len_t status_cap);
inline void tinker_f_suffix(tinker_fchars string, tinker_fchars extension, tinker_fchars status) {
    return suffix_(string.string, extension.string, status.string, string.capacity, extension.capacity, status.capacity);
}

// surface.f
void surface_(double* rad, double* weight, double* probe, double* surf, double* asurf);
#define tinker_f_surface surface_
void surface1_(double* rad, double* weight, double* probe, double* surf, double* asurf, double* dsurf);
#define tinker_f_surface1 surface1_

// surfatom.f
void surfatom_(int* ir, double* area, double* radius);
#define tinker_f_surfatom surfatom_
void surfatom1_(int* ir, double* area, double* darea, double* radius);
#define tinker_f_surfatom1 surfatom1_

// switch.f
void switch_(char* mode, tinker_fchar_len_t mode_cap);
inline void tinker_f_switch(tinker_fchars mode) {
    return switch_(mode.string, mode.capacity);
}
void switchc_(double* cut, double* off, double* c0, double* c1, double* c2, double* c3, double* c4, double* c5);
#define tinker_f_switchc switchc_

// tbiasdyn.f
void prttbiashead_(double* dt);
#define tinker_f_prttbiashead prttbiashead_
void tbiasold_(double* dt);
#define tinker_f_tbiasold tbiasold_
int tbiasmatch_(char* fname, tinker_fchar_len_t fname_cap);
inline int tinker_f_tbiasmatch(tinker_fchars fname) {
    return tbiasmatch_(fname.string, fname.capacity);
}
void tbiasdyn_(int* istep);
#define tinker_f_tbiasdyn tbiasdyn_
void tbiasadd_(int* istep, double* lmda, double* b, double* vost);
#define tinker_f_tbiasadd tbiasadd_
void tbiasnbin_(int* nbin);
#define tinker_f_tbiasnbin tbiasnbin_
void tbiaspool_(double* lmda, double* b, double* vost);
#define tinker_f_tbiaspool tbiaspool_
int tbiasbin_(double* lmda, int* nbin);
#define tinker_f_tbiasbin tbiasbin_
void tbiaswin_(double* wkey, int* nwin, double* wl, int* k);
#define tinker_f_tbiaswin tbiaswin_
void tbiasacc_(double* b, double* v, double* kt, int* n, double* s);
#define tinker_f_tbiasacc tbiasacc_
void tbiasmerge_(double* s, double* t, double* kt);
#define tinker_f_tbiasmerge tbiasmerge_
double tbiascw_(double* s, double* kt);
#define tinker_f_tbiascw tbiascw_
void tbiaschange_(double* dc, int* found);
#define tinker_f_tbiaschange tbiaschange_
int tbiashaschg_();
#define tinker_f_tbiashaschg tbiashaschg_
void prttbiaslog_();
#define tinker_f_prttbiaslog prttbiaslog_
void savetbias_();
#define tinker_f_savetbias savetbias_
void tbiascorr_();
#define tinker_f_tbiascorr tbiascorr_
double tbiascval_();
#define tinker_f_tbiascval tbiascval_
void tbiashead_(int* ibias, double* temp, int* intv, double* dt, char* mode, double* ratio, tinker_fchar_len_t mode_cap);
inline void tinker_f_tbiashead(int* ibias, double* temp, int* intv, double* dt, tinker_fchars mode, double* ratio) {
    return tbiashead_(ibias, temp, intv, dt, mode.string, ratio, mode.capacity);
}
void tbiasrow_(int* ibias, int* istep, double* time, double* lmda, double* ebias, double* vost);
#define tinker_f_tbiasrow tbiasrow_
void tbiashdr_(char* fname, double* temp, int* intv, double* dt, char* mode, double* ratio, int* nrec, int* found, tinker_fchar_len_t fname_cap, tinker_fchar_len_t mode_cap);
inline void tinker_f_tbiashdr(tinker_fchars fname, double* temp, int* intv, double* dt, tinker_fchars mode, double* ratio, int* nrec, int* found) {
    return tbiashdr_(fname.string, temp, intv, dt, mode.string, ratio, nrec, found, fname.capacity, mode.capacity);
}
void tbiasrows_(char* fname, int* nrow, int* kstep, double* time, double* lmda, double* ener, double* vost, int* nbad, int* lastbad, char* badrec, tinker_fchar_len_t fname_cap, tinker_fchar_len_t badrec_cap);
inline void tinker_f_tbiasrows(tinker_fchars fname, int* nrow, int* kstep, double* time, double* lmda, double* ener, double* vost, int* nbad, int* lastbad, tinker_fchars badrec) {
    return tbiasrows_(fname.string, nrow, kstep, time, lmda, ener, vost, nbad, lastbad, badrec.string, fname.capacity, badrec.capacity);
}
void tbiassum_(int* n, double* b, double* v, double* kt, double* s);
#define tinker_f_tbiassum tbiassum_
void tbiaslse_(double* xmax, double* xsum, double* ymax, double* ysum, double* kt);
#define tinker_f_tbiaslse tbiaslse_

// tcgstuf.f
void induce0b_();
#define tinker_f_induce0b induce0b_
void indtcga_();
#define tinker_f_indtcga indtcga_
void indtcgb_();
#define tinker_f_indtcgb indtcgb_
void tcg_alphaquad_(double* sum, double* a, double* b);
#define tinker_f_tcg_alphaquad tcg_alphaquad_
void tcg_resource_(int* order);
#define tinker_f_tcg_resource tcg_resource_
void tcg_alpha12_(double* source1, double* source2);
#define tinker_f_tcg_alpha12 tcg_alpha12_
void tcg_alpha22_(double* source1, double* source2, double* result1, double* result2);
#define tinker_f_tcg_alpha22 tcg_alpha22_
void tcg_dotprod_(double* sum, int* n, double* a, double* b);
#define tinker_f_tcg_dotprod tcg_dotprod_
void tcg_ufield_(double* ind, double* inp, double* v3d, double* v3p);
#define tinker_f_tcg_ufield tcg_ufield_
void tcg_t0_(double* ind, double* inp, double* v3d, double* v3p);
#define tinker_f_tcg_t0 tcg_t0_
void tcgswap_(double* uind1, double* uinp1, double* uind2, double* uinp2);
#define tinker_f_tcgswap tcgswap_
void tcg_update_(double* pvec, double* rvec, double* beta);
#define tinker_f_tcg_update tcg_update_

// temper.f
void temper_(double* dt, double* eksum, double* ekin, double* temp);
#define tinker_f_temper temper_
void temper2_(double* dt, double* temp);
#define tinker_f_temper2 temper2_

// tettors.f
void tettors_();
#define tinker_f_tettors tettors_

// tncg.f
void tncg_(char* mode, char* method, int* nvar, double* x0, double* minimum, double* grdmin, double (*fgvalue)(double*, double*), void (*hmatrix)(char*, double*, double*, int*, int*, int*, double*, tinker_fchar_len_t), void (*optsave)(int*, double*, double*), tinker_fchar_len_t mode_cap, tinker_fchar_len_t method_cap);
inline void tinker_f_tncg(tinker_fchars mode, tinker_fchars method, int* nvar, double* x0, double* minimum, double* grdmin, double (*fgvalue)(double*, double*), void (*hmatrix)(char*, double*, double*, int*, int*, int*, double*, tinker_fchar_len_t), void (*optsave)(int*, double*, double*)) {
    return tncg_(mode.string, method.string, nvar, x0, minimum, grdmin, fgvalue, hmatrix, optsave, mode.capacity, method.capacity);
}
void tnsolve_(char* mode, char* method, int* negtest, int* nvar, double* p, double* x0, double* g, double* h, int* h_init, int* h_stop, int* h_index, double* h_diag, int* cycle, int* iter_cg, int* fg_call, double (*fgvalue)(double*, double*), char* status, tinker_fchar_len_t mode_cap, tinker_fchar_len_t method_cap, tinker_fchar_len_t status_cap);
inline void tinker_f_tnsolve(tinker_fchars mode, tinker_fchars method, int* negtest, int* nvar, double* p, double* x0, double* g, double* h, int* h_init, int* h_stop, int* h_index, double* h_diag, int* cycle, int* iter_cg, int* fg_call, double (*fgvalue)(double*, double*), tinker_fchars status) {
    return tnsolve_(mode.string, method.string, negtest, nvar, p, x0, g, h, h_init, h_stop, h_index, h_diag, cycle, iter_cg, fg_call, fgvalue, status.string, mode.capacity, method.capacity, status.capacity);
}
void precond_(char* method, int* iter, int* nvar, double* s, double* r, double* h, int* h_init, int* h_stop, int* h_index, double* h_diag, tinker_fchar_len_t method_cap);
inline void tinker_f_precond(tinker_fchars method, int* iter, int* nvar, double* s, double* r, double* h, int* h_init, int* h_stop, int* h_index, double* h_diag) {
    return precond_(method.string, iter, nvar, s, r, h, h_init, h_stop, h_index, h_diag, method.capacity);
}

// torphase.f
void torphase_(int* ft, double* vt, double* st);
#define tinker_f_torphase torphase_

// torque.f
void torque_(int* i, double* trq, double* frcx, double* frcy, double* frcz, double* de);
#define tinker_f_torque torque_
void torqvir_(int* i, double* frcx, double* frcy, double* frcz, double* vir);
#define tinker_f_torqvir torqvir_

// torsions.f
void torsions_();
#define tinker_f_torsions torsions_

// trimtext.f
int trimtext_(char* string, tinker_fchar_len_t string_cap);
inline int tinker_f_trimtext(tinker_fchars string) {
    return trimtext_(string.string, string.capacity);
}
void trimhead_(char* string, tinker_fchar_len_t string_cap);
inline void tinker_f_trimhead(tinker_fchars string) {
    return trimhead_(string.string, string.capacity);
}
void justify_(char* string, tinker_fchar_len_t string_cap);
inline void tinker_f_justify(tinker_fchars string) {
    return justify_(string.string, string.capacity);
}
void upcase_(char* string, tinker_fchar_len_t string_cap);
inline void tinker_f_upcase(tinker_fchars string) {
    return upcase_(string.string, string.capacity);
}
void lowcase_(char* string, tinker_fchar_len_t string_cap);
inline void tinker_f_lowcase(tinker_fchars string) {
    return lowcase_(string.string, string.capacity);
}

// tritors.f
void tritors_();
#define tinker_f_tritors tritors_

// ttgrid.f
void ttread_(int* nline, char* line, int* i, int* nxy, double* tx, double* ty, double* tf, int* last, int* done, tinker_fchar_len_t line_cap);
inline void tinker_f_ttread(int* nline, tinker_fchars line, int* i, int* nxy, double* tx, double* ty, double* tf, int* last, int* done) {
    return ttread_(nline, line.string, i, nxy, tx, ty, tf, last, done, line.capacity);
}
void ttsort_(int* nxy, double* tx, double* ty, double* tf, int* nx, int* ny, int* regular);
#define tinker_f_ttsort ttsort_
void ttfind_(int* n, double* list, double* value, int* pos);
#define tinker_f_ttfind ttfind_
void ttcheck_(char* rname, char* record, int* nx0, int* ny0, int* nx, int* ny, double* gx, double* gy, int* regular, int* span, tinker_fchar_len_t rname_cap, tinker_fchar_len_t record_cap);
inline void tinker_f_ttcheck(tinker_fchars rname, tinker_fchars record, int* nx0, int* ny0, int* nx, int* ny, double* gx, double* gy, int* regular, int* span) {
    return ttcheck_(rname.string, record.string, nx0, ny0, nx, ny, gx, gy, regular, span, rname.capacity, record.capacity);
}
void ttfit_(char* rname, int* nx, int* ny, double* gx, double* gy, double* gf, double* gfx, double* gfy, double* gfxy, tinker_fchar_len_t rname_cap);
inline void tinker_f_ttfit(tinker_fchars rname, int* nx, int* ny, double* gx, double* gy, double* gf, double* gfx, double* gfy, double* gfxy) {
    return ttfit_(rname.string, nx, ny, gx, gy, gf, gfx, gfy, gfxy, rname.capacity);
}
void ttval_(int* nx, int* ny, double* gx, double* gy, double* gf, double* gfx, double* gfy, double* gfxy, double* value1, double* value2, double* e, double* dedv1, double* dedv2);
#define tinker_f_ttval ttval_
void ttbitor_(int* ia, int* ib, int* ic, int* id, int* ie, int* chiral, int* nx, int* ny, double* gx, double* gy, double* gf, double* gfx, double* gfy, double* gfxy, double* e, double* ded, double* vt, double* angle1, double* angle2, int* done);
#define tinker_f_ttbitor ttbitor_
void bitorfind_(int* iat, int* ibt, int* dir);
#define tinker_f_bitorfind bitorfind_
void ttsum_(int* nx, int* ny, double* gx, double* gy, double* gf, double* fsum, int* hash);
#define tinker_f_ttsum ttsum_
void ttkey_(int* ia, char* pt1, char* pt2, tinker_fchar_len_t pt1_cap, tinker_fchar_len_t pt2_cap);
inline void tinker_f_ttkey(int* ia, tinker_fchars pt1, tinker_fchars pt2) {
    return ttkey_(ia, pt1.string, pt2.string, pt1.capacity, pt2.capacity);
}

// unionball.f
void unionball_(int* n, double* x, double* y, double* z, double* rad, double* weight, double* probe, int* doderiv, int* dovol, double* surf, double* vol, double* asurf, double* avol, double* dsurf, double* dvol);
#define tinker_f_unionball unionball_
void setunion_(int* nsphere, double* coords, double* radii);
#define tinker_f_setunion setunion_
void regular3_(int* nredund, int* redlist);
#define tinker_f_regular3 regular3_
void alfcx_(double* alpha, int* nred, int* redlist);
#define tinker_f_alfcx alfcx_
void readjust_sphere_(int* nsphere, int* nredund, int* redlist);
#define tinker_f_readjust_sphere readjust_sphere_
void ball_surf_(double* coef, double* wsurf, double* surf, double* ballwsurf);
#define tinker_f_ball_surf ball_surf_
void ball_vol_(double* coef, double* wsurf, double* wvol, double* surf, double* vol, double* ballwsurf, double* ballwvol);
#define tinker_f_ball_vol ball_vol_
void ball_dsurf_(double* coef, double* wsurf, double* surf, double* ballwsurf, double* dsurf_coord);
#define tinker_f_ball_dsurf ball_dsurf_
void ball_dvol_(double* coef, double* wsurf, double* wvol, double* surf, double* vol, double* ballwsurf, double* ballwvol, double* dsurf_coord, double* dvol_coord);
#define tinker_f_ball_dvol ball_dvol_
void alf_tetra_(double* a, double* b, double* c, double* d, double* ra, double* rb, double* rc, double* rd, int* iflag, double* alpha);
#define tinker_f_alf_tetra alf_tetra_
void alf_trig_(double* a, double* b, double* c, double* d, double* e, double* ra, double* rb, double* rc, double* rd, double* re, int* ie, int* irad, int* iattach, double* alpha);
#define tinker_f_alf_trig alf_trig_
void alf_edge_(double* a, double* b, double* ra, double* rb, double* cg, int* ncheck, int* chklist, int* irad, int* iattach, double* alpha);
#define tinker_f_alf_edge alf_edge_
void edge_radius_(double* a, double* b, double* ra, double* rb, double* dab, double* sab, double* tab, int* testr, double* alpha);
#define tinker_f_edge_radius edge_radius_
void edge_attach_(double* a, double* b, double* c, double* ra, double* rb, double* rc, double* dab, double* sab, double* tab, int* testa);
#define tinker_f_edge_attach edge_attach_
void triangle_attach_(double* a, double* b, double* c, double* d, double* ra, double* rb, double* rc, double* rd, double* s, double* t, double* dabc, int* testa);
#define tinker_f_triangle_attach triangle_attach_
void triangle_radius_(double* a, double* b, double* c, double* ra, double* rb, double* rc, double* s, double* t, double* dabc, int* testr, double* alpha);
#define tinker_f_triangle_radius triangle_radius_
void vertex_attach_(double* a, double* b, double* ra, double* rb, int* testa, int* testb);
#define tinker_f_vertex_attach vertex_attach_
void locate_jw_(int* iseed, int* ival, int* tetra_loc, int* iredund);
#define tinker_f_locate_jw locate_jw_
void inside_tetra_jw_(int* p, int* a, int* b, int* c, int* d, int* iorient, int* inside, int* redund, int* ifail);
#define tinker_f_inside_tetra_jw inside_tetra_jw_
void regular_convex_(int* a, int* b, int* c, int* p, int* o, int* itest_abcp, int* regular, int* convex, int* test_abpo, int* test_bcpo, int* test_capo);
#define tinker_f_regular_convex regular_convex_
void missinf_sign_(int* i, int* j, int* k, int* m, int* sign);
#define tinker_f_missinf_sign missinf_sign_
void valsort2_(int* a, int* b, int* ia, int* ib, int* iswap);
#define tinker_f_valsort2 valsort2_
void valsort3_(int* a, int* b, int* c, int* ia, int* ib, int* ic, int* iswap);
#define tinker_f_valsort3 valsort3_
void valsort4_(int* a, int* b, int* c, int* d, int* ia, int* ib, int* ic, int* id, int* iswap);
#define tinker_f_valsort4 valsort4_
void valsort5_(int* a, int* b, int* c, int* d, int* e, int* ia, int* ib, int* ic, int* id, int* ie, int* iswap);
#define tinker_f_valsort5 valsort5_
void flipjw_(int* tetra_last);
#define tinker_f_flipjw flipjw_
void flipjw_1_4_(int* ipoint, int* itetra, int* tetra_last);
#define tinker_f_flipjw_1_4 flipjw_1_4_
void define_facet_(int* itetra, int* jtetra, int* idx_o, int* facei, int* facej);
#define tinker_f_define_facet define_facet_
void find_tetra_(int* itetra, int* idx_c, int* a, int* b, int* o, int* ifind, int* tetra_loc, int* idx_a, int* idx_b);
#define tinker_f_find_tetra find_tetra_
void flipjw_2_3_(int* itetra, int* jtetra, int* vertices, int* facei, int* facej, int* test_abpo, int* test_bcpo, int* test_capo, int* ierr, int* tetra_last);
#define tinker_f_flipjw_2_3 flipjw_2_3_
void flipjw_3_2_(int* itetra, int* jtetra, int* ktetra, int* vertices, int* edgei, int* edgej, int* edgek, int* test_bcpo, int* test_acpo, int* ierr, int* tetra_last);
#define tinker_f_flipjw_3_2 flipjw_3_2_
void flipjw_4_1_(int* itetra, int* jtetra, int* ktetra, int* ltetra, int* vertices, int* idp, int* jdp, int* kdp, int* ldp, int* test_acpo, int* ierr, int* tetra_last);
#define tinker_f_flipjw_4_1 flipjw_4_1_
void remove_inf_();
#define tinker_f_remove_inf remove_inf_
void mark_zero_(int* itetra, int* ivertex);
#define tinker_f_mark_zero mark_zero_
void peel_(int* ntry);
#define tinker_f_peel peel_
void tetra_vol_(double* crdball, int* ia, int* ib, int* ic, int* id, double* vol);
#define tinker_f_tetra_vol tetra_vol_
void sort4_sign_(int* list, int* index, int* nswap, int* n);
#define tinker_f_sort4_sign sort4_sign_
void reorder_tetra_(int* iflag);
#define tinker_f_reorder_tetra reorder_tetra_
void find_edges_(int* nedge, int* edges);
#define tinker_f_find_edges find_edges_
void find_all_edges_(int* nedge, int* edges);
#define tinker_f_find_all_edges find_all_edges_
void get_coord2_(int* ia, int* ja, double* a, double* b, double* ra, double* rb, double* cg);
#define tinker_f_get_coord2 get_coord2_
void get_coord4_(int* ia, int* ja, int* ka, int* la, double* a, double* b, double* c, double* d, double* ra, double* rb, double* rc, double* rd, double* cg);
#define tinker_f_get_coord4 get_coord4_
void get_coord5_(int* ia, int* ja, int* ka, int* la, int* ma, double* a, double* b, double* c, double* d, double* e, double* ra, double* rb, double* rc, double* rd, double* re, double* cg);
#define tinker_f_get_coord5 get_coord5_
void resize_tet_();
#define tinker_f_resize_tet resize_tet_
void hpsort_three_(double* ra, int* index, int* n);
#define tinker_f_hpsort_three hpsort_three_
int comp3_(double* a, double* b);
#define tinker_f_comp3 comp3_
void hpsort_two_int_(int* ra, int* n);
#define tinker_f_hpsort_two_int hpsort_two_int_
int comp2_(int* a, int* b);
#define tinker_f_comp2 comp2_
void distance2_(double* crdball, int* n1, int* n2, double* dist);
#define tinker_f_distance2 distance2_
void plane_dist_(double* ra2, double* rb2, double* rab2, double* lambda);
#define tinker_f_plane_dist plane_dist_
void twosphere_surf_(double* ra, double* ra2, double* rb, double* rb2, double* rab, double* rab2, double* surfa, double* surfb);
#define tinker_f_twosphere_surf twosphere_surf_
void twosphere_vol_(double* ra, double* ra2, double* rb, double* rb2, double* rab, double* rab2, double* surfa, double* surfb, double* vola, double* volb);
#define tinker_f_twosphere_vol twosphere_vol_
void threesphere_surf_(double* ra, double* rb, double* rc, double* ra2, double* rb2, double* rc2, double* rab, double* rac, double* rbc, double* rab2, double* rac2, double* rbc2, double* surfa, double* surfb, double* surfc);
#define tinker_f_threesphere_surf threesphere_surf_
void threesphere_vol_(double* ra, double* rb, double* rc, double* ra2, double* rb2, double* rc2, double* rab, double* rac, double* rbc, double* rab2, double* rac2, double* rbc2, double* surfa, double* surfb, double* surfc, double* vola, double* volb, double* volc);
#define tinker_f_threesphere_vol threesphere_vol_
void triangle_surf_(double* a, double* b, double* c, double* rab, double* rac, double* rbc, double* rab2, double* rac2, double* rbc2, double* ra, double* rb, double* rc, double* ra2, double* rb2, double* rc2, double* surfa, double* surfb, double* surfc);
#define tinker_f_triangle_surf triangle_surf_
void triangle_vol_(double* a, double* b, double* c, double* rab, double* rac, double* rbc, double* rab2, double* rac2, double* rbc2, double* ra, double* rb, double* rc, double* ra2, double* rb2, double* rc2, double* surfa, double* surfb, double* surfc, double* vola, double* volb, double* volc);
#define tinker_f_triangle_vol triangle_vol_
void tetra_voronoi_(double* ra2, double* rb2, double* rc2, double* rd2, double* rab, double* rac, double* rad, double* rbc, double* rbd, double* rcd, double* rab2, double* rac2, double* rad2, double* rbc2, double* rbd2, double* rcd2, double* cos_ang, double* sin_ang, double* vola, double* volb, double* volc, double* vold);
#define tinker_f_tetra_voronoi tetra_voronoi_
void twosphere_dsurf_(double* ra, double* ra2, double* rb, double* rb2, double* rab, double* rab2, double* surfa, double* surfb, double* dsurfa, double* dsurfb, int* option);
#define tinker_f_twosphere_dsurf twosphere_dsurf_
void twosphere_dvol_(double* ra, double* ra2, double* rb, double* rb2, double* rab, double* rab2, double* surfa, double* surfb, double* vola, double* volb, double* dsurfa, double* dsurfb, double* dvola, double* dvolb, int* option);
#define tinker_f_twosphere_dvol twosphere_dvol_
void threesphere_dsurf_(double* ra, double* rb, double* rc, double* ra2, double* rb2, double* rc2, double* rab, double* rac, double* rbc, double* rab2, double* rac2, double* rbc2, double* surfa, double* surfb, double* surfc, double* dsurfa, double* dsurfb, double* dsurfc, int* option);
#define tinker_f_threesphere_dsurf threesphere_dsurf_
void threesphere_dvol_(double* ra, double* rb, double* rc, double* ra2, double* rb2, double* rc2, double* rab, double* rac, double* rbc, double* rab2, double* rac2, double* rbc2, double* surfa, double* surfb, double* surfc, double* vola, double* volb, double* volc, double* dsurfa, double* dsurfb, double* dsurfc, double* dvola, double* dvolb, double* dvolc, int* option);
#define tinker_f_threesphere_dvol threesphere_dvol_
void tetra_voronoi_der_(double* ra2, double* rb2, double* rc2, double* rd2, double* rab, double* rac, double* rad, double* rbc, double* rbd, double* rcd, double* rab2, double* rac2, double* rad2, double* rbc2, double* rbd2, double* rcd2, double* cos_ang, double* sin_ang, double* deriv, double* vola, double* volb, double* volc, double* vold, double* dvola, double* dvolb, double* dvolc, double* dvold, int* option);
#define tinker_f_tetra_voronoi_der tetra_voronoi_der_
void update_deriv_(double* dsurf, double* dera, double* derb, double* derc, double* coefa, double* coefb, double* coefc, double* coef, int* idx1, int* idx2, int* idx3);
#define tinker_f_update_deriv update_deriv_
void tetra_dihed_(double* r12sq, double* r13sq, double* r14sq, double* r23sq, double* r24sq, double* r34sq, double* angle, double* cosine, double* sine);
#define tinker_f_tetra_dihed tetra_dihed_
void tetra_3dihed_cos_(double* r12sq, double* r13sq, double* r14sq, double* r23sq, double* r24sq, double* r34sq, double* cosine);
#define tinker_f_tetra_3dihed_cos tetra_3dihed_cos_
void tetra_dihed_der_(double* r12sq, double* r13sq, double* r14sq, double* r23sq, double* r24sq, double* r34sq, double* angle, double* cosine, double* sine, double* deriv);
#define tinker_f_tetra_dihed_der tetra_dihed_der_
void tetra_dihed_der3_(double* r12sq, double* r13sq, double* r14sq, double* r23sq, double* r24sq, double* r34sq, double* angle, double* cosine, double* sine, double* deriv, int* option);
#define tinker_f_tetra_dihed_der3 tetra_dihed_der3_
void tetra_3dihed_dcos_(double* r12sq, double* r13sq, double* r14sq, double* r23sq, double* r24sq, double* r34sq, double* cosine, double* deriv, int* option);
#define tinker_f_tetra_3dihed_dcos tetra_3dihed_dcos_
void truncate_real_(double* x_in, double* x_out, int* ndigit);
#define tinker_f_truncate_real truncate_real_
void crossvect_(double* u1, double* u2, double* u3);
#define tinker_f_crossvect crossvect_
void dotvect_(double* u1, double* u2, double* dot);
#define tinker_f_dotvect dotvect_
void normvect_(double* u1, double* norm);
#define tinker_f_normvect normvect_
void diffvect_(double* u1, double* u2, double* u3);
#define tinker_f_diffvect diffvect_
void minor5_(double* crdball, double* radball, int* a, int* b, int* c, int* d, int* e, int* result);
#define tinker_f_minor5 minor5_
void deter5_(double* det, double* r11, double* r12, double* r13, double* r14, double* r21, double* r22, double* r23, double* r24, double* r31, double* r32, double* r33, double* r34, double* r41, double* r42, double* r43, double* r44, double* r51, double* r52, double* r53, double* r54, int* isign);
#define tinker_f_deter5 deter5_
void minor4_(double* crdball, int* a, int* b, int* c, int* d, int* result);
#define tinker_f_minor4 minor4_
void minor4x_(double* crdball, int* a, int* b, int* c, int* d, int* result);
#define tinker_f_minor4x minor4x_
void deter4_(double* det, double* r11, double* r12, double* r13, double* r21, double* r22, double* r23, double* r31, double* r32, double* r33, double* r41, double* r42, double* r43, int* isign);
#define tinker_f_deter4 deter4_
void minor3_(double* crdball, int* a, int* b, int* c, int* i1, int* i2, int* result);
#define tinker_f_minor3 minor3_
void deter3_(double* det, double* r11, double* r12, double* r21, double* r22, double* r31, double* r32, int* isign);
#define tinker_f_deter3 deter3_
void minor2_(double* crdball, int* a, int* b, int* ia, int* result);
#define tinker_f_minor2 minor2_
void deter2_(double* det, double* r11, double* r12, int* isign);
#define tinker_f_deter2 deter2_
double padd_(double* r1, double* r2);
#define tinker_f_padd padd_
double psub_(double* r1, double* r2);
#define tinker_f_psub psub_
void build_weight_(double* x, double* y, double* z, double* r, double* w);
#define tinker_f_build_weight build_weight_
void addbogus_(double* bcoord, double* brad);
#define tinker_f_addbogus addbogus_
void tetra_volume_(double* r12sq, double* r13sq, double* r14sq, double* r23sq, double* r24sq, double* r34sq, double* vol);
#define tinker_f_tetra_volume tetra_volume_

// uniquetyp.f
void uniquetyp_();
#define tinker_f_uniquetyp uniquetyp_
void velunique_();
#define tinker_f_velunique velunique_

// unitcell.f
void unitcell_();
#define tinker_f_unitcell unitcell_

// verlet.f
void verlet_(int* istep, double* dt);
#define tinker_f_verlet verlet_

// version.f
void version_(char* string, char* status, tinker_fchar_len_t string_cap, tinker_fchar_len_t status_cap);
inline void tinker_f_version(tinker_fchars string, tinker_fchars status) {
    return version_(string.string, status.string, string.capacity, status.capacity);
}

// volume.f
void volume_(double* rad, double* weight, double* probe, double* surf, double* vol, double* asurf, double* avol);
#define tinker_f_volume volume_
void volume1_(double* rad, double* weight, double* probe, double* surf, double* vol, double* asurf, double* avol, double* dsurf, double* dvol);
#define tinker_f_volume1 volume1_

// xyzatm.f
void xyzatm_(int* i, int* ia, double* bond, int* ib, double* angle1, int* ic, double* angle2, int* chiral);
#define tinker_f_xyzatm xyzatm_

// zatom.f
void zatom_(int* bionum, double* bond, double* angle, double* dihed, int* iz1, int* iz2, int* iz3, int* iz4);
#define tinker_f_zatom zatom_

#ifdef __cplusplus
}
#endif
