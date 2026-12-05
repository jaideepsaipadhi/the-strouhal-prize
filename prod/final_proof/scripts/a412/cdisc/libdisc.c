/* 518: C stepper for integ5 (Galerkin stream function, gal element basis, IMEX SDC with LU trick).
   Input: binary file written by integ5.py EXPORT=... ; output: the M Lobatto node states of the last step (same layout as SAVEW).
   build: gcc -O3 -march=native -o integ5c integ5c.c -l:libfftw3.so.3 -lm
   usage: integ5c in.bin out.bin */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <time.h>
typedef double complex cplx;
typedef struct fftw_plan_s *fftw_plan;
extern fftw_plan fftw_plan_many_dft_c2r(int, const int *, int, cplx *, const int *, int, int, double *, const int *, int, int, unsigned);
extern fftw_plan fftw_plan_many_dft_r2c(int, const int *, int, double *, const int *, int, int, cplx *, const int *, int, int, unsigned);
extern void fftw_execute_dft_c2r(const fftw_plan, cplx *, double *);
extern void fftw_execute_dft_r2c(const fftw_plan, double *, cplx *);
#define FFTW_ESTIMATE (1U << 6)

static double SPS = 0, SPR0 = 1e9, SPR1 = 1e9;
static long nb, nq, MM, NTG, KO, M, K, NST, ND, NM, NH, KB; static long *CID; static long NF = 0, *KF; static double *FRe, *FIm;

static double Om, nu, H, *tau, *Q, *QD, *QE, *dv, *ri, *Bd[4], *Pw, *Cre, *Cim;
static long NFS = 0; static double *FSre, *FSim, FS_H; /* 565: per-step sampled forcing */
static cplx *fcache[8]; static double ftimes[8]; static int nfc = 0, fnext = 0;
static cplx *force_at(double t) {
    for (int c = 0; c < nfc; c++) if (ftimes[c] == t) return fcache[c];
    int c = fnext; fnext = (fnext + 1) % 8; if (nfc < 8) { nfc++; fcache[c] = malloc(nq * NM * sizeof(cplx)); }
    ftimes[c] = t; cplx *o = fcache[c]; memset(o, 0, nq * NM * sizeof(cplx)); long S = nq * NM;
    for (long j = 0; j < NF; j++) { cplx e = cexp(I * (double)KF[j] * Om * t); const double *a = FRe + j * S, *b = FIm + j * S; for (long i = 0; i < S; i++) o[i] += (a[i] + I * b[i]) * e; }
    return o; }
static fftw_plan pc2r, pr2c;
static cplx *spec; static double *phys;   /* work: nq x NH spectral, nq x NTG physical */

static double *rd(FILE *f, long n) { double *a = malloc(n * sizeof(double)); if (fread(a, sizeof(double), n, f) != (size_t)n) { fprintf(stderr, "short read\n"); exit(1); } return a; }

/* y: nb x NM complex.  P = B y : nq x NM */

/* banded SPD (lower storage LB[i*(KB+1)+k] = A[i][i-k]) */
static double *LMf, *LDf, *Ab, *Mb;
static long *PIV = NULL; static double *SV = NULL;   /* 566 CVEC: per-m pivot and elimination vector, y_p = s.y */
static double QSGN = 0; static long M0Q = -1; static double M0V1 = 0;
static int FR0 = 0, M0S = 0; static double M0SG = 1.0;   /* 775: sign/scale of the implicit Oseen vertex row for m=0 under M0S */   /* 580 M0S: m=0 slope pivot (u_theta(R) data) + row B and Mass bdry term on the free vertex test */
#define BIX(m) (((m) == 0 && M0S) ? PIV[1] : PIV[m])   /* 576: m=0 fully free (gal: flux dof psi_0(R) free, row B at m=0) */
static void Tt(cplx *w, long m) { if (FR0 && m == 0) return; if (!PIV) { if (CID[m] >= 0) w[CID[m]] = 0; return; } long p = PIV[m]; const double *s = SV + m * nb; cplx wp = w[p]; for (long j = 0; j < nb; j++) if (s[j] != 0) w[j] += s[j] * wp; w[p] = 0; }
/* 568 GBC: affine m=0 condition y_p(t) = a(t) (prescribed u_theta(RO)), table a_n at t = n H, linear interpolation */
/* 574 OSEEN=R: Oseen row B (gal's vorticity closure, leading order, frequency-free): omega_r = lam (cos th - 1) omega, lam = 1/(2 nu).
   Enters the weak form as nu R <(omega_r + (m/R) omega), phi>_R : diagonal part c_m v0 lapR^T (c_m = m - R/(2 nu)) implicit via Sherman-Morrison,
   m+-1 part (R/4)(omega_{m-1}+omega_{m+1})(R) v0 explicit. m = 0: row p (psi(R) gauge) eliminated -> no boundary test (as gal: m=0 flux row free). */
static int OSE = 0; static double OSU = 1.0; static double OSR = 0, *LRg = NULL, V0P = 0, *ZU = NULL, *WV = NULL, *GZ = NULL, *ZM = NULL, *GM = NULL;   /* + outflow term -omega_t (mu = lam + s/(2 nu lam)): Mass += -nu R v0 lapR^T */
static inline void msm(cplx *x, long m) { if (!OSE || (m == 0 && !FR0 && !M0S)) return; const double *zm = ZM + m * nb, *wv = WV + m * nb; cplx a = 0; for (long j = 0; j < nb; j++) a += wv[j] * x[j]; cplx al = a / (1.0 + GM[m]); for (long j = 0; j < nb; j++) x[j] -= al * zm[j]; }
/* 575 ABC: affine row A for m>=1, y_p = s.y + q_m(t) (q table per step, all m; m=0 column ignored) -> induced field of exterior vorticity */
static long NAB = 0; static cplx *QAB = NULL; static cplx QN[4096];
static cplx qa(long m, double t) { double u = t / H; long j = (long)floor(u); double w = u - j; if (j < 0) { j = 0; w = 0; } if (j >= NAB - 1) { j = NAB - 2; w = 1; } return (1 - w) * QAB[j * NM + m] + w * QAB[(j + 1) * NM + m]; }
static cplx qd(long m, double t) { double u = t / H; long j = (long)floor(u + 1e-9); if (j < 0) j = 0; if (j >= NAB - 1) j = NAB - 2; return (QAB[(j + 1) * NM + m] - QAB[j * NM + m]) / H; }
/* 576 BBC: row-B inhomogeneity g_m(t) (= strip omega_r - X omega on the strip arc), explicit: rhs_p += nu R v0p g_m */
static long NBB = 0; static cplx *QBB = NULL;
static cplx qb(long m, double t) { double u = t / H; long j = (long)floor(u); double w = u - j; if (j < 0) { j = 0; w = 0; } if (j >= NBB - 1) { j = NBB - 2; w = 1; } return (1 - w) * QBB[j * NM + m] + w * QBB[(j + 1) * NM + m]; }
/* 586 M0FIX: m=0 trajectory prescribed (from the 1D u_theta solver): table (NFX x nb) at t = nH */
static long NFX = 0; static cplx *M0T = NULL;
static void m0at(double t, cplx *x) { double u = t / H; long j = (long)floor(u); double w = u - j; if (j < 0) { j = 0; w = 0; } if (j >= NFX - 1) { j = NFX - 2; w = 1; } for (long i = 0; i < nb; i++) x[i] = (1 - w) * M0T[j * nb + i] + w * M0T[(j + 1) * nb + i]; }
static void m0dot(double t, cplx *x) { double u = t / H; long j = (long)floor(u + 1e-9); if (j < 0) j = 0; if (j >= NFX - 1) j = NFX - 2; for (long i = 0; i < nb; i++) x[i] = (M0T[(j + 1) * nb + i] - M0T[j * nb + i]) / H; }
static double TNODE = 0;
static long NGB = 0; static cplx *GBA = NULL; static cplx GA_NODE = 0;
static cplx ga(double t) { double u = t / H; long j = (long)floor(u); double w = u - j; if (j < 0) { j = 0; w = 0; } if (j >= NGB - 1) { j = NGB - 2; w = 1; } return (1 - w) * GBA[j] + w * GBA[j + 1]; }
static cplx gadot(double t) { double u = t / H; long j = (long)floor(u + 1e-9); if (j < 0) j = 0; if (j >= NGB - 1) j = NGB - 2; return (GBA[j + 1] - GBA[j]) / H; }
static double bget(const double *B, long i, long j) { if (i < j) { long t_ = i; i = j; j = t_; } return (i - j <= KB) ? B[i * (KB + 1) + (i - j)] : 0.0; }
static double bget(const double *B, long i, long j);
static void ab_sub(cplx *w, long m, double dnu, cplx q) {   /* w (already reduced by Tt) -= T^T X e_p q */
    long p = PIV[m]; const double *sv = SV + m * nb; const double *Mm = Mb + m * nb * (KB + 1), *Am = Ab + m * nb * (KB + 1);
    double colp_p = bget(Mm, p, p) + dnu * bget(Am, p, p);
    if (OSE) colp_p += (-nu * OSR / OSU + dnu * (m - OSU * OSR / (2 * nu))) * V0P * LRg[m * nb + p];
    for (long j = 0; j < nb; j++) { if (j == p) continue; double c = bget(Mm, j, p) + dnu * bget(Am, j, p); w[j] -= (c + sv[j] * colp_p) * q; }
}
static void fill(cplx *x, long m) { if (!PIV || (FR0 && m == 0)) return; long p = PIV[m]; const double *s = SV + m * nb; cplx a = 0; for (long j = 0; j < nb; j++) if (s[j] != 0) a += s[j] * x[j]; x[p] = a; }   /* per m: Mass factor, per (m,d) factor, A band, Mass band */
static void dense2band(const double *A, double *B, long cidx) {
    for (long i = 0; i < nb; i++) for (long k = 0; k <= KB; k++) { long j = i - k; double v = (j >= 0) ? A[i * nb + j] : 0.0;
        if (cidx >= 0 && (i == cidx || j == cidx)) v = (i == j) ? 1.0 : 0.0; B[i * (KB + 1) + k] = v; }
}
static void bchol(double *B) {
    for (long j = 0; j < nb; j++) { double s = B[j * (KB + 1)]; for (long k = 1; k <= KB && j - k >= 0; k++) s -= B[j * (KB + 1) + k] * B[j * (KB + 1) + k];
        if (s <= 0) { fprintf(stderr, "chol fail %ld %g\n", j, s); exit(1); } double d = sqrt(s); B[j * (KB + 1)] = d;
        for (long i = j + 1; i <= j + KB && i < nb; i++) { double t = B[i * (KB + 1) + (i - j)];
            for (long k = 1; i - j + k <= KB && j - k >= 0; k++) t -= B[i * (KB + 1) + (i - j + k)] * B[j * (KB + 1) + k];
            B[i * (KB + 1) + (i - j)] = t / d; } }
}
static void bsolve(const double *B, cplx *x) {   /* L L^T x = b in place */
    for (long i = 0; i < nb; i++) { cplx s = x[i]; for (long k = 1; k <= KB && i - k >= 0; k++) s -= B[i * (KB + 1) + k] * x[i - k]; x[i] = s / B[i * (KB + 1)]; }
    for (long i = nb - 1; i >= 0; i--) { cplx s = x[i]; for (long k = 1; k <= KB && i + k < nb; k++) s -= B[(i + k) * (KB + 1) + k] * x[i + k]; x[i] = s / B[i * (KB + 1)]; }
}
static void bmatvec(const double *B, const cplx *x, cplx *y) {   /* symmetric band */
    for (long i = 0; i < nb; i++) { cplx s = B[i * (KB + 1)] * x[i]; for (long k = 1; k <= KB; k++) { if (i - k >= 0) s += B[i * (KB + 1) + k] * x[i - k]; if (i + k < nb) s += B[(i + k) * (KB + 1) + k] * x[i + k]; } y[i] = s; }
}
static void gather(const cplx *y, long m, cplx *v) { for (long i = 0; i < nb; i++) v[i] = y[i * NM + m]; }
static void scatter(const cplx *v, long m, cplx *y) { for (long i = 0; i < nb; i++) y[i * NM + m] = v[i]; }
static void bmul(const double *B, const cplx *y, cplx *P) {
    #pragma omp parallel for schedule(static)
    for (long q = 0; q < nq; q++) { cplx *pq = P + q * NM; memset(pq, 0, NM * sizeof(cplx));
        const double *bq = B + q * nb;
        for (long n = 0; n < nb; n++) { double b = bq[n]; if (b == 0.0) continue; const cplx *yn = y + n * NM; for (long m = 0; m < NM; m++) pq[m] += b * yn[m]; } }
}
/* spectral (nq x NM, m >= 0) -> physical (nq x NTG) into out */
static void tophys(const cplx *C, double *out) {
    for (long q = 0; q < nq; q++) { cplx *s = spec + q * NH; memset(s, 0, NH * sizeof(cplx)); memcpy(s, C + q * NM, NM * sizeof(cplx)); }
    fftw_execute_dft_c2r(pc2r, spec, out);
}
static double *bgc[4]; static double *bgcache[8][4]; static double bgtimes[8]; static int nbgc = 0, bgnext = 0;
static void bg_at(double t) {
    long sz = nq * NTG;
    for (int c = 0; c < nbgc; c++) if (bgtimes[c] == t) { for (int j = 0; j < 4; j++) bgc[j] = bgcache[c][j]; return; }
    int c = bgnext; bgnext = (bgnext + 1) % 8; if (nbgc < 8) { nbgc++; for (int j = 0; j < 4; j++) bgcache[c][j] = malloc(sz * sizeof(double)); }
    bgtimes[c] = t; for (int j = 0; j < 4; j++) bgc[j] = bgcache[c][j];
    for (int j = 0; j < 4; j++) { double *o = bgc[j]; memset(o, 0, sz * sizeof(double));
        for (long k = 0; k <= KO; k++) { double c = cos(k * Om * t), s = sin(k * Om * t); const double *ar = Cre + (k * 4 + j) * sz, *ai = Cim + (k * 4 + j) * sz;
            for (long i = 0; i < sz; i++) o[i] += ar[i] * c - ai[i] * s; } }
}
static cplx *P[4], *om, *omr, *tmp; static double *f1, *f2, *f3, *f4, *Nph;
/* Fexp: out = Minv (-<N(y,t), phi>) */
static void Fexp(const cplx *y, double t, cplx *out) {
    for (int d = 0; d < 4; d++) bmul(Bd[d], y, P[d]);
    for (long q = 0; q < nq; q++) { double r1 = ri[q], r2 = r1 * r1, r3 = r2 * r1;
        for (long m = 0; m < NM; m++) { long i = q * NM + m; double m2 = (double)(m * m);
            om[i] = -(P[2][i] + P[1][i] * r1 - m2 * P[0][i] * r2);
            omr[i] = -(P[3][i] + P[2][i] * r1 - P[1][i] * r2 - m2 * P[1][i] * r2 + 2 * m2 * P[0][i] * r3); } }
    bg_at(t); long sz = nq * NTG;
    tophys(omr, f1);
    for (long i = 0; i < nq * NM; i++) tmp[i] = I * (double)(i % NM) * om[i] * ri[i / NM]; tophys(tmp, f2);
    for (long i = 0; i < nq * NM; i++) tmp[i] = I * (double)(i % NM) * P[0][i] * ri[i / NM]; tophys(tmp, f3);
    tophys(P[1], f4);
    { static int noom = -1; if (noom < 0) noom = getenv("NOOM") ? 1 : 0;
      for (long i = 0; i < sz; i++) Nph[i] = bgc[0][i] * f1[i] + bgc[1][i] * f2[i] + (noom ? 0.0 : f3[i] * bgc[2][i] - f4[i] * bgc[3][i]); 
      { static int nl = -1; if (nl < 0) nl = getenv("NONLIN") ? 1 : 0; if (nl) for (long i = 0; i < sz; i++) Nph[i] += f3[i] * f1[i] - f4[i] * f2[i]; } }   /* 531: self-advection u.grad(omega) of the perturbation */
    if (SPS > 0) { tophys(om, f1); for (long q = 0; q < nq; q++) { double rr = 1.0 / ri[q]; if (rr <= SPR0) continue; double x = (rr - SPR0) / (SPR1 - SPR0); double sg = SPS * x * x;
        for (long j = 0; j < NTG; j++) Nph[q * NTG + j] += sg * f1[q * NTG + j]; } }   /* 522: absorbing sponge on omega */
    fftw_execute_dft_r2c(pr2c, Nph, spec);
    /* Nm (nq x NM) = spec / NTG ; b = Pw Nm (nb x NM) */
    for (long q = 0; q < nq; q++) for (long m = 0; m < NM; m++) tmp[q * NM + m] = spec[q * NH + m] / (double)NTG;
    if (NF) { cplx *fr = force_at(t); for (long i = 0; i < nq * NM; i++) tmp[i] += fr[i]; }
    if (NFS) { double u = t / FS_H; long j = (long)floor(u); double a = u - j; if (j < 0) { j = 0; a = 0; } if (j >= NFS - 1) { j = NFS - 2; a = 1; } long S2 = nq * NM;
      for (long i = 0; i < S2; i++) tmp[i] += (1 - a) * (FSre[j * S2 + i] + I * FSim[j * S2 + i]) + a * (FSre[(j + 1) * S2 + i] + I * FSim[(j + 1) * S2 + i]); }
    cplx *b = P[0];   /* reuse: nb <= nq assumed */
    for (long n = 0; n < nb; n++) { cplx *bn = b + n * NM; memset(bn, 0, NM * sizeof(cplx)); const double *pw = Pw + n * nq;
        for (long q = 0; q < nq; q++) { double w = pw[q]; if (w == 0.0) continue; const cplx *tq = tmp + q * NM; for (long m = 0; m < NM; m++) bn[m] += w * tq[m]; } }
    cplx omR[NM]; if (OSE) for (long m = 0; m < NM; m++) { cplx a = 0; for (long j = 0; j < nb; j++) a += LRg[m * nb + j] * y[j * NM + m]; omR[m] = -a; }
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { cplx v[nb]; gather(b, m, v); for (long i = 0; i < nb; i++) v[i] = -v[i];
        if (OSE && (m > 0 || FR0 || M0S)) { cplx om_m1 = (m - 1 >= 0) ? omR[m - 1] : conj(omR[1]), om_p1 = (m + 1 < NM) ? omR[m + 1] : 0; v[BIX(m)] += 0.25 * OSU * OSR * V0P * (om_m1 + om_p1); }
        if (NBB && m > 0) v[PIV[m]] += nu * OSR * V0P * qb(m, t);
        if (M0Q >= 0 && m == 0) { cplx a = 0; for (long j = 0; j < nb; j++) a += LRg[j] * y[j * NM]; v[M0Q] += nu * OSR * M0V1 * a; }   /* 578: m=0 boundary term -nu R omega phi_r (omega(R) not forced to 0) */
        Tt(v, m);
        if (m == 0 && NGB) { long p = PIV[0]; cplx ad = gadot(t); for (long j = 0; j < nb; j++) if (j != p) v[j] -= bget(Mb, j, p) * ad; if (M0S) { v[PIV[1]] += OSR * M0V1 * ad * V0P; v[PIV[1]] -= (-nu * OSR / OSU) * V0P * LRg[p] * ad; } }   /* 581: OSE mass column of the lifted slope dof */
        cplx qdm = 0; if (NAB && m > 0) { qdm = qd(m, t); { cplx val = QSGN * (double)m * V0P * V0P * qdm; const double *sv_ = SV + m * nb; for (long j = 0; j < nb; j++) v[j] += sv_[j] * val; } ab_sub(v, m, 0.0, qdm); }   /* 577: Mass boundary term -R psi_tr phi with inhomogeneous row A: -Qdot v0, Q = m v0p q */
        bsolve(LMf + m * nb * (KB + 1), v); msm(v, m); fill(v, m); if (m == 0 && NGB) v[PIV[0]] = gadot(t);
        if (m == 0 && NFX) m0dot(t, v); if (NAB && m > 0) v[PIV[m]] += qdm; scatter(v, m, out); }
}
static void matm(const double *Abase, const cplx *y, cplx *out) {   /* per-m dense nb x nb */
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { const double *A = Abase + m * nb * nb;
        for (long i = 0; i < nb; i++) { cplx s = 0; const double *Ai = A + i * nb; for (long j = 0; j < nb; j++) s += Ai[j] * y[j * NM + m]; out[i * NM + m] = s; } }
}
static void Fimp(const cplx *y, cplx *out) {
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { cplx v[nb], w[nb]; gather(y, m, v); bmatvec(Ab + m * nb * (KB + 1), v, w); for (long i = 0; i < nb; i++) w[i] *= -nu;
        if (OSE && (m > 0 || FR0 || M0S)) { cplx a = 0; for (long j = 0; j < nb; j++) a += LRg[m * nb + j] * v[j]; w[BIX(m)] += (m == 0 ? M0SG : 1.0) * -nu * (m - OSU * OSR / (2 * nu)) * V0P * a; }
        Tt(w, m);
        bsolve(LMf + m * nb * (KB + 1), w); msm(w, m); fill(w, m); if (m == 0 && NFX) for (long i = 0; i < nb; i++) w[i] = 0; scatter(w, m, out); } }
static int didx(double d) { for (int i = 0; i < ND; i++) if (fabs(dv[i] - d) < 1e-12) return i; fprintf(stderr, "d %g not found\n", d); exit(1); }
static void implicit(const cplx *r, double d, cplx *out) {   /* S_d = (Mass + d nu A)^-1 Mass per m, stored after Minv, MinvA in export order */
    int k = didx(d);
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { cplx v[nb], w[nb]; gather(r, m, v); bmatvec(Mb + m * nb * (KB + 1), v, w);
        if (OSE && (m > 0 || FR0 || M0S)) { cplx a = 0; for (long j = 0; j < nb; j++) a += LRg[m * nb + j] * v[j]; w[BIX(m)] += (m == 0 ? M0SG : 1.0) * -nu * OSR / OSU * V0P * a; }
        Tt(w, m);
        if (m == 0 && NGB) { long p = PIV[0]; for (long j = 0; j < nb; j++) if (j != p) w[j] -= (bget(Mb, j, p) + d * nu * bget(Ab, j, p)) * GA_NODE;
            if (M0S && OSE) w[PIV[1]] -= (-nu * OSR / OSU + d * nu * (-OSU * OSR / (2 * nu))) * V0P * LRg[p] * GA_NODE; }
        if (NAB && m > 0) ab_sub(w, m, d * nu, QN[m]);
        bsolve(LDf + (m * ND + k) * nb * (KB + 1), w);
        if (OSE && (m > 0 || FR0 || M0S)) { const double *zu = ZU + (m * ND + k) * nb, *wv = WV + m * nb; cplx a = 0; for (long j = 0; j < nb; j++) a += wv[j] * w[j];
            cplx al = a / (1.0 + GZ[m * ND + k]); for (long j = 0; j < nb; j++) w[j] -= al * zu[j]; }
        fill(w, m); if (m == 0 && NGB) w[PIV[0]] = GA_NODE; if (NAB && m > 0) w[PIV[m]] += QN[m]; if (m == 0 && NFX) m0at(TNODE, w); scatter(w, m, out); }
}
static double rnd14(double x) { return round(x * 1e14) / 1e14; }

static long ny_; static double *yr0_, *yi0_;
int disc_init(const char *fn) {
    FILE *f = fopen(fn, "rb"); long hdr[10]; if (fread(hdr, sizeof(long), 10, f) != 10) return 1; KB = hdr[9];
    nb = hdr[0]; nq = hdr[1]; MM = hdr[2]; NTG = hdr[3]; KO = hdr[4]; M = hdr[5]; K = hdr[6]; NST = hdr[7]; ND = hdr[8]; NM = MM + 1; NH = NTG / 2 + 1;
    double *s3 = rd(f, 3); Om = s3[0]; nu = s3[1]; H = s3[2];
    tau = rd(f, M); Q = rd(f, M * M); QD = rd(f, M * M); QE = rd(f, M * M); dv = rd(f, ND); ri = rd(f, nq); if (getenv("SDC_H")) H = atof(getenv("SDC_H"));
    if (getenv("SDC_FILE")) { FILE *g = fopen(getenv("SDC_FILE"), "rb"); long mm_, nd_; if (fread(&mm_, 8, 1, g) != 1) return 1; M = mm_; tau = rd(g, M); Q = rd(g, M * M); QD = rd(g, M * M); QE = rd(g, M * M);
        if (fread(&nd_, 8, 1, g) != 1) return 1; ND = nd_; free(dv); dv = rd(g, ND); fclose(g); fprintf(stderr, "SDC override: M=%ld ND=%ld\n", M, ND); }
    dv = realloc(dv, (ND + 9) * 8); dv[ND] = rnd14(H / 2); dv[ND + 1] = rnd14(2 * H / 3); dv[ND + 2] = rnd14(2 * H / 6); dv[ND + 3] = rnd14(2 * H / 12); dv[ND + 4] = rnd14(2 * H / 24); dv[ND + 5] = rnd14(2 * H / 48); dv[ND + 6] = 1.0; dv[ND + 7] = 0.25; dv[ND + 8] = 4.0; ND += 9;   /* 696: extra factor for CN (d = H/2) */
    for (int d = 0; d < 4; d++) Bd[d] = rd(f, nq * nb);
    Pw = rd(f, nb * nq);
    CID = malloc(NM * sizeof(long)); if (fread(CID, sizeof(long), NM, f) != (size_t)NM) return 1;
    long S = nb * nb, BS = nb * (KB + 1); LMf = malloc(NM * BS * 8); LDf = malloc(NM * ND * BS * 8); Ab = malloc(NM * BS * 8); Mb = malloc(NM * BS * 8);
    double *tmpd = malloc(S * 8);
    double *LR = NULL, v0p = 0;
    if (getenv("CVEC")) { FILE *g = fopen(getenv("CVEC"), "rb"); PIV = malloc(NM * 8); SV = malloc(NM * nb * 8); LR = malloc(NM * nb * 8);
        if (fread(PIV, 8, NM, g) != (size_t)NM || fread(SV, 8, NM * nb, g) != (size_t)(NM * nb) || fread(LR, 8, NM * nb, g) != (size_t)(NM * nb) || fread(&v0p, 8, 1, g) != 1) return 1; fclose(g);
        fprintf(stderr, "CVEC: pivots m0 %ld m1 %ld\n", PIV[0], PIV[1]); }
    double *Tm = malloc(S * 8), *W1 = malloc(S * 8);
    FR0 = getenv("FREE0") ? 1 : 0; M0S = getenv("M0S") ? 1 : 0; M0SG = getenv("M0SG") ? atof(getenv("M0SG")) : 1.0; QSGN = getenv("QSGN") ? atof(getenv("QSGN")) : 0.0; if (getenv("M0Q")) { M0Q = atol(getenv("M0Q")); M0V1 = atof(getenv("M0V1")); }
    if (getenv("OSEEN")) { OSE = 1; OSR = atof(getenv("OSEEN")); if (getenv("OSU")) OSU = atof(getenv("OSU")); LRg = LR; V0P = v0p; ZU = calloc(NM * ND * nb, 8); WV = calloc(NM * nb, 8); GZ = calloc(NM * ND, 8); ZM = calloc(NM * nb, 8); GM = calloc(NM, 8);
        if (!PIV) { fprintf(stderr, "OSEEN needs CVEC\n"); return 1; } fprintf(stderr, "OSEEN R=%g lam=%g\n", OSR, 1 / (2 * nu)); }
    for (long m = 0; m < NM; m++) { double *Ms = rd(f, S), *As = rd(f, S);
        if (PIV && getenv("CVEC_ADDKE") && m > 0) { long p = PIV[m]; Ms[p * nb + p] += m * v0p * v0p; }   /* export without ext terms (m0free/nat1): add exterior potential KE m|psi(RO)|^2 */
        if (PIV && !getenv("CVEC_ADDKE")) { long p = CID[m]; if (m > 0) for (long j = 0; j < nb; j++) As[p * nb + j] -= m * v0p * LR[m * nb + j];   /* drop export's nonsymmetric bdry term: natural omega(RO)=0 */
            for (long i = 0; i < nb; i++) for (long j = i + 1; j < nb; j++) { double a = 0.5 * (As[i * nb + j] + As[j * nb + i]); As[i * nb + j] = As[j * nb + i] = a; } }
        dense2band(Ms, Mb + m * BS, -1); dense2band(As, Ab + m * BS, -1);
        long piv = PIV ? PIV[m] : CID[m]; if (FR0 && m == 0) piv = -1;
        for (long k = -1; k < ND; k++) { for (long i = 0; i < S; i++) tmpd[i] = Ms[i] + (k >= 0 ? dv[k] * nu * As[i] : 0);
            if (PIV && !(FR0 && m == 0)) { /* T^T X T, T = I - e_p e_p^T + e_p s^T */ const double *sv = SV + m * nb; long p = PIV[m];
                memcpy(W1, tmpd, S * 8); for (long i = 0; i < nb; i++) { double xp = W1[i * nb + p]; for (long j = 0; j < nb; j++) W1[i * nb + j] += xp * sv[j]; W1[i * nb + p] = 0; }   /* X T */
                for (long j = 0; j < nb; j++) { double xp = W1[p * nb + j]; for (long i = 0; i < nb; i++) W1[i * nb + j] += sv[i] * xp; W1[p * nb + j] = 0; }                   /* T^T (X T) */
                memcpy(tmpd, W1, S * 8); }
            double *dst = (k < 0) ? LMf + m * BS : LDf + (m * ND + k) * BS; dense2band(tmpd, dst, piv); bchol(dst); }
        free(Ms); free(As);
        if (OSE && M0S && m == 0) { long p = PIV[1], q0 = PIV[0]; double cm_ = -OSU * OSR / (2 * nu); double *wv = WV; double V0P_save = V0P; V0P *= M0SG;
            for (long j = 0; j < nb; j++) wv[j] = LR[j]; wv[q0] = 0;
            for (long k = 0; k < ND; k++) { cplx u[nb]; memset(u, 0, sizeof u); u[p] = (dv[k] * nu * cm_ - nu * OSR) * V0P; bsolve(LDf + k * nb * (KB + 1), u);
                double g = 0; for (long j = 0; j < nb; j++) { ZU[k * nb + j] = creal(u[j]); g += wv[j] * ZU[k * nb + j]; } GZ[k] = g; }
            { cplx u[nb]; memset(u, 0, sizeof u); u[p] = -nu * OSR / OSU * V0P; bsolve(LMf, u); double g = 0; for (long j = 0; j < nb; j++) { ZM[j] = creal(u[j]); g += wv[j] * ZM[j]; } GM[0] = g; }  V0P = V0P_save; }
        if (OSE && FR0 && m == 0) { long p = PIV[0]; double cm_ = -OSU * OSR / (2 * nu); double *wv = WV;
            for (long j = 0; j < nb; j++) wv[j] = LR[j];
            for (long k = 0; k < ND; k++) { cplx u[nb]; memset(u, 0, sizeof u); u[p] = (dv[k] * nu * cm_ - nu * OSR) * V0P; bsolve(LDf + k * nb * (KB + 1), u);
                double g = 0; for (long j = 0; j < nb; j++) { ZU[k * nb + j] = creal(u[j]); g += wv[j] * ZU[k * nb + j]; } GZ[k] = g; }
            { cplx u[nb]; memset(u, 0, sizeof u); u[p] = -nu * OSR / OSU * V0P; bsolve(LMf, u); double g = 0; for (long j = 0; j < nb; j++) { ZM[j] = creal(u[j]); g += wv[j] * ZM[j]; } GM[0] = g; } }
        if (OSE && m > 0) { const double *sv = SV + m * nb; long p = PIV[m]; double cm_ = m - OSU * OSR / (2 * nu); double *wv = WV + m * nb;
            for (long j = 0; j < nb; j++) wv[j] = LR[m * nb + j] + (j == p ? 0 : 0); for (long j = 0; j < nb; j++) wv[j] += LR[m * nb + p] * sv[j]; wv[p] = 0;   /* T^T lapR */
            for (long k = 0; k < ND; k++) { cplx u[nb]; for (long j = 0; j < nb; j++) u[j] = (dv[k] * nu * cm_ - nu * OSR) * V0P * sv[j]; u[p] = 0; bsolve(LDf + (m * ND + k) * nb * (KB + 1), u);
                double *zu = ZU + (m * ND + k) * nb; double g = 0; for (long j = 0; j < nb; j++) { zu[j] = creal(u[j]); g += wv[j] * zu[j]; } GZ[m * ND + k] = g; }
            { cplx u[nb]; for (long j = 0; j < nb; j++) u[j] = -nu * OSR / OSU * V0P * sv[j]; u[p] = 0; bsolve(LMf + m * BS, u); double g = 0; for (long j = 0; j < nb; j++) { ZM[m * nb + j] = creal(u[j]); g += wv[j] * ZM[m * nb + j]; } GM[m] = g; } } }
    long sz = nq * NTG; Cre = malloc((KO + 1) * 4 * sz * sizeof(double)); Cim = malloc((KO + 1) * 4 * sz * sizeof(double));
    for (long k = 0; k <= KO; k++) for (int j = 0; j < 4; j++) { double *a = rd(f, sz); memcpy(Cre + (k * 4 + j) * sz, a, sz * 8); free(a); a = rd(f, sz); memcpy(Cim + (k * 4 + j) * sz, a, sz * 8); free(a); }
    long ny = nb * NM; double *yr = rd(f, ny), *yi = rd(f, ny); fclose(f);
    if (0) { FILE *g = fopen("", "rb"); long h3[3]; if (fread(h3, 8, 3, g) != 3) return 1; NF = h3[0]; if (h3[1] != nq || h3[2] != NM) { fprintf(stderr, "force dims mismatch\n"); return 1; }
        KF = malloc(NF * 8); if (fread(KF, 8, NF, g) != (size_t)NF) return 1; long S = nq * NM; FRe = malloc(NF * S * 8); FIm = malloc(NF * S * 8);
        for (long j = 0; j < NF; j++) { if (fread(FRe + j * S, 8, S, g) != (size_t)S || fread(FIm + j * S, 8, S, g) != (size_t)S) return 1; } fclose(g); fprintf(stderr, "forcing: %ld harmonics\n", NF); }
    if (getenv("FSTEP")) { FILE *g = fopen(getenv("FSTEP"), "rb"); long h3[3]; if (fread(h3, 8, 3, g) != 3) return 1; NFS = h3[0]; long S2 = nq * NM;
      if (h3[1] != nq || h3[2] != NM) { fprintf(stderr, "fstep dims\n"); return 1; } FS_H = H; FSre = malloc(NFS * S2 * 8); FSim = malloc(NFS * S2 * 8);
      for (long j = 0; j < NFS; j++) { if (fread(FSre + j * S2, 8, S2, g) != (size_t)S2 || fread(FSim + j * S2, 8, S2, g) != (size_t)S2) return 1; } fclose(g); fprintf(stderr, "fstep %ld samples\n", NFS); }
    if (nb > nq) { fprintf(stderr, "nb > nq\n"); return 1; }
    spec = malloc(nq * NH * sizeof(cplx)); phys = malloc(sz * sizeof(double));
    for (int d = 0; d < 4; d++) { P[d] = malloc(nq * NM * sizeof(cplx)); }
    om = malloc(nq * NM * sizeof(cplx)); omr = malloc(nq * NM * sizeof(cplx)); tmp = malloc(nq * NM * sizeof(cplx));
    f1 = malloc(sz * 8); f2 = malloc(sz * 8); f3 = malloc(sz * 8); f4 = malloc(sz * 8); Nph = malloc(sz * 8);
    if (getenv("SPONGE")) { SPS = atof(getenv("SPONGE")); SPR0 = atof(getenv("SPR0")); SPR1 = atof(getenv("SPR1")); fprintf(stderr, "sponge %g on [%g, %g]\n", SPS, SPR0, SPR1); }
    int n_ = (int)NTG; pc2r = fftw_plan_many_dft_c2r(1, &n_, (int)nq, spec, NULL, 1, (int)NH, f1, NULL, 1, (int)NTG, FFTW_ESTIMATE);
    pr2c = fftw_plan_many_dft_r2c(1, &n_, (int)nq, Nph, NULL, 1, (int)NTG, spec, NULL, 1, (int)NH, FFTW_ESTIMATE);
    ny_ = ny; yr0_ = yr; yi0_ = yi; return 0;
}
static cplx **W_, **Wn_, **LI_, **NE_, **LIn_, **NEn_, *r__, *fx_; static int walloc = 0;
/* run NST steps from y0 (nb x NM, export order i*NM+m) with tables; dump (NST x ny) states after each step; returns 0 */
int disc_run(const double *y0re, const double *y0im, long nab, const double *qab, long ngb, const double *gba, double *dump) {
    long ny = ny_, sz = nq * NTG; (void)sz;
    cplx *y = malloc(ny * sizeof(cplx)); for (long i = 0; i < ny; i++) y[i] = y0re[i] + I * y0im[i];
    if (PIV) for (long m = 0; m < NM; m++) { cplx v[nb]; gather(y, m, v); fill(v, m); scatter(v, m, y); }
    NGB = ngb; if (ngb) { free(GBA); GBA = malloc(NGB * sizeof(cplx)); for (long j = 0; j < NGB; j++) GBA[j] = gba[2 * j] + I * gba[2 * j + 1]; y[PIV[0] * NM + 0] = GBA[0]; }
    NAB = nab; if (nab) { free(QAB); QAB = malloc(NAB * NM * sizeof(cplx)); for (long j = 0; j < NAB * NM; j++) QAB[j] = qab[2 * j] + I * qab[2 * j + 1]; for (long m = 1; m < NM; m++) y[PIV[m] * NM + m] += QAB[m]; }
    /* SDC state */
    if (!walloc) { walloc = 1; W_ = malloc(M * sizeof(cplx *)); Wn_ = malloc(M * sizeof(cplx *)); LI_ = malloc(M * sizeof(cplx *)); NE_ = malloc(M * sizeof(cplx *)); LIn_ = malloc(M * sizeof(cplx *)); NEn_ = malloc(M * sizeof(cplx *));
      for (int m = 0; m < M; m++) { W_[m] = malloc(ny * sizeof(cplx)); Wn_[m] = malloc(ny * sizeof(cplx)); LI_[m] = malloc(ny * sizeof(cplx)); NE_[m] = malloc(ny * sizeof(cplx)); LIn_[m] = malloc(ny * sizeof(cplx)); NEn_[m] = malloc(ny * sizeof(cplx)); }
      r__ = malloc(ny * sizeof(cplx)); fx_ = malloc(ny * sizeof(cplx)); }
    cplx **W = W_, **Wn = Wn_, **LI = LI_, **NE = NE_, **LIn = LIn_, **NEn = NEn_, *r_ = r__, *fx = fx_;
    double t = 0.0; clock_t c0 = clock();
    for (long st = 0; st < NST; st++) {
        memcpy(W[0], y, ny * sizeof(cplx));
        for (int m = 0; m < M - 1; m++) { double d = rnd14(H * (tau[m + 1] - tau[m])); Fexp(W[m], t + tau[m] * H, fx);
            for (long i = 0; i < ny; i++) r_[i] = W[m][i] + d * fx[i]; TNODE = t + tau[m + 1] * H; if (NGB) GA_NODE = ga(t + tau[m + 1] * H); if (NAB) for (long mm = 1; mm < NM; mm++) QN[mm] = qa(mm, t + tau[m + 1] * H); implicit(r_, d, W[m + 1]); }
        for (int kk = 0; kk < K; kk++) {
            for (int m = 0; m < M; m++) { Fimp(W[m], LI[m]); Fexp(W[m], t + tau[m] * H, NE[m]); }
            memcpy(Wn[0], y, ny * sizeof(cplx)); memcpy(LIn[0], LI[0], ny * sizeof(cplx)); memcpy(NEn[0], NE[0], ny * sizeof(cplx));
            for (int m = 1; m < M; m++) {
                for (long i = 0; i < ny; i++) { cplx s = y[i];
                    for (int j = 0; j < M; j++) s += H * Q[m * M + j] * (LI[j][i] + NE[j][i]);
                    for (int j = 1; j < m; j++) s += H * QD[m * M + j] * (LIn[j][i] - LI[j][i]);
                    s -= H * QD[m * M + m] * LI[m][i];
                    for (int j = 0; j < m; j++) s += H * QE[m * M + j] * (NEn[j][i] - NE[j][i]);
                    r_[i] = s; }
                double d = rnd14(H * QD[m * M + m]); TNODE = t + tau[m] * H; if (NGB) GA_NODE = ga(t + tau[m] * H); if (NAB) for (long mm = 1; mm < NM; mm++) QN[mm] = qa(mm, t + tau[m] * H); implicit(r_, d, Wn[m]); Fimp(Wn[m], LIn[m]); Fexp(Wn[m], t + tau[m] * H, NEn[m]); }
            cplx **sw = W; W = Wn; Wn = sw;
        }
        { double *dd = dump + st * 2 * ny; for (long i = 0; i < ny; i++) { dd[i] = creal(W[M - 1][i]); dd[ny + i] = cimag(W[M - 1][i]); } }
        if (st < NST - 1) { memcpy(y, W[M - 1], ny * sizeof(cplx)); t += H; }
    }
    (void)c0; if (W_ != W) { /* keep pointer sets consistent */ cplx **t1 = W_; W_ = W; (void)t1; Wn_ = Wn; } free(y); return 0;
}

/* ---- per-step API ---- */
static cplx *YS = NULL;
int disc_tables(long nab, long ngb) { NAB = nab; free(QAB); QAB = calloc(NAB * NM, sizeof(cplx)); NGB = ngb; free(GBA); GBA = ngb ? calloc(NGB, sizeof(cplx)) : NULL; return 0; }
void disc_setq(long j, const double *q) { for (long m = 0; m < NM; m++) QAB[j * NM + m] = q[2 * m] + I * q[2 * m + 1]; }
void disc_setg(long j, double re, double im) { GBA[j] = re + I * im; }
static int haveprev;
static int hp2;
static int hp3;
void disc_begin(const double *y0re, const double *y0im) { haveprev = 0; hp2 = 0; hp3 = 0; long ny = ny_; if (!YS) YS = malloc(ny * sizeof(cplx)); cplx *y = YS;
    for (long i = 0; i < ny; i++) y[i] = y0re[i] + I * y0im[i];
    if (PIV) for (long m = 0; m < NM; m++) { cplx v[nb]; gather(y, m, v); fill(v, m); scatter(v, m, y); }
    if (NGB) y[PIV[0] * NM + 0] = GBA[0];
    if (NAB) for (long m = 1; m < NM; m++) y[PIV[m] * NM + m] += QAB[m]; }
void disc_set(const double *yre, const double *yim) { long ny = ny_; for (long i = 0; i < ny; i++) YS[i] = yre[i] + I * yim[i]; }
void disc_get(double *out) { long ny = ny_; for (long i = 0; i < ny; i++) { out[i] = creal(YS[i]); out[ny + i] = cimag(YS[i]); } }
void disc_step(long st) { long ny = ny_; cplx *y = YS;
    if (!walloc) { walloc = 1; W_ = malloc(M * sizeof(cplx *)); Wn_ = malloc(M * sizeof(cplx *)); LI_ = malloc(M * sizeof(cplx *)); NE_ = malloc(M * sizeof(cplx *)); LIn_ = malloc(M * sizeof(cplx *)); NEn_ = malloc(M * sizeof(cplx *));
      for (int m = 0; m < M; m++) { W_[m] = malloc(ny * sizeof(cplx)); Wn_[m] = malloc(ny * sizeof(cplx)); LI_[m] = malloc(ny * sizeof(cplx)); NE_[m] = malloc(ny * sizeof(cplx)); LIn_[m] = malloc(ny * sizeof(cplx)); NEn_[m] = malloc(ny * sizeof(cplx)); }
      r__ = malloc(ny * sizeof(cplx)); fx_ = malloc(ny * sizeof(cplx)); }
    cplx **W = W_, **Wn = Wn_, **LI = LI_, **NE = NE_, **LIn = LIn_, **NEn = NEn_, *r_ = r__, *fx = fx_;
    double t = st * H;
        memcpy(W[0], y, ny * sizeof(cplx));
        for (int m = 0; m < M - 1; m++) { double d = rnd14(H * (tau[m + 1] - tau[m])); Fexp(W[m], t + tau[m] * H, fx);
            for (long i = 0; i < ny; i++) r_[i] = W[m][i] + d * fx[i]; TNODE = t + tau[m + 1] * H; if (NGB) GA_NODE = ga(t + tau[m + 1] * H); if (NAB) for (long mm = 1; mm < NM; mm++) QN[mm] = qa(mm, t + tau[m + 1] * H); implicit(r_, d, W[m + 1]); }
        for (int kk = 0; kk < K; kk++) {
            for (int m = 0; m < M; m++) { Fimp(W[m], LI[m]); Fexp(W[m], t + tau[m] * H, NE[m]); }
            memcpy(Wn[0], y, ny * sizeof(cplx)); memcpy(LIn[0], LI[0], ny * sizeof(cplx)); memcpy(NEn[0], NE[0], ny * sizeof(cplx));
            for (int m = 1; m < M; m++) {
                for (long i = 0; i < ny; i++) { cplx s = y[i];
                    for (int j = 0; j < M; j++) s += H * Q[m * M + j] * (LI[j][i] + NE[j][i]);
                    for (int j = 1; j < m; j++) s += H * QD[m * M + j] * (LIn[j][i] - LI[j][i]);
                    s -= H * QD[m * M + m] * LI[m][i];
                    for (int j = 0; j < m; j++) s += H * QE[m * M + j] * (NEn[j][i] - NE[j][i]);
                    r_[i] = s; }
                double d = rnd14(H * QD[m * M + m]); TNODE = t + tau[m] * H; if (NGB) GA_NODE = ga(t + tau[m] * H); if (NAB) for (long mm = 1; mm < NM; mm++) QN[mm] = qa(mm, t + tau[m] * H); implicit(r_, d, Wn[m]); Fimp(Wn[m], LIn[m]); Fexp(Wn[m], t + tau[m] * H, NEn[m]); }
            cplx **sw = W; W = Wn; Wn = sw;
        }
        memcpy(y, W[M - 1], ny * sizeof(cplx)); W_ = W; Wn_ = Wn; }

/* 696b */
/* 696: CN / AB2 IMEX step with integ9c's own operators: w - (H/2) Fimp(w) = y + (H/2) Fimp(y) + H (3/2 Fexp(y,t) - 1/2 Fexp(y_prev,t-H)).
   Boundary rows (ABC/GBC affine data) imposed at t+H inside implicit(). First step after disc_begin: SDC step. */
static cplx *FE0 = NULL, *FE1 = NULL, *FI_ = NULL;
void disc_reset(void) { haveprev = 0; }
void disc_step_imex(long st) { long ny = ny_; cplx *y = YS; double t = st * H;
    if (!FE0) { FE0 = malloc(ny * sizeof(cplx)); FE1 = malloc(ny * sizeof(cplx)); FI_ = malloc(ny * sizeof(cplx)); }
    if (!haveprev) { Fexp(y, t, FE0); disc_step(st); haveprev = 1; return; }   /* FE0 holds Fexp(y_{n-1}, t_{n-1}) */
    Fexp(y, t, FE1); Fimp(y, FI_);
    if (!r__) r__ = malloc(ny * sizeof(cplx));
    cplx *r_ = r__; double d = rnd14(H / 2);
    for (long i = 0; i < ny; i++) r_[i] = y[i] + d * FI_[i] + H * (1.5 * FE1[i] - 0.5 * FE0[i]);
    TNODE = t + H; if (NGB) GA_NODE = ga(t + H); if (NAB) for (long mm = 1; mm < NM; mm++) QN[mm] = qa(mm, t + H);
    implicit(r_, d, y);
    cplx *sw_ = FE0; FE0 = FE1; FE1 = sw_; }

/* 696c: SBDF2: w - (2H/3) Fimp(w) = (4 y_n - y_{n-1})/3 + (2H/3)(2 Fexp_n - Fexp_{n-1}).  Start: one SDC step. */
static cplx *YP = NULL, *GE0 = NULL, *GE1 = NULL;
void disc_step_bdf2(long st) { long ny = ny_; cplx *y = YS; double t = st * H;
    if (!YP) { YP = malloc(ny * sizeof(cplx)); GE0 = malloc(ny * sizeof(cplx)); GE1 = malloc(ny * sizeof(cplx)); }
    if (st == 0 || !hp2) { Fexp(y, t, GE0); memcpy(YP, y, ny * sizeof(cplx)); disc_step(st); hp2 = 1; return; }
    Fexp(y, t, GE1); if (!r__) r__ = malloc(ny * sizeof(cplx));
    cplx *r_ = r__; double d = rnd14(2 * H / 3);
    for (long i = 0; i < ny; i++) r_[i] = (4.0 * y[i] - YP[i]) / 3.0 + d * (2.0 * GE1[i] - GE0[i]);
    memcpy(YP, y, ny * sizeof(cplx));
    TNODE = t + H; if (NGB) GA_NODE = ga(t + H); if (NAB) for (long mm = 1; mm < NM; mm++) QN[mm] = qa(mm, t + H);
    implicit(r_, d, y);
    cplx *sw_ = GE0; GE0 = GE1; GE1 = sw_; }

/* 696d: SBDF2 with k substeps per H (k in 1,2,4,8,16); history kept across calls (same k). Start: SBDF1 (IMEX Euler) substep. */
static cplx *ZP = NULL, *HE0 = NULL, *HE1 = NULL;
void disc_step_bdf2k(long st, int k) { long ny = ny_; cplx *y = YS; double hs = H / k;
    if (!ZP) { ZP = malloc(ny * sizeof(cplx)); HE0 = malloc(ny * sizeof(cplx)); HE1 = malloc(ny * sizeof(cplx)); }
    if (!r__) r__ = malloc(ny * sizeof(cplx)); cplx *r_ = r__;
    for (int j = 0; j < k; j++) { double t = st * H + j * hs;
        TNODE = t + hs; if (NGB) GA_NODE = ga(t + hs); if (NAB) for (long mm = 1; mm < NM; mm++) QN[mm] = qa(mm, t + hs);
        if (!hp3) { Fexp(y, t, HE0); memcpy(ZP, y, ny * sizeof(cplx)); double d = rnd14(2 * hs / 3);
            /* first substep: two half-substeps not available; use SBDF2 with y_{-1} = y_0 - hs*(F) approximated by Euler start: BE/FE IMEX with d = hs is not factored; use d = 2hs/3 trick: w - d Fimp w = y + d Fexp (O(h) start) */
            for (long i = 0; i < ny; i++) r_[i] = y[i] + d * HE0[i]; implicit(r_, d, y); hp3 = 1; continue; }
        Fexp(y, t, HE1); double d = rnd14(2 * hs / 3);
        for (long i = 0; i < ny; i++) r_[i] = (4.0 * y[i] - ZP[i]) / 3.0 + d * (2.0 * HE1[i] - HE0[i]);
        memcpy(ZP, y, ny * sizeof(cplx)); implicit(r_, d, y);
        cplx *sw_ = HE0; HE0 = HE1; HE1 = sw_; } }
/* 700: defect measurement helpers */
void disc_F(const double *yre, const double *yim, double t, double *out) { long ny = ny_; cplx *y = malloc(ny * sizeof(cplx)), *a = malloc(ny * sizeof(cplx)), *b = malloc(ny * sizeof(cplx));
    for (long i = 0; i < ny; i++) y[i] = yre[i] + I * yim[i];
    Fexp(y, t, a); Fimp(y, b); for (long i = 0; i < ny; i++) { cplx s = a[i] + b[i]; out[i] = creal(s); out[ny + i] = cimag(s); } free(y); free(a); free(b); }
void disc_nodes(double *out) { long ny = ny_; for (int m = 0; m < M; m++) for (long i = 0; i < ny; i++) { out[m * 2 * ny + i] = creal(W_[m][i]); out[m * 2 * ny + ny + i] = cimag(W_[m][i]); } }
void disc_tau(double *out) { for (int m = 0; m < M; m++) out[m] = tau[m]; }
void disc_setK(long k) { K = k; }

/* 701b: weak-form defect norms. For a full vector x: out[0] = x^* Mb x (energy), out[1] = x^* (Mb + nu Ab) x (V norm^2),
   out[2] = (Mb x)^* (M + nu A)^{-1} (Mb x) via implicit(.,1)  (V' norm^2 of the weak residual Mb x, boundary rows as in the stepper) */
void disc_norms(const double *xre, const double *xim, double *out) { long ny = ny_; cplx *x = malloc(ny * sizeof(cplx)), *z = malloc(ny * sizeof(cplx));
    for (long i = 0; i < ny; i++) x[i] = xre[i] + I * xim[i];
    double e = 0, v = 0; for (long m = 0; m < NM; m++) { cplx a[nb], b[nb], c[nb]; gather(x, m, a); bmatvec(Mb + m * nb * (KB + 1), a, b); bmatvec(Ab + m * nb * (KB + 1), a, c);
        cplx s1 = 0, s2 = 0; for (long i = 0; i < nb; i++) { s1 += conj(a[i]) * b[i]; s2 += conj(a[i]) * c[i]; } double w = m ? 2.0 : 1.0; e += w * creal(s1); v += w * (creal(s1) + nu * creal(s2)); }
    cplx qs[4096]; memcpy(qs, QN, sizeof(cplx) * NM); cplx gs = GA_NODE; for (long m = 0; m < NM; m++) QN[m] = 0; GA_NODE = 0; long nfx = NFX; NFX = 0;
    implicit(x, 1.0, z); memcpy(QN, qs, sizeof(cplx) * NM); GA_NODE = gs; NFX = nfx;
    double d = 0; for (long m = 0; m < NM; m++) { cplx a[nb], b[nb]; gather(z, m, a); gather(x, m, b); cplx c[nb]; bmatvec(Mb + m * nb * (KB + 1), b, c); cplx s1 = 0; for (long i = 0; i < nb; i++) s1 += conj(c[i]) * a[i]; d += (m ? 2.0 : 1.0) * creal(s1); }
    out[0] = e; out[1] = v; out[2] = d; free(x); free(z); }
/* 703: resolvent low-pass  z = (M + tau nu A)^{-1} M x  (tau must be in dv) with the stepper's boundary rows, zero data */
void disc_filt(const double *xre, const double *xim, double tau_, double *out) { long ny = ny_; cplx *x = malloc(ny * sizeof(cplx)), *z = malloc(ny * sizeof(cplx));
    for (long i = 0; i < ny; i++) x[i] = xre[i] + I * xim[i];
    cplx qs[4096]; memcpy(qs, QN, sizeof(cplx) * NM); cplx gs = GA_NODE; for (long m = 0; m < NM; m++) QN[m] = 0; GA_NODE = 0; long nfx = NFX; NFX = 0;
    implicit(x, tau_, z); memcpy(QN, qs, sizeof(cplx) * NM); GA_NODE = gs; NFX = nfx;
    for (long i = 0; i < ny; i++) { out[i] = creal(z[i]); out[ny + i] = cimag(z[i]); } free(x); free(z); }
void disc_Fe(const double *yre, const double *yim, double t, double *out) { long ny = ny_; cplx *y = malloc(ny * sizeof(cplx)), *a = malloc(ny * sizeof(cplx));
    for (long i = 0; i < ny; i++) y[i] = yre[i] + I * yim[i]; Fexp(y, t, a); for (long i = 0; i < ny; i++) { out[i] = creal(a[i]); out[ny + i] = cimag(a[i]); } free(y); free(a); }

/* 727: discrete adjoint of the (homogeneous, linear) Radau/Lobatto SDC disc step, w.r.t. <a,b> = Re sum conj(a_i) b_i over the full
   complex nb x NM state.  Per-m block maps (Fimp, implicit_d, Fexp post-solve) are materialised as dense real nb x nb matrices by probing;
   the m-coupling part of Fexp (bmul, curl, FFT products with the base flow, Pw projection, Oseen m+-1 terms) is transposed by hand. */
static double *PostM = NULL, *FimpM = NULL; static double *ImpM[16]; static double ImpD[16]; static int nImp = 0;
static void post_lin(cplx *v, long m) { Tt(v, m); bsolve(LMf + m * nb * (KB + 1), v); msm(v, m); fill(v, m);
    if (m == 0 && NGB) v[PIV[0]] = 0; if (m == 0 && NFX) for (long i = 0; i < nb; i++) v[i] = 0; }
static void adj_probe(int kind, double d, double *Mout) {   /* Mout[m][i*nb+j] = column j */
    long ny = ny_; cplx *e = calloc(ny, sizeof(cplx)), *o = malloc(ny * sizeof(cplx)), *o0 = malloc(ny * sizeof(cplx));
    cplx ga_s = GA_NODE; cplx qn_s[4096]; memcpy(qn_s, QN, sizeof(qn_s)); GA_NODE = 0; memset(QN, 0, sizeof(QN));
    if (kind == 1) implicit(e, d, o0); else memset(o0, 0, ny * sizeof(cplx));
    for (long j = 0; j < nb; j++) { for (long m = 0; m < NM; m++) e[j * NM + m] = 1;
        if (kind == 0) Fimp(e, o); else implicit(e, d, o);
        for (long m = 0; m < NM; m++) { e[j * NM + m] = 0; for (long i = 0; i < nb; i++) Mout[m * nb * nb + i * nb + j] = creal(o[i * NM + m] - o0[i * NM + m]); } }
    GA_NODE = ga_s; memcpy(QN, qn_s, sizeof(qn_s)); free(e); free(o); free(o0);
}
static void adj_init(void) {
    if (PostM) return; if (FR0 || M0S || M0Q >= 0 || NF || NFS || SPS > 0 || getenv("NONLIN")) { fprintf(stderr, "adjoint: unsupported flags\n"); exit(1); }
    long S = nb * nb; PostM = malloc(NM * S * 8); FimpM = malloc(NM * S * 8);
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { cplx v[nb]; for (long j = 0; j < nb; j++) { memset(v, 0, sizeof v); v[j] = 1; post_lin(v, m); for (long i = 0; i < nb; i++) PostM[m * S + i * nb + j] = creal(v[i]); } }
    adj_probe(0, 0, FimpM);
}
static void data_cols(double d, int k);
static double *impM(double d) { for (int k = 0; k < nImp; k++) if (ImpD[k] == d) return ImpM[k];
    ImpD[nImp] = d; ImpM[nImp] = malloc(NM * nb * nb * 8); adj_probe(1, d, ImpM[nImp]); data_cols(d, nImp); return ImpM[nImp++]; }
static void blockT(const double *Mb_, const cplx *z, cplx *out, int acc) {   /* out_m (+)= M_m^T z_m */
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { const double *A = Mb_ + m * nb * nb; cplx s[nb]; memset(s, 0, sizeof s);
        for (long i = 0; i < nb; i++) { cplx zi = z[i * NM + m]; if (zi == 0) continue; const double *Ai = A + i * nb; for (long j = 0; j < nb; j++) s[j] += Ai[j] * zi; }
        for (long j = 0; j < nb; j++) { if (acc) out[j * NM + m] += s[j]; else out[j * NM + m] = s[j]; } }
}
static cplx *aV = NULL, *aP[4], *aT, *aOm, *aOmr; static double *aN, *ag;
static void c2rT(const double *f, cplx *C) {   /* C (nq x NM) = adjoint of tophys */
    memcpy(Nph, f, nq * NTG * 8); fftw_execute_dft_r2c(pr2c, Nph, spec);
    for (long q = 0; q < nq; q++) for (long m = 0; m < NM; m++) { cplx s = spec[q * NH + m]; C[q * NM + m] = (m == 0) ? creal(s) : 2.0 * s; }
}
static void FexpT(const cplx *z, double t, cplx *out) {
    long ny = ny_, sz = nq * NTG;
    if (!aV) { aV = malloc(ny * sizeof(cplx)); for (int d = 0; d < 4; d++) aP[d] = malloc(nq * NM * sizeof(cplx)); aT = malloc(nq * NM * sizeof(cplx));
        aOm = malloc(nq * NM * sizeof(cplx)); aOmr = malloc(nq * NM * sizeof(cplx)); aN = malloc(sz * 8); ag = malloc(sz * 8); }
    blockT(PostM, z, aV, 0);
    for (long i = 0; i < ny; i++) out[i] = 0;
    if (OSE) { double c = 0.25 * OSU * OSR * V0P; cplx s[NM], ob[NM]; for (long m = 0; m < NM; m++) { s[m] = (m > 0) ? aV[BIX(m) * NM + m] : 0; ob[m] = 0; }
        for (long m = 1; m < NM; m++) { ob[m - 1] += c * s[m]; if (m + 1 < NM) ob[m + 1] += c * s[m]; }
        for (long m = 0; m < NM; m++) for (long j = 0; j < nb; j++) out[j * NM + m] -= LRg[m * nb + j] * ob[m]; }
    /* tmpbar = -Pw^T vbar */
    #pragma omp parallel for schedule(static)
    for (long q = 0; q < nq; q++) { cplx *tq = aT + q * NM; for (long m = 0; m < NM; m++) tq[m] = 0;
        for (long n = 0; n < nb; n++) { double w = Pw[n * nq + q]; if (w == 0.0) continue; const cplx *vn = aV + n * NM; for (long m = 0; m < NM; m++) tq[m] -= w * vn[m]; } }
    for (long q = 0; q < nq; q++) { cplx *s = spec + q * NH; memset(s, 0, NH * sizeof(cplx)); for (long m = 0; m < NM; m++) s[m] = aT[q * NM + m] / (double)NTG * (m == 0 ? 1.0 : 0.5); }
    fftw_execute_dft_c2r(pc2r, spec, aN);
    bg_at(t); static int noom = -1; if (noom < 0) noom = getenv("NOOM") ? 1 : 0;
    for (long i = 0; i < sz; i++) ag[i] = bgc[0][i] * aN[i]; c2rT(ag, aOmr);
    for (long i = 0; i < sz; i++) ag[i] = bgc[1][i] * aN[i]; c2rT(ag, aOm);
    for (long i = 0; i < nq * NM; i++) aOm[i] *= -I * (double)(i % NM) * ri[i / NM];
    if (noom) { memset(aP[0], 0, nq * NM * sizeof(cplx)); memset(aP[1], 0, nq * NM * sizeof(cplx)); }
    else { for (long i = 0; i < sz; i++) ag[i] = bgc[2][i] * aN[i]; c2rT(ag, aP[0]); for (long i = 0; i < nq * NM; i++) aP[0][i] *= -I * (double)(i % NM) * ri[i / NM];
           for (long i = 0; i < sz; i++) ag[i] = -bgc[3][i] * aN[i]; c2rT(ag, aP[1]); }
    memset(aP[2], 0, nq * NM * sizeof(cplx)); memset(aP[3], 0, nq * NM * sizeof(cplx));
    for (long q = 0; q < nq; q++) { double r1 = ri[q], r2 = r1 * r1, r3 = r2 * r1;
        for (long m = 0; m < NM; m++) { long i = q * NM + m; double m2 = (double)(m * m); cplx ob = aOm[i], orb = aOmr[i];
            aP[2][i] -= ob; aP[1][i] -= r1 * ob; aP[0][i] += m2 * r2 * ob;
            aP[3][i] -= orb; aP[2][i] -= r1 * orb; aP[1][i] += (r2 + m2 * r2) * orb; aP[0][i] -= 2 * m2 * r3 * orb; } }
    #pragma omp parallel for schedule(static)
    for (long n = 0; n < nb; n++) { cplx *on = out + n * NM;
        for (int d = 0; d < 4; d++) { const double *B = Bd[d]; const cplx *Pd = aP[d];
            for (long q = 0; q < nq; q++) { double b = B[q * nb + n]; if (b == 0.0) continue; const cplx *pq = Pd + q * NM; for (long m = 0; m < NM; m++) on[m] += b * pq[m]; } } }
}

/* 728: adjoint w.r.t. the boundary data tables QAB (NAB x NM) and GBA (NGB) */
static cplx *QBb = NULL, *GBb = NULL; static int DACC = 0; static double *colQ[16], *colG[16], *colFQ = NULL, *colFG = NULL;
static void data_cols(double d, int k) {   /* implicit data columns for d (slot k) */
    long ny = ny_; cplx *e = calloc(ny, sizeof(cplx)), *o = malloc(ny * sizeof(cplx)); cplx ga_s = GA_NODE; cplx qn_s[4096]; memcpy(qn_s, QN, sizeof(qn_s));
    long nfx = NFX; NFX = 0; GA_NODE = 1; for (long m = 0; m < NM; m++) QN[m] = 1; implicit(e, d, o);
    colQ[k] = malloc(NM * nb * 8); colG[k] = malloc(nb * 8);
    for (long m = 0; m < NM; m++) for (long i = 0; i < nb; i++) colQ[k][m * nb + i] = creal(o[i * NM + m]);
    for (long i = 0; i < nb; i++) colG[k][i] = creal(o[i * NM]);
    NFX = nfx; GA_NODE = ga_s; memcpy(QN, qn_s, sizeof(qn_s)); free(e); free(o); }
static void fexp_cols(void) { if (colFQ) return; colFQ = calloc(NM * nb, 8); colFG = calloc(nb, 8);
    for (long m = 1; m < NM; m++) { cplx v[nb]; memset(v, 0, sizeof v); double val = QSGN * (double)m * V0P * V0P; const double *sv_ = SV + m * nb;
        for (long j = 0; j < nb; j++) v[j] += sv_[j] * val; ab_sub(v, m, 0.0, 1.0); bsolve(LMf + m * nb * (KB + 1), v); msm(v, m); fill(v, m); v[PIV[m]] += 1;
        for (long i = 0; i < nb; i++) colFQ[m * nb + i] = creal(v[i]); }
    { cplx v[nb]; memset(v, 0, sizeof v); long p = PIV[0]; for (long j = 0; j < nb; j++) if (j != p) v[j] -= bget(Mb, j, p);
      bsolve(LMf, v); msm(v, 0); fill(v, 0); v[p] = 1; for (long i = 0; i < nb; i++) colFG[i] = creal(v[i]); } }
static void dslot(double u, long nmax, long *j, double *w) { long jj = (long)floor(u); double ww = u - jj; if (jj < 0) { jj = 0; ww = 0; } if (jj >= nmax - 1) { jj = nmax - 2; ww = 1; } *j = jj; *w = ww; }
static void dslotd(double u, long nmax, long *j) { long jj = (long)floor(u + 1e-9); if (jj < 0) jj = 0; if (jj >= nmax - 1) jj = nmax - 2; *j = jj; }
static void impT_data(double d, double tn, const cplx *wb) { if (!DACC) return; int k = -1; for (int i = 0; i < nImp; i++) if (ImpD[i] == d) k = i; double *cq = colQ[k], *cg = colG[k];
    if (NAB) { long j; double w; dslot(tn / H, NAB, &j, &w); for (long m = 1; m < NM; m++) { cplx a = 0; for (long i = 0; i < nb; i++) a += cq[m * nb + i] * wb[i * NM + m]; QBb[j * NM + m] += (1 - w) * a; QBb[(j + 1) * NM + m] += w * a; } }
    if (NGB) { long j; double w; dslot(tn / H, NGB, &j, &w); cplx a = 0; for (long i = 0; i < nb; i++) a += cg[i] * wb[i * NM]; GBb[j] += (1 - w) * a; GBb[j + 1] += w * a; } }
static void fexpT_data(double t, const cplx *zb) { if (!DACC) return; fexp_cols();
    if (NAB) { long j; dslotd(t / H, NAB, &j); for (long m = 1; m < NM; m++) { cplx a = 0; for (long i = 0; i < nb; i++) a += colFQ[m * nb + i] * zb[i * NM + m]; QBb[(j + 1) * NM + m] += a / H; QBb[j * NM + m] -= a / H; } }
    if (NGB) { long j; dslotd(t / H, NGB, &j); cplx a = 0; for (long i = 0; i < nb; i++) a += colFG[i] * zb[i * NM]; GBb[j + 1] += a / H; GBb[j] -= a / H; } }
/* in place: x <- S_st^T x, S_st the linear part of disc_step(st) */
void disc_stepT(long st, double *xre, double *xim) {
    adj_init(); long ny = ny_; double t = st * H; int Mn = (int)M;
    cplx *yb = calloc(ny, sizeof(cplx)), *r = malloc(ny * sizeof(cplx)), *tmp_ = malloc(ny * sizeof(cplx));
    cplx *Wb[Mn], *LIb[Mn], *NEb[Mn], *LInb[Mn], *NEnb[Mn], *Wnb[Mn];
    for (int m = 0; m < Mn; m++) { Wb[m] = calloc(ny, sizeof(cplx)); LIb[m] = calloc(ny, sizeof(cplx)); NEb[m] = calloc(ny, sizeof(cplx)); LInb[m] = calloc(ny, sizeof(cplx)); NEnb[m] = calloc(ny, sizeof(cplx)); Wnb[m] = calloc(ny, sizeof(cplx)); }
    for (long i = 0; i < ny; i++) Wnb[Mn - 1][i] = xre[i] + I * xim[i];   /* output = W_{K}[M-1] */
    for (int kk = K - 1; kk >= 0; kk--) {
        for (int m = 0; m < Mn; m++) { memset(LIb[m], 0, ny * sizeof(cplx)); memset(NEb[m], 0, ny * sizeof(cplx)); memset(LInb[m], 0, ny * sizeof(cplx)); memset(NEnb[m], 0, ny * sizeof(cplx)); }
        for (int m = Mn - 1; m >= 1; m--) {
            blockT(FimpM, LInb[m], Wnb[m], 1); FexpT(NEnb[m], t + tau[m] * H, tmp_); fexpT_data(t + tau[m] * H, NEnb[m]); for (long i = 0; i < ny; i++) Wnb[m][i] += tmp_[i];
            double d = rnd14(H * QD[m * M + m]); blockT(impM(d), Wnb[m], r, 0); impT_data(d, t + tau[m] * H, Wnb[m]);
            for (long i = 0; i < ny; i++) { cplx rb = r[i]; yb[i] += rb;
                for (int j = 0; j < Mn; j++) { LIb[j][i] += H * Q[m * M + j] * rb; NEb[j][i] += H * Q[m * M + j] * rb; }
                for (int j = 1; j < m; j++) { LInb[j][i] += H * QD[m * M + j] * rb; LIb[j][i] -= H * QD[m * M + j] * rb; }
                LIb[m][i] -= H * QD[m * M + m] * rb;
                for (int j = 0; j < m; j++) { NEnb[j][i] += H * QE[m * M + j] * rb; NEb[j][i] -= H * QE[m * M + j] * rb; } } }
        for (long i = 0; i < ny; i++) { LIb[0][i] += LInb[0][i]; NEb[0][i] += NEnb[0][i]; yb[i] += Wnb[0][i]; }
        for (int j = 0; j < Mn; j++) { blockT(FimpM, LIb[j], Wb[j], 0); FexpT(NEb[j], t + tau[j] * H, tmp_); fexpT_data(t + tau[j] * H, NEb[j]); for (long i = 0; i < ny; i++) Wb[j][i] += tmp_[i]; }
        for (int m = 0; m < Mn; m++) { cplx *s_ = Wb[m]; Wb[m] = Wnb[m]; Wnb[m] = s_; memset(Wb[m], 0, ny * sizeof(cplx)); }   /* Wnb now holds bar of this sweep's input */
    }
    for (int m = Mn - 2; m >= 0; m--) { double d = rnd14(H * (tau[m + 1] - tau[m])); blockT(impM(d), Wnb[m + 1], r, 0); impT_data(d, t + tau[m + 1] * H, Wnb[m + 1]);
        FexpT(r, t + tau[m] * H, tmp_); fexpT_data(t + tau[m] * H, r); for (long i = 0; i < ny; i++) Wnb[m][i] += r[i] + d * tmp_[i]; }
    for (long i = 0; i < ny; i++) { yb[i] += Wnb[0][i]; xre[i] = creal(yb[i]); xim[i] = cimag(yb[i]); }
    for (int m = 0; m < Mn; m++) { free(Wb[m]); free(LIb[m]); free(NEb[m]); free(LInb[m]); free(NEnb[m]); free(Wnb[m]); } free(yb); free(r); free(tmp_);
}
void disc_adjtest(int kind, int tr, double t, double d, const double *xre, const double *xim, double *out) {   /* 727 debug: op or its adjoint */
    adj_init(); long ny = ny_; cplx *x = malloc(ny * sizeof(cplx)), *o = malloc(ny * sizeof(cplx)); for (long i = 0; i < ny; i++) x[i] = xre[i] + I * xim[i];
    if (kind == 0) { if (tr) blockT(FimpM, x, o, 0); else Fimp(x, o); }
    else if (kind == 1) { if (tr) FexpT(x, t, o); else Fexp(x, t, o); }
    else { if (tr) blockT(impM(d), x, o, 0); else { GA_NODE = 0; memset(QN, 0, sizeof(QN)); implicit(x, d, o); } }
    for (long i = 0; i < ny; i++) { out[i] = creal(o[i]); out[ny + i] = cimag(o[i]); } free(x); free(o);
}

/* 728: data-bar accumulators: disc_dacc(1) zeroes and enables; disc_dget(qre_im (2*NAB*NM), gre_im (2*NGB)) reads */
void disc_dacc(int on) { DACC = on; free(QBb); free(GBb); QBb = calloc(NAB * NM + 1, sizeof(cplx)); GBb = calloc(NGB + 1, sizeof(cplx)); }
void disc_dget(double *q, double *g) { for (long i = 0; i < NAB * NM; i++) { q[2 * i] = creal(QBb[i]); q[2 * i + 1] = cimag(QBb[i]); } for (long i = 0; i < NGB; i++) { g[2 * i] = creal(GBb[i]); g[2 * i + 1] = cimag(GBb[i]); } }
