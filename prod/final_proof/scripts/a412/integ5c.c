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

static long nb, nq, MM, NTG, KO, M, K, NST, ND, NM, NH;
static double Om, nu, H, *tau, *Q, *QD, *QE, *dv, *ri, *Bd[4], *Pw, *Minv, *MinvA, *Sd, *Cre, *Cim;
static fftw_plan pc2r, pr2c; static fftw_plan p1c2r, p1r2c; static long HASB = 0; static double *bv0, *bv1, *bb2, bRO, *URre, *URim, PEN = 1.0;
static cplx *spec; static double *phys;   /* work: nq x NH spectral, nq x NTG physical */

static double *rd(FILE *f, long n) { double *a = malloc(n * sizeof(double)); if (fread(a, sizeof(double), n, f) != (size_t)n) { fprintf(stderr, "short read\n"); exit(1); } return a; }

/* y: nb x NM complex.  P = B y : nq x NM */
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
    for (long i = 0; i < sz; i++) Nph[i] = bgc[0][i] * f1[i] + bgc[1][i] * f2[i] + f3[i] * bgc[2][i] - f4[i] * bgc[3][i];
    fftw_execute_dft_r2c(pr2c, Nph, spec);
    /* Nm (nq x NM) = spec / NTG ; b = Pw Nm (nb x NM) */
    for (long q = 0; q < nq; q++) for (long m = 0; m < NM; m++) tmp[q * NM + m] = spec[q * NH + m] / (double)NTG;
    cplx *b = P[0];   /* reuse: nb <= nq assumed */
    for (long n = 0; n < nb; n++) { cplx *bn = b + n * NM; memset(bn, 0, NM * sizeof(cplx)); const double *pw = Pw + n * nq;
        for (long q = 0; q < nq; q++) { double w = pw[q]; if (w == 0.0) continue; const cplx *tq = tmp + q * NM; for (long m = 0; m < NM; m++) bn[m] += w * tq[m]; } }
    if (HASB) {   /* 522: upwind inflow penalty  rhs += RO * PEN * [min(U_r,0) omega](RO)_m  at the RO-vertex row */
        static cplx *wm = NULL; static double *wph, *uph; if (!wm) { wm = malloc(NH * sizeof(cplx)); wph = malloc(NTG * 8); uph = malloc(NTG * 8); }
        memset(wm, 0, NH * sizeof(cplx));
        for (long m = 0; m < NM; m++) { cplx s = 0; double m2 = (double)(m * m); for (long n = 0; n < nb; n++) s += (bb2[n] + bv1[n] / bRO - m2 * bv0[n] / (bRO * bRO)) * y[n * NM + m]; wm[m] = -s; }
        fftw_execute_dft_c2r(p1c2r, wm, wph);
        for (long j = 0; j < NTG; j++) { double u = 0; for (long k = 0; k <= KO; k++) u += URre[k * NTG + j] * cos(k * Om * t) - URim[k * NTG + j] * sin(k * Om * t); uph[j] = (u < 0 ? u : 0) * wph[j]; }
        fftw_execute_dft_r2c(p1r2c, uph, wm);
        for (long m = 0; m < NM; m++) { cplx pm = wm[m] / (double)NTG * bRO * PEN; for (long n = 0; n < nb; n++) if (bv0[n] != 0.0) b[n * NM + m] -= bv0[n] * pm; }
    }
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { const double *A = Minv + m * nb * nb;
        for (long i = 0; i < nb; i++) { cplx s = 0; const double *Ai = A + i * nb; for (long j = 0; j < nb; j++) s += Ai[j] * b[j * NM + m]; out[i * NM + m] = -s; } }
}
static void matm(const double *Abase, const cplx *y, cplx *out) {   /* per-m dense nb x nb */
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { const double *A = Abase + m * nb * nb;
        for (long i = 0; i < nb; i++) { cplx s = 0; const double *Ai = A + i * nb; for (long j = 0; j < nb; j++) s += Ai[j] * y[j * NM + m]; out[i * NM + m] = s; } }
}
static void Fimp(const cplx *y, cplx *out) { matm(MinvA, y, out); }
static int didx(double d) { for (int i = 0; i < ND; i++) if (fabs(dv[i] - d) < 1e-12) return i; fprintf(stderr, "d %g not found\n", d); exit(1); }
static void implicit(const cplx *r, double d, cplx *out) {   /* S_d = (Mass + d nu A)^-1 Mass per m, stored after Minv, MinvA in export order */
    int k = didx(d); long S = nb * nb;
    #pragma omp parallel for schedule(static)
    for (long m = 0; m < NM; m++) { const double *A = Sd + (m * ND + k) * S;
        for (long i = 0; i < nb; i++) { cplx s = 0; const double *Ai = A + i * nb; for (long j = 0; j < nb; j++) s += Ai[j] * r[j * NM + m]; out[i * NM + m] = s; } }
}
static double rnd14(double x) { return round(x * 1e14) / 1e14; }

int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb"); long hdr[9]; if (fread(hdr, sizeof(long), 9, f) != 9) return 1;
    nb = hdr[0]; nq = hdr[1]; MM = hdr[2]; NTG = hdr[3]; KO = hdr[4]; M = hdr[5]; K = hdr[6]; NST = hdr[7]; ND = hdr[8]; NM = MM + 1; NH = NTG / 2 + 1;
    double *s3 = rd(f, 3); Om = s3[0]; nu = s3[1]; H = s3[2];
    tau = rd(f, M); Q = rd(f, M * M); QD = rd(f, M * M); QE = rd(f, M * M); dv = rd(f, ND); ri = rd(f, nq);
    for (int d = 0; d < 4; d++) Bd[d] = rd(f, nq * nb);
    Pw = rd(f, nb * nq);
    long S = nb * nb; Minv = malloc(NM * S * sizeof(double)); MinvA = malloc(NM * S * sizeof(double)); Sd = malloc(NM * ND * S * sizeof(double));
    for (long m = 0; m < NM; m++) { double *a = rd(f, S); memcpy(Minv + m * S, a, S * 8); free(a); a = rd(f, S); memcpy(MinvA + m * S, a, S * 8); free(a);
        for (long k = 0; k < ND; k++) { a = rd(f, S); memcpy(Sd + (m * ND + k) * S, a, S * 8); free(a); } }
    long sz = nq * NTG; Cre = malloc((KO + 1) * 4 * sz * sizeof(double)); Cim = malloc((KO + 1) * 4 * sz * sizeof(double));
    for (long k = 0; k <= KO; k++) for (int j = 0; j < 4; j++) { double *a = rd(f, sz); memcpy(Cre + (k * 4 + j) * sz, a, sz * 8); free(a); a = rd(f, sz); memcpy(Cim + (k * 4 + j) * sz, a, sz * 8); free(a); }
    long ny = nb * NM; double *yr = rd(f, ny), *yi = rd(f, ny); fclose(f);
    if (argc > 3) { FILE *g = fopen(argv[3], "rb"); long nbb; if (fread(&nbb, 8, 1, g) != 1 || nbb != nb) { fprintf(stderr, "bdry nb mismatch\n"); return 1; }
        double *a = rd(g, 3 * nb + 1); bv0 = a; bv1 = a + nb; bb2 = a + 2 * nb; bRO = a[3 * nb];
        URre = malloc((KO + 1) * NTG * 8); URim = malloc((KO + 1) * NTG * 8);
        for (long k = 0; k <= KO; k++) { if (fread(URre + k * NTG, 8, NTG, g) != (size_t)NTG || fread(URim + k * NTG, 8, NTG, g) != (size_t)NTG) return 1; }
        fclose(g); HASB = 1; if (getenv("PEN")) PEN = atof(getenv("PEN")); fprintf(stderr, "inflow penalty on, RO %g, PEN %g\n", bRO, PEN); }
    cplx *y = malloc(ny * sizeof(cplx)); for (long i = 0; i < ny; i++) y[i] = yr[i] + I * yi[i];
    if (nb > nq) { fprintf(stderr, "nb > nq\n"); return 1; }
    spec = malloc(nq * NH * sizeof(cplx)); phys = malloc(sz * sizeof(double));
    for (int d = 0; d < 4; d++) { P[d] = malloc(nq * NM * sizeof(cplx)); }
    om = malloc(nq * NM * sizeof(cplx)); omr = malloc(nq * NM * sizeof(cplx)); tmp = malloc(nq * NM * sizeof(cplx));
    f1 = malloc(sz * 8); f2 = malloc(sz * 8); f3 = malloc(sz * 8); f4 = malloc(sz * 8); Nph = malloc(sz * 8);
    int n_ = (int)NTG; pc2r = fftw_plan_many_dft_c2r(1, &n_, (int)nq, spec, NULL, 1, (int)NH, f1, NULL, 1, (int)NTG, FFTW_ESTIMATE);
    { int n1 = (int)NTG; cplx *ti = malloc(NH * sizeof(cplx)); double *to = malloc(NTG * 8);
      p1c2r = fftw_plan_many_dft_c2r(1, &n1, 1, ti, NULL, 1, (int)NH, to, NULL, 1, (int)NTG, FFTW_ESTIMATE);
      p1r2c = fftw_plan_many_dft_r2c(1, &n1, 1, to, NULL, 1, (int)NTG, ti, NULL, 1, (int)NH, FFTW_ESTIMATE); }
    pr2c = fftw_plan_many_dft_r2c(1, &n_, (int)nq, Nph, NULL, 1, (int)NTG, spec, NULL, 1, (int)NH, FFTW_ESTIMATE);
    /* SDC state */
    cplx **W = malloc(M * sizeof(cplx *)), **Wn = malloc(M * sizeof(cplx *)), **LI = malloc(M * sizeof(cplx *)), **NE = malloc(M * sizeof(cplx *)), **LIn = malloc(M * sizeof(cplx *)), **NEn = malloc(M * sizeof(cplx *));
    for (int m = 0; m < M; m++) { W[m] = malloc(ny * sizeof(cplx)); Wn[m] = malloc(ny * sizeof(cplx)); LI[m] = malloc(ny * sizeof(cplx)); NE[m] = malloc(ny * sizeof(cplx)); LIn[m] = malloc(ny * sizeof(cplx)); NEn[m] = malloc(ny * sizeof(cplx)); }
    cplx *r_ = malloc(ny * sizeof(cplx)), *fx = malloc(ny * sizeof(cplx));
    double t = 0.0; clock_t c0 = clock();
    for (long st = 0; st < NST; st++) {
        memcpy(W[0], y, ny * sizeof(cplx));
        for (int m = 0; m < M - 1; m++) { double d = rnd14(H * (tau[m + 1] - tau[m])); Fexp(W[m], t + tau[m] * H, fx);
            for (long i = 0; i < ny; i++) r_[i] = W[m][i] + d * fx[i]; implicit(r_, d, W[m + 1]); }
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
                double d = rnd14(H * QD[m * M + m]); implicit(r_, d, Wn[m]); Fimp(Wn[m], LIn[m]); Fexp(Wn[m], t + tau[m] * H, NEn[m]); }
            cplx **sw = W; W = Wn; Wn = sw;
        }
        if (st < NST - 1) { memcpy(y, W[M - 1], ny * sizeof(cplx)); t += H; }
        if (st % 25 == 0) { fprintf(stderr, "step %ld t %.3f  %.1fs\n", st, t, (double)(clock() - c0) / CLOCKS_PER_SEC); }
    }
    FILE *o = fopen(argv[2], "wb");
    for (int m = 0; m < M; m++) { for (long i = 0; i < ny; i++) { double v = creal(W[m][i]); fwrite(&v, 8, 1, o); } for (long i = 0; i < ny; i++) { double v = cimag(W[m][i]); fwrite(&v, 8, 1, o); } }
    fclose(o); fprintf(stderr, "done %ld steps in %.1fs\n", NST, (double)(clock() - c0) / CLOCKS_PER_SEC);
    return 0;
}
