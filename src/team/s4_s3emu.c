/* s4_s3emu.c -- lihat s4_s3emu.h. Setiap blok diberi rujukan ke baris yang sama di
 * third_party/team/s3/ekf_algebra_v2.c agar mudah dicocokkan saat kode Role 3 berubah.
 *
 * Aturan penerjemahan C++ ap_fixed -> emulator:
 *   ekf_X_t v = ekspresi;   ->  v = Q(X, ekspresi)      (ekspresi dihitung lebar penuh)
 *   acc += a * b;           ->  acc = Q(acc, acc + a*b)
 *   (ekf_X_t)ekspresi       ->  Q(X, ekspresi)
 *   perbandingan a*b > c*d  ->  dibandingkan lebar penuh (tanpa kuantisasi), sama seperti C++
 */
#include "s4_s3emu.h"

#include <math.h>
#include <string.h>

const char *const s3emu_var_name[S3V_COUNT] = {
    "dx", "U", "D", "W", "q_d", "dyn (dt,R,a,w)", "y_tilde", "f", "g", "S_total", "innov",
    "alpha", "1/x (inv)", "lambda", "ratio", "k_vec", "scale", "d_j_acc", "num", "W_acc",
    "x_nom"};
const char *const s3emu_var_type[S3V_COUNT] = {
    "err", "u", "d", "u", "d", "dyn", "err", "err", "acc", "acc", "acc",
    "acc", "inv", "acc", "acc", "acc", "acc", "acc", "acc", "acc", "nom"};

#define Q(fmt, x, var) apfx_q((x), c->fmt, c->mode, (var) < 0 ? NULL : &st->v[(var)])
#define UGET(U, r, c_) ((r) == (c_) ? 1.0 : ((r) > (c_) ? 0.0 : (U)[S3E_UIDX((r), (c_))]))
#define W_IDX(r, c_) ((r) * (S3E_N + S3E_NQ) + (c_))

static int group_of(int i) { return i / 3; }
static double sc(const s3emu_cfg_t *c, int i) { return ldexp(1.0, c->scale_log2[group_of(i)]); }
static double sh(const s3emu_cfg_t *c, int g_to, int g_from)
{
    /* Phi_n(i,j) = Phi(i,j) * s_j / s_i : pergeseran bit, gratis di hardware. */
    return ldexp(1.0, c->scale_log2[g_from] - c->scale_log2[g_to]);
}

void s3emu_stats_reset(s3emu_stats_t *st)
{
    int i;
    memset(st, 0, sizeof *st);
    for (i = 0; i < S3V_COUNT; i++) apfx_stat_reset(&st->v[i]);
}

s3emu_cfg_t s3emu_cfg_s3types(apfx_mode_t mode)
{
    /* ekf_types_v2.h v2.1 (System_3 856828d), bagian EKF_USE_AP_FIXED. */
    s3emu_cfg_t c;
    memset(&c, 0, sizeof c);
    c.name = "S3 types";
    c.nom = (apfx_fmt_t){32, 12};
    c.err = (apfx_fmt_t){18, 5};
    c.u = (apfx_fmt_t){18, 5};
    c.d = (apfx_fmt_t){27, 9};
    c.acc = (apfx_fmt_t){48, 16};
    c.inv = (apfx_fmt_t){32, 18};
    c.dyn = c.err; /* adapter: dyn.dt = (ekf_err_t)dt; blok F_* juga ekf_err_t */
    c.mode = mode;
    c.d_min = 1.0e-4;
    c.dt_max = 0.2;
    c.innov_max = 150.0;
    return c;
}

s3emu_cfg_t s3emu_cfg_proposal(apfx_mode_t mode)
{
    static const int scale_log2[5] = {1, -4, -5, -7, -11};
    s3emu_cfg_t c = s3emu_cfg_s3types(mode);
    int i;
    c.name = "Usulan Role 4";
    c.u = (apfx_fmt_t){24, 6};
    c.d = (apfx_fmt_t){27, 8};
    c.inv = (apfx_fmt_t){32, 15};
    c.dyn = (apfx_fmt_t){27, 5};
    c.recip_fix = true;
    for(i = 0; i<5;i++) c.scale_log2[i] = scale_log2[i];
    return c;
}

s3emu_cfg_t s3emu_cfg_twin(const s3emu_cfg_t *src)
{
    s3emu_cfg_t c = *src;
    apfx_fmt_t none = {0, 0};
    c.nom = c.err = c.u = c.d = c.acc = c.inv = c.dyn = none;
    return c;
}

/* clamp_D(): D < EKF_D_MIN dijepit ke EKF_D_MIN dan dihitung (counter Role 3). */
static double clamp_D(const s3emu_cfg_t *c, s3emu_stats_t *st, double acc_val)
{
    if (!isfinite(acc_val) || acc_val < Q(acc, c->d_min, -1)) {
        st->clamp_count++;
        return Q(d, c->d_min, S3V_D);
    }
    return Q(d, acc_val, S3V_D);
}

/* Reciprocal.
 * Kode Role 3:  ekf_inv_t inv = (ekf_inv_t)1.0f / (ekf_inv_t)x;
 * Masalah: x dipotong dulu ke ekf_inv_t = ap_fixed<32,18>, yang hanya punya 14 bit pecahan
 * (LSB 6.1e-5). Untuk x = 1e-4 (EKF_D_MIN) pembaginya menjadi 6.1e-5, sehingga 1/x = 16384,
 * bukan 10000 (galat 64 %). R_mag = 0.0025 menjadi 0.00244 (galat 2.4 %).
 * Perbaikan (recip_fix): pembagi tetap dalam presisinya sendiri, hanya HASIL yang dipotong:
 *   ekf_inv_t inv = (ekf_inv_t)(1.0 / x);   // x bertipe ekf_d_t / ekf_acc_t
 */
static double recip(const s3emu_cfg_t *c, s3emu_stats_t *st, double x)
{
    double den = c->recip_fix ? x : Q(inv, x, -1);
    if (den == 0.0) den = 1e-300; /* hardware: pembagian dengan nol; dicatat sebagai saturasi */
    return Q(inv, 1.0 / den, S3V_INV);
}

void s3emu_init(s3emu_state_t *s, const s3emu_cfg_t *c, s3emu_stats_t *st, const float D0[S3E_N])
{
    int i;
    memset(s, 0, sizeof *s);
    for (i = 0; i < S3E_N; i++) {
        double si = sc(c, i);
        s->D[i] = Q(d, (double)D0[i] / (si * si), S3V_D);
    }
}

void s3emu_thornton(s3emu_state_t *s, const s3emu_cfg_t *c, s3emu_stats_t *st, float dt_in,
                    const float R_in[9], const float a_in[3], const float w_in[3],
                    const float qd_in[S3E_NQ])
{
    enum { NC = S3E_N + S3E_NQ };
    double W[S3E_N * NC], Dbar[NC], Fvth[9], Fvba[9], Fthth[9], R[9], a[3], w[3];
    double dt, c_pv, c_tb, s_vth, s_vba;
    int r, cc, i, j, k, m;

    st->thornton_calls++;

    /* Adapter: dyn.dt = (ekf_err_t)dt, dyn.R_q = (ekf_err_t)R_q, ... (ekf_algebra_v2_adapter.c) */
    dt = Q(dyn, dt_in, S3V_DYN);
    for (i = 0; i < 9; i++) R[i] = Q(dyn, R_in[i], S3V_DYN);
    for (i = 0; i < 3; i++) {
        a[i] = Q(dyn, a_in[i], S3V_DYN);
        w[i] = Q(dyn, w_in[i], S3V_DYN);
    }
    /* Validasi dt (v2.1): tolak dt <= 0, NaN/Inf, atau dt > EKF_DT_MAX. */
    if (!isfinite(dt_in) || dt <= 0.0 || dt > Q(dyn, c->dt_max, -1)) {
        st->thornton_skipped++;
        return;
    }
    /* q_d dinormalisasi per kelompok (noise k -> kelompok v, th, ba, bg) lalu (ekf_d_t). */
    for (i = 0; i < S3E_NQ; i++) {
        double sg = ldexp(1.0, c->scale_log2[1 + i / 3]);
        Dbar[S3E_N + i] = Q(d, (double)qd_in[i] / (sg * sg), S3V_QD);
        if (!isfinite(qd_in[i]) || Dbar[S3E_N + i] < 0.0) {
            st->thornton_skipped++;
            return;
        }
    }

    /* Blok aktif Phi (ekf_algebra_v2.c "Bentuk blok F_v_ba ... F_v_th"), ditambah faktor skala. */
    s_vth = sh(c, 1, 2);
    s_vba = sh(c, 1, 3);
    for (r = 0; r < 3; r++) {
        double r0 = R[3 * r], r1 = R[3 * r + 1], r2 = R[3 * r + 2];
        Fvba[3 * r + 0] = Q(dyn, -r0 * dt * s_vba, -1);
        Fvba[3 * r + 1] = Q(dyn, -r1 * dt * s_vba, -1);
        Fvba[3 * r + 2] = Q(dyn, -r2 * dt * s_vba, -1);
        Fvth[3 * r + 0] = Q(dyn, -(r1 * a[2] - r2 * a[1]) * dt * s_vth, -1);
        Fvth[3 * r + 1] = Q(dyn, -(-r0 * a[2] + r2 * a[0]) * dt * s_vth, -1);
        Fvth[3 * r + 2] = Q(dyn, -(r0 * a[1] - r1 * a[0]) * dt * s_vth, -1);
    }
    Fthth[0] = 1.0;
    Fthth[1] = Q(dyn, w[2] * dt, -1);
    Fthth[2] = Q(dyn, -w[1] * dt, -1);
    Fthth[3] = Q(dyn, -w[2] * dt, -1);
    Fthth[4] = 1.0;
    Fthth[5] = Q(dyn, w[0] * dt, -1);
    Fthth[6] = Q(dyn, w[1] * dt, -1);
    Fthth[7] = Q(dyn, -w[0] * dt, -1);
    Fthth[8] = 1.0;
    c_pv = Q(dyn, dt * sh(c, 0, 1), -1); /* = dt bila tanpa skala */
    c_tb = Q(dyn, dt * sh(c, 2, 4), -1);

    /* Langkah 1-2: W kiri = Phi * U (eksploitasi sparsity). */
    for (i = 0; i < S3E_N * NC; i++) W[i] = 0.0;
    for (cc = 0; cc < S3E_N; cc++) {
        for (r = 0; r < 3; r++) {
            double acc = Q(acc, UGET(s->U, r, cc) + c_pv * UGET(s->U, r + 3, cc), S3V_UPD);
            W[W_IDX(r, cc)] = Q(u, acc, S3V_W);
        }
        for (r = 0; r < 3; r++) {
            double acc = Q(acc, UGET(s->U, r + 3, cc), S3V_UPD);
            for (m = 0; m < 3; m++) {
                acc = Q(acc, acc + Fvth[3 * r + m] * UGET(s->U, 6 + m, cc), S3V_UPD);
                acc = Q(acc, acc + Fvba[3 * r + m] * UGET(s->U, 9 + m, cc), S3V_UPD);
            }
            W[W_IDX(r + 3, cc)] = Q(u, acc, S3V_W);
        }
        for (r = 0; r < 3; r++) {
            double acc = Q(acc, -c_tb * UGET(s->U, 12 + r, cc), S3V_UPD);
            for (m = 0; m < 3; m++) acc = Q(acc, acc + Fthth[3 * r + m] * UGET(s->U, 6 + m, cc), S3V_UPD);
            W[W_IDX(r + 6, cc)] = Q(u, acc, S3V_W);
        }
        for (r = 9; r < S3E_N; r++) W[W_IDX(r, cc)] = UGET(s->U, r, cc);
    }
    /* Langkah 3: W kanan = G. */
    for (r = 0; r < 3; r++) {
        for (m = 0; m < 3; m++) W[W_IDX(3 + r, S3E_N + m)] = Q(u, R[3 * r + m], S3V_W);
        W[W_IDX(6 + r, S3E_N + 3 + r)] = 1.0;
        W[W_IDX(9 + r, S3E_N + 6 + r)] = 1.0;
        W[W_IDX(12 + r, S3E_N + 9 + r)] = 1.0;
    }
    /* Langkah 4: D_bar = [D | q_d]. */
    for (i = 0; i < S3E_N; i++) Dbar[i] = s->D[i];

    /* Langkah 5: MWGS in-place, j = 14 .. 0. */
    for (j = S3E_N - 1; j >= 0; j--) {
        double dj = 0.0, inv;
        for (k = 0; k < NC; k++) {
            double wjk = W[W_IDX(j, k)];
            dj = Q(acc, dj + Dbar[k] * wjk * wjk, S3V_DJ);
        }
        s->D[j] = clamp_D(c, st, dj);
        inv = recip(c, st, s->D[j]);
        for (i = 0; i < j; i++) {
            double num = 0.0, uij;
            for (k = 0; k < NC; k++) num = Q(acc, num + Dbar[k] * W[W_IDX(i, k)] * W[W_IDX(j, k)], S3V_NUM);
            uij = Q(u, num * inv, S3V_U);
            s->U[S3E_UIDX(i, j)] = uij;
            for (k = 0; k < NC; k++) {
                double upd = Q(acc, W[W_IDX(i, k)] - uij * W[W_IDX(j, k)], S3V_UPD);
                W[W_IDX(i, k)] = Q(u, upd, S3V_W);
            }
        }
    }

    /* E_orth: baris W akhir harus saling D_bar-ortogonal. Nilai ternormalisasi
     * |<w_i, w_j>_Dbar| / sqrt(<w_i,w_i><w_j,w_j>) mengukur kehilangan ortogonalitas. */
    {
        double nrm[S3E_N], e_max = 0.0;
        for (i = 0; i < S3E_N; i++) {
            nrm[i] = 0.0;
            for (k = 0; k < NC; k++) nrm[i] += Dbar[k] * W[W_IDX(i, k)] * W[W_IDX(i, k)];
        }
        for (j = 1; j < S3E_N; j++)
            for (i = 0; i < j; i++) {
                double dot = 0.0, e;
                for (k = 0; k < NC; k++) dot += Dbar[k] * W[W_IDX(i, k)] * W[W_IDX(j, k)];
                e = (nrm[i] > 0 && nrm[j] > 0) ? fabs(dot) / sqrt(nrm[i] * nrm[j]) : 0.0;
                if (e > e_max) e_max = e;
            }
        if (e_max > st->e_orth_max) st->e_orth_max = e_max;
        st->e_orth_sum += e_max;
    }
}

bool s3emu_bierman_sparse(s3emu_state_t *s, const s3emu_cfg_t *c, s3emu_stats_t *st, int idx,
                          float y_in, float R_in, float gate_in)
{
    double f[S3E_N], g[S3E_N], k[S3E_N], si, R, y, gate, S, innov, alpha, inv_alpha, scale;
    int i, j;

    st->bierman_calls++;
    if (idx < 0 || idx >= S3E_N) return false;
    si = sc(c, idx);

    /* Adapter: (ekf_d_t)R_var, (ekf_err_t)y_tilde, (ekf_d_t)gate. Normalisasi: h_n = e_idx
     * tetap bila y dan R dibagi s_idx dan s_idx^2. */
    R = Q(d, (double)R_in / (si * si), -1);
    y = Q(err, (double)y_in / si, S3V_YT);
    gate = Q(d, gate_in, -1);

    /* v2.1: tolak R_var < EKF_D_MIN atau input tidak finite. */
    if (!isfinite(R_in) || R < Q(d, c->d_min, -1) || !isfinite(y_in)) {
        st->bierman_rejected++;
        return false;
    }

    /* Langkah 1: f = U^T e_idx, g = D f, S_total. */
    S = R;
    for (j = 0; j < idx; j++) f[j] = g[j] = k[j] = 0.0;
    f[idx] = 1.0;
    g[idx] = s->D[idx];
    S = Q(acc, S + g[idx], S3V_S);
    for (j = idx + 1; j < S3E_N; j++) {
        double fv = s->U[S3E_UIDX(idx, j)];
        f[j] = Q(err, fv, S3V_F);
        g[j] = Q(acc, s->D[j] * fv, S3V_G);
        S = Q(acc, S + fv * g[j], S3V_S);
    }
    innov = Q(acc, y - s->dx[idx], S3V_INNOV);

    /* Pre-check |innov| <= EKF_INNOV_MAX dan gating chi-square (lebar penuh). */
    if (innov > Q(acc, c->innov_max, -1) || innov < -Q(acc, c->innov_max, -1)) {
        st->bierman_rejected++;
        return false;
    }
    if (gate > 0.0 && innov * innov > gate * S) {
        st->bierman_rejected++;
        return false;
    }

    /* Langkah 2-3: satu reciprocal per iterasi. */
    alpha = R;
    inv_alpha = recip(c, st, alpha);
    for (j = idx; j < S3E_N; j++) {
        double an = Q(acc, alpha + f[j] * g[j], S3V_ALPHA), inv_n, lambda, ratio;
        if (an < Q(acc, c->d_min, -1)) an = Q(acc, c->d_min, -1);
        inv_n = recip(c, st, an);
        lambda = Q(acc, -f[j] * inv_alpha, S3V_LAMBDA);
        ratio = Q(acc, alpha * inv_n, S3V_RATIO);
        s->D[j] = clamp_D(c, st, Q(acc, s->D[j] * ratio, -1));
        for (i = 0; i < j; i++) {
            double u_old = s->U[S3E_UIDX(i, j)];
            s->U[S3E_UIDX(i, j)] = Q(u, u_old + lambda * k[i], S3V_U);
            k[i] = Q(acc, k[i] + u_old * g[j], S3V_K);
        }
        k[j] = g[j];
        alpha = an;
        inv_alpha = inv_n;
    }

    /* Langkah 4: dx += k * innov / alpha_akhir. */
    scale = Q(acc, innov * inv_alpha, S3V_SCALE);
    for (i = 0; i < S3E_N; i++) s->dx[i] = Q(err, s->dx[i] + k[i] * scale, S3V_DX);
    return true;
}

void s3emu_get_dx(const s3emu_state_t *s, const s3emu_cfg_t *c, float dx[S3E_N])
{
    int i;
    for (i = 0; i < S3E_N; i++) dx[i] = (float)(s->dx[i] * sc(c, i));
}

void s3emu_clear_dx(s3emu_state_t *s) { memset(s->dx, 0, sizeof s->dx); }

void s3emu_get_P(const s3emu_state_t *s, const s3emu_cfg_t *c, double P[S3E_N * S3E_N])
{
    int r, cc, k;
    for (r = 0; r < S3E_N; r++)
        for (cc = 0; cc < S3E_N; cc++) {
            double sum = 0.0;
            for (k = (r > cc ? r : cc); k < S3E_N; k++) sum += UGET(s->U, r, k) * s->D[k] * UGET(s->U, cc, k);
            P[r * S3E_N + cc] = sum * sc(c, r) * sc(c, cc);
        }
}

void s3emu_quant_nominal(const s3emu_cfg_t *c, s3emu_stats_t *st, float *x, int n)
{
    int i;
    for (i = 0; i < n; i++) x[i] = (float)Q(nom, x[i], S3V_NOM);
}
