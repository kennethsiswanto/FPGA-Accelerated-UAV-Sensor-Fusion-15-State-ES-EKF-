#define _POSIX_C_SOURCE 200809L
/* s4_team_audit.c -- Audit Role 4 terhadap pipeline integrasi tim (System 5).
 *
 * Menjalankan alur pipeline integrasi (predict Role 1, Thornton Role 3, Bierman
 * sparse untuk baro, yaw magnetometer, dan GNSS tertunda 150 ms dengan
 * rewind/replay, lalu injeksi Role 2) secara lockstep pada 9 konfigurasi:
 *
 *   0  TEAM float     kode Role 3 asli (float) lewat bridge integrasi = acuan tim
 *   1  EMU twin S3    emulator tanpa kuantisasi; harus sama dengan run 0 (validasi emulator)
 *   2  S3 TRN SAT     tipe ekf_types_v2.h apa adanya
 *   3  S3 RND SAT     sama, AP_RND
 *   4  S3 TRN WRAP    sama, AP_WRAP (default Vitis bila AP_SAT lupa ditulis)
 *   5  S3 +recip      S3 TRN SAT + perbaikan reciprocal
 *   6  EMU twin prop  emulator tanpa kuantisasi + normalisasi S_max (kembaran run 7-8)
 *   7  PROP RND SAT   usulan Role 4 (s3emu_cfg_proposal): S_max, recip fix, lebar bit baru
 *   8  PROP TRN SAT   sama, AP_TRN (pembanding TRN vs RND)
 *
 * Keluaran: results/team_audit/{summary.csv, ranges.csv, team_audit.md}
 * Pemakaian: s4_team_audit [flight_input.csv] [folder_hasil] [sweep]
 */
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <direct.h>
static void audit_mkdir(const char *path) { (void)_mkdir(path); }
#else
#include <sys/stat.h>
static void audit_mkdir(const char *path) { (void)mkdir(path, 0755); }
#endif

#include "ekf_algebra_bridge.h"
#include "ekf_frame.h"
#include "ekf_predict.h"
#include "ekf_team_compat.h"
#include "ekf_types.h"
#include "meas_update.h"
#include "s4_s3emu.h"

#define MAX_ROWS 8192
#define BUF_CAP 32
#define NRUN 9
#define N2 (ERR_DIM * ERR_DIM)

typedef struct {
    float t_ms, dt, ax, ay, az, wz;
    int baro_valid, mag_valid, gnss_valid;
    float baro_z, mag_yaw, gnss_ts, gnss_x, gnss_y, gnss_z, gt_px, gt_py, gt_pz, gt_yaw;
} row_t;

typedef struct {
    es_ekf_t ekf;     /* nominal (semua run) + U/D/dx untuk run float tim */
    s3emu_state_t es; /* U/D/dx untuk run emulator */
} filt_t;

typedef struct {
    filt_t f;
    float t_ms, ax, ay, az, wz, dt, baro_z, mag_yaw;
    int baro_valid, mag_valid;
} slot_t;

typedef struct run_s {
    const char *name;
    int emu;
    struct run_s *twin; /* kembaran float untuk E_cov; NULL bila tidak ada */
    s3emu_cfg_t cfg;
    s3emu_stats_t st;
    filt_t f;
    slot_t slots[BUF_CAP];
    int head, count;
    double se_p, se_z, se_v, se_yaw, ecov_sum, ecov_max, dp_max;
    long n, n_cov, gnss_ok, nan_steps;
    double P[N2];
} run_t;

static row_t g_rows[MAX_ROWS];
static run_t g_run[NRUN];
static const ekf_noise_t k_noise = {0.005f, 0.005f, 1.0e-3f, 1.0e-4f};
static const float k_R_baro = 0.35f * 0.35f, k_R_mag = 0.05f * 0.05f;
static const float k_R_gxy = 1.50f * 1.50f, k_R_gz = 2.80f * 2.80f;

static void audit_imu_to_body_ned(const ekf_scalar_t q[4], float ax, float ay, float az, float wz,
                                  ekf_scalar_t acc[3], ekf_scalar_t gyr[3])
{
    ekf_scalar_t R[9], f_ned[3];
    const ekf_scalar_t a_enu[3] = {ax, ay, az};
    const ekf_scalar_t w_flu[3] = {0.0f, 0.0f, wz};
    ekf_quat_to_rot(q, R);
    ekf_enu_to_ned(a_enu, f_ned);
    f_ned[2] -= EKF_GRAVITY;
    acc[0] = R[0] * f_ned[0] + R[3] * f_ned[1] + R[6] * f_ned[2];
    acc[1] = R[1] * f_ned[0] + R[4] * f_ned[1] + R[7] * f_ned[2];
    acc[2] = R[2] * f_ned[0] + R[5] * f_ned[1] + R[8] * f_ned[2];
    ekf_flu_to_frd(w_flu, gyr);
}

/* ------------------------------------------------- backend: float tim atau emulator */
static void bk_thornton(run_t *r, filt_t *f, const ekf_phi_t *phi, const float a[3], const float w[3],
                        const float qd12[NOISE_DIM])
{
    if (!r->emu) {
        ekf_bridge_thornton_time_update(&f->ekf, phi, qd12);
    } else {
        s3emu_thornton(&f->es, &r->cfg, &r->st, phi->dt, phi->R, a, w, qd12);
    }
}

static bool bk_bierman(run_t *r, filt_t *f, int idx, float y, float R, float gate)
{
    if (!r->emu) return ekf_bridge_bierman_scalar_update_sparse(&f->ekf, (uint8_t)idx, y, R, gate, NULL);
    return s3emu_bierman_sparse(&f->es, &r->cfg, &r->st, idx, y, R, gate);
}

static void bk_inject(run_t *r, filt_t *f)
{
    if (r->emu) {
        s3emu_get_dx(&f->es, &r->cfg, f->ekf.dx);
        ekf_inject_and_reset(&f->ekf);
        s3emu_clear_dx(&f->es);
        s3emu_quant_nominal(&r->cfg, &r->st, (float *)&f->ekf.x_nom, NOM_DIM);
    } else {
        ekf_inject_and_reset(&f->ekf);
    }
}

static void audit_step_predict_and_thornton(run_t *r, filt_t *f, float ax, float ay, float az, float wz, float dt)
{
    ekf_scalar_t acc[3], gyr[3], a_unb[3], w_unb[3], qd[NOISE_DIM];
    ekf_phi_t phi;
    int i;
    audit_imu_to_body_ned(f->ekf.x_nom.q, ax, ay, az, wz, acc, gyr);
    for (i = 0; i < 3; i++) {
        a_unb[i] = acc[i] - f->ekf.x_nom.ba[i];
        w_unb[i] = gyr[i] - f->ekf.x_nom.bg[i];
    }
    if (ekf_predict(&f->ekf, acc, gyr, dt, &k_noise, &phi, qd) != EKF_PREDICT_OK) {
        return;
    }
    if (r->emu) s3emu_quant_nominal(&r->cfg, &r->st, (float *)&f->ekf.x_nom, NOM_DIM);
    bk_thornton(r, f, &phi, a_unb, w_unb, qd);
}

static void buf_push(run_t *r, const row_t *x)
{
    slot_t *s = &r->slots[r->head];
    s->f = r->f;
    s->t_ms = x->t_ms;
    s->ax = x->ax;
    s->ay = x->ay;
    s->az = x->az;
    s->wz = x->wz;
    s->dt = x->dt;
    s->baro_valid = x->baro_valid;
    s->baro_z = x->baro_z;
    s->mag_valid = x->mag_valid;
    s->mag_yaw = x->mag_yaw;
    r->head = (r->head + 1) % BUF_CAP;
    if (r->count < BUF_CAP) r->count++;
}

static bool apply_delayed_gnss(run_t *r, const row_t *x, float gate)
{
    int best = -1, back = 0, k;
    float min_diff = 1e9f;
    filt_t work;
    bool ux, uy, uz;
    const ekf_scalar_t gnss_enu[3] = {x->gnss_x, x->gnss_y, x->gnss_z};
    ekf_scalar_t gnss_ned[3];

    for (k = 0; k < r->count; k++) {
        int idx = (r->head - 1 - k + BUF_CAP) % BUF_CAP;
        float d = fabsf(r->slots[idx].t_ms - x->gnss_ts);
        if (d < min_diff) {
            min_diff = d;
            best = idx;
            back = k;
        }
    }
    if (best < 0 || min_diff > 20.0f) return false;
    work = r->slots[best].f;
    ekf_enu_to_ned(gnss_enu, gnss_ned);
    ux = bk_bierman(r, &work, IDX_DP_Y, gnss_ned[1] - work.ekf.x_nom.p[1], k_R_gxy, gate);
    uy = bk_bierman(r, &work, IDX_DP_X, gnss_ned[0] - work.ekf.x_nom.p[0], k_R_gxy, gate);
    uz = bk_bierman(r, &work, IDX_DP_Z, gnss_ned[2] - work.ekf.x_nom.p[2], k_R_gz, gate);
    if (!ux && !uy && !uz) return false;
    bk_inject(r, &work);
    for (k = back; k >= 0; k--) {
        slot_t *s = &r->slots[(r->head - 1 - k + BUF_CAP) % BUF_CAP];
        s->f = work;
        audit_step_predict_and_thornton(r, &work, s->ax, s->ay, s->az, s->wz, s->dt);
        if (s->baro_valid == 1 && bk_bierman(r, &work, IDX_DP_Z, -s->baro_z - work.ekf.x_nom.p[2], k_R_baro, gate))
            bk_inject(r, &work);
        if (s->mag_valid == 1 &&
            bk_bierman(r, &work, IDX_DTH_Z,
                       wrap_pi(ekf_yaw_enu_to_ned(s->mag_yaw) - quat_to_yaw(work.ekf.x_nom.q)), k_R_mag, gate))
            bk_inject(r, &work);
    }
    r->f = work;
    return true;
}

/* ------------------------------------------------- metrik */
static void team_P(const es_ekf_t *e, double P[N2])
{
    int i, j, k;
    for (i = 0; i < ERR_DIM; i++)
        for (j = 0; j < ERR_DIM; j++) {
            double s = 0.0;
            for (k = (i > j ? i : j); k < ERR_DIM; k++) s += (double)e->U[U_IDX(i, k)] * e->D[k] * e->U[U_IDX(j, k)];
            P[i * ERR_DIM + j] = s;
        }
}

static double wrapd(double a)
{
    a = fmod(a + 3.14159265358979323846, 2.0 * 3.14159265358979323846);
    if (a < 0) a += 2.0 * 3.14159265358979323846;
    return a - 3.14159265358979323846;
}

static int load_rows(const char *path)
{
    FILE *fp = fopen(path, "r");
    char line[512];
    int n = 0;
    if (!fp) return -1;
    if (!fgets(line, sizeof line, fp)) {
        fclose(fp);
        return -1;
    }
    while (n < MAX_ROWS && fgets(line, sizeof line, fp)) {
        row_t *r = &g_rows[n];
        if (sscanf(line, "%f,%f,%f,%f,%f,%f,%d,%f,%d,%f,%d,%f,%f,%f,%f,%f,%f,%f,%f", &r->t_ms, &r->dt, &r->ax,
                   &r->ay, &r->az, &r->wz, &r->baro_valid, &r->baro_z, &r->mag_valid, &r->mag_yaw,
                   &r->gnss_valid, &r->gnss_ts, &r->gnss_x, &r->gnss_y, &r->gnss_z, &r->gt_px, &r->gt_py,
                   &r->gt_pz, &r->gt_yaw) == 19)
            n++;
    }
    fclose(fp);
    return n;
}

/* ------------------------------------------------- konfigurasi */
static void setup_runs(void)
{
    apfx_mode_t trn_sat = {APQ_TRN, APO_SAT}, rnd_sat = {APQ_RND, APO_SAT}, trn_wrap = {APQ_TRN, APO_WRAP};
    s3emu_cfg_t s3 = s3emu_cfg_s3types(trn_sat), s3fix = s3, prop = s3emu_cfg_proposal(rnd_sat);
    int i;

    s3fix.recip_fix = true;
    memset(g_run, 0, sizeof g_run);
    g_run[0] = (run_t){.name = "TEAM float (System_3 asli)", .emu = 0, .twin = NULL};
    g_run[1] = (run_t){.name = "EMU twin S3 (tanpa kuantisasi)", .emu = 1, .twin = &g_run[0], .cfg = s3emu_cfg_twin(&s3)};
    g_run[2] = (run_t){.name = "S3 types TRN SAT", .emu = 1, .twin = &g_run[1], .cfg = s3};
    g_run[3] = (run_t){.name = "S3 types RND SAT", .emu = 1, .twin = &g_run[1], .cfg = s3emu_cfg_s3types(rnd_sat)};
    g_run[4] = (run_t){.name = "S3 types TRN WRAP", .emu = 1, .twin = &g_run[1], .cfg = s3emu_cfg_s3types(trn_wrap)};
    g_run[5] = (run_t){.name = "S3 types + recip fix", .emu = 1, .twin = &g_run[1], .cfg = s3fix};
    g_run[6] = (run_t){.name = "EMU twin usulan (S_max)", .emu = 1, .twin = NULL, .cfg = s3emu_cfg_twin(&prop)};
    g_run[7] = (run_t){.name = "Usulan Role 4 RND SAT", .emu = 1, .twin = &g_run[6], .cfg = prop};
    prop.mode = trn_sat;
    g_run[8] = (run_t){.name = "Usulan Role 4 TRN SAT", .emu = 1, .twin = &g_run[6], .cfg = prop};
    for (i = 0; i < NRUN; i++) s3emu_stats_reset(&g_run[i].st);
}

static void init_run(run_t *r, const row_t *x0, const row_t *x1)
{
    const ekf_scalar_t d_init[ERR_DIM] = {
        0.10f, 0.10f, 0.10f,
        0.01f, 0.01f, 0.01f,
        1.0e-4f, 1.0e-4f, 1.0e-4f,
        1.0e-4f, 1.0e-4f, 1.0e-4f,
        1.0e-4f, 1.0e-4f, 1.0e-4f
    };
    const ekf_scalar_t p0_enu[3] = {x0->gt_px, x0->gt_py, x0->gt_pz};
    const ekf_scalar_t p1_enu[3] = {x1->gt_px, x1->gt_py, x1->gt_pz};
    ekf_scalar_t p0_ned[3], p1_ned[3], v0_ned[3];
    float dt0 = (x1->t_ms - x0->t_ms) * 1.0e-3f;
    int k;

    ekf_enu_to_ned(p0_enu, p0_ned);
    ekf_enu_to_ned(p1_enu, p1_ned);
    if (isfinite((double)dt0) && dt0 > 1.0e-5f) {
        for (k = 0; k < 3; k++) v0_ned[k] = (p1_ned[k] - p0_ned[k]) / dt0;
    } else {
        v0_ned[0] = v0_ned[1] = v0_ned[2] = 0.0f;
    }

    ekf_system_reset_init(&r->f.ekf, NULL, p0_ned, v0_ned, ekf_yaw_enu_to_ned(x0->gt_yaw), d_init);
    if (r->emu) s3emu_init(&r->f.es, &r->cfg, &r->st, r->f.ekf.D);
}

static void run_step(run_t *r, const row_t *x, const double gt_v_ned[3])
{
    const float gate = MAHALANOBIS_THRESH_1DOF;
    double ex, ey, ez, ev2 = 0.0, ey2;
    ekf_scalar_t p_enu[3];
    int i;

    buf_push(r, x);
    audit_step_predict_and_thornton(r, &r->f, x->ax, x->ay, x->az, x->wz, x->dt);
    if (x->baro_valid == 1 && bk_bierman(r, &r->f, IDX_DP_Z, -x->baro_z - r->f.ekf.x_nom.p[2], k_R_baro, gate))
        bk_inject(r, &r->f);
    if (x->mag_valid == 1 &&
        bk_bierman(r, &r->f, IDX_DTH_Z,
                   wrap_pi(ekf_yaw_enu_to_ned(x->mag_yaw) - quat_to_yaw(r->f.ekf.x_nom.q)), k_R_mag, gate))
        bk_inject(r, &r->f);
    if (x->gnss_valid == 1 && apply_delayed_gnss(r, x, gate)) r->gnss_ok++;

    if (r->emu)
        s3emu_get_P(&r->f.es, &r->cfg, r->P);
    else
        team_P(&r->f.ekf, r->P);

    ekf_ned_to_enu(r->f.ekf.x_nom.p, p_enu);
    ex = p_enu[0] - x->gt_px;
    ey = p_enu[1] - x->gt_py;
    ez = p_enu[2] - x->gt_pz;
    for (i = 0; i < 3; i++) ev2 += (r->f.ekf.x_nom.v[i] - gt_v_ned[i]) * (r->f.ekf.x_nom.v[i] - gt_v_ned[i]);
    ey2 = wrapd(ekf_yaw_ned_to_enu(quat_to_yaw(r->f.ekf.x_nom.q)) - x->gt_yaw);
    if (!isfinite(ex + ey + ez + ev2 + ey2)) {
        r->nan_steps++;
        return;
    }
    r->se_p += ex * ex + ey * ey + ez * ez;
    r->se_z += ez * ez;
    r->se_v += ev2;
    r->se_yaw += ey2 * ey2;
    r->n++;
}

/* E_cov = ||P - P_twin||_F / ||P_twin||_F, dan selisih posisi terbesar terhadap twin. */
static void compare_twin(run_t *r)
{
    const run_t *t = r->twin;
    double num = 0.0, den = 0.0, e, dp = 0.0;
    int i;
    for (i = 0; i < N2; i++) {
        num += (r->P[i] - t->P[i]) * (r->P[i] - t->P[i]);
        den += t->P[i] * t->P[i];
    }
    e = den > 0 ? sqrt(num / den) : 0.0;
    if (!isfinite(e)) e = 1e9;
    r->ecov_sum += e;
    if (e > r->ecov_max) r->ecov_max = e;
    r->n_cov++;
    for (i = 0; i < 3; i++) {
        double d = fabs((double)r->f.ekf.x_nom.p[i] - t->f.ekf.x_nom.p[i]);
        if (!isfinite(d)) d = 1e9;
        if (d > dp) dp = d;
    }
    if (dp > r->dp_max) r->dp_max = dp;
}

/* ------------------------------------------------- laporan */
static void fmt_name(char *buf, size_t n, apfx_fmt_t f)
{
    if (f.W)
        snprintf(buf, n, "ap_fixed<%d,%d>", f.W, f.I);
    else
        snprintf(buf, n, "double");
}

static apfx_fmt_t fmt_of(const s3emu_cfg_t *c, int v)
{
    const char *t = s3emu_var_type[v];
    if (!strcmp(t, "err")) return c->err;
    if (!strcmp(t, "u")) return c->u;
    if (!strcmp(t, "d")) return c->d;
    if (!strcmp(t, "inv")) return c->inv;
    if (!strcmp(t, "nom")) return c->nom;
    if (!strcmp(t, "dyn")) return c->dyn;
    return c->acc;
}

static void write_reports(const char *dir, int n_rows, uint32_t team_clamps)
{
    char path[1024], fn[40];
    FILE *fs, *fr, *md;
    int i, v;

    audit_mkdir(dir);
    snprintf(path, sizeof path, "%s/summary.csv", dir);
    fs = fopen(path, "w");
    snprintf(path, sizeof path, "%s/ranges.csv", dir);
    fr = fopen(path, "w");
    snprintf(path, sizeof path, "%s/team_audit.md", dir);
    md = fopen(path, "w");
    if (!fs || !fr || !md) {
        fprintf(stderr, "tidak dapat menulis ke %s\n", dir);
        if (fs) fclose(fs);
        if (fr) fclose(fr);
        if (md) fclose(md);
        return;
    }

    fprintf(fs, "run,name,rmse_pos3d_m,rmse_z_m,rmse_vel_mps,rmse_yaw_rad,gnss_applied,d_clamps,"
                "ecov_mean,ecov_max,dpos_max_m,eorth_max,nan_steps,thornton_skipped,bierman_rejected\n");
    fprintf(fr, "run,variable,type,format,min,max,format_max,lsb,assignments,saturations,underflows,nan\n");

    for (i = 0; i < NRUN; i++) {
        run_t *r = &g_run[i];
        double n = r->n ? (double)r->n : 1.0;
        double ecm = r->n_cov ? r->ecov_sum / r->n_cov : 0.0;
        unsigned long long clamps = r->emu ? (unsigned long long)r->st.clamp_count : (unsigned long long)team_clamps;
        fprintf(fs, "%d,\"%s\",%.6e,%.6e,%.6e,%.6e,%ld,%llu,%.6e,%.6e,%.6e,%.6e,%ld,%llu,%llu\n", i, r->name,
                sqrt(r->se_p / n), sqrt(r->se_z / n), sqrt(r->se_v / n), sqrt(r->se_yaw / n), r->gnss_ok, clamps,
                ecm, r->ecov_max, r->dp_max, r->st.e_orth_max, r->nan_steps,
                (unsigned long long)r->st.thornton_skipped, (unsigned long long)r->st.bierman_rejected);
    }
    fprintf(md, "# Audit Role 4 terhadap pipeline integrasi (dibangkitkan otomatis)\n\n");
    fprintf(md, "Data: `datasets/flight_input.csv` (%d langkah IMU 100 Hz). Terintegrasi penuh (v2).\n", n_rows);
    fprintf(md, "Twin = konfigurasi yang sama tanpa kuantisasi. E_cov = ||P - P_twin||_F / ||P_twin||_F.\n");
    fprintf(md, "Ground truth hanya posisi dan yaw; kecepatan acuan = beda pusat posisi GT.\n\n");
    fprintf(md, "| # | Konfigurasi | RMSE pos [m] | RMSE vel [m/s] | RMSE yaw [rad] | GNSS | clamp D | E_cov rata2 | E_cov maks | dpos maks [m] | E_orth maks | NaN |\n");
    fprintf(md, "|---|---|---|---|---|---|---|---|---|---|---|---|\n");
    for (i = 0; i < NRUN; i++) {
        run_t *r = &g_run[i];
        double n = r->n ? (double)r->n : 1.0;
        char clamp[24], ec[48], em[24], dp[24], eo[24];
        if (r->emu) snprintf(clamp, sizeof clamp, "%llu", (unsigned long long)r->st.clamp_count);
        else snprintf(clamp, sizeof clamp, "%lu", (unsigned long)team_clamps);
        if (r->twin) {
            snprintf(ec, sizeof ec, "%.2e", r->n_cov ? r->ecov_sum / r->n_cov : 0.0);
            snprintf(em, sizeof em, "%.2e", r->ecov_max);
            snprintf(dp, sizeof dp, "%.2e", r->dp_max);
        } else {
            snprintf(ec, sizeof ec, "-");
            snprintf(em, sizeof em, "-");
            snprintf(dp, sizeof dp, "-");
        }
        if (r->emu) snprintf(eo, sizeof eo, "%.2e", r->st.e_orth_max);
        else snprintf(eo, sizeof eo, "-");
        fprintf(md, "| %d | %s | %.4f | %.4f | %.4f | %ld | %s | %s | %s | %s | %s | %ld |\n", i, r->name,
                sqrt(r->se_p / n), sqrt(r->se_v / n), sqrt(r->se_yaw / n), r->gnss_ok, clamp, ec, em, dp, eo,
                r->nan_steps);
    }

    for (i = 1; i < NRUN; i++) {
        run_t *r = &g_run[i];
        if (i == 2 || i == 7) {
            fprintf(md, "\n## Rentang dinamis dan kesalahan: run %d (%s)\n\n", i, r->name);
            fprintf(md, "| Variabel | Tipe | Format | min | max | maks format | LSB | penugasan | saturasi | underflow ke 0 |\n");
            fprintf(md, "|---|---|---|---|---|---|---|---|---|---|\n");
        }
        for (v = 0; v < S3V_COUNT; v++) {
            const apfx_stat_t *s = &r->st.v[v];
            apfx_fmt_t f = fmt_of(&r->cfg, v);
            fmt_name(fn, sizeof fn, f);
            if (!s->n) continue;
            fprintf(fr, "%d,\"%s\",%s,\"%s\",%.6e,%.6e,%.6e,%.6e,%llu,%llu,%llu,%llu\n", i, s3emu_var_name[v],
                    s3emu_var_type[v], fn, s->min, s->max, apfx_max(f), apfx_lsb(f), (unsigned long long)s->n,
                    (unsigned long long)s->n_sat, (unsigned long long)s->n_uflow, (unsigned long long)s->n_nan);
            if (i == 2 || i == 7)
                fprintf(md, "| %s | %s | %s | %.3g | %.3g | %.3g | %.3g | %llu | %llu | %llu |\n", s3emu_var_name[v],
                        s3emu_var_type[v], fn, s->min, s->max, apfx_max(f), apfx_lsb(f), (unsigned long long)s->n,
                        (unsigned long long)s->n_sat, (unsigned long long)s->n_uflow);
        }
    }
    fprintf(md, "\nS_max usulan (log2 per kelompok p, v, th, ba, bg): %d, %d, %d, %d, %d\n", g_run[7].cfg.scale_log2[0],
            g_run[7].cfg.scale_log2[1], g_run[7].cfg.scale_log2[2], g_run[7].cfg.scale_log2[3], g_run[7].cfg.scale_log2[4]);
    fclose(fs);
    fclose(fr);
    fclose(md);
}

/* Mode sweep: bandingkan lebar bit kandidat terhadap kembaran float usulan (S_max). */
static run_t g_sw[16];

static void sweep(int n_rows, const char *dir)
{
    const apfx_mode_t trn = {APQ_TRN, APO_SAT}, rnd = {APQ_RND, APO_SAT};
    const apfx_fmt_t b18 = {18, 5}, b24 = {24, 5}, b27 = {27, 5}, d9 = {27, 9}, d8 = {27, 8}, i18 = {32, 18}, i15 = {32, 15}, u6 = {24, 6};
    struct {
        const char *name;
        apfx_fmt_t dyn, err, u, d, inv;
        apfx_mode_t m;
    } V[] = {{"lebar S3 (u18 d27,9 inv32,18) TRN", b18, b18, b18, d9, i18, trn},
             {"u24", b18, b18, b24, d9, i18, trn},
             {"u24 RND", b18, b18, b24, d9, i18, rnd},
             {"u24 d27,8 RND", b18, b18, b24, d8, i18, rnd},
             {"u24 d27,8 dyn27 RND", b27, b18, b24, d8, i18, rnd},
             {"u24 d27,8 inv32,15 RND", b18, b18, b24, d8, i15, rnd},
             {"u24 d27,8 dyn27 inv32,15 RND", b27, b18, b24, d8, i15, rnd},
             {"u24 d27,8 dyn27 inv32,15 TRN", b27, b18, b24, d8, i15, trn},
             {"u27 err24 d27,8 dyn27 inv32,15 RND", b27, b24, b27, d8, i15, rnd},
             {"u24,6 d27,8 dyn27 inv32,15 RND", b27, b18, u6, d8, i15, rnd}};
    const int nv = (int)(sizeof V / sizeof V[0]);
    s3emu_cfg_t base = s3emu_cfg_proposal(trn);
    int i, k;
    char path[1024];
    FILE *csv;

    memset(g_sw, 0, sizeof g_sw);
    g_sw[0] = (run_t){.name = "twin", .emu = 1, .cfg = s3emu_cfg_twin(&base)};
    for (i = 0; i < nv; i++) {
        s3emu_cfg_t c = base;
        c.dyn = V[i].dyn;
        c.err = V[i].err;
        c.u = V[i].u;
        c.d = V[i].d;
        c.inv = V[i].inv;
        c.mode = V[i].m;
        g_sw[i + 1] = (run_t){.name = V[i].name, .emu = 1, .twin = &g_sw[0], .cfg = c};
    }
    for (i = 0; i <= nv; i++) {
        s3emu_stats_reset(&g_sw[i].st);
        init_run(&g_sw[i], &g_rows[0], &g_rows[1]);
    }
    for (k = 0; k < n_rows; k++) {
        int a = k > 0 ? k - 1 : k, b = k + 1 < n_rows ? k + 1 : k;
        double span = (g_rows[b].t_ms - g_rows[a].t_ms) * 1e-3;
        /* Central difference GT velocity in NED: (dN, dE, -dU) / span */
        double gt_v_ned[3] = {(g_rows[b].gt_py - g_rows[a].gt_py) / span,
                              (g_rows[b].gt_px - g_rows[a].gt_px) / span,
                              -(g_rows[b].gt_pz - g_rows[a].gt_pz) / span};
        for (i = 0; i <= nv; i++) run_step(&g_sw[i], &g_rows[k], gt_v_ned);
        for (i = 1; i <= nv; i++) compare_twin(&g_sw[i]);
    }
    audit_mkdir(dir);
    snprintf(path, sizeof path, "%s/sweep.csv", dir);
    csv = fopen(path, "w");
    if (!csv) {
        fprintf(stderr, "peringatan: tidak dapat menulis %s\n", path);
    } else {
        fprintf(csv, "candidate,rmse_pos3d_m,rmse_yaw_rad,ecov_mean,ecov_max,dpos_max_m,eorth_max,saturations,gnss_applied,rejected\n");
    }
    printf("%-36s %9s %9s %9s %9s %9s %8s %6s %6s %6s\n", "kandidat (S_max + recip fix)", "pos[m]", "yaw[rad]", "Ecov_avg",
           "Ecov_max", "dpos_max", "Eorth", "sat", "GNSS", "tolak");
    for (i = 0; i <= nv; i++) {
        run_t *r = &g_sw[i];
        double n = r->n ? (double)r->n : 1.0;
        unsigned long long sat = 0;
        int v;
        for (v = 0; v < S3V_COUNT; v++)
            if (v != S3V_YT) sat += r->st.v[v].n_sat;
        printf("%-36s %9.4f %9.4f %9.2e %9.2e %9.2e %8.1e %6llu %6ld %6llu\n", r->name, sqrt(r->se_p / n), sqrt(r->se_yaw / n),
               r->n_cov ? r->ecov_sum / r->n_cov : 0.0, r->ecov_max, r->dp_max, r->st.e_orth_max, sat, r->gnss_ok,
               (unsigned long long)r->st.bierman_rejected);
        if (csv)
            fprintf(csv, "\"%s\",%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%llu,%ld,%llu\n", r->name, sqrt(r->se_p / n),
                    sqrt(r->se_yaw / n), r->n_cov ? r->ecov_sum / r->n_cov : 0.0, r->ecov_max, r->dp_max,
                    r->st.e_orth_max, sat, r->gnss_ok, (unsigned long long)r->st.bierman_rejected);
    }
    if (csv) fclose(csv);
}

int main(int argc, char **argv)
{
    const char *in = argc > 1 ? argv[1] : "datasets/flight_input.csv";
    const char *dir = argc > 2 ? argv[2] : "results/team_audit";
    int n_rows = load_rows(in), k, i;
    uint32_t team_clamps;

    if (n_rows < 3) {
        fprintf(stderr, "gagal membaca %s\n", in);
        return 1;
    }
    if (argc > 3 && !strcmp(argv[3], "sweep")) {
        sweep(n_rows, dir);
        return 0;
    }
    setup_runs();
    for (i = 0; i < NRUN; i++) init_run(&g_run[i], &g_rows[0], &g_rows[1]);
    ekf_bridge_reset_status();

    for (k = 0; k < n_rows; k++) {
        int a = k > 0 ? k - 1 : k, b = k + 1 < n_rows ? k + 1 : k;
        double span = (g_rows[b].t_ms - g_rows[a].t_ms) * 1e-3;
        double gt_v_ned[3] = {(g_rows[b].gt_py - g_rows[a].gt_py) / span,
                              (g_rows[b].gt_px - g_rows[a].gt_px) / span,
                              -(g_rows[b].gt_pz - g_rows[a].gt_pz) / span};
        for (i = 0; i < NRUN; i++) run_step(&g_run[i], &g_rows[k], gt_v_ned);
        for (i = 0; i < NRUN; i++)
            if (g_run[i].twin) compare_twin(&g_run[i]);
    }
    team_clamps = ekf_bridge_get_clamp_count();

    printf("%-32s %9s %9s %9s %6s %8s %9s %9s %9s\n", "konfigurasi", "pos[m]", "vel[m/s]", "yaw[rad]", "GNSS",
           "clampD", "Ecov_max", "dpos_max", "Eorth");
    for (i = 0; i < NRUN; i++) {
        run_t *r = &g_run[i];
        double n = r->n ? (double)r->n : 1.0;
        unsigned long long cl = r->emu ? (unsigned long long)r->st.clamp_count : (unsigned long long)team_clamps;
        printf("%-32s %9.4f %9.4f %9.4f %6ld %8llu %9.2e %9.2e %9.2e%s\n", r->name, sqrt(r->se_p / n),
               sqrt(r->se_v / n), sqrt(r->se_yaw / n), r->gnss_ok, cl,
               r->ecov_max, r->dp_max, r->st.e_orth_max, r->nan_steps ? "  NaN!" : "");
    }
    write_reports(dir, n_rows, team_clamps);
    printf("laporan: %s/team_audit.md\n", dir);
    return 0;
}
