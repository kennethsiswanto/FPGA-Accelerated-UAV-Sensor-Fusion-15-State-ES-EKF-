#include "s4_apfx.h"

#include <math.h>

void apfx_stat_reset(apfx_stat_t *st)
{
    st->min = INFINITY;
    st->max = -INFINITY;
    st->n = st->n_sat = st->n_uflow = st->n_nan = 0;
}

double apfx_max(apfx_fmt_t f) { return f.W ? ldexp(1.0, f.I - 1) - ldexp(1.0, f.I - f.W) : INFINITY; }

double apfx_lsb(apfx_fmt_t f) { return f.W ? ldexp(1.0, f.I - f.W) : 0.0; }

double apfx_q(double x, apfx_fmt_t f, apfx_mode_t m, apfx_stat_t *st)
{
    double s, r, lo, hi, y;

    if (st) {
        st->n++;
        if (!isfinite(x)) {
            st->n_nan++;
        } else {
            if (x < st->min) st->min = x;
            if (x > st->max) st->max = x;
        }
    }
    if (f.W == 0) return x;
    if (isnan(x)) return 0.0;

    /* Geser ke domain integer: s = x * 2^F, lalu potong (TRN) atau bulatkan (RND). */
    s = ldexp(x, f.W - f.I);
    r = (m.q == APQ_TRN) ? floor(s) : floor(s + 0.5);

    /* Rentang integer W bit bertanda: [-2^(W-1), 2^(W-1) - 1]. */
    lo = -ldexp(1.0, f.W - 1);
    hi = ldexp(1.0, f.W - 1) - 1.0;
    if (r > hi || r < lo) {
        if (st) st->n_sat++;
        if (m.o == APO_SAT || !isfinite(r)) {
            r = (r > hi) ? hi : lo;
        } else {
            /* AP_WRAP: ambil W bit terbawah lalu tafsirkan sebagai two's complement. */
            double span = ldexp(1.0, f.W);
            r = fmod(r - lo, span);
            if (r < 0) r += span;
            r += lo;
        }
    }
    y = ldexp(r, f.I - f.W);
    if (st && y == 0.0 && x != 0.0) st->n_uflow++;
    return y;
}
