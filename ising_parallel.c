#define _GNU_SOURCE
/*
 * ising_parallel.c — 2-D Ising Model, 4-core checkerboard parallelism
 *
 * Decomposition : core = (i%2)*2 + (j%2)
 *   core 0 : even rows, even cols   core 1 : even rows, odd cols
 *   core 2 : odd  rows, even cols   core 3 : odd  rows, odd cols
 *
 * Within a Metropolis sweep all 4 cores run simultaneously; no two
 * concurrent sites are adjacent → ΔE reads are race-free without locks.
 * A pthread barrier synchronises between sweeps.
 *
 * Wolff is serial (BFS cluster growth); pixel repaint is parallelised.
 *
 * Color modes (c key):
 *   spin    white/black ±1
 *   core    blue/coral/teal/amber per thread (debug)
 *   energy  red–blue local energy density
 *
 * Build:
 *   gcc -std=c17 -O3 -march=native -Wall -Wextra \
 *       ising_parallel.c -o ising_parallel \
 *       $(sdl2-config --cflags --libs) \
 *       $(pkg-config --cflags --libs SDL2_ttf) \
 *       -lpthread -lm
 */

#include <SDL2/SDL.h>
#include <SDL2/SDL_ttf.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ── layout ──────────────────────────────────────────────────────────────── */

#define L          1024           /* lattice side (must be even)             */
#define NSPINS     ((L)*(L))
#define NTHREADS   4

#define PANEL_W    340
#define SIM_W      800
#define WIN_W      (SIM_W + PANEL_W)
#define WIN_H      800

#define STATS_BUF  2000
#define PLOT_H_PX  75
#define PLOT_W_PX  (PANEL_W - 24)

/* ── physics constants ───────────────────────────────────────────────────── */

#define J          1.0
#define TC         2.26918531   /* Onsager: 2/ln(1+√2)                     */

/* ── lattice & pixel buffer ──────────────────────────────────────────────── */

static int8_t   spin[L][L];
static uint32_t pixels[L * L];   /* BGRA, streamed to SDL texture           */

#define WRAP(x)   (((x) + L) % L)

/* ── simulation state ────────────────────────────────────────────────────── */

typedef struct {
    double T;
    double mag, energy;

    double acc_m, acc_m2, acc_e, acc_e2;
    long   acc_n;

    double chi, Cv, mean_m, mean_e;

    float  hist_m[STATS_BUF];
    float  hist_e[STATS_BUF];
    float  hist_chi[STATS_BUF];
    float  hist_Cv[STATS_BUF];
    int    hist_head, hist_count;

    long   total_sweeps;
    int    use_wolff;
    int    sweeps_per_frame;
} Sim;

/* ── Boltzmann table ─────────────────────────────────────────────────────── */
/* dE = 2J·s·Σnn; Σnn ∈ {-4,-2,0,2,4}; s·Σnn/2+2 → index 0..4            */

static double boltz[5];

static void build_boltz(double T) {
    for (int k = 0; k < 5; k++) {
        double dE = (k - 2) * 4.0 * J;
        boltz[k] = (dE <= 0.0) ? 1.0 : exp(-dE / T);
    }
}
static inline double boltz_prob(int s, int nn) {
    return boltz[(s * nn) / 2 + 2];
}

/* ── per-thread RNG (xoshiro256+) ────────────────────────────────────────── */

typedef struct { uint64_t s[4]; } Rng;

static inline uint64_t rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}
static inline uint64_t rng_next(Rng *r) {
    uint64_t res = rotl64(r->s[0] + r->s[3], 23) + r->s[0];
    uint64_t t   = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3]  = rotl64(r->s[3], 45);
    return res;
}
static inline double rng_double(Rng *r) {
    return (double)(rng_next(r) >> 11) * (1.0 / (double)(1ULL << 53));
}
static void rng_seed(Rng *r, uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        seed += 0x9e3779b97f4a7c15ULL;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = z ^ (z >> 31);
    }
}

/* serial RNG for Wolff & hot-start (main thread only) */
static Rng main_rng;

/* ── barrier ─────────────────────────────────────────────────────────────── */

typedef struct {
    pthread_mutex_t mtx;
    pthread_cond_t  cv;
    int count, generation;
} Barrier;

static Barrier g_barrier;

static void barrier_init(Barrier *b) {
    pthread_mutex_init(&b->mtx, NULL);
    pthread_cond_init(&b->cv, NULL);
    b->count = b->generation = 0;
}
/* Threshold is NTHREADS+1: the 4 workers plus main all call barrier_wait
   on every dispatch.  Using NTHREADS here let main release N-1 workers
   while the Nth remained stuck in pthread_cond_wait — it then missed
   CMD_QUIT and deadlocked on pthread_join.                               */
static void barrier_wait(Barrier *b) {
    pthread_mutex_lock(&b->mtx);
    int gen = b->generation;
    if (++b->count == NTHREADS + 1) {
        b->count = 0;
        b->generation++;
        pthread_cond_broadcast(&b->cv);
    } else {
        while (b->generation == gen)
            pthread_cond_wait(&b->cv, &b->mtx);
    }
    pthread_mutex_unlock(&b->mtx);
}

/* ── thread control ──────────────────────────────────────────────────────── */

typedef enum { CMD_IDLE=0, CMD_SWEEP=1, CMD_PAINT=2, CMD_QUIT=3 } Cmd;

typedef struct {
    int      tid, row_parity, col_parity;
    Rng      rng;
    atomic_int cmd;
    uint32_t *pixels_out;
} Ctx;

static Ctx      g_ctx[NTHREADS];
static pthread_t g_tid[NTHREADS];

/* ── color modes ─────────────────────────────────────────────────────────── */

typedef enum { MODE_SPIN=0, MODE_CORE=1, MODE_ENERGY=2, MODE_COUNT } ColorMode;
static ColorMode g_color_mode = MODE_SPIN;

static const uint32_t core_color_bgra[4] = {
    0xFFD48B3B,   /* BGRA: blue   */
    0xFF3C59E8,   /* BGRA: coral  */
    0xFF759E1D,   /* BGRA: teal   */
    0xFF17A7BA,   /* BGRA: amber  */
};

static inline uint32_t color_for(int i, int j, int tid) {
    switch (g_color_mode) {
    case MODE_SPIN:
        return (spin[i][j] > 0) ? 0xFFF5F0FFu : 0xFF0A0510u;
    case MODE_CORE:
        return core_color_bgra[tid];
    case MODE_ENERGY: {
        int nb = spin[WRAP(i-1)][j] + spin[WRAP(i+1)][j]
               + spin[i][WRAP(j-1)] + spin[i][WRAP(j+1)];
        float e = -(float)(spin[i][j] * nb) * (float)J;
        float t = (e + 4.0f) / 8.0f;
        uint8_t rv = (uint8_t)(t * 200.0f);
        uint8_t bv = (uint8_t)((1.0f - t) * 200.0f);
        return 0xFF000000u | ((uint32_t)rv) | ((uint32_t)bv << 16);
    }
    default: return 0xFF888888u;
    }
}

/* ── Metropolis sub-sweep ────────────────────────────────────────────────── */

static void metropolis_sweep(Ctx *c) {
    const int rp = c->row_parity, cp = c->col_parity;
    for (int i = rp; i < L; i += 2) {
        for (int j = cp; j < L; j += 2) {
            int8_t s = spin[i][j];
            int nn = spin[WRAP(i-1)][j] + spin[WRAP(i+1)][j]
                   + spin[i][WRAP(j-1)] + spin[i][WRAP(j+1)];
            double p = boltz_prob((int)s, nn);
            if (p >= 1.0 || rng_double(&c->rng) < p)
                spin[i][j] = -s;
        }
    }
}

/* ── pixel paint ─────────────────────────────────────────────────────────── */

static void paint_core(Ctx *c) {
    const int rp = c->row_parity, cp = c->col_parity, tid = c->tid;
    for (int i = rp; i < L; i += 2) {
        uint32_t *row = c->pixels_out + i * L;
        for (int j = cp; j < L; j += 2)
            row[j] = color_for(i, j, tid);
    }
}

/* ── worker ──────────────────────────────────────────────────────────────── */

static void *worker(void *arg) {
    Ctx *c = arg;
    for (;;) {
        int cmd;
        while ((cmd = atomic_load_explicit(&c->cmd,
                        memory_order_acquire)) == CMD_IDLE)
            ;
        if (cmd == CMD_QUIT) return NULL;
        if (cmd == CMD_SWEEP) metropolis_sweep(c);
        if (cmd == CMD_PAINT) paint_core(c);
        atomic_store_explicit(&c->cmd, CMD_IDLE, memory_order_release);
        barrier_wait(&g_barrier);
    }
}

/* ── dispatch ────────────────────────────────────────────────────────────── */

static void dispatch(Cmd cmd) {
    /* CMD_QUIT must not use the barrier — workers just return              */
    for (int t = 0; t < NTHREADS; t++)
        atomic_store_explicit(&g_ctx[t].cmd, (int)cmd, memory_order_release);
    if (cmd != CMD_QUIT)
        barrier_wait(&g_barrier);
}

/* ── Wolff cluster (serial BFS) ─────────────────────────────────────────── */

static int      wolff_stack[NSPINS];
static uint32_t wolff_mark[NSPINS];
static uint32_t wolff_gen = 0;

static void wolff_step(double T) {
    int si = (int)(rng_double(&main_rng) * L);
    int sj = (int)(rng_double(&main_rng) * L);
    int8_t s0 = spin[si][sj];
    double p_add = 1.0 - exp(-2.0 * J / T);
    wolff_gen++;

    int top = 0;
    wolff_stack[top++] = si * L + sj;
    wolff_mark[si * L + sj] = wolff_gen;
    spin[si][sj] = -s0;

    static const int dr[4] = {-1,1, 0,0};
    static const int dc[4] = { 0,0,-1,1};

    while (top > 0) {
        int cur = wolff_stack[--top];
        int ci = cur / L, cj = cur % L;
        for (int d = 0; d < 4; d++) {
            int ni = WRAP(ci + dr[d]);
            int nj = WRAP(cj + dc[d]);
            int nk = ni * L + nj;
            if (wolff_mark[nk] != wolff_gen && spin[ni][nj] == s0) {
                if (rng_double(&main_rng) < p_add) {
                    wolff_mark[nk] = wolff_gen;
                    spin[ni][nj]   = -s0;
                    wolff_stack[top++] = nk;
                }
            }
        }
    }
}

/* ── observables ─────────────────────────────────────────────────────────── */

static void measure(Sim *s) {
    long   sum_s = 0;
    double sum_e = 0.0;
    for (int i = 0; i < L; i++)
        for (int j = 0; j < L; j++) {
            int si = spin[i][j];
            sum_s += si;
            sum_e += si * (spin[WRAP(i+1)][j] + spin[i][WRAP(j+1)]);
        }
    s->mag    = (double)sum_s / NSPINS;
    s->energy = -J * sum_e / NSPINS;

    double am = fabs(s->mag);
    s->acc_m  += am;   s->acc_m2 += am * am;
    s->acc_e  += s->energy; s->acc_e2 += s->energy * s->energy;
    s->acc_n  += 1;

    if (s->acc_n > 1) {
        double inv = 1.0 / s->acc_n;
        double mm  = s->acc_m * inv, mm2 = s->acc_m2 * inv;
        double ee  = s->acc_e * inv, ee2 = s->acc_e2 * inv;
        s->mean_m = mm; s->mean_e = ee;
        s->chi    = NSPINS * (mm2 - mm*mm) / s->T;
        s->Cv     = NSPINS * (ee2 - ee*ee) / (s->T * s->T);
    }

    int h = s->hist_head;
    s->hist_m[h]   = (float)fabs(s->mag);
    s->hist_e[h]   = (float)s->energy;
    s->hist_chi[h] = (float)s->chi;
    s->hist_Cv[h]  = (float)s->Cv;
    s->hist_head   = (h + 1) % STATS_BUF;
    if (s->hist_count < STATS_BUF) s->hist_count++;
}

static void sim_reset_acc(Sim *s) {
    s->acc_m = s->acc_m2 = s->acc_e = s->acc_e2 = 0.0;
    s->acc_n = 0; s->chi = s->Cv = 0.0;
}

/* ── SDL helpers ─────────────────────────────────────────────────────────── */

static void set_color(SDL_Renderer *r, uint8_t R, uint8_t G, uint8_t B, uint8_t A) {
    SDL_SetRenderDrawColor(r, R, G, B, A);
}
static void fill_rect(SDL_Renderer *r, int x, int y, int w, int h) {
    SDL_Rect rc = {x,y,w,h};
    SDL_RenderFillRect(r, &rc);
}
static void hline(SDL_Renderer *r, int x1, int x2, int y) {
    SDL_RenderDrawLine(r, x1, y, x2, y);
}

static void draw_text(SDL_Renderer *rend, TTF_Font *font, const char *text,
                      int x, int y, uint8_t R, uint8_t G, uint8_t B) {
    SDL_Color col = {R, G, B, 255};
    SDL_Surface *surf = TTF_RenderUTF8_Blended(font, text, col);
    if (!surf) return;
    SDL_Texture *tex = SDL_CreateTextureFromSurface(rend, surf);
    if (tex) {
        SDL_Rect dst = {x, y, surf->w, surf->h};
        SDL_RenderCopy(rend, tex, NULL, &dst);
        SDL_DestroyTexture(tex);
    }
    SDL_FreeSurface(surf);
}

/* ── ring-buffer plot ────────────────────────────────────────────────────── */

static void draw_plot(SDL_Renderer *rend, TTF_Font *font,
                      const float *buf, int head, int count,
                      int x0, int y0, int pw, int ph,
                      float vmin, float vmax,
                      uint8_t R, uint8_t G, uint8_t B, const char *label) {
    set_color(rend, 12, 12, 22, 255);
    fill_rect(rend, x0, y0, pw, ph);
    set_color(rend, 50, 50, 70, 255);
    SDL_Rect border = {x0, y0, pw, ph};
    SDL_RenderDrawRect(rend, &border);

    if (count < 2) return;

    if (vmin < (float)TC && vmax > (float)TC) {
        float fy = y0 + ph - ((float)TC - vmin) / (vmax - vmin) * ph;
        set_color(rend, 80, 80, 30, 150);
        hline(rend, x0, x0+pw, (int)fy);
    }

    set_color(rend, R, G, B, 220);
    float px_ = 0, py_ = 0;
    for (int k = 0; k < count && k < pw; k++) {
        int   ri  = ((head - count + k) + STATS_BUF) % STATS_BUF;
        float v   = buf[ri];
        float fx  = x0 + (float)k * pw / (count > pw ? count : pw);
        float norm = (vmax > vmin) ? (v - vmin) / (vmax - vmin) : 0.5f;
        norm = (norm < 0.0f) ? 0.0f : (norm > 1.0f) ? 1.0f : norm;
        float fy  = y0 + ph - norm * ph;
        if (k > 0) SDL_RenderDrawLineF(rend, px_, py_, fx, fy);
        px_ = fx; py_ = fy;
    }
    if (font) draw_text(rend, font, label, x0+3, y0+2, R,G,B);
}

/* ── right panel ─────────────────────────────────────────────────────────── */

static const char *mode_names[MODE_COUNT] = { "spin", "core", "energy" };

static void draw_panel(SDL_Renderer *rend, TTF_Font *font_lg, TTF_Font *font_sm,
                       const Sim *s, int recording, int rec_frames) {
    int   px0 = SIM_W + 8;
    char  buf[160];

    /* background + separator */
    set_color(rend, 12, 12, 22, 255);
    fill_rect(rend, SIM_W, 0, PANEL_W, WIN_H);
    set_color(rend, 55, 55, 80, 255);
    SDL_RenderDrawLine(rend, SIM_W, 0, SIM_W, WIN_H);

    draw_text(rend, font_lg, "2D Ising \xe2\x80\x94 4-core parallel", px0, 6, 200,180,255);

    int y = 30;

    /* temperature */
    snprintf(buf, sizeof(buf), "T = %.4f J/k\xe2\x82\x99", s->T);
    draw_text(rend, font_sm, buf, px0, y, 255,255,200);  y += 15;

    snprintf(buf, sizeof(buf), "T\xe2\x82\x9c = %.4f  (T/T\xe2\x82\x9c = %.3f)",
             TC, s->T / TC);
    int cr=180, cg=180, cb=100;
    if (fabs(s->T - TC) < 0.05) { cr=255; cg=100; cb=50; }
    draw_text(rend, font_sm, buf, px0, y, (uint8_t)cr,(uint8_t)cg,(uint8_t)cb);
    y += 15;

    const char *phase = (s->T < TC) ? "Ordered (ferromagnetic)"
                                     : "Disordered (paramagnetic)";
    draw_text(rend, font_sm, phase, px0, y,
              s->T < TC ? 100 : 180, s->T < TC ? 220 : 140, s->T < TC ? 100 : 180);
    y += 16;

    /* temperature bar */
    double Tmax   = 5.0;
    int    bar_w  = PANEL_W - 20, bar_x = SIM_W + 10;
    set_color(rend, 40,40,60, 255);
    fill_rect(rend, bar_x, y, bar_w, 8);
    int fill = (int)(s->T / Tmax * bar_w);
    if (fill > bar_w) fill = bar_w;
    set_color(rend, 100,180,255, 255);
    fill_rect(rend, bar_x, y, fill, 8);
    int tc_x = bar_x + (int)(TC / Tmax * bar_w);
    set_color(rend, 255,150,50,255);
    SDL_RenderDrawLine(rend, tc_x, y-2, tc_x, y+10);
    y += 16;

    snprintf(buf, sizeof(buf), "Algorithm: %s   color: %s",
             s->use_wolff ? "Wolff" : "Metropolis", mode_names[g_color_mode]);
    draw_text(rend, font_sm, buf, px0, y, 160,200,160); y+=14;

    snprintf(buf, sizeof(buf), "Sweeps/frame: %d   Total: %ld",
             s->sweeps_per_frame, s->total_sweeps);
    draw_text(rend, font_sm, buf, px0, y, 120,120,140); y+=14;

    snprintf(buf, sizeof(buf), "Samples: %ld", s->acc_n);
    draw_text(rend, font_sm, buf, px0, y, 120,120,140); y+=16;

    set_color(rend, 50,50,75,255);
    hline(rend, SIM_W+4, WIN_W-4, y); y+=7;

    /* observables */
    struct { const char *nm; double val; uint8_t r,g,b; } obs[] = {
        {"|m|",                 fabs(s->mag), 220,220,255},
        {"\xe2\x9f\xa8|m|\xe2\x9f\xa9",      s->mean_m,    180,180,220},
        {"e  (energy/spin)",    s->energy,    255,200,150},
        {"\xe2\x9f\xa8""e\xe2\x9f\xa9",       s->mean_e,    220,170,120},
        {"\xcf\x87  (suscept.)",s->chi,       150,255,200},
        {"Cv (spec. heat)",     s->Cv,        255,150,200},
    };
    for (int k = 0; k < 6; k++) {
        snprintf(buf, sizeof(buf), "%-20s %9.5f", obs[k].nm, obs[k].val);
        draw_text(rend, font_sm, buf, px0, y, obs[k].r, obs[k].g, obs[k].b);
        y += 14;
    }
    y += 4;

    set_color(rend, 50,50,75,255);
    hline(rend, SIM_W+4, WIN_W-4, y); y+=6;

    /* plots */
    int pw = PLOT_W_PX, ph = PLOT_H_PX, px = SIM_W+8;
    draw_plot(rend,font_sm, s->hist_m,   s->hist_head, s->hist_count,
              px,y, pw,ph, 0.0f,1.0f, 180,180,255, "|m|");
    y += ph+4;
    draw_plot(rend,font_sm, s->hist_e,   s->hist_head, s->hist_count,
              px,y, pw,ph, -2.0f,0.2f, 255,180,100, "energy/spin");
    y += ph+4;
    draw_plot(rend,font_sm, s->hist_chi, s->hist_head, s->hist_count,
              px,y, pw,ph, 0.0f, fmaxf(1.0f,(float)(s->chi*1.2f)),
              100,255,180, "\xcf\x87");
    y += ph+4;
    draw_plot(rend,font_sm, s->hist_Cv,  s->hist_head, s->hist_count,
              px,y, pw,ph, 0.0f, fmaxf(1.0f,(float)(s->Cv*1.2f)),
              255,120,180, "Cv");
    y += ph+6;

    set_color(rend, 50,50,75,255);
    hline(rend, SIM_W+4, WIN_W-4, y); y+=5;

    draw_text(rend,font_sm,"Controls",px0,y,160,160,100); y+=13;
    draw_text(rend,font_sm,"Scroll / \xe2\x86\x91\xe2\x86\x93  temperature",  px0,y,120,120,140); y+=12;
    draw_text(rend,font_sm,"+/-        sweeps per frame",    px0,y,120,120,140); y+=12;
    draw_text(rend,font_sm,"W          Wolff / Metropolis",  px0,y,120,120,140); y+=12;
    draw_text(rend,font_sm,"C          cycle color mode",    px0,y,120,120,140); y+=12;
    draw_text(rend,font_sm,"H          hot start",           px0,y,120,120,140); y+=12;
    draw_text(rend,font_sm,"K          cold start",          px0,y,120,120,140); y+=12;
    draw_text(rend,font_sm,"R          reset accumulators",  px0,y,120,120,140); y+=12;
    draw_text(rend,font_sm,"V          record video",        px0,y,120,120,140); y+=12;
    draw_text(rend,font_sm,"Q / Esc    quit",                px0,y,120,120,140);

    if (recording) {
        if ((SDL_GetTicks()/500)%2 == 0) {
            set_color(rend,220,30,30,255);
            SDL_Rect dot = {WIN_W-22,8,14,14};
            SDL_RenderFillRect(rend, &dot);
        }
        snprintf(buf, sizeof(buf), "REC %ds", rec_frames/60);
        draw_text(rend,font_sm,buf, WIN_W-80,8, 220,30,30);
    }
}

/* ── font loader ─────────────────────────────────────────────────────────── */

static TTF_Font *open_font(int pt) {
    static const char *paths[] = {
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
        "/usr/share/fonts/truetype/ubuntu/Ubuntu-R.ttf",
        "/usr/share/fonts/TTF/DejaVuSans.ttf",
        "/opt/homebrew/share/fonts/dejavu/DejaVuSans.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/Library/Fonts/Arial.ttf",
        NULL
    };
    for (int i = 0; paths[i]; i++) {
        TTF_Font *f = TTF_OpenFont(paths[i], pt);
        if (f) return f;
    }
    const char *env = getenv("ISING_FONT");
    if (env) return TTF_OpenFont(env, pt);
    return NULL;
}

/* ── main ────────────────────────────────────────────────────────────────── */

int main(void) {
    rng_seed(&main_rng, (uint64_t)time(NULL) ^ 0xdeadbeefcafeULL);

    if (SDL_Init(SDL_INIT_VIDEO) < 0) {
        fprintf(stderr, "SDL_Init: %s\n", SDL_GetError()); return 1;
    }
    if (TTF_Init() < 0) {
        fprintf(stderr, "TTF_Init: %s\n", TTF_GetError()); return 1;
    }

    SDL_Window *win = SDL_CreateWindow(
        "2D Ising \xe2\x80\x94 4-core parallel",
        SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED,
        WIN_W, WIN_H, SDL_WINDOW_SHOWN | SDL_WINDOW_RESIZABLE);
    SDL_Renderer *rend = SDL_CreateRenderer(
        win, -1, SDL_RENDERER_ACCELERATED | SDL_RENDERER_PRESENTVSYNC);
    if (!win || !rend) {
        fprintf(stderr, "Window/Renderer: %s\n", SDL_GetError()); return 1;
    }

    SDL_Texture *lattice_tex = SDL_CreateTexture(
        rend, SDL_PIXELFORMAT_BGRA32, SDL_TEXTUREACCESS_STREAMING, L, L);
    if (!lattice_tex) {
        fprintf(stderr, "Texture: %s\n", SDL_GetError()); return 1;
    }

    TTF_Font *font_lg = open_font(15);
    TTF_Font *font_sm = open_font(12);
    if (!font_lg || !font_sm) {
        fprintf(stderr,
            "No TTF font found.\nSet ISING_FONT=/path/to/font.ttf and retry.\n");
        return 1;
    }

    /* ── threads ──────────────────────────────────────────────────────── */
    barrier_init(&g_barrier);
    for (int t = 0; t < NTHREADS; t++) {
        Ctx *c = &g_ctx[t];
        c->tid        = t;
        c->row_parity = t / 2;
        c->col_parity = t % 2;
        c->pixels_out = pixels;
        rng_seed(&c->rng,
            (uint64_t)time(NULL) ^ ((uint64_t)t * 0x9e3779b97f4a7c15ULL));
        atomic_store(&c->cmd, CMD_IDLE);
        pthread_create(&g_tid[t], NULL, worker, c);
    }

    /* ── sim init ─────────────────────────────────────────────────────── */
    static Sim sim;
    memset(&sim, 0, sizeof(sim));
    sim.T = TC * 1.5;
    sim.sweeps_per_frame = 4;
    for (int i = 0; i < L; i++)
        for (int j = 0; j < L; j++)
            spin[i][j] = (int8_t)((rng_next(&main_rng) & 1) ? 1 : -1);
    build_boltz(sim.T);

    /* ── video ────────────────────────────────────────────────────────── */
    FILE    *ffmpeg_pipe = NULL;
    uint8_t *pixel_buf   = NULL;
    int      recording   = 0, rec_frames = 0;

    SDL_SetRenderDrawBlendMode(rend, SDL_BLENDMODE_BLEND);

    int    running    = 1;
    Uint32 last_ticks = SDL_GetTicks();

    while (running) {
        /* ── events ───────────────────────────────────────────────────── */
        SDL_Event ev;
        while (SDL_PollEvent(&ev)) {
            if (ev.type == SDL_QUIT) { running = 0; break; }

            if (ev.type == SDL_KEYDOWN) {
                switch (ev.key.keysym.sym) {
                case SDLK_ESCAPE:
                case SDLK_q:
                    running = 0; break;

                case SDLK_UP:
                    sim.T = fmin(sim.T + 0.05, 10.0);
                    build_boltz(sim.T); sim_reset_acc(&sim); break;
                case SDLK_DOWN:
                    sim.T = fmax(sim.T - 0.05, 0.1);
                    build_boltz(sim.T); sim_reset_acc(&sim); break;

                case SDLK_PLUS: case SDLK_EQUALS:
                    if (sim.sweeps_per_frame < 200) sim.sweeps_per_frame++;
                    break;
                case SDLK_MINUS:
                    if (sim.sweeps_per_frame > 1) sim.sweeps_per_frame--;
                    break;

                case SDLK_w:
                    sim.use_wolff ^= 1; sim_reset_acc(&sim); break;
                case SDLK_c:
                    g_color_mode = (ColorMode)((g_color_mode+1) % MODE_COUNT);
                    break;

                case SDLK_h:
                    for (int i=0;i<L;i++)
                        for (int j=0;j<L;j++)
                            spin[i][j]=(int8_t)((rng_next(&main_rng)&1)?1:-1);
                    sim_reset_acc(&sim); break;
                case SDLK_k:
                    for (int i=0;i<L;i++)
                        for (int j=0;j<L;j++) spin[i][j]=1;
                    sim_reset_acc(&sim); break;
                case SDLK_r:
                    sim_reset_acc(&sim); break;

                case SDLK_v: {
                    if (!recording) {
                        time_t t0 = time(NULL);
                        struct tm *tm0 = localtime(&t0);
                        char fname[64];
                        strftime(fname,sizeof(fname),
                                 "ising_%Y%m%d_%H%M%S.mp4",tm0);
                        char cmd[320];
                        snprintf(cmd,sizeof(cmd),
                            "ffmpeg -y -f rawvideo -pixel_format bgra "
                            "-video_size %dx%d -framerate 60 -i pipe:0 "
                            "-c:v libx264 -preset fast -crf 18 "
                            "-pix_fmt yuv420p %s",
                            WIN_W,WIN_H,fname);
                        ffmpeg_pipe = popen(cmd,"w");
                        if (ffmpeg_pipe) {
                            pixel_buf = malloc((size_t)WIN_W*WIN_H*4);
                            recording=1; rec_frames=0;
                            SDL_Log("Recording: %s",fname);
                        }
                    } else {
                        recording=0;
                        free(pixel_buf); pixel_buf=NULL;
                        pclose(ffmpeg_pipe); ffmpeg_pipe=NULL;
                        SDL_Log("Recording stopped (%d frames)",rec_frames);
                    }
                } break;
                }
            }

            /* scroll wheel → temperature */
            if (ev.type == SDL_MOUSEWHEEL) {
                double dT = (ev.wheel.y > 0) ? 0.05 : -0.05;
                sim.T = fmax(0.1, fmin(10.0, sim.T + dT));
                build_boltz(sim.T); sim_reset_acc(&sim);
            }
        }

        if (!running) break;

        /* ── MC ───────────────────────────────────────────────────────── */
        for (int sw = 0; sw < sim.sweeps_per_frame; sw++) {
            if (sim.use_wolff) wolff_step(sim.T);
            else               dispatch(CMD_SWEEP);
            sim.total_sweeps++;
        }
        measure(&sim);

        /* ── paint (parallel) ─────────────────────────────────────────── */
        dispatch(CMD_PAINT);
        SDL_UpdateTexture(lattice_tex, NULL, pixels, L*4);

        /* ── render ───────────────────────────────────────────────────── */
        set_color(rend, 5,5,12,255);
        SDL_RenderClear(rend);

        SDL_Rect dst = {0, 0, SIM_W, WIN_H};
        SDL_RenderCopy(rend, lattice_tex, NULL, &dst);

        /* lattice overlays */
        {
            char tbuf[64];
            snprintf(tbuf,sizeof(tbuf),"L=%d  T_c=%.4f  4 cores",L,TC);
            draw_text(rend,font_sm,tbuf, 6,6, 180,180,100);
            snprintf(tbuf,sizeof(tbuf),"%s  %d sw/fr",
                     sim.use_wolff?"Wolff":"Metropolis", sim.sweeps_per_frame);
            draw_text(rend,font_sm,tbuf, 6,20, 140,140,160);
        }
        {
            Uint32 now = SDL_GetTicks();
            double fps = 1000.0 / (double)(now - last_ticks + 1);
            last_ticks = now;
            char fbuf[24];
            snprintf(fbuf,sizeof(fbuf),"%.0f fps",fps);
            draw_text(rend,font_sm,fbuf, SIM_W-60,WIN_H-18, 80,80,100);
        }

        draw_panel(rend, font_lg, font_sm, &sim, recording, rec_frames);
        SDL_RenderPresent(rend);

        if (recording && ffmpeg_pipe && pixel_buf) {
            SDL_RenderReadPixels(rend,NULL,SDL_PIXELFORMAT_BGRA32,
                                 pixel_buf,WIN_W*4);
            fwrite(pixel_buf,4,(size_t)WIN_W*WIN_H,ffmpeg_pipe);
            rec_frames++;
        }
    }

    /* ── graceful shutdown ────────────────────────────────────────────── */
    /* Post CMD_QUIT to every worker; they exit their loop and return.
       Do NOT call barrier_wait here — workers never reach the barrier
       when processing CMD_QUIT.                                          */
    dispatch(CMD_QUIT);                  /* issues cmd, skips barrier     */
    for (int t = 0; t < NTHREADS; t++)
        pthread_join(g_tid[t], NULL);

    if (recording && ffmpeg_pipe) pclose(ffmpeg_pipe);
    free(pixel_buf);
    TTF_CloseFont(font_lg);
    TTF_CloseFont(font_sm);
    TTF_Quit();
    SDL_DestroyTexture(lattice_tex);
    SDL_DestroyRenderer(rend);
    SDL_DestroyWindow(win);
    SDL_Quit();
    return 0;
}
