# 2D Ising Model — 4-core checkerboard parallel simulation

A real-time interactive simulation of the two-dimensional ferromagnetic Ising
model, written in C17 with SDL2 rendering and POSIX threads.  Two Monte Carlo
algorithms are implemented: Metropolis single-spin-flip and Wolff single-cluster
flip.  The Metropolis sweep is parallelised across four cores using a
checkerboard decomposition that is race-free without any locks.

---

## Contents

1. [Physics background](#1-physics-background)
   - 1.1 The model and its Hamiltonian
   - 1.2 The partition function and free energy
   - 1.3 The phase transition
   - 1.4 Onsager's exact solution
   - 1.5 Observable quantities
   - 1.6 Critical slowing-down
2. [Monte Carlo algorithms](#2-monte-carlo-algorithms)
   - 2.1 Detailed balance and ergodicity
   - 2.2 Metropolis–Hastings
   - 2.3 The Boltzmann lookup table
   - 2.4 Wolff cluster algorithm
3. [Parallelisation](#3-parallelisation)
   - 3.1 Why naive parallelism fails
   - 3.2 Checkerboard decomposition
   - 3.3 Thread model and barrier protocol
   - 3.4 The barrier bug and its fix
   - 3.5 RNG per thread
4. [Code structure](#4-code-structure)
5. [Observables and statistics](#5-observables-and-statistics)
6. [Rendering](#6-rendering)
7. [Build](#7-build)
8. [Controls](#8-controls)
9. [Tuning and extending](#9-tuning-and-extending)

---

## 1. Physics background

### 1.1 The model and its Hamiltonian

The Ising model places a binary spin variable σᵢ ∈ {−1, +1} on every site i of
a two-dimensional square lattice with L × L sites and periodic boundary
conditions.  Spins represent magnetic moments that can point either up (+1) or
down (−1).  The energy of a configuration {σ} is given by the Hamiltonian

```
H = −J Σ_{⟨i,j⟩} σᵢ σⱼ
```

where the sum runs over all nearest-neighbour pairs ⟨i,j⟩ (each pair counted
once), and J > 0 is the ferromagnetic coupling constant.  In our units J = kB =
1, so temperature is measured in units of J/kB.

A nearest-neighbour pair contributes −J when both spins are aligned (σᵢσⱼ = +1)
and +J when they are anti-aligned (σᵢσⱼ = −1).  The ground state (T = 0) is
therefore fully aligned: all spins up or all spins down.

### 1.2 The partition function and free energy

Statistical mechanics says the probability of finding the system in
configuration {σ} at temperature T is the Boltzmann weight

```
P({σ}) = exp(−H({σ}) / T) / Z
```

where Z = Σ_{{σ}} exp(−H / T) is the partition function.  The free energy is
F = −T ln Z.  All thermodynamic quantities follow from derivatives of F, but Z
is a sum over 2^(L²) configurations — utterly intractable by direct enumeration
for any non-trivial L.  Monte Carlo methods sample from P({σ}) directly without
computing Z.

### 1.3 The phase transition

The 2D Ising model undergoes a continuous (second-order) phase transition at the
critical temperature Tc.

- **Below Tc (ordered / ferromagnetic phase):** thermal fluctuations are too
  weak to break up aligned domains.  The system spontaneously picks one of the
  two ground states (up or down) and settles into it.  The time-averaged
  magnetisation |⟨m⟩| is non-zero.  Long-range order exists: spins separated by
  arbitrary distances are correlated.

- **Above Tc (disordered / paramagnetic phase):** thermal fluctuations dominate.
  Domains form and dissolve rapidly.  The magnetisation averages to zero.
  Correlations decay exponentially with distance, with a correlation length ξ
  that shrinks as T increases.

- **At Tc exactly:** the correlation length diverges (ξ → ∞).  Domains of
  aligned spins appear at every length scale simultaneously — the lattice is
  self-similar, a fractal.  Thermodynamic quantities diverge or vanish with
  power-law behaviour characterised by universal critical exponents that depend
  only on dimensionality and symmetry, not on microscopic details.

The physics of the tug-of-war is made precise by the free energy F = E − TS.
At equilibrium the system minimises F.  The energy term E favours alignment
(order), while the entropy term TS favours disorder.  At low T, E wins; at high
T, S wins.  The transition happens where the two terms balance.

The entropy argument is concrete: the number of spin configurations with
magnetisation m is the binomial coefficient C(N, N↑), which for |m| ≈ 0 is
approximately 2^N (by Stirling).  For a 512×512 lattice this is 2^(262144) — a
number so large that "astronomical" is not even close to adequate.  The
disordered state is not thermodynamically favoured because it is energetically
lower; it is favoured because there are exponentially more ways to be disordered
than ordered.

### 1.4 Onsager's exact solution

Lars Onsager solved the 2D zero-field Ising model exactly in 1944, one of the
most celebrated results in statistical mechanics.  The critical temperature is

```
kB Tc = 2J / ln(1 + √2)  ≈  2.26918531 J
```

This is the value hard-coded as `TC`.  The spontaneous magnetisation below Tc is

```
⟨m⟩ = (1 − sinh⁻⁴(2J/T))^(1/8)   (T < Tc)
```

The specific heat diverges logarithmically at Tc (not as a power law), and the
susceptibility diverges as |T − Tc|^(−7/4).  These exact results make the 2D
Ising model a uniquely valuable benchmark: you can verify your simulation
against known answers.

### 1.5 Observable quantities

The simulation computes the following quantities each frame from the current
spin configuration:

**Instantaneous magnetisation per spin:**
```
m = (1/N) Σᵢ σᵢ
```
This fluctuates; |m| ≈ 1 deep in the ordered phase, |m| ≈ 0 in the disordered
phase.

**Instantaneous energy per spin:**
```
e = −(J/N) Σ_{⟨i,j⟩} σᵢ σⱼ
```
Each bond is counted once; only right and down neighbours are summed to avoid
double-counting.

**Magnetic susceptibility:**
```
χ = N (⟨m²⟩ − ⟨|m|⟩²) / T
```
χ measures the variance of the magnetisation and diverges at Tc.  It is the
magnetic analogue of compressibility.

**Specific heat:**
```
Cv = N (⟨e²⟩ − ⟨e⟩²) / T²
```
Cv measures the variance of the energy and also diverges (logarithmically) at
Tc.

Both χ and Cv are computed from running accumulators that are reset whenever T
changes, so they converge to their equilibrium values over many frames.

### 1.6 Critical slowing-down

Near Tc, the correlation length ξ diverges.  The autocorrelation time τ of any
observable scales as τ ∝ ξ^z, where z is the dynamic critical exponent.  For
the Metropolis algorithm (which flips single spins) z ≈ 2.17 in 2D.  This means
that near Tc the simulation must run for an astronomically longer time to obtain
independent samples — the system gets stuck exploring a tiny fraction of
configuration space.  This is called critical slowing-down.

The Wolff algorithm (section 2.4) eliminates critical slowing-down by flipping
entire correlated clusters, giving z ≈ 0.25.

---

## 2. Monte Carlo algorithms

### 2.1 Detailed balance and ergodicity

For a Markov chain Monte Carlo simulation to correctly sample from the Boltzmann
distribution P({σ}) ∝ exp(−H/T), the transition probabilities W({σ} → {σ'})
must satisfy two conditions:

**Ergodicity:** every configuration must be reachable from every other in a
finite number of steps.

**Detailed balance:**
```
P({σ}) W({σ} → {σ'}) = P({σ'}) W({σ'} → {σ})
```

Detailed balance ensures the Boltzmann distribution is the unique stationary
distribution of the chain.  Both algorithms below satisfy these conditions.

### 2.2 Metropolis–Hastings

The Metropolis algorithm proceeds as follows for each of N attempted flips per
sweep:

1. Choose a site i uniformly at random.
2. Compute the energy change ΔE = −2 σᵢ J Σⱼ∈nn(i) σⱼ that would result from
   flipping σᵢ → −σᵢ.  (Factor of 2 because both the old and new bonds
   contribute.)
3. Accept the flip with probability

```
p = min(1, exp(−ΔE / T))
```

If ΔE ≤ 0 (the flip lowers energy), accept unconditionally.  If ΔE > 0 (the
flip raises energy), accept with the Boltzmann probability.

The acceptance probability satisfies detailed balance:

```
P({σ}) · min(1, exp(−ΔE/T)) = P({σ'}) · min(1, exp(+ΔE/T))
```

which can be verified by substituting P({σ}) ∝ exp(−H/T) and noting that
H({σ'}) − H({σ}) = ΔE.

One sweep attempts N = L² flips (chosen randomly with replacement, not in order,
to avoid systematic bias).

### 2.3 The Boltzmann lookup table

For a spin on a 2D square lattice, ΔE = 2J σᵢ Σnn can only take five values:
−8J, −4J, 0, +4J, +8J (because Σnn ∈ {−4, −2, 0, +2, +4}).  Computing
`exp(−ΔE/T)` inside the inner loop would dominate runtime.  Instead, the five
values are precomputed once per temperature change:

```c
for (int k = 0; k < 5; k++) {
    double dE = (k - 2) * 4.0 * J;
    boltz[k] = (dE <= 0.0) ? 1.0 : exp(-dE / T);
}
```

The index mapping is `k = σᵢ · Σnn / 2 + 2`, which maps the five possible
values of σᵢ · Σnn ∈ {−4, −2, 0, +2, +4} to k ∈ {0, 1, 2, 3, 4}.  The inner
loop then does a single integer multiply, a shift, and a table lookup — no
transcendental functions.

### 2.4 Wolff cluster algorithm

The Wolff algorithm grows a cluster of aligned spins from a randomly chosen
seed and flips the entire cluster at once.  Near Tc the clusters are large
(proportional to ξ²), so each step moves the system a long distance in
configuration space, eliminating the critical slowing-down that plagues
Metropolis.

**Algorithm (BFS):**

1. Choose a seed site i uniformly at random.  Record its spin value s₀ = σᵢ.
2. Flip σᵢ → −s₀ and add i to the cluster queue.
3. For each site j in the queue:
   - For each nearest neighbour k of j:
     - If σₖ = s₀ (same original orientation as the seed) and k is not yet in
       the cluster:
       - Add k to the cluster with probability p = 1 − exp(−2J/T).
       - If added: flip σₖ → −s₀.
4. Repeat until the queue is empty.

The addition probability p = 1 − exp(−2J/T) is chosen so that detailed balance
is satisfied exactly (Wolff 1989).  At high T, p is small and clusters are tiny
(single-spin flips).  At low T, p → 1 and clusters span the whole lattice.  At
Tc, clusters have a fractal geometry and scale as ξ^(2−η) ≈ ξ^1.75.

The implementation uses a flat integer stack (BFS) with a generation-counter
mark array to avoid `memset` between steps — `wolff_mark[i] == wolff_gen` means
site i is in the current cluster.

**Wolff is serial in this implementation.**  BFS cluster growth has a dependency
chain (each newly added site determines which sites to examine next) that makes
parallelism non-trivial.  The Swendsen–Wang algorithm identifies all clusters
simultaneously and is more amenable to parallelism, at the cost of higher
memory bandwidth.

---

## 3. Parallelisation

### 3.1 Why naive parallelism fails

The Metropolis inner loop reads the four neighbours of each site to compute ΔE.
If two threads simultaneously update adjacent sites, a thread may read a
neighbour that the other thread is in the process of flipping — the ΔE
calculation uses stale or partially-updated data.  The resulting bias is small
but non-zero, breaking detailed balance and producing incorrect statistics.
Mutexes per site would be correct but kill performance.

### 3.2 Checkerboard decomposition

The solution is to partition the lattice so that no two simultaneously-updated
sites are nearest neighbours.  This is the checkerboard (or red-black)
decomposition.

For four threads, use a 2×2 super-cell tiling.  Assign each site to a core by

```
core(i, j) = (i % 2) * 2 + (j % 2)
```

which gives:

```
core 0 : even rows, even cols   (i%2=0, j%2=0)
core 1 : even rows, odd  cols   (i%2=0, j%2=1)
core 2 : odd  rows, even cols   (i%2=1, j%2=0)
core 3 : odd  rows, odd  cols   (i%2=1, j%2=1)
```

Visually, on a small patch:

```
0 1 0 1 0 1
2 3 2 3 2 3
0 1 0 1 0 1
2 3 2 3 2 3
```

Every site owned by core 0 has its four nearest neighbours owned by cores 1 and
2, never core 0.  The same holds for every core — **no two sites updated
simultaneously by the same core are adjacent to each other, and no two sites
updated simultaneously by different cores share a nearest-neighbour bond.**

Consequence: during a sweep, all four cores can read their neighbours (which
belong to other cores) without any risk of reading a value being written
simultaneously.  The neighbour reads are therefore safe without locks, mutexes,
or atomic operations.

This is not an approximation — the decomposition preserves detailed balance
exactly.  Each core runs an independent Metropolis sub-sweep over its own sites
using shared (read-only during that phase) neighbour values.

### 3.3 Thread model and barrier protocol

Four worker threads are created at startup and live for the duration of the
program.  Each worker spins on an `atomic_int cmd` field in its context
structure, waiting for a command from the main thread.

```
main thread                         workers (×4)
──────────────────────────────      ─────────────────────────────
post CMD_SWEEP to all workers  →    spin-wait on cmd
call barrier_wait()                 execute metropolis_sweep()
                                    store CMD_IDLE
                                    call barrier_wait()
← all 5 meet at barrier, proceed
post CMD_PAINT to all workers  →    spin-wait on cmd
call barrier_wait()                 execute paint_core()
                                    store CMD_IDLE
                                    call barrier_wait()
← all 5 meet at barrier, proceed
update SDL texture, render panel
```

The barrier has a threshold of **NTHREADS + 1 = 5**, because main participates
in every barrier alongside the four workers.

Spin-waiting (a tight `while` loop on an atomic load) is used instead of
condition variables for the command poll.  The rationale: each dispatch lasts
microseconds.  The wake latency of a `pthread_cond_signal` (typically 5–20 µs)
is comparable to or larger than the work itself.  Spin-waiting trades CPU cycles
for deterministic low latency.  The barrier itself uses a condvar because
barrier waits are long enough (frame time ~16 ms) that sleeping is correct.

### 3.4 The barrier bug and its fix

An earlier version of the code used a barrier threshold of `NTHREADS` (4) rather
than `NTHREADS + 1` (5).  This caused a systematic deadlock on quit.

With threshold 4, the barrier fired as soon as any 4 of the 5 participants
arrived.  The 5th participant — whichever thread was slowest — remained blocked
in `pthread_cond_wait`.  In normal operation this was self-correcting: the
stranded thread would eventually be woken by the *next* frame's barrier call.
But on quit, the main thread posted `CMD_QUIT` and immediately called
`pthread_join`.  The stranded thread was still inside `pthread_cond_wait`,
never got to see `CMD_QUIT`, and `pthread_join` blocked forever.

The fix is one character: the barrier fires when count reaches `NTHREADS + 1`.

### 3.5 RNG per thread

Each worker has its own independent `Rng` struct (xoshiro256+, period 2^256−1),
seeded with a distinct value.  Sharing a single global RNG would require
synchronisation and serialize the inner loop.  Using thread-local independent
RNGs is both faster and statistically correct.

The main thread has its own `main_rng` used for Wolff steps, hot/cold starts,
and seed generation — it never touches the per-worker RNGs.

xoshiro256+ produces 64 bits per call; a float in [0,1) is obtained by taking
the top 53 bits and multiplying by 2^−53.  This avoids the modulo bias that
affects many simpler generators.

---

## 4. Code structure

```
ising_parallel.c
│
├── Constants & layout         L, NSPINS, NTHREADS, window geometry
├── Physics constants          J, TC (Onsager)
│
├── spin[L][L]                 int8_t lattice, row-major 2D array
├── pixels[L*L]                uint32_t BGRA pixel buffer
│
├── Sim struct                 temperature, instantaneous & mean observables,
│                              ring-buffer history for plots, sweep counters
│
├── boltz[5]                   Boltzmann lookup table, rebuilt on T change
│   build_boltz(T)
│   boltz_prob(s, nn)
│
├── Rng / rng_next / rng_double    xoshiro256+ per-thread RNG
│   rng_seed(r, seed)
│
├── Barrier                    pthread mutex + condvar, threshold NTHREADS+1
│   barrier_init / barrier_wait
│
├── Ctx[NTHREADS]              per-thread context: parity, RNG, atomic cmd
│   worker()                   spin-wait → execute → barrier_wait loop
│   dispatch(cmd)              post cmd to all workers, join barrier (not QUIT)
│
├── metropolis_sweep(ctx)      sub-sweep over this core's (rp, cp) sublattice
├── paint_core(ctx)            fill pixels[] for this core's sites
│
├── wolff_stack / wolff_mark   flat BFS stack and generation-counter mark array
│   wolff_step(T)              serial single-cluster flip
│
├── measure(sim)               compute m, e, update accumulators and history
│   sim_reset_acc(sim)         reset accumulators on T change or user request
│
├── SDL helpers                set_color, fill_rect, hline, draw_text
├── draw_plot(...)             ring-buffer line plot with Tc reference line
├── draw_panel(...)            full right-panel: T bar, observables, plots, keys
├── open_font(pt)              searches system font paths, respects ISING_FONT
│
└── main()
    ├── SDL + TTF init
    ├── thread creation
    ├── sim init (hot start at T = 1.5 Tc)
    └── event loop
        ├── event handling (keyboard, scroll wheel)
        ├── MC steps (dispatch sweep or wolff_step, × sweeps_per_frame)
        ├── measure()
        ├── dispatch(CMD_PAINT) + SDL_UpdateTexture
        ├── render lattice + panel + overlays
        └── optional ffmpeg pipe write
    └── shutdown
        ├── dispatch(CMD_QUIT)   ← no barrier; workers return NULL
        ├── pthread_join × 4
        └── SDL/TTF cleanup
```

---

## 5. Observables and statistics

Observables are computed once per frame (after all sweeps for that frame) by
iterating the full lattice.  This is O(N) and takes roughly the same time as one
Metropolis sweep.

Running accumulators `acc_m`, `acc_m2`, `acc_e`, `acc_e2`, `acc_n` accumulate
|m|, m², e, e² and the sample count respectively since the last temperature
change or manual reset.  Susceptibility and specific heat are then

```
χ  = N (⟨m²⟩ − ⟨|m|⟩²) / T         (fluctuation-dissipation theorem)
Cv = N (⟨e²⟩ − ⟨e⟩²) / T²
```

These estimators are unbiased in the limit of large sample count.  Near Tc they
converge slowly because of critical slowing-down; using Wolff near Tc
dramatically reduces the number of sweeps needed for convergence.

Ring buffers of length `STATS_BUF = 2000` store the per-frame history of each
observable for the live plots.  The head pointer advances each frame; the plots
always show the most recent `min(count, plot_width)` samples.

**Note on |m| versus m:** the accumulators use |m| rather than m because below
Tc the system picks one of two equivalent ground states spontaneously, and the
sign can flip during a long run (particularly near Tc with Wolff).  Using |m|
gives a meaningful time-averaged magnetisation regardless of which state the
system is currently in.

---

## 6. Rendering

Each frame:

1. `dispatch(CMD_PAINT)` — each worker fills every pixel in its sublattice
   according to the current color mode.  Because pixel ownership matches spin
   ownership (same checkerboard assignment), this is also race-free.

2. `SDL_UpdateTexture` — uploads the `pixels[]` buffer to the GPU as a streaming
   L×L BGRA texture in a single DMA transfer.

3. `SDL_RenderCopy` — scales the texture to fill the `SIM_W × WIN_H` simulation
   area (nearest-neighbour scaling; no interpolation, which would blur spin
   boundaries).

4. The right panel is drawn with SDL primitives and TTF-rendered text directly
   into the renderer framebuffer.

5. `SDL_RenderPresent` — swaps the backbuffer.  `SDL_RENDERER_PRESENTVSYNC`
   caps the frame rate at the monitor refresh rate (typically 60 Hz).

**Color modes** (cycle with `C`):

| Mode     | Pixel color                                                      |
|----------|------------------------------------------------------------------|
| `spin`   | White (0xFFF5F0FF) for σ=+1, near-black (0xFF0A0510) for σ=−1  |
| `core`   | Solid color per thread: blue / coral / teal / amber             |
| `energy` | Local energy density: blue (aligned, low energy) → red (frustrated, high energy) |

The `core` mode is a debugging aid: if the tiling is correct, you should see a
perfect 2×2 checkerboard pattern of the four colors when zoomed in.  Any
deviation indicates a parity indexing bug.

The `energy` mode computes −J σᵢ Σnn for each site, normalises to [0,1], and
maps to a red-blue ramp.  Domain walls (frustrated bonds) appear red; aligned
interiors appear blue.  This makes the domain structure and its roughening at Tc
visually clear.

---

## 7. Build

**Dependencies:**
- `gcc` (C17, `-march=native` for SIMD auto-vectorisation of the paint loop)
- `libsdl2-dev` — rendering and event loop
- `libsdl2-ttf-dev` — text rendering in the panel
- `libpthread` — POSIX threads
- `libm` — `exp`, `fabs`, `fmax`, `fmin`

**Install on Debian/Ubuntu:**
```sh
sudo apt install libsdl2-dev libsdl2-ttf-dev
```

**Install on macOS (Homebrew):**
```sh
brew install sdl2 sdl2_ttf
```

**Build:**
```sh
make           # optimised release (-O3 -march=native)
make debug     # ASan + UBSan, no optimisation
make tsan      # ThreadSanitizer (separate from ASan; can't combine)
make profile   # gprof instrumentation
make clean
```

The Makefile uses `sdl2-config` and `pkg-config --libs SDL2_ttf` to
automatically find compiler flags and linker arguments.

**Font fallback:** if no system font is found, set the environment variable:
```sh
ISING_FONT=/path/to/SomeFont.ttf ./ising_parallel
```

---

## 8. Controls

| Key / Input       | Action                                               |
|-------------------|------------------------------------------------------|
| `↑` / scroll up   | Increase temperature by 0.05                         |
| `↓` / scroll down | Decrease temperature by 0.05                         |
| `+` / `=`         | Increase sweeps per frame (up to 200)                |
| `-`               | Decrease sweeps per frame (down to 1)                |
| `W`               | Toggle Wolff cluster / Metropolis algorithm          |
| `C`               | Cycle color mode: spin → core → energy → spin        |
| `H`               | Hot start: randomise all spins                       |
| `K`               | Cold start: align all spins to +1                    |
| `R`               | Reset statistical accumulators (keep configuration)  |
| `V`               | Start / stop MP4 recording via ffmpeg pipe           |
| `Q` / `Esc`       | Quit gracefully                                      |

The simulation starts at T = 1.5 Tc (disordered phase) with a hot (random)
configuration.  Lower the temperature below Tc to watch domain formation.  Lower
it slowly near Tc to observe the divergence of χ and Cv.  Switch to Wolff near
Tc to defeat critical slowing-down and see large coherent clusters.

---

## 9. Tuning and extending

**Lattice size:** change `L` at the top of the source.  Must be even (required
by the 2×2 tiling).  Memory is O(N): a 1024×1024 lattice uses 1 MB for spins
and 4 MB for the pixel buffer.  The spin array is `int8_t spin[L][L]` — 2D
row-major, cache-friendly for row-wise iteration.

**Thread count:** `NTHREADS` is 4 to match the 2×2 tiling.  Extending to 8 or
16 threads requires a finer sublattice decomposition (e.g. 4×4 or 2×8
super-cells) and a corresponding change to the core assignment formula.  The
barrier threshold must always be `NTHREADS + 1`.

**Sweeps per frame:** the `sweeps_per_frame` counter lets you trade visual
smoothness for thermalization speed.  At high `sweeps_per_frame` the system
thermalizes quickly but each frame takes longer to render, reducing frame rate.
At `sweeps_per_frame = 1` you see every individual sweep.

**Wolff + parallelism:** the current Wolff implementation is serial.  The
Swendsen–Wang algorithm identifies all clusters in a single pass and can be
parallelised with a concurrent union-find structure (e.g. the
Rem/Tarjan parallel union-find).  This is a non-trivial addition but
worthwhile for large lattices near Tc.

**Renormalisation group:** a natural extension is Kadanoff block-spinning:
replace each 2×2 (or b×b) block of spins with a single coarse-grained spin
(majority rule), measure observables on the coarse lattice, and compare.  Near
Tc the coarse lattice looks statistically identical to the original — this is
the definition of scale invariance and the RG fixed point.

**Video recording:** pressing `V` opens a pipe to `ffmpeg` and streams raw BGRA
frames at 60 fps.  `ffmpeg` must be on `$PATH`.  Output is H.264 MP4 with CRF
18 (visually lossless).  The filename is timestamped automatically.
