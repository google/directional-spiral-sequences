# Directional Spiral Sequences

Interactive web application and large-scale C++ fractal band analyzer exploring
directional variations of [OEIS A392177](https://oeis.org/A392177) (*Red and
Black Knights on a Square Spiral*, by N. J. A. Sloane, based on a letter and
emails from Jonas Karlsson).

This is not an officially supported Google product. This project is not eligible
for the
[Google Open Source Software Vulnerability Rewards Program](https://bughunters.google.com/open-source-security).
It is intended for demonstration and research purposes only.

## Paper and citation

This repository accompanies the paper

> Daniel Vik, *Directional Red and Black Pieces on the Square Spiral: Fronts,
> Logarithmic Spirals and Apparently Fractal Walls*, preprint (2026),
> [doi:10.5281/zenodo.25146402](https://doi.org/10.5281/zenodo.25146402).

Every table and figure of the paper can be regenerated with the code here; run
`python3 paper_tools/reproduce_paper.py --mode=list_commands` for the command
behind each one. Each release of this repository is archived on Zenodo with its
own DOI (see the badge on the latest
[release](https://github.com/google/directional-spiral-sequences/releases)).
If you use the code, please cite the paper, and the archived release for the
exact version of the code. GitHub's "Cite this repository" button gives both
(from [`CITATION.cff`](CITATION.cff)).

## Repository Structure

```text
directional-spiral-sequences/
├── .gitignore
├── CITATION.cff                # How to cite the paper and this code
├── CONTRIBUTING.md
├── LICENSE                     # Apache 2.0 License
├── Makefile                    # Top-level build, test, and reproduction shortcuts
├── README.md
├── application/                # Interactive web application & Python simulator
│   ├── index.html              # Browser UI (9x9 editor, 2 to 5 colors; inline CSS, no external scripts)
│   ├── server.py               # Dependency-free Python HTTP server & simulator
│   └── server_test.py          # Python unit tests (OEIS A392177 verification)
├── fractal_analyzer/           # Large-scale O(k)-memory C++17 streaming analyzer & survey suite
│   ├── CMakeLists.txt
│   ├── Makefile
│   ├── OUTPUTS.md              # Columns of every CSV output, checkpoints, post-processors
│   ├── fractal_band_analyzer.cc
│   ├── fractal_band_analyzer_lib.cc
│   ├── fractal_band_analyzer_lib.h
│   └── fractal_band_analyzer_test.cc
├── proofs_and_fronts/          # C++17 computer-assisted proof checkers & shell-map front solver
│   ├── CMakeLists.txt
│   ├── Makefile
│   ├── kfwd_certificate.txt    # Theorem 5.5 certificate (first 3,511 indices + 12 window words)
│   ├── proof_front_analyzer.cc
│   ├── proof_front_analyzer_lib.cc
│   ├── proof_front_analyzer_lib.h
│   └── proof_front_analyzer_test.cc
└── paper_tools/                # Independent Python spiral-walking checker & figure/table reproduction
    ├── reproduce_paper.py
    └── reproduce_paper_test.py
```

## Overview

In OEIS A392177, cells on an infinite board are numbered starting from `0` at
the origin along a counter-clockwise square spiral. Two players (**Black** and
**Red**) alternate turns:

-   **Black's turn**: Places a piece on the smallest unoccupied spiral cell that
    is **not** attacked by any already-placed Red piece.
-   **Red's turn**: Places a piece on the smallest unoccupied spiral cell that
    is **not** attacked by any already-placed Black piece.

While standard chess pieces have symmetrical attack patterns, this project
generalizes the rule to **directional attack patterns**: when a piece is placed
at spiral index `n`, its attack pattern rotates according to the direction of
the spiral step taken to enter cell `n` (`Right`, `Up`, `Left`, or `Down`).

### Features

-   **Canonical Origin Seed (`A(0) = ∅`) & Directional Seed Selector**: Since
    cell `0` at the origin `(0, 0)` has no incoming spiral step vector, the app
    supports the canonical **Null Seed `A(0) = ∅`** (where the origin piece
    casts no directional attacks) alongside explicit directional seeds `u₀ ∈
    {Up, Right, Left, Down}`.
-   **Multi-Color (2 to 5 Players) Support**: Choose between `2`, `3`, `4`, or
    `5` alternating player colors (**Black**, **Red**, **Yellow**, **Purple**,
    and **Cyan**, plus unoccupied **Gray** cells).
-   **Interactive 9×9 Attack Pattern Editor**: Click any cell within a radius of
    `±4` around the central piece (`♞↑`) to toggle attacked squares in real
    time, with visual ring guides for the inner Knight ring and a live readout
    of the pattern as `P = {(Δright, Δfwd), …}`, the order used in the paper
    and accepted by the analyzer's `--offsets` flag.
-   **Automated Organic Pattern Finder (`Auto-Find Organic K` & `Evolve / Mutate
    K`)**: Searches mixed-parity 9×9 attack patterns using a multi-scale spatial
    coherence and curvature scorer to automatically discover organic, branching,
    and undulating spiral textures, or hill-climbs 1-cell mutations around the
    current pattern.
-   **Curated 9×9 Organic & Classic Presets**: Includes organic presets
    (*Dendritic Tiger-Stripes*, *Wavy Ribbon Swirls*, *Feathered Coral Plumes*,
    *Nested Labyrinths*, *Branched Wood-Grain*, and *Kfwd Plumes*) alongside
    classic chess leapers.
-   **OEIS A392177 Verification**: Selecting the **Symmetrical Knight** preset
    verifies that the Black sequence matches OEIS A392177 (`0, 2, 5, 9, 11, 15,
    20, 21, 30, 31, 36, 40, ...`) and renders the identical macro-pattern.
-   **High-Speed Canvas Renderer**: Simulates and renders boards up to `50001 ×
    50001` in the browser with progressive chunked execution, scroll-wheel zoom
    up to `500×`, drag-to-pan, origin crosshairs, cell hover inspection, and PNG
    export.
-   **Ultra-Fast `O(k)` Streaming C++17 Analyzer**: Simulates up to
    `2,000,001 × 2,000,001` (`max_k = 1,000,000`, `4 × 10^12` cells) in well
    under 100 MB of RAM without the trackers, using a bitboard ring buffer, and
    computes shell run counts, dyadic annular domain-wall densities, fractal
    boundary scaling exponents, and 1:1 native-resolution PPM sub-window crops.
    The slip and wall trackers keep per-shell records, so their memory and
    output grow linearly with `max_k` (about 0.36 GB of RAM and 0.15 GB of CSV
    files for P6 at `max_k = 10^6`; see
    [OUTPUTS.md](fractal_analyzer/OUTPUTS.md#file-sizes-and-memory)), and a PPM
    crop needs 3 bytes per cell. See
    [How the streaming analyzer is fast](#how-the-streaming-analyzer-is-fast).

--------------------------------------------------------------------------------

## Quick Start

Neither component requires any third-party package to be installed (only Python
3.10+ and a C++17 compiler such as `g++` or `clang++`, on a POSIX system such as
Linux or macOS). The web UI is a single self-contained HTML file with inline CSS
and loads nothing from the network.

### 1. Run the Interactive Web Application

You can open `application/index.html` directly in any modern browser, or start
the local Python HTTP server:

```bash
python3 application/server.py --port=8080
```

Or via `make`:

```bash
make run-server PORT=8080
```

Then open `http://localhost:8080/` in your browser. The server binds to
`127.0.0.1` only; pass `--host=0.0.0.0` to accept connections from other
machines.

### 2. Build and Run the C++17 Fractal Band Analyzer

Using `make`:

```bash
make build
./fractal_analyzer/fractal_band_analyzer --max_k=12500 --preset=fractal_spiral
```

Or using CMake:

```bash
cmake -S fractal_analyzer -B fractal_analyzer/build -DCMAKE_BUILD_TYPE=Release
cmake --build fractal_analyzer/build -j
./fractal_analyzer/build/fractal_band_analyzer --max_k=12500 --preset=fractal_spiral
```

Example CLI invocations:

```bash
# Run the default preset `fractal_spiral`, i.e. the pattern P6 = {(2,4), (1,3), (1,2), (-4,-1)}
# of the paper (offsets written as (Δright, Δfwd)), up to k = 1,000,000
# (a 2,000,001 x 2,000,001 board with 4 x 10^12 cells; about 70 minutes on one
# core of a shared 2.2 GHz Broadwell virtual machine, 80-105 minutes with the
# wall tracker, depending on load; the analyzer is single-threaded):
./fractal_analyzer/fractal_band_analyzer \
  --max_k=1000000 \
  --out_shells_csv=/tmp/p6_1m_shells.csv \
  --out_annuli_csv=/tmp/p6_1m_annuli.csv

# Run a preset (`fractal_spiral` = P6, `knight_fwd` = forward knight) or custom offsets.
# Each `a:b` entry is read as (Δright, Δfwd), the order used in the paper:
./fractal_analyzer/fractal_band_analyzer \
  --preset=custom \
  --offsets="2:4,1:3,1:2,-4:-1" \
  --max_k=25000

# Offsets written as (Δfwd, Δright), the order of earlier releases, are still accepted:
./fractal_analyzer/fractal_band_analyzer \
  --preset=custom \
  --offset_order=fwd:right \
  --offsets="4:2,3:1,2:1,-1:-4" \
  --max_k=25000

# Report the per-shell statistics of specific shells in addition to the
# default sampling:
./fractal_analyzer/fractal_band_analyzer \
  --max_k=25600 \
  --sample_shells=24400,24600,24800,25000,25200,25400,25600 \
  --out_shells_csv=/tmp/p6_shells.csv

# The median of N_runs of P5 over every shell 24,400 .. 25,600 (Table 6); this
# runs the analyzer with all 1,201 shells sampled:
python3 paper_tools/reproduce_paper.py --mode=p5_median

# Extract a 1:1 pixel PPM image of an arbitrary sub-window [x_min,x_max,y_min,y_max]:
./fractal_analyzer/fractal_band_analyzer \
  --max_k=10000 \
  --crop_box=4000,6000,4000,6000 \
  --out_crop_ppm=/tmp/p6_crop.ppm

# Slip detector, wall tracker and the wall counts of §6.4 (Table 8) in
# factor-2.5 windows of k (P6 to k = 100,000 in about a minute). The summary
# also gives the wall speeds: the mean north speed over 2,001..5,500 and on the
# slip shells among them (§5.4), and on all slip shells up to max_k (§6.4).
# Every CSV column is documented in fractal_analyzer/OUTPUTS.md:
./fractal_analyzer/fractal_band_analyzer \
  --max_k=100000 \
  --track_slips=1 \
  --track_walls=1 \
  --out_walls_csv=/tmp/p6_walls.csv --out_episodes_csv=/tmp/p6_episodes.csv \
  --out_slips_csv=/tmp/p6_slips.csv --out_corners_csv=/tmp/p6_corners.csv

# Post-processors of these CSVs: Table 8 (with Net entries in ep. and Births in
# ep., the share of corner births on episode shells for the 20-shell look-back,
# which needs --corners_csv; the 8-shell share is shown as "(L = 8)"), the two
# slip definitions shell by shell, and the growth factor of the side-interior
# walls per quarter turn (the latter needs shells up to 2.5 * 96,000 =
# 240,000):
python3 paper_tools/reproduce_paper.py --mode=table8 \
  --walls_csv=/tmp/p6_walls.csv --episodes_csv=/tmp/p6_episodes.csv \
  --corners_csv=/tmp/p6_corners.csv
python3 paper_tools/reproduce_paper.py --mode=slipcompare \
  --slips_csv=/tmp/p6_slips.csv
python3 paper_tools/reproduce_paper.py --mode=quarter_turn \
  --walls_csv=/tmp/p6_walls_240k.csv --k_lo=16000 --k_hi=96000
# §6.4/§S6 statistics (corner births for look-backs of 8 and 20 shells,
# quiet-shell share of dN_runs, Net entries in ep. with all walls matched, ...)
# need the
# per-corner records of --out_corners_csv from the same tracked run:
python3 paper_tools/reproduce_paper.py --mode=sec64 \
  --walls_csv=/tmp/p6_walls.csv --corners_csv=/tmp/p6_corners.csv \
  --episodes_csv=/tmp/p6_episodes.csv --lookback=8,20

# Long runs can be checkpointed and resumed (see fractal_analyzer/OUTPUTS.md):
./fractal_analyzer/fractal_band_analyzer --max_k=10000000 --track_walls=1 \
  --out_walls_csv=/tmp/p6_walls_1e7.csv \
  --checkpoint_path=/tmp/p6.ckpt --checkpoint_every_seconds=1800
# ... after an interruption, the same command with --resume=1.

# Spiral survey of Table S2 and Figure 7. The quarter-turn scan uses the
# uniform lambda grid of step 0.01 on [1.25, 12] (the default and the grid of
# the paper); --survey_lambda_grid=offset uses the
# grid 1.255 + 0.01j, which contains no integer and no lambda_0 (the check in
# §S3), and --survey_lambda_grid=legacy restores the two-step grid of earlier
# releases (with lambda_0 added per piece). --scale_scoring=generator appends
# every count re-scored by the generator of the scale symmetry (the
# high-agreement map with the smallest lambda, checked against its orbit
# lambda^2, lambda^3, lambda^4; see ScoreScaleGenerator) to the unchanged
# default report; with --scan_scale_invariance=1 it does the same for one board:
./fractal_analyzer/fractal_band_analyzer \
  --mode=survey --survey_type=spiral \
  --out_survey_txt=/tmp/spiral_survey.txt

# Dimension survey of Figure 10, saved and then drawn from its PIECE lines:
./fractal_analyzer/fractal_band_analyzer \
  --mode=survey --survey_type=dim \
  --out_survey_txt=/tmp/dim_survey.txt
python3 paper_tools/reproduce_paper.py --mode=figure --figure=10 \
  --dim_survey_log=/tmp/dim_survey.txt --out_dir=/tmp/paper_figures
```

Unknown flags and malformed or out-of-range values (a misspelled flag, a bad
`--max_k`, an unknown `--preset`, a malformed `--offsets` entry, an
`--origin_seed` outside `0..5`) are rejected with an error message and exit
status 2; nothing ever silently falls back to the default pattern.

The per-shell CSV always contains the outermost shell `k = max_k` in addition to
the fixed milestones, a geometric grid of sampled shells, and any shells given
with `--sample_shells`. The dyadic-annuli CSV has a `complete` column (column 11
of 17, followed by the exact cell counts): `1` when the annulus `[r, 2r)` lies
entirely within `max_k`, `0` for a last annulus truncated at `max_k` (marked
with `*` in the console table, where it also gets no local dimension).

### How the streaming analyzer is fast

A sequential greedy process cannot be parallelized across cells, yet for P6 the
analyzer sustains about `10^9` cells per second on a single core (dense patterns
with many domain walls run 10–20× slower). Three observations make this
possible:

1.  **Locality.** A piece on shell `k` attacks only shells `k − d, …, k + d`
    (where `d` is the largest offset coordinate), so the simulator keeps only
    the most recent shells. Occupancy and "forbidden" masks for both colors are
    four bit-planes in a power-of-two ring buffer indexed by spiral index, 64
    cells per machine word. Memory therefore grows with the perimeter of the
    current shell, not with the area of the board.
2.  **Constant index shifts along an edge.** Along a straight edge of shell `k`,
    every heading-frame offset `(Δright, Δfwd)` maps to a *constant* spiral
    index shift `δ = Δfwd + Δright·(8k + 4Δright + 2·side − 3)`. Marking an
    attack is a single bit set at `n + δ`; no coordinate conversion is needed
    away from the corners. The cells within `2d + 1` of a corner (where an
    offset can wrap around the corner onto another side), the shell-entry
    cells, and offsets that reach *backward* along the spiral are handled by an
    exact general path.
3.  **Word-parallel scanning and bulk placement.** The two pointers skip fully
    forbidden 64-cell words at a time, and inside a long monochromatic run,
    where both pointers advance in lockstep and cannot interact, whole runs of
    cells are placed and their attacks marked with word-wide range operations
    instead of one cell at a time. The bulk path is open to every pattern: it is
    taken whenever both pointers lie away from the corners and their gap differs
    by at least 8 from every index shift, so that neither pointer can attack the
    other's next cells; otherwise the per-cell paths (which still skip forbidden
    words) run. How often the bulk path applies depends on the pattern, so the
    throughput quoted above is specific to P6.

The unit tests compare the streaming simulator cell by cell with a plain
full-board reference implementation: P6 under the null seed and the four
directional seeds (the symmetrized seed has its own test), and thirteen further
pieces (P1–P5 of Table 1, four semi-knights, the symmetrical knight, and three
wide or dense patterns) under one or two seeds each. An anchor test additionally
checks the first 60 colours of the forward knight under the null seed against
values computed by an independent brute-force simulator, so the geometry
conventions (spiral orientation, heading, offset order) are pinned down
independently of the library's own coordinate helpers.

### 3. Run Computer-Assisted Proofs, Front Solvers, and Paper Reproductions

The verification modes recompute all quantities from the definitions of
Section 2. The proof checks assert the paper's values and certificates and fail
if one differs; `--mode=verify_simulators` and `--mode=check_locality` also
print Tables 2, S1, S3 and S5, to be compared with the paper by eye. On a
16-core machine, `make verify-proofs` takes about 3.5 to 5 minutes, mostly on
one core, and needs about 3.7 GB of memory at its peak, `make verify-fronts`
about 1 second, `make verify-simulators` about 15 seconds, the spiral and
dimension surveys (`--mode=survey --survey_type=spiral|dim`) about 15 minutes
combined, and the full staged survey (`--mode=survey --survey_type=staged
--seed_start=1 --seed_end=1 --count_per_seed=40000`) about an hour, most of it
spent following all 287 Stage 3 survivors to k = 100,000 (`--threads=<n>` limits
the worker threads of the surveys), and the free-seed corner-passage check of
Remark A.5 (`--mode=check_corner_passages_free_seed`) about 30 minutes. The
staged survey counts a survivor as persistent (§S3) if its two-point run
exponent over [25,000, 10^5] is at least 0.2 and below
`--survey_persistence_max_run_exp` (default 1.0), and the two-point slope
μ(6,400, 25,600) = log2(w(25,600)/w(6,400))/2 of its wall fraction lies in
(−0.95, −0.2); the report gives the counts with and without the upper bound on
the run exponent.

```bash
# Verify Theorem 5.5 (the finite checks of Appendix A.2: (5.1) at the indices
# 0..101,790, cross-checked on the shells 0..6,000, and the Table A.1 margins),
# Corollary 5.6 (including (a) and the joint event lists of (d)), the bound 18
# and where it is attained, Corollary 5.2 (Inward
# Knight windows and Xi(k) periodicity; and, --mode=verify_cor52, the
# hypotheses of Theorem 5.1 and Xi(36) = Xi(37) for the sharpness example of
# §5.1, whose Black cells (k, -k + 7..9) thus persist on every shell k >= 10),
# and the finite checks of §6.3 and
# Appendix A.3 (orbit walls; the balance cells of Prop 6.3,
# --mode=check_balance_cells; the outgoing windows of Lemma A.4 with Table A.2,
# --mode=check_outgoing_windows; and the 20,826-set Theorem 6.1 search: the
# hypothesis of Theorem 6.1 holds for 94 sets and another 96 pass the one-step
# test; rows 6 and 11 of Table 7, of outward depth 4, are checked separately
# and fail it for every mu coprime to 4 with |mu| <= 12), and the Python check
# of Appendix A.2 (reproduce_paper.py --mode=verify_a2):
make verify-proofs

# Verify Theorem 4.1 front speeds, Table 3, Table B.1/B.2, Problem 7.4 tests,
# P6 attractor tests, and Figure 3 (North side of shells 2000..2047,
# reproduce_paper.py --mode=verify_fig3):
make verify-fronts

# Remark A.5: corner passages of an orbit wall with the balance cell free to
# change colour on every shell (all 32 configurations, about 30 minutes;
# --hold_balance keeps it constant):
./proofs_and_fronts/proof_front_analyzer --mode=check_corner_passages_free_seed

# Conjecture 7.2: every Outward Knight attack lands later in the spiral:
./proofs_and_fronts/proof_front_analyzer --mode=check_kout_forward --max_k=2000

# The initial terms b_t, r_t (t = 0..15) and the first gray indices of K_in,
# K_out, K_fwd, K_bwd, P6 and the knight K (Table S7, §S10):
./fractal_analyzer/fractal_band_analyzer --mode=initial_terms

# Cross-check independent full-board and streaming simulators, Lemma 3.1
# locality fractions (Tables 2 & S5), and Outward Knight crystals (Tables 4 & S4):
make verify-simulators

# List the exact CLI command for reproducing every table and figure in the paper
# (numbered as in the paper: Table 6 = the ten pieces of §6.2, Table 7 = the
# fractal class, Table 8 = the wall counts of §6.4):
make list-commands
```

Figures 8, 12 and 13 are drawn as SVG from the analyzer's CSV files, and the
raster Figures 2, 5, 6, 7, 9 and 11 are assembled from its PPM crops into PNG
panels and a labelled SVG; both need only the Python standard library:

```bash
python3 paper_tools/reproduce_paper.py --mode=figure --figure=13 \
  --inputs=P6=/tmp/fig13_p6,row_2=/tmp/fig13_row2 --out_dir=/tmp/paper_figures
python3 paper_tools/reproduce_paper.py --mode=compose --figure=2 \
  --ppm_dir=/tmp --out_dir=/tmp/paper_figures
```

`--mode=figure --figure=all` draws only the figures that need no CSV or PPM
input (1, 3, 4 and 10; Figure 3 runs the analyzer itself, P6 to shell 2,047, and
Figure 10 is drawn from stored survey counts unless `--dim_survey_log` gives a
saved dimension survey); the others come from `--mode=figure --figure=8|12|13`
and `--mode=compose --figure=2|5|6|7|9|11` as listed by `make list-commands`.
`--mode=compose` draws the boards in the paper's colours by default
(`--palette=paper`: Black `#000000`, Red `#E61E1E`, gray `#B4BCC6`), and shows
Figure 6 averaged over 10 × 10 cells per pixel (a 2001 × 2001 panel for the
20,001 × 20,001 board). `--palette=analyzer` keeps the analyzer's own colours,
and `--palette=cvd` uses black, vermilion `#D55E00` and pale gray `#EBEBEB`,
which stay distinct for colour-vision-deficiency (CVD) readers and in grayscale
print. The names `--mode=sec63`, `--mode=verify_a3`, `--mode=verify_b5`
(reproduce_paper.py), `--mode=check_quiet_corners`, `--mode=check_seed_cells`
and `--hold_seed` (proof_front_analyzer) of earlier releases still work as
aliases of `sec64`, `verify_a2`, `verify_fig3`, `check_outgoing_windows`,
`check_balance_cells` and `--hold_balance`. Flags of proof_front_analyzer that
take a value accept both `--flag=VALUE` and `--flag VALUE`.

### 4. Run All Unit Tests

```bash
# Runs all Python and C++ test suites, one after another (about 6 to 8
# minutes, mostly on one core):
make test
```

Or run the Python and C++ test suites individually:

```bash
python3 application/server_test.py
python3 paper_tools/reproduce_paper_test.py
./fractal_analyzer/fractal_band_analyzer_test
./proofs_and_fronts/proof_front_analyzer_test
```

## License

This project is licensed under the Apache License, Version 2.0. See
[LICENSE](LICENSE) for details.
