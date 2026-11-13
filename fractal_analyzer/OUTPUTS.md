# Outputs of `fractal_band_analyzer --mode=stream`

This file documents the files written by a streaming run, so that every
statistic of §6 can be recomputed from them without rerunning the simulation,
for any max_k. All CSV files have one header line, then one row per record. All
counts are exact integers. Columns marked *derived* are rounded and can be
recomputed from the integer columns.

All CSV files and the crop image are written as soon as the simulation ends,
before the post-run analyses (exponent fits, scale-invariance scans), and are
flushed and closed. The exit status is 1 if any of them could not be written.

## Conventions

*   **Shell** k ≥ 1 has 8k cells, with spiral indices (2k − 1)² … (2k + 1)² − 1.
    Side e = 0, 1, 2, 3 (East, North, West, South) holds the 2k cells at offsets
    p = 0 … 2k − 1. Offset 2k − 1 is the corner at the end of side e, called
    corner e. The tangential coordinate is τ = p − k + 1 ∈ (−k, k].
*   **Gray filling.** A gray (empty) cell takes the color of the nearest
    non-gray cell before it in cyclic spiral order on the same shell.
*   **Wall.** A color change in the gray-filled cyclic sequence of the shell,
    located at the first cell of the new color. Its orientation is +1 for
    Black→Red and −1 for Red→Black.
*   **N_runs(k)** (`total_runs`). The number of walls on shell k, or 1 if there
    are none. This is the number of gray-filled cyclic runs.
*   **Ordinary cells** (§6.1; the CSV columns keep the name `interior_cells`).
    The 8k − 8 cells at offsets 1 … 2k − 2 of a side. The corner and the first
    cell of each side are excluded. (Elsewhere in this file, "interior" walls,
    births and deaths are those far from the corners, |τ| ≤ k − 12 or |τ| ≤ k −
    30.)
*   **2D wall cell.** An ordinary cell whose color (gray counts as a color)
    differs from the next cell in spiral order or from its inward neighbor on
    shell k − 1. **w(r)** is the number of 2D wall cells divided by the number
    of ordinary cells over all shells r ≤ k < 2r.
*   **Slip shells.** Def 1 (used by the tracker): the largest round-end gap |b_t
    − r_t| over rounds whose trailing placement is on shell k exceeds 8k. Def 2:
    the largest pointer separation after any move while the pointers cross shell
    k is at least 8k − 7 − d, where d is the largest |Δright| or |Δfwd| of the
    piece. **Episode**: a maximal run of consecutive Def-1 slip shells.
    **Episode shell**: a slip shell or the shell right after one.
*   **Moving direction.** A piece has *backward-moving* walls if the Δfwd of its
    Δright = 1 offsets sum to a negative number (if that sum is 0: the Δfwd of
    all outward offsets). This holds for rows 2, 3 and 5 of Table 7. Forward
    walls drift toward increasing τ, and backward walls toward decreasing τ. The
    tracker mirrors its corner-related windows for backward walls.

## `--out_shells_csv` (sampled shells only)

One row per sampled shell: the defaults of `DefaultSampleShells` (fixed
milestones, the grid round(50·1.04ⁱ), and max_k), plus `--sample_shells`. For
max_k > 10⁶ the milestones continue with 1.25, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5,
6, 7, 8, 9 and 10 × 10⁶. Runs up to 10⁶ use exactly the same shells as before.
The run exponents of the exponent-fit summary are fitted over these shells.

`k, black, red, gray, gray_pct` (derived), `raw_transitions` (color changes,
gray included), `total_runs` (N_runs), `arms_k8 … arms_k5000` (runs at least k/8
… k/5000 long), `arms_ge2 … arms_ge50` (runs at least 2 … 50 long), `rad_walls`,
`wall_2d_cells` (ordinary-cell counts, as in the walls CSV).

## `--out_annuli_csv` (dyadic annuli [r, 2r), r = 25·2^j)

`r_min, r_max` (the last annulus is cut at max_k + 1), `total_cells`,
`interior_cells`, then the derived percentages
`black_pct, red_pct, gray_pct, tan_wall_pct, rad_wall_pct, wall_2d_pct`, then
`complete` (1 if r_max = 2·r_min). The exact counts follow:
`black_cells, red_cells, gray_cells, tan_walls, rad_walls, wall_2d_cells`. Use
only complete annuli for w(r): w(r) = wall_2d_cells / interior_cells. The D fits
are 2 + the least-squares slope of log w against log r_min. The local dimension
is 2 + log₂(w(r)/w(r/2)).

## `--out_slips_csv` (every shell 1 … max_k)

`k, max_round_end_gap, max_move_sep, is_slip_def1, is_slip_def2`. The two slip
definitions can be compared shell by shell: Def 1 is `max_round_end_gap > 8k`,
and Def 2 is `max_move_sep >= 8k - 7 - d`.

## `--out_walls_csv` (every shell 10 … max_k; needs `--track_walls=1`)

The first ten columns are unchanged from earlier releases.

<!-- mdformat off(GitHub-flavoured tables with one line per row) -->

| Column | Definition |
| --- | --- |
| `k` | shell |
| `is_slip` | Def-1 slip shell |
| `total_runs` | N_runs(k) |
| `interior_walls` | walls with \|τ\| ≤ k − 12, summed over the four sides. This is **I(k)**, the side-interior wall count of the quarter-turn growth factor: I(⌊2.5k⌋)/I(k) compares shells one quarter turn of the log spiral apart. |
| `matched_north_walls` | North-side (e = 1) walls with \|τ\| ≤ ⌊0.9k⌋ matched to a wall of shell k − 1 of the same orientation, with displacement within 8 of the expected step (+2, or −2 for backward walls; the nearest such wall) |
| `mean_north_disp` | *derived*: `sum_north_disp / matched_north_walls` |
| `corner_passages` | walls of shell k − 1 that are 12 to 14 cells before the corner they are about to pass. For forward walls: τ ∈ [(k−1) − 14, (k−1) − 12] on side e, toward corner e. For backward walls: τ ∈ [−(k−1) + 12, −(k−1) + 14] on side e, toward corner e − 1. |
| `corner_births` | walls of shell k that have just emerged from a corner: forward, τ ∈ [−k + 12, −k + 14] on side e, from corner e − 1; backward, τ ∈ [k − 14, k − 12] on side e, from corner e. They count only if no wall passed that corner in shells k − 7 … k. |
| `interior_deaths` | raw deaths (blinks not removed) with \|τ\| ≤ (k−1) − 30 |
| `max_closed_run_width` | widest run (≤ 10) closed by an interior death pair on this shell |
| `is_ep_shell` | episode shell (slip shell or the shell after one) |
| `interior_walls_band30` | walls with \|τ\| ≤ k − 30 (the interior of the wall counts) |
| `sum_north_disp` | sum of the matched North displacements (integer). Mean wall speeds over any set of shells are Σ`sum_north_disp` / Σ`matched_north_walls`: overall, on slip shells (`is_slip = 1`), off slip shells, or per window. |
| `north_isolated_checked` | matched steps of isolated walls (≥ 7 cells from both neighbors on both shells, ≥ 15 cells from the corners) on quiet shells (separation < 8j − 11 for j = k−2, k−1, k), off slip shells |
| `north_isolated_outside_2_3` | ... of which the step (sign-corrected) is not 2 or 3 |
| `raw_births` | k ≥ 11: unmatched walls of shell k with \|τ\| ≤ k − 12 that are not entries. Walls of consecutive shells match if they are on the same side, have the same orientation, and have a displacement in [−1, 6]([−6, 1] for backward walls). |
| `raw_deaths` | unmatched walls of shell k − 1 with \|τ\| ≤ (k−1) − 12 that are not exits |
| `entries` | unmatched new walls near the incoming corner: τ ≤ −(k − 12) + 6 (backward: τ ≥ (k − 12) − 6) |
| `exits` | unmatched old walls near the outgoing corner: τ ≥ (k − 1) − 18 (backward: τ ≤ −((k−1) − 18)) |
| `raw_corner_net` | ΔN − ΔI − exits + entries, with ΔN and ΔI the changes of `total_runs` and `interior_walls` from shell k − 1 |
| `blink_deaths` | raw deaths at k paired with a raw birth at k + 1 (same side and orientation, τ_b − τ_d ∈ [0, 8], or [−8, 0] for backward walls; the closest to 14/3 wins) |
| `blink_births` | raw births at k paired with a raw death at k − 1 |
| `births_int_nb`, `births_corner_nb` | non-blink raw births with \|τ\| ≤ k − 30, and with \|τ\| > k − 30 |
| `deaths_int_nb`, `deaths_corner_nb` | non-blink raw deaths with \|τ\| ≤ (k−1) − 30, and with \|τ\| > (k−1) − 30 |
| `int_death_pairs` | pairs among the `deaths_int_nb` of one side that are adjacent and close one run (gap to the right neighbor equals their distance) |
| `int_death_pairs_w_le3` | ... closing a run at most 3 cells wide |
| `gray_cells` | gray cells of the shell |
| `tan_walls` | cells whose color differs from the next cell in spiral order |
| `rad_walls` | ordinary cells whose color differs from the inward neighbor |
| `wall_2d_cells` | 2D wall cells of the shell. These give w(r) for **any** grid of annuli: w = Σ wall_2d_cells / Σ (8k − 8). |

<!-- mdformat on -->

### The factor-2.5 wall counts (Table 8) from the walls CSV

The wall-count table in the log ("Wall Counts in Factor-2.5 Windows"; called the
wall budget in earlier releases, and still `WallBudgetWindow` and
`budget_windows` in the code) uses the windows (k_lo, k_hi] with edges 10, 1000,
2500, 6250, …, ⌊1000·2.5^j⌋, …, max_k (`WallBudgetWindowEdges`). The edges up to
10⁶ are the same as before. A post-processor can rebuild every column of every
window from the walls CSV alone; the test `BudgetTableFromPerShellRecords`
checks this exactly. Sum over the shells k of the window, separately for episode
shells (`ep`) and the other shells (`q`):

*   interior births: `births_int_nb`
*   interior deaths: `deaths_int_nb`
*   net corner creation: `raw_corner_net + births_corner_nb − deaths_corner_nb`,
    with two corrections. Subtract `blink_deaths(k)` if k + 1 is outside the
    window or `is_ep_shell` differs between k and k + 1. Add `blink_births(k)`
    if k − 1 is outside the window or `is_ep_shell` differs between k − 1 and k.
    Both corrections go to the class of shell k.
*   ΔN per class: `total_runs(k) − total_runs(k−1)`
*   exits and entries per class: `exits`, `entries`

Also: N_end is `total_runs` at k_hi. ΔN is the change of N_end between windows.
Σ (`Sig`) is the number of episodes with `k_start ≤ k_hi`, from the episodes
CSV. g = ΔN/ΔΣ. *Net entries in ep.* (Table 8; called *Creation in ep.* and
printed as `EmitEp%` by earlier releases, `emit_ep_pct` in reproduce_paper.py)
is (entries − exits on episode shells) divided by (entries − exits on all
shells), the share of the net entries (entries − exits) that happens on episode
shells. Interior deaths on slip shells use `is_slip`. The net corner creation
per episode is the net corner creation on episode shells divided by ΔΣ. Only the
printed labels were renamed; the CSV column names (such as `raw_corner_net`) are
unchanged.

Other quantities from the same files:

*   **Slip share:** the mean of `is_slip` over a window.
*   **Episode rate:** (episode starts in the window / shells in the window) ×
    √k_m, where k_m = √(k_lo·k_hi) is the geometric mean of the window, i.e.
    the factor is (k_lo·k_hi)^(1/4). This is the convention of Table 8 and
    Figure 13. The starts come from the episodes CSV.
*   **Corner births in episodes:** Σ `corner_births` over episode shells,
    divided by Σ `corner_births`.

## `--out_episodes_csv`

`episode_index, k_start, k_end, length, max_gap` (largest round-end gap in the
episode), `runs_before` (N_runs of the shell before), `runs_after` (N_runs of
the shell after). Σ(k) is the number of rows with `k_start ≤ k`.

## `--out_corners_csv` (every shell 10 … max_k; needs `--track_walls=1`)

Per-corner passages and emergences, so that corner births can be recomputed
for any look-back. Corner c is the corner at the end of side c.

<!-- mdformat off(GitHub-flavoured tables with one line per row) -->

| Column | Definition |
| --- | --- |
| `k` | shell |
| `is_ep_shell` | episode shell (as in the walls CSV) |
| `d_runs` | `total_runs(k) − total_runs(k−1)` (0 at k = 10) |
| `d_runs_quiet` | `d_runs` on quiet shells, 0 on episode shells |
| `pass_c0` … `pass_c3` | walls of shell k − 1 that are 12 to 14 cells before corner c and about to pass it (their sum is `corner_passages`) |
| `emerge_c0` … `emerge_c3` | walls of shell k that have just emerged from corner c, 12 to 14 cells after it, with no look-back condition |
| `entries_all`, `exits_all` | entries and exits when every wall of a side is matched (not only \|τ\| ≤ k − 12; walls with 2 − k ≤ τ ≤ k, so a colour change at the first cell of the side, τ = 1 − k, is not included), with the same entry and exit windows (0 at k = 10) |

<!-- mdformat on -->

The passage and emergence windows are 3 cells wide, so these columns (and
`corner_passages`, `corner_births` of the walls CSV) count window visits, not
walls: a wall that moves 1–2 cells per shell can be counted on 2–3 shells, and
one that moves 3–4 cells can jump a window. The look-back statistics only test
whether a corner had a passage, and are ratios. The side lists used by the
matching (and so `entries_all`/`exits_all`) contain the walls at p ≥ 1; a wall
at the first cell of a side (p = 0) is counted in `total_runs` but not matched.

With a look-back of L shells, the corner births of shell k are Σ_c `emerge_c(k)`
over the corners c with no passage (`pass_c`) on shells k − L + 1 … k. L = 8
gives the walls CSV's `corner_births` exactly (the tests check this). The
corners CSV adds about 33 bytes per shell (33 MB at k = 10⁶); all other files
are unchanged.

## `--out_wall_events_csv` (implies `--track_walls=1`)

Every raw birth and death of the matching (see `raw_births`, `raw_deaths`), in
shell order. The columns are `k`, `type` (birth or death), `side`, `tau`,
`orient`, `gap_left` and `gap_right` (τ distance to the neighboring wall among
the matched-zone walls of that shell, 999999 if none), `nbr_left_unmatched` and
`nbr_right_unmatched` (the neighbor is also unmatched), `ep_shell`,
`slip_shell`, `non_gray_run_len` (non-gray cells between this wall and the
previous wall on the side), and `blink` (1 if removed as part of a 1-shell
blink). Deaths refer to walls of shell k − 1, with τ measured on shell k − 1.

## File sizes and memory

Measured on the tracked P6 run to max_k = 10⁶ (all trackers and CSV files, as in
the catalog's §6.4 commands): walls CSV 96 MB, corners CSV 33 MB, slips CSV 26
MB, wall events 0.3 MB, episodes 32 kB, shells 28 kB, annuli 2 kB; maximum
resident memory 0.36 GB; checkpoint 0.27 GB. The per-shell files and the tracker
memory grow linearly with max_k. Without the trackers a streaming run needs well
under 100 MB at max_k = 10⁶. A crop (`--crop_box`) is held in memory at one byte
per cell and written as a PPM at three bytes per cell (the 68,001 × 68,001 board
of §S1 needs about 4.6 GB).

## Log (stdout)

Section 5 prints the tracker totals, including corner passages and births, and
the births on episode shells (for both moving directions). Then comes the
wall-count table (Table 8). The exponent-fit summary labels every fit with the
window it actually used. "partial" marks a window cut short by max_k, and "n/a"
a fit with fewer than two points. The summary also prints the Figure-12 local
exponents for every complete dyadic annulus.

## Checkpoints

`--checkpoint_path=P` with `--checkpoint_every_shells=n` and/or
`--checkpoint_every_seconds=s` writes the complete streaming state to P. The
write is atomic: P.tmp is written and synced, the old P becomes P.prev, and
P.tmp is renamed to P. A final checkpoint is written when the simulation ends.
To continue an interrupted run, rerun the **same command** with `--resume=1`. If
P is missing or corrupt, P.prev is used. The resumed run's CSV files and log are
identical to those of an uninterrupted run, except for the elapsed time, which
includes the time before the interruption. A checkpoint is only valid for the
same configuration and a binary built from the same sources. Its size grows
linearly with the shell reached: for a fully tracked P6 run, 0.27 GB at shell
10⁶ and 1.3 GB at shell 4 × 10⁶. `--progress_every_seconds=s` prints progress
and an ETA to stderr.

## Post-processors (`paper_tools/reproduce_paper.py`)

*   `--mode=table8 --walls_csv=W --episodes_csv=E [--corners_csv=C]`: Table 8,
    one row per factor-2.5 window. It includes *Net entries in ep.* and the
    share of corner births on episode shells, which are two different measures
    and are labelled separately: *Births in ep.* uses the 20-shell look-back
    (shells k − 19 … k) of Table 8 and needs the corners CSV of the same run;
    *(L = 8)* is the walls CSV's 8-shell `corner_births`. It also gives the
    North-side wall speeds of the window (overall, slip shells, quiet shells).
    The episode rate is given as starts per shell × √k_m, with k_m =
    √(k_lo·k_hi). A note marks an episode still open at max_k. The exit status
    is 1 if any window fails to close (`chk` ≠ 0).
*   `--mode=sec64 --walls_csv=W --corners_csv=C --episodes_csv=E
    [--lookback=8,20]`: per factor-2.5 window, the §6.4/§S6 statistics: the
    share of corner births on episode shells for each look-back, ΔN_runs on
    quiet shells (and its share), the ΔN rate per episode shell over that per
    quiet shell, g = ΔN/ΔΣ, the non-blink deaths 12–29 and ≥ 30 cells from a
    corner, Net entries in ep. with walls matched at |τ| ≤ k − 12 and with all
    walls matched, the net corner creation on episode shells per episode ("net
    corner creation per episode"; "corner net per episode" in earlier releases)
    and (entries − exits on episode shells) per episode ("net entries per
    episode"; "net corner creation per episode" in earlier releases).
    `--mode=sec63` (the name of earlier releases) is an alias.
*   `--mode=slipcompare --slips_csv=S [--k_hi=K]`: Def 1 against Def 2. The
    Def-2-only shells are split into: first shell after an episode, second
    shell after an episode, shell just before an episode, and others (all
    listed).
*   `--mode=quarter_turn --walls_csv=W` (or `--inputs=label=prefix,...`)
    `[--k_lo=16000 --k_hi=96000 --blocks=8]`: the growth factor of I(k) =
    `interior_walls` per quarter turn (λ = 5/2).
    *   The estimate is the geometric mean of I(⌊2.5k⌋)/I(k) over k_lo ≤ k ≤
        k_hi.
    *   Its uncertainty is the standard error over 8 consecutive blocks of
        equal width in log k: SD of the block values / √8. The block range
        and an OLS cross-check (2.5^slope of log I against log k over
        [k_lo, 2.5·k_hi]) are also printed.
    *   D = 1 + log(factor)/log 2.5.
    *   The blocks are adjacent pieces of one trajectory, so the standard
        error is indicative only and not a strict confidence interval.
*   `--mode=p5_median`: the median and the maximum of N_runs of P5 over every
    shell 24,400..25,600. It runs the analyzer, or reads `--shells_csv`.
*   `--mode=figure --figure=8|12|13 --inputs=label=prefix,...`: SVG figures
    drawn from `PREFIX_annuli.csv` / `_shells.csv` (Figures 8 and 12) and
    `PREFIX_walls.csv` / `_episodes.csv` (Figure 13). The plotted values are
    also printed. `--mode=compose --figure=2|5|6|7|9|11` assembles PNG panels
    and a labelled SVG from the catalog commands' PPM crops.
