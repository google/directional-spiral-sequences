// Copyright 2026 Google LLC
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     https://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

// Library for ultra-fast O(k)-memory simulation, band/fractal analysis, and
// sub-region / overview rendering of 2-player directional Red & Black spirals
// up to 2,000,001 x 2,000,001 (max_k = 10^6, N = 4 * 10^12 cells).
#ifndef FRACTAL_BAND_ANALYZER_LIB_H_  // NOLINT(build/header_guard)
#define FRACTAL_BAND_ANALYZER_LIB_H_

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace red_black_spiral {

struct Offset {
  int fwd;    // Δfwd (-dr): positive in direction of spiral step
  int right;  // Δright (dc): positive radially outward (to the right of step)
};

// Order of the two integers in a textual offset "a:b".
enum class OffsetOrder {
  kRightFwd,  // "a:b" = (Δright, Δfwd), the order used in the paper (default).
  kFwdRight,  // "a:b" = (Δfwd, Δright), the order of earlier releases.
};

// Parses a comma-separated list of "a:b" offsets, e.g. "2:4,1:3,1:2,-4:-1" for
// the pattern P6 = {(2,4), (1,3), (1,2), (-4,-1)} in (Δright, Δfwd) order.
// Every entry must be two integers separated by ':'. On a malformed entry the
// whole list is rejected: an empty vector is returned and, if `error` is not
// null, *error names the offending entry (it is cleared on success).
std::vector<Offset> ParseOffsetList(const std::string& text, OffsetOrder order,
                                    std::string* error = nullptr);

struct Vec2 {
  int dx;
  int dy;
};

struct ShellBandStats {
  int64_t k = 0;
  int64_t black_cnt = 0;
  int64_t red_cnt = 0;
  int64_t gray_cnt = 0;
  int64_t raw_transitions = 0;
  int total_runs_no_gray = 0;
  int arms_ge_k_8 = 0;
  int arms_ge_k_20 = 0;
  int arms_ge_k_50 = 0;
  int arms_ge_k_100 = 0;
  int arms_ge_k_200 = 0;
  int arms_ge_k_500 = 0;
  int arms_ge_k_1000 = 0;
  int arms_ge_k_2000 = 0;
  int arms_ge_k_5000 = 0;
  int arms_ge_2 = 0;
  int arms_ge_5 = 0;
  int arms_ge_10 = 0;
  int arms_ge_20 = 0;
  int arms_ge_50 = 0;
  int64_t rad_walls = 0;
  int64_t wall_2d_cells = 0;
};

struct AnnulusBandStats {
  int64_t r_min = 0;
  int64_t r_max = 0;
  int64_t total_cells = 0;
  int64_t interior_cells = 0;
  int64_t black_cells = 0;
  int64_t red_cells = 0;
  int64_t gray_cells = 0;
  int64_t tan_walls = 0;
  int64_t rad_walls = 0;
  int64_t wall_2d_cells = 0;
};

struct CropWindow {
  int64_t x_min = 0;
  int64_t x_max = -1;
  int64_t y_min = 0;
  int64_t y_max = -1;
  std::vector<uint8_t>
      pixels;  // 0=Gray, 1=Black, 2=Red, row-major from y_max down to y_min

  bool enabled() const { return x_max >= x_min && y_max >= y_min; }
  int64_t width() const { return enabled() ? (x_max - x_min + 1) : 0; }
  int64_t height() const { return enabled() ? (y_max - y_min + 1) : 0; }
};

// Per-shell slip detection under both definitions:
//  - Def 1 (§3.2, the paper's slip shells; detector in §S1): largest round-end
//    gap |b_t - r_t| over rounds whose trailing placement lies on shell k
//    exceeds 8k.
//  - Def 2 (§3.2; the "second kind" of §S1): largest separation |β_j - ρ_j|
//    after any move while the pointers cross shell k reaches 8k - 7 - d.
struct SlipShellStats {
  int64_t k = 0;
  int64_t max_round_end_gap = 0;
  int64_t max_move_sep_on_shell = 0;
  bool is_slip_def1 = false;
  bool is_slip_def2 = false;
};

// Maximal contiguous run of slip shells (an episode).
struct SlipEpisode {
  int episode_index = 0;
  int64_t k_start = 0;
  int64_t k_end = 0;
  int64_t max_gap = 0;
  int runs_before = 0;
  int runs_after = 0;
  int64_t length() const { return k_end - k_start + 1; }
};

// Per-shell wall-tracker record (one per shell k >= 10). Every field is
// documented in fractal_analyzer/OUTPUTS.md (columns of --out_walls_csv).
// Side positions use tau = p - k + 1 in (-k, k], p = 0..2k-1 the offset on the
// side; a wall is the position of a color change in the gray-filled cyclic
// color sequence of the shell.
struct WallShellSummary {
  int64_t k = 0;
  bool is_slip = false;           // Def 1: round-end gap > 8k
  bool is_ep_shell = false;       // slip shell, or the shell after a slip shell
  int total_runs = 0;             // N_runs(k)
  int interior_walls = 0;         // walls with |tau| <= k - 12, all four sides
  int interior_walls_band30 = 0;  // walls with |tau| <= k - 30
  int matched_north_walls = 0;
  double sum_north_disp = 0.0;  // integer-valued sum of matched displacements
  int north_isolated_checked = 0;      // isolated quiet-shell steps checked
  int north_isolated_outside_2_3 = 0;  // ... of which not in {2, 3}
  int corner_passages = 0;
  int corner_births = 0;
  int interior_deaths = 0;  // raw (blinks not removed), |tau| <= (k-1) - 30
  int max_closed_run_width = 0;
  // Matching-based budget of the shell (k >= 11; 0 for k = 10):
  int raw_births = 0;      // unmatched new walls that are not entries
  int raw_deaths = 0;      // unmatched previous walls that are not exits
  int entries = 0;         // unmatched new walls near the incoming corner
  int exits = 0;           // unmatched previous walls near the outgoing corner
  int raw_corner_net = 0;  // dN - dI - exits + entries
  // Filled after the run, once 1-shell blinks are paired:
  int blink_deaths = 0;      // raw deaths at k paired with a birth at k + 1
  int blink_births = 0;      // raw births at k paired with a death at k - 1
  int births_int_nb = 0;     // non-blink births, |tau| <= k - 30
  int births_corner_nb = 0;  // non-blink births, |tau| > k - 30
  int deaths_int_nb = 0;     // non-blink deaths, |tau| <= (k-1) - 30
  int deaths_corner_nb = 0;  // non-blink deaths, |tau| > (k-1) - 30
  int int_death_pairs = 0;   // adjacent dying pairs among deaths_int_nb
  int int_death_pairs_w_le3 = 0;  // ... closing a run at most 3 wide
  // Cell counts of the shell (filled for every tracked shell):
  int64_t gray_cells = 0;
  int64_t tan_walls = 0;      // cyclic color changes between spiral neighbors
  int64_t rad_walls = 0;      // ordinary cells differing from inward neighbor
  int64_t wall_2d_cells = 0;  // ordinary cells that are 2D domain-wall cells
};

// One raw birth or death event of the wall budget (--out_wall_events_csv).
struct WallEventRecord {
  int64_t k = 0;
  int type = 0;  // +1 birth (unmatched new wall), -1 death (unmatched old wall)
  int e = 0;     // side 0..3
  int64_t tau = 0;
  int orient = 1;        // +1 for B->R, -1 for R->B
  int64_t gap_left = 0;  // tau distance to the neighbor wall (999999 if none)
  int64_t gap_right = 0;
  int nbr_left_unmatched = 0;
  int nbr_right_unmatched = 0;
  int ep_shell = 0;
  int slip_shell = 0;
  int non_gray_run_len = 0;
  int blink = 0;  // 1 if removed as part of a 1-shell blink pair
};

// Per-corner record of one shell k >= 10 (--out_corners_csv), so that
// corner births can be recomputed for any look-back L. Corner c is the corner
// at the end of side c. pass[c] counts the walls of shell k - 1 that are 12..14
// cells before corner c and about to pass it (as for `corner_passages`);
// emerge[c] counts the walls of shell k that have just emerged from corner c,
// 12..14 cells after it, with no look-back condition. The tracker's
// `corner_births` of shell k is the sum over c of emerge[c] * [pass[c] = 0 on
// shells k - 7..k] (L = 8). entries_all / exits_all are the entries and exits
// when every wall of a side is matched (not only |tau| <= k - 12), with the
// same entry and exit windows (0 for k = 10).
struct CornerShellRecord {
  int64_t k = 0;
  int16_t pass[4] = {0, 0, 0, 0};
  int16_t emerge[4] = {0, 0, 0, 0};
  int16_t entries_all = 0;
  int16_t exits_all = 0;
};

// One window (k_lo, k_hi] of the wall budget. Walls of consecutive shells
// are matched; a death at shell k paired with a birth at shell k + 1 near the
// orbit position (a 1-shell blink) counts as a surviving wall. The interior is
// the cells farther than 30 from a corner; the corner zones are the rest.
// Exits and entries use the boundary of 12 cells.
struct WallBudgetWindow {
  int64_t k_lo = 0;
  int64_t k_hi = 0;
  bool partial = false;  // shorter than a factor 2.4 in k
  int n_end = 0;
  int d_n = 0;
  int sigma_end = 0;
  int d_sigma = 0;
  int births_ep = 0;  // interior births on episode / quiet shells
  int births_q = 0;
  int deaths_ep = 0;  // interior deaths on episode / quiet shells
  int deaths_q = 0;
  int corner_ep = 0;  // net creation in the corner zones
  int corner_q = 0;
  int d_n_ep = 0;
  int d_n_q = 0;
  int exits_ep = 0;
  int exits_q = 0;
  int entries_ep = 0;
  int entries_q = 0;
  double mean_n = 0.0;
  int check = 0;  // births - deaths + corner - d_n; 0 by construction
};

struct WallTrackerSummary {
  int64_t north_disp_count_non_slip = 0;
  double mean_north_speed_non_slip = 0.0;
  bool all_non_slip_north_steps_in_2_3 = true;
  int64_t north_disp_count_slip = 0;
  double mean_north_speed_slip = 0.0;
  double mean_north_speed_2001_5500 = 0.0;
  // Slip shells among 2001..5500 only (Section 5.4).
  int64_t north_disp_count_slip_2001_5500 = 0;
  double mean_north_speed_slip_2001_5500 = 0.0;
  int total_episodes = 0;
  // The last episode reaches max_k, so its end (and length) is not known.
  bool last_episode_open = false;
  int total_interior_deaths = 0;
  int interior_deaths_on_slip_shells = 0;
  int interior_deaths_width_le_3 = 0;
  int interior_births = 0;            // blinks removed, k > 1000
  int interior_death_pairs = 0;       // adjacent dying pairs, k > 1000
  int interior_death_singletons = 0;  // unpaired interior deaths, k > 1000
  int64_t total_corner_passages = 0;
  int64_t total_corner_births = 0;
  int64_t corner_births_in_episodes = 0;
  bool backward_walls = false;  // walls move toward decreasing tau
  std::vector<WallBudgetWindow> budget_windows;
  std::string budget_report;
  std::vector<SlipEpisode> episodes;
  std::vector<WallShellSummary> shells;
  std::vector<CornerShellRecord> corners;  // parallel to `shells`
  std::vector<WallEventRecord> events;
};

// P4 two-arc boundary analysis (§S9).
struct P4ShellArcStats {
  int64_t k = 0;
  int raw_runs = 0;
  int merged_runs = 0;
  int64_t black_start = 0;
  int64_t red_start = 0;
  double disp_black = 0.0;
  double disp_red = 0.0;
  bool is_jump_slip = false;
  double cum_gray_over_sqrt_n = 0.0;
};

struct P4AnalysisSummary {
  bool all_sampled_ge_56000_have_2_runs = true;
  bool all_1600_to_8000_merge_to_2_runs = true;
  int slip_shells_1600_8000 = 0;
  double slip_share_1600_8000 = 0.0;
  double mean_speed_1600_8000 = 0.0;
  double gray_over_sqrt_n_min = 0.0;
  double gray_over_sqrt_n_max = 0.0;
  std::vector<P4ShellArcStats> shells;
};

struct TrackingOptions {
  bool track_slips = false;
  bool track_walls = false;
  bool analyze_p4_arcs = false;
  bool entry_heading_up = false;  // §S2 equivariant shell-entry heading
  // Optional custom annuli [r_min, r_max) to accumulate instead of default
  // dyadic annuli (used by §6.2 / §S3 surveys):
  std::vector<std::pair<int64_t, int64_t>> custom_annuli;
};

// Periodic checkpointing of the complete streaming state (simulator ring,
// pointers, slip and wall trackers, per-shell records). A run resumed from a
// checkpoint produces exactly the same results as an uninterrupted run.
struct CheckpointOptions {
  std::string path;            // empty: no checkpoints
  int64_t every_shells = 0;    // write after this many shells (0: off)
  double every_seconds = 0.0;  // ... or after this many seconds (0: off)
  bool resume = false;         // load `path` (or `path`.prev) and continue
  // Testing aid: write a checkpoint once shell `stop_after_shell` is complete
  // and return early with AnalysisResult::stopped_early = true (0: off).
  int64_t stop_after_shell = 0;
  double progress_every_seconds = 0.0;  // progress lines on stderr (0: off)
};

struct AnalysisResult {
  int64_t max_k = 0;
  int64_t max_pointer_gap = 0;
  double elapsed_seconds = 0.0;    // includes the time before a resume
  bool stopped_early = false;      // CheckpointOptions::stop_after_shell hit
  int64_t resumed_from_shell = 0;  // last complete shell of the loaded state
  int checkpoints_written = 0;
  std::vector<ShellBandStats> sampled_shells;
  std::vector<AnnulusBandStats> dyadic_annuli;
  CropWindow crop;
  // Populated when TrackingOptions flags are enabled:
  std::vector<SlipShellStats> slip_shells;
  int64_t slip_def1_def2_mismatches = 0;
  WallTrackerSummary wall_tracker;
  P4AnalysisSummary p4_summary;
};

// Rotates a tangent-first offset (fwd, right) into Cartesian (dx, dy) for
// spiral step direction `dir` (0=Right, 1=Up, 2=Left, 3=Down).
Vec2 RotateOffset(int fwd, int right, int dir);

// Maps Cartesian coordinates (x, y) to counter-clockwise spiral index n >= 0.
int64_t CoordsToSpiralIndex(int64_t x, int64_t y);

// Maps spiral index n >= 0 to Cartesian (x, y), step direction `dir`, and shell
// `k`. When `entry_heading_up` is true (§S2), shell-entry cells (k, 1-k) have
// `dir = 1` (Up) instead of `0` (Right).
void SpiralIndexToCoords(int64_t n, int64_t& x, int64_t& y, int& dir,
                         int64_t& k, int origin_seed,
                         bool entry_heading_up = false);

// Computes shell band statistics from the 8*k color array (0=Gray, 1=Black,
// 2=Red).
ShellBandStats ComputeShellBandStats(int64_t k,
                                     const std::vector<uint8_t>& shell_colors);

// Shells whose per-shell statistics are reported when no explicit list is
// given to RunStreamingBandAnalysis(): fixed milestones, a geometric grid of
// ratio 1.04 starting at 50, and the outermost shell `max_k`. Sorted, unique.
std::vector<int64_t> DefaultSampleShells(int64_t max_k);

// Runs the streaming bitboard simulator up to shell `max_k` (board side
// `2*max_k + 1`). `origin_seed` is the heading of the origin piece: 0=Right,
// 1=Up, 2=Left, 3=Down, 4 for the null seed A(0) = ∅ (no attacks from the
// origin), or 5 for the symmetrized seed A(0) = U_u R_u(P); any other value
// throws std::invalid_argument. A non-empty `explicit_sample_shells` replaces
// the default sampling; to extend the default instead, append the extra shells
// to DefaultSampleShells(max_k).
// Throws std::runtime_error if `checkpoint.resume` is set and no valid
// checkpoint for the same configuration can be read.
AnalysisResult RunStreamingBandAnalysis(
    int64_t max_k, const std::vector<Offset>& base_offsets, int origin_seed = 4,
    const std::vector<int64_t>& explicit_sample_shells = {},
    CropWindow crop_request = {}, TrackingOptions tracking_opts = {},
    const CheckpointOptions& checkpoint = {});

// Spiral-index shift n(c + R_u(off)) - n(c) of an offset (fwd, right) for a
// cell c on side `side` (0..3) of shell k that is at least 2d + 1 cells from
// both corners of the side (d = max(|fwd|, |right|)); see Lemma 3.1.
int64_t SideIndexShift(int fwd, int right, int64_t k, int side);

// Number of cells of the streaming simulator's bit ring for a run to `max_k`
// with offsets of Chebyshev radius `d_max` (a power of two).
uint64_t StreamingRingCells(int64_t max_k, int64_t d_max);

// Window edges of the factor-2.5 wall budget: 10, 1000, 2500, 6250, ...
// (each the floor of 1000 * 2.5^j) below max_k, then max_k itself.
std::vector<int64_t> WallBudgetWindowEdges(int64_t max_k);

// Colours of the PPM output: kDefault (Black #0F172A, Red #EB2328, Gray
// #B4BCC6) or kCvd, a colour-vision-deficiency-safe palette (Black #000000,
// Red as vermilion #D55E00, Gray #EBEBEB).
enum class PpmPalette { kDefault, kCvd };

// Writes a CropWindow to a binary PPM (P6) file.
bool WriteCropToPPM(const CropWindow& crop, const std::string& filepath,
                    PpmPalette palette = PpmPalette::kDefault);

// Exponent and local-dimension fit calculator (§6.1, §S4).
struct LocalExponentPoint {
  int64_t r = 0;  // dyadic radius r (comparing [r/2, r) and [r, 2r))
  double w_prev_pct = 0.0;
  double w_cur_pct = 0.0;
  double local_d = 0.0;  // 2 + log2(w(r) / w(r/2))
  double local_run_1_alpha =
      0;  // 1 + OLS slope of log N_runs vs log k on [r/2, 2r]
};

struct ExponentFitSummary {
  double d_fit_100_12800 = 0.0;
  double d_fit_3200_max = 0.0;
  double d_fit_6400_25600 = 0.0;
  double d_fit_51200_409600 = 0.0;
  double d_fit_409600_3276800 = 0.0;  // only meaningful for max_k > 10^6
  double run_exp_1e4_1e5 = 0.0;
  double run_exp_1e5_1e6 = 0.0;
  double run_exp_1e6_1e7 = 0.0;  // only meaningful for max_k > 10^6
  double mean_local_d_6400_409600 = 0.0;
  double sd_local_d_6400_409600 = 0.0;
  double trend_per_decade_6400_409600 = 0.0;
  double trend_se_per_decade_6400_409600 = 0.0;
  std::vector<std::pair<std::pair<int64_t, int64_t>, double>>
      six_annuli_windows;
  std::vector<LocalExponentPoint> local_points;
  std::string report;
};

ExponentFitSummary ComputeExponentFits(const AnalysisResult& res);

// The D fit (complete dyadic annuli with r_min in [lo, hi]) and the run
// exponent (sampled shells in [lo, hi]) for each window, labelled with the
// window actually used (--extra_fit_windows).
std::string FormatExtraFitWindows(
    const AnalysisResult& res,
    const std::vector<std::pair<int64_t, int64_t>>& windows);

// Boundary advance of P4's two arcs (§S9), from AnalysisResult::p4_summary
// (needs analyze_p4_arcs). A step is a shell k in [k_lo, k_hi] whose
// gray-filled shell and the previous one both merge to two runs; its advance
// is the mean of the Black and Red boundary displacements (cells, signed:
// positive in spiral order). A jump is a step with a displacement of at least
// 100 cells.
struct P4AdvanceSummary {
  int steps = 0;
  double mean_abs_advance = 0.0;     // mean of 0.5(|disp_b| + |disp_r|)
  double mean_signed_advance = 0.0;  // mean of 0.5(disp_b + disp_r)
  int jumps = 0;
  double mean_signed_between_jumps = 0.0;
  double mean_abs_between_jumps = 0.0;
  // Shares of the boundary displacements (two per non-jump step) whose sign
  // is opposite to that of mean_signed_between_jumps (steps against the
  // direction of motion), and that are zero.
  double backward_share_between_jumps = 0.0;
  double zero_share_between_jumps = 0.0;
  // Sampled shells (AnalysisResult::sampled_shells) with k >= 56,000, and
  // the first sampled shell k0 such that every sampled shell >= k0 has two
  // raw runs (0 if none).
  int sampled_ge_56000 = 0;
  int64_t first_sampled_shell_all_2_runs_from = 0;
  // The first sampled shell above k_hi with two raw runs (0 if none).
  int64_t first_sampled_2_run_shell = 0;
};

P4AdvanceSummary SummarizeP4Advance(const AnalysisResult& res,
                                    int64_t k_lo = 1600, int64_t k_hi = 8000);

// Scale-invariance scanner (§5.4, §S1) and diagonal continuity (§S1; used in
// §S3).
struct ScaleInvarianceScanResult {
  // Best lambda and agreement for m = 0 (dilation), 1 (ccw), 2 (half-turn), 3
  // (cw)
  double best_lambda[4] = {0, 0, 0, 0};
  double best_agree[4] = {0, 0, 0, 0};
  double best_lambda_lo[4] = {0, 0, 0, 0};  // range within 2 percentage points
  double best_lambda_hi[4] = {0, 0, 0, 0};
  int best_m = 0;
  double fig6b_preimage_agree = 0.0;
  std::vector<std::pair<int64_t, double>> band_preimage_optima;
  // The scanned lambda grid (ascending) and the agreement curve of each map on
  // it (agree_curve[m][i] at lambdas[i]).
  std::vector<double> lambdas;
  std::vector<double> agree_curve[4];
  // Agreement expected if the colours of a cell and of its image were
  // independent with the Red and Black shares of the scanned cells:
  // p_red^2 + p_black^2.
  double unrelated_baseline = 0.0;
  std::string report;
};

ScaleInvarianceScanResult ScanScaleInvariance(const CropWindow& board,
                                              int64_t r_min, int64_t r_max,
                                              double lam_min = 1.30,
                                              double lam_max = 4.00,
                                              double lam_step = 0.02,
                                              double extra_lam = 0.0);

// Alternative "generator" scoring of a scale-invariance scan (§5.4, §S3;
// --scale_scoring=generator). The four maps z -> lambda i^m z are not
// independent: a cw quarter turn with factor lambda implies a half turn with
// lambda^2, a ccw quarter turn with lambda^3 and a dilation with lambda^4. So
// the scoring takes the generator, the high-agreement map with the smallest
// lambda, and reports its predicted orbit:
//   1. Candidates: for each map m, the grid points i with agreement >=
//      min_agree that are the maximum of the curve of m over
//      [lambda_i / peak_window, lambda_i * peak_window]. For the dilation
//      (m = 0) only lambda >= dilation_min_lambda is a candidate: as lambda ->
//      1 the dilation tends to the identity and its agreement to 100% for any
//      board with large domains. The default 2.0 never removes the orbit image
//      lambda^4 >= 2.44 of a quarter turn on a grid starting at 1.25.
//   2. A candidate is flat ("lambda undetermined") if the contiguous run of
//      grid points around it with agreement >= its agreement - 0.02 spans a
//      factor >= flat_ratio in lambda (e.g. wedges, invariant under every
//      dilation).
//   3. High agreement: a non-flat candidate is eligible if its agreement is
//      at least that of the best non-flat candidate minus max_gap_to_best
//      (default 5 points, the margin of the default scoring), so that a weak
//      unrelated peak at small lambda does not displace a strong symmetry.
//      The generator is the eligible candidate with the smallest lambda (ties:
//      higher agreement).
//   4. Orbit check of a quarter-turn generator (m_g, lambda_g): the half turn
//      at lambda_g^2, the opposite quarter turn at lambda_g^3 and the dilation
//      at lambda_g^4; of a half-turn generator: the dilation at lambda_g^2.
//      The image agreement is the maximum of that map's curve over the grid
//      points within a relative distance orbit_lambda_tol * j of lambda_g^j;
//      images outside the grid are not checked. The orbit is consistent if
//      every checked image reaches min_agree - orbit_agree_slack.
// A board is a quarter-turn spiral under this scoring if its generator is a
// quarter turn (with require_orbit: and its orbit is consistent); its sense is
// the generator's. No margin between the two quarter turns is required.
struct GeneratorScoringOptions {
  double min_agree = 0.75;
  double dilation_min_lambda = 2.0;
  double peak_window = 1.10;
  double flat_ratio = 1.5;
  double max_gap_to_best = 0.05;
  double orbit_lambda_tol = 0.03;
  double orbit_agree_slack = 0.10;
  bool require_orbit = false;
};

enum class ScaleGeneratorKind {
  kNone,          // No map reaches min_agree at a candidate peak.
  kUndetermined,  // Only flat candidates: lambda undetermined.
  kQuarterTurn,   // m = 1 (ccw) or m = 3 (cw).
  kHalfTurn,      // m = 2.
  kDilation,      // m = 0, lambda >= dilation_min_lambda.
};

struct ScaleGenerator {
  ScaleGeneratorKind kind = ScaleGeneratorKind::kNone;
  int m = -1;
  double lambda = 0.0;
  double agree = 0.0;
  // Maps with a flat candidate (lambda undetermined for that map).
  bool flat[4] = {false, false, false, false};
  double flat_lo[4] = {0, 0, 0, 0};
  double flat_hi[4] = {0, 0, 0, 0};
  struct OrbitImage {
    int m = 0;
    int power = 0;
    double predicted_lambda = 0.0;
    bool in_grid = false;
    double best_lambda = 0.0;  // argmax within the tolerance
    double agree = 0.0;
  };
  std::vector<OrbitImage> orbit;
  bool orbit_consistent = false;
  bool orbit_required = false;  // GeneratorScoringOptions::require_orbit
  // At least one orbit image lies inside the grid (otherwise the orbit check
  // is vacuous).
  bool orbit_checked() const {
    for (const OrbitImage& img : orbit) {
      if (img.in_grid) return true;
    }
    return false;
  }
  // Quarter-turn spiral under the generator scoring.
  bool quarter_turn_spiral() const {
    return kind == ScaleGeneratorKind::kQuarterTurn &&
           (orbit_consistent || !orbit_required);
  }
};

ScaleGenerator ScoreScaleGenerator(const ScaleInvarianceScanResult& scan,
                                   const GeneratorScoringOptions& opts = {});

// Multi-line description of a generator scoring (for --scale_scoring=generator
// after the scan report).
std::string FormatScaleGenerator(const ScaleGenerator& gen,
                                 const GeneratorScoringOptions& opts = {});

// The best lambda of the preimage of z -> lambda i z in each dyadic annulus
// [r, 2r), r = 100, 200, ..., that lies inside the crop, over the grid
// lam_lo, lam_lo + lam_step, ..., lam_hi (§S1). Annuli with no comparable
// cell are left out.
std::vector<std::pair<int64_t, double>> ScanBandPreimageOptima(
    const CropWindow& board, int64_t max_k, double lam_lo = 2.30,
    double lam_hi = 2.80, double lam_step = 0.005);

double ComputeDiagonalContinuity(const CropWindow& board, int64_t max_k);

double ComputeHalfTurnAntisymmetry(const CropWindow& board, int64_t radius_k);

// Lemma 3.1 locality and Proposition 3.2 δ(m) >= 8k - 7 - d checker.
struct LocalityCheckResult {
  int64_t total_cells_checked = 0;  // 1 <= m < N
  int64_t locality_satisfied = 0;
  int64_t c_empty_among_local = 0;
  int64_t lemma31_disagreements = 0;
  int64_t prop32_cells_checked = 0;
  int64_t prop32_bound_violations = 0;
  int64_t min_excess_over_bound = 0;  // min(delta(m) - (8k - 7 - d))
  double locality_pct() const {
    return total_cells_checked > 0
               ? (100.0 * locality_satisfied / total_cells_checked)
               : 0.0;
  }
  double c_empty_pct() const {
    return locality_satisfied > 0
               ? (100.0 * c_empty_among_local / locality_satisfied)
               : 0.0;
  }
};

LocalityCheckResult RunLocalityCheck(int64_t max_k,
                                     const std::vector<Offset>& offsets,
                                     int origin_seed);

bool RunFullLocalitySuite(int64_t max_k_override, std::string* report);

// Full-board vs streaming cross-check, Tables S1 & S3, Fig 5(a),
// Remark 2.4, P5 equality rounds, §5.1 counterexample, §S2 equivariant K_fwd.
bool RunSimulatorVerificationSuite(int64_t cross_check_k, std::string* report);

// K_out crystal checker (Tables 4 & S4) and corner-signature periodicity.
bool RunCrystalAndPeriodicityCheck(int64_t max_k, std::string* report);

// 2x2 statistics of predicted vs observed spiral sense, for the counts
// {{a, b}, {c, d}} with rows = predicted (ccw, cw) and columns = observed
// (ccw, cw).
struct ContingencyStats {
  int n = 0;
  double agreement = 0.0;  // (a + d) / n
  // Agreement expected under independence, p_pred * p_obs + (1 - p_pred) *
  // (1 - p_obs), with p_pred = (a + b) / n and p_obs = (a + c) / n.
  double baseline = 0.0;
  double kappa = 0.0;  // Cohen's kappa; NaN when baseline == 1
  // One-sided Fisher exact test for positive association: P(X >= a) for X
  // hypergeometric with the margins of the table.
  double fisher_p = 1.0;
  // One-sided binomial test of the agreement against 50%: P(Bin(n, 1/2) >=
  // a + d).
  double binomial_p = 1.0;
};

ContingencyStats ComputeContingencyStats(int a, int b, int c, int d);

// Spearman rank correlation of x and y, with average ranks for ties. Returns
// NaN for fewer than two points or a constant series.
double SpearmanRankCorrelation(const std::vector<double>& x,
                               const std::vector<double>& y);

// Lambda grid of the quarter-turn scale scan in the spiral survey.
enum class SurveyLambdaGrid {
  kUniform,  // Step 0.01 on [1.25, 12]; lambda_0 is not added (default).
  kLegacy,   // Earlier releases: step 0.02 on [1.25, 4), step 0.05 on [4, 12],
             // plus lambda_0 of each piece.
  kOffset,   // Step 0.01 on [1.255, 12]: contains no integer and no lambda_0
             // (the sensitivity check of the paper's §5.4).
};

// Survey runner ("spiral", "dim", or "staged"). `spiral_lambda_grid` only
// affects the "spiral" survey.
// `staged_persistence_max_run_exp` is the upper bound on the run exponent in
// the staged survey's persistence test at k = 10^5 (default 1; not positive
// or not finite: no upper bound); the report gives the counts both with and
// without it.
// `spiral_generator_scoring` adds to the spiral survey's report (which is
// otherwise unchanged) every count of the quarter-turn test re-scored with
// ScoreScaleGenerator (--scale_scoring=generator).
bool RunSurveyMode(
    const std::string& survey_type, int seed_start, int seed_end,
    int count_per_seed, std::string* report,
    SurveyLambdaGrid spiral_lambda_grid = SurveyLambdaGrid::kUniform,
    double staged_persistence_max_run_exp = 1.0,
    bool spiral_generator_scoring = false);

// Number of worker threads of the surveys (0 = one per hardware thread, the
// default).
void SetParallelThreads(int num_threads);

// Placement sequences of §2 under `origin_seed`: b_terms and r_terms receive
// the indices b_t and r_t of the (t+1)-th Black and Red placements,
// t = 0..num_terms-1, and gray_terms (if not null) the num_gray smallest gray
// indices. Since both sequences increase (Lemma 2.1), these are the smallest
// Black, Red and gray indices of the final board, read from the streaming
// simulator (up to shell 4096).
void ComputeInitialTerms(const std::vector<Offset>& offsets, int origin_seed,
                         int num_terms, std::vector<int64_t>* b_terms,
                         std::vector<int64_t>* r_terms,
                         std::vector<int64_t>* gray_terms = nullptr,
                         int num_gray = 10);

// Table of b_t and r_t (t = 0..num_terms-1) and the first num_gray gray
// indices for K_in, K_out, K_fwd, K_bwd and P6 under the null seed and for the
// knight K under the seed A(0) = K (origin_seed = 5).
std::string FormatInitialTermsTable(int num_terms, int num_gray = 10);

}  // namespace red_black_spiral

#endif  // FRACTAL_BAND_ANALYZER_LIB_H_  // NOLINT(build/header_guard)
