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

// Computer-assisted proof checkers (Section 5, Section 6.3, Appendix A) and
// 1D shell-map front & monotone-row analyzers (Section 4, Section 7, Appendix
// B) for "Directional Red and Black Pieces on the Square Spiral".
#ifndef PROOF_FRONT_ANALYZER_LIB_H_  // NOLINT(build/header_guard)
#define PROOF_FRONT_ANALYZER_LIB_H_

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "../fractal_analyzer/fractal_band_analyzer_lib.h"  // NOLINT(build/include)

namespace red_black_spiral {

inline bool operator==(const Offset& a, const Offset& b) {
  return a.fwd == b.fwd && a.right == b.right;
}

// Exact rational number num / den with den > 0 and gcd(|num|, den) == 1.
struct Rational {
  int64_t num = 0;
  int64_t den = 1;

  static Rational Make(int64_t n, int64_t d);
  double ToDouble() const {
    return static_cast<double>(num) / static_cast<double>(den);
  }
  std::string ToString() const;
  bool operator==(const Rational& o) const {
    return num == o.num && den == o.den;
  }
  bool operator!=(const Rational& o) const { return !(*this == o); }
  bool operator<(const Rational& o) const {
    return __int128_t{num} * o.den < __int128_t{o.num} * den;
  }
  bool operator<=(const Rational& o) const { return !(o < *this); }
  bool operator>(const Rational& o) const { return o < *this; }
  bool operator>=(const Rational& o) const { return !(*this < o); }
};

// Summary of the front speed s(P) computed by all four methods of Theorem 4.1.
struct FrontSpeedInfo {
  bool has_outward = false;
  int max_a = 0;
  std::vector<Offset> outward_offsets;
  Rational speed_zero_of_h;
  Rational speed_minimax;
  Rational speed_maximin;
  Rational speed_hull_edge;
  bool all_four_agree = false;
  Offset active_max_v{0, 0};
  Offset active_min_w{0, 0};
  Rational c_star;
  // Predicted quarter-turn dilation factor (|s| + 1) / (|s| - 1) when |s| > 1.
  Rational lambda_0;
  bool is_fast = false;
};

FrontSpeedInfo ComputeFrontSpeed(const std::vector<Offset>& offsets);

// Result of iterating monotone-row recursion (4.1) from a sharp interface.
struct MonotoneRowResult {
  FrontSpeedInfo speed_info;
  int period_q = 0;
  int64_t shift_p = 0;
  std::vector<int64_t> cycle_widths;
  Rational mean_width;
  bool periodic_zone_is_gray = true;
  bool had_undecided_in_transient = false;
};

MonotoneRowResult RunMonotoneRowDynamics(
    const std::vector<Offset>& offsets, const std::vector<int64_t>& init_x = {},
    const std::vector<int64_t>& init_y = {});

// Result of iterating the exact 1D shell map Phi on infinite rows with
// monochromatic tails (B on the left, R on the right).
struct ExactFrontCycle {
  int period_q = 0;
  int64_t shift_p = 0;
  std::vector<int64_t> wall_increments;
  std::vector<std::string> transition_words;
  bool had_undecided_in_transient = false;
  bool periodic_zone_all_decided = true;
};

struct FrontSolverResult {
  bool has_outward = false;
  int max_a = 0;
  // All periodic attractors reached (1 in deterministic mode without undecided
  // cells; potentially multiple in branch_on_undecided mode).
  std::vector<ExactFrontCycle> attractors;
  int branches_explored = 0;
};

FrontSolverResult RunExactFrontSolver(const std::vector<Offset>& offsets,
                                      bool branch_on_undecided = false,
                                      int max_branches = 256);

// Verifies Proposition 4.3 and prints Table B.1 for |j| <= max_abs_j.
bool VerifyP6Proposition43(int max_abs_j, std::string* report = nullptr);

// Runs the front and monotone-row test suite (Table 3, Table B.2, Corollary
// 4.2(c), Problem 7.4(i), the P6 attractor test) and returns a full
// human-readable verification report.
bool RunFrontAndProblem74Suite(std::string* report);

// -----------------------------------------------------------------------------
// Computer-assisted proofs and finite checks (Section 5, Section 6.3,
// Appendix A)
// -----------------------------------------------------------------------------

// Certificate of Theorem 5.5 (Forward Knight under the null seed; Appendix
// A.2).
struct KfwdCertificate {
  // Colors (1=Black, 2=Red, 0=Gray) of the first 3,511 spiral indices
  // (0..3510).
  std::vector<uint8_t> initial_colors;
  // Twelve 60-letter window words indexed by [side e in 0..3][k mod 3 in 0..2].
  // Values are 1=Black, 2=Red, 0=Gray.
  uint8_t windows[4][3][60];
};

// Generates the Theorem 5.5 certificate from simulation / Table 5.
KfwdCertificate BuildKfwdCertificate();

// Writes / reads the ~4.7 kB certificate file kfwd_certificate.txt. The
// reader rejects any character other than B, R and G in the INITIAL_3511
// block and in the WINDOW words, and any other line outside comments.
bool WriteKfwdCertificateFile(const KfwdCertificate& cert,
                              const std::string& filepath);
bool ReadKfwdCertificateFile(const std::string& filepath, KfwdCertificate* cert,
                             std::string* error = nullptr);

// Full verification of Theorem 5.5 (Appendix A.2, Steps 1-5), Table A.1, and
// Corollary 5.6
// from a KfwdCertificate alone.
struct KfwdVerificationResult {
  bool cert_matches_table5 = false;
  bool step1_decision_rule_ok = false;
  int64_t step1_checked_indices = 0;
  // Step 1 as required by the proof: (5.1) at the indices 0..101,790 (through
  // the window Z_3(159)); step1_decision_rule_ok covers all checked shells.
  bool step1_required_ok = false;
  int64_t step1_required_end = 0;
  bool step2_corner_geometry_ok = false;
  // Step 3: the laws 3E_e(k) = 3E(z_0 - 1) are affine on each residue class
  // k mod 3 on 30..max_check_k and equal those stated in Step 3; the leader
  // statement (Red leads at the start of Z_0(k), Z_2(k), Black at Z_1(k),
  // Z_3(k)) holds on every shell step3_leaders_from <= k <= max_check_k, and
  // step3_leaders_ok requires step3_leaders_from <= 67.
  bool step3_formulas_ok = false;
  int64_t step3_leaders_from = 0;
  bool step3_leaders_ok = false;
  bool step4_two_pass_ok = false;
  bool step5_interior_ok = false;
  bool margins_affine_and_match_table_a1 = false;
  // The laws of Table A.1 read off at k = 41..46 hold on 41..max_check_k
  // (independently of the stored copy of the table).
  bool table_a1_laws_affine = false;
  bool margins_nonneg_from_160 = false;
  int64_t se_ii_margin_at_159 = 0;
  int64_t se_ii_margin_at_162 = 0;
  bool cor56_counts_and_gaps_ok = false;
  // Corollary 5.6(a) on the shells 1..max_check_k: the cells with
  // |x| > |y| + 18 are Black and those with |y| > |x| + 18 are Red.
  bool cor56a_ok = false;
  int64_t cor56a_cells = 0;
  int64_t cor56a_violations = 0;
  // Theorem 5.5's side bounds on the shells 1..max_check_k: the cells of a
  // side at end-distance > 18 and start-distance > 4 carry the side colour
  // (side_bounds_ok), and the largest end-distance of a cell with
  // start-distance > 4 that does not is 18 on every shell k = 1 (mod 3),
  // k >= 13, and on no other shell (bound18_ok). Also: the number of shells
  // where it is 18, the number of shells k = 1 (mod 3), k >= 13, where it is
  // not, the other shells where it is 18 (none expected), its range over
  // k >= 30 per residue k mod 3, and
  // the largest start-distance of a non-side cell at end-distance > 18 for
  // k >= 30.
  bool side_bounds_ok = false;
  int64_t side_bound_violations = 0;
  bool bound18_ok = false;
  int64_t bound18_shells = 0;
  int64_t bound18_mismatches = 0;
  std::vector<int64_t> bound18_other_shells;
  int64_t side_max_end_dist_lo[3] = {0, 0, 0};
  int64_t side_max_end_dist_hi[3] = {0, 0, 0};
  int64_t side_max_start_dist_from30 = 0;
  // Corollary 5.6(d) on the windows Z_e(k), per residue r = k mod 3: the
  // smallest k* such that, for every k* <= k <= max_k - 3 with k = r mod 3,
  // the round events of shells k and k + 3 agree with every round-end gap
  // grown by 1 or 5 (slope 1/3 or 5/3) by the same amount for all k; the
  // number of event rounds per shell from k* on and at k* - 3; the number of
  // distinct affine laws 3 * gap = s * k + b; and the constant c of the top
  // law (5k - c) / 3.
  int64_t cor56d_kstar[3] = {0, 0, 0};
  int cor56d_rounds[3] = {0, 0, 0};
  int cor56d_rounds_before_kstar[3] = {0, 0, 0};
  int cor56d_distinct_laws[3] = {0, 0, 0};
  int64_t cor56d_top_law_c[3] = {0, 0, 0};
  // Largest k at which the rounds of two events of a shell (counted from the
  // first event of the shell, affine in k from k*) meet; below k* when the
  // list of events is the same for every k >= k*.
  double cor56d_largest_crossing[3] = {0, 0, 0};
  bool cor56d_event_laws_ok = false;
  // Corollary 5.6(d) on the joint event lists J(k): the rounds in which a
  // pointer lies in one of the windows Z_3(k - 1), Z_0(k), ..., Z_3(k),
  // Z_0(k + 1) or jumps over one of the interiors between them. Per residue
  // r = k mod 3: the smallest k* from which J(k) and J(k + 3) agree with every
  // gap grown by the same 1 or 5; the number of rounds of J(k) from k* on;
  // the largest k at which two rounds of J(k) (counted from its first round,
  // affine in k from k*) meet; the constant c of the largest law (5k - c) / 3
  // among the rounds whose trailing placement lies in shell k, the smallest k
  // from which it exceeds the other laws of those rounds, and the zone of
  // J(k) holding the leading pointer when it is attained (2, 4, 6, 8 for
  // Z_0(k), ..., Z_3(k)).
  int64_t cor56d_joint_kstar[3] = {0, 0, 0};
  int cor56d_joint_rounds[3] = {0, 0, 0};
  double cor56d_joint_largest_crossing[3] = {0, 0, 0};
  int64_t cor56d_joint_top_law_c[3] = {0, 0, 0};
  int64_t cor56d_joint_dominates_from[3] = {0, 0, 0};
  int cor56d_joint_top_zone[3] = {0, 0, 0};
  bool cor56d_joint_ok = false;
  std::string report;
};

KfwdVerificationResult VerifyKfwdTheorem55(const KfwdCertificate& cert,
                                           int64_t max_check_k = 6000);

// Corollary 5.2 for the Inward Knight (K_in): the induction hypotheses of
// Theorem 5.1, gray-count and corner periodicity across all 6 seeds (null, 4
// directional, symmetrized).
struct KinSeedPeriodicity {
  std::string seed_name;
  int origin_seed = 4;
  // First shell k0 from which the induction hypotheses of Theorem 5.1 hold at
  // every edge interior of the shells k0..thm51_checked_max_k (max_k).
  int thm51_onset_k0 = 0;
  int thm51_checked_max_k = 0;
  bool thm51_interiors_target_free = false;
  bool thm51_inductive_hyp_holds = false;
  int max_round_gap_after_k5 = 0;
  int max_diag_dist_non_alternating = 0;
  int gray_period = 0;
  int gray_onset_k = 0;
  int gray_per_period = 0;
  Rational gamma;
  int window_period_mod_swap = 0;
  int window_period_exact = 0;
  int window_onset_k = 0;
  // Index-window corner state (24 indices on either side of the corner index
  // on the shells k - 2..k, and the zone-entry pointer order): period up to
  // an exchange of the colours, exact period, and onset up to the exchange.
  int xi_period_mod_swap = 0;
  int xi_period_exact = 0;
  int xi_onset_k = 0;
  // The state Xi(k) of the proof of Corollary 5.2 (Appendix A.2): the
  // colours of the cells of the shells k - 2..k within Chebyshev distance 24
  // of each corner point, in corner coordinates, and the pointer order when
  // the first pointer reaches the last cell of the edge interior before the
  // zone. xi_k2 = max(k0 + d + 1, 9d + 9); xi_return_t is the smallest T with
  // Xi(k2 + T) = Xi(k2); xi_a2_period the exact period of Xi on k2..max_k and
  // xi_a2_onset_k the first shell from which it holds; xi_pointers_adjacent
  // whether the pointers are adjacent at the last cell of every edge interior
  // of the shells k0..max_k.
  int xi_k2 = 0;
  int xi_return_t = 0;
  int xi_a2_period = 0;
  int xi_a2_onset_k = 0;
  bool xi_pointers_adjacent = false;
};

bool VerifyKinCorollary52(int64_t max_k,
                          std::vector<KinSeedPeriodicity>* results,
                          std::string* report);

// Theorem 5.1 and Corollary 5.2 (Appendix A.2) for a general purely inward
// pattern P of radius d under one seed, with the constants of the paper for
// that d: corner zones [c - (2d + 1), c + (2d + 1)] of 4d + 3 indices around
// each corner index c (for the junction, the last cell of a shell), the edge
// interiors I = [f, g] between them, k1 = 2d + 2, and the state Xi(k) of the
// proof of Corollary 5.2 (the cells of the shells k - d..k within Chebyshev
// distance 8d + 8 of each corner point, in corner coordinates, and the
// pointer order when the first pointer reaches the last cell g of the edge
// interior before each zone). The default (P = {(-1, 0), (-1, -1), (-2, 0),
// (-2, 3)}, d = 3, symmetrized seed, east-side cells j = 7, 8, 9) is the
// sharpness example of Section 5.1.
struct InwardCor52Options {
  // Offsets as right:fwd pairs (OffsetOrder::kRightFwd).
  std::string offsets = "-1:0,-1:-1,-2:0,-2:3";
  // 0..3 directional (Right, Up, Left, Down), 4 null, 5 symmetrized.
  int origin_seed = 5;
  int64_t max_k = 200;
  // The cells (k, -k + j), j in black_east_cells (on shell k at distance j
  // from the diagonals, after the shell-entry cell), must be Black on every
  // shell k >= black_from_k; empty for no such check.
  std::vector<int> black_east_cells = {7, 8, 9};
  int64_t black_from_k = 10;
};

struct InwardCor52Result {
  int d = 0;                // radius of P
  bool all_inward = false;  // every offset (a, b) has a <= -1
  int k1 = 0;               // 2d + 2
  // Shell of the first overtaking placement (pointers within 4d + 3) with
  // both pointers beyond shell k1 - 1; 0 if none.
  int first_overtake_k = 0;
  // No forward target of a piece lies in an edge interior of the shells
  // k1..max_k (Lemma A.2).
  bool interiors_target_free = false;
  // Smallest k0 >= max(4d + 4, first_overtake_k + 1) such that every edge
  // interior I = [f, g] of the shells k0..max_k satisfies the induction
  // hypothesis of Step 2 (the first placement at an index >= f is at f, with
  // the other pointer in the zone before I or at the cell before that zone),
  // the round-end gaps are <= 4d + 4 and every gray cell and non-alternating
  // pair of a side lies within 6d + 5 of the diagonals; max_k + 1 if shell
  // max_k fails.
  int k0 = 0;
  int max_gap_from_k0 = 0;           // round-end gap, trailer in k0..max_k
  int max_non_alt_dist_from_k0 = 0;  // distance of Theorem 5.1(2), k0..max_k
  // The pointers are adjacent when the first of them reaches the last cell of
  // each edge interior of the shells k0..max_k (the pointer order of Xi is
  // one bit).
  bool pointers_adjacent = false;
  int k2 = 0;           // max(k0 + d + 1, 9d + 9)
  int xi_return_t = 0;  // smallest T >= 1 with Xi(k2 + T) = Xi(k2); 0 if none
  int xi_period = 0;    // exact period of Xi on k2..max_k (cross-check)
  int xi_onset_k = 0;   // first shell from which that period holds
  // The cells (k, -k + j) lie in the window of Xi(k) at the junction corner.
  bool black_cells_in_xi = false;
  bool black_cells_ok = false;     // Black on every shell black_from_k..max_k
  int64_t black_first_bad_k = -1;  // first shell where one is not Black
  // All of the above hold and max_k >= k2 + T, so by Corollary 5.2
  // Xi(k + T) = Xi(k) for every k >= k2, and the cells are Black on every
  // shell k >= black_from_k.
  bool certified = false;
  std::string report;
};

InwardCor52Result VerifyInwardCorollary52(const InwardCor52Options& opts);

// Finite check (a) of Section 6.3 (Appendix A.3) - P6 orbit walls (2, 3, and
// 4 walls).
struct OrbitWallsCheckResult {
  int configs_2_walls = 0;
  int configs_3_walls = 0;
  int configs_4_walls = 0;
  int max_undecided_in_row = 0;
  int rows_with_gt4_undecided = 0;
  int max_steps_to_repeat = 0;
  int branches_cut_at_60 = 0;
  bool no_row_exceeds_orbit_count = false;
  bool spacing_ge_2_never_interacts = false;
  bool variation_never_increases_without_undecided = false;
  int pointer_order_dependent_configs = 0;
  std::string report;
};

OrbitWallsCheckResult VerifyP6OrbitWalls();

// Finite check (b) of Section 6.3 (Appendix A.3) - P6 balance cells
// (Proposition 6.3).
struct SeedCellsCheckResult {
  bool exact_four_seed_cells_per_shell = false;
  bool offsets_match_3_2k2_4k2_6k2 = false;
  bool geometry_independent_beyond_k20 = false;
  std::string report;
};

SeedCellsCheckResult VerifyP6SeedCells(int min_k = 5, int max_k = 74);

// Finite check (c) of Section 6.3 (Appendix A.3) - P6 outgoing windows (Lemma
// A.4, Table A.2, Remark A.5; --mode=check_outgoing_windows).
struct QuietCornersCheckResult {
  int reachable_windows_regular_b = 0;
  int reachable_windows_regular_r = 0;
  int reachable_windows_regular = 0;
  int reachable_windows_junction_b = 0;
  int reachable_windows_junction_r = 0;
  int reachable_windows_junction = 0;
  int max_deviation_start_dist_regular = 0;
  int max_deviation_start_dist_junction = 0;
  bool incoming_side_has_no_deviation = false;
  bool lemma53_verified_on_all_windows = false;
  bool window_structure_matches_oracle = false;
  bool single_orbit_wall_leaves_one_wall = false;
  int single_wall_32_runs_leaving_one_wall = 0;
  int single_wall_mismatched_seed_3wall_runs = 0;
  int single_wall_runs_k70 = 0;
  int single_wall_runs_k100 = 0;
  int single_wall_runs_k1000 = 0;
  int single_wall_3wall_k70 = 0;
  int single_wall_3wall_k100 = 0;
  int single_wall_3wall_k1000 = 0;
  // Lemma A.4 for 24 <= k <= 400: Table A.2 at the NE, NW and SW corners, its
  // shifted form at the shell junction, and the index distances of the proof
  // (smallest distance below and above minus 8k, k the outgoing shell, for
  // NE, NW, SW and the junction; expected -5/-3/-1/-7 and -1/1/3/-3).
  bool table_a2_ok = false;
  bool table_a2_junction_ok = false;
  bool lemma_a4_distances_ok = false;
  int64_t lemma_a4_min_below[4] = {0, 0, 0, 0};
  int64_t lemma_a4_min_above[4] = {0, 0, 0, 0};
  std::string report;
};

QuietCornersCheckResult VerifyP6QuietCorners();

// Balance-cell passage test (the free-seed variant of the single orbit wall
// check of Remark A.5): an incoming Proposition 4.3 orbit wall of P6 crosses a
// regular corner (e = 0) or the shell junction (e = 3) on the strip
// d in [-35, 130] over 4 initial and num_shells - 4 evolved shells starting
// at shell k0. On every evolved shell the row on Z = [-15, 130] is evaluated
// under Lemma 5.3 (Lemma 5.4 for |lead| > 146) for every lead
// delta_0 in [-147, 147], with every cell, the seed cell included, decided by
// (5.1), so the seed colour follows Proposition 6.3 shell by shell and may
// change; every distinct row is kept and the states are deduplicated by their
// last 4 rows. There are 32 configurations, indexed by
//   config = ((e_idx * 2 + orient) * 4 + rel_class) * 2 + seed_idx,
// with e_idx 0 (regular corner) or 1 (junction), orient 0 (B|R: Black behind
// the wall) or 1 (R|B), rel_class 0..3 (the phase of the wall relative to the
// corner) and seed_idx 0 (initial seed Black) or 1 (Red).
struct CornerPassageOptions {
  int64_t k0 = 100;
  int num_shells = 52;
  // Keep only rows whose seed cell has the initial seed colour (the constant
  // seed runs of check_outgoing_windows); a state without such a row is dropped
  // and counted in states_without_successor.
  bool hold_seed = false;
  // A run stops (blowup) once a shell has more states than this.
  size_t max_states_limit = 400000;
};

struct CornerPassageResult {
  int config = 0;
  int e = 0;          // 0 = regular corner, 3 = shell junction
  int orient = 0;     // 0 = B|R, 1 = R|B
  int rel_class = 0;  // 0..3
  int init_seed = 1;  // 1 = Black, 2 = Red
  bool eq51_ok = true;
  int64_t eq51_failures = 0;
  bool blowup = false;
  size_t max_states = 0;
  size_t final_states = 0;
  int64_t states_without_successor = 0;
  // Largest number of walls outside the zone [-12, 12] (in [-35, -13] plus
  // [13, 115]) and of outgoing walls (in [13, 115]) of any evolved row.
  int max_walls_outside_zone = 0;
  int max_w_out = 0;
  // Number of outgoing walls of the last row -> number of final states.
  std::vector<std::pair<int, int64_t>> final_w_out;
};

CornerPassageResult RunCornerPassageFreeSeed(
    int config, const CornerPassageOptions& opts = CornerPassageOptions());

// One deterministic report line per configuration.
std::string FormatCornerPassageLine(const CornerPassageResult& r);

// Summary table of a list of configurations (deterministic order).
std::string FormatCornerPassageTable(
    const std::vector<CornerPassageResult>& results);

// Conjecture 7.2 (Outward Knight): every attack of K_out goes forward, i.e.
// for every index n and every offset of K_out in the heading frame of n the
// target index is > n, so Att+(m) is empty for every m and only the lower
// condition of Lemma 3.1 is needed. Checked on every index of the shells
// 0..max_k (shell-entry and corner cells included) for both heading
// conventions at the shell-entry cells (Right, and Up as in §S2) and for the
// origin under all six seeds (null, the four directional seeds, symmetrized).
struct KoutForwardCheckResult {
  int64_t max_k = 0;
  int64_t attacks_checked = 0;
  int64_t backward_attacks = 0;  // target index <= source index
  bool all_forward = false;
  // Smallest target - source over all attacks from shell 1, and smallest
  // (target - source) - 8 k over all attacks from shells k >= 2.
  int64_t min_gap_shell1 = 0;
  int64_t min_gap_minus_8k = 0;
  // Attacks whose target lies on the source's own shell (for k >= 2).
  int64_t same_shell_attacks = 0;
  std::string report;
};

KoutForwardCheckResult VerifyKoutAttacksForward(int64_t max_k);

// Theorem 6.1 variation-diminishing class search (Section 6.3) over all
// 20,826 sets P+.
struct Thm61SearchResult {
  int total_sets_tested = 0;
  int sets_satisfying_thm61_hypothesis = 0;
  int sets_passing_variation_test = 0;
  bool p6_passes = false;
  bool p6_core_passes = false;
  bool p6_mirror_passes = false;
  bool p2_passes = false;
  bool table7_row7_passes = false;
  bool table7_row7_hyp = false;  // row 7 satisfies the hypothesis H'
  bool table7_row8_hyp = false;  // row 8 (one outward offset) satisfies H'
  bool table7_row9_fails = false;
  bool table7_row10_fails = false;
  // Rows 6 (P+ = {(3,2),(4,-1)}) and 11 (P+ = {(2,2),(3,0),(4,3)}) have
  // a = 4, outside the enumerated universe; they are checked separately for
  // every mu coprime to 4 with |mu| <= 12.
  bool table7_row6_hyp = false;
  bool table7_row6_passes = false;
  bool table7_row11_hyp = false;
  bool table7_row11_passes = false;
  bool k_out_fails = false;
  std::string report;
};

Thm61SearchResult RunTheorem61ClassSearch();

}  // namespace red_black_spiral

#endif  // PROOF_FRONT_ANALYZER_LIB_H_  // NOLINT(build/header_guard)
