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

// Unit test of proof_front_analyzer_lib: the checks of Section 4, Section 5,
// Section 6.3 and Appendices A and B on shortened ranges.

#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "proof_front_analyzer_lib.h"  // NOLINT(build/include)

#define CHECK_COND(expr)                                                   \
  do {                                                                     \
    if (!(expr)) {                                                         \
      std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #expr \
                << "\n";                                                   \
      std::exit(1);                                                        \
    }                                                                      \
  } while (false)

namespace red_black_spiral {
namespace {

// Directory of the test binary (with a trailing '/'), set from argv[0].
std::string g_binary_dir;  // NOLINT(runtime/string)

// The certificate is looked up next to the test binary (make builds it in
// proofs_and_fronts/, beside the certificate) and relative to the working
// directory.
std::string FindCertFile() {
  const std::string candidates[] = {
      g_binary_dir + "kfwd_certificate.txt",
      "proofs_and_fronts/kfwd_certificate.txt",
      "kfwd_certificate.txt",
  };
  for (const std::string& cand : candidates) {
    std::ifstream in(cand);
    if (in.good()) return cand;
  }
  return "proofs_and_fronts/kfwd_certificate.txt";
}

void TestFrontSpeedAndProp43() {
  std::string rep;
  CHECK_COND(VerifyP6Proposition43(10, &rep));
  std::cout << "[PASS] TestFrontSpeedAndProp43\n";
}

void TestProblem74Suite() {
  std::string rep;
  CHECK_COND(RunFrontAndProblem74Suite(&rep));
  std::cout << "[PASS] TestProblem74Suite\n";
}

void TestKfwdCertificateAndTheorem55() {
  std::string cert_file = FindCertFile();
  KfwdCertificate cert_from_disk;
  std::string err;
  CHECK_COND(ReadKfwdCertificateFile(cert_file, &cert_from_disk, &err));
  CHECK_COND(cert_from_disk.initial_colors.size() == 3511);

  KfwdCertificate built = BuildKfwdCertificate();
  CHECK_COND(cert_from_disk.initial_colors == built.initial_colors);
  for (int e = 0; e < 4; ++e) {
    for (int r = 0; r < 3; ++r) {
      for (int i = 0; i < 60; ++i) {
        CHECK_COND(cert_from_disk.windows[e][r][i] == built.windows[e][r][i]);
      }
    }
  }

  KfwdVerificationResult res = VerifyKfwdTheorem55(cert_from_disk, 600);
  CHECK_COND(res.cert_matches_table5);
  CHECK_COND(res.step1_decision_rule_ok);
  CHECK_COND(res.step1_required_ok);
  CHECK_COND(res.step1_required_end == 101790);
  CHECK_COND(res.step2_corner_geometry_ok);
  // Step 3: the laws 3E_e(k) on 30..600 and the leaders from k = 67, the sharp
  // onset; they fail at k = 66, where 3E_3(66) = 69 - 66 = 3 > 0.
  CHECK_COND(res.step3_formulas_ok);
  CHECK_COND(res.step3_leaders_ok);
  CHECK_COND(res.step3_leaders_from == 67);
  CHECK_COND(res.step4_two_pass_ok);
  CHECK_COND(res.step5_interior_ok);
  CHECK_COND(res.margins_affine_and_match_table_a1);
  CHECK_COND(res.table_a1_laws_affine);
  CHECK_COND(res.margins_nonneg_from_160);
  CHECK_COND(res.se_ii_margin_at_159 == -1);
  CHECK_COND(res.se_ii_margin_at_162 == 0);
  CHECK_COND(res.cor56_counts_and_gaps_ok);
  // Corollary 5.6(a) and Theorem 5.5's side bounds on the shells 1..600: no
  // exception, and the largest end-distance of a non-side cell is 18 on every
  // shell k = 1 (mod 3), k >= 13, and on no other shell (16 and 17 for
  // k >= 30, k = 0 and 2 mod 3).
  CHECK_COND(res.cor56a_ok);
  CHECK_COND(res.cor56a_violations == 0);
  CHECK_COND(res.side_bounds_ok);
  CHECK_COND(res.bound18_ok);
  CHECK_COND(res.bound18_mismatches == 0);
  CHECK_COND(res.bound18_other_shells.empty());
  // The shells 13, 16, ..., 598 (196 shells) attain 18.
  CHECK_COND(res.bound18_shells == 196);
  CHECK_COND(res.side_max_end_dist_lo[0] == 16);
  CHECK_COND(res.side_max_end_dist_hi[0] == 16);
  CHECK_COND(res.side_max_end_dist_lo[1] == 18);
  CHECK_COND(res.side_max_end_dist_hi[1] == 18);
  CHECK_COND(res.side_max_end_dist_lo[2] == 17);
  CHECK_COND(res.side_max_end_dist_hi[2] == 17);
  CHECK_COND(res.side_max_start_dist_from30 == 4);
  CHECK_COND(res.cor56d_event_laws_ok);
  // Corollary 5.6(d) on the windows Z_e(k): the round events of shells k and
  // k + 3 agree, with affine gap laws, exactly from the SE (ii) margin crossing
  // k* = 165, 157, 158; at k* - 3 the leader's last and the trailer's first
  // round in Z_3(k) coincide, leaving one round fewer.
  CHECK_COND(res.cor56d_kstar[0] == 165);
  CHECK_COND(res.cor56d_kstar[1] == 157);
  CHECK_COND(res.cor56d_kstar[2] == 158);
  CHECK_COND(res.cor56d_rounds[0] == 220);
  CHECK_COND(res.cor56d_rounds[1] == 226);
  CHECK_COND(res.cor56d_rounds[2] == 225);
  CHECK_COND(res.cor56d_rounds_before_kstar[0] == 219);
  CHECK_COND(res.cor56d_rounds_before_kstar[1] == 225);
  CHECK_COND(res.cor56d_rounds_before_kstar[2] == 224);
  CHECK_COND(res.cor56d_distinct_laws[0] == 22);
  CHECK_COND(res.cor56d_distinct_laws[1] == 22);
  CHECK_COND(res.cor56d_distinct_laws[2] == 21);
  CHECK_COND(res.cor56d_top_law_c[0] == 9);
  CHECK_COND(res.cor56d_top_law_c[1] == 8);
  CHECK_COND(res.cor56d_top_law_c[2] == 10);
  // Two event rounds meet last at k* - 3 (= the zero of the SE (ii) margin).
  CHECK_COND(std::abs(res.cor56d_largest_crossing[0] - 162.0) < 1e-9);
  CHECK_COND(std::abs(res.cor56d_largest_crossing[1] - 154.0) < 1e-9);
  CHECK_COND(std::abs(res.cor56d_largest_crossing[2] - 155.0) < 1e-9);
  // Joint event lists J(k) (Z_3(k - 1), ..., Z_0(k + 1)): stable from
  // k* = 165, 166, 158, the last meetings being those of the leader's last and
  // the trailer's first round in Z_3(k) (k = 0 mod 3) or Z_3(k - 1), where
  // the SE (ii) margin vanishes; the largest gap of the rounds whose trailing
  // placement lies in shell k is attained with the leader in Z_2(k).
  CHECK_COND(res.cor56d_joint_ok);
  CHECK_COND(res.cor56d_joint_kstar[0] == 165);
  CHECK_COND(res.cor56d_joint_kstar[1] == 166);
  CHECK_COND(res.cor56d_joint_kstar[2] == 158);
  CHECK_COND(res.cor56d_joint_rounds[0] == 336);
  CHECK_COND(res.cor56d_joint_rounds[1] == 341);
  CHECK_COND(res.cor56d_joint_rounds[2] == 334);
  CHECK_COND(std::abs(res.cor56d_joint_largest_crossing[0] - 162.0) < 1e-9);
  CHECK_COND(std::abs(res.cor56d_joint_largest_crossing[1] - 163.0) < 1e-9);
  CHECK_COND(std::abs(res.cor56d_joint_largest_crossing[2] - 155.0) < 1e-9);
  CHECK_COND(res.cor56d_joint_top_law_c[0] == 9);
  CHECK_COND(res.cor56d_joint_top_law_c[1] == 8);
  CHECK_COND(res.cor56d_joint_top_law_c[2] == 10);
  CHECK_COND(res.cor56d_joint_top_zone[0] == 6);
  CHECK_COND(res.cor56d_joint_top_zone[1] == 6);
  CHECK_COND(res.cor56d_joint_top_zone[2] == 6);

  // Also verify that ReadKfwdCertificateFile rejects missing files and
  // duplicate WINDOW e r entries (replacing another window so win_count == 12):
  KfwdCertificate bad_cert;
  CHECK_COND(!ReadKfwdCertificateFile("/tmp/nonexistent_kfwd_cert_74f56a06.txt",
                                      &bad_cert, &err));
  const char* tmp_dir = std::getenv("TEST_TMPDIR");
  std::string tmpl = (tmp_dir ? std::string(tmp_dir) : std::string("/tmp")) +
                     "/dup_kfwd_cert_XXXXXX";
  std::vector<char> tmpl_buf(tmpl.begin(), tmpl.end());
  tmpl_buf.push_back('\0');
  int fd = mkstemp(tmpl_buf.data());
  CHECK_COND(fd != -1);
  close(fd);
  std::string dup_path(tmpl_buf.data());
  {
    std::ifstream in(cert_file);
    std::ofstream out(dup_path);
    std::string line;
    while (std::getline(in, line)) {
      if (line.rfind("WINDOW 3 2 ", 0) == 0) {
        line = "WINDOW 0 0 " + line.substr(11);
      }
      out << line << "\n";
    }
  }
  err.clear();
  CHECK_COND(!ReadKfwdCertificateFile(dup_path, &bad_cert, &err));
  CHECK_COND(err.find("Duplicate WINDOW") != std::string::npos);
  // Characters other than B, R and G are rejected, in a WINDOW word and in
  // the INITIAL_3511 block.
  for (int where = 0; where < 2; ++where) {
    {
      std::ifstream in(cert_file);
      std::ofstream out(dup_path);
      std::string line;
      bool in_initial = false;
      bool changed = false;
      while (std::getline(in, line)) {
        if (line == "INITIAL_3511") {
          in_initial = true;
        } else if (!changed && where == 0 &&
                   line.rfind("WINDOW 1 2 ", 0) == 0) {
          line[11 + 20] = 'X';
          changed = true;
        } else if (!changed && where == 1 && in_initial && !line.empty() &&
                   line[0] != '#') {
          line[5] = 'b';
          changed = true;
        }
        out << line << "\n";
      }
      CHECK_COND(changed);
    }
    err.clear();
    CHECK_COND(!ReadKfwdCertificateFile(dup_path, &bad_cert, &err));
    CHECK_COND(err.find("Invalid character") != std::string::npos);
  }
  std::remove(dup_path.c_str());
  std::cout << "[PASS] TestKfwdCertificateAndTheorem55 (loaded from "
            << cert_file << ")\n";
}

void TestKinCorollary52() {
  std::vector<KinSeedPeriodicity> res;
  std::string rep;
  CHECK_COND(VerifyKinCorollary52(600, &res, &rep));
  CHECK_COND(res.size() == 6);
  // Every seed: the induction hypotheses of Theorem 5.1 at every edge
  // interior of the shells 13..600, k2 = 27, and the state Xi(k) of the proof
  // of Corollary 5.2 returns to Xi(27) first at 27 + T, with exact period T on
  // 27..600 from k = 16, and the pointers adjacent at the last cell of every
  // edge interior of the shells 13..600.
  for (int i = 0; i < 6; ++i) {
    const int t = (i < 2) ? 31 : 217;
    CHECK_COND(res[i].thm51_checked_max_k == 600);
    CHECK_COND(res[i].xi_k2 == 27);
    CHECK_COND(res[i].xi_return_t == t);
    CHECK_COND(res[i].xi_a2_period == t);
    CHECK_COND(res[i].xi_a2_onset_k == 16);
    CHECK_COND(res[i].xi_pointers_adjacent);
  }
  // Null seed and (0,1): gray period 31, 64 gray/period, gamma = 32/31
  CHECK_COND(res[0].thm51_onset_k0 == 13);
  CHECK_COND(res[0].thm51_interiors_target_free);
  CHECK_COND(res[0].thm51_inductive_hyp_holds);
  CHECK_COND(res[0].max_diag_dist_non_alternating == 5);
  CHECK_COND(res[0].gray_period == 31);
  CHECK_COND(res[0].gray_per_period == 64);
  CHECK_COND((res[0].gamma == Rational{32, 31}));
  CHECK_COND(res[0].window_period_mod_swap == 31);
  CHECK_COND(res[0].window_period_exact == 31);
  CHECK_COND(res[0].xi_period_mod_swap == 31);
  CHECK_COND(res[0].xi_period_exact == 31);
  CHECK_COND(res[0].xi_onset_k <= 25);
  CHECK_COND(res[1].thm51_onset_k0 == 13);
  CHECK_COND(res[1].thm51_interiors_target_free);
  CHECK_COND(res[1].thm51_inductive_hyp_holds);
  CHECK_COND(res[1].max_diag_dist_non_alternating == 5);
  CHECK_COND(res[1].gray_period == 31);
  CHECK_COND(res[1].gray_per_period == 64);
  CHECK_COND(res[1].window_period_mod_swap == 31);
  CHECK_COND(res[1].window_period_exact == 31);
  CHECK_COND(res[1].xi_period_mod_swap == 31);
  CHECK_COND(res[1].xi_period_exact == 31);
  CHECK_COND(res[1].xi_onset_k <= 25);
  // Other 3 directional seeds and symmetrized seed: period 217, 432 gray/period
  for (int i = 2; i < 6; ++i) {
    CHECK_COND(res[i].thm51_onset_k0 == 13);
    CHECK_COND(res[i].thm51_interiors_target_free);
    CHECK_COND(res[i].thm51_inductive_hyp_holds);
    CHECK_COND(res[i].max_diag_dist_non_alternating == 5);
    CHECK_COND(res[i].gray_period == 217);
    CHECK_COND(res[i].gray_per_period == 432);
    CHECK_COND((res[i].gamma == Rational{216, 217}));
    CHECK_COND(res[i].window_period_mod_swap == 217);
    CHECK_COND(res[i].window_period_exact == 217);
    CHECK_COND(res[i].window_onset_k <= 22);
    CHECK_COND(res[i].xi_period_mod_swap == 217);
    CHECK_COND(res[i].xi_period_exact == 217);
    CHECK_COND(res[i].xi_onset_k <= 25);
  }
  std::cout << "[PASS] TestKinCorollary52\n";
}

void TestInwardCorollary52() {
  // The sharpness example of Section 5.1: P = {(-1, 0), (-1, -1), (-2, 0),
  // (-2, 3)}, d = 3, symmetrized seed. Theorem 5.1 holds from k0 <= 32, so
  // k2 = 9d + 9 = 36, Xi(36) = Xi(37), and the Black cells (k, -k + 7..9) on
  // every shell 10..100 lie in Xi(k); hence they are Black for every k >= 10.
  InwardCor52Options sharp;
  sharp.max_k = 100;
  InwardCor52Result r = VerifyInwardCorollary52(sharp);
  CHECK_COND(r.d == 3);
  CHECK_COND(r.all_inward);
  CHECK_COND(r.interiors_target_free);
  CHECK_COND(r.first_overtake_k > 0);
  CHECK_COND(r.k0 >= 16 && r.k0 <= 32);
  CHECK_COND(r.max_gap_from_k0 <= 16);
  CHECK_COND(r.max_non_alt_dist_from_k0 <= 23);
  // The Black pair (k, -k + 8), (k, -k + 9) does not alternate.
  CHECK_COND(r.max_non_alt_dist_from_k0 >= 8);
  CHECK_COND(r.pointers_adjacent);
  CHECK_COND(r.k2 == 36);
  CHECK_COND(r.xi_return_t == 1);
  CHECK_COND(r.xi_period == 1);
  CHECK_COND(r.black_cells_in_xi);
  CHECK_COND(r.black_cells_ok);
  CHECK_COND(r.certified);
  // The general code reproduces the K_in result of VerifyKinCorollary52 under
  // the null seed: k2 = 27, Xi(27) = Xi(58), period 31 from k = 16.
  InwardCor52Options kin;
  kin.offsets = "-1:2,-1:-2,-2:1,-2:-1";
  kin.origin_seed = 4;
  kin.max_k = 150;
  kin.black_east_cells.clear();
  r = VerifyInwardCorollary52(kin);
  CHECK_COND(r.d == 2);
  CHECK_COND(r.k0 >= 12 && r.k0 <= 13);
  CHECK_COND(r.max_gap_from_k0 <= 12);
  CHECK_COND(r.max_non_alt_dist_from_k0 == 5);
  CHECK_COND(r.k2 == 27);
  CHECK_COND(r.xi_return_t == 31);
  CHECK_COND(r.xi_period == 31);
  CHECK_COND(r.xi_onset_k == 16);
  CHECK_COND(r.certified);
  // A seed with period 217 and k2 + T <= max_k < k2 + 2T: the first return
  // T = 217 is certified and reported as the exact period.
  kin.origin_seed = 0;
  kin.max_k = 300;
  r = VerifyInwardCorollary52(kin);
  CHECK_COND(r.k2 == 27);
  CHECK_COND(r.xi_return_t == 217);
  CHECK_COND(r.certified);
  CHECK_COND(r.xi_period == 217);
  CHECK_COND(r.xi_onset_k == 16);
  // The cells are certified only if a full period from max(k2, black_from_k)
  // was simulated (T = 1 here).
  InwardCor52Options late = sharp;
  late.black_from_k = 100;
  CHECK_COND(VerifyInwardCorollary52(late).certified);
  late.black_from_k = 101;
  CHECK_COND(!VerifyInwardCorollary52(late).certified);
  // A pattern with an outward offset is rejected.
  InwardCor52Options outward;
  outward.offsets = "1:2,-1:-2";
  outward.max_k = 60;
  CHECK_COND(!VerifyInwardCorollary52(outward).certified);
  std::cout << "[PASS] TestInwardCorollary52\n";
}

void TestSection63Checks() {
  OrbitWallsCheckResult ow = VerifyP6OrbitWalls();
  CHECK_COND(ow.configs_2_walls == 136);
  CHECK_COND(ow.configs_3_walls == 3330);
  CHECK_COND(ow.configs_4_walls == 18365);
  CHECK_COND(ow.rows_with_gt4_undecided == 0);
  CHECK_COND(ow.branches_cut_at_60 == 0);
  CHECK_COND(ow.no_row_exceeds_orbit_count);
  CHECK_COND(ow.spacing_ge_2_never_interacts);
  CHECK_COND(ow.variation_never_increases_without_undecided);
  CHECK_COND(ow.pointer_order_dependent_configs == 1007);

  SeedCellsCheckResult sc = VerifyP6SeedCells(20, 45);
  CHECK_COND(sc.exact_four_seed_cells_per_shell);
  CHECK_COND(sc.offsets_match_3_2k2_4k2_6k2);
  CHECK_COND(sc.geometry_independent_beyond_k20);

  QuietCornersCheckResult qc = VerifyP6QuietCorners();
  CHECK_COND(qc.reachable_windows_regular_b == 8);
  CHECK_COND(qc.reachable_windows_regular_r == 8);
  CHECK_COND(qc.reachable_windows_regular == 16);
  CHECK_COND(qc.reachable_windows_junction_b == 8);
  CHECK_COND(qc.reachable_windows_junction_r == 8);
  CHECK_COND(qc.reachable_windows_junction == 16);
  CHECK_COND(qc.max_deviation_start_dist_regular == 9);
  CHECK_COND(qc.max_deviation_start_dist_junction == 10);
  CHECK_COND(qc.incoming_side_has_no_deviation);
  CHECK_COND(qc.window_structure_matches_oracle);
  CHECK_COND(qc.lemma53_verified_on_all_windows);
  CHECK_COND(qc.single_orbit_wall_leaves_one_wall);
  CHECK_COND(qc.single_wall_32_runs_leaving_one_wall == 32);
  CHECK_COND(qc.single_wall_mismatched_seed_3wall_runs == 8);
  CHECK_COND(qc.single_wall_runs_k70 == 32);
  CHECK_COND(qc.single_wall_runs_k100 == 32);
  CHECK_COND(qc.single_wall_runs_k1000 == 32);
  CHECK_COND(qc.single_wall_3wall_k70 == 8);
  CHECK_COND(qc.single_wall_3wall_k100 == 8);
  CHECK_COND(qc.single_wall_3wall_k1000 == 8);
  // Lemma A.4: Table A.2, its junction form, and the index distances
  // 8k - 5 / 8k - 3 / 8k - 1 / 8k - 7 below and 8k - 1 / 8k + 1 / 8k + 3 /
  // 8k - 3 above (NE / NW / SW / junction) for 24 <= k <= 400.
  CHECK_COND(qc.table_a2_ok);
  CHECK_COND(qc.table_a2_junction_ok);
  CHECK_COND(qc.lemma_a4_distances_ok);
  CHECK_COND(qc.lemma_a4_min_below[0] == -5);
  CHECK_COND(qc.lemma_a4_min_below[1] == -3);
  CHECK_COND(qc.lemma_a4_min_below[2] == -1);
  CHECK_COND(qc.lemma_a4_min_below[3] == -7);
  CHECK_COND(qc.lemma_a4_min_above[0] == -1);
  CHECK_COND(qc.lemma_a4_min_above[1] == 1);
  CHECK_COND(qc.lemma_a4_min_above[2] == 3);
  CHECK_COND(qc.lemma_a4_min_above[3] == -3);

  Thm61SearchResult t61 = RunTheorem61ClassSearch();
  CHECK_COND(t61.total_sets_tested == 20826);
  CHECK_COND(t61.sets_satisfying_thm61_hypothesis == 94);
  CHECK_COND(t61.sets_passing_variation_test == 190);
  CHECK_COND(t61.p6_passes);
  CHECK_COND(t61.p6_core_passes);
  CHECK_COND(t61.p6_mirror_passes);
  CHECK_COND(t61.p2_passes);
  CHECK_COND(t61.table7_row7_passes);
  CHECK_COND(t61.table7_row7_hyp);
  CHECK_COND(t61.table7_row8_hyp);
  CHECK_COND(t61.table7_row9_fails);
  CHECK_COND(t61.table7_row10_fails);
  // Rows 6 and 11 (a = 4) neither satisfy H' nor pass the one-step test for
  // any mu coprime to 4 with |mu| <= 12.
  CHECK_COND(!t61.table7_row6_hyp);
  CHECK_COND(!t61.table7_row6_passes);
  CHECK_COND(!t61.table7_row11_hyp);
  CHECK_COND(!t61.table7_row11_passes);
  CHECK_COND(t61.k_out_fails);
  std::cout << "[PASS] TestSection63Checks\n";
}

void TestKoutAttacksForward() {
  KoutForwardCheckResult r = VerifyKoutAttacksForward(200);
  CHECK_COND(r.all_forward);
  CHECK_COND(r.backward_attacks == 0);
  CHECK_COND(r.attacks_checked > 0);
  CHECK_COND(r.min_gap_shell1 > 0);
  std::cout << "[PASS] TestKoutAttacksForward\n";
}

void TestCornerPassages() {
  // With the seed colour held constant, every configuration ends with exactly
  // one outgoing wall (the 32/32 runs of check_outgoing_windows).
  CornerPassageOptions hold;
  hold.hold_seed = true;
  for (int config : {0, 9, 22, 31}) {
    CornerPassageResult r = RunCornerPassageFreeSeed(config, hold);
    CHECK_COND(r.eq51_ok);
    CHECK_COND(!r.blowup);
    CHECK_COND(r.states_without_successor == 0);
    CHECK_COND(r.final_states > 0);
    CHECK_COND(r.final_w_out.size() == 1);
    CHECK_COND(r.final_w_out[0].first == 1);
  }
  // Free seed on a short strip (6 evolved shells): (5.1) holds and the
  // configuration index decodes as documented.
  CornerPassageOptions small;
  small.num_shells = 10;
  CornerPassageResult r = RunCornerPassageFreeSeed(21, small);
  CHECK_COND(r.e == 3);
  CHECK_COND(r.orient == 0);
  CHECK_COND(r.rel_class == 2);
  CHECK_COND(r.init_seed == 2);
  CHECK_COND(r.eq51_ok);
  CHECK_COND(!r.blowup);
  CHECK_COND(r.final_states > 0);
  std::cout << "[PASS] TestCornerPassages\n";
}

}  // namespace
}  // namespace red_black_spiral

int main(int argc, char** argv) {
  if (argc > 0) {
    const std::string argv0 = argv[0];
    const size_t slash = argv0.find_last_of('/');
    if (slash != std::string::npos) {
      red_black_spiral::g_binary_dir = argv0.substr(0, slash + 1);
    }
  }
  std::cerr << "Running TestFrontSpeedAndProp43..." << std::endl;
  red_black_spiral::TestFrontSpeedAndProp43();
  std::cerr << "Running TestProblem74Suite..." << std::endl;
  red_black_spiral::TestProblem74Suite();
  std::cerr << "Running TestKfwdCertificateAndTheorem55..." << std::endl;
  red_black_spiral::TestKfwdCertificateAndTheorem55();
  std::cerr << "Running TestKinCorollary52..." << std::endl;
  red_black_spiral::TestKinCorollary52();
  std::cerr << "Running TestInwardCorollary52..." << std::endl;
  red_black_spiral::TestInwardCorollary52();
  std::cerr << "Running TestSection63Checks..." << std::endl;
  red_black_spiral::TestSection63Checks();
  std::cerr << "Running TestKoutAttacksForward..." << std::endl;
  red_black_spiral::TestKoutAttacksForward();
  std::cerr << "Running TestCornerPassages..." << std::endl;
  red_black_spiral::TestCornerPassages();
  std::cout << "All proof_front_analyzer tests passed!\n";
  return 0;
}
