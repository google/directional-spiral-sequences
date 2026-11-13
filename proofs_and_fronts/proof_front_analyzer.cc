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

// Command-line driver for the computer-assisted proof checks (Section 5,
// Section 6.3, Appendix A) and the front computations (Section 4, Appendix B)
// of "Directional Red and Black Pieces on the Square Spiral".

#include <chrono>  // NOLINT(build/c++11)
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "proof_front_analyzer_lib.h"  // NOLINT(build/include)

namespace {

using ::red_black_spiral::BuildKfwdCertificate;
using ::red_black_spiral::ComputeFrontSpeed;
using ::red_black_spiral::CornerPassageOptions;
using ::red_black_spiral::CornerPassageResult;
using ::red_black_spiral::FormatCornerPassageLine;
using ::red_black_spiral::FormatCornerPassageTable;
using ::red_black_spiral::FrontSolverResult;
using ::red_black_spiral::FrontSpeedInfo;
using ::red_black_spiral::InwardCor52Options;
using ::red_black_spiral::InwardCor52Result;
using ::red_black_spiral::KfwdCertificate;
using ::red_black_spiral::KfwdVerificationResult;
using ::red_black_spiral::KinSeedPeriodicity;
using ::red_black_spiral::KoutForwardCheckResult;
using ::red_black_spiral::MonotoneRowResult;
using ::red_black_spiral::Offset;
using ::red_black_spiral::OffsetOrder;
using ::red_black_spiral::OrbitWallsCheckResult;
using ::red_black_spiral::ParseOffsetList;
using ::red_black_spiral::QuietCornersCheckResult;
using ::red_black_spiral::Rational;
using ::red_black_spiral::ReadKfwdCertificateFile;
using ::red_black_spiral::RunCornerPassageFreeSeed;
using ::red_black_spiral::RunExactFrontSolver;
using ::red_black_spiral::RunFrontAndProblem74Suite;
using ::red_black_spiral::RunMonotoneRowDynamics;
using ::red_black_spiral::RunTheorem61ClassSearch;
using ::red_black_spiral::SeedCellsCheckResult;
using ::red_black_spiral::Thm61SearchResult;
using ::red_black_spiral::VerifyInwardCorollary52;
using ::red_black_spiral::VerifyKfwdTheorem55;
using ::red_black_spiral::VerifyKinCorollary52;
using ::red_black_spiral::VerifyKoutAttacksForward;
using ::red_black_spiral::VerifyP6OrbitWalls;
using ::red_black_spiral::VerifyP6QuietCorners;
using ::red_black_spiral::VerifyP6SeedCells;
using ::red_black_spiral::WriteKfwdCertificateFile;

void PrintUsage(const char* prog) {
  std::cout
      << "Usage: " << prog << " [options]\n\n"
      << "Modes (--mode=...):\n"
      << "  all                  Run all checks and suites below except "
         "write_kfwd_cert,\n"
         "                       check_corner_passages_free_seed, "
         "check_kout_forward,\n"
         "                       front_solver and monotone_speed (default)\n"
      << "  verify_kfwd          Verify Theorem 5.5, Table A.1, and Corollary "
         "5.6 for K_fwd (Appendix A.2)\n"
      << "  write_kfwd_cert      Write K_fwd Theorem 5.5 certificate to "
         "--cert_path (Appendix A.2)\n"
      << "  verify_kin           Verify Corollary 5.2 periodicity for K_in "
         "across all 6 seeds (Section 5.1, §S8)\n"
      << "  verify_cor52         Check the induction hypotheses of Theorem 5.1 "
         "and Corollary 5.2\n"
         "                       (Xi(k2) = Xi(k2 + T)) for a purely inward "
         "--offsets under\n"
         "                       --origin_seed (Appendix A.2, §S8); default: "
         "the sharpness\n"
         "                       example of Section 5.1, P = "
         "-1:0,-1:-1,-2:0,-2:3 (d = 3) with the\n"
         "                       symmetrized seed, which also checks the Black "
         "cells (k, -k + 7),\n"
         "                       (k, -k + 8), (k, -k + 9) on every shell "
         "k >= 10 (not run by 'all')\n"
      << "  check_orbit_walls    Run the P6 multi-wall orbit check of "
         "Appendix A.3(a) and Lemma A.3\n"
      << "  check_balance_cells  Run the P6 balance-cell check of Proposition "
         "6.3 and Appendix A.3(b)\n"
         "                       (check_seed_cells is an alias)\n"
      << "  check_outgoing_windows\n"
         "                       Run the P6 outgoing-window checks of Lemma "
         "A.4 "
         "(Table A.2)\n"
         "                       and Remark A.5 (check_quiet_corners is an "
         "alias)\n"
      << "  search_thm61         Run the search of Section 6.3 over all 20,826 "
         "sets for the hypothesis of Theorem 6.1\n"
      << "  check_corner_passages_free_seed\n"
         "                       Balance-cell passage test: a single orbit "
         "wall crosses a\n"
         "                       corner with the balance cell decided by (5.1) "
         "on every shell\n"
         "                       (all leads, its colour free to change), over "
         "the 32\n"
         "                       configurations of Remark A.5 (--config, "
         "--k0)\n"
      << "  check_kout_forward   Check that every K_out attack goes forward, "
         "so Att+(m) is\n"
         "                       empty (Conjecture 7.2; --max_k, default "
         "2000)\n"
      << "  front_solver         Run exact front solver on --offsets (Table 3, "
         "Table B.2)\n"
      << "  monotone_speed       Compute Theorem 4.1 monotone speed s(P) on "
         "--offsets\n"
         "                       (uses the outward offsets, right >= 1, and "
         "lists the others)\n"
      << "  problem74_tests      Run Problem 7.4, Table 3, and Section 4 "
         "verification suite (Table B.1, Table B.2, Corollary 4.2(c))\n\n"
      << "Options:\n"
      << "  --offsets=LIST       Outward or full offsets as right:fwd pairs "
         "(e.g. 2:4,1:3,1:2,-4:-1)\n"
      << "  --branch_undecided   Branch on undecided cells in front_solver "
         "(default: true)\n"
      << "  --cert_path=PATH     Path to read/write kfwd_certificate.txt "
         "(default: kfwd_certificate.txt next to the binary, else\n"
         "                       proofs_and_fronts/kfwd_certificate.txt or "
         "kfwd_certificate.txt\n"
         "                       in the working directory)\n"
      << "  --max_k=INT          Maximum shell k for verification (default: "
         "6000 for K_fwd, 1000 for K_in, 2000 for check_kout_forward,\n"
         "                       200 for verify_cor52)\n"
      << "  --origin_seed=INT    Seed of verify_cor52: 0 (Right), 1 (Up), 2 "
         "(Left), 3 (Down),\n"
         "                       4 (null) or 5 (symmetrized, default)\n"
      << "  --config=SPEC        Configurations of "
         "check_corner_passages_free_seed:\n"
         "                       'all' (default) or a comma list of indices "
         "and ranges\n"
         "                       in 0..31 (e.g. 0,5,8-15); config = ((e_idx * "
         "2 + orient)\n"
         "                       * 4 + rel_class) * 2 + seed_idx with e_idx 0 "
         "regular\n"
         "                       corner / 1 junction, orient 0 B|R / 1 R|B, "
         "seed_idx 0 B / 1 R\n"
         "                       (initial colour of the balance cell)\n"
      << "  --k0=INT             First shell of the passage strip (default: "
         "100; >= 70)\n"
      << "  --hold_balance       check_corner_passages_free_seed with the "
         "balance-cell colour held\n"
         "                       constant (the 32 constant-colour runs of "
         "Remark A.5;\n"
         "                       --hold_seed is an alias)\n\n"
      << "Flags that take a value accept both --flag=VALUE and --flag VALUE.\n";
}

// Flags that take a value; "--flag VALUE" is rewritten as "--flag=VALUE".
const std::set<std::string>& ValueFlags() {
  static const std::set<std::string>* const kFlags = new std::set<std::string>{
      "--mode",   "--offsets", "--cert_path",  "--max_k",
      "--config", "--k0",      "--origin_seed"};
  return *kFlags;
}

// Reads a whole file; returns false if it cannot be opened.
bool ReadWholeFile(const std::string& path, std::string* out) {
  std::ifstream in(path, std::ios::binary);
  if (!in.good()) return false;
  std::ostringstream ss;
  ss << in.rdbuf();
  *out = ss.str();
  return true;
}

// The certificate is looked up first next to the binary itself (the make
// build puts the binary in proofs_and_fronts/, beside the certificate), so
// that the default works from any working directory, and then relative to the
// working directory (the repository root or proofs_and_fronts/). If a later
// candidate exists with different contents, a warning names both files on
// stderr.
std::string ResolveDefaultCertPath(const std::string& explicit_path,
                                   const std::string& argv0) {
  if (!explicit_path.empty()) return explicit_path;
  std::vector<std::string> candidates;
  const size_t slash = argv0.find_last_of('/');
  if (slash != std::string::npos) {
    candidates.push_back(argv0.substr(0, slash + 1) + "kfwd_certificate.txt");
  }
  candidates.push_back("proofs_and_fronts/kfwd_certificate.txt");
  candidates.push_back("kfwd_certificate.txt");
  std::string chosen;
  std::string chosen_data;
  for (const std::string& cand : candidates) {
    std::string data;
    if (!ReadWholeFile(cand, &data)) continue;
    if (chosen.empty()) {
      chosen = cand;
      chosen_data = data;
    } else if (data != chosen_data) {
      std::cerr << "Warning: using the certificate " << chosen
                << ", which differs from " << cand
                << " (pass --cert_path to choose)\n";
    }
  }
  return chosen.empty() ? "proofs_and_fronts/kfwd_certificate.txt" : chosen;
}

// Parses --config: "all" or a comma list of indices and ranges a-b in
// 0..31. Returns false on a malformed list.
bool ParseConfigSpec(const std::string& spec, std::vector<int>* configs) {
  configs->clear();
  std::set<int> chosen;
  if (spec == "all") {
    for (int c = 0; c < 32; ++c) chosen.insert(c);
  } else {
    size_t pos = 0;
    while (pos <= spec.size()) {
      size_t comma = spec.find(',', pos);
      if (comma == std::string::npos) comma = spec.size();
      const std::string item = spec.substr(pos, comma - pos);
      const size_t dash = item.find('-');
      int lo = 0, hi = 0;
      try {
        size_t used = 0;
        if (dash == std::string::npos) {
          lo = hi = std::stoi(item, &used);
          if (used != item.size()) return false;
        } else {
          const std::string a = item.substr(0, dash);
          const std::string b = item.substr(dash + 1);
          lo = std::stoi(a, &used);
          if (used != a.size()) return false;
          hi = std::stoi(b, &used);
          if (used != b.size()) return false;
        }
      } catch (...) {
        return false;
      }
      if (lo < 0 || hi > 31 || lo > hi) return false;
      for (int c = lo; c <= hi; ++c) chosen.insert(c);
      pos = comma + 1;
    }
  }
  configs->assign(chosen.begin(), chosen.end());
  return !configs->empty();
}

}  // namespace

int main(int argc, char* argv[]) {
  std::string mode = "all";
  std::string offsets_str = "2:4,1:3,1:2,-4:-1";
  bool branch_undecided = true;
  bool validate_only = false;
  std::string cert_path;
  int64_t max_k = 0;
  std::string config_spec = "all";
  int64_t k0 = 100;
  bool hold_balance = false;
  bool offsets_given = false;
  int origin_seed = 5;

  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (ValueFlags().count(arg) > 0 && i + 1 < argc) {
      arg += "=" + std::string(argv[++i]);
    }
    if (arg == "--help" || arg == "-h") {
      PrintUsage(argv[0]);
      return 0;
    } else if (arg.rfind("--mode=", 0) == 0) {
      mode = arg.substr(7);
    } else if (arg.rfind("--offsets=", 0) == 0) {
      offsets_str = arg.substr(10);
      offsets_given = true;
    } else if (arg == "--branch_undecided") {
      branch_undecided = true;
    } else if (arg == "--no_branch_undecided") {
      branch_undecided = false;
    } else if (arg.rfind("--cert_path=", 0) == 0) {
      cert_path = arg.substr(12);
    } else if (arg.rfind("--max_k=", 0) == 0) {
      try {
        size_t used = 0;
        max_k = std::stoll(arg.substr(8), &used);
        if (used != arg.size() - 8 || max_k < 1) {
          throw std::invalid_argument("max_k");
        }
      } catch (...) {
        std::cerr << "Invalid --max_k argument: " << arg
                  << " (expected a positive integer)\n";
        return 2;
      }
    } else if (arg.rfind("--config=", 0) == 0) {
      config_spec = arg.substr(9);
    } else if (arg.rfind("--k0=", 0) == 0) {
      try {
        size_t used = 0;
        k0 = std::stoll(arg.substr(5), &used);
        if (used != arg.size() - 5) throw std::invalid_argument("k0");
      } catch (...) {
        std::cerr << "Invalid --k0 argument: " << arg << "\n";
        return 2;
      }
    } else if (arg.rfind("--origin_seed=", 0) == 0) {
      try {
        size_t used = 0;
        origin_seed = std::stoi(arg.substr(14), &used);
        if (used != arg.size() - 14 || origin_seed < 0 || origin_seed > 5) {
          throw std::invalid_argument("origin_seed");
        }
      } catch (...) {
        std::cerr << "Invalid --origin_seed argument: " << arg
                  << " (expected 0..5)\n";
        return 2;
      }
    } else if (arg == "--hold_balance" || arg == "--hold_balance=1" ||
               arg == "--hold_seed" || arg == "--hold_seed=1") {
      hold_balance = true;
    } else if (arg == "--hold_balance=0" || arg == "--hold_seed=0") {
      hold_balance = false;
    } else if (arg == "--validate_only" || arg == "--validate_only=1") {
      validate_only = true;
    } else if (arg == "--validate_only=0") {
      validate_only = false;
    } else {
      std::cerr << "Unknown argument: " << arg << "\n";
      PrintUsage(argv[0]);
      return 2;
    }
  }

  const std::set<std::string> valid_modes = {
      "all",
      "verify_kfwd",
      "write_kfwd_cert",
      "verify_kin",
      "verify_cor52",
      "check_orbit_walls",
      "check_balance_cells",
      "check_outgoing_windows",
      "search_thm61",
      "check_corner_passages_free_seed",
      "check_kout_forward",
      "front_solver",
      "monotone_speed",
      "problem74_tests",
  };
  // Names of earlier releases.
  if (mode == "check_quiet_corners") mode = "check_outgoing_windows";
  if (mode == "check_seed_cells") mode = "check_balance_cells";
  if (valid_modes.find(mode) == valid_modes.end()) {
    std::cerr << "Error: unknown --mode=\"" << mode << "\"\n";
    PrintUsage(argv[0]);
    return 2;
  }
  std::vector<int> configs;
  if (!ParseConfigSpec(config_spec, &configs)) {
    std::cerr << "Error: invalid --config=\"" << config_spec
              << "\" (expected 'all' or indices / ranges in 0..31)\n";
    return 2;
  }
  if (k0 < 70) {
    std::cerr << "Error: --k0 must be at least 70 (the strip lies on the two "
                 "sides of the corner only for k >= 70)\n";
    return 2;
  }
  {
    std::string offsets_error;
    const std::vector<Offset> parsed =
        ParseOffsetList(offsets_str, OffsetOrder::kRightFwd, &offsets_error);
    if (parsed.empty()) {
      std::cerr << "Error: invalid --offsets=\"" << offsets_str << "\": "
                << (offsets_error.empty() ? "no offsets" : offsets_error)
                << "\n";
      return 2;
    }
  }
  if (validate_only) {
    return 0;
  }

  if (mode == "check_corner_passages_free_seed") {
    CornerPassageOptions opts;
    opts.k0 = k0;
    opts.hold_seed = hold_balance;
    std::cout << "Balance-cell passage test (Remark A.5): k0=" << k0 << ", "
              << opts.num_shells - 4 << " evolved shells, leads "
              << "delta_0 in [-147, 147] on every shell, balance cell "
              << (hold_balance ? "held at its initial colour"
                               : "decided by (5.1) (free to change)")
              << ", states deduplicated by their last 4 rows\n";
    std::vector<CornerPassageResult> results;
    for (int c : configs) {
      const auto t0 = std::chrono::steady_clock::now();
      CornerPassageResult r = RunCornerPassageFreeSeed(c, opts);
      const double secs =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
              .count();
      std::cout << FormatCornerPassageLine(r) << std::flush;
      std::cerr << "config " << c << " took " << secs << " s\n";
      results.push_back(std::move(r));
    }
    std::cout << "\n" << FormatCornerPassageTable(results);
    bool ok = true;
    for (const CornerPassageResult& r : results) {
      if (!r.eq51_ok || r.blowup) ok = false;
    }
    std::cout << "Overall status: " << (ok ? "PASS" : "FAIL") << "\n";
    return ok ? 0 : 1;
  }

  bool overall_ok = true;

  if (mode == "write_kfwd_cert") {
    std::string out_path = cert_path.empty()
                               ? "proofs_and_fronts/kfwd_certificate.txt"
                               : cert_path;
    KfwdCertificate cert = BuildKfwdCertificate();
    if (!WriteKfwdCertificateFile(cert, out_path)) {
      std::cerr << "Failed to write certificate to " << out_path << "\n";
      return 1;
    }
    std::cout << "Wrote K_fwd certificate to " << out_path << "\n";
    return 0;
  }

  if (mode == "check_kout_forward") {
    KoutForwardCheckResult r =
        VerifyKoutAttacksForward((max_k > 0) ? max_k : 2000);
    std::cout << r.report
              << "Overall status: " << (r.all_forward ? "PASS" : "FAIL")
              << "\n";
    return r.all_forward ? 0 : 1;
  }

  if (mode == "front_solver") {
    std::vector<Offset> offsets =
        ParseOffsetList(offsets_str, OffsetOrder::kRightFwd);
    FrontSpeedInfo sp = ComputeFrontSpeed(offsets);
    FrontSolverResult ex = RunExactFrontSolver(offsets, branch_undecided, 256);
    std::cout << "Piece offsets = " << offsets_str << "\n"
              << "  Monotone speed s(P) = " << sp.speed_zero_of_h.ToString()
              << " (pair: (" << sp.active_max_v.right << ","
              << sp.active_max_v.fwd << "), (" << sp.active_min_w.right << ","
              << sp.active_min_w.fwd << "))\n"
              << "  Exact front solver: attractors=" << ex.attractors.size()
              << ", branches_explored=" << ex.branches_explored << "\n";
    for (size_t i = 0; i < ex.attractors.size(); ++i) {
      const auto& att = ex.attractors[i];
      Rational cyc_sp = Rational::Make(att.shift_p, att.period_q);
      std::cout << "    Attractor " << i << ": period q=" << att.period_q
                << ", shift p=" << att.shift_p
                << ", speed=" << cyc_sp.ToString() << "\n";
    }
    return ex.attractors.empty() ? 1 : 0;
  }

  if (mode == "monotone_speed") {
    std::vector<Offset> offsets =
        ParseOffsetList(offsets_str, OffsetOrder::kRightFwd);
    FrontSpeedInfo sp = ComputeFrontSpeed(offsets);
    MonotoneRowResult sim = RunMonotoneRowDynamics(offsets);
    Rational sim_sp = Rational::Make(sim.shift_p, sim.period_q);
    // Theorem 4.1 uses only the outward part P+ (right >= 1); name the
    // tangential (right = 0) and inward (right < 0) offsets that it ignores.
    std::string used, ignored;
    for (const Offset& off : offsets) {
      const std::string pair =
          std::to_string(off.right) + ":" + std::to_string(off.fwd);
      if (off.right >= 1) {
        used += (used.empty() ? "" : ",") + pair;
      } else {
        ignored += (ignored.empty() ? "" : ", ") + pair +
                   (off.right == 0 ? " tangential" : " inward");
      }
    }
    std::cout << "Piece P = " << offsets_str << "\n"
              << "  Outward offsets used (P+): "
              << (used.empty() ? "none" : used) << "\n";
    if (!ignored.empty()) {
      std::cout << "  Ignored (not outward): " << ignored << "\n";
    }
    std::cout << "  Theorem 4.1 monotone speed s(P) = "
              << sp.speed_zero_of_h.ToString() << " ("
              << sp.speed_zero_of_h.ToDouble() << ")\n"
              << "  All four formulas agree: "
              << (sp.all_four_agree ? "yes" : "no") << "\n"
              << "  Witness pair: (" << sp.active_max_v.right << ","
              << sp.active_max_v.fwd << "), (" << sp.active_min_w.right << ","
              << sp.active_min_w.fwd << ")\n"
              << "  Monotone row simulation: period q=" << sim.period_q
              << ", shift p=" << sim.shift_p << ", speed=" << sim_sp.ToString()
              << ", mean_width=" << sim.mean_width.ToString() << "\n";
    return sp.all_four_agree ? 0 : 1;
  }

  if (mode == "all" || mode == "verify_kfwd") {
    int64_t k_lim = (max_k > 0) ? max_k : 6000;
    std::string resolved_cert = ResolveDefaultCertPath(cert_path, argv[0]);
    KfwdCertificate cert;
    std::string err;
    if (!ReadKfwdCertificateFile(resolved_cert, &cert, &err)) {
      std::cerr << "Failed to read certificate from " << resolved_cert << ": "
                << err << "\n";
      return 1;
    }
    KfwdVerificationResult r = VerifyKfwdTheorem55(cert, k_lim);
    std::cout << "============================================================="
                 "=======\n"
              << "Loaded certificate file: " << resolved_cert << " ("
              << cert.initial_colors.size()
              << " initial colours and 12 window words of 60 letters, only B, "
                 "R and G)\n"
              << r.report;
    if (!r.cert_matches_table5 || !r.step1_required_ok ||
        !r.step1_decision_rule_ok || !r.step2_corner_geometry_ok ||
        !r.step3_formulas_ok || !r.step3_leaders_ok || !r.step4_two_pass_ok ||
        !r.step5_interior_ok || !r.margins_affine_and_match_table_a1 ||
        !r.table_a1_laws_affine || !r.margins_nonneg_from_160 ||
        !r.cor56_counts_and_gaps_ok || !r.cor56a_ok || !r.side_bounds_ok ||
        !r.bound18_ok || !r.cor56d_event_laws_ok || !r.cor56d_joint_ok) {
      overall_ok = false;
    }
  }

  if (mode == "all" || mode == "verify_kin") {
    int64_t k_lim = (max_k > 0) ? max_k : 1000;
    std::vector<KinSeedPeriodicity> kin_res;
    std::string rep;
    bool ok = VerifyKinCorollary52(k_lim, &kin_res, &rep);
    std::cout << "============================================================="
                 "=======\n"
              << "Corollary 5.2 Periodicity of K_in (Section 5.1, §S8; max_k="
              << k_lim << "):\n"
              << rep
              << "  Floor of k0: 13 = 4d + 5 (edge interiors of at least "
                 "4d + 6 = 14 cells); --mode=verify_cor52 uses max(4d + 4, "
                 "overtaking shell + 1) (the remark in Section 5.1), which "
                 "gives k0 = 12 under each of the six seeds and the same "
                 "k2 = 27.\n";
    if (!ok) overall_ok = false;
  }

  if (mode == "verify_cor52") {
    InwardCor52Options opts;
    if (max_k > 0) opts.max_k = max_k;
    opts.origin_seed = origin_seed;
    if (offsets_given) {
      // The Black cells (k, -k + 7..9) belong to the sharpness example only.
      const auto as_set = [](const std::vector<Offset>& v) {
        std::set<std::pair<int, int>> s;
        for (const Offset& o : v) s.insert(std::make_pair(o.right, o.fwd));
        return s;
      };
      if (as_set(ParseOffsetList(offsets_str, OffsetOrder::kRightFwd)) !=
          as_set(ParseOffsetList(opts.offsets, OffsetOrder::kRightFwd))) {
        opts.black_east_cells.clear();
      }
      opts.offsets = offsets_str;
    }
    if (origin_seed != 5) opts.black_east_cells.clear();
    InwardCor52Result r = VerifyInwardCorollary52(opts);
    std::cout << "============================================================="
                 "=======\n"
              << "Theorem 5.1 and Corollary 5.2 for a purely inward P "
                 "(Section 5.1, Appendix A.2, §S8; max_k="
              << opts.max_k << "):\n"
              << r.report;
    if (!r.certified) overall_ok = false;
  }

  if (mode == "all" || mode == "check_orbit_walls") {
    OrbitWallsCheckResult r = VerifyP6OrbitWalls();
    std::cout << "============================================================="
                 "=======\n"
              << r.report;
    if (r.configs_2_walls != 136 || r.configs_3_walls != 3330 ||
        r.configs_4_walls != 18365 || r.rows_with_gt4_undecided != 0 ||
        r.branches_cut_at_60 != 0 || !r.no_row_exceeds_orbit_count ||
        !r.spacing_ge_2_never_interacts ||
        !r.variation_never_increases_without_undecided ||
        r.pointer_order_dependent_configs != 1007) {
      overall_ok = false;
    }
  }

  if (mode == "all" || mode == "check_balance_cells") {
    SeedCellsCheckResult r = VerifyP6SeedCells(5, 74);
    std::cout << "============================================================="
                 "=======\n"
              << r.report;
    if (!r.exact_four_seed_cells_per_shell || !r.offsets_match_3_2k2_4k2_6k2 ||
        !r.geometry_independent_beyond_k20) {
      overall_ok = false;
    }
  }

  if (mode == "all" || mode == "check_outgoing_windows") {
    QuietCornersCheckResult r = VerifyP6QuietCorners();
    std::cout << "============================================================="
                 "=======\n"
              << r.report;
    if (r.reachable_windows_regular != 16 ||
        r.reachable_windows_regular_b != 8 ||
        r.reachable_windows_regular_r != 8 ||
        r.reachable_windows_junction != 16 ||
        r.reachable_windows_junction_b != 8 ||
        r.reachable_windows_junction_r != 8 ||
        r.max_deviation_start_dist_regular > 9 ||
        r.max_deviation_start_dist_junction > 10 ||
        !r.incoming_side_has_no_deviation ||
        !r.window_structure_matches_oracle ||
        !r.lemma53_verified_on_all_windows ||
        !r.single_orbit_wall_leaves_one_wall || !r.table_a2_ok ||
        !r.table_a2_junction_ok || !r.lemma_a4_distances_ok ||
        r.single_wall_32_runs_leaving_one_wall != 32 ||
        r.single_wall_mismatched_seed_3wall_runs != 8 ||
        r.single_wall_runs_k70 != 32 || r.single_wall_runs_k100 != 32 ||
        r.single_wall_runs_k1000 != 32 || r.single_wall_3wall_k70 != 8 ||
        r.single_wall_3wall_k100 != 8 || r.single_wall_3wall_k1000 != 8) {
      overall_ok = false;
    }
  }

  if (mode == "all" || mode == "search_thm61") {
    Thm61SearchResult r = RunTheorem61ClassSearch();
    std::cout << "============================================================="
                 "=======\n"
              << r.report;
    if (r.total_sets_tested != 20826 ||
        r.sets_satisfying_thm61_hypothesis != 94 ||
        r.sets_passing_variation_test != 190 || !r.p6_passes || !r.p2_passes ||
        !r.table7_row7_passes || !r.table7_row7_hyp || !r.table7_row8_hyp ||
        !r.table7_row9_fails || !r.table7_row10_fails || !r.k_out_fails ||
        r.table7_row6_hyp || r.table7_row6_passes || r.table7_row11_hyp ||
        r.table7_row11_passes) {
      overall_ok = false;
    }
  }

  if (mode == "all" || mode == "problem74_tests") {
    // The suite prints Table B.1 and checks Proposition 4.3 for |j| <= 60.
    std::string suite_rep;
    bool suite_ok = RunFrontAndProblem74Suite(&suite_rep);
    std::cout << "============================================================="
                 "=======\n"
              << suite_rep;
    if (!suite_ok) overall_ok = false;
  }

  std::cout << "==============================================================="
               "=====\n"
            << "Overall status: " << (overall_ok ? "PASS" : "FAIL") << "\n";
  return overall_ok ? 0 : 1;
}
