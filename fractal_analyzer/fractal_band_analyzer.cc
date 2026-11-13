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

// Dedicated CLI tool for rendering and analyzing large-scale band growth,
// fractal dimension, slips, wall tracking, locality, crystals, scale
// invariance, and surveys of directional Red & Black spiral games up to
// 2,000,001 x 2,000,001 (max_k = 1,000,000).
//
// Example usage:
//   ./fractal_band_analyzer --max_k=1000000 --preset=fractal_spiral
//   ./fractal_band_analyzer --max_k=4000 --preset=fractal_spiral
//   --track_slips=1 --track_walls=1
//   ./fractal_band_analyzer --mode=verify_simulators
//   ./fractal_band_analyzer --mode=check_locality
//   ./fractal_band_analyzer --mode=check_crystals

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "fractal_band_analyzer_lib.h"  // NOLINT(build/include)

namespace {

// P6 of the paper, {(2,4), (1,3), (1,2), (-4,-1)} in (Δright, Δfwd) order: the
// pattern whose domain walls form the discrete log-spiral fractal.
constexpr char kDefaultOffsets[] = "2:4,1:3,1:2,-4:-1";

// Exit status for unknown flags and malformed or out-of-range values.
constexpr int kUsageErrorExitCode = 2;

struct CliOptions {
  std::string mode = "stream";
  int64_t max_k = 12500;
  bool max_k_given = false;
  std::string preset = "fractal_spiral";
  bool preset_given = false;
  std::string offsets = kDefaultOffsets;
  bool offsets_given = false;
  std::string offset_order = "right:fwd";
  int origin_seed = 4;
  bool entry_heading_up = false;
  // Shells whose statistics are reported in addition to the default sampling.
  std::vector<int64_t> sample_shells;
  std::string out_shells_csv;
  std::string out_annuli_csv;
  std::string crop_box;
  std::string out_crop_ppm;
  // Measurement flags (slips, walls, scans, surveys, fits, P4 arcs):
  bool track_slips = false;
  std::string out_slips_csv;
  bool track_walls = false;
  std::string out_walls_csv;
  std::string out_episodes_csv;
  std::string out_wall_events_csv;
  std::string out_corners_csv;
  // Checkpointing of long streaming runs:
  std::string checkpoint_path;
  int64_t checkpoint_every_shells = 0;
  double checkpoint_every_seconds = 0.0;
  bool resume = false;
  int64_t checkpoint_stop_after_shell = 0;
  double progress_every_seconds = 0.0;
  bool fit_exponents = false;
  // Extra D / run-exponent fit windows lo:hi (--extra_fit_windows).
  std::vector<std::pair<int64_t, int64_t>> extra_fit_windows;
  bool analyze_p4_arcs = false;
  bool scan_scale_invariance = false;
  int64_t scan_r_min = 60;
  int64_t scan_r_max = 300;
  double scan_lambda_min = 1.30;
  double scan_lambda_max = 4.00;
  double scan_lambda_step = 0.02;
  double scan_lambda0 = 0.0;
  // Lambda grid of the per-annulus preimage scan of P6 (§S1).
  double band_scan_lambda_min = 2.30;
  double band_scan_lambda_max = 2.80;
  double band_scan_lambda_step = 0.005;
  // Scoring of the scale scans: "margin" (default) or "generator".
  std::string scale_scoring = "margin";
  bool check_diag_continuity = false;
  std::string survey_type = "spiral";
  int seed_start = 101;
  bool seed_start_given = false;
  int seed_end = 116;
  bool seed_end_given = false;
  int count_per_seed = 80;
  bool count_per_seed_given = false;
  std::string survey_lambda_grid = "uniform";
  // Upper bound on the run exponent in the staged survey's persistence test
  // (not positive or infinite: no bound).
  double survey_persistence_max_run_exp = 1.0;
  // Worker threads of the surveys (0 = one per hardware thread).
  int threads = 0;
  // Number of terms of --mode=initial_terms.
  int num_terms = 16;
  // Palette of --out_crop_ppm: "default" or "cvd".
  std::string palette = "default";
  std::string out_survey_txt;
  bool validate_only = false;
};

void PrintHelp(const char* prog_name) {
  std::printf(
      "Usage: %s [options]\n\n"
      "Options:\n"
      "  --mode=<name>           Mode: 'stream' (default), "
      "'verify_simulators'\n"
      "                          (Tables S1/S3), 'check_locality' (Table 2), "
      "'check_crystals'\n"
      "                          (Tables 4/S4), 'survey' (§5.4, §6.2, §S3), "
      "or\n"
      "                          'initial_terms' (Table S7, §S10: b_t, r_t "
      "and the first\n"
      "                          gray indices of K_in, K_out, K_fwd, K_bwd "
      "and P6 under\n"
      "                          the null seed, and of the knight K under "
      "A(0) = K).\n"
      "  --max_k=<int>           Maximum shell radius k to simulate (default: "
      "12500;\n"
      "                          board side is 2*max_k + 1; max_k=1000000 is "
      "4*10^12 cells).\n"
      "  --preset=<name>         Preset piece: 'fractal_spiral' (P6 = "
      "{(2,4),(1,3),(1,2),(-4,-1)}),\n"
      "                          'knight_fwd' (forward knight "
      "{(-1,2),(1,2),(-2,1),(2,1)}),\n"
      "                          or 'custom' to use --offsets (default: "
      "fractal_spiral;\n"
      "                          giving --offsets alone implies 'custom').\n"
      "  --offsets=<list>        Comma-separated a:b offsets of a custom "
      "piece\n"
      "                          (default: '%s').\n"
      "  --offset_order=<order>  How to read each a:b offset: 'right:fwd' for\n"
      "                          (Δright, Δfwd) as in the paper (default), or\n"
      "                          'fwd:right' for (Δfwd, Δright) as in earlier\n"
      "                          releases.\n"
      "  --origin_seed=<int>     Origin seed at n=0: 4 for Null Seed "
      "A(0)=empty,\n"
      "                          0=Right, 1=Up, 2=Left, 3=Down, or 5 for "
      "Symmetrized\n"
      "                          Seed A(0)=U_u R_u(P) (default: 4).\n"
      "  --entry_heading_up=<0|1> Use heading Up at shell-entry cells (§S2).\n"
      "  --sample_shells=<list>  Comma-separated shells k whose per-shell "
      "statistics\n"
      "                          are reported in addition to the default "
      "sampling.\n"
      "  --out_shells_csv=<path> Optional path to write per-shell band "
      "statistics CSV.\n"
      "  --out_annuli_csv=<path> Optional path to write dyadic annuli "
      "statistics CSV.\n"
      "  --crop_box=<box>        Optional sub-region x_min,x_max,y_min,y_max "
      "to render.\n"
      "  --out_crop_ppm=<path>   Output PPM filepath when --crop_box is set.\n"
      "  --palette=<p>           Colours of --out_crop_ppm: 'default' or "
      "'cvd'\n"
      "                          (colour-vision-deficiency safe: Black "
      "#000000,\n"
      "                          Red vermilion #D55E00, Gray #EBEBEB).\n"
      "  --track_slips=<0|1>     Enable both slip definitions (§3.2).\n"
      "  --out_slips_csv=<path>  Write per-shell slip statistics CSV.\n"
      "  --track_walls=<0|1>     Enable wall tracker and episode detector "
      "(§6.4).\n"
      "  --out_walls_csv=<path>  Write per-shell wall tracker CSV.\n"
      "  --out_episodes_csv=<p>  Write slip episodes CSV.\n"
      "  --out_wall_events_csv=<p> Write every raw wall birth/death event "
      "(§6.4).\n"
      "  --out_corners_csv=<p>   Write per-shell, per-corner passages and "
      "emergences,\n"
      "                          per-shell dN_runs and all-wall entries/exits "
      "(§6.4).\n"
      "                          The columns of every CSV are documented in\n"
      "                          fractal_analyzer/OUTPUTS.md.\n"
      "  --checkpoint_path=<p>   Write checkpoints of the streaming state to "
      "<p>\n"
      "                          (atomically; the previous one is kept as "
      "<p>.prev).\n"
      "  --checkpoint_every_shells=<n>  Checkpoint after every n shells.\n"
      "  --checkpoint_every_seconds=<s> Checkpoint every s seconds of wall "
      "time.\n"
      "  --resume=<0|1>          Continue from --checkpoint_path (or its .prev "
      "copy);\n"
      "                          all other flags must be the same as in the "
      "original run.\n"
      "  --checkpoint_stop_after_shell=<k> Testing aid: checkpoint once shell "
      "k is\n"
      "                          complete, then exit with status 3 without "
      "output.\n"
      "  --progress_every_seconds=<s> Print progress and an ETA to stderr "
      "every "
      "s seconds.\n"
      "  --fit_exponents=<0|1>   Compute Table 6/7 & Fig 12 exponent fits "
      "(§6.1, §S4).\n"
      "  --analyze_p4_arcs=<0|1> Run P4 two-arc boundary merge & slip analysis "
      "(§S9).\n"
      "  --scan_scale_invariance=<0|1> Run image/preimage scale-invariance "
      "scan (§5.4, §S1).\n"
      "  --scan_r_min=<int>      Inner window min radius for scale-invariance "
      "scan (default: 60).\n"
      "  --scan_r_max=<int>      Inner window max radius for scale-invariance "
      "scan (default: 300;\n"
      "                          negative -R means floor(R / lambda), e.g. "
      "-3000 for Table 7).\n"
      "  --scan_lambda_min=<num> Minimum dilation factor lambda for scan "
      "(default: 1.30).\n"
      "  --scan_lambda_max=<num> Maximum dilation factor lambda for scan "
      "(default: 4.00).\n"
      "  --scan_lambda_step=<n>  Step size for lambda grid (default: 0.02; "
      "-1 for the legacy two-step grid).\n"
      "  --band_scan_lambda_min=<x>, --band_scan_lambda_max=<x>,\n"
      "  --band_scan_lambda_step=<x> Lambda grid of the per-annulus preimage "
      "scan of P6\n"
      "                          (default 2.30, 2.80, 0.005; optima at an "
      "end are flagged).\n"
      "  --scan_lambda0=<num>    Extra theoretical lambda_0 point to include "
      "in scan (default: 0).\n"
      "  --extra_fit_windows=<lo:hi,...> Also print the D fit (complete "
      "annuli with\n"
      "                          lo <= r <= hi) and the run exponent (sampled "
      "shells\n"
      "                          in [lo, hi]) for each window.\n"
      "  --scale_scoring=<s>     Scoring of the scale scans: 'margin' "
      "(default; the\n"
      "                          better quarter turn must beat the other by "
      "5 points)\n"
      "                          or 'generator' (adds the scoring by the "
      "smallest-lambda\n"
      "                          high-agreement map and its orbit lambda^2, "
      "lambda^3,\n"
      "                          lambda^4 to the scan and spiral-survey "
      "reports).\n"
      "  --check_diag_continuity=<0|1> Compute diagonal continuity (§S1; used "
      "in"
      " §S3).\n"
      "  --survey_type=<type>    Survey type when --mode=survey: 'spiral', "
      "'dim', or 'staged'.\n"
      "  --seed_start=<int>      First RNG seed for --mode=survey (default: "
      "101 for spiral, 201 for dim).\n"
      "  --seed_end=<int>        Last RNG seed for --mode=survey (default: "
      "116 for spiral, 216 for dim).\n"
      "  --count_per_seed=<int>  Patterns per seed for --mode=survey (default: "
      "80 for spiral/dim).\n"
      "  --survey_lambda_grid=<g> Lambda grid of the spiral survey's "
      "quarter-turn scan:\n"
      "                          'uniform' (default; step 0.01 on [1.25, 12]), "
      "'offset'\n"
      "                          (step 0.01 on [1.255, 12]: no integer, no "
      "lambda_0) or 'legacy'\n"
      "                          (0.02 on [1.25, 4), 0.05 on [4, 12], plus "
      "lambda_0).\n"
      "  --survey_persistence_max_run_exp=<x> Staged survey: the persistence "
      "test at\n"
      "                          k = 10^5 requires a run exponent below x "
      "(default: 1;\n"
      "                          <= 0 or 'inf' for no upper bound). The "
      "report gives\n"
      "                          the counts with and without the bound.\n"
      "  --threads=<n>           Worker threads of --mode=survey (default: 0 = "
      "one per\n"
      "                          hardware thread).\n"
      "  --num_terms=<n>         Terms t = 0..n-1 of --mode=initial_terms "
      "(default: 16).\n"
      "  --out_survey_txt=<path> Also write the --mode=survey report to "
      "<path>.\n"
      "  --validate_only=<0|1>   Validate CLI flags/inputs and exit 0 without "
      "running simulation.\n"
      "  --help                  Show this help message.\n\n"
      "Unknown flags and malformed or out-of-range values are errors (exit "
      "status %d).\n",
      prog_name, kDefaultOffsets, kUsageErrorExitCode);
}

[[noreturn]] void UsageError(const std::string& message) {
  std::fprintf(stderr, "Error: %s\nRun with --help for the list of options.\n",
               message.c_str());
  std::exit(kUsageErrorExitCode);
}

std::vector<std::string> SplitString(const std::string& str, char delimiter) {
  std::vector<std::string> tokens;
  std::stringstream ss(str);
  std::string item;
  while (std::getline(ss, item, delimiter)) {
    tokens.push_back(item);
  }
  return tokens;
}

bool ParseInt64(const std::string& str, int64_t& out) {
  if (str.empty()) return false;
  std::istringstream iss(str);
  int64_t val = 0;
  if (!(iss >> val) || !iss.eof()) return false;
  out = val;
  return true;
}

bool ParseInt(const std::string& str, int& out) {
  int64_t val = 0;
  if (!ParseInt64(str, val)) return false;
  if (val < INT32_MIN || val > INT32_MAX) return false;
  out = static_cast<int>(val);
  return true;
}

bool ParseDouble(const std::string& str, double& out) {
  if (str.empty()) return false;
  std::istringstream iss(str);
  double val = 0.0;
  if (!(iss >> val) || !iss.eof() || !std::isfinite(val)) return false;
  out = val;
  return true;
}

bool ParseBoolFlag(const std::string& str, bool& out) {
  if (str == "1" || str == "true" || str == "yes") {
    out = true;
    return true;
  }
  if (str == "0" || str == "false" || str == "no") {
    out = false;
    return true;
  }
  return false;
}

std::vector<int64_t> ParseSampleShells(const std::string& raw) {
  std::vector<int64_t> shells;
  for (const std::string& token : SplitString(raw, ',')) {
    int64_t k = 0;
    if (!ParseInt64(token, k) || k < 1) {
      UsageError(
          "--sample_shells must be a comma-separated list of positive "
          "integers, got '" +
          token + "' in '" + raw + "'");
    }
    shells.push_back(k);
  }
  if (shells.empty()) UsageError("--sample_shells is empty");
  return shells;
}

CliOptions ParseCommandLine(int argc, char** argv) {
  CliOptions opts;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--help" || arg == "-h") {
      PrintHelp(argv[0]);
      std::exit(0);
    }
    if (arg.compare(0, 2, "--") != 0) {
      UsageError("unexpected argument '" + arg + "'");
    }
    std::string key = arg;
    std::string val;
    bool has_val = false;
    const size_t eq_pos = arg.find('=');
    if (eq_pos != std::string::npos) {
      key = arg.substr(0, eq_pos);
      val = arg.substr(eq_pos + 1);
      has_val = true;
    } else if (i + 1 < argc && argv[i + 1][0] != '-') {
      val = argv[++i];
      has_val = true;
    }
    if (!has_val) {
      UsageError("flag '" + key + "' requires a value, written as " + key +
                 "=<value>");
    }

    if (key == "--mode") {
      opts.mode = val;
    } else if (key == "--max_k") {
      if (!ParseInt64(val, opts.max_k) || opts.max_k < 1) {
        UsageError("--max_k must be a positive integer, got '" + val + "'");
      }
      opts.max_k_given = true;
    } else if (key == "--preset") {
      if (val != "fractal_spiral" && val != "knight_fwd" && val != "custom") {
        UsageError("unknown --preset '" + val +
                   "'; expected 'fractal_spiral', 'knight_fwd' or 'custom'");
      }
      opts.preset = val;
      opts.preset_given = true;
    } else if (key == "--offsets") {
      opts.offsets = val;
      opts.offsets_given = true;
    } else if (key == "--offset_order") {
      if (val != "right:fwd" && val != "fwd:right") {
        UsageError("unknown --offset_order '" + val +
                   "'; expected 'right:fwd' or 'fwd:right'");
      }
      opts.offset_order = val;
    } else if (key == "--origin_seed") {
      if (!ParseInt(val, opts.origin_seed) || opts.origin_seed < 0 ||
          opts.origin_seed > 5) {
        UsageError(
            "--origin_seed must be 0 (Right), 1 (Up), 2 (Left), 3 (Down), "
            "4 (Null Seed), or 5 (Symmetrized Seed), got '" +
            val + "'");
      }
    } else if (key == "--entry_heading_up") {
      if (!ParseBoolFlag(val, opts.entry_heading_up)) {
        UsageError("--entry_heading_up must be 0 or 1, got '" + val + "'");
      }
    } else if (key == "--sample_shells") {
      opts.sample_shells = ParseSampleShells(val);
    } else if (key == "--out_shells_csv") {
      opts.out_shells_csv = val;
    } else if (key == "--out_annuli_csv") {
      opts.out_annuli_csv = val;
    } else if (key == "--crop_box") {
      opts.crop_box = val;
    } else if (key == "--out_crop_ppm") {
      opts.out_crop_ppm = val;
    } else if (key == "--palette") {
      if (val != "default" && val != "cvd") {
        UsageError("unknown --palette '" + val +
                   "'; expected 'default' or 'cvd'");
      }
      opts.palette = val;
    } else if (key == "--track_slips") {
      if (!ParseBoolFlag(val, opts.track_slips)) {
        UsageError("--track_slips must be 0 or 1, got '" + val + "'");
      }
    } else if (key == "--out_slips_csv") {
      opts.out_slips_csv = val;
      opts.track_slips = true;
    } else if (key == "--track_walls") {
      if (!ParseBoolFlag(val, opts.track_walls)) {
        UsageError("--track_walls must be 0 or 1, got '" + val + "'");
      }
    } else if (key == "--out_walls_csv") {
      opts.out_walls_csv = val;
      opts.track_walls = true;
    } else if (key == "--out_episodes_csv") {
      opts.out_episodes_csv = val;
      opts.track_walls = true;
    } else if (key == "--out_wall_events_csv") {
      opts.out_wall_events_csv = val;
      opts.track_walls = true;
    } else if (key == "--out_corners_csv") {
      opts.out_corners_csv = val;
      opts.track_walls = true;
    } else if (key == "--checkpoint_path") {
      if (val.empty()) UsageError("--checkpoint_path must not be empty");
      opts.checkpoint_path = val;
    } else if (key == "--checkpoint_every_shells") {
      if (!ParseInt64(val, opts.checkpoint_every_shells) ||
          opts.checkpoint_every_shells < 0) {
        UsageError(
            "--checkpoint_every_shells must be a non-negative integer, "
            "got '" +
            val + "'");
      }
    } else if (key == "--checkpoint_every_seconds") {
      if (!ParseDouble(val, opts.checkpoint_every_seconds) ||
          opts.checkpoint_every_seconds < 0.0) {
        UsageError("--checkpoint_every_seconds must be >= 0, got '" + val +
                   "'");
      }
    } else if (key == "--resume") {
      if (!ParseBoolFlag(val, opts.resume)) {
        UsageError("--resume must be 0 or 1, got '" + val + "'");
      }
    } else if (key == "--checkpoint_stop_after_shell") {
      if (!ParseInt64(val, opts.checkpoint_stop_after_shell) ||
          opts.checkpoint_stop_after_shell < 0) {
        UsageError(
            "--checkpoint_stop_after_shell must be a non-negative "
            "integer, got '" +
            val + "'");
      }
    } else if (key == "--progress_every_seconds") {
      if (!ParseDouble(val, opts.progress_every_seconds) ||
          opts.progress_every_seconds < 0.0) {
        UsageError("--progress_every_seconds must be >= 0, got '" + val + "'");
      }
    } else if (key == "--fit_exponents") {
      if (!ParseBoolFlag(val, opts.fit_exponents)) {
        UsageError("--fit_exponents must be 0 or 1, got '" + val + "'");
      }
    } else if (key == "--analyze_p4_arcs") {
      if (!ParseBoolFlag(val, opts.analyze_p4_arcs)) {
        UsageError("--analyze_p4_arcs must be 0 or 1, got '" + val + "'");
      }
    } else if (key == "--scan_scale_invariance") {
      if (!ParseBoolFlag(val, opts.scan_scale_invariance)) {
        UsageError("--scan_scale_invariance must be 0 or 1, got '" + val + "'");
      }
    } else if (key == "--scan_r_min") {
      if (!ParseInt64(val, opts.scan_r_min) || opts.scan_r_min < 1) {
        UsageError("--scan_r_min must be a positive integer, got '" + val +
                   "'");
      }
    } else if (key == "--scan_r_max") {
      if (!ParseInt64(val, opts.scan_r_max) || opts.scan_r_max == 0) {
        UsageError("--scan_r_max must be a non-zero integer, got '" + val +
                   "'");
      }
    } else if (key == "--scan_lambda_min") {
      if (!ParseDouble(val, opts.scan_lambda_min) ||
          opts.scan_lambda_min <= 1.0) {
        UsageError("--scan_lambda_min must be > 1.0, got '" + val + "'");
      }
    } else if (key == "--scan_lambda_max") {
      if (!ParseDouble(val, opts.scan_lambda_max) ||
          opts.scan_lambda_max <= 1.0) {
        UsageError("--scan_lambda_max must be > 1.0, got '" + val + "'");
      }
    } else if (key == "--scan_lambda_step") {
      if (!ParseDouble(val, opts.scan_lambda_step) ||
          opts.scan_lambda_step == 0.0) {
        UsageError("--scan_lambda_step must be non-zero, got '" + val + "'");
      }
    } else if (key == "--band_scan_lambda_min" ||
               key == "--band_scan_lambda_max" ||
               key == "--band_scan_lambda_step") {
      double v = 0.0;
      if (!ParseDouble(val, v) || !(v > 0.0)) {
        UsageError(key + " must be a positive number, got '" + val + "'");
      }
      (key == "--band_scan_lambda_min"   ? opts.band_scan_lambda_min
       : key == "--band_scan_lambda_max" ? opts.band_scan_lambda_max
                                         : opts.band_scan_lambda_step) = v;
    } else if (key == "--scan_lambda0") {
      if (!ParseDouble(val, opts.scan_lambda0) || opts.scan_lambda0 < 0.0) {
        UsageError("--scan_lambda0 must be >= 0, got '" + val + "'");
      }
    } else if (key == "--check_diag_continuity") {
      if (!ParseBoolFlag(val, opts.check_diag_continuity)) {
        UsageError("--check_diag_continuity must be 0 or 1, got '" + val + "'");
      }
    } else if (key == "--survey_type") {
      if (val != "spiral" && val != "dim" && val != "staged") {
        UsageError("unknown --survey_type '" + val +
                   "'; expected 'spiral', 'dim', or 'staged'");
      }
      opts.survey_type = val;
    } else if (key == "--seed_start") {
      if (!ParseInt(val, opts.seed_start)) {
        UsageError("--seed_start must be an integer, got '" + val + "'");
      }
      opts.seed_start_given = true;
    } else if (key == "--seed_end") {
      if (!ParseInt(val, opts.seed_end)) {
        UsageError("--seed_end must be an integer, got '" + val + "'");
      }
      opts.seed_end_given = true;
    } else if (key == "--count_per_seed") {
      if (!ParseInt(val, opts.count_per_seed)) {
        UsageError("--count_per_seed must be an integer, got '" + val + "'");
      }
      opts.count_per_seed_given = true;
    } else if (key == "--extra_fit_windows") {
      opts.extra_fit_windows.clear();
      std::stringstream ss(val);
      std::string item;
      while (std::getline(ss, item, ',')) {
        const size_t colon = item.find(':');
        int64_t lo = 0, hi = 0;
        if (colon == std::string::npos ||
            !ParseInt64(item.substr(0, colon), lo) ||
            !ParseInt64(item.substr(colon + 1), hi) || lo < 1 || hi <= lo) {
          UsageError(
              "--extra_fit_windows needs lo:hi pairs with 1 <= lo < "
              "hi, got '" +
              val + "'");
        }
        opts.extra_fit_windows.push_back({lo, hi});
      }
      if (opts.extra_fit_windows.empty()) {
        UsageError("--extra_fit_windows is empty");
      }
    } else if (key == "--scale_scoring") {
      if (val != "margin" && val != "generator") {
        UsageError("unknown --scale_scoring '" + val +
                   "'; expected 'margin' or 'generator'");
      }
      opts.scale_scoring = val;
    } else if (key == "--survey_lambda_grid") {
      if (val != "uniform" && val != "offset" && val != "legacy") {
        UsageError("unknown --survey_lambda_grid '" + val +
                   "'; expected 'uniform', 'offset' or 'legacy'");
      }
      opts.survey_lambda_grid = val;
    } else if (key == "--survey_persistence_max_run_exp") {
      if (val == "inf" || val == "none") {
        opts.survey_persistence_max_run_exp =
            std::numeric_limits<double>::infinity();
      } else if (!ParseDouble(val, opts.survey_persistence_max_run_exp)) {
        UsageError(
            "--survey_persistence_max_run_exp must be a number or 'inf', got "
            "'" +
            val + "'");
      }
    } else if (key == "--threads") {
      if (!ParseInt(val, opts.threads) || opts.threads < 0) {
        UsageError("--threads must be a non-negative integer, got '" + val +
                   "'");
      }
    } else if (key == "--num_terms") {
      if (!ParseInt(val, opts.num_terms) || opts.num_terms < 1 ||
          opts.num_terms > 100000) {
        UsageError("--num_terms must be an integer in 1..100000, got '" + val +
                   "'");
      }
    } else if (key == "--out_survey_txt") {
      opts.out_survey_txt = val;
    } else if (key == "--validate_only") {
      if (!ParseBoolFlag(val, opts.validate_only)) {
        UsageError("--validate_only must be 0 or 1, got '" + val + "'");
      }
    } else {
      UsageError("unknown flag '" + key + "'");
    }
  }
  if (opts.offsets_given && !opts.preset_given) {
    opts.preset = "custom";
  } else if (opts.offsets_given && opts.preset != "custom") {
    UsageError("--offsets is only used with --preset=custom, but --preset=" +
               opts.preset + " was given");
  }
  if (opts.checkpoint_path.empty() &&
      (opts.resume || opts.checkpoint_every_shells > 0 ||
       opts.checkpoint_every_seconds > 0.0 ||
       opts.checkpoint_stop_after_shell > 0)) {
    UsageError(
        "--resume, --checkpoint_every_shells, --checkpoint_every_seconds and "
        "--checkpoint_stop_after_shell need --checkpoint_path");
  }
  for (int64_t k : opts.sample_shells) {
    if (k > opts.max_k) {
      UsageError("--sample_shells: shell " + std::to_string(k) +
                 " exceeds --max_k=" + std::to_string(opts.max_k));
    }
  }
  return opts;
}

std::vector<red_black_spiral::Offset> ResolveOffsets(const CliOptions& opts) {
  if (opts.preset == "fractal_spiral") {
    return {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  }
  if (opts.preset == "knight_fwd") {
    return {{2, -1}, {2, 1}, {1, -2}, {1, 2}};
  }
  const red_black_spiral::OffsetOrder order =
      opts.offset_order == "fwd:right"
          ? red_black_spiral::OffsetOrder::kFwdRight
          : red_black_spiral::OffsetOrder::kRightFwd;
  std::string error;
  std::vector<red_black_spiral::Offset> offsets =
      red_black_spiral::ParseOffsetList(opts.offsets, order, &error);
  if (!error.empty()) UsageError("--offsets: " + error);
  if (offsets.empty()) {
    UsageError(std::string("--offsets is empty; give at least one a:b offset "
                           "(e.g. --offsets=\"") +
               kDefaultOffsets + "\")");
  }
  return offsets;
}

// The crop must lie inside the simulated board [-max_k, max_k]^2 (outside
// pixels would read as gray) and have at most kMaxCropCells cells.
constexpr int64_t kMaxCropCells = 6000000000LL;

red_black_spiral::CropWindow ParseCropBox(const std::string& raw,
                                          int64_t max_k) {
  red_black_spiral::CropWindow crop{};
  if (raw.empty()) return crop;
  const std::vector<std::string> parts = SplitString(raw, ',');
  int64_t v[4] = {0, 0, 0, 0};
  if (parts.size() != 4 || !ParseInt64(parts[0], v[0]) ||
      !ParseInt64(parts[1], v[1]) || !ParseInt64(parts[2], v[2]) ||
      !ParseInt64(parts[3], v[3])) {
    UsageError(
        "--crop_box must be four integers x_min,x_max,y_min,y_max, got "
        "'" +
        raw + "'");
  }
  crop.x_min = v[0];
  crop.x_max = v[1];
  crop.y_min = v[2];
  crop.y_max = v[3];
  if (!crop.enabled()) {
    UsageError("--crop_box needs x_min <= x_max and y_min <= y_max, got '" +
               raw + "'");
  }
  for (int64_t c : v) {
    if (c < -max_k || c > max_k) {
      UsageError("--crop_box '" + raw + "' must lie inside the board [-" +
                 std::to_string(max_k) + ", " + std::to_string(max_k) +
                 "]^2 (raise --max_k)");
    }
  }
  if (static_cast<double>(crop.width()) * static_cast<double>(crop.height()) >
      static_cast<double>(kMaxCropCells)) {
    UsageError("--crop_box '" + raw + "' has more than " +
               std::to_string(kMaxCropCells) + " cells");
  }
  return crop;
}

double FitLogLogSlope(const std::vector<double>& x,
                      const std::vector<double>& y, size_t i0, size_t i1) {
  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  int n = 0;
  for (size_t i = i0; i <= i1 && i < x.size(); i++) {
    if (x[i] <= 0 || y[i] <= 0) continue;
    double lx = std::log(x[i]);
    double ly = std::log(y[i]);
    sx += lx;
    sy += ly;
    sxx += lx * lx;
    sxy += lx * ly;
    n++;
  }
  if (n < 2) return 0.0;
  double denom = n * sxx - sx * sx;
  return (std::abs(denom) > 1e-12) ? ((n * sxy - sx * sy) / denom) : 0.0;
}

// Writes every requested CSV (and the crop image). Called as soon as the
// streaming run returns, before any post-run analysis, so that a failure in a
// later analysis cannot lose the output of a long run. Every file is closed
// and checked; returns false if any could not be written completely.
bool WriteRunOutputs(const CliOptions& opts,
                     const red_black_spiral::AnalysisResult& res) {
  bool all_ok = true;
  auto finish = [&all_ok](std::ofstream& f, const std::string& path,
                          const char* what) {
    f.flush();
    f.close();
    if (!f) {
      std::fprintf(stderr, "Error: could not write %s %s\n", what,
                   path.c_str());
      all_ok = false;
      return;
    }
    std::printf("Wrote %s to: %s\n", what, path.c_str());
  };
  const int64_t max_k = res.max_k;

  if (!opts.out_shells_csv.empty()) {
    std::ofstream fcsv(opts.out_shells_csv);
    fcsv << "k,black,red,gray,gray_pct,raw_transitions,total_runs,arms_k8,"
            "arms_k20,arms_k50,arms_k100,arms_k200,arms_k500,arms_k1000,"
            "arms_k2000,arms_k5000,arms_ge2,arms_ge5,arms_ge10,arms_ge20,"
            "arms_ge50,rad_walls,wall_2d_cells\n";
    for (const auto& st : res.sampled_shells) {
      fcsv << st.k << "," << st.black_cnt << "," << st.red_cnt << ","
           << st.gray_cnt << "," << (100.0 * st.gray_cnt / (8.0 * st.k)) << ","
           << st.raw_transitions << "," << st.total_runs_no_gray << ","
           << st.arms_ge_k_8 << "," << st.arms_ge_k_20 << "," << st.arms_ge_k_50
           << "," << st.arms_ge_k_100 << "," << st.arms_ge_k_200 << ","
           << st.arms_ge_k_500 << "," << st.arms_ge_k_1000 << ","
           << st.arms_ge_k_2000 << "," << st.arms_ge_k_5000 << ","
           << st.arms_ge_2 << "," << st.arms_ge_5 << "," << st.arms_ge_10 << ","
           << st.arms_ge_20 << "," << st.arms_ge_50 << "," << st.rad_walls
           << "," << st.wall_2d_cells << "\n";
    }
    finish(fcsv, opts.out_shells_csv, "shell stats CSV");
  }

  if (!opts.out_annuli_csv.empty()) {
    std::ofstream fann(opts.out_annuli_csv);
    fann << "r_min,r_max,total_cells,interior_cells,black_pct,red_pct,gray_pct,"
            "tan_wall_pct,rad_wall_pct,wall_2d_pct,complete,black_cells,"
            "red_cells,gray_cells,tan_walls,rad_walls,wall_2d_cells\n";
    for (const auto& a : res.dyadic_annuli) {
      if (a.total_cells == 0) continue;
      fann << a.r_min << "," << a.r_max << "," << a.total_cells << ","
           << a.interior_cells << "," << (100.0 * a.black_cells / a.total_cells)
           << "," << (100.0 * a.red_cells / a.total_cells) << ","
           << (100.0 * a.gray_cells / a.total_cells) << ","
           << (100.0 * a.tan_walls / a.total_cells) << ","
           << (100.0 * a.rad_walls / a.interior_cells) << ","
           << (100.0 * a.wall_2d_cells / a.interior_cells) << ","
           << (a.r_max == 2 * a.r_min ? 1 : 0) << "," << a.black_cells << ","
           << a.red_cells << "," << a.gray_cells << "," << a.tan_walls << ","
           << a.rad_walls << "," << a.wall_2d_cells << "\n";
    }
    finish(fann, opts.out_annuli_csv, "annuli stats CSV");
  }

  if (!opts.out_slips_csv.empty()) {
    std::ofstream fsl(opts.out_slips_csv);
    fsl << "k,max_round_end_gap,max_move_sep,is_slip_def1,is_slip_def2\n";
    for (int64_t k = 1; k <= max_k; ++k) {
      const auto& s = res.slip_shells[k];
      fsl << s.k << "," << s.max_round_end_gap << "," << s.max_move_sep_on_shell
          << "," << (s.is_slip_def1 ? 1 : 0) << "," << (s.is_slip_def2 ? 1 : 0)
          << "\n";
    }
    finish(fsl, opts.out_slips_csv, "slips CSV");
  }

  if (!opts.out_walls_csv.empty()) {
    std::ofstream fw(opts.out_walls_csv);
    fw << "k,is_slip,total_runs,interior_walls,matched_north_walls,"
          "mean_north_disp,corner_passages,corner_births,interior_deaths,"
          "max_closed_run_width,is_ep_shell,interior_walls_band30,"
          "sum_north_disp,north_isolated_checked,north_isolated_outside_2_3,"
          "raw_births,raw_deaths,entries,exits,raw_corner_net,blink_deaths,"
          "blink_births,births_int_nb,births_corner_nb,deaths_int_nb,"
          "deaths_corner_nb,int_death_pairs,int_death_pairs_w_le3,gray_cells,"
          "tan_walls,rad_walls,wall_2d_cells\n";
    for (const auto& ws : res.wall_tracker.shells) {
      double md = ws.matched_north_walls > 0
                      ? (ws.sum_north_disp / ws.matched_north_walls)
                      : 0.0;
      fw << ws.k << "," << (ws.is_slip ? 1 : 0) << "," << ws.total_runs << ","
         << ws.interior_walls << "," << ws.matched_north_walls << "," << md
         << "," << ws.corner_passages << "," << ws.corner_births << ","
         << ws.interior_deaths << "," << ws.max_closed_run_width << ","
         << (ws.is_ep_shell ? 1 : 0) << "," << ws.interior_walls_band30 << ","
         << static_cast<long long>(ws.sum_north_disp) << ","
         << ws.north_isolated_checked << "," << ws.north_isolated_outside_2_3
         << "," << ws.raw_births << "," << ws.raw_deaths << "," << ws.entries
         << "," << ws.exits << "," << ws.raw_corner_net << ","
         << ws.blink_deaths << "," << ws.blink_births << "," << ws.births_int_nb
         << "," << ws.births_corner_nb << "," << ws.deaths_int_nb << ","
         << ws.deaths_corner_nb << "," << ws.int_death_pairs << ","
         << ws.int_death_pairs_w_le3 << "," << ws.gray_cells << ","
         << ws.tan_walls << "," << ws.rad_walls << "," << ws.wall_2d_cells
         << "\n";
    }
    finish(fw, opts.out_walls_csv, "walls CSV");
  }

  if (!opts.out_episodes_csv.empty()) {
    std::ofstream fep(opts.out_episodes_csv);
    fep << "episode_index,k_start,k_end,length,max_gap,runs_before,runs_"
           "after\n";
    for (const auto& ep : res.wall_tracker.episodes) {
      fep << ep.episode_index << "," << ep.k_start << "," << ep.k_end << ","
          << ep.length() << "," << ep.max_gap << "," << ep.runs_before << ","
          << ep.runs_after << "\n";
    }
    finish(fep, opts.out_episodes_csv, "episodes CSV");
  }

  if (!opts.out_wall_events_csv.empty()) {
    std::ofstream fev(opts.out_wall_events_csv);
    fev << "k,type,side,tau,orient,gap_left,gap_right,nbr_left_unmatched,"
           "nbr_right_unmatched,ep_shell,slip_shell,non_gray_run_len,blink\n";
    for (const auto& ev : res.wall_tracker.events) {
      fev << ev.k << "," << (ev.type > 0 ? "birth" : "death") << "," << ev.e
          << "," << ev.tau << "," << ev.orient << "," << ev.gap_left << ","
          << ev.gap_right << "," << ev.nbr_left_unmatched << ","
          << ev.nbr_right_unmatched << "," << ev.ep_shell << ","
          << ev.slip_shell << "," << ev.non_gray_run_len << "," << ev.blink
          << "\n";
    }
    finish(fev, opts.out_wall_events_csv, "wall events CSV");
  }

  if (!opts.out_corners_csv.empty()) {
    std::ofstream fco(opts.out_corners_csv);
    fco << "k,is_ep_shell,d_runs,d_runs_quiet,pass_c0,pass_c1,pass_c2,pass_c3,"
           "emerge_c0,emerge_c1,emerge_c2,emerge_c3,entries_all,exits_all\n";
    const auto& shells = res.wall_tracker.shells;
    const auto& corners = res.wall_tracker.corners;
    for (size_t i = 0; i < shells.size() && i < corners.size(); ++i) {
      const auto& ws = shells[i];
      const auto& cr = corners[i];
      const int d_runs = (i > 0) ? ws.total_runs - shells[i - 1].total_runs : 0;
      fco << ws.k << "," << (ws.is_ep_shell ? 1 : 0) << "," << d_runs << ","
          << (ws.is_ep_shell ? 0 : d_runs);
      for (int c = 0; c < 4; ++c) fco << "," << cr.pass[c];
      for (int c = 0; c < 4; ++c) fco << "," << cr.emerge[c];
      fco << "," << cr.entries_all << "," << cr.exits_all << "\n";
    }
    finish(fco, opts.out_corners_csv, "corners CSV");
  }

  if (res.crop.enabled() && !opts.out_crop_ppm.empty()) {
    if (red_black_spiral::WriteCropToPPM(
            res.crop, opts.out_crop_ppm,
            opts.palette == "cvd" ? red_black_spiral::PpmPalette::kCvd
                                  : red_black_spiral::PpmPalette::kDefault)) {
      std::printf("Wrote %lld x %lld crop image to: %s\n",
                  static_cast<long long>(res.crop.width()),
                  static_cast<long long>(res.crop.height()),
                  opts.out_crop_ppm.c_str());
    } else {
      std::fprintf(stderr, "Error: could not write %s\n",
                   opts.out_crop_ppm.c_str());
      all_ok = false;
    }
  }
  std::fflush(stdout);
  return all_ok;
}

}  // namespace

int main(int argc, char** argv) {
  CliOptions opts = ParseCommandLine(argc, argv);
  if (opts.mode != "stream" && opts.mode != "verify_simulators" &&
      opts.mode != "check_locality" && opts.mode != "check_crystals" &&
      opts.mode != "survey" && opts.mode != "initial_terms") {
    UsageError("unknown --mode '" + opts.mode +
               "'; expected 'stream', 'verify_simulators', 'check_locality', "
               "'check_crystals', 'survey', or 'initial_terms'");
  }
  if (opts.validate_only) {
    if (opts.mode == "stream" ||
        (opts.mode == "check_locality" && opts.offsets_given)) {
      (void)ResolveOffsets(opts);
      (void)ParseCropBox(opts.crop_box, opts.max_k);
    }
    return 0;
  }

  // Dispatch non-stream modes first:
  if (opts.mode == "initial_terms") {
    std::cout << red_black_spiral::FormatInitialTermsTable(opts.num_terms);
    return 0;
  }
  if (opts.mode == "verify_simulators") {
    int64_t k = opts.max_k_given ? opts.max_k : 250;
    std::string rep;
    bool ok = red_black_spiral::RunSimulatorVerificationSuite(k, &rep);
    std::cout << rep;
    return ok ? 0 : 1;
  }
  if (opts.mode == "check_locality") {
    if (opts.offsets_given) {
      std::vector<red_black_spiral::Offset> offs = ResolveOffsets(opts);
      int64_t k = opts.max_k_given ? opts.max_k : 1000;
      auto r = red_black_spiral::RunLocalityCheck(k, offs, opts.origin_seed);
      std::printf(
          "Locality check (Lemma 3.1; k=%lld, seed=%d): checked=%lld, "
          "local=%lld "
          "(%.2f%%), C=empty=%lld (%.3f%%), disagreements=%lld, "
          "min_excess=%lld\n",
          static_cast<long long>(k), opts.origin_seed,
          static_cast<long long>(r.total_cells_checked),
          static_cast<long long>(r.locality_satisfied), r.locality_pct(),
          static_cast<long long>(r.c_empty_among_local), r.c_empty_pct(),
          static_cast<long long>(r.lemma31_disagreements),
          static_cast<long long>(r.min_excess_over_bound));
      return (r.lemma31_disagreements == 0 && r.prop32_bound_violations == 0)
                 ? 0
                 : 1;
    }
    int64_t k_ov = opts.max_k_given ? opts.max_k : 0;
    std::string rep;
    bool ok = red_black_spiral::RunFullLocalitySuite(k_ov, &rep);
    std::cout << rep;
    return ok ? 0 : 1;
  }
  if (opts.mode == "check_crystals") {
    int64_t k = opts.max_k_given ? opts.max_k : 3000;
    std::string rep;
    bool ok = red_black_spiral::RunCrystalAndPeriodicityCheck(k, &rep);
    std::cout << rep;
    return ok ? 0 : 1;
  }
  if (opts.mode == "survey") {
    int s_start = opts.seed_start;
    int s_end = opts.seed_end;
    if (opts.survey_type == "dim") {
      if (!opts.seed_start_given) s_start = 201;
      if (!opts.seed_end_given) s_end = 216;
    }
    int cnt = opts.count_per_seed;
    if (opts.survey_type == "staged" && !opts.count_per_seed_given) {
      cnt = 0;  // Full 384 mutations + 40,000 random patterns
    }
    std::string rep;
    red_black_spiral::SetParallelThreads(opts.threads);
    bool ok = red_black_spiral::RunSurveyMode(
        opts.survey_type, s_start, s_end, cnt, &rep,
        opts.survey_lambda_grid == "legacy"
            ? red_black_spiral::SurveyLambdaGrid::kLegacy
            : (opts.survey_lambda_grid == "offset"
                   ? red_black_spiral::SurveyLambdaGrid::kOffset
                   : red_black_spiral::SurveyLambdaGrid::kUniform),
        opts.survey_persistence_max_run_exp, opts.scale_scoring == "generator");
    std::cout << rep;
    if (!opts.out_survey_txt.empty()) {
      std::ofstream fs(opts.out_survey_txt);
      fs << rep;
      if (!fs) {
        std::fprintf(stderr, "Error: cannot write %s\n",
                     opts.out_survey_txt.c_str());
        return 1;
      }
      std::printf("Wrote survey report to: %s\n", opts.out_survey_txt.c_str());
    }
    return ok ? 0 : 1;
  }

  int64_t max_k = opts.max_k;
  int origin_seed = opts.origin_seed;
  std::vector<red_black_spiral::Offset> offsets = ResolveOffsets(opts);
  red_black_spiral::CropWindow crop_req = ParseCropBox(opts.crop_box, max_k);
  if ((opts.scan_scale_invariance || opts.check_diag_continuity) &&
      !crop_req.enabled()) {
    int64_t cr = std::min<int64_t>(max_k, 10000);
    crop_req = {-cr, cr, -cr, cr, {}};
  }

  std::vector<int64_t> sample_shells;
  if (!opts.sample_shells.empty()) {
    sample_shells = red_black_spiral::DefaultSampleShells(max_k);
    sample_shells.insert(sample_shells.end(), opts.sample_shells.begin(),
                         opts.sample_shells.end());
  }
  auto is_requested_shell = [&opts](int64_t k) {
    return std::find(opts.sample_shells.begin(), opts.sample_shells.end(), k) !=
           opts.sample_shells.end();
  };

  int64_t board_side = 2 * max_k + 1;
  int64_t total_cells = board_side * board_side;
  std::printf(
      "========================================================================"
      "========\n");
  std::printf("Directional Spiral Band & Fractal Dimension Analyzer\n");
  std::printf(
      "Board: %lld x %lld (%lld cells, max_k = %lld), Origin Seed = %d\n",
      static_cast<long long>(board_side), static_cast<long long>(board_side),
      static_cast<long long>(total_cells), static_cast<long long>(max_k),
      origin_seed);
  std::printf("Offsets (right, fwd): {");
  for (size_t i = 0; i < offsets.size(); i++) {
    std::printf("%s(%d, %d)", (i > 0 ? ", " : ""), offsets[i].right,
                offsets[i].fwd);
  }
  std::printf("}\n");
  if (!opts.sample_shells.empty()) {
    std::printf("Extra sampled shells: ");
    for (size_t i = 0; i < opts.sample_shells.size(); i++) {
      std::printf("%s%lld", (i > 0 ? ", " : ""),
                  static_cast<long long>(opts.sample_shells[i]));
    }
    std::printf("\n");
  }
  std::printf(
      "========================================================================"
      "========\n");
  std::fflush(stdout);

  red_black_spiral::TrackingOptions topts{};
  topts.track_slips = opts.track_slips;
  topts.track_walls = opts.track_walls;
  topts.analyze_p4_arcs = opts.analyze_p4_arcs;
  topts.entry_heading_up = opts.entry_heading_up;

  red_black_spiral::CheckpointOptions copts{};
  copts.path = opts.checkpoint_path;
  copts.every_shells = opts.checkpoint_every_shells;
  copts.every_seconds = opts.checkpoint_every_seconds;
  copts.resume = opts.resume;
  copts.stop_after_shell = opts.checkpoint_stop_after_shell;
  copts.progress_every_seconds = opts.progress_every_seconds;

  red_black_spiral::AnalysisResult res;
  try {
    res = red_black_spiral::RunStreamingBandAnalysis(
        max_k, offsets, origin_seed, sample_shells, crop_req, topts, copts);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "Error: %s\n", e.what());
    return 1;
  }
  if (res.stopped_early) {
    std::fprintf(stderr,
                 "Stopped after shell %lld (--checkpoint_stop_after_shell); "
                 "resume with --resume=1.\n",
                 static_cast<long long>(opts.checkpoint_stop_after_shell));
    return 3;
  }
  // Outputs first: nothing below can lose them.
  const bool outputs_ok = WriteRunOutputs(opts, res);

  std::printf(
      "\n1. SHELL ARM COUNTS AT RELATIVE WIDTH THRESHOLDS (Key Milestones):\n");
  std::printf("%8s | %7s | %7s | %8s | %8s | %9s | %8s | %8s\n", "k", ">=k/8",
              ">=k/20", ">=k/100", ">=k/500", ">=k/1000", "AllRuns", "Gray %");
  std::printf(
      "------------------------------------------------------------------------"
      "--------\n");

  std::vector<int64_t> key_k = {100,     200,     400,     800,     1500,
                                3000,    6000,    12000,   25000,   50000,
                                100000,  200000,  350000,  500000,  1000000,
                                2000000, 3500000, 5000000, 10000000};
  for (const auto& s : res.sampled_shells) {
    if (std::find(key_k.begin(), key_k.end(), s.k) != key_k.end() ||
        s.k == max_k || is_requested_shell(s.k)) {
      std::printf("%8lld | %7d | %7d | %8d | %8d | %9d | %8d | %7.4f%%\n",
                  static_cast<long long>(s.k), s.arms_ge_k_8, s.arms_ge_k_20,
                  s.arms_ge_k_100, s.arms_ge_k_500, s.arms_ge_k_1000,
                  s.total_runs_no_gray, 100.0 * s.gray_cnt / (8.0 * s.k));
    }
  }

  std::printf(
      "\n2. DYADIC ANNULI [r, 2r) DOMAIN-WALL & GRAY DENSITY SCALING:\n");
  std::printf("%-16s | %13s | %8s | %9s | %9s | %9s | %10s\n",
              "Annulus [r, 2r)", "Cells", "Gray %", "TanWall%", "RadWall%",
              "2DWall%", "Local D_2D");
  std::printf(
      "------------------------------------------------------------------------"
      "----------------\n");
  for (size_t i = 0; i < res.dyadic_annuli.size(); i++) {
    const auto& a = res.dyadic_annuli[i];
    if (a.total_cells == 0) continue;
    double g_pct = 100.0 * a.gray_cells / a.total_cells;
    double tw_pct = 100.0 * a.tan_walls / a.total_cells;
    double rw_pct = 100.0 * a.rad_walls / a.interior_cells;
    double w2_pct = 100.0 * a.wall_2d_cells / a.interior_cells;
    const bool complete = (a.r_max == 2 * a.r_min);
    double local_d = 0.0;
    bool have_local_d = false;
    if (i > 0 && complete && res.dyadic_annuli[i - 1].wall_2d_cells > 0) {
      double prev_w2 = 100.0 * res.dyadic_annuli[i - 1].wall_2d_cells /
                       res.dyadic_annuli[i - 1].interior_cells;
      double r_ratio = static_cast<double>(a.r_min) /
                       static_cast<double>(res.dyadic_annuli[i - 1].r_min);
      double alpha = std::log(w2_pct / prev_w2) / std::log(r_ratio);
      local_d = 2.0 + alpha;
      have_local_d = true;
    }
    char buf[64];
    std::snprintf(buf, sizeof(buf), "[%lld, %lld)%s",
                  static_cast<long long>(a.r_min),
                  static_cast<long long>(a.r_max), complete ? "" : "*");
    if (!have_local_d) {
      std::printf(
          "%-16s | %13lld | %7.4f%% | %8.4f%% | %8.4f%% | %8.4f%% | %10s\n",
          buf, static_cast<long long>(a.total_cells), g_pct, tw_pct, rw_pct,
          w2_pct, "—");
    } else {
      std::printf(
          "%-16s | %13lld | %7.4f%% | %8.4f%% | %8.4f%% | %8.4f%% | %10.3f\n",
          buf, static_cast<long long>(a.total_cells), g_pct, tw_pct, rw_pct,
          w2_pct, local_d);
    }
    if (!complete) {
      std::printf(
          "   * truncated at max_k: not a full dyadic annulus, no "
          "local dimension\n");
    }
  }

  std::vector<double> vk, vk100, vk500, vruns;
  for (const auto& s : res.sampled_shells) {
    if (s.k >= 100) {
      vk.push_back(static_cast<double>(s.k));
      vk100.push_back(static_cast<double>(s.arms_ge_k_100));
      vk500.push_back(static_cast<double>(s.arms_ge_k_500));
      vruns.push_back(static_cast<double>(s.total_runs_no_gray));
    }
  }
  if (vk.size() >= 4) {
    double slope_all_runs = FitLogLogSlope(vk, vruns, 0, vk.size() - 1);
    double slope_k500 = FitLogLogSlope(vk, vk500, 0, vk.size() - 1);
    double slope_k100 = FitLogLogSlope(vk, vk100, 0, vk.size() - 1);
    std::printf("\n3. LOG-LOG SCALING EXPONENTS (k in [100, %lld]):\n",
                static_cast<long long>(max_k));
    std::printf(
        "   - Total runs N_runs(k) ~ k^%.3f  ==> Effective Boundary Dimension "
        "D ≈ %.3f\n",
        slope_all_runs, 1.0 + slope_all_runs);
    std::printf("   - Arms >= k/500        ~ k^%.3f\n", slope_k500);
    std::printf("   - Arms >= k/100        ~ k^%.3f\n", slope_k100);
  }

  if (opts.track_slips || opts.track_walls) {
    int64_t def1_cnt = 0, def2_cnt = 0;
    for (int64_t k = 10; k <= max_k; ++k) {
      if (res.slip_shells[k].is_slip_def1) ++def1_cnt;
      if (res.slip_shells[k].is_slip_def2) ++def2_cnt;
    }
    std::printf(
        "\n4. SLIP DETECTOR (§3.2; shells 10..%lld):\n"
        "   - Def 1 (round-end gap > 8k):       %lld slip shells\n"
        "   - Def 2 (move sep >= 8k - 7 - d):   %lld slip shells\n"
        "   - Mismatches between Def 1 & Def 2: %lld\n",
        static_cast<long long>(max_k), static_cast<long long>(def1_cnt),
        static_cast<long long>(def2_cnt),
        static_cast<long long>(res.slip_def1_def2_mismatches));
    if (opts.preset == "knight_fwd" && opts.origin_seed == 4 && max_k >= 13) {
      int64_t cor56d_mismatches = 0;
      int64_t first_bad_k = -1;
      for (int64_t k = 13; k <= max_k; ++k) {
        int64_t c = (k % 3 == 0) ? 9 : ((k % 3 == 1) ? 8 : 10);
        int64_t expected_gap = (5 * k - c) / 3;
        if (res.slip_shells[k].max_round_end_gap != expected_gap) {
          if (first_bad_k < 0) first_bad_k = k;
          ++cor56d_mismatches;
        }
      }
      std::printf(
          "   - Corollary 5.6(d) gap check (13 <= k <= %lld): %lld "
          "mismatches%s\n",
          static_cast<long long>(max_k),
          static_cast<long long>(cor56d_mismatches),
          (cor56d_mismatches == 0 ? " (PASS)" : " (FAIL)"));
    }
  }

  if (opts.track_walls) {
    const auto& wt = res.wall_tracker;
    std::printf(
        "\n5. WALL TRACKER SUMMARY (§6.4, §S6):\n"
        "   - Non-slip North displacements: %lld, mean speed = %.4f (all in "
        "{2,3}: %s)\n"
        "   - Slip North displacements:     %lld, mean speed = %.4f\n"
        "   - Mean North speed (2001..5500): %.4f\n"
        "   - Slip North displacements (2001..5500): %lld, mean speed = "
        "%.4f\n"
        "   - Slip episodes (Sigma):        %d (Sigma / sqrt(max_k) = %.3f)\n"
        "   - Interior wall deaths:         %d total, %d on slip shells, %d "
        "width <= 3\n",
        static_cast<long long>(wt.north_disp_count_non_slip),
        wt.mean_north_speed_non_slip,
        wt.all_non_slip_north_steps_in_2_3 ? "yes" : "no",
        static_cast<long long>(wt.north_disp_count_slip),
        wt.mean_north_speed_slip, wt.mean_north_speed_2001_5500,
        static_cast<long long>(wt.north_disp_count_slip_2001_5500),
        wt.mean_north_speed_slip_2001_5500, wt.total_episodes,
        wt.total_episodes / std::sqrt(static_cast<double>(max_k)),
        wt.total_interior_deaths, wt.interior_deaths_on_slip_shells,
        wt.interior_deaths_width_le_3);
    if (wt.last_episode_open) {
      std::printf(
          "   - The last episode is still open at max_k (its k_end in the "
          "episodes CSV is max_k and its length is truncated).\n");
    }
    std::printf(
        "   - Corner passages / births (%s-moving walls): %lld passages, "
        "%lld births, %lld births on episode shells (%.1f%%)\n",
        wt.backward_walls ? "backward" : "forward",
        static_cast<long long>(wt.total_corner_passages),
        static_cast<long long>(wt.total_corner_births),
        static_cast<long long>(wt.corner_births_in_episodes),
        wt.total_corner_births > 0
            ? 100.0 * static_cast<double>(wt.corner_births_in_episodes) /
                  static_cast<double>(wt.total_corner_births)
            : 0.0);
    if (!wt.budget_report.empty()) {
      std::cout << wt.budget_report;
    }
  }

  if (opts.fit_exponents) {
    auto ef = red_black_spiral::ComputeExponentFits(res);
    std::cout << "\n" << ef.report;
  }
  if (!opts.extra_fit_windows.empty()) {
    std::cout << "\n"
              << red_black_spiral::FormatExtraFitWindows(
                     res, opts.extra_fit_windows);
  }

  if (opts.analyze_p4_arcs) {
    const auto& p4 = res.p4_summary;
    const red_black_spiral::P4AdvanceSummary adv =
        red_black_spiral::SummarizeP4Advance(res);
    std::printf(
        "\nP4 Two-Arc Analysis (§S9):\n"
        "   - All sampled shells >= 56,000 have 2 runs: %s (%d sampled "
        "shells >= 56,000)\n"
        "   - All shells 1,600..8,000 merge to 2 runs:  %s\n"
        "   - Jumps (>= 100 cells) on 1,600..8,000:      %d (%.2f%%), mean "
        "speed = %.2f\n"
        "   - |G cap [0, N)| / sqrt(N) range (k>=100):  [%.2f, %.2f]\n",
        adv.sampled_ge_56000 == 0
            ? "n/a"
            : (p4.all_sampled_ge_56000_have_2_runs ? "yes" : "no"),
        adv.sampled_ge_56000,
        p4.all_1600_to_8000_merge_to_2_runs ? "yes" : "no",
        p4.slip_shells_1600_8000, p4.slip_share_1600_8000,
        p4.mean_speed_1600_8000, p4.gray_over_sqrt_n_min,
        p4.gray_over_sqrt_n_max);
    std::printf(
        "   - Boundary advance per shell on 1,600..8,000 (%d steps, mean of "
        "the Black and Red boundaries, signed: + in spiral order): mean "
        "|advance| = %.2f, signed mean = %.2f; between jumps (%d steps): "
        "signed mean = %.2f, mean |advance| = %.2f; boundary steps against "
        "the direction of motion = %.1f%%, zero = %.1f%%\n",
        adv.steps, adv.mean_abs_advance, adv.mean_signed_advance,
        adv.steps - adv.jumps, adv.mean_signed_between_jumps,
        adv.mean_abs_between_jumps, 100.0 * adv.backward_share_between_jumps,
        100.0 * adv.zero_share_between_jumps);
    if (adv.first_sampled_2_run_shell > 0) {
      std::printf(
          "   - First sampled shell above 8,000 with 2 runs: %lld; every "
          "sampled shell from %lld on has 2 runs\n",
          static_cast<long long>(adv.first_sampled_2_run_shell),
          static_cast<long long>(adv.first_sampled_shell_all_2_runs_from));
    } else {
      std::printf("   - No sampled shell above 8,000 has 2 runs\n");
    }
    if (res.crop.enabled()) {
      for (int64_t r : {250LL, 750LL, 1500LL}) {
        if (r <= max_k && -r >= res.crop.x_min && r <= res.crop.x_max) {
          double anti =
              red_black_spiral::ComputeHalfTurnAntisymmetry(res.crop, r);
          std::printf("   - Half-turn antisymmetry at N=%lld^2: %.1f%%\n",
                      static_cast<long long>(2 * r + 1), anti);
        }
      }
    }
  }

  if (opts.scan_scale_invariance && res.crop.enabled()) {
    auto sc = red_black_spiral::ScanScaleInvariance(
        res.crop, opts.scan_r_min, opts.scan_r_max, opts.scan_lambda_min,
        opts.scan_lambda_max, opts.scan_lambda_step, opts.scan_lambda0);
    std::cout << "\n" << sc.report;
    if (opts.scale_scoring == "generator") {
      std::cout << red_black_spiral::FormatScaleGenerator(
          red_black_spiral::ScoreScaleGenerator(sc));
    }
    // The per-annulus preimage scan of §S1 is printed for P6 (given as the
    // preset or as its offsets).
    std::vector<std::pair<int, int>> pat,
        p6 = {{-4, -1}, {1, 2}, {1, 3}, {2, 4}};
    for (const auto& o : offsets) pat.push_back({o.right, o.fwd});
    std::sort(pat.begin(), pat.end());
    if (opts.preset == "fractal_spiral" || pat == p6) {
      auto band_opt = red_black_spiral::ScanBandPreimageOptima(
          res.crop, max_k, opts.band_scan_lambda_min, opts.band_scan_lambda_max,
          opts.band_scan_lambda_step);
      if (!band_opt.empty()) {
        std::printf(
            "  - Band preimage optima [r, 2r) (lambda in [%.3f, %.3f], step "
            "%.3f):\n",
            opts.band_scan_lambda_min, opts.band_scan_lambda_max,
            opts.band_scan_lambda_step);
        for (auto [r, lam] : band_opt) {
          const bool edge = std::abs(lam - opts.band_scan_lambda_min) < 1e-9 ||
                            lam > opts.band_scan_lambda_max -
                                      opts.band_scan_lambda_step + 1e-9;
          std::printf("      [%lld, %lld): lambda = %.3f%s\n",
                      static_cast<long long>(r), static_cast<long long>(2 * r),
                      lam, edge ? " (at the edge of the scanned range)" : "");
        }
      }
    }
  }

  if (opts.check_diag_continuity && res.crop.enabled()) {
    double cont = red_black_spiral::ComputeDiagonalContinuity(res.crop, max_k);
    std::printf("\nDiagonal continuity (§S1; shells %lld..%lld): %.3f\n",
                static_cast<long long>(max_k / 4),
                static_cast<long long>(max_k), cont);
  }

  std::printf("\nMax pointer gap Δ_max = %lld, Elapsed time = %.2f s\n",
              static_cast<long long>(res.max_pointer_gap), res.elapsed_seconds);

  return outputs_ok ? 0 : 1;
}
