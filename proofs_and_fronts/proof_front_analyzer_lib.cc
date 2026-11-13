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

#include "proof_front_analyzer_lib.h"  // NOLINT(build/include)

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace red_black_spiral {

namespace {

int64_t Gcd64(int64_t a, int64_t b) {
  a = std::abs(a);
  b = std::abs(b);
  while (b != 0) {
    int64_t t = a % b;
    a = b;
    b = t;
  }
  return a == 0 ? 1 : a;
}

int64_t FloorDiv(int64_t a, int64_t b) {
  int64_t q = a / b;
  int64_t r = a % b;
  if (r != 0 && ((r < 0) != (b < 0))) --q;
  return q;
}

char ColorToChar(uint8_t c) {
  if (c == 1) return 'B';
  if (c == 2) return 'R';
  if (c == 0) return 'G';
  return '?';
}

uint8_t CharToColor(char ch) {
  if (ch == 'B') return 1;
  if (ch == 'R') return 2;
  return 0;
}

// Evaluates Phi on a set of argument states (1=B, 2=R, 0=G).
// Returns 1 (B), 2 (R), 0 (G), or 3 (undecided, when all arguments are G).
uint8_t EvalPhi(const std::vector<uint8_t>& args) {
  bool has_b = false;
  bool has_r = false;
  for (uint8_t c : args) {
    if (c == 1) has_b = true;
    if (c == 2) has_r = true;
  }
  if (has_b && has_r) return 0;  // Gray
  if (has_b) return 1;           // Black
  if (has_r) return 2;           // Red
  return 3;                      // Undecided (all Gray)
}

}  // namespace

Rational Rational::Make(int64_t n, int64_t d) {
  if (d < 0) {
    n = -n;
    d = -d;
  }
  if (d == 0) return {0, 1};
  int64_t g = Gcd64(n, d);
  return {n / g, d / g};
}

std::string Rational::ToString() const {
  if (den == 1) return std::to_string(num);
  return std::to_string(num) + "/" + std::to_string(den);
}

FrontSpeedInfo ComputeFrontSpeed(const std::vector<Offset>& offsets) {
  FrontSpeedInfo info{};
  for (const Offset& off : offsets) {
    if (off.right >= 1) {
      info.outward_offsets.push_back(off);
      info.max_a = std::max(info.max_a, off.right);
    }
  }
  if (info.outward_offsets.empty()) return info;
  info.has_outward = true;

  const auto& p_plus = info.outward_offsets;

  // 1. Minimax: min_{v in P+} max_{w in P+} (b_v + b_w) / (a_v + a_w)
  bool first_v = true;
  Rational minimax_s{0, 1};
  Offset best_v = p_plus[0];
  Offset best_w = p_plus[0];
  for (const Offset& v : p_plus) {
    Rational max_w =
        Rational::Make(v.fwd + p_plus[0].fwd, v.right + p_plus[0].right);
    Offset cur_w = p_plus[0];
    for (const Offset& w : p_plus) {
      Rational cand = Rational::Make(v.fwd + w.fwd, v.right + w.right);
      if (cand > max_w) {
        max_w = cand;
        cur_w = w;
      }
    }
    if (first_v || max_w < minimax_s) {
      minimax_s = max_w;
      best_v = v;
      best_w = cur_w;
      first_v = false;
    }
  }
  info.speed_minimax = minimax_s;

  // 2. Maximin: max_{w in P+} min_{v in P+} (b_v + b_w) / (a_v + a_w)
  bool first_w = true;
  Rational maximin_s{0, 1};
  for (const Offset& w : p_plus) {
    Rational min_v =
        Rational::Make(p_plus[0].fwd + w.fwd, p_plus[0].right + w.right);
    for (const Offset& v : p_plus) {
      Rational cand = Rational::Make(v.fwd + w.fwd, v.right + w.right);
      if (cand < min_v) min_v = cand;
    }
    if (first_w || min_v > maximin_s) {
      maximin_s = min_v;
      first_w = false;
    }
  }
  info.speed_maximin = maximin_s;

  // 3. Unique zero of h(s) = max_{v in P+}(b_v - s a_v) + min_{w in P+}(b_w - s
  // a_w). Any zero occurs where v achieves the max and w achieves the min, so
  // s = (b_v + b_w) / (a_v + a_w). Check candidate pairs to find h(s) == 0.
  auto eval_h = [&](const Rational& s, Offset* out_v, Offset* out_w,
                    Rational* out_c_star) -> Rational {
    Rational max_val =
        Rational::Make(p_plus[0].fwd * s.den - s.num * p_plus[0].right, s.den);
    Rational min_val = max_val;
    Offset mv = p_plus[0], mw = p_plus[0];
    for (const Offset& u : p_plus) {
      Rational val = Rational::Make(u.fwd * s.den - s.num * u.right, s.den);
      if (val > max_val) {
        max_val = val;
        mv = u;
      }
      if (val < min_val) {
        min_val = val;
        mw = u;
      }
    }
    if (out_v) *out_v = mv;
    if (out_w) *out_w = mw;
    if (out_c_star) *out_c_star = max_val;
    return Rational::Make(max_val.num * min_val.den + min_val.num * max_val.den,
                          max_val.den * min_val.den);
  };

  for (const Offset& v : p_plus) {
    for (const Offset& w : p_plus) {
      Rational cand = Rational::Make(v.fwd + w.fwd, v.right + w.right);
      Offset mv, mw;
      Rational c_star;
      if (eval_h(cand, &mv, &mw, &c_star) == Rational{0, 1}) {
        info.speed_zero_of_h = cand;
        info.active_max_v = mv;
        info.active_min_w = mw;
        info.c_star = c_star;
        break;
      }
    }
  }

  // 4. Convex hull of P+ U (-P+): upper hull edge crossing a = 0 connects
  // some -w = (-a_w, -b_w) with a < 0 to some v = (a_v, b_v) with a > 0, and
  // all points of P+ U (-P+) lie on or below the line b = s * a + c.
  for (const Offset& v : p_plus) {
    for (const Offset& w : p_plus) {
      // Line through (-w.right, -w.fwd) and (v.right, v.fwd):
      // slope s = (v.fwd + w.fwd) / (v.right + w.right),
      // intercept c = v.fwd - s * v.right >= 0.
      Rational s = Rational::Make(v.fwd + w.fwd, v.right + w.right);
      Rational c = Rational::Make(v.fwd * s.den - s.num * v.right, s.den);
      if (c < Rational{0, 1}) continue;
      bool supports_above = true;
      for (const Offset& u : p_plus) {
        // Need u.fwd <= s * u.right + c AND -u.fwd <= s * (-u.right) + c.
        Rational lhs1 = Rational::Make(u.fwd, 1);
        Rational rhs1 = Rational::Make(s.num * u.right + c.num, s.den);
        Rational lhs2 = Rational::Make(-u.fwd, 1);
        Rational rhs2 = Rational::Make(-s.num * u.right + c.num, s.den);
        if (lhs1 > rhs1 || lhs2 > rhs2) {
          supports_above = false;
          break;
        }
      }
      if (supports_above) {
        info.speed_hull_edge = s;
        break;
      }
    }
  }

  info.all_four_agree = (info.speed_zero_of_h == info.speed_minimax) &&
                        (info.speed_minimax == info.speed_maximin) &&
                        (info.speed_maximin == info.speed_hull_edge);

  int64_t abs_num = std::abs(info.speed_zero_of_h.num);
  int64_t den = info.speed_zero_of_h.den;
  if (abs_num > den) {
    info.is_fast = true;
    info.lambda_0 = Rational::Make(abs_num + den, abs_num - den);
  }
  return info;
}

MonotoneRowResult RunMonotoneRowDynamics(const std::vector<Offset>& offsets,
                                         const std::vector<int64_t>& init_x,
                                         const std::vector<int64_t>& init_y) {
  MonotoneRowResult res{};
  res.speed_info = ComputeFrontSpeed(offsets);
  if (!res.speed_info.has_outward) return res;

  const int max_a = res.speed_info.max_a;
  const auto& p_plus = res.speed_info.outward_offsets;
  std::vector<int64_t> x(max_a, 0);
  std::vector<int64_t> y(max_a, 0);
  std::vector<bool> is_gray(max_a, true);
  if (static_cast<int>(init_x.size()) == max_a &&
      static_cast<int>(init_y.size()) == max_a) {
    x = init_x;
    y = init_y;
  }

  // Normalized state: for j = 0..max_a-1, (x_{k-j} - x_k, y_{k-j} - x_k,
  // is_gray_{k-j}).
  using StateKey = std::vector<std::tuple<int64_t, int64_t, bool>>;
  auto make_key = [&](int k) {
    StateKey key(max_a);
    int64_t xk = x[k];
    for (int j = 0; j < max_a; ++j) {
      key[j] = {x[k - j] - xk, y[k - j] - xk, is_gray[k - j]};
    }
    return key;
  };

  std::map<StateKey, int> seen;
  seen[make_key(max_a - 1)] = max_a - 1;

  for (int k = max_a; k < max_a + 10000; ++k) {
    int64_t ak = INT64_MIN;
    int64_t ck = INT64_MAX;
    for (const Offset& off : p_plus) {
      ak = std::max(ak, x[k - off.right] + off.fwd);
      ck = std::min(ck, y[k - off.right] + off.fwd);
    }
    int64_t xk = std::min(ak, ck);
    int64_t yk = std::max(ak, ck);
    bool gray_zone = (ck <= ak);  // C_k < A_k is gray; C_k > A_k is undecided
    if (ck > ak) {
      gray_zone = false;
    }
    x.push_back(xk);
    y.push_back(yk);
    is_gray.push_back(gray_zone);

    StateKey key = make_key(k);
    auto it = seen.find(key);
    if (it != seen.end()) {
      int k0 = it->second;
      res.period_q = k - k0;
      res.shift_p = x[k] - x[k0];
      int64_t sum_w = 0;
      res.periodic_zone_is_gray = true;
      for (int s = max_a; s <= k0; ++s) {
        if (!is_gray[s]) res.had_undecided_in_transient = true;
      }
      for (int s = k0 + 1; s <= k; ++s) {
        int64_t w = y[s] - x[s];
        res.cycle_widths.push_back(w);
        sum_w += w;
        if (!is_gray[s]) res.periodic_zone_is_gray = false;
      }
      res.mean_width = Rational::Make(sum_w, res.period_q);
      return res;
    }
    seen[key] = k;
  }
  return res;
}

namespace {

// Representation of a 1D row that is 'B' (1) for tau < left_pos, 'R' (2) for
// tau >= left_pos + word.size(), and word[tau - left_pos] in between.
// Canonicalized so that word has no leading 'B' and no trailing 'R'.
struct InfiniteRow {
  int64_t left_pos = 0;
  std::vector<uint8_t> word;  // values in {1 (B), 2 (R), 0 (G)}

  uint8_t At(int64_t tau) const {
    if (tau < left_pos) return 1;
    int64_t idx = tau - left_pos;
    if (idx >= static_cast<int64_t>(word.size())) return 2;
    return word[idx];
  }

  void Canonicalize() {
    size_t start = 0;
    while (start < word.size() && word[start] == 1) ++start;
    size_t end = word.size();
    while (end > start && word[end - 1] == 2) --end;
    left_pos += static_cast<int64_t>(start);
    if (start > 0 || end < word.size()) {
      word = std::vector<uint8_t>(word.begin() + start, word.begin() + end);
    }
  }

  std::string WordString() const {
    if (word.empty()) return "–";
    std::string s;
    s.reserve(word.size());
    for (uint8_t c : word) s.push_back(ColorToChar(c));
    return s;
  }

  bool operator==(const InfiniteRow& o) const {
    return left_pos == o.left_pos && word == o.word;
  }
  bool operator<(const InfiniteRow& o) const {
    if (left_pos != o.left_pos) return left_pos < o.left_pos;
    return word < o.word;
  }
};

}  // namespace

FrontSolverResult RunExactFrontSolver(const std::vector<Offset>& offsets,
                                      bool branch_on_undecided,
                                      int max_branches) {
  FrontSolverResult result{};
  std::vector<Offset> p_plus;
  int max_a = 0;
  int min_b = 0, max_b = 0;
  for (const Offset& off : offsets) {
    if (off.right >= 1) {
      p_plus.push_back(off);
      max_a = std::max(max_a, off.right);
      min_b = std::min(min_b, off.fwd);
      max_b = std::max(max_b, off.fwd);
    }
  }
  if (p_plus.empty()) return result;
  result.has_outward = true;
  result.max_a = max_a;

  // Normalized state of the last max_a rows, shifted so the newest row has
  // left_pos == 0.
  using NormalizedState = std::vector<InfiniteRow>;
  auto normalize = [&](const std::vector<InfiniteRow>& history,
                       int k) -> NormalizedState {
    NormalizedState st(max_a);
    int64_t base_pos = history[k].left_pos;
    for (int j = 0; j < max_a; ++j) {
      st[j] = history[k - j];
      st[j].left_pos -= base_pos;
    }
    return st;
  };

  // Unique cycle signature (up to cyclic permutation of steps) so duplicate
  // branches landing on the same attractor are deduplicated.
  std::set<std::vector<std::pair<int64_t, std::string>>> unique_cycles;

  auto dfs = [&](auto& self, std::vector<InfiniteRow> history,
                 std::map<NormalizedState, int> seen,
                 std::vector<bool> row_undecided, bool had_undecided) -> void {
    if (result.branches_explored >= max_branches) return;

    while (static_cast<int>(history.size()) < max_a + 2000) {
      int k = static_cast<int>(history.size());
      int64_t tau_min = INT64_MAX;
      int64_t tau_max = INT64_MIN;
      for (const Offset& off : p_plus) {
        const InfiniteRow& prev = history[k - off.right];
        tau_min = std::min(tau_min, prev.left_pos + off.fwd);
        tau_max = std::max(
            tau_max,
            prev.left_pos + static_cast<int64_t>(prev.word.size()) + off.fwd);
      }
      std::vector<uint8_t> raw_word;
      std::vector<size_t> undecided_positions;
      for (int64_t tau = tau_min; tau < tau_max; ++tau) {
        std::vector<uint8_t> args;
        args.reserve(p_plus.size());
        for (const Offset& off : p_plus) {
          args.push_back(history[k - off.right].At(tau - off.fwd));
        }
        uint8_t c = EvalPhi(args);
        if (c == 3) {
          undecided_positions.push_back(raw_word.size());
        }
        raw_word.push_back(c);
      }

      const bool cur_has_undecided = !undecided_positions.empty();
      if (cur_has_undecided) {
        had_undecided = true;
      }

      // If there are undecided cells and branch_on_undecided is enabled,
      // branch over all 2^u assignments (capped at u <= 6 per step).
      int num_u = static_cast<int>(undecided_positions.size());
      int combos =
          (!branch_on_undecided || num_u == 0) ? 1 : (1 << std::min(num_u, 6));
      if (combos == 1) {
        for (size_t pos : undecided_positions) {
          raw_word[pos] = 1;  // Resolve to B in deterministic single-path mode
        }
        InfiniteRow next_row{tau_min, std::move(raw_word)};
        next_row.Canonicalize();
        history.push_back(std::move(next_row));
        row_undecided.push_back(cur_has_undecided);

        NormalizedState norm = normalize(history, k);
        auto it = seen.find(norm);
        if (it != seen.end()) {
          int k0 = it->second;
          ExactFrontCycle cyc{};
          cyc.period_q = k - k0;
          cyc.shift_p = history[k].left_pos - history[k0].left_pos;
          cyc.had_undecided_in_transient = had_undecided;
          cyc.periodic_zone_all_decided = true;
          std::vector<std::pair<int64_t, std::string>> pairs;
          // Table B.2 pairing: each row's transition word is paired with the
          // increment of the left edge from that row to the next.
          for (int s = k0; s < k; ++s) {
            if (row_undecided[s + 1]) cyc.periodic_zone_all_decided = false;
            int64_t inc = history[s + 1].left_pos - history[s].left_pos;
            std::string w = history[s].WordString();
            cyc.wall_increments.push_back(inc);
            cyc.transition_words.push_back(w);
            pairs.push_back({inc, w});
          }
          // Canonical cyclic rotation of `pairs` for deduplication
          auto best_rot = pairs;
          for (size_t r = 1; r < pairs.size(); ++r) {
            std::vector<std::pair<int64_t, std::string>> rot(pairs.size());
            for (size_t i = 0; i < pairs.size(); ++i) {
              rot[i] = pairs[(r + i) % pairs.size()];
            }
            if (rot < best_rot) best_rot = rot;
          }
          if (unique_cycles.insert(best_rot).second) {
            result.attractors.push_back(std::move(cyc));
          }
          result.branches_explored++;
          return;
        }
        seen[norm] = k;
      } else {
        for (int mask = 0; mask < combos; ++mask) {
          if (result.branches_explored >= max_branches) break;
          std::vector<uint8_t> branch_word = raw_word;
          for (int b = 0; b < num_u; ++b) {
            uint8_t col = ((mask >> std::min(b, 5)) & 1) ? 2 : 1;
            branch_word[undecided_positions[b]] = col;
          }
          InfiniteRow next_row{tau_min, std::move(branch_word)};
          next_row.Canonicalize();
          auto next_hist = history;
          next_hist.push_back(std::move(next_row));
          auto next_u = row_undecided;
          next_u.push_back(true);
          auto next_seen = seen;
          NormalizedState norm = normalize(next_hist, k);
          auto it = next_seen.find(norm);
          if (it != next_seen.end()) {
            int k0 = it->second;
            ExactFrontCycle cyc{};
            cyc.period_q = k - k0;
            cyc.shift_p = next_hist[k].left_pos - next_hist[k0].left_pos;
            cyc.had_undecided_in_transient = true;
            cyc.periodic_zone_all_decided = true;
            std::vector<std::pair<int64_t, std::string>> pairs;
            for (int s = k0; s < k; ++s) {
              if (next_u[s + 1]) cyc.periodic_zone_all_decided = false;
              int64_t inc = next_hist[s + 1].left_pos - next_hist[s].left_pos;
              std::string w = next_hist[s].WordString();
              cyc.wall_increments.push_back(inc);
              cyc.transition_words.push_back(w);
              pairs.push_back({inc, w});
            }
            auto best_rot = pairs;
            for (size_t r = 1; r < pairs.size(); ++r) {
              std::vector<std::pair<int64_t, std::string>> rot(pairs.size());
              for (size_t i = 0; i < pairs.size(); ++i) {
                rot[i] = pairs[(r + i) % pairs.size()];
              }
              if (rot < best_rot) best_rot = rot;
            }
            if (unique_cycles.insert(best_rot).second) {
              result.attractors.push_back(std::move(cyc));
            }
            result.branches_explored++;
          } else {
            next_seen[norm] = k;
            self(self, std::move(next_hist), std::move(next_seen),
                 std::move(next_u), true);
          }
        }
        return;
      }
    }
  };

  std::vector<InfiniteRow> init_hist(max_a, InfiniteRow{0, {}});
  std::vector<bool> init_u(max_a, false);
  std::map<NormalizedState, int> init_seen;
  init_seen[normalize(init_hist, max_a - 1)] = max_a - 1;
  dfs(dfs, std::move(init_hist), std::move(init_seen), std::move(init_u),
      false);
  return result;
}

bool VerifyP6Proposition43(int max_abs_j, std::string* report) {
  auto omega = [](int j, int64_t tau) -> uint8_t {
    int64_t aj = FloorDiv(7LL * j, 3LL);
    if (tau < aj) return 1;                   // B
    if (tau == aj && (j % 3 != 0)) return 0;  // G
    return 2;                                 // R
  };

  std::ostringstream oss;
  oss << "Table B.1 verification (Proposition 4.3 for P6):\n";
  oss << "  j | tau | Arguments (tau-2, tau-3, tau-4) | Phi | "
         "omega_{j+2}(tau)\n";
  oss << "----+-----+---------------------------------+-----+-----------------"
         "\n";

  bool all_ok = true;
  for (int j = -max_abs_j; j <= max_abs_j; ++j) {
    for (int64_t tau = -4 * max_abs_j - 20; tau <= 4 * max_abs_j + 20; ++tau) {
      uint8_t a1 = omega(j + 1, tau - 2);
      uint8_t a2 = omega(j + 1, tau - 3);
      uint8_t a3 = omega(j, tau - 4);
      uint8_t phi = EvalPhi({a1, a2, a3});
      uint8_t expected = omega(j + 2, tau);
      if (phi == 3 || phi != expected) {
        all_ok = false;
      }
      if (j >= 0 && j <= 2 && !(a1 == a2 && a2 == a3)) {
        oss << "  " << j << " |  " << tau << "  | (" << ColorToChar(a1) << ", "
            << ColorToChar(a2) << ", " << ColorToChar(a3)
            << ")                       |  " << ColorToChar(phi) << "  |  "
            << ColorToChar(expected) << "\n";
      }
    }
  }
  if (report) *report = oss.str();
  return all_ok;
}

bool RunFrontAndProblem74Suite(std::string* report) {
  std::ostringstream oss;
  bool all_ok = true;

  // 1. Verify Proposition 4.3 / Table B.1 for |j| <= 60
  std::string b1_rep;
  bool prop43_ok = VerifyP6Proposition43(60, &b1_rep);
  all_ok = all_ok && prop43_ok;
  oss << b1_rep << "Proposition 4.3 check for |j| <= 60: "
      << (prop43_ok ? "PASS" : "FAIL") << "\n\n";

  // 2. Verify Table B.2 and Table 3 front cycles
  struct PieceEntry {
    const char* name;
    const char* offsets_str;
    int exp_q;
    int64_t exp_p;
    std::vector<std::pair<int64_t, std::string>> exp_b2_cycle;
  };
  const PieceEntry pieces[] = {
      {"Knight K / K_out", "1:2,1:-2,2:1,2:-1", 1, 0, {{0, "GG"}}},
      {"Forward Knight K_fwd",
       "-1:2,1:2,-2:1,2:1",
       3,
       3,
       {{0, "G"}, {2, "GG"}, {1, "–"}}},
      {"Backward Knight K_bwd",
       "-1:-2,1:-2,-2:-1,2:-1",
       3,
       -3,
       {{-1, "G"}, {0, "GG"}, {-2, "–"}}},
      {"P1",
       "1:3,1:2,-2:1,3:0,3:-1,3:-2,-3:-3,1:-3",
       2,
       0,
       {{-1, "GG"}, {1, "GGGG"}}},
      {"P2", "1:4,-2:3,1:3,-3:2,-2:1,-2:-4", 2, 7, {{3, "–"}, {4, "G"}}},
      {"P4", "-3:4,1:0,1:-3,-2:-4", 2, -3, {{0, "GGG"}, {-3, "–"}}},
      {"P5",
       "4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3",
       5,
       1,
       {{1, "GGGG"}, {0, "GGG"}, {0, "GGG"}, {1, "GGGG"}, {-1, "GG"}}},
      {"P6", "2:4,1:3,1:2,-4:-1", 3, 7, {{2, "–"}, {2, "G"}, {3, "G"}}},
      {"Core of P6", "1:2,1:3,2:4", 3, 7, {{2, "–"}, {2, "G"}, {3, "G"}}},
      {"Reversed core of P6",
       "1:-2,1:-3,2:-4",
       3,
       -7,
       {{-3, "–"}, {-2, "G"}, {-2, "G"}}},
      {"Table 7 Row 10",
       "-2:1,1:3,2:4,3:4",
       4,
       7,
       {{1, "GG"}, {3, "GG"}, {2, "–"}, {1, "G"}}},
  };

  auto matches_up_to_rotation =
      [](const std::vector<int64_t>& incs,
         const std::vector<std::string>& words,
         const std::vector<std::pair<int64_t, std::string>>& exp) {
        if (exp.empty()) return true;
        if (incs.size() != exp.size() || words.size() != exp.size()) {
          return false;
        }
        size_t n = exp.size();
        for (size_t shift = 0; shift < n; ++shift) {
          bool match = true;
          for (size_t i = 0; i < n; ++i) {
            size_t j = (shift + i) % n;
            if (incs[j] != exp[i].first || words[j] != exp[i].second) {
              match = false;
              break;
            }
          }
          if (match) return true;
        }
        return false;
      };

  oss << "Table 3 & Table B.2 Front Solver Results (each word paired with "
         "increment to next row):\n";
  for (const auto& entry : pieces) {
    std::vector<Offset> offs =
        ParseOffsetList(entry.offsets_str, OffsetOrder::kRightFwd);
    FrontSpeedInfo sp = ComputeFrontSpeed(offs);
    FrontSolverResult fs = RunExactFrontSolver(offs, false);
    if (!sp.all_four_agree || fs.attractors.empty()) {
      all_ok = false;
      continue;
    }
    const auto& cyc = fs.attractors[0];
    Rational cyc_speed = Rational::Make(cyc.shift_p, cyc.period_q);
    bool front_ok =
        (cyc_speed == sp.speed_zero_of_h) && (cyc.period_q == entry.exp_q) &&
        (cyc.shift_p == entry.exp_p) && cyc.periodic_zone_all_decided &&
        matches_up_to_rotation(cyc.wall_increments, cyc.transition_words,
                               entry.exp_b2_cycle);
    all_ok = all_ok && front_ok;

    oss << "  - " << entry.name << ": s(P) = " << sp.speed_zero_of_h.ToString()
        << " (4-way agree=" << (sp.all_four_agree ? "yes" : "NO")
        << "), active=(" << sp.active_max_v.right << "," << sp.active_max_v.fwd
        << ") & (" << sp.active_min_w.right << "," << sp.active_min_w.fwd
        << "), q=" << cyc.period_q << ", p=" << cyc.shift_p << ", increments=[";
    for (size_t i = 0; i < cyc.wall_increments.size(); ++i) {
      if (i > 0) oss << ", ";
      oss << cyc.wall_increments[i];
    }
    oss << "], words=[";
    for (size_t i = 0; i < cyc.transition_words.size(); ++i) {
      if (i > 0) oss << ", ";
      oss << cyc.transition_words[i];
    }
    oss << "] (" << (front_ok ? "PASS" : "FAIL") << ")\n";
  }

  // 3. Corollary 4.2(c) example P+ = {(1,-2),(2,-1),(2,0),(3,2),(4,3)}
  {
    std::vector<Offset> ex =
        ParseOffsetList("1:-2,2:-1,2:0,3:2,4:3", OffsetOrder::kRightFwd);
    MonotoneRowResult mr = RunMonotoneRowDynamics(ex);
    bool ex_ok = (mr.speed_info.speed_zero_of_h == Rational{1, 5}) &&
                 (mr.speed_info.c_star == Rational{11, 5}) &&
                 (mr.mean_width == Rational{12, 5});
    all_ok = all_ok && ex_ok;
    oss << "\nCorollary 4.2(c) explicit example "
           "{(1,-2),(2,-1),(2,0),(3,2),(4,3)}:\n"
        << "  s = " << mr.speed_info.speed_zero_of_h.ToString()
        << ", c* = " << mr.speed_info.c_star.ToString()
        << ", mean width = " << mr.mean_width.ToString() << " ("
        << (ex_ok ? "PASS" : "FAIL") << ")\n";

    std::vector<Offset> p6 =
        ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd);
    MonotoneRowResult mr_p6 = RunMonotoneRowDynamics(p6);
    bool p6_mr_ok = (mr_p6.mean_width == Rational{2, 3}) &&
                    (mr_p6.speed_info.c_star == Rational{2, 3});
    all_ok = all_ok && p6_mr_ok;
    oss << "  P6 monotone cycle widths: [";
    for (size_t i = 0; i < mr_p6.cycle_widths.size(); ++i) {
      if (i > 0) oss << ", ";
      oss << mr_p6.cycle_widths[i];
    }
    oss << "], mean width = " << mr_p6.mean_width.ToString()
        << ", c* = " << mr_p6.speed_info.c_star.ToString() << "\n";
  }

  // 4. Problem 7.4(i): {(1,-2),(4,-4)} in branch mode
  {
    std::vector<Offset> p74 =
        ParseOffsetList("1:-2,4:-4", OffsetOrder::kRightFwd);
    FrontSpeedInfo sp = ComputeFrontSpeed(p74);
    FrontSolverResult fs =
        RunExactFrontSolver(p74, /*branch_on_undecided=*/true,
                            /*max_branches=*/512);
    bool all_move_at_s = !fs.attractors.empty();
    for (const auto& cyc : fs.attractors) {
      if (Rational::Make(cyc.shift_p, cyc.period_q) != sp.speed_zero_of_h) {
        all_move_at_s = false;
      }
    }
    bool p74_ok = (sp.speed_zero_of_h == Rational{-6, 5}) &&
                  (fs.attractors.size() == 4) && all_move_at_s;
    all_ok = all_ok && p74_ok;
    oss << "\nProblem 7.4(i) {(1,-2),(4,-4)} in branch mode:\n"
        << "  s(P) = " << sp.speed_zero_of_h.ToString()
        << ", distinct periodic states (up to cyclic shift) = "
        << fs.attractors.size()
        << ", all move at s(P) = " << (all_move_at_s ? "yes" : "NO") << " ("
        << (p74_ok ? "PASS" : "FAIL") << ")\n";
    for (size_t idx = 0; idx < fs.attractors.size(); ++idx) {
      const auto& cyc = fs.attractors[idx];
      oss << "    State " << (idx + 1) << ": q=" << cyc.period_q
          << ", p=" << cyc.shift_p << ", increments=[";
      for (size_t i = 0; i < cyc.wall_increments.size(); ++i) {
        if (i > 0) oss << ",";
        oss << cyc.wall_increments[i];
      }
      oss << "], words=[";
      for (size_t i = 0; i < cyc.transition_words.size(); ++i) {
        if (i > 0) oss << ",";
        oss << cyc.transition_words[i];
      }
      oss << "]\n";
    }

    // Also test {(1,2),(2,4)} width-1 undecided zone from x=(0,2), y=(1,3)
    std::vector<Offset> col_line =
        ParseOffsetList("1:2,2:4", OffsetOrder::kRightFwd);
    MonotoneRowResult mr_line =
        RunMonotoneRowDynamics(col_line, /*init_x=*/{0, 2}, /*init_y=*/{1, 3});
    oss << "  Problem 7.4(i) {(1,2),(2,4)} from x=(0,2), y=(1,3): "
        << "mean_width=" << mr_line.mean_width.ToString()
        << ", periodic_zone_is_gray="
        << (mr_line.periodic_zone_is_gray ? "true"
                                          : "false (undecided forever)")
        << "\n";
    all_ok = all_ok && !mr_line.periodic_zone_is_gray &&
             (mr_line.mean_width == Rational{1, 1});
  }

  // 5. 10,000 random §S3 patterns test for Cor 4.2(c) and Prob 7.4(i)
  {
    std::mt19937 rng(42);
    std::vector<Offset> all80;
    for (int a = -4; a <= 4; ++a) {
      for (int b = -4; b <= 4; ++b) {
        if (a != 0 || b != 0) all80.push_back({b, a});
      }
    }
    const int sizes[6] = {3, 4, 4, 5, 5, 6};
    int strict_ineq_cnt = 0;
    int gray_periodic_cnt = 0;
    int transient_undecided_cnt = 0;
    const int total_random = 10000;
    // Distinct outward parts P+ (offsets with right >= 1), overall and among
    // the patterns with strict inequality.
    std::set<std::vector<std::pair<int, int>>> distinct_p_plus;
    std::set<std::vector<std::pair<int, int>>> distinct_p_plus_strict;
    for (int iter = 0; iter < total_random; ++iter) {
      std::vector<Offset> pat;
      while (true) {
        pat.clear();
        int m = sizes[rng() % 6];
        std::vector<int> idx(80);
        std::iota(idx.begin(), idx.end(), 0);
        for (int i = 0; i < m; ++i) {
          int pick = i + (rng() % (80 - i));
          std::swap(idx[i], idx[pick]);
          pat.push_back(all80[idx[i]]);
        }
        bool has_odd = false, has_out = false;
        for (const Offset& o : pat) {
          if ((std::abs(o.right) + std::abs(o.fwd)) % 2 == 1) has_odd = true;
          if (o.right >= 1) has_out = true;
        }
        if (has_odd && has_out) break;
      }
      std::vector<std::pair<int, int>> p_plus;
      for (const Offset& o : pat) {
        if (o.right >= 1) p_plus.push_back({o.right, o.fwd});
      }
      std::sort(p_plus.begin(), p_plus.end());
      distinct_p_plus.insert(p_plus);
      MonotoneRowResult mr = RunMonotoneRowDynamics(pat);
      if (mr.mean_width > mr.speed_info.c_star) {
        ++strict_ineq_cnt;
        distinct_p_plus_strict.insert(p_plus);
      }
      if (mr.periodic_zone_is_gray) ++gray_periodic_cnt;
      FrontSolverResult fs = RunExactFrontSolver(pat, false);
      if (!fs.attractors.empty() &&
          fs.attractors[0].had_undecided_in_transient) {
        ++transient_undecided_cnt;
      }
    }
    oss << "\nCorollary 4.2(c) and Problem 7.4(i), 10,000 random §S3 "
           "patterns:\n"
        << "  - Distinct P+ (offsets with right >= 1) among the patterns: "
        << distinct_p_plus.size() << "\n"
        << "  - Strict inequality mean_width > c*: " << strict_ineq_cnt << " / "
        << total_random << " (" << distinct_p_plus_strict.size()
        << " distinct P+)\n"
        << "  - Gray periodic zone from sharp interface: " << gray_periodic_cnt
        << " / " << total_random << "\n"
        << "  - Undecided cells in transient: " << transient_undecided_cnt
        << " / " << total_random << " ("
        << (100.0 * transient_undecided_cnt / total_random) << "%)\n";
    all_ok = all_ok && (gray_periodic_cnt == total_random);
  }

  // 6. P6 attractor test (Section 4.2): 200 random mixed zones with every
  // undecided cell resolved to Black, and 50 with undecided cells resolved at
  // random.
  {
    std::mt19937 rng(12345);
    std::vector<Offset> p6_plus =
        ParseOffsetList("1:2,1:3,2:4", OffsetOrder::kRightFwd);
    int all_follow_223 = 0;
    std::map<int, int> walls_final, walls_period_max;
    for (int trial = 0; trial < 250; ++trial) {
      bool random_undecided = (trial >= 200);
      InfiniteRow r0{0, {}};
      InfiniteRow r1{0, {}};
      int len = 6 + (rng() % 12);
      for (int i = 0; i < len; ++i) {
        r0.word.push_back(rng() % 3);
        r1.word.push_back(rng() % 3);
      }
      r0.Canonicalize();
      r1.Canonicalize();
      std::vector<InfiniteRow> hist = {r0, r1};
      for (int step = 0; step < 300; ++step) {
        int k = static_cast<int>(hist.size());
        int64_t tmin =
            std::min(hist[k - 1].left_pos + 2, hist[k - 2].left_pos + 4);
        int64_t tmax =
            std::max(hist[k - 1].left_pos +
                         static_cast<int64_t>(hist[k - 1].word.size()) + 3,
                     hist[k - 2].left_pos +
                         static_cast<int64_t>(hist[k - 2].word.size()) + 4);
        std::vector<uint8_t> w;
        for (int64_t t = tmin; t < tmax; ++t) {
          uint8_t c = EvalPhi({hist[k - 1].At(t - 2), hist[k - 1].At(t - 3),
                               hist[k - 2].At(t - 4)});
          if (c == 3) {
            c = random_undecided ? ((rng() & 1) ? 1 : 2) : 1;
          }
          w.push_back(c);
        }
        InfiniteRow nr{tmin, std::move(w)};
        nr.Canonicalize();
        hist.push_back(std::move(nr));
      }
      // Verify that over the last 3 steps the configuration shifts by +7.
      // (Undecided cells are resolved as they arise, so none are counted.)
      int last = static_cast<int>(hist.size()) - 1;
      if (hist[last].word == hist[last - 3].word &&
          hist[last].left_pos - hist[last - 3].left_pos == 7) {
        ++all_follow_223;
      }
      // Walls of the limit configuration: colour changes between consecutive
      // non-gray cells (B to the left, R to the right, so an odd number), in
      // the final row and as the maximum over the last 3 rows (one period).
      auto walls = [](const InfiniteRow& row) {
        uint8_t last_c = 1;
        int n = 0;
        for (uint8_t c : row.word) {
          if ((c == 1 || c == 2) && c != last_c) {
            ++n;
            last_c = c;
          }
        }
        return n + (last_c != 2 ? 1 : 0);
      };
      ++walls_final[walls(hist[last])];
      ++walls_period_max[std::max(
          {walls(hist[last]), walls(hist[last - 1]), walls(hist[last - 2])})];
    }
    auto format_hist = [](const std::map<int, int>& h) {
      std::string s;
      for (const auto& [w, cnt] : h) {
        s += (s.empty() ? "" : ", ") + std::to_string(w) + ": " +
             std::to_string(cnt);
      }
      return s;
    };
    oss << "\nP6 attractor test (200 random mixed zones + 50 random "
           "undecided): "
        << all_follow_223
        << " / 250 follow the 2,2,3 (shift 7 per 3 shells) orbit\n"
        << "  - Walls of the limit configuration, maximum over the 3 rows of "
           "the period (the convention of §4.2 and §S3): "
        << format_hist(walls_period_max) << "\n"
        << "  - Walls in the final row only: " << format_hist(walls_final)
        << "\n";
    // The counts quoted in §4.2 and §S3 (period maximum) and, for reference,
    // the final-row counts.
    const std::map<int, int> kPeriodMax = {{1, 103}, {3, 116}, {5, 30}, {7, 1}};
    const std::map<int, int> kFinalRow = {{1, 103}, {3, 117}, {5, 29}, {7, 1}};
    all_ok = all_ok && (all_follow_223 == 250) &&
             (walls_period_max == kPeriodMax) && (walls_final == kFinalRow);
  }

  if (report) *report = oss.str();
  return all_ok;
}

// =============================================================================
// Theorem 5.5 certificate and its verification (Appendix A.2, Table A.1,
// Corollary 5.6) and Corollary 5.2 for K_in
// =============================================================================

namespace {

// Table 5 of the paper: the 23 non-trivial cells of each 60-cell corner window
// Z_e(k) = [c_e(k) - 29, c_e(k) + 30], consisting of 19 cells at end-distance
// 18..0 on side e followed by 4 cells at start-distance 1..4 on side (e+1)%4.
constexpr const char* kTable5End19[4][3] = {
    // NE (e = 0, E -> N)
    {"BBBGBBGBGGBBRRBRRBR", "BBBBRBBBBRRBBRRBRRB", "BBBBBRBBBBGRGBRRBRR"},
    // NW (e = 1, N -> W)
    {"RRGGRRRBGRRGRBGGGGB", "GRRRBRGRBRRRBRBRBRB", "RBRRRGGBRGRRGBRBRBR"},
    // SW (e = 2, W -> S)
    {"BBBBBRBBBBBBBBBGRRB", "BBBBBBRBBBBBBGGBBRR", "BBBBGBBGBBBBBBRRGBR"},
    // SE (e = 3, S -> E')
    {"RRRRRRRRRRBRRRBRBRG", "RRRRRRRRGRRGRRGBRBR", "RRRRRRRRRBRRRGRBGRB"},
};

constexpr const char* kTable5Start4[4][3] = {
    {"GRGR", "RGRR", "RRGR"},  // NE
    {"BBGB", "GBGB", "BGBB"},  // NW
    {"RGRG", "RRGG", "BRGR"},  // SW
    {"BBBG", "BGBG", "RBGB"},  // SE
};

inline uint8_t SideColor(int side_e) {
  return (side_e == 0 || side_e == 2) ? 1 : 2;  // 1=Black (E,W), 2=Red (N,S)
}

void BuildWindowFromTable5(int side_e, int k_mod_3, uint8_t out_win[60]) {
  uint8_t cur_side_col = SideColor(side_e);
  uint8_t next_side_col = SideColor((side_e + 1) & 3);
  // Indices 0..10: end-distance 29..19 on side e
  for (int i = 0; i < 11; ++i) out_win[i] = cur_side_col;
  // Indices 11..29: end-distance 18..0 on side e (19 cells)
  for (int i = 0; i < 19; ++i) {
    out_win[11 + i] = CharToColor(kTable5End19[side_e][k_mod_3][i]);
  }
  // Indices 30..33: start-distance 1..4 on next side (4 cells)
  for (int i = 0; i < 4; ++i) {
    out_win[30 + i] = CharToColor(kTable5Start4[side_e][k_mod_3][i]);
  }
  // Indices 34..59: start-distance 5..30 on next side (26 cells)
  for (int i = 0; i < 26; ++i) out_win[34 + i] = next_side_col;
}

// Populates c_hat[0..limit_n-1] using ONLY the certificate `cert`.
void PopulateCHatFromCertificate(const KfwdCertificate& cert, int64_t max_k,
                                 std::vector<uint8_t>* c_hat) {
  int64_t total_n = (2 * max_k + 1) * (2 * max_k + 1);
  c_hat->assign(total_n, 0);
  const int64_t init_len =
      std::min<int64_t>(total_n, cert.initial_colors.size());
  for (int64_t i = 0; i < init_len; ++i) {
    (*c_hat)[i] = cert.initial_colors[i];
  }
  for (int64_t k = 30; k <= max_k; ++k) {
    int64_t base = (2 * k - 1) * (2 * k - 1);
    int r = static_cast<int>(k % 3);
    for (int e = 0; e < 4; ++e) {
      int64_t side_start = base + 2 * k * e;
      int64_t corner_idx = side_start + 2 * k - 1;
      // Interior I_e(k): [side_start + 30, corner_idx - 30]
      uint8_t scol = SideColor(e);
      int64_t int_start = side_start + 30;
      int64_t int_end = corner_idx - 30;
      for (int64_t idx = int_start; idx <= int_end && idx < total_n; ++idx) {
        (*c_hat)[idx] = scol;
      }
      // Corner window Z_e(k): [corner_idx - 29, corner_idx + 30]
      int64_t win_start = corner_idx - 29;
      for (int w = 0; w < 60; ++w) {
        if (win_start + w < total_n) {
          (*c_hat)[win_start + w] = cert.windows[e][r][w];
        }
      }
    }
  }
}

// Computes the attackers Att(m) of spiral index m for K_fwd under the null
// seed A(0) = empty.
void GetKfwdAttackers(int64_t m, const Vec2 rot[4][4],
                      std::vector<int64_t>* attackers) {
  attackers->clear();
  int64_t mx, my, mk;
  int mdir;
  SpiralIndexToCoords(m, mx, my, mdir, mk, 4);
  for (int dx = -2; dx <= 2; ++dx) {
    for (int dy = -2; dy <= 2; ++dy) {
      if (std::abs(dx) + std::abs(dy) != 3) continue;
      int64_t nx = mx + dx;
      int64_t ny = my + dy;
      if (nx == 0 && ny == 0) continue;  // Null seed at origin casts no attacks
      int64_t n = CoordsToSpiralIndex(nx, ny);
      int64_t tx, ty, tk;
      int ndir;
      SpiralIndexToCoords(n, tx, ty, ndir, tk, 4);
      for (int i = 0; i < 4; ++i) {
        if (nx + rot[ndir][i].dx == mx && ny + rot[ndir][i].dy == my) {
          attackers->push_back(n);
          break;
        }
      }
    }
  }
}

}  // namespace

KfwdCertificate BuildKfwdCertificate() {
  KfwdCertificate cert{};
  const std::vector<Offset> kfwd =
      ParseOffsetList("-1:2,1:2,-2:1,2:1", OffsetOrder::kRightFwd);
  CropWindow crop_req{-35, 35, -35, 35, {}};
  AnalysisResult res = RunStreamingBandAnalysis(35, kfwd, 4, {}, crop_req);
  const int64_t w = res.crop.width();

  cert.initial_colors.resize(3511);
  for (int64_t n = 0; n < 3511; ++n) {
    int64_t x, y, k;
    int dir;
    SpiralIndexToCoords(n, x, y, dir, k, 4);
    cert.initial_colors[n] = res.crop.pixels[(35 - y) * w + (x + 35)];
  }
  for (int e = 0; e < 4; ++e) {
    for (int r = 0; r < 3; ++r) {
      BuildWindowFromTable5(e, r, cert.windows[e][r]);
    }
  }
  return cert;
}

bool WriteKfwdCertificateFile(const KfwdCertificate& cert,
                              const std::string& filepath) {
  std::ofstream out(filepath);
  if (!out.is_open()) return false;
  out << "# Theorem 5.5 Certificate for Forward Knight K_fwd under Null Seed "
         "A(0) = empty\n";
  out << "# First 3,511 spiral indices (shells < 30 plus first 30 cells of "
         "shell 30)\n";
  out << "INITIAL_3511\n";
  for (size_t i = 0; i < cert.initial_colors.size(); ++i) {
    out << ColorToChar(cert.initial_colors[i]);
    if ((i + 1) % 80 == 0 || i + 1 == cert.initial_colors.size()) out << "\n";
  }
  out << "# Twelve 60-letter corner window words Z_e(k) for e in 0..3, k mod 3 "
         "in 0..2\n";
  for (int e = 0; e < 4; ++e) {
    for (int r = 0; r < 3; ++r) {
      out << "WINDOW " << e << " " << r << " ";
      for (int i = 0; i < 60; ++i) {
        out << ColorToChar(cert.windows[e][r][i]);
      }
      out << "\n";
    }
  }
  return true;
}

bool ReadKfwdCertificateFile(const std::string& filepath, KfwdCertificate* cert,
                             std::string* error) {
  std::ifstream in(filepath);
  if (!in.is_open()) {
    if (error) *error = "Cannot open certificate file: " + filepath;
    return false;
  }
  cert->initial_colors.clear();
  bool reading_initial = false;
  bool seen_window[4][3] = {{false}};
  int windows_read = 0;
  std::string line;
  int line_no = 0;
  while (std::getline(in, line)) {
    ++line_no;
    // Accept CRLF line ends.
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty() || line[0] == '#') continue;
    if (line == "INITIAL_3511") {
      reading_initial = true;
      continue;
    }
    if (line.rfind("WINDOW ", 0) == 0) {
      reading_initial = false;
      std::istringstream iss(line);
      std::string tag, word;
      int e = -1, r = -1;
      if (!(iss >> tag >> e >> r >> word) || e < 0 || e > 3 || r < 0 || r > 2 ||
          word.size() != 60) {
        if (error) *error = "Malformed WINDOW line: " + line;
        return false;
      }
      if (seen_window[e][r]) {
        if (error) *error = "Duplicate WINDOW line: " + line;
        return false;
      }
      for (int i = 0; i < 60; ++i) {
        if (word[i] != 'B' && word[i] != 'R' && word[i] != 'G') {
          if (error) {
            *error = "Invalid character '" + std::string(1, word[i]) +
                     "' (only B, R and G are allowed) in WINDOW word at line " +
                     std::to_string(line_no) + ": " + line;
          }
          return false;
        }
      }
      seen_window[e][r] = true;
      for (int i = 0; i < 60; ++i) {
        cert->windows[e][r][i] = CharToColor(word[i]);
      }
      ++windows_read;
      continue;
    }
    if (!reading_initial) {
      if (error) {
        *error = "Unexpected line " + std::to_string(line_no) +
                 " outside the INITIAL_3511 block: " + line;
      }
      return false;
    }
    for (char ch : line) {
      if (ch != 'B' && ch != 'R' && ch != 'G') {
        if (error) {
          *error = "Invalid character '" + std::string(1, ch) +
                   "' (only B, R and G are allowed) in the INITIAL_3511 "
                   "block at line " +
                   std::to_string(line_no) + ": " + line;
        }
        return false;
      }
      cert->initial_colors.push_back(CharToColor(ch));
    }
  }
  if (cert->initial_colors.size() != 3511 || windows_read != 12) {
    if (error) {
      *error = "Incomplete certificate: got " +
               std::to_string(cert->initial_colors.size()) +
               " initial cells and " + std::to_string(windows_read) +
               " windows";
    }
    return false;
  }
  return true;
}

namespace {

// One round of the Corollary 5.6(d) event list of shell k: a round t in which
// the Black pointer b_t or the Red pointer r_t lies in a corner window Z_e(k)
// of shell k, or in which a pointer jumps over a whole interior I_e(k).
struct Cor56dRound {
  // Per player (0 = Black, 1 = Red): side e of the window Z_e(k) holding the
  // pointer (-1 if none) and the pointer's offset from the corner c_e(k), and
  // side e of the interior I_e(k) jumped over in this round (-1 if none).
  int window_e[2] = {-1, -1};
  int64_t corner_rel[2] = {0, 0};
  int jump_e[2] = {-1, -1};
  bool red_leads = false;  // r_t > b_t
  int64_t gap = 0;         // |b_t - r_t|
  int64_t round = 0;       // t (not part of the event)

  // Same event, ignoring the gap.
  bool SameEvent(const Cor56dRound& o) const {
    for (int p = 0; p < 2; ++p) {
      if (window_e[p] != o.window_e[p] || corner_rel[p] != o.corner_rel[p] ||
          jump_e[p] != o.jump_e[p]) {
        return false;
      }
    }
    return red_leads == o.red_leads;
  }
};

// Corollary 5.6(d) on the corner windows Z_e(k) = [c_e(k) - 29,
// c_e(k) + 30] of the paper, c_e(k) = (2k - 1)^2 + 2k(e + 1) - 1 (Z_3(k) runs
// 30 cells into shell k + 1), with interiors I_e(k) = [(2k - 1)^2 + 2ke + 30,
// c_e(k) - 30]. Each pointer walks the interiors of its own color one cell
// per round and jumps over those of the other color, so the round-end gap
// |b_t - r_t| can change only in a round in which a pointer lies in a window
// or jumps over an interior. For every shell k in [41, max_check_k] these
// rounds are listed in order with their event (player, window side and
// corner-relative position, interior jumped over, leading player) and gap.
// For each residue r = k mod 3 the check finds the smallest k* such that the
// list of shell k equals that of shell k + 3 with every gap grown by 1 or 5,
// each round by the same amount for all k* <= k <= max_check_k - 3 (so each
// gap follows an affine law (s k + b) / 3 with s in {1, 5}). It passes if k*
// is expected_kstar[r], the top law is (5k - c) / 3 with c = 9, 8, 10, the
// top law exceeds every other law for all k >= 13 (closed form), and it is
// the largest gap of every shell k >= k*.
void VerifyKfwdCorollary56dEventLaws(const std::vector<int64_t>& pref_b,
                                     const std::vector<int64_t>& pref_r,
                                     const std::vector<int64_t>& b_indices,
                                     const std::vector<int64_t>& r_indices,
                                     size_t num_rounds, int64_t max_check_k,
                                     const int64_t expected_kstar[3],
                                     KfwdVerificationResult* res,
                                     std::ostringstream* oss) {
  res->cor56d_event_laws_ok = true;
  constexpr int64_t kMinK = 41;
  const int64_t need_k =
      std::max({expected_kstar[0], expected_kstar[1], expected_kstar[2]}) + 3;
  if (max_check_k < need_k) {
    *oss << "Corollary 5.6(d) round-event laws: skipped (needs max_k >= "
         << need_k << ")\n";
    return;
  }
  const std::vector<int64_t>* pref[2] = {&pref_b, &pref_r};
  const std::vector<int64_t>* pos[2] = {&b_indices, &r_indices};

  // Event rounds of every shell k in [41, max_check_k].
  bool rounds_in_range = true;
  std::vector<std::vector<Cor56dRound>> shell_rounds(max_check_k + 1);
  std::vector<int64_t> rounds;
  std::vector<std::pair<int64_t, int>> jumps[2];  // (round, interior side)
  for (int64_t k = kMinK; k <= max_check_k; ++k) {
    const int64_t base = (2 * k - 1) * (2 * k - 1);
    int64_t corner[4];
    rounds.clear();
    jumps[0].clear();
    jumps[1].clear();
    for (int e = 0; e < 4; ++e) {
      corner[e] = base + 2 * k * (e + 1) - 1;
      const int64_t z0 = corner[e] - 29;
      const int64_t z1 = corner[e] + 30;
      const int64_t i0 = base + 2 * k * e + 30;
      const int64_t i1 = corner[e] - 30;
      for (int p = 0; p < 2; ++p) {
        // Player p places on Z_e(k) in rounds pref[z0] .. pref[z1 + 1] - 1.
        for (int64_t t = (*pref[p])[z0]; t < (*pref[p])[z1 + 1]; ++t) {
          rounds.push_back(t);
        }
        // Its first placement at or after i0 jumps over I_e(k) iff it lies
        // beyond i1.
        const int64_t t = (*pref[p])[i0];
        if (t < static_cast<int64_t>(pos[p]->size()) && (*pos[p])[t] > i1) {
          jumps[p].push_back({t, e});
          rounds.push_back(t);
        }
      }
    }
    std::sort(rounds.begin(), rounds.end());
    rounds.erase(std::unique(rounds.begin(), rounds.end()), rounds.end());
    for (int64_t t : rounds) {
      if (t >= static_cast<int64_t>(num_rounds)) {
        rounds_in_range = false;
        break;
      }
      Cor56dRound ev;
      const int64_t at[2] = {b_indices[t], r_indices[t]};
      for (int p = 0; p < 2; ++p) {
        for (int e = 0; e < 4; ++e) {
          if (at[p] >= corner[e] - 29 && at[p] <= corner[e] + 30) {
            ev.window_e[p] = e;
            ev.corner_rel[p] = at[p] - corner[e];
          }
        }
        for (const auto& [jump_t, jump_e] : jumps[p]) {
          if (jump_t == t) ev.jump_e[p] = jump_e;
        }
      }
      ev.red_leads = at[1] > at[0];
      ev.gap = std::abs(at[0] - at[1]);
      ev.round = t;
      shell_rounds[k].push_back(ev);
    }
  }

  // agrees[k]: shells k and k + 3 have the same events and every gap grows by
  // 1 or 5 (growth[k][i] for the i-th round).
  std::vector<char> agrees(max_check_k + 1, 0);
  std::vector<std::vector<int>> growth(max_check_k + 1);
  for (int64_t k = kMinK; k + 3 <= max_check_k; ++k) {
    const std::vector<Cor56dRound>& cur = shell_rounds[k];
    const std::vector<Cor56dRound>& nxt = shell_rounds[k + 3];
    if (cur.empty() || cur.size() != nxt.size()) continue;
    bool same = true;
    growth[k].resize(cur.size());
    for (size_t i = 0; i < cur.size() && same; ++i) {
      const int64_t d = nxt[i].gap - cur[i].gap;
      same = cur[i].SameEvent(nxt[i]) && (d == 1 || d == 5);
      growth[k][i] = static_cast<int>(d);
    }
    agrees[k] = same ? 1 : 0;
  }

  const int64_t kExpTopC[3] = {9, 8, 10};  // top law (5k - c) / 3
  bool kstar_ok = true, laws_ok = true, top_dominates = true, top_is_max = true;
  bool offsets_affine = true, crossings_below_kstar = true;
  int64_t dominates_from[3] = {0, 0, 0};
  for (int r = 0; r < 3; ++r) {
    int64_t top = max_check_k - 3;
    while (top % 3 != r) --top;
    int64_t kstar = -1;
    if (agrees[top]) {
      kstar = top;
      while (kstar - 3 >= kMinK && agrees[kstar - 3] &&
             growth[kstar - 3] == growth[top]) {
        kstar -= 3;
      }
    }
    res->cor56d_kstar[r] = kstar;
    if (kstar != expected_kstar[r]) kstar_ok = false;
    if (kstar < 0) {
      laws_ok = false;
      continue;
    }
    res->cor56d_rounds[r] = static_cast<int>(shell_rounds[kstar].size());
    if (kstar - 3 >= kMinK) {
      res->cor56d_rounds_before_kstar[r] =
          static_cast<int>(shell_rounds[kstar - 3].size());
    }
    // Laws 3 * gap_i(k) = s_i * k + b_i for k >= k*, k = r (mod 3).
    std::set<std::pair<int64_t, int64_t>> laws;
    for (size_t i = 0; i < shell_rounds[kstar].size(); ++i) {
      const int64_t s = growth[top][i];
      laws.insert({s, 3 * shell_rounds[kstar][i].gap - s * kstar});
    }
    res->cor56d_distinct_laws[r] = static_cast<int>(laws.size());
    const std::pair<int64_t, int64_t> top_law = *laws.rbegin();
    res->cor56d_top_law_c[r] = -top_law.second;
    if (top_law.first != 5 || -top_law.second != kExpTopC[r]) laws_ok = false;
    // Smallest k from which the top law exceeds every other law: a law with
    // the same slope has a smaller intercept, and one with slope 1 is
    // exceeded iff 4k > b - b_top.
    int64_t from_k = 1;
    for (const auto& law : laws) {
      if (law.first == top_law.first) continue;
      const int64_t ds = top_law.first - law.first;
      const int64_t db = law.second - top_law.second;
      if (db >= 0) from_k = std::max(from_k, db / ds + 1);
    }
    dominates_from[r] = from_k;
    if (from_k > 13) top_dominates = false;
    // The top law is the largest gap of every shell k >= k*.
    for (int64_t k = kstar; k <= max_check_k; k += 3) {
      int64_t max_gap = 0;
      for (const Cor56dRound& ev : shell_rounds[k]) {
        max_gap = std::max(max_gap, ev.gap);
      }
      if (3 * max_gap != top_law.first * k + top_law.second) top_is_max = false;
    }
    // From k* on, the round of each event counted from the first event of the
    // shell is affine in k, o_i(k) = o_i(k*) + d_i (k - k*) / 3. Two events can
    // change order only where their offsets meet, so if every such k lies
    // below k*, the list of events is the same for every k >= k*, beyond the
    // shells checked here.
    const std::vector<Cor56dRound>& at_kstar = shell_rounds[kstar];
    const std::vector<Cor56dRound>& at_next = shell_rounds[kstar + 3];
    const size_t n_ev = at_kstar.size();
    std::vector<int64_t> off0(n_ev), doff(n_ev);
    for (size_t i = 0; i < n_ev; ++i) {
      off0[i] = at_kstar[i].round - at_kstar[0].round;
      doff[i] = (at_next[i].round - at_next[0].round) - off0[i];
    }
    for (int64_t k = kstar; k <= max_check_k; k += 3) {
      const std::vector<Cor56dRound>& cur = shell_rounds[k];
      if (cur.size() != n_ev) {
        offsets_affine = false;
        break;
      }
      for (size_t i = 0; i < n_ev; ++i) {
        if (cur[i].round - cur[0].round !=
            off0[i] + doff[i] * (k - kstar) / 3) {
          offsets_affine = false;
        }
      }
    }
    double largest = -1e300;
    for (size_t i = 0; i < n_ev; ++i) {
      for (size_t j = i + 1; j < n_ev; ++j) {
        if (doff[i] == doff[j]) continue;  // Parallel: the order never changes.
        largest =
            std::max(largest, static_cast<double>(kstar) -
                                  3.0 * static_cast<double>(off0[i] - off0[j]) /
                                      static_cast<double>(doff[i] - doff[j]));
      }
    }
    res->cor56d_largest_crossing[r] = largest;
    if (!(largest < static_cast<double>(kstar))) crossings_below_kstar = false;
  }
  res->cor56d_event_laws_ok = rounds_in_range && kstar_ok && laws_ok &&
                              top_dominates && top_is_max && offsets_affine &&
                              crossings_below_kstar;

  const int64_t* ks = res->cor56d_kstar;
  *oss << "Corollary 5.6(d) round events on the windows Z_e(k) = "
          "[c_e(k) - 29, c_e(k) + 30], k = 41.."
       << max_check_k
       << ": shells k and k + 3 have the same rounds with a pointer in a "
          "window or jumping over an interior ("
       << res->cor56d_rounds[0] << "/" << res->cor56d_rounds[1] << "/"
       << res->cor56d_rounds[2]
       << " rounds for k = 0/1/2 mod 3), every gap grown by the same 1 or 5, "
          "from k = "
       << ks[0] << "/" << ks[1] << "/" << ks[2]
       << " (= the SE (ii) margin crossing), not from k = " << ks[0] - 3 << "/"
       << ks[1] - 3 << "/" << ks[2] - 3 << " ("
       << res->cor56d_rounds_before_kstar[0] << "/"
       << res->cor56d_rounds_before_kstar[1] << "/"
       << res->cor56d_rounds_before_kstar[2]
       << " rounds): " << ((rounds_in_range && kstar_ok) ? "PASS" : "FAIL")
       << "\n";
  *oss << "Corollary 5.6(d) laws 3 * gap = s * k + b, s in {1, 5}: "
       << res->cor56d_distinct_laws[0] << "/" << res->cor56d_distinct_laws[1]
       << "/" << res->cor56d_distinct_laws[2]
       << " distinct; top law (5k - c)/3 with c = " << res->cor56d_top_law_c[0]
       << "/" << res->cor56d_top_law_c[1] << "/" << res->cor56d_top_law_c[2]
       << " exceeds every other law from k = " << dominates_from[0] << "/"
       << dominates_from[1] << "/" << dominates_from[2]
       << " (closed form; all k >= 13 required) and is the largest gap of "
          "every shell from k*: "
       << ((laws_ok && top_dominates && top_is_max) ? "PASS" : "FAIL") << "\n";
  auto fmt = [](double x) {
    std::ostringstream o;
    o << std::fixed << std::setprecision(2) << x;
    return o.str();
  };
  const double* xc = res->cor56d_largest_crossing;
  *oss << "Corollary 5.6(d) event rounds, counted from the first event of each "
          "shell, are "
          "affine in k from k* (checked to k = "
       << max_check_k << "); the largest k at which two of them meet is "
       << fmt(xc[0]) << "/" << fmt(xc[1]) << "/" << fmt(xc[2])
       << ", below k*, so the list of events is the same for every k >= k*: "
       << ((offsets_affine && crossings_below_kstar) ? "PASS" : "FAIL") << "\n";
}

// One round of the joint event list J(k) of Corollary 5.6(d): a round in which
// a pointer lies in one of the six windows W_0 = Z_3(k - 1), W_1 = Z_0(k),
// ..., W_4 = Z_3(k), W_5 = Z_0(k + 1), or jumps over one of the five
// interiors J_0 = I_0(k), J_1 = I_1(k), ..., J_3 = I_3(k), J_4 = I_0(k + 1)
// (J_j lies between W_j and W_{j + 1}).
struct Cor56dJointRound {
  // Per player (0 = Black, 1 = Red): zone of the pointer (2w in W_w, 2j + 1 in
  // J_j, -1 before W_0, 11 after W_5), its offset from the corner of its
  // window (0 outside the windows), and the interior J_j it jumps over in
  // this round (-1 if none).
  int8_t zone[2] = {-1, -1};
  int8_t jump_j[2] = {-1, -1};
  int32_t corner_rel[2] = {0, 0};
  bool red_leads = false;  // r_t > b_t
  int64_t gap = 0;         // |b_t - r_t|
  int64_t round = 0;       // t (not part of the event)

  // Same event, ignoring the gap.
  bool SameEvent(const Cor56dJointRound& o) const {
    for (int p = 0; p < 2; ++p) {
      if (zone[p] != o.zone[p] || jump_j[p] != o.jump_j[p] ||
          corner_rel[p] != o.corner_rel[p]) {
        return false;
      }
    }
    return red_leads == o.red_leads;
  }

  // Shell of the trailing placement min(b_t, r_t), relative to k. Shells
  // change only inside W_0 and W_4: c_3(k - 1) is the last index of shell
  // k - 1 and c_3(k) that of shell k.
  int TrailerShell() const {
    const int q = red_leads ? 0 : 1;
    if (zone[q] < 0) return -1;
    if (zone[q] == 0) return corner_rel[q] <= 0 ? -1 : 0;
    if (zone[q] < 8) return 0;
    if (zone[q] == 8) return corner_rel[q] <= 0 ? 0 : 1;
    return 1;
  }
};

// Corollary 5.6(d) on the joint event lists J(k), 42 <= k <= max_check_k - 1.
// In a round in which no pointer lies in a window or jumps over an interior,
// both pointers walk interiors of their own colors, so the gap |b_t - r_t|
// and the shell of the trailing placement stay as they were. A round whose
// trailing placement lies in shell k therefore has the gap of the last event
// round of J(k) before it, and the largest gap of shell k is the largest gap
// among the rounds of J(k) whose trailing placement lies in shell k (both
// pointers of such a round lie in J(k), since the gap is less than 2k).
// For each residue r = k mod 3 the check finds the smallest k* from which the
// list of J(k) equals that of J(k + 3) (pointer zones, window offsets, jumps,
// leading player) with every gap grown by the same 1 or 5, up to
// max_check_k - 1. It checks that the rounds of J(k), counted from its first
// round, are affine in k from k*, and computes the largest k at which two of
// them meet: if it lies below k*, the order of the events, and with it the
// list of J(k) with its affine gap laws, is the same for every k >= k*. It
// passes if, in addition, the largest gap among the rounds whose trailing
// placement lies in shell k follows the law (5k - c) / 3, c = top_law_c[r],
// which exceeds the laws of all other such rounds for every k >= k* (closed
// form), and agrees with the direct computation max_shell_gap[k].
void VerifyKfwdCorollary56dJointEvents(
    const std::vector<int64_t>& pref_b, const std::vector<int64_t>& pref_r,
    const std::vector<int64_t>& b_indices,
    const std::vector<int64_t>& r_indices, size_t num_rounds,
    int64_t max_check_k, const std::vector<int64_t>& max_shell_gap,
    const int64_t top_law_c[3], KfwdVerificationResult* res,
    std::ostringstream* oss) {
  res->cor56d_joint_ok = false;
  constexpr int64_t kMinK = 42;
  const int64_t last_k = max_check_k - 1;  // J(k) reaches Z_0(k + 1).
  if (last_k < kMinK + 12) {
    *oss << "Corollary 5.6(d) joint event lists: skipped (max_k too "
            "small)\n";
    return;
  }
  const std::vector<int64_t>* pref[2] = {&pref_b, &pref_r};
  const std::vector<int64_t>* pos[2] = {&b_indices, &r_indices};

  bool rounds_in_range = true;
  std::vector<std::vector<Cor56dJointRound>> lists(last_k + 1);
  std::vector<int64_t> rounds;
  std::vector<std::pair<int64_t, int>> jumps[2];  // (round, interior j)
  for (int64_t k = kMinK; k <= last_k; ++k) {
    // Corners of W_0, ..., W_5.
    int64_t wc[6];
    wc[0] = (2 * k - 1) * (2 * k - 1) - 1;
    for (int e = 0; e < 4; ++e) {
      wc[e + 1] = (2 * k - 1) * (2 * k - 1) + 2 * k * (e + 1) - 1;
    }
    wc[5] = (2 * k + 1) * (2 * k + 1) + 2 * (k + 1) - 1;
    rounds.clear();
    jumps[0].clear();
    jumps[1].clear();
    for (int p = 0; p < 2; ++p) {
      for (int w = 0; w < 6; ++w) {
        for (int64_t t = (*pref[p])[wc[w] - 29]; t < (*pref[p])[wc[w] + 31];
             ++t) {
          rounds.push_back(t);
        }
      }
      for (int j = 0; j < 5; ++j) {
        const int64_t t = (*pref[p])[wc[j] + 31];
        if (t < static_cast<int64_t>(pos[p]->size()) &&
            (*pos[p])[t] > wc[j + 1] - 30) {
          jumps[p].push_back({t, j});
          rounds.push_back(t);
        }
      }
    }
    std::sort(rounds.begin(), rounds.end());
    rounds.erase(std::unique(rounds.begin(), rounds.end()), rounds.end());
    for (int64_t t : rounds) {
      if (t >= static_cast<int64_t>(num_rounds)) {
        rounds_in_range = false;
        break;
      }
      Cor56dJointRound ev;
      const int64_t at[2] = {b_indices[t], r_indices[t]};
      for (int p = 0; p < 2; ++p) {
        if (at[p] < wc[0] - 29) {
          ev.zone[p] = -1;
        } else if (at[p] > wc[5] + 30) {
          ev.zone[p] = 11;
        } else {
          for (int w = 0; w < 6; ++w) {
            if (at[p] >= wc[w] - 29 && at[p] <= wc[w] + 30) {
              ev.zone[p] = static_cast<int8_t>(2 * w);
              ev.corner_rel[p] = static_cast<int32_t>(at[p] - wc[w]);
            } else if (w < 5 && at[p] > wc[w] + 30 && at[p] < wc[w + 1] - 29) {
              ev.zone[p] = static_cast<int8_t>(2 * w + 1);
            }
          }
        }
        for (const auto& [jump_t, j] : jumps[p]) {
          if (jump_t == t) ev.jump_j[p] = static_cast<int8_t>(j);
        }
      }
      ev.red_leads = at[1] > at[0];
      ev.gap = std::abs(at[0] - at[1]);
      ev.round = t;
      lists[k].push_back(ev);
    }
  }

  // agrees[k]: J(k) and J(k + 3) have the same events and every gap grows by
  // 1 or 5 (growth[k][i] for the i-th round).
  std::vector<char> agrees(last_k + 1, 0);
  std::vector<std::vector<int>> growth(last_k + 1);
  for (int64_t k = kMinK; k + 3 <= last_k; ++k) {
    const std::vector<Cor56dJointRound>& cur = lists[k];
    const std::vector<Cor56dJointRound>& nxt = lists[k + 3];
    if (cur.empty() || cur.size() != nxt.size()) continue;
    bool same = true;
    growth[k].resize(cur.size());
    for (size_t i = 0; i < cur.size() && same; ++i) {
      const int64_t d = nxt[i].gap - cur[i].gap;
      same = cur[i].SameEvent(nxt[i]) && (d == 1 || d == 5);
      growth[k][i] = static_cast<int>(d);
    }
    agrees[k] = same ? 1 : 0;
  }

  bool kstar_ok = true, offsets_affine = true, crossings_below_kstar = true;
  bool top_ok = true, top_dominates = true, matches_direct = true;
  for (int r = 0; r < 3; ++r) {
    int64_t top = last_k - 3;
    while (top % 3 != r) --top;
    int64_t kstar = -1;
    if (agrees[top]) {
      kstar = top;
      while (kstar - 3 >= kMinK && agrees[kstar - 3] &&
             growth[kstar - 3] == growth[top]) {
        kstar -= 3;
      }
    }
    res->cor56d_joint_kstar[r] = kstar;
    if (kstar < 0) {
      kstar_ok = false;
      continue;
    }
    const std::vector<Cor56dJointRound>& at_kstar = lists[kstar];
    const std::vector<Cor56dJointRound>& at_next = lists[kstar + 3];
    const size_t n_ev = at_kstar.size();
    res->cor56d_joint_rounds[r] = static_cast<int>(n_ev);

    // Rounds counted from the first round of J(k): affine in k from k*.
    std::vector<int64_t> off0(n_ev), doff(n_ev);
    for (size_t i = 0; i < n_ev; ++i) {
      off0[i] = at_kstar[i].round - at_kstar[0].round;
      doff[i] = (at_next[i].round - at_next[0].round) - off0[i];
    }
    for (int64_t k = kstar; k <= last_k; k += 3) {
      const std::vector<Cor56dJointRound>& cur = lists[k];
      if (cur.size() != n_ev) {
        offsets_affine = false;
        break;
      }
      for (size_t i = 0; i < n_ev; ++i) {
        if (cur[i].round - cur[0].round !=
            off0[i] + doff[i] * (k - kstar) / 3) {
          offsets_affine = false;
        }
      }
    }
    double largest = -1e300;
    for (size_t i = 0; i < n_ev; ++i) {
      for (size_t j = i + 1; j < n_ev; ++j) {
        if (doff[i] == doff[j]) continue;  // Parallel: the order never changes.
        largest =
            std::max(largest, static_cast<double>(kstar) -
                                  3.0 * static_cast<double>(off0[i] - off0[j]) /
                                      static_cast<double>(doff[i] - doff[j]));
      }
    }
    res->cor56d_joint_largest_crossing[r] = largest;
    if (!(largest < static_cast<double>(kstar))) crossings_below_kstar = false;

    // Laws 3 * gap = s * k + b of the rounds whose trailing placement lies in
    // shell k; the largest must be (5k - c) / 3 and exceed all others from k*.
    std::set<std::pair<int64_t, int64_t>> laws;
    for (size_t i = 0; i < n_ev; ++i) {
      if (at_kstar[i].TrailerShell() != 0) continue;
      const int64_t s = growth[top][i];
      laws.insert({s, 3 * at_kstar[i].gap - s * kstar});
    }
    if (laws.empty()) {
      top_ok = false;
      continue;
    }
    const std::pair<int64_t, int64_t> top_law = *laws.rbegin();
    res->cor56d_joint_top_law_c[r] = -top_law.second;
    if (top_law.first != 5 || -top_law.second != top_law_c[r]) top_ok = false;
    int64_t from_k = 1;
    for (const auto& law : laws) {
      if (law.first == top_law.first) continue;
      const int64_t ds = top_law.first - law.first;
      const int64_t db = law.second - top_law.second;
      if (db >= 0) from_k = std::max(from_k, db / ds + 1);
    }
    res->cor56d_joint_dominates_from[r] = from_k;
    if (from_k > kstar) top_dominates = false;
    // Zone of the leading pointer in the rounds attaining the top law at k*.
    for (size_t i = 0; i < n_ev; ++i) {
      const Cor56dJointRound& ev = at_kstar[i];
      if (ev.TrailerShell() == 0 && 3 * ev.gap == 5 * kstar + top_law.second) {
        res->cor56d_joint_top_zone[r] = ev.zone[ev.red_leads ? 1 : 0];
        break;
      }
    }
    // The largest gap among these rounds is the largest gap of shell k
    // computed directly, for every k in the residue class (also below k*).
    for (int64_t k = kMinK + ((r - kMinK % 3) + 3) % 3; k <= last_k; k += 3) {
      int64_t max_gap = 0;
      for (const Cor56dJointRound& ev : lists[k]) {
        if (ev.TrailerShell() == 0) max_gap = std::max(max_gap, ev.gap);
      }
      if (max_gap != max_shell_gap[k]) matches_direct = false;
      if (k >= kstar && 3 * max_gap != 5 * k + top_law.second) top_ok = false;
    }
  }
  res->cor56d_joint_ok = rounds_in_range && kstar_ok && offsets_affine &&
                         crossings_below_kstar && top_ok && top_dominates &&
                         matches_direct;

  const int64_t* ks = res->cor56d_joint_kstar;
  auto fmt = [](double x) {
    std::ostringstream o;
    o << std::fixed << std::setprecision(2) << x;
    return o.str();
  };
  const double* xc = res->cor56d_joint_largest_crossing;
  *oss << "Corollary 5.6(d) joint event lists J(k) (windows Z_3(k - 1), "
          "Z_0(k), ..., "
          "Z_3(k), Z_0(k + 1) and the interiors between them), k = "
       << kMinK << ".." << last_k << ": J(k) and J(k + 3) agree ("
       << res->cor56d_joint_rounds[0] << "/" << res->cor56d_joint_rounds[1]
       << "/" << res->cor56d_joint_rounds[2]
       << " rounds for k = 0/1/2 mod 3), every gap grown by the same 1 or 5, "
          "from k = "
       << ks[0] << "/" << ks[1] << "/" << ks[2]
       << "; rounds counted from the first round of J(k) are affine in k "
          "from there, and two of them meet last at k = "
       << fmt(xc[0]) << "/" << fmt(xc[1]) << "/" << fmt(xc[2]) << ", below k*: "
       << ((rounds_in_range && kstar_ok && offsets_affine &&
            crossings_below_kstar)
               ? "PASS"
               : "FAIL")
       << "\n";
  *oss << "Corollary 5.6(d) rounds of J(k) whose trailing placement lies in "
          "shell k: "
          "largest law (5k - c)/3 with c = "
       << res->cor56d_joint_top_law_c[0] << "/"
       << res->cor56d_joint_top_law_c[1] << "/"
       << res->cor56d_joint_top_law_c[2] << " (leading pointer in zone "
       << res->cor56d_joint_top_zone[0] << "/" << res->cor56d_joint_top_zone[1]
       << "/" << res->cor56d_joint_top_zone[2]
       << " of J(k): 2 = Z_0(k), 4 = Z_1(k), 6 = Z_2(k), 8 = Z_3(k)), "
          "exceeding every other law of these rounds from k = "
       << res->cor56d_joint_dominates_from[0] << "/"
       << res->cor56d_joint_dominates_from[1] << "/"
       << res->cor56d_joint_dominates_from[2]
       << " (closed form; <= k* required); their largest gap equals the "
          "direct computation for every k = "
       << kMinK << ".." << last_k << ": "
       << ((top_ok && top_dominates && matches_direct) ? "PASS" : "FAIL")
       << "\n";
}

}  // namespace

namespace {

// Formats the affine law s k + b as in the paper: "7k - 4", "k - 162",
// "45 - k", "5k".
std::string FormatAffineInK(int64_t s, int64_t b) {
  std::ostringstream o;
  const int64_t as = (s < 0) ? -s : s;
  const std::string kterm = (as == 1) ? "k" : std::to_string(as) + "k";
  if (s == 0) {
    o << b;
  } else if (s > 0) {
    o << kterm;
    if (b > 0) o << " + " << b;
    if (b < 0) o << " - " << -b;
  } else if (b != 0) {
    o << b << " - " << kterm;
  } else {
    o << "-" << kterm;
  }
  return o.str();
}

}  // namespace

KfwdVerificationResult VerifyKfwdTheorem55(const KfwdCertificate& cert,
                                           int64_t max_check_k) {
  KfwdVerificationResult res{};
  std::ostringstream oss;

  // 0. Check that cert windows match Table 5 and count B/R/G across the 12
  // windows.
  res.cert_matches_table5 = true;
  int win_b = 0, win_r = 0, win_g = 0;
  for (int e = 0; e < 4; ++e) {
    for (int r = 0; r < 3; ++r) {
      uint8_t exp[60];
      BuildWindowFromTable5(e, r, exp);
      for (int i = 0; i < 60; ++i) {
        if (cert.windows[e][r][i] != exp[i]) res.cert_matches_table5 = false;
        if (cert.windows[e][r][i] == 1) ++win_b;
        if (cert.windows[e][r][i] == 2) ++win_r;
        if (cert.windows[e][r][i] == 0) ++win_g;
      }
    }
  }
  oss << "Theorem 5.5 (A.2) Table 5 window check: matches="
      << (res.cert_matches_table5 ? "yes" : "NO")
      << ", 12-window totals (B/R/G) = " << win_b << "/" << win_r << "/"
      << win_g << " (expected 335/336/49)\n";

  // Build c_hat up to max_check_k + 4 so attackers and pointers near shell
  // max_check_k are fully in range.
  const int64_t buf_k = max_check_k + 4;
  std::vector<uint8_t> c_hat;
  PopulateCHatFromCertificate(cert, buf_k, &c_hat);

  const std::vector<Offset> kfwd =
      ParseOffsetList("-1:2,1:2,-2:1,2:1", OffsetOrder::kRightFwd);
  Vec2 rot[4][4];
  for (int d = 0; d < 4; ++d) {
    for (int i = 0; i < 4; ++i) {
      rot[d][i] = RotateOffset(kfwd[i].fwd, kfwd[i].right, d);
    }
  }

  // Step 1: Verify decision rule (5.1) at all indices of shells 0..max_check_k.
  // Maintain running counts t_B(m), t_R(m) and cursors pi_B(m), pi_R(m).
  const int64_t check_n = (2 * max_check_k + 1) * (2 * max_check_k + 1);
  int64_t pi_b = -1;
  int64_t pi_r = 0;
  while (pi_r < static_cast<int64_t>(c_hat.size()) && c_hat[pi_r] != 1) {
    ++pi_r;
  }

  auto advance_pi_b = [&]() {
    ++pi_b;
    while (pi_b < static_cast<int64_t>(c_hat.size()) && c_hat[pi_b] != 2) {
      ++pi_b;
    }
  };
  auto advance_pi_r = [&]() {
    ++pi_r;
    while (pi_r < static_cast<int64_t>(c_hat.size()) && c_hat[pi_r] != 1) {
      ++pi_r;
    }
  };

  res.step1_decision_rule_ok = true;
  // The proof needs (5.1) only below the windows and interiors of the shells
  // k >= 160 (Steps 4 and 5), i.e. at the indices 0 .. z_1 of Z_3(159), the
  // last 30 of which lie on shell 160; the rest of shells 0..max_check_k is a
  // cross-check.
  constexpr int64_t kStep1RequiredEnd = 319LL * 319LL + 29;  // 101,790
  res.step1_required_end = kStep1RequiredEnd;
  res.step1_required_ok = (max_check_k >= 160);
  std::vector<int64_t> attackers;
  attackers.reserve(8);

  // Check shell 0 (m = 0)
  if (c_hat[0] != 1) {
    res.step1_decision_rule_ok = false;
    res.step1_required_ok = false;
  }

  int64_t cur_m = 0;
  auto step_m_to = [&](int64_t target_m) {
    while (cur_m < target_m) {
      uint8_t prev_c = c_hat[cur_m];
      if (prev_c == 1) advance_pi_b();
      if (prev_c == 2) advance_pi_r();
      ++cur_m;
    }
  };

  for (int64_t k = 1; k <= max_check_k; ++k) {
    int64_t base = (2 * k - 1) * (2 * k - 1);
    for (int e = 0; e < 4; ++e) {
      int64_t side_start = base + 2 * k * e;
      int64_t side_end = side_start + 2 * k - 1;
      // Along the interior of side e (p in [5, 2k - 6]) for k >= 6, the 4
      // attackers of m have exact constant index shifts!
      // Specifically, a piece at shell k', side e attacks m at shell k, side e
      // via offset (a, b) iff k' = k - a and its index is
      // m - (8*a*k - 4*a*a - 3*a + 2*a*e + b).
      int64_t shift_in[4];
      for (int i = 0; i < 4; ++i) {
        int64_t a = kfwd[i].right;
        int64_t b = kfwd[i].fwd;
        int64_t kp = k - a;
        int64_t base_kp = (2 * kp - 1) * (2 * kp - 1) + 2 * kp * e;
        shift_in[i] = (base_kp - a - b) - side_start;
      }
      int64_t fast_lo = (k >= 6) ? (side_start + 5) : (side_end + 1);
      int64_t fast_hi = (k >= 6) ? (side_end - 5) : (side_start - 1);

      for (int64_t m = side_start; m <= side_end; ++m) {
        step_m_to(m);
        uint8_t cm = c_hat[m];
        bool b_blocked = (cm == 2 && m <= pi_b);
        bool r_blocked = (cm == 1 && m <= pi_r);

        if (m >= fast_lo && m <= fast_hi) {
          for (int i = 0; i < 4; ++i) {
            int64_t n = m + shift_in[i];
            uint8_t cn = c_hat[n];
            if (cn == 2 && n <= pi_b) b_blocked = true;
            if (cn == 1 && n <= pi_r) r_blocked = true;
          }
        } else {
          GetKfwdAttackers(m, rot, &attackers);
          for (int64_t n : attackers) {
            uint8_t cn = c_hat[n];
            if (cn == 2 && n <= pi_b) b_blocked = true;
            if (cn == 1 && n <= pi_r) r_blocked = true;
          }
        }
        bool exp_b = !b_blocked;
        bool exp_r = !r_blocked;
        if ((cm == 1) != exp_b || (cm == 2) != exp_r) {
          res.step1_decision_rule_ok = false;
          if (m <= kStep1RequiredEnd) res.step1_required_ok = false;
        }
      }
    }
  }
  res.step1_checked_indices = check_n;
  oss << "Theorem 5.5 (A.2) Step 1 decision rule (5.1) at the indices 0.."
      << kStep1RequiredEnd
      << " (the shells 0..159 and the 30 cells of Z_3(159) on shell 160, as "
         "required by the proof): "
      << (res.step1_required_ok ? "PASS" : "FAIL") << "\n";
  oss << "Theorem 5.5 (A.2) Step 1 cross-check: decision rule (5.1) on shells "
         "0.."
      << max_check_k << " (" << check_n
      << " indices): " << (res.step1_decision_rule_ok ? "PASS" : "FAIL")
      << "\n";

  // Step 2: Check corner attack geometry invariance for 41 <= k <= 6003 and
  // k = 10^5, 10^6, 10^7 (+0, +1, +2).
  // For each corner e in 0..3 and each offset d in [-38, 39] (the 60-cell
  // window Z_e(k) = [c_e(k)-29, c_e(k)+30] together with the 9 interior cells
  // immediately before and after Z_e(k)), record each attacker's relative
  // shell dk = k(n) - k, relative offset from that corner, and whether n < z0,
  // n in Z_e(k), or n > z1.
  res.step2_corner_geometry_ok = true;
  auto encode_corner_attack_geom = [&](int64_t k, int e) {
    int64_t base = (2 * k - 1) * (2 * k - 1);
    int64_t c_ek = base + 2 * k * (e + 1) - 1;
    int64_t z0 = c_ek - 29;
    int64_t z1 = c_ek + 30;
    std::vector<std::vector<std::tuple<int, int, int64_t>>> sig(78);
    for (int d = -38; d <= 39; ++d) {
      int64_t m = c_ek + d;
      GetKfwdAttackers(m, rot, &attackers);
      for (int64_t n : attackers) {
        int zone = (n < z0) ? -1 : ((n > z1) ? 1 : 0);
        int best_dk = 0;
        int64_t best_rel = 0;
        bool found_corner = false;
        for (int dk = -3; dk <= 3; ++dk) {
          int64_t kw = k + dk;
          int64_t c_ekw = (2 * kw - 1) * (2 * kw - 1) + 2 * kw * (e + 1) - 1;
          if (std::abs(n - c_ekw) <= 60) {
            best_dk = dk;
            best_rel = n - c_ekw;
            found_corner = true;
            break;
          }
        }
        if (!found_corner) {
          res.step2_corner_geometry_ok = false;
        }
        sig[d + 38].push_back({zone, best_dk, best_rel});
      }
      std::sort(sig[d + 38].begin(), sig[d + 38].end());
    }
    return sig;
  };

  std::vector<std::vector<std::tuple<int, int, int64_t>>> ref_geom[4];
  for (int e = 0; e < 4; ++e) {
    ref_geom[e] = encode_corner_attack_geom(41, e);
  }
  std::vector<int64_t> geom_test_k;
  for (int64_t k = 41; k <= std::min<int64_t>(6003, max_check_k + 3); ++k) {
    geom_test_k.push_back(k);
  }
  for (int64_t big_k : {100000LL, 1000000LL, 10000000LL}) {
    geom_test_k.push_back(big_k);
    geom_test_k.push_back(big_k + 1);
    geom_test_k.push_back(big_k + 2);
  }
  for (int64_t k : geom_test_k) {
    for (int e = 0; e < 4; ++e) {
      if (encode_corner_attack_geom(k, e) != ref_geom[e]) {
        res.step2_corner_geometry_ok = false;
      }
    }
  }
  oss << "Theorem 5.5 (A.2) Step 2 corner & adjacent interior attack geometry "
         "invariance "
         "(41.."
      << std::min<int64_t>(6003, max_check_k + 3)
      << " and 10^5, 10^6, 10^7 and the next two shells): "
      << (res.step2_corner_geometry_ok ? "PASS" : "FAIL") << "\n";

  // Precompute prefix color counts t_B(m) and t_R(m) for Table A.1 margin
  // evaluation.
  std::vector<int64_t> pref_b(c_hat.size() + 1, 0);
  std::vector<int64_t> pref_r(c_hat.size() + 1, 0);
  std::vector<int64_t> b_indices;
  std::vector<int64_t> r_indices;
  b_indices.reserve(c_hat.size() / 2);
  r_indices.reserve(c_hat.size() / 2);
  for (size_t i = 0; i < c_hat.size(); ++i) {
    pref_b[i + 1] = pref_b[i] + (c_hat[i] == 1 ? 1 : 0);
    pref_r[i + 1] = pref_r[i] + (c_hat[i] == 2 ? 1 : 0);
    if (c_hat[i] == 1) b_indices.push_back(static_cast<int64_t>(i));
    if (c_hat[i] == 2) r_indices.push_back(static_cast<int64_t>(i));
  }
  auto t_b = [&](int64_t m) { return pref_b[m]; };
  auto t_r = [&](int64_t m) { return pref_r[m]; };
  auto get_pi_b = [&](int64_t m) -> int64_t {
    int64_t s = t_b(m) - 1;
    return (s < 0) ? -1 : r_indices[s];
  };
  auto get_pi_r = [&](int64_t m) -> int64_t { return b_indices[t_r(m)]; };

  // Step 3 (imbalance): E(n) = (Black indices in [0, n]) - (Red indices in
  // [0, n]) for c_hat, and E_e(k) = E(z_0 - 1), its value just before
  // Z_e(k) = [z_0, z_1]. For each corner e and residue r = k mod 3 the law
  // 3 E_e(k) = s k + b is read off at the first two shells k >= 30 of the
  // residue class, checked on every shell 30 <= k <= max_check_k of the class
  // and compared with the laws stated in Step 3. Also checks the leader
  // statement of Step 3: E_e(k) >= 1 (Red's pointer is at or beyond z_0 when
  // Black's first reaches it, so Red leads) at the north-east and south-west
  // windows and E_e(k) <= 0 (Black leads) at the other two, for k >= 67 (the
  // sharp onset: at k = 66, 3E_3(66) = 3 > 0).
  constexpr int64_t kStep3Slope[4] = {5, -1, 5, -1};
  constexpr int64_t kStep3Const[4][3] = {
      {-99, -92, -97}, {45, 49, 44}, {-96, -95, -97}, {69, 67, 65}};
  auto three_e = [&](int64_t k, int e) -> int64_t {
    const int64_t z0 = (2 * k - 1) * (2 * k - 1) + 2 * k * (e + 1) - 1 - 29;
    return 3 * (pref_b[z0] - pref_r[z0]);
  };
  res.step3_formulas_ok = (max_check_k >= 35);
  int64_t step3_slope[4][3] = {{0}};
  int64_t step3_const[4][3] = {{0}};
  if (max_check_k >= 35) {
    for (int e = 0; e < 4; ++e) {
      for (int r = 0; r < 3; ++r) {
        const int64_t k_a = 30 + r;  // 30 = 0 (mod 3)
        const int64_t d3 = three_e(k_a + 3, e) - three_e(k_a, e);
        if (d3 % 3 != 0) res.step3_formulas_ok = false;
        step3_slope[e][r] = d3 / 3;
        step3_const[e][r] = three_e(k_a, e) - step3_slope[e][r] * k_a;
        for (int64_t k = k_a; k <= max_check_k; k += 3) {
          if (three_e(k, e) != step3_slope[e][r] * k + step3_const[e][r]) {
            res.step3_formulas_ok = false;
          }
        }
        if (step3_slope[e][r] != kStep3Slope[e] ||
            step3_const[e][r] != kStep3Const[e][r]) {
          res.step3_formulas_ok = false;
        }
      }
    }
  }
  auto leaders_as_stated = [&](int64_t k) {
    return three_e(k, 0) >= 3 && three_e(k, 2) >= 3 && three_e(k, 1) <= 0 &&
           three_e(k, 3) <= 0;
  };
  res.step3_leaders_from = max_check_k + 1;
  while (res.step3_leaders_from > 30 &&
         leaders_as_stated(res.step3_leaders_from - 1)) {
    --res.step3_leaders_from;
  }
  res.step3_leaders_ok = (max_check_k >= 67 && res.step3_leaders_from <= 67);
  oss << "Theorem 5.5 (A.2) Step 3 imbalance 3E_e(k) = 3E(z_0 - 1) for "
         "k = 0, 1, 2 (mod 3), computed from the certificate on 30.."
      << max_check_k << ":";
  for (int e = 0; e < 4; ++e) {
    oss << (e == 0 ? " " : "; ") << "3E" << e << "(k) = ";
    for (int r = 0; r < 3; ++r) {
      oss << (r == 0 ? "" : ", ")
          << FormatAffineInK(step3_slope[e][r], step3_const[e][r]);
    }
  }
  oss << " (affine on 30.." << max_check_k << " and as stated in Step 3: "
      << (res.step3_formulas_ok ? "PASS" : "FAIL") << ")\n";
  oss << "Theorem 5.5 (A.2) Step 3 leaders: Red leads at the start of Z_0(k) "
         "and Z_2(k) (E_e(k) >= 1) and Black at the start of Z_1(k) and "
         "Z_3(k) (E_e(k) <= 0) on every shell "
      << res.step3_leaders_from << " <= k <= " << max_check_k
      << " (k >= 67 required: " << (res.step3_leaders_ok ? "PASS" : "FAIL")
      << ")\n";

  // Step 4: Two-pass rules on every window cell for 41 <= k <= max_check_k + 3.
  res.step4_two_pass_ok = true;
  for (int64_t k = 41; k <= max_check_k + 3; ++k) {
    int64_t base = (2 * k - 1) * (2 * k - 1);
    for (int e = 0; e < 4; ++e) {
      int64_t c_ek = base + 2 * k * (e + 1) - 1;
      int64_t z0 = c_ek - 29;
      int64_t z1 = c_ek + 30;
      uint8_t leader_x =
          (e == 0 || e == 2) ? 2 : 1;  // Red at NE/SW, Black at NW/SE
      uint8_t trailer_y = 3 - leader_x;
      uint8_t two_pass[60] = {0};
      // Pass 1: leader X places on m in Z iff no attacker of m below z0 has
      // color Y.
      for (int w = 0; w < 60; ++w) {
        int64_t m = z0 + w;
        GetKfwdAttackers(m, rot, &attackers);
        bool attacked_by_y_below = false;
        for (int64_t n : attackers) {
          if (n < z0 && c_hat[n] == trailer_y) {
            attacked_by_y_below = true;
            break;
          }
        }
        if (!attacked_by_y_below) two_pass[w] = leader_x;
      }
      // Pass 2: trailer Y places on m in Z iff two_pass[w] != X and no attacker
      // of m below z0 or in Z has color X.
      for (int w = 0; w < 60; ++w) {
        if (two_pass[w] == leader_x) continue;
        int64_t m = z0 + w;
        GetKfwdAttackers(m, rot, &attackers);
        bool attacked_by_x = false;
        for (int64_t n : attackers) {
          if (n < z0 && c_hat[n] == leader_x) attacked_by_x = true;
          if (n >= z0 && n <= z1 && two_pass[n - z0] == leader_x) {
            attacked_by_x = true;
          }
        }
        if (!attacked_by_x) two_pass[w] = trailer_y;
      }
      for (int w = 0; w < 60; ++w) {
        if (two_pass[w] != c_hat[z0 + w]) {
          res.step4_two_pass_ok = false;
        }
      }
    }
  }
  oss << "Theorem 5.5 (A.2) Step 4 two-pass rules on all windows (41.."
      << (max_check_k + 3) << "): " << (res.step4_two_pass_ok ? "PASS" : "FAIL")
      << "\n";

  // Expected Table A.1 coefficients: 3 * margin = slope * k + const_term
  // Indexed by [e in 0..3][col in 0..3 ((i),(ii),(iii),(I))][k mod 3 in 0..2].
  constexpr int64_t kExpSlope[4][4] = {
      {7, 5, 7, 7},     // NE (Red)
      {11, 1, 11, 11},  // NW (Black)
      {7, 5, 7, 7},     // SW (Red)
      {11, 1, 11, 11},  // SE (Black)
  };
  constexpr int64_t kExpConst[4][4][3] = {
      // NE (Red)
      {{3, -4, -2}, {-198, -200, -202}, {3, 5, 10}, {75, 65, 73}},
      // NW (Black)
      {{-54, -41, -52}, {-138, -148, -143}, {-30, -41, -43}, {15, 22, 20}},
      // SW (Red)
      {{-12, 2, -5}, {-189, -188, -190}, {9, 2, -5}, {69, 86, 76}},
      // SE (Black)
      {{-45, -29, -37}, {-162, -154, -155}, {-18, -26, -34}, {39, 55, 44}},
  };

  res.margins_affine_and_match_table_a1 = true;
  res.margins_nonneg_from_160 = true;
  res.step5_interior_ok = true;
  // 3 * margin of (i), (ii), (iii), (I) per shell k >= 41 and corner e.
  std::vector<std::array<std::array<int64_t, 4>, 4>> margin3(
      std::max<int64_t>(0, max_check_k - 40));

  for (int64_t k = 41; k <= max_check_k; ++k) {
    int64_t base = (2 * k - 1) * (2 * k - 1);
    int r = static_cast<int>(k % 3);
    for (int e = 0; e < 4; ++e) {
      int64_t c_ek = base + 2 * k * (e + 1) - 1;
      int64_t z0 = c_ek - 29;
      int64_t z1 = c_ek + 30;
      int64_t m_minus = INT64_MIN;
      int64_t m_plus = INT64_MAX;
      for (int64_t m = z0; m <= z1; ++m) {
        GetKfwdAttackers(m, rot, &attackers);
        for (int64_t n : attackers) {
          if (n < z0) m_minus = std::max(m_minus, n);
          if (n > z1) m_plus = std::min(m_plus, n);
        }
      }

      // Evaluate margins using the count definitions in the Table A.1 caption:
      int64_t margin_i = 0, margin_ii = 0, margin_iii = 0, margin_int = 0;
      bool ptr_int = false;
      int64_t t_last = z0 - 1;
      int64_t a_att = t_last - (8 * k - 5 + 2 * e);

      if (e == 0 || e == 2) {
        // X = Red, Y = Black (C2 = Red for I_e(k))
        margin_i = t_r(z0) - t_b(m_minus);
        margin_ii = t_b(z0) - t_r(z1) - 1;
        margin_iii = t_r(m_plus) - t_b(z1);
        margin_int = t_r(t_last) - t_b(a_att);
        ptr_int = (get_pi_r(t_last) >= a_att);
      } else {
        // X = Black, Y = Red (C2 = Black for I_e(k))
        margin_i = t_b(z0) - t_r(m_minus) - 1;
        margin_ii = t_r(z0) - t_b(z1);
        margin_iii = t_b(m_plus) - t_r(z1) - 1;
        margin_int = t_b(t_last) - t_r(a_att) - 1;
        ptr_int = (get_pi_b(t_last) >= a_att);
      }

      if (k >= 160) {
        if (!ptr_int) res.step5_interior_ok = false;
        if (margin_i < 0 || margin_ii < 0 || margin_iii < 0 || margin_int < 0) {
          res.margins_nonneg_from_160 = false;
        }
      }

      int64_t m_vals[4] = {margin_i, margin_ii, margin_iii, margin_int};
      for (int col = 0; col < 4; ++col) {
        int64_t exp_3m = kExpSlope[e][col] * k + kExpConst[e][col][r];
        if (3 * m_vals[col] != exp_3m) {
          res.margins_affine_and_match_table_a1 = false;
        }
        margin3[k - 41][e][col] = 3 * m_vals[col];
      }
      if (e == 3 && k == 159) res.se_ii_margin_at_159 = margin_ii;
      if (e == 3 && k == 162) res.se_ii_margin_at_162 = margin_ii;
    }
  }
  if (max_check_k >= 162 &&
      (res.se_ii_margin_at_159 != -1 || res.se_ii_margin_at_162 != 0)) {
    res.margins_nonneg_from_160 = false;
  }

  oss << "Theorem 5.5 (A.2) Table A.1 exact affine formula match (41.."
      << max_check_k
      << "): " << (res.margins_affine_and_match_table_a1 ? "PASS" : "FAIL")
      << " (SE (ii) margin at k=159 is " << res.se_ii_margin_at_159
      << ", at k=162 is " << res.se_ii_margin_at_162
      << ", all non-negative from k=160: "
      << (res.margins_nonneg_from_160 ? "PASS" : "FAIL") << ")\n";
  // The laws of Table A.1 as computed: for each corner, condition and
  // residue r = k mod 3, the law 3 * margin = s k + b is read off at the two
  // shells of the class among k = 41..46 and checked on every shell
  // 41 <= k <= max_check_k of the class.
  res.table_a1_laws_affine = (max_check_k >= 46);
  int64_t a1_slope[4][4][3] = {{{0}}};
  int64_t a1_const[4][4][3] = {{{0}}};
  if (max_check_k >= 46) {
    for (int e = 0; e < 4; ++e) {
      for (int col = 0; col < 4; ++col) {
        for (int r = 0; r < 3; ++r) {
          const int64_t k_a = 41 + ((r - 41 % 3 + 3) % 3);
          const int64_t v_a = margin3[k_a - 41][e][col];
          const int64_t d3 = margin3[k_a + 3 - 41][e][col] - v_a;
          if (d3 % 3 != 0) res.table_a1_laws_affine = false;
          a1_slope[e][col][r] = d3 / 3;
          a1_const[e][col][r] = v_a - a1_slope[e][col][r] * k_a;
          for (int64_t k = k_a; k <= max_check_k; k += 3) {
            if (margin3[k - 41][e][col] !=
                a1_slope[e][col][r] * k + a1_const[e][col][r]) {
              res.table_a1_laws_affine = false;
            }
          }
        }
      }
    }
  }
  oss << "Table A.1 as computed from the certificate (3 x margin for "
         "k = 0, 1, 2 (mod 3); laws read off at k = 41..46, affine on 41.."
      << max_check_k << ": " << (res.table_a1_laws_affine ? "PASS" : "FAIL")
      << "):\n";
  const char* kCornerName[4] = {"NE (Red)", "NW (Black)", "SW (Red)",
                                "SE (Black)"};
  const char* kCondName[4] = {"(i)", "(ii)", "(iii)", "(I)"};
  for (int e = 0; e < 4; ++e) {
    oss << "  " << kCornerName[e] << ":";
    for (int col = 0; col < 4; ++col) {
      oss << (col == 0 ? " " : "; ") << kCondName[col] << " ";
      for (int r = 0; r < 3; ++r) {
        oss << (r == 0 ? "" : ", ")
            << FormatAffineInK(a1_slope[e][col][r], a1_const[e][col][r]);
      }
    }
    oss << "\n";
  }
  oss << "Theorem 5.5 (A.2) Step 5 interior condition (160.." << max_check_k
      << "): " << (res.step5_interior_ok ? "PASS" : "FAIL") << "\n";

  // Corollary 5.6 checks
  res.cor56_counts_and_gaps_ok = true;
  const int exp_gray[3] = {20, 13, 16};
  const int exp_walls[3] = {62, 63, 62};
  const int exp_runs[3] = {20, 28, 28};

  // Compute round-end gaps from b_indices and r_indices
  size_t num_rounds = std::min(b_indices.size(), r_indices.size());
  std::vector<int64_t> max_shell_gap(max_check_k + 1, 0);
  for (size_t t = 0; t < num_rounds; ++t) {
    int64_t trail = std::min(b_indices[t], r_indices[t]);
    if (trail >= check_n) break;
    int64_t k =
        (trail == 0)
            ? 0
            : static_cast<int64_t>(std::ceil(
                  (std::sqrt(static_cast<double>(trail + 1)) - 1.0) * 0.5));
    while (k > 0 && (2 * k - 1) * (2 * k - 1) > trail) --k;
    while ((2 * k + 1) * (2 * k + 1) <= trail) ++k;
    if (k <= max_check_k) {
      max_shell_gap[k] =
          std::max(max_shell_gap[k], std::abs(b_indices[t] - r_indices[t]));
    }
  }

  for (int64_t k = 9; k <= max_check_k; ++k) {
    int64_t start_k = (2 * k - 1) * (2 * k - 1);
    int64_t start_prev = (2 * k - 3) * (2 * k - 3);
    std::vector<uint8_t> sc(8 * k);
    for (int64_t i = 0; i < 8 * k; ++i) sc[i] = c_hat[start_k + i];
    ShellBandStats st = ComputeShellBandStats(k, sc);

    // Count 2D wall cells among the 8k - 8 interior cells of shell k
    int wall_cells = 0;
    for (int s = 0; s < 4; ++s) {
      for (int64_t p = 1; p <= 2 * k - 2; ++p) {
        int64_t idx_c = start_k + s * (2 * k) + p;
        int64_t idx_p = start_prev + s * (2 * k - 2) + (p - 1);
        if (c_hat[idx_c] != c_hat[idx_c + 1] || c_hat[idx_c] != c_hat[idx_p]) {
          ++wall_cells;
        }
      }
    }

    int r = static_cast<int>(k % 3);
    if (k >= 9 && st.total_runs_no_gray != exp_runs[r]) {
      res.cor56_counts_and_gaps_ok = false;
    }
    if (k >= 11 && st.gray_cnt != exp_gray[r]) {
      res.cor56_counts_and_gaps_ok = false;
    }
    if (k >= 12 && wall_cells != exp_walls[r]) {
      res.cor56_counts_and_gaps_ok = false;
    }
    int64_t form_gap = (r == 0)   ? (5 * k - 9) / 3
                       : (r == 1) ? (5 * k - 8) / 3
                                  : (5 * k - 10) / 3;
    if (k == 12 && max_shell_gap[k] == form_gap) {
      // Formula must fail at k = 12
      res.cor56_counts_and_gaps_ok = false;
    }
    if (k >= 13 && max_shell_gap[k] != form_gap) {
      res.cor56_counts_and_gaps_ok = false;
    }
  }
  oss << "Corollary 5.6 (gray 20/13/16 from k=11, walls 62/63/62 from "
         "k=12, runs 20/28/28 from k=9, gap formula 13.."
      << max_check_k << " failing at k=12): "
      << (res.cor56_counts_and_gaps_ok ? "PASS" : "FAIL") << "\n";

  // Corollary 5.6(a) on every cell of the shells 1..max_check_k, with
  // the cell coordinates from SpiralIndexToCoords: |x| > |y| + 18 => Black
  // and |y| > |x| + 18 => Red.
  res.cor56a_violations = 0;
  res.cor56a_cells = 0;
  for (int64_t m = 1; m < check_n; ++m) {
    int64_t x, y, k;
    int dir;
    SpiralIndexToCoords(m, x, y, dir, k, 4);
    const int64_t ax = std::abs(x);
    const int64_t ay = std::abs(y);
    if (ax > ay + 18) {
      ++res.cor56a_cells;
      if (c_hat[m] != 1) ++res.cor56a_violations;
    } else if (ay > ax + 18) {
      ++res.cor56a_cells;
      if (c_hat[m] != 2) ++res.cor56a_violations;
    }
  }
  res.cor56a_ok = (res.cor56a_violations == 0 && res.cor56a_cells > 0);
  oss << "Corollary 5.6(a) (|x| > |y| + 18 Black, |y| > |x| + 18 Red) on "
         "shells 1.."
      << max_check_k << ": " << res.cor56a_cells << " cells, "
      << res.cor56a_violations
      << " violations: " << (res.cor56a_ok ? "PASS" : "FAIL") << "\n";

  // Theorem 5.5's side bounds on the shells 1..max_check_k. The cell
  // side_start + j of side e of shell k has start-distance j + 1 and
  // end-distance 2k - 1 - j (0 at the corner cell c_e(k)). No cell at
  // end-distance > 18 and start-distance > 4 may differ from its side colour,
  // and the largest end-distance of a cell with start-distance > 4 that does
  // ("the bound 18") must be 18 on every shell k = 1 (mod 3), k >= 13, and
  // on no other shell; any other shell where it is 18 is listed and fails.
  res.side_bound_violations = 0;
  res.bound18_mismatches = 0;
  res.bound18_shells = 0;
  res.bound18_other_shells.clear();
  res.side_max_start_dist_from30 = -1;
  for (int r = 0; r < 3; ++r) {
    res.side_max_end_dist_lo[r] = 1 << 30;
    res.side_max_end_dist_hi[r] = -1;
  }
  for (int64_t k = 1; k <= max_check_k; ++k) {
    const int64_t base = (2 * k - 1) * (2 * k - 1);
    int64_t max_ed = -1;  // over the 4 sides, cells with start-distance > 4
    for (int e = 0; e < 4; ++e) {
      const int64_t side_start = base + 2 * k * e;
      const uint8_t scol = SideColor(e);
      for (int64_t j = 0; j < 2 * k; ++j) {
        if (c_hat[side_start + j] == scol) continue;
        const int64_t sd = j + 1;
        const int64_t ed = 2 * k - 1 - j;
        if (sd > 4) max_ed = std::max(max_ed, ed);
        if (ed > 18 && sd > 4) ++res.side_bound_violations;
        if (ed > 18 && k >= 30) {
          res.side_max_start_dist_from30 =
              std::max<int64_t>(res.side_max_start_dist_from30, sd);
        }
      }
    }
    const bool expect18 = (k % 3 == 1 && k >= 13);
    if (expect18 && max_ed != 18) ++res.bound18_mismatches;
    if (!expect18 && max_ed == 18) res.bound18_other_shells.push_back(k);
    if (max_ed == 18) ++res.bound18_shells;
    if (k >= 30) {
      const int r = static_cast<int>(k % 3);
      res.side_max_end_dist_lo[r] =
          std::min<int64_t>(res.side_max_end_dist_lo[r], max_ed);
      res.side_max_end_dist_hi[r] =
          std::max<int64_t>(res.side_max_end_dist_hi[r], max_ed);
    }
  }
  res.side_bounds_ok = (res.side_bound_violations == 0);
  int64_t expected18_shells = 0;
  for (int64_t k = 13; k <= max_check_k; ++k) {
    if (k % 3 == 1) ++expected18_shells;
  }
  res.bound18_ok = (res.bound18_mismatches == 0 &&
                    res.bound18_other_shells.empty() && expected18_shells > 0);
  std::string other18;
  for (int64_t k : res.bound18_other_shells) {
    other18 += (other18.empty() ? "" : ", ") + std::to_string(k);
  }
  if (other18.empty()) other18 = "none";
  oss << "Theorem 5.5 side bounds on shells 1.." << max_check_k
      << ": non-side-coloured cells at end-distance > 18 and start-distance "
         "> 4: "
      << res.side_bound_violations << " ("
      << (res.side_bounds_ok ? "PASS" : "FAIL")
      << "); largest start-distance of a non-side cell at end-distance > 18 "
         "for k >= 30: "
      << res.side_max_start_dist_from30 << "\n";
  oss << "Theorem 5.5 bound 18 attained: the largest end-distance of a "
         "non-side cell (start-distance > 4) is 18 on "
      << res.bound18_shells << " shells of 1.." << max_check_k << "; of the "
      << expected18_shells
      << " shells k = 1 (mod 3) with 13 <= k <= " << max_check_k << ", "
      << res.bound18_mismatches
      << " do not attain 18; other shells attaining 18: " << other18 << " ("
      << (res.bound18_ok ? "PASS" : "FAIL") << ")"
      << "; range of that end-distance for k >= 30 and k = 0/1/2 (mod 3): "
      << res.side_max_end_dist_lo[0] << ".." << res.side_max_end_dist_hi[0]
      << " / " << res.side_max_end_dist_lo[1] << ".."
      << res.side_max_end_dist_hi[1] << " / " << res.side_max_end_dist_lo[2]
      << ".." << res.side_max_end_dist_hi[2] << "\n";

  // Corollary 5.6(d): Verify that the round-end gap |b_t - r_t| in the rounds
  // in which a pointer lies in a window Z_e(k) or jumps over an interior I_e(k)
  // follows affine laws in k with slopes 1/3 and 5/3 along each residue class
  // k mod 3 exactly from the shell k* at which the SE (ii) margin of Table A.1
  // (3 * margin = k - 162, k - 154, k - 155) reaches 1 (3 * margin >= 3,
  // k* = 165, 157, 158): from then on
  // the leader (Black) places its last cell of Z_3(k) in an earlier round than
  // the one in which the trailer (Red) places its first. Also verify that the
  // top law (5k - c)/3 (c = 9, 8, 10 for k = 0, 1, 2 mod 3) exceeds all other
  // laws for k >= 13.
  int64_t cor56d_expected_kstar[3];
  for (int r = 0; r < 3; ++r) {
    cor56d_expected_kstar[r] = (3 - kExpConst[3][1][r]) / kExpSlope[3][1];
  }
  VerifyKfwdCorollary56dEventLaws(pref_b, pref_r, b_indices, r_indices,
                                  num_rounds, max_check_k,
                                  cor56d_expected_kstar, &res, &oss);
  // The same on the joint event lists J(k), which also contain the windows
  // Z_3(k - 1) and Z_0(k + 1) next to shell k: the order of the events of
  // J(k), and with it the gap of every round whose trailing placement lies in
  // shell k, is the same for all k from the joint threshold on.
  const int64_t kExpTopC[3] = {9, 8, 10};  // top law (5k - c) / 3
  VerifyKfwdCorollary56dJointEvents(pref_b, pref_r, b_indices, r_indices,
                                    num_rounds, max_check_k, max_shell_gap,
                                    kExpTopC, &res, &oss);

  res.report = oss.str();
  return res;
}

bool VerifyKinCorollary52(int64_t max_k,
                          std::vector<KinSeedPeriodicity>* results,
                          std::string* report) {
  results->clear();
  std::ostringstream oss;
  const std::vector<Offset> kin =
      ParseOffsetList("-1:2,-1:-2,-2:1,-2:-1", OffsetOrder::kRightFwd);

  struct SeedSpec {
    const char* name;
    int seed_id;  // 4=null, 0..3=directional, 5=symmetrized
  };
  const SeedSpec specs[6] = {
      {"Null seed A(0) = empty", 4},     {"Directional (0, 1) [Up]", 1},
      {"Directional (1, 0) [Right]", 0}, {"Directional (-1, 0) [Left]", 2},
      {"Directional (0, -1) [Down]", 3}, {"Symmetrized seed", 5},
  };

  Vec2 rot[4][4];
  for (int d = 0; d < 4; ++d) {
    for (int i = 0; i < 4; ++i) {
      rot[d][i] = RotateOffset(kin[i].fwd, kin[i].right, d);
    }
  }

  bool all_ok = true;
  const int64_t sim_k = max_k + 6;
  const int64_t m_tot = (2 * sim_k + 1) * (2 * sim_k + 1);

  for (const auto& sp : specs) {
    std::vector<uint8_t> occ(m_tot, 0);
    std::vector<uint8_t> att_b(m_tot, 0), att_r(m_tot, 0);

    auto place = [&](int64_t n, uint8_t color) {
      occ[n] = color;
      auto& target_att = (color == 1) ? att_b : att_r;
      if (n == 0) {
        if (sp.seed_id == 4) return;
        for (int d = 0; d < 4; ++d) {
          if (sp.seed_id != 5 && sp.seed_id != d) continue;
          for (int i = 0; i < 4; ++i) {
            int64_t t = CoordsToSpiralIndex(rot[d][i].dx, rot[d][i].dy);
            if (t >= 0 && t < m_tot) target_att[t] = 1;
          }
        }
        return;
      }
      int64_t x, y, k;
      int dir;
      SpiralIndexToCoords(n, x, y, dir, k, 4);
      for (int i = 0; i < 4; ++i) {
        int64_t t = CoordsToSpiralIndex(x + rot[dir][i].dx, y + rot[dir][i].dy);
        if (t >= 0 && t < m_tot) target_att[t] = 1;
      }
    };

    int64_t p_b = -1, p_r = -1;
    int64_t visible_n = (2 * max_k + 1) * (2 * max_k + 1);
    int64_t settle_n = (2 * (max_k + 2) + 1) * (2 * (max_k + 2) + 1);
    int max_gap_after_k5 = 0;
    int64_t k5_start = (2 * 5 - 1) * (2 * 5 - 1);
    int64_t k6_start = (2 * 6 - 1) * (2 * 6 - 1);
    int first_overtake_k = 0;
    int64_t prev_diff = 0;
    bool interiors_target_free = true;
    std::vector<int> max_gap_on_shell(max_k + 1, 0);
    // Theorem 5.1 "Gap and alternation" inductive hypothesis at each edge
    // interior I_{k,e} = [f_{k,e}, g_{k,e}] = [base_k + 2*k*e + 5,
    // base_k + 2*k*(e+1) - 7] (for d = 2, 2d + 1 = 5):
    // When the first piece at index >= f_{k,e} is placed by player X, it is
    // placed at f_{k,e} itself, and the other player Y has its pointer in the
    // preceding corner zone Z_{k,e} = [f_{k,e} - 11, f_{k,e} - 1] or at the
    // last cell before Z_{k,e} (f_{k,e} - 12).
    std::vector<std::array<bool, 4>> int_hyp_seen(max_k + 2,
                                                  {false, false, false, false});
    std::vector<std::array<bool, 4>> int_hyp_ok(max_k + 2,
                                                {false, false, false, false});
    // Corollary 5.2 corner-zone entry pointer-order bit for each corner c_e(k)
    // (zone [c_e(k) - 5, c_e(k) + 5]): 1 if Black enters first, 2 if Red enters
    // first, and whether the two pointers entered adjacent.
    std::vector<std::array<uint8_t, 4>> zone_entry_order(max_k + 2,
                                                         {0, 0, 0, 0});
    std::vector<std::array<bool, 4>> zone_entry_adj(
        max_k + 2, {false, false, false, false});
    // The pointer bit of Xi(k, c) in the proof of Corollary 5.2: the player
    // whose pointer first reaches the last cell g = c_e(k) - 6 of the edge
    // interior before the zone of the corner c_e(k) (1 = Black, 2 = Red), and
    // whether the other pointer is then at g - 1 (the pointers adjacent).
    std::vector<std::array<uint8_t, 4>> last_int_order(max_k + 2, {0, 0, 0, 0});
    std::vector<std::array<bool, 4>> last_int_adj(max_k + 2,
                                                  {false, false, false, false});
    int64_t next_int_k = 6, next_int_e = 0;
    int64_t next_zone_k = 5, next_zone_e = 0;
    int64_t next_last_k = 5, next_last_e = 0;

    auto record_placement_events = [&](int64_t n, uint8_t color,
                                       int64_t other_p) {
      // Check forward targets launched by placement at n (Lemma A.2):
      if (n > 0) {
        int64_t x, y, k;
        int dir;
        SpiralIndexToCoords(n, x, y, dir, k, 4);
        int64_t max_ptr_before = std::max(other_p, n - 1);
        for (int i = 0; i < 4; ++i) {
          int64_t t =
              CoordsToSpiralIndex(x + rot[dir][i].dx, y + rot[dir][i].dy);
          if (t > max_ptr_before && t >= k6_start && t < visible_n) {
            int64_t tx, ty, tk;
            int tdir;
            SpiralIndexToCoords(t, tx, ty, tdir, tk, 4);
            if (tk >= 6 && tk <= max_k) {
              int64_t tbase = (2 * tk - 1) * (2 * tk - 1);
              int64_t te = (t - tbase) / (2 * tk);
              int64_t f_tke = tbase + 2 * tk * te + 5;
              int64_t g_tke = tbase + 2 * tk * (te + 1) - 7;
              if (t >= f_tke && t <= g_tke) {
                interiors_target_free = false;
              }
            }
          }
        }
      }
      // Check edge-interior entry hypothesis:
      while (next_int_k <= max_k + 1) {
        int64_t base = (2 * next_int_k - 1) * (2 * next_int_k - 1);
        int64_t f_ke = base + 2 * next_int_k * next_int_e + 5;
        if (n < f_ke) break;
        if (!int_hyp_seen[next_int_k][next_int_e]) {
          int_hyp_seen[next_int_k][next_int_e] = true;
          int_hyp_ok[next_int_k][next_int_e] =
              (n == f_ke && other_p >= f_ke - 12 && other_p <= f_ke - 1);
        }
        if (++next_int_e == 4) {
          next_int_e = 0;
          ++next_int_k;
        }
      }
      // Check corner-zone entry pointer order:
      while (next_zone_k <= max_k + 1) {
        int64_t base = (2 * next_zone_k - 1) * (2 * next_zone_k - 1);
        int64_t c_ek = base + 2 * next_zone_k * (next_zone_e + 1) - 1;
        int64_t z_start = c_ek - 5;
        if (n < z_start) break;
        if (zone_entry_order[next_zone_k][next_zone_e] == 0) {
          zone_entry_order[next_zone_k][next_zone_e] = color;
          zone_entry_adj[next_zone_k][next_zone_e] =
              (n == z_start && other_p == z_start - 1);
        }
        if (++next_zone_e == 4) {
          next_zone_e = 0;
          ++next_zone_k;
        }
      }
      // Pointer order at the last cell of the edge interior before each zone:
      while (next_last_k <= max_k + 1) {
        int64_t base = (2 * next_last_k - 1) * (2 * next_last_k - 1);
        int64_t c_ek = base + 2 * next_last_k * (next_last_e + 1) - 1;
        int64_t g_last = c_ek - 6;
        if (n < g_last) break;
        if (last_int_order[next_last_k][next_last_e] == 0) {
          last_int_order[next_last_k][next_last_e] = color;
          last_int_adj[next_last_k][next_last_e] =
              (n == g_last && other_p == g_last - 1);
        }
        if (++next_last_e == 4) {
          next_last_e = 0;
          ++next_last_k;
        }
      }
    };

    while (p_b < settle_n || p_r < settle_n) {
      int64_t n = p_b + 1;
      while (n < m_tot && (occ[n] || att_r[n])) ++n;
      if (n >= m_tot) break;
      place(n, 1);
      record_placement_events(n, 1, p_r);
      p_b = n;
      if (first_overtake_k == 0 && std::min(p_b, p_r) >= k6_start &&
          prev_diff < 0 && p_b > p_r && (p_b - p_r) <= 11) {
        int64_t ox, oy, ok;
        int odir;
        SpiralIndexToCoords(p_b, ox, oy, odir, ok, 4);
        first_overtake_k = static_cast<int>(ok);
      }
      prev_diff = p_b - p_r;

      n = p_r + 1;
      while (n < m_tot && (occ[n] || att_b[n])) ++n;
      if (n >= m_tot) break;
      place(n, 2);
      record_placement_events(n, 2, p_b);
      p_r = n;
      if (first_overtake_k == 0 && std::min(p_b, p_r) >= k6_start &&
          prev_diff > 0 && p_r > p_b && (p_r - p_b) <= 11) {
        int64_t ox, oy, ok;
        int odir;
        SpiralIndexToCoords(p_r, ox, oy, odir, ok, 4);
        first_overtake_k = static_cast<int>(ok);
      }
      prev_diff = p_b - p_r;

      int64_t trail = std::min(p_b, p_r);
      if (trail < visible_n) {
        int gap = static_cast<int>(std::abs(p_b - p_r));
        if (trail >= k5_start) {
          max_gap_after_k5 = std::max(max_gap_after_k5, gap);
        }
        int64_t x, y, tk;
        int dir;
        SpiralIndexToCoords(trail, x, y, dir, tk, 4);
        if (tk >= 1 && tk <= max_k) {
          max_gap_on_shell[tk] = std::max(max_gap_on_shell[tk], gap);
        }
      }
    }

    KinSeedPeriodicity res{};
    res.seed_name = sp.name;
    res.origin_seed = sp.seed_id;
    res.thm51_interiors_target_free = interiors_target_free;
    res.max_round_gap_after_k5 = max_gap_after_k5;

    std::vector<int> gray_counts(max_k + 1, 0);
    std::vector<int> max_non_alt_on_shell(max_k + 1, 0);
    // Single-shell 20-cell corner window signature at shell k:
    std::vector<std::vector<uint8_t>> win_exact(max_k + 1);
    std::vector<std::vector<uint8_t>> win_mod_swap(max_k + 1);
    // Index-window corner state W(k) = (W(k, c_0), ..., W(k, c_3)): the 24
    // indices on either side of the corner index c_e(k') of each of the shells
    // k' = k - 2, k - 1, k (at the shell junction this window runs 24 cells
    // into shell k' + 1) plus the player entering the corner zone
    // [c_e(k) - 5, c_e(k) + 5] first. It is a cross-check of the state Xi(k)
    // of the proof of Corollary 5.2, which is computed exactly below (xi_a2).
    std::vector<std::vector<uint8_t>> xi_exact(max_k + 1);
    std::vector<std::vector<uint8_t>> xi_mod_swap(max_k + 1);

    for (int64_t k = 1; k <= max_k; ++k) {
      int64_t base = (2 * k - 1) * (2 * k - 1);
      for (int64_t i = 0; i < 8 * k; ++i) {
        if (occ[base + i] == 0) ++gray_counts[k];
      }
      for (int e = 0; e < 4; ++e) {
        int64_t s_start = base + 2 * k * e;
        int prev_dist_diag = 0;
        for (int64_t p = 0; p < 2 * k; ++p) {
          int64_t idx = s_start + p;
          int64_t x, y, sk;
          int dir;
          SpiralIndexToCoords(idx, x, y, dir, sk, 4);
          int dist_diag = static_cast<int>(std::abs(std::abs(x) - std::abs(y)));
          if (occ[idx] == 0) {
            max_non_alt_on_shell[k] =
                std::max(max_non_alt_on_shell[k], dist_diag);
            if (k >= 5) {
              res.max_diag_dist_non_alternating =
                  std::max(res.max_diag_dist_non_alternating, dist_diag);
            }
          }
          if (p >= 1 && occ[idx] != 0 && occ[idx] == occ[idx - 1]) {
            int pair_dist = std::min(prev_dist_diag, dist_diag);
            max_non_alt_on_shell[k] =
                std::max(max_non_alt_on_shell[k], pair_dist);
            if (k >= 5) {
              res.max_diag_dist_non_alternating =
                  std::max(res.max_diag_dist_non_alternating, pair_dist);
            }
          }
          prev_dist_diag = dist_diag;
        }
      }
      if (k >= 5) {
        std::vector<uint8_t> we;
        for (int e = 0; e < 4; ++e) {
          int64_t c_ek = base + 2 * k * (e + 1) - 1;
          int lim = static_cast<int>(std::min<int64_t>(20, k - 1));
          for (int d = -20; d <= 20; ++d) {
            if (d < -lim || d > lim) {
              we.push_back(0);
            } else {
              we.push_back(occ[c_ek + d]);
            }
          }
        }
        win_exact[k] = we;
        uint8_t ref_c = we[0];
        std::vector<uint8_t> wm = we;
        if (ref_c == 2) {
          for (uint8_t& c : wm) {
            if (c == 1)
              c = 2;
            else if (c == 2)
              c = 1;
          }
        }
        win_mod_swap[k] = wm;
      }
      if (k >= 7) {
        std::vector<uint8_t> xe;
        for (int e = 0; e < 4; ++e) {
          for (int64_t kp = k - 2; kp <= k; ++kp) {
            int64_t bp = (2 * kp - 1) * (2 * kp - 1);
            int64_t c_ekp = bp + 2 * kp * (e + 1) - 1;
            int lim = static_cast<int>(std::min<int64_t>(24, 2 * kp - 1));
            for (int d = -24; d <= 24; ++d) {
              if (d < -lim || d > lim) {
                xe.push_back(0);
              } else {
                xe.push_back(occ[c_ekp + d]);
              }
            }
          }
          xe.push_back(zone_entry_order[k][e]);
        }
        xi_exact[k] = xe;
        int64_t c_0k = base + 2 * k - 1;
        uint8_t ref_c = occ[c_0k - 20];
        std::vector<uint8_t> xm = xe;
        if (ref_c == 2) {
          for (uint8_t& c : xm) {
            if (c == 1)
              c = 2;
            else if (c == 2)
              c = 1;
          }
        }
        xi_mod_swap[k] = xm;
      }
    }

    // The state Xi(k) of the proof of Corollary 5.2 (Appendix A.2), d = 2:
    // for each of the four corner regions c of shell k (the north-east,
    // north-west and south-west corners and the junction to shell k + 1, in
    // the order in which the pointers meet them), the colours of all cells of
    // the shells k - d, ..., k within Chebyshev distance 8d + 8 = 24 of the
    // corner point, read in corner coordinates (the offset (u, v) from the
    // corner point (k, k), turned by one quarter turn per corner; cells of
    // other shells get a fourth value), and the pointer bit
    // last_int_order[k][c] (the player whose pointer first reaches the last
    // cell of the edge interior before the zone of c).
    constexpr int kKinRadius = 2;
    constexpr int kXiDist = 8 * kKinRadius + 8;
    std::vector<std::vector<uint8_t>> xi_a2(max_k + 1);
    for (int64_t k = kKinRadius + 1; k <= max_k; ++k) {
      std::vector<uint8_t> xs;
      xs.reserve(4 * ((2 * kXiDist + 1) * (2 * kXiDist + 1) + 1));
      for (int e = 0; e < 4; ++e) {
        for (int u = -kXiDist; u <= kXiDist; ++u) {
          for (int v = -kXiDist; v <= kXiDist; ++v) {
            int64_t x = k + u, y = k + v;
            for (int q = 0; q < e; ++q) {  // quarter turn (x, y) -> (-y, x)
              const int64_t t = x;
              x = -y;
              y = t;
            }
            const int64_t s = std::max(std::abs(x), std::abs(y));
            if (s < k - kKinRadius || s > k) {
              xs.push_back(3);
            } else {
              xs.push_back(occ[CoordsToSpiralIndex(x, y)]);
            }
          }
        }
        xs.push_back(last_int_order[k][e]);
      }
      xi_a2[k] = std::move(xs);
    }

    // Certify Theorem 5.1 onset k_0 (Appendix A.2) directly from the "Gap and
    // alternation" inductive hypothesis on edge interiors I_{k,e}:
    // (1) k_0 lies beyond the first overtake on shell >= 2d + 2 = 6 and beyond
    //     all shells whose edge interiors have length 2k - (4d + 3) = 2k - 11 <
    //     4d + 6 = 14 (i.e. k_0 >= 13), AND
    // (2) at every edge interior I_{k,e} of the shells k_0 <= k <= max_k
    //     (including k_0 = 13 and k = 8d + 6 = 22), the first piece at index
    //     >= f_{k,e} is placed at f_{k,e} with the other pointer in Z_{k,e} or
    //     at f_{k,e} - 12, and the pointers enter each corner zone adjacent.
    // This floor, 13 = 4d + 5, is one shell more conservative than the floor
    // max(4d + 4, overtaking shell + 1) of the remark in §5.1, which
    // VerifyInwardCorollary52 (--mode=verify_cor52) uses and which gives
    // k0 = 12 for K_in. §5.1 quotes 13, and k2 = 27 either way, so the
    // reported k0 is kept.
    int k0_floor =
        (first_overtake_k >= 6) ? std::max(13, first_overtake_k) : max_k;
    auto shell_satisfies_thm51_hyp = [&](int64_t k) {
      if (max_gap_on_shell[k] > 12 || max_non_alt_on_shell[k] > 17) {
        return false;
      }
      for (int e = 0; e < 4; ++e) {
        if (!int_hyp_ok[k][e] || !zone_entry_adj[k][e]) return false;
      }
      return true;
    };
    // Scan down from the last shell max_k (k0 = max_k + 1 means that max_k
    // itself fails).
    int k0 = static_cast<int>(max_k) + 1;
    while (k0 > k0_floor && shell_satisfies_thm51_hyp(k0 - 1)) {
      --k0;
    }
    res.thm51_onset_k0 = k0;
    res.thm51_checked_max_k = static_cast<int>(max_k);
    res.thm51_inductive_hyp_holds =
        (k0 == 13 && shell_satisfies_thm51_hyp(13) &&
         shell_satisfies_thm51_hyp(22));

    // Corollary 5.2: k2 = max(k0 + d + 1, 9d + 9), Xi(k2) = Xi(k2 + T) for
    // the first return T of Xi(k2), the exact period of Xi on k2..max_k and
    // the first shell from which it holds, and the adjacency of the pointers
    // at the last cell of every edge interior of the shells k0..max_k.
    const int k2 = std::max(k0 + kKinRadius + 1, 9 * kKinRadius + 9);
    res.xi_k2 = k2;
    if (k2 <= max_k) {
      for (int64_t t = 1; k2 + t <= max_k; ++t) {
        if (xi_a2[k2 + t] == xi_a2[k2]) {
          res.xi_return_t = static_cast<int>(t);
          break;
        }
      }
    }
    for (int p = 1; p <= 500 && k2 + 2 * p <= max_k; ++p) {
      bool ok = true;
      for (int64_t k = k2; k + p <= max_k; ++k) {
        if (xi_a2[k] != xi_a2[k + p]) {
          ok = false;
          break;
        }
      }
      if (ok) {
        res.xi_a2_period = p;
        int onset = k2;
        while (onset > kKinRadius + 1 &&
               xi_a2[onset - 1] == xi_a2[onset - 1 + p]) {
          --onset;
        }
        res.xi_a2_onset_k = onset;
        break;
      }
    }
    res.xi_pointers_adjacent = (k0 <= max_k);
    for (int64_t k = k0; k <= max_k; ++k) {
      for (int e = 0; e < 4; ++e) {
        if (!last_int_adj[k][e]) res.xi_pointers_adjacent = false;
      }
    }

    // Find smallest period p of gray_counts and onset k_0 (requiring at least
    // one full period of comparison so p cannot match vacuously).
    for (int p = 1; p <= 300 && 50 + 2 * p <= max_k; ++p) {
      bool matches_tail = true;
      for (int64_t k = 50; k + p <= max_k; ++k) {
        if (gray_counts[k] != gray_counts[k + p]) {
          matches_tail = false;
          break;
        }
      }
      if (matches_tail) {
        res.gray_period = p;
        int onset = 50;
        while (onset > 1 &&
               gray_counts[onset - 1] == gray_counts[onset - 1 + p]) {
          --onset;
        }
        res.gray_onset_k = onset;
        int sum_g = 0;
        for (int i = 0; i < p; ++i) sum_g += gray_counts[onset + i];
        res.gray_per_period = sum_g;
        res.gamma = Rational::Make(sum_g, 2 * p);
        break;
      }
    }

    // Find smallest period of win_mod_swap and win_exact without clamping onset
    // at 21.
    for (int p = 1; p <= 300 && 25 + 2 * p <= max_k; ++p) {
      bool ok = true;
      for (int64_t k = 25; k + p <= max_k; ++k) {
        if (win_mod_swap[k] != win_mod_swap[k + p]) {
          ok = false;
          break;
        }
      }
      if (ok) {
        res.window_period_mod_swap = p;
        int onset = 25;
        while (onset > 5 &&
               win_mod_swap[onset - 1] == win_mod_swap[onset - 1 + p]) {
          --onset;
        }
        res.window_onset_k = onset;
        break;
      }
    }
    for (int p = 1; p <= 500 && 25 + 2 * p <= max_k; ++p) {
      bool ok = true;
      for (int64_t k = 25; k + p <= max_k; ++k) {
        if (win_exact[k] != win_exact[k + p]) {
          ok = false;
          break;
        }
      }
      if (ok) {
        res.window_period_exact = p;
        break;
      }
    }

    // Find smallest period of the index-window corner state W(k) (24-cell
    // windows on shells k - 2..k plus the 1-bit zone-entry pointer order).
    for (int p = 1; p <= 300 && 30 + 2 * p <= max_k; ++p) {
      bool ok = true;
      for (int64_t k = 30; k + p <= max_k; ++k) {
        if (xi_mod_swap[k] != xi_mod_swap[k + p]) {
          ok = false;
          break;
        }
      }
      if (ok) {
        res.xi_period_mod_swap = p;
        int onset = 30;
        while (onset > 7 &&
               xi_mod_swap[onset - 1] == xi_mod_swap[onset - 1 + p]) {
          --onset;
        }
        res.xi_onset_k = onset;
        break;
      }
    }
    for (int p = 1; p <= 500 && 30 + 2 * p <= max_k; ++p) {
      bool ok = true;
      for (int64_t k = 30; k + p <= max_k; ++k) {
        if (xi_exact[k] != xi_exact[k + p]) {
          ok = false;
          break;
        }
      }
      if (ok) {
        res.xi_period_exact = p;
        break;
      }
    }

    const int exp_period = (sp.seed_id == 4 || sp.seed_id == 1) ? 31 : 217;
    const int exp_gray_per = (sp.seed_id == 4 || sp.seed_id == 1) ? 64 : 432;
    if (!res.thm51_interiors_target_free || !res.thm51_inductive_hyp_holds ||
        res.xi_k2 != 27 || res.max_round_gap_after_k5 > 12 ||
        res.max_diag_dist_non_alternating != 5 || res.window_onset_k == 0 ||
        res.window_onset_k > 22 || res.xi_onset_k == 0 || res.xi_onset_k > 25 ||
        res.gray_period != exp_period || res.gray_per_period != exp_gray_per ||
        res.window_period_mod_swap != exp_period ||
        res.window_period_exact != exp_period ||
        res.xi_period_mod_swap != exp_period ||
        res.xi_period_exact != exp_period || res.xi_return_t != exp_period ||
        res.xi_a2_period != exp_period || res.xi_a2_onset_k == 0 ||
        res.xi_a2_onset_k > res.xi_k2 || !res.xi_pointers_adjacent) {
      all_ok = false;
    }
    results->push_back(res);

    oss << "  - " << res.seed_name << ": k0=" << res.thm51_onset_k0
        << " (induction hypotheses of Theorem 5.1 hold at every edge interior "
           "of the shells "
        << res.thm51_onset_k0 << ".." << res.thm51_checked_max_k
        << ", incl. k=22: " << (res.thm51_inductive_hyp_holds ? "yes" : "no")
        << "; k2 = max(k0 + d + 1, 9d + 9) = " << res.xi_k2
        << "), gray period=" << res.gray_period
        << " (onset k=" << res.gray_onset_k
        << "), gray/period=" << res.gray_per_period
        << ", gamma=" << res.gamma.ToString()
        << ", auxiliary 24-index corner window state (not the Xi of A.2) "
           "period="
        << res.xi_period_mod_swap << " up to colour exchange (exact "
        << res.xi_period_exact << ", onset k=" << res.xi_onset_k
        << " up to colour exchange), 20-cell window period="
        << res.window_period_mod_swap << " (exact " << res.window_period_exact
        << ", onset k=" << res.window_onset_k
        << " <= 22), max gap=" << res.max_round_gap_after_k5
        << ", max non-alt diag dist=" << res.max_diag_dist_non_alternating
        << "\n";
    oss << "    Xi(k) of Corollary 5.2 (cells of the shells k-2..k within "
           "distance 24 of each corner point, and the pointer order at the "
           "last cell of the edge interior before each zone): Xi("
        << res.xi_k2 << ") == Xi(" << res.xi_k2 + exp_period
        << "): " << (res.xi_return_t == exp_period ? "yes" : "NO")
        << " (first return of Xi(" << res.xi_k2
        << ") after T=" << res.xi_return_t << " shells); exact period "
        << res.xi_a2_period << " on " << res.xi_k2 << ".." << max_k
        << ", periodic from k=" << res.xi_a2_onset_k
        << "; pointers adjacent at the last cell of every edge interior of "
           "the shells "
        << res.thm51_onset_k0 << ".." << max_k << ": "
        << (res.xi_pointers_adjacent ? "yes" : "NO") << "\n";
  }

  if (report) *report = oss.str();
  return all_ok;
}

InwardCor52Result VerifyInwardCorollary52(const InwardCor52Options& opts) {
  InwardCor52Result res;
  std::ostringstream oss;
  std::string parse_err;
  const std::vector<Offset> offs =
      ParseOffsetList(opts.offsets, OffsetOrder::kRightFwd, &parse_err);
  const int64_t max_k = opts.max_k;
  int d = 0;
  bool all_inward = !offs.empty();
  for (const Offset& o : offs) {
    d = std::max({d, std::abs(o.right), std::abs(o.fwd)});
    if (o.right > -1) all_inward = false;
  }
  res.d = d;
  res.all_inward = all_inward;
  // The constants of Theorem 5.1 and Corollary 5.2 for the radius d.
  const int zone_half = 2 * d + 1;   // zone [c - (2d + 1), c + (2d + 1)]
  const int zone_len = 4 * d + 3;    // |Z|
  const int gap_bound = 4 * d + 4;   // Theorem 5.1(1)
  const int alt_dist = 6 * d + 5;    // Theorem 5.1(2)
  const int xi_dist = 8 * d + 8;     // radius of Xi(k, c)
  const int k1 = 2 * d + 2;          // beyond the forward targets of the seed
  const int k_step_min = 4 * d + 4;  // the induction step needs k >= 4d + 4
  res.k1 = k1;
  const char* const kSeedNames[6] = {"directional (1, 0) [Right]",
                                     "directional (0, 1) [Up]",
                                     "directional (-1, 0) [Left]",
                                     "directional (0, -1) [Down]",
                                     "null",
                                     "symmetrized"};
  const bool seed_ok = opts.origin_seed >= 0 && opts.origin_seed <= 5;
  oss << "  P = {" << opts.offsets << "} (right:fwd), d = " << d
      << ", all offsets inward: " << (all_inward ? "yes" : "NO") << ", "
      << (seed_ok ? kSeedNames[opts.origin_seed] : "invalid") << " seed, "
      << "max_k = " << max_k << "\n";
  if (!all_inward || !seed_ok || max_k < 9 * d + 11) {
    oss << "  Not applicable: Theorem 5.1 needs a purely inward P, and the "
           "check needs a seed in 0..5 and max_k >= 9d + 11 = "
        << 9 * d + 11 << "\n";
    res.k0 = static_cast<int>(max_k) + 1;
    res.report = oss.str();
    return res;
  }

  std::vector<std::array<Vec2, 4>> rot(offs.size());
  for (size_t i = 0; i < offs.size(); ++i) {
    for (int dir = 0; dir < 4; ++dir) {
      rot[i][dir] = RotateOffset(offs[i].fwd, offs[i].right, dir);
    }
  }
  const int64_t sim_k = max_k + 2 * d + 6;
  const int64_t m_tot = (2 * sim_k + 1) * (2 * sim_k + 1);
  const int64_t visible_n = (2 * max_k + 1) * (2 * max_k + 1);
  const int64_t settle_n = (2 * (max_k + 2) + 1) * (2 * (max_k + 2) + 1);
  const int64_t k1_start = (2 * k1 - 1) * (2 * k1 - 1);
  std::vector<uint8_t> occ(m_tot, 0), att_b(m_tot, 0), att_r(m_tot, 0);

  // Corner index c_e(k) (e = 3: the last cell of shell k, the junction) and
  // the edge interior I_{k,e} = [f, g] before it: f = c_{e-1}(k) + 2d + 2
  // (c_{-1}(k) = c_3(k - 1)), g = c_e(k) - (2d + 2).
  auto corner_index = [](int64_t k, int64_t e) {
    return (2 * k - 1) * (2 * k - 1) + 2 * k * (e + 1) - 1;
  };
  auto interior_f = [&](int64_t k, int64_t e) {
    return corner_index(k, e - 1) + zone_half + 1;
  };
  auto interior_g = [&](int64_t k, int64_t e) {
    return corner_index(k, e) - zone_half - 1;
  };

  auto place = [&](int64_t n, uint8_t color) {
    occ[n] = color;
    std::vector<uint8_t>& target_att = (color == 1) ? att_b : att_r;
    if (n == 0) {
      if (opts.origin_seed == 4) return;
      for (int dir = 0; dir < 4; ++dir) {
        if (opts.origin_seed != 5 && opts.origin_seed != dir) continue;
        for (size_t i = 0; i < offs.size(); ++i) {
          const int64_t t = CoordsToSpiralIndex(rot[i][dir].dx, rot[i][dir].dy);
          if (t >= 0 && t < m_tot) target_att[t] = 1;
        }
      }
      return;
    }
    int64_t x, y, k;
    int dir;
    SpiralIndexToCoords(n, x, y, dir, k, 4);
    for (size_t i = 0; i < offs.size(); ++i) {
      const int64_t t =
          CoordsToSpiralIndex(x + rot[i][dir].dx, y + rot[i][dir].dy);
      if (t >= 0 && t < m_tot) target_att[t] = 1;
    }
  };

  std::vector<int> max_gap_on_shell(max_k + 1, 0);
  std::vector<std::array<bool, 4>> int_hyp_ok(max_k + 2,
                                              {false, false, false, false});
  std::vector<std::array<uint8_t, 4>> last_int_order(max_k + 2, {0, 0, 0, 0});
  std::vector<std::array<bool, 4>> last_int_adj(max_k + 2,
                                                {false, false, false, false});
  bool interiors_target_free = true;
  int64_t next_int_k = k1, next_int_e = 0;
  int64_t next_last_k = k1, next_last_e = 0;

  auto record_placement_events = [&](int64_t n, uint8_t color,
                                     int64_t other_p) {
    // Lemma A.2: no forward target (an attacked index t > n) of a piece lies
    // in an edge interior of a shell k1..max_k.
    if (n > 0) {
      int64_t x, y, k;
      int dir;
      SpiralIndexToCoords(n, x, y, dir, k, 4);
      for (size_t i = 0; i < offs.size(); ++i) {
        const int64_t t =
            CoordsToSpiralIndex(x + rot[i][dir].dx, y + rot[i][dir].dy);
        if (t <= n || t < k1_start || t >= visible_n) continue;
        int64_t tx, ty, tk;
        int tdir;
        SpiralIndexToCoords(t, tx, ty, tdir, tk, 4);
        const int64_t te = (t - (2 * tk - 1) * (2 * tk - 1)) / (2 * tk);
        if (t >= interior_f(tk, te) && t <= interior_g(tk, te)) {
          interiors_target_free = false;
        }
      }
    }
    // Step 2: the first placement at an index >= f, at f, with the other
    // pointer in the zone Z = [f - (4d + 3), f - 1] or at f - (4d + 4).
    while (next_int_k <= max_k + 1) {
      const int64_t f = interior_f(next_int_k, next_int_e);
      if (n < f) break;
      int_hyp_ok[next_int_k][next_int_e] =
          (n == f && other_p >= f - zone_len - 1 && other_p <= f - 1);
      if (++next_int_e == 4) {
        next_int_e = 0;
        ++next_int_k;
      }
    }
    // The pointer bit of Xi(k, c): the player whose pointer first reaches the
    // last cell g of the edge interior before the zone of c, and whether the
    // other pointer is then at g - 1.
    while (next_last_k <= max_k + 1) {
      const int64_t g = interior_g(next_last_k, next_last_e);
      if (n < g) break;
      last_int_order[next_last_k][next_last_e] = color;
      last_int_adj[next_last_k][next_last_e] = (n == g && other_p == g - 1);
      if (++next_last_e == 4) {
        next_last_e = 0;
        ++next_last_k;
      }
    }
  };

  int64_t p_b = -1, p_r = -1;
  int64_t prev_diff = 0;
  int first_overtake_k = 0;
  auto note_overtake = [&](int64_t leader, int64_t trailer) {
    if (first_overtake_k == 0 && trailer >= k1_start && leader > trailer &&
        leader - trailer <= zone_len) {
      int64_t ox, oy, ok;
      int odir;
      SpiralIndexToCoords(leader, ox, oy, odir, ok, 4);
      first_overtake_k = static_cast<int>(ok);
    }
  };
  while (p_b < settle_n || p_r < settle_n) {
    int64_t n = p_b + 1;
    while (n < m_tot && (occ[n] || att_r[n])) ++n;
    if (n >= m_tot) break;
    place(n, 1);
    record_placement_events(n, 1, p_r);
    p_b = n;
    if (prev_diff < 0) note_overtake(p_b, p_r);
    prev_diff = p_b - p_r;

    n = p_r + 1;
    while (n < m_tot && (occ[n] || att_b[n])) ++n;
    if (n >= m_tot) break;
    place(n, 2);
    record_placement_events(n, 2, p_b);
    p_r = n;
    if (prev_diff > 0) note_overtake(p_r, p_b);
    prev_diff = p_b - p_r;

    const int64_t trail = std::min(p_b, p_r);
    if (trail >= 1 && trail < visible_n) {
      int64_t x, y, tk;
      int dir;
      SpiralIndexToCoords(trail, x, y, dir, tk, 4);
      max_gap_on_shell[tk] =
          std::max(max_gap_on_shell[tk], static_cast<int>(std::abs(p_b - p_r)));
    }
  }
  res.first_overtake_k = first_overtake_k;
  res.interiors_target_free = interiors_target_free;

  // Theorem 5.1(2) on shell k: the largest distance from the diagonals of a
  // gray cell or of a non-alternating adjacent pair of a side.
  std::vector<int> max_non_alt_on_shell(max_k + 1, 0);
  for (int64_t k = 1; k <= max_k; ++k) {
    for (int e = 0; e < 4; ++e) {
      const int64_t s_start = (2 * k - 1) * (2 * k - 1) + 2 * k * e;
      int prev_dist = 0;
      for (int64_t p = 0; p < 2 * k; ++p) {
        const int64_t idx = s_start + p;
        int64_t x, y, sk;
        int dir;
        SpiralIndexToCoords(idx, x, y, dir, sk, 4);
        const int dist = static_cast<int>(std::abs(std::abs(x) - std::abs(y)));
        if (occ[idx] == 0) {
          max_non_alt_on_shell[k] = std::max(max_non_alt_on_shell[k], dist);
        }
        if (p >= 1 && occ[idx] != 0 && occ[idx] == occ[idx - 1]) {
          max_non_alt_on_shell[k] =
              std::max(max_non_alt_on_shell[k], std::min(prev_dist, dist));
        }
        prev_dist = dist;
      }
    }
  }

  // k0: scan down from max_k while the shell satisfies the hypotheses.
  auto shell_ok = [&](int64_t k) {
    if (max_gap_on_shell[k] > gap_bound) return false;
    if (max_non_alt_on_shell[k] > alt_dist) return false;
    for (int e = 0; e < 4; ++e) {
      if (!int_hyp_ok[k][e]) return false;
    }
    return true;
  };
  const int64_t k0_floor =
      (first_overtake_k > 0)
          ? std::max<int64_t>(k_step_min, first_overtake_k + 1)
          : max_k + 1;
  int64_t k0 = max_k + 1;
  while (k0 > k0_floor && shell_ok(k0 - 1)) --k0;
  res.k0 = static_cast<int>(k0);
  res.pointers_adjacent = (k0 <= max_k);
  for (int64_t k = k0; k <= max_k; ++k) {
    res.max_gap_from_k0 = std::max(res.max_gap_from_k0, max_gap_on_shell[k]);
    res.max_non_alt_dist_from_k0 =
        std::max(res.max_non_alt_dist_from_k0, max_non_alt_on_shell[k]);
    for (int e = 0; e < 4; ++e) {
      if (!last_int_adj[k][e]) res.pointers_adjacent = false;
    }
  }

  // Xi(k) of the proof of Corollary 5.2, as in VerifyKinCorollary52 with
  // radius 8d + 8 and the shells k - d..k (cells of other shells get a
  // fourth value).
  std::vector<std::vector<uint8_t>> xi(max_k + 1);
  for (int64_t k = k1; k <= max_k; ++k) {
    std::vector<uint8_t> xs;
    xs.reserve(4 * ((2 * xi_dist + 1) * (2 * xi_dist + 1) + 1));
    for (int e = 0; e < 4; ++e) {
      for (int u = -xi_dist; u <= xi_dist; ++u) {
        for (int v = -xi_dist; v <= xi_dist; ++v) {
          int64_t x = k + u, y = k + v;
          for (int q = 0; q < e; ++q) {  // quarter turn (x, y) -> (-y, x)
            const int64_t t = x;
            x = -y;
            y = t;
          }
          const int64_t s = std::max(std::abs(x), std::abs(y));
          if (s < k - d || s > k) {
            xs.push_back(3);
          } else {
            xs.push_back(occ[CoordsToSpiralIndex(x, y)]);
          }
        }
      }
      xs.push_back(last_int_order[k][e]);
    }
    xi[k] = std::move(xs);
  }
  const int64_t k2 = std::max<int64_t>(k0 + d + 1, 9 * d + 9);
  res.k2 = static_cast<int>(k2);
  bool xi_consistent = false;
  if (k2 <= max_k) {
    for (int64_t t = 1; k2 + t <= max_k; ++t) {
      if (xi[k2 + t] == xi[k2]) {
        res.xi_return_t = static_cast<int>(t);
        break;
      }
    }
  }
  if (res.xi_return_t > 0) {
    xi_consistent = true;
    for (int64_t k = k2; k + res.xi_return_t <= max_k; ++k) {
      if (xi[k] != xi[k + res.xi_return_t]) xi_consistent = false;
    }
  }
  // The exact period of Xi on k2..max_k and the first shell from which it
  // holds. Once Xi(k2 + T) = Xi(k2) is certified (Xi(k) == Xi(k + T) on
  // k2..max_k), the first return T is the exact period, also when max_k <
  // k2 + 2T; otherwise search for a period seen at least twice.
  auto set_period = [&](int64_t p) {
    res.xi_period = static_cast<int>(p);
    int64_t onset = k2;
    while (onset > k1 && xi[onset - 1] == xi[onset - 1 + p]) --onset;
    res.xi_onset_k = static_cast<int>(onset);
  };
  if (res.xi_return_t > 0 && xi_consistent) {
    set_period(res.xi_return_t);
  } else {
    for (int64_t p = 1; k2 + 2 * p <= max_k; ++p) {
      bool ok = true;
      for (int64_t k = k2; k + p <= max_k && ok; ++k) {
        ok = (xi[k] == xi[k + p]);
      }
      if (ok) {
        set_period(p);
        break;
      }
    }
  }

  // The cells (k, -k + j): inside the window of Xi(k) at the junction corner
  // (k, -k) (Chebyshev distance j <= 8d + 8, on shell k for k >= k2), and
  // Black on every shell black_from_k..max_k by direct simulation.
  const bool check_cells = !opts.black_east_cells.empty();
  res.black_cells_in_xi = true;
  res.black_cells_ok = true;
  for (int j : opts.black_east_cells) {
    if (j < 0 || j > xi_dist || j > 2 * k2) res.black_cells_in_xi = false;
  }
  for (int64_t k = opts.black_from_k; k <= max_k && check_cells; ++k) {
    for (int j : opts.black_east_cells) {
      if (j < 0 || j > 2 * k || occ[CoordsToSpiralIndex(k, -k + j)] != 1) {
        if (res.black_cells_ok) res.black_first_bad_k = k;
        res.black_cells_ok = false;
      }
    }
  }

  const bool thm51_ok = res.interiors_target_free && first_overtake_k > 0 &&
                        k0 <= max_k && res.pointers_adjacent;
  // The cells are certified on every shell k >= black_from_k only if a full
  // period of T consecutive shells from max(k2, black_from_k) was simulated.
  res.certified =
      thm51_ok && res.xi_return_t > 0 && xi_consistent &&
      (!check_cells ||
       (res.black_cells_in_xi && res.black_cells_ok && opts.black_from_k >= 1 &&
        std::max<int64_t>(k2, opts.black_from_k) + res.xi_return_t - 1 <=
            max_k));

  oss << "  Theorem 5.1: k1 = 2d + 2 = " << k1
      << "; no forward target in an edge interior of the shells " << k1 << ".."
      << max_k << " (Lemma A.2): " << (res.interiors_target_free ? "yes" : "NO")
      << "; first overtaking placement (pointers within 4d + 3 = " << zone_len
      << ") on shell " << first_overtake_k << "\n";
  oss << "    k0 = " << k0
      << " (>= max(4d + 4, overtaking shell + 1) = " << k0_floor
      << ", the floor of the remark in Section 5.1; --mode=verify_kin uses "
         "the more conservative 4d + 5"
      << "): at every edge interior I = [f, g] of the shells " << k0 << ".."
      << max_k
      << " the first placement at an index >= f is at f with the other "
         "pointer in the zone before I or at the cell before it; max round-end "
         "gap "
      << res.max_gap_from_k0 << " <= 4d + 4 = " << gap_bound
      << "; gray cells and non-alternating pairs within "
      << res.max_non_alt_dist_from_k0 << " <= 6d + 5 = " << alt_dist
      << " of the diagonals; pointers adjacent at the last cell of every edge "
         "interior: "
      << (res.pointers_adjacent ? "yes" : "NO") << "\n";
  oss << "  Corollary 5.2: Xi(k) = cells of the shells k-" << d
      << "..k within distance 8d + 8 = " << xi_dist
      << " of each corner point and the pointer order at the last cell of the "
         "edge interior before each zone; k2 = max(k0 + d + 1, 9d + 9) = "
      << k2 << "; Xi(" << k2 << ") == Xi(" << k2 + res.xi_return_t
      << "): " << (res.xi_return_t > 0 ? "yes" : "NO")
      << " (first return after T=" << res.xi_return_t
      << " shells; Xi(k) == Xi(k + T) for " << k2
      << " <= k <= " << max_k - res.xi_return_t << ": "
      << (xi_consistent ? "yes" : "NO") << "); exact period " << res.xi_period
      << " on " << k2 << ".." << max_k << ", periodic from k=" << res.xi_onset_k
      << "\n";
  if (check_cells) {
    oss << "  Cells (k, -k + j), j in {";
    for (size_t i = 0; i < opts.black_east_cells.size(); ++i) {
      oss << (i ? ", " : "") << opts.black_east_cells[i];
    }
    oss << "}: in the window of Xi(k) at the junction corner (k, -k): "
        << (res.black_cells_in_xi ? "yes" : "NO") << "; Black on every shell "
        << opts.black_from_k << " <= k <= " << max_k
        << " (direct simulation): " << (res.black_cells_ok ? "yes" : "NO");
    if (!res.black_cells_ok) {
      oss << " (first failure k=" << res.black_first_bad_k << ")";
    }
    oss << "\n";
  }
  oss << "  Certified: " << (res.certified ? "yes" : "NO");
  if (res.certified) {
    oss << " (Xi(k + " << res.xi_return_t << ") = Xi(k) for every k >= " << k2;
    if (check_cells) {
      oss << ", so the cells are Black on every shell k >= "
          << opts.black_from_k;
    }
    oss << ")";
  }
  oss << "\n";
  res.report = oss.str();
  return res;
}

// =============================================================================
// The finite checks of Section 6.3 (Appendix A.3) and the Theorem 6.1 search
// =============================================================================

namespace {

// Returns the P6 single-wall row omega_j(tau - offset) of Proposition 4.3,
// where left_color is 1 (B) or 2 (R) and right_color is 3 - left_color.
// In Proposition 4.3, a(j) = floor(7*j / 3). For j = 0,1,2:
//   j = 0: a(0) = 0 (sharp, no Gray)
//   j = 1: a(1) = 2 (Gray at tau = offset + 2)
//   j = 2: a(2) = 4 (Gray at tau = offset + 4)
// When parameterized by the switch position `sw` in a given row and whether
// that row has a Gray cell at `sw`:
//   Phase m in {0, 1, 2} of an orbit wall at row k-1 with switch at `sw`:
//   - m = 0 (corresponds to j=0 -> j=1):
//       row k-2 is sharp at sw - 2; row k-1 has Gray at sw.
//   - m = 1 (corresponds to j=1 -> j=2):
//       row k-2 has Gray at sw - 2; row k-1 has Gray at sw.
//   - m = 2 (corresponds to j=2 -> j=3):
//       row k-2 has Gray at sw - 3; row k-1 is sharp at sw.
struct OrbitWallSpec {
  int phase;      // 0, 1, or 2
  int64_t sw_k1;  // switch position in row k-1
  int64_t sw_k2() const { return sw_k1 - (phase == 2 ? 3 : 2); }
  bool gray_k1() const { return phase != 2; }
  bool gray_k2() const { return phase != 0; }
};

struct MultiWallRow {
  uint8_t left_tail = 1;
  uint8_t right_tail = 2;
  int64_t left_pos = 0;
  std::vector<uint8_t> word;

  uint8_t At(int64_t tau) const {
    if (tau < left_pos) return left_tail;
    int64_t idx = tau - left_pos;
    if (idx >= static_cast<int64_t>(word.size())) return right_tail;
    return word[idx];
  }

  void Canonicalize() {
    size_t start = 0;
    while (start < word.size() && word[start] == left_tail) ++start;
    size_t end = word.size();
    while (end > start && word[end - 1] == right_tail) --end;
    left_pos += static_cast<int64_t>(start);
    if (start > 0 || end < word.size()) {
      word = std::vector<uint8_t>(word.begin() + start, word.begin() + end);
    } else if (start == end) {
      left_pos = 0;
      word.clear();
    }
  }

  // Number of color changes in the non-gray subsequence of this row.
  int CountWalls() const {
    uint8_t last_c = left_tail;
    int walls = 0;
    for (uint8_t c : word) {
      if (c == 1 || c == 2) {
        if (c != last_c) {
          ++walls;
          last_c = c;
        }
      }
    }
    if (right_tail != last_c) ++walls;
    return walls;
  }

  bool HasAdjacentGrayCells() const {
    for (size_t i = 0; i + 1 < word.size(); ++i) {
      if (word[i] == 0 && word[i + 1] == 0) return true;
    }
    return false;
  }

  bool operator==(const MultiWallRow& o) const {
    return left_tail == o.left_tail && right_tail == o.right_tail &&
           left_pos == o.left_pos && word == o.word;
  }
  bool operator<(const MultiWallRow& o) const {
    return std::tie(left_tail, right_tail, left_pos, word) <
           std::tie(o.left_tail, o.right_tail, o.left_pos, o.word);
  }
};

// Computes V(k): the number of color changes in the non-gray subsequence of
// the interleaved sequence M_k(p) where row k' in {k-1, k} sits at
// p = 2*tau - 3*k'.
int ComputeInterleavedVariationP6(const MultiWallRow& row_km1,
                                  const MultiWallRow& row_k, int64_t k) {
  int64_t tmin = std::min(row_km1.left_pos, row_k.left_pos) - 4;
  int64_t tmax =
      std::max(row_km1.left_pos + static_cast<int64_t>(row_km1.word.size()),
               row_k.left_pos + static_cast<int64_t>(row_k.word.size())) +
      4;
  int64_t p_min = 2 * tmin - 3 * k - 4;
  int64_t p_max = 2 * tmax - 3 * (k - 1) + 4;
  uint8_t last_c = row_k.left_tail;
  int changes = 0;
  for (int64_t p = p_min; p <= p_max; ++p) {
    // Check if p == 2*tau - 3*k' for k' = k-1 or k' = k
    uint8_t c = 0;
    if ((p + 3 * k) % 2 == 0) {
      int64_t tau = (p + 3 * k) / 2;
      c = row_k.At(tau);
    } else {
      int64_t tau = (p + 3 * (k - 1)) / 2;
      c = row_km1.At(tau);
    }
    if (c == 1 || c == 2) {
      if (c != last_c) {
        ++changes;
        last_c = c;
      }
    }
  }
  if (row_k.right_tail != last_c) ++changes;
  return changes;
}

}  // namespace

OrbitWallsCheckResult VerifyP6OrbitWalls() {
  OrbitWallsCheckResult res{};
  res.no_row_exceeds_orbit_count = true;
  res.spacing_ge_2_never_interacts = true;
  res.variation_never_increases_without_undecided = true;

  auto build_pair = [](const std::vector<OrbitWallSpec>& specs)
      -> std::pair<MultiWallRow, MultiWallRow> {
    int m = static_cast<int>(specs.size());
    uint8_t left_t = 1;
    uint8_t right_t = (m % 2 == 1) ? 2 : 1;

    auto make_one = [&](bool is_k1) {
      int64_t lo = specs[0].sw_k2() - 2;
      int64_t hi = specs.back().sw_k1 + 4;
      std::vector<uint8_t> w;
      for (int64_t tau = lo; tau < hi; ++tau) {
        uint8_t col = left_t;
        for (int i = 0; i < m; ++i) {
          int64_t sw = is_k1 ? specs[i].sw_k1 : specs[i].sw_k2();
          bool g = is_k1 ? specs[i].gray_k1() : specs[i].gray_k2();
          uint8_t after_col = (i % 2 == 0) ? 2 : 1;
          if (tau == sw && g) {
            col = 0;
            break;
          } else if (tau >= sw + (g ? 1 : 0)) {
            col = after_col;
          }
        }
        w.push_back(col);
      }
      MultiWallRow r{left_t, right_t, lo, std::move(w)};
      r.Canonicalize();
      return r;
    };
    return {make_one(false), make_one(true)};
  };

  auto check_config = [&](int m, const std::vector<OrbitWallSpec>& specs) {
    auto [r_km2, r_km1] = build_pair(specs);
    // Require that both initial rows actually have `m` walls (domains not
    // collapsed at t=0):
    if (r_km2.CountWalls() < m || r_km1.CountWalls() < m) return false;

    bool any_branch_annihilates = false;
    bool any_branch_persists = false;

    auto normalize_pair = [](MultiWallRow a, MultiWallRow b) {
      int64_t shift = b.word.empty() ? a.left_pos : b.left_pos;
      a.left_pos -= shift;
      b.left_pos -= shift;
      return std::make_pair(std::move(a), std::move(b));
    };

    auto dfs = [&](auto& self, MultiWallRow prev2, MultiWallRow prev1,
                   int64_t step_k,
                   std::set<std::pair<MultiWallRow, MultiWallRow>> seen,
                   std::vector<OrbitWallSpec> ideal_specs,
                   bool ideal_still_valid) -> void {
      int64_t tmin = std::min(prev1.left_pos + 2, prev2.left_pos + 4) - 1;
      int64_t tmax = std::max(
          prev1.left_pos + static_cast<int64_t>(prev1.word.size()) + 4,
          prev2.left_pos + static_cast<int64_t>(prev2.word.size()) + 5);
      std::vector<uint8_t> raw_w;
      std::vector<size_t> u_pos;
      for (int64_t tau = tmin; tau < tmax; ++tau) {
        uint8_t c =
            EvalPhi({prev1.At(tau - 2), prev1.At(tau - 3), prev2.At(tau - 4)});
        if (c == 3) u_pos.push_back(raw_w.size());
        raw_w.push_back(c);
      }

      // Advance ideal_specs by 1 step to check spacing >= 2 superposition
      std::vector<OrbitWallSpec> next_specs = ideal_specs;
      bool min_spacing_ge_2 = ideal_still_valid;
      for (int i = 0; i < m; ++i) {
        if (i + 1 < m) {
          if (ideal_specs[i + 1].sw_k1 - ideal_specs[i].sw_k1 < 2 ||
              ideal_specs[i + 1].sw_k2() - ideal_specs[i].sw_k2() < 2) {
            min_spacing_ge_2 = false;
          }
        }
        int next_p = (ideal_specs[i].phase + 1) % 3;
        int64_t step_adv = (next_p == 2) ? 3 : 2;
        next_specs[i] = {next_p, ideal_specs[i].sw_k1 + step_adv};
      }
      for (int i = 0; i + 1 < m; ++i) {
        if (next_specs[i + 1].sw_k1 - next_specs[i].sw_k1 < 2) {
          min_spacing_ge_2 = false;
        }
      }

      int v_before = ComputeInterleavedVariationP6(prev2, prev1, step_k - 1);
      int num_u = static_cast<int>(u_pos.size());
      res.max_undecided_in_row = std::max(res.max_undecided_in_row, num_u);
      if (num_u > 4) {
        ++res.rows_with_gt4_undecided;
      }
      // Branch exhaustively over all 2^num_u assignments (without sharing bits)
      int combos = (num_u == 0) ? 1 : (1 << std::min(num_u, 10));

      for (int mask = 0; mask < combos; ++mask) {
        std::vector<uint8_t> bw = raw_w;
        for (int b = 0; b < num_u; ++b) {
          bw[u_pos[b]] = ((mask >> b) & 1) ? 2 : 1;
        }
        MultiWallRow cur{prev1.left_tail, prev1.right_tail, tmin,
                         std::move(bw)};
        cur.Canonicalize();

        int walls = cur.CountWalls();
        if (walls > m) res.no_row_exceeds_orbit_count = false;

        if (num_u == 0) {
          int v_after = ComputeInterleavedVariationP6(prev1, cur, step_k);
          if (v_after > v_before) {
            res.variation_never_increases_without_undecided = false;
          }
        }

        if (min_spacing_ge_2) {
          auto [id_km2, id_km1] = build_pair(next_specs);
          if (!(cur == id_km1)) {
            res.spacing_ge_2_never_interacts = false;
          }
        }

        auto norm = normalize_pair(prev1, cur);
        res.max_steps_to_repeat =
            std::max<int>(res.max_steps_to_repeat, step_k);
        if (seen.count(norm)) {
          if (walls < m && (m - walls) % 2 == 0) {
            any_branch_annihilates = true;
          } else if (walls == m) {
            any_branch_persists = true;
          }
          continue;
        }
        if (step_k >= 60) {
          ++res.branches_cut_at_60;
          continue;
        }
        auto next_seen = seen;
        next_seen.insert(norm);
        self(self, prev1, std::move(cur), step_k + 1, std::move(next_seen),
             next_specs, min_spacing_ge_2);
      }
    };

    std::set<std::pair<MultiWallRow, MultiWallRow>> init_seen;
    init_seen.insert(normalize_pair(r_km2, r_km1));
    dfs(dfs, r_km2, r_km1, 2, std::move(init_seen), specs, true);

    if (any_branch_annihilates && any_branch_persists) {
      res.pointer_order_dependent_configs++;
    }
    return true;
  };

  // Enumerate all 3^M phase combinations and gaps in {1..16} (M=2), {1..12}
  // (M=3), {1..7} (M=4), keeping configurations where both initial rows k-2 and
  // k-1 have M distinct walls.
  for (int m : {2, 3, 4}) {
    int max_gap = (m == 2) ? 16 : (m == 3 ? 12 : 7);
    int valid_cnt = 0;
    std::vector<int> phases(m, 0);
    std::vector<int> gaps(m - 1, 1);

    auto enum_configs = [&](auto& self, int idx) -> void {
      if (idx == m) {
        std::vector<OrbitWallSpec> specs(m);
        int64_t pos = 0;
        for (int i = 0; i < m; ++i) {
          if (i > 0) pos += gaps[i - 1];
          specs[i] = {phases[i], pos};
        }
        if (check_config(m, specs)) ++valid_cnt;
        return;
      }
      for (int p = 0; p < 3; ++p) {
        phases[idx] = p;
        if (idx == 0) {
          self(self, idx + 1);
        } else {
          for (int g = 1; g <= max_gap; ++g) {
            gaps[idx - 1] = g;
            self(self, idx + 1);
          }
        }
      }
    };
    enum_configs(enum_configs, 0);
    if (m == 2) res.configs_2_walls = valid_cnt;
    if (m == 3) res.configs_3_walls = valid_cnt;
    if (m == 4) res.configs_4_walls = valid_cnt;
  }

  std::ostringstream oss;
  oss << "Finite check (a) of Section 6.3 (A.3): Orbit Walls of P6:\n"
      << "  - Valid configurations tested (M=2,3,4): " << res.configs_2_walls
      << ", " << res.configs_3_walls << ", " << res.configs_4_walls << "\n"
      << "  - Max undecided cells in a row: " << res.max_undecided_in_row
      << " (rows with > 4 undecided: " << res.rows_with_gt4_undecided << ")\n"
      << "  - Max steps to state repetition: " << res.max_steps_to_repeat
      << " (branches cut at 60 steps: " << res.branches_cut_at_60 << ")\n"
      << "  - No row exceeds orbit count: "
      << (res.no_row_exceeds_orbit_count ? "PASS" : "FAIL") << "\n"
      << "  - Spacing >= 2 on every shell implies exact superposition: "
      << (res.spacing_ge_2_never_interacts ? "PASS" : "FAIL") << "\n"
      << "  - V(k) never increases without undecided cells: "
      << (res.variation_never_increases_without_undecided ? "PASS" : "FAIL")
      << "\n"
      << "  - Configs where annihilation vs persistence depends on pointer "
         "order: "
      << res.pointer_order_dependent_configs << "\n";
  res.report = oss.str();
  return res;
}

SeedCellsCheckResult VerifyP6SeedCells(int min_k, int max_k) {
  SeedCellsCheckResult res{};
  res.exact_four_seed_cells_per_shell = true;
  res.offsets_match_3_2k2_4k2_6k2 = true;
  res.geometry_independent_beyond_k20 = true;

  const std::vector<Offset> p6 =
      ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd);
  Vec2 rot[4][4];
  for (int d = 0; d < 4; ++d) {
    for (int i = 0; i < 4; ++i) {
      rot[d][i] = RotateOffset(p6[i].fwd, p6[i].right, d);
    }
  }

  auto get_smaller_attackers = [&](int64_t m) {
    std::vector<int64_t> att_minus;
    int64_t mx, my, mk;
    int mdir;
    SpiralIndexToCoords(m, mx, my, mdir, mk, 4);
    for (int dx = -4; dx <= 4; ++dx) {
      for (int dy = -4; dy <= 4; ++dy) {
        int64_t nx = mx + dx;
        int64_t ny = my + dy;
        if (nx == 0 && ny == 0) continue;
        int64_t n = CoordsToSpiralIndex(nx, ny);
        if (n >= m) continue;
        int64_t tx, ty, tk;
        int ndir;
        SpiralIndexToCoords(n, tx, ty, ndir, tk, 4);
        for (int i = 0; i < 4; ++i) {
          if (nx + rot[ndir][i].dx == mx && ny + rot[ndir][i].dy == my) {
            att_minus.push_back(n);
            break;
          }
        }
      }
    }
    return att_minus;
  };

  // Encode corner attack geometry within 12 of each corner e in 0..3
  auto encode_corner_geom = [&](int64_t k, int e) {
    int64_t base = (2 * k - 1) * (2 * k - 1);
    int64_t c_ek = base + 2 * k * (e + 1) - 1;
    std::vector<std::vector<std::pair<int, int64_t>>> sig(25);
    for (int d = -12; d <= 12; ++d) {
      int64_t m = c_ek + d;
      int64_t mx, my, mk;
      int mdir;
      SpiralIndexToCoords(m, mx, my, mdir, mk, 4);
      for (int dx = -4; dx <= 4; ++dx) {
        for (int dy = -4; dy <= 4; ++dy) {
          int64_t nx = mx + dx;
          int64_t ny = my + dy;
          if (nx == 0 && ny == 0) continue;
          int64_t n = CoordsToSpiralIndex(nx, ny);
          int64_t tx, ty, tk;
          int ndir;
          SpiralIndexToCoords(n, tx, ty, ndir, tk, 4);
          for (int i = 0; i < 4; ++i) {
            if (nx + rot[ndir][i].dx == mx && ny + rot[ndir][i].dy == my) {
              int best_dk = 0;
              int64_t best_rel = 0;
              for (int dk = -4; dk <= 4; ++dk) {
                int64_t kw = k + dk;
                int64_t c_ekw =
                    (2 * kw - 1) * (2 * kw - 1) + 2 * kw * (e + 1) - 1;
                if (std::abs(n - c_ekw) <= 45) {
                  best_dk = dk;
                  best_rel = n - c_ekw;
                  break;
                }
              }
              sig[d + 12].push_back({best_dk, best_rel});
              break;
            }
          }
        }
      }
      std::sort(sig[d + 12].begin(), sig[d + 12].end());
    }
    return sig;
  };

  std::vector<std::vector<std::pair<int, int64_t>>> ref_geom[4];
  for (int k = min_k; k <= max_k; ++k) {
    int64_t base = (2LL * k - 1) * (2LL * k - 1);
    std::vector<int64_t> seed_offsets;
    // Check all cells within 12 of a corner (and the whole shell for k <= 30)
    for (int64_t off = 0; off < 8LL * k; ++off) {
      int64_t pos_in_side = off % (2 * k);
      if (k > 30 && pos_in_side > 12 && pos_in_side < 2 * k - 12) continue;
      if (get_smaller_attackers(base + off).empty()) {
        seed_offsets.push_back(off);
      }
    }
    std::vector<int64_t> expected = {3, 2LL * k + 2, 4LL * k + 2, 6LL * k + 2};
    if (seed_offsets.size() != 4) res.exact_four_seed_cells_per_shell = false;
    if (seed_offsets != expected) res.offsets_match_3_2k2_4k2_6k2 = false;

    if (k == 21) {
      for (int e = 0; e < 4; ++e) ref_geom[e] = encode_corner_geom(k, e);
    } else if (k > 21) {
      for (int e = 0; e < 4; ++e) {
        if (encode_corner_geom(k, e) != ref_geom[e]) {
          res.geometry_independent_beyond_k20 = false;
        }
      }
    }
  }

  std::ostringstream oss;
  oss << "Finite check (b) of Section 6.3 (A.3): Balance Cells of P6 "
         "(Proposition 6.3, k="
      << min_k << ".." << max_k << "):\n"
      << "  - Exactly 4 cells per shell with no smaller attacker: "
      << (res.exact_four_seed_cells_per_shell ? "PASS" : "FAIL") << "\n"
      << "  - Offsets from shell start are {3, 2k+2, 4k+2, 6k+2}: "
      << (res.offsets_match_3_2k2_4k2_6k2 ? "PASS" : "FAIL") << "\n"
      << "  - Corner attack geometry independent of k beyond k=20: "
      << (res.geometry_independent_beyond_k20 ? "PASS" : "FAIL") << "\n";
  res.report = oss.str();
  return res;
}

namespace {

// Helper for finite check (c) (Section 6.3 and Appendix A.3(c)): verifies how a
// single incoming orbit wall of slope 4/3 on the incoming side (d < 0) crosses
// both corner types (e = 0 regular corner and e = 3 shell junction) over 52
// shells (4 initial shells + 48 evolved shells) on the strip d in [-35, 130]
// under the exact Lemma 5.3 counted-pointer rule (and Lemma 5.4 for large
// leads) across all 4 relative crossing classes, both wall orientations (B|R
// and R|B), both constant seed colors (B and R), and both corner types (e = 0
// and e = 3) = 32 runs:
//   - When the seed colors agree with the sign of the pointer balance
//     (Proposition 6.3: Black when Black leads or ties at the seed cell, Red
//     when Red leads), branching over all distinct rows produced by any
//     Proposition-6.2-consistent lead delta_0 on every shell s = 4..51 leaves
//     at most 1 wall outside [-12, 12] on every shell and exactly 1 outgoing
//     wall + the quiet-corner window in [-12, 12] at s = 51 across all 32 runs,
//     with Lemma 5.3 equation (5.1) satisfied at every cell.
//   - By contrast, when the seed cell is forced to const_seed against the
//     pointer balance (so in the 16 runs with const_seed == c_ahead, the seed
//     is forced to the old corner color while the new color behind the wall
//     leads by >= 3 at the corner d = 0), 8 of the 32 runs emit a persistent
//     3-wall packet (B|RR|B|R or R|BB|R|B).
void VerifyQuietCornersSingleOrbitWall(const Vec2 rot[4][4],
                                       QuietCornersCheckResult* res) {
  const int n_sh = 52;
  const int d_min = -35;
  const int d_max = 130;
  const int z0 = -15;
  const int width = d_max - d_min + 1;

  res->single_orbit_wall_leaves_one_wall = true;

  auto run_at_k0 = [&](int k0, int* out_32, int* out_3wall) -> bool {
    std::vector<std::pair<int, int>> corner_att[2][n_sh][width];
    for (int e_idx = 0; e_idx < 2; ++e_idx) {
      int e = (e_idx == 0) ? 0 : 3;
      for (int s = 0; s < n_sh; ++s) {
        int64_t k = k0 + s;
        int64_t c_ek = (2 * k - 1) * (2 * k - 1) + 2 * k * (e + 1) - 1;
        for (int d = d_min; d <= d_max; ++d) {
          int64_t m = c_ek + d;
          int64_t mx, my, mk;
          int mdir;
          SpiralIndexToCoords(m, mx, my, mdir, mk, 4);
          for (int dx = -4; dx <= 4; ++dx) {
            for (int dy = -4; dy <= 4; ++dy) {
              int64_t nx = mx + dx;
              int64_t ny = my + dy;
              int64_t n = CoordsToSpiralIndex(nx, ny);
              int64_t tx, ty, tk;
              int ndir;
              SpiralIndexToCoords(n, tx, ty, ndir, tk, 4);
              for (int i = 0; i < 4; ++i) {
                if (nx + rot[ndir][i].dx == mx && ny + rot[ndir][i].dy == my) {
                  for (int sa = std::max(0, s - 4);
                       sa <= std::min(n_sh - 1, s + 4); ++sa) {
                    int64_t ka = k0 + sa;
                    int64_t c_eka =
                        (2 * ka - 1) * (2 * ka - 1) + 2 * ka * (e + 1) - 1;
                    int64_t da = n - c_eka;
                    if (da >= d_min && da <= d_max) {
                      corner_att[e_idx][s][d - d_min].push_back(
                          {sa, static_cast<int>(da)});
                      break;
                    }
                  }
                  break;
                }
              }
            }
          }
        }
      }
    }

    // Evaluates shell s on Z = [z0, d_max] = [-15, 130] under Lemma 5.3 with
    // counted pointers pi_B(d) = r'_{t_B(d)-1}, pi_R(d) = b'_{t_R(d)} for
    // signed lead delta0 at z0 = -15 (delta0 <= 0: Black leads by -delta0 or
    // ties; delta0 > 0: Red leads by delta0; |delta0| >= 147 uses Lemma 5.4's
    // two-pass rule). When force_seed == true, d_seed is forced to
    // forced_seed_c; when force_seed == false, every cell d in [-15, 130]
    // (including d_seed) is determined by Lemma 5.3 equation (5.1)
    // (Proposition 6.3 at d_seed).
    auto eval_wall_row_lemma53 =
        [&](int e_idx, int s, int d_seed,
            const std::vector<std::vector<uint8_t>>& grid,
            const std::vector<uint8_t>& incoming_prefix, int delta0,
            bool force_seed, uint8_t forced_seed_c,
            std::vector<uint8_t>* out_row, bool* out_eq51_ok) {
          *out_row = incoming_prefix;
          std::vector<bool> att_b_below(width, false),
              att_r_below(width, false);
          for (int d = z0; d <= d_max; ++d) {
            int idx = d - d_min;
            bool ab = false, ar = false;
            for (auto [sa, da] : corner_att[e_idx][s][idx]) {
              if (sa < s) {
                uint8_t ca = grid[sa][da - d_min];
                if (ca == 1) ab = true;
                if (ca == 2) ar = true;
              } else if (sa == s && da < z0) {
                uint8_t ca = (*out_row)[da - d_min];
                if (ca == 1) ab = true;
                if (ca == 2) ar = true;
              }
            }
            att_b_below[idx] = ab;
            att_r_below[idx] = ar;
          }

          const int z_len = d_max - z0 + 1;  // 146 cells in Z = [-15, 130]
          if (std::abs(delta0) > z_len) {
            // Lemma 5.4 two-pass rule for leads exceeding |Z| = 146:
            uint8_t x_col = (delta0 <= 0) ? 1 : 2;
            uint8_t y_col = 3 - x_col;
            for (int d = z0; d <= d_max; ++d) {
              int idx = d - d_min;
              if (force_seed && d == d_seed) {
                (*out_row)[idx] = forced_seed_c;
              } else {
                bool blocked_by_y =
                    (x_col == 1) ? att_r_below[idx] : att_b_below[idx];
                (*out_row)[idx] = blocked_by_y ? 0 : x_col;
              }
            }
            for (int d = z0; d <= d_max; ++d) {
              int idx = d - d_min;
              if ((*out_row)[idx] != 0) continue;
              bool blocked_by_x =
                  (y_col == 2) ? att_b_below[idx] : att_r_below[idx];
              for (auto [sa, da] : corner_att[e_idx][s][idx]) {
                if (sa == s && da >= z0 && da <= d_max &&
                    (*out_row)[da - d_min] == x_col) {
                  blocked_by_x = true;
                }
              }
              if (!blocked_by_x) (*out_row)[idx] = y_col;
            }
          } else {
            // Lemma 5.3 counted-pointer fixed-point evaluation on
            // Z = [-15, 130].
            uint8_t init_col = (delta0 <= 0) ? 1 : 2;
            for (int d = z0; d <= d_max; ++d) {
              int idx = d - d_min;
              (*out_row)[idx] =
                  (force_seed && d == d_seed) ? forced_seed_c : init_col;
            }
            for (int pass = 0; pass < 10; ++pass) {
              std::vector<uint8_t> prev_row = *out_row;
              std::vector<int> b_cells, r_cells;
              for (int d = z0; d <= d_max; ++d) {
                uint8_t c = (*out_row)[d - d_min];
                if (c == 1) b_cells.push_back(d);
                if (c == 2) r_cells.push_back(d);
              }
              int nb = 0, nr = 0;
              for (int d = z0; d <= d_max; ++d) {
                int idx = d - d_min;
                if (!(force_seed && d == d_seed)) {
                  int k_r = std::max(0, nb + delta0);
                  int k_b = std::max(0, nr + 1 - delta0);
                  int pi_b = (k_r == 0)
                                 ? (z0 - 1)
                                 : (k_r - 1 < static_cast<int>(r_cells.size())
                                        ? r_cells[k_r - 1]
                                        : (d_max + 100));
                  int pi_r = (k_b == 0)
                                 ? (z0 - 1)
                                 : (k_b - 1 < static_cast<int>(b_cells.size())
                                        ? b_cells[k_b - 1]
                                        : (d_max + 100));
                  bool att_by_vb = att_r_below[idx];
                  bool att_by_vr = att_b_below[idx];
                  for (auto [sa, da] : corner_att[e_idx][s][idx]) {
                    if (sa == s && da >= z0 && da <= d_max) {
                      uint8_t ca = (*out_row)[da - d_min];
                      if (ca == 2 && da <= pi_b) att_by_vb = true;
                      if (ca == 1 && da <= pi_r) att_by_vr = true;
                    }
                  }
                  if (att_by_vb && att_by_vr) {
                    (*out_row)[idx] = 0;
                  } else if (!att_by_vb && att_by_vr) {
                    (*out_row)[idx] = 1;
                  } else if (att_by_vb && !att_by_vr) {
                    (*out_row)[idx] = 2;
                  } else {
                    (*out_row)[idx] = ((nb - nr) + delta0 <= 0) ? 1 : 2;
                  }
                }
                if ((*out_row)[idx] == 1) ++nb;
                if ((*out_row)[idx] == 2) ++nr;
              }
              if (*out_row == prev_row) break;
            }
          }

          // Verify Lemma 5.3 equation (5.1) at every cell d in [-15, 130] (or
          // every non-seed cell when force_seed == true):
          std::vector<int> b_cells, r_cells;
          for (int d = z0; d <= d_max; ++d) {
            uint8_t c = (*out_row)[d - d_min];
            if (c == 1) b_cells.push_back(d);
            if (c == 2) r_cells.push_back(d);
          }
          int nb = 0, nr = 0;
          bool ok = true;
          for (int d = z0; d <= d_max; ++d) {
            int idx = d - d_min;
            uint8_t c = (*out_row)[idx];
            if (!(force_seed && d == d_seed)) {
              int k_r = std::max(0, nb + delta0);
              int k_b = std::max(0, nr + 1 - delta0);
              int pi_b = (k_r == 0)
                             ? (z0 - 1)
                             : (k_r - 1 < static_cast<int>(r_cells.size())
                                    ? r_cells[k_r - 1]
                                    : (d_max + 100));
              int pi_r = (k_b == 0)
                             ? (z0 - 1)
                             : (k_b - 1 < static_cast<int>(b_cells.size())
                                    ? b_cells[k_b - 1]
                                    : (d_max + 100));
              bool b_blocked = (c == 2 && d <= pi_b) || att_r_below[idx];
              bool r_blocked = (c == 1 && d <= pi_r) || att_b_below[idx];
              for (auto [sa, da] : corner_att[e_idx][s][idx]) {
                if (sa == s && da >= z0 && da <= d_max) {
                  uint8_t ca = (*out_row)[da - d_min];
                  if (ca == 2 && da <= pi_b) b_blocked = true;
                  if (ca == 1 && da <= pi_r) r_blocked = true;
                }
              }
              bool both_unblocked = (!b_blocked && !r_blocked);
              bool cell_ok = !both_unblocked && ((c == 1) == (!b_blocked)) &&
                             ((c == 2) == (!r_blocked)) &&
                             ((c == 0) == (b_blocked && r_blocked));
              if (!cell_ok) ok = false;
            }
            if (c == 1) ++nb;
            if (c == 2) ++nr;
          }
          *out_eq51_ok = ok;
        };

    auto count_non_gray_walls = [&](const std::vector<uint8_t>& row, int d_lo,
                                    int d_hi) -> int {
      uint8_t last_c = 0;
      int walls = 0;
      for (int d = d_lo; d <= d_hi; ++d) {
        uint8_t c = row[d - d_min];
        if (c == 1 || c == 2) {
          if (last_c != 0 && c != last_c) ++walls;
          last_c = c;
        }
      }
      return walls;
    };

    int runs_leaving_one = 0;
    bool all_ok = true;

    for (int e_idx = 0; e_idx < 2; ++e_idx) {
      int e = (e_idx == 0) ? 0 : 3;
      int d_seed = (e == 3) ? 4 : 3;
      for (int orient = 0; orient < 2; ++orient) {
        uint8_t c_behind = (orient == 0) ? 1 : 2;
        uint8_t c_ahead = 3 - c_behind;
        for (int rel_class = 0; rel_class < 4; ++rel_class) {
          int d0 = -24 - rel_class;
          for (uint8_t const_seed : {uint8_t{1}, uint8_t{2}}) {
            auto wall_col = [&](int s_idx, int d_off) -> uint8_t {
              int64_t wp = d0 + FloorDiv(7LL * s_idx, 3LL) - s_idx;
              bool wg = (s_idx % 3 != 0);
              if (d_off < wp) return c_behind;
              if (d_off == wp && wg) return 0;
              return c_ahead;
            };
            std::vector<std::vector<uint8_t>> init_grid(
                n_sh, std::vector<uint8_t>(width, c_ahead));
            for (int s = 0; s < 4; ++s) {
              for (int d = d_min; d <= d_max; ++d) {
                if (d == d_seed) {
                  init_grid[s][d - d_min] = const_seed;
                } else if ((d == d_seed + 3 || d == d_seed + 4 ||
                            d == d_seed + 6) &&
                           const_seed != c_ahead) {
                  init_grid[s][d - d_min] = 0;
                } else {
                  init_grid[s][d - d_min] = wall_col(s, d);
                }
              }
            }

            std::vector<std::vector<std::vector<uint8_t>>> branches = {
                init_grid};
            bool run_ok = true;
            for (int s = 4; s < n_sh; ++s) {
              std::vector<std::vector<std::vector<uint8_t>>> next_branches;
              for (const auto& g : branches) {
                std::vector<uint8_t> prefix(width, c_ahead);
                for (int d = d_min; d < z0; ++d) {
                  prefix[d - d_min] = wall_col(s, d);
                }
                std::set<std::vector<uint8_t>> distinct_rows;
                for (int delta0 = -147; delta0 <= 147; ++delta0) {
                  std::vector<uint8_t> cand_row;
                  bool eq51_ok = false;
                  eval_wall_row_lemma53(e_idx, s, d_seed, g, prefix, delta0,
                                        /*force_seed=*/false, const_seed,
                                        &cand_row, &eq51_ok);
                  if (!eq51_ok) {
                    run_ok = false;
                    res->lemma53_verified_on_all_windows = false;
                  }
                  if (cand_row[d_seed - d_min] == const_seed) {
                    distinct_rows.insert(std::move(cand_row));
                  }
                }
                if (distinct_rows.empty()) {
                  run_ok = false;
                }
                for (const auto& row : distinct_rows) {
                  int w_in = count_non_gray_walls(row, d_min, -13);
                  int w_out = count_non_gray_walls(row, 13, d_max);
                  if (w_in + w_out > 1) {
                    run_ok = false;
                  }
                  auto ng = g;
                  ng[s] = row;
                  next_branches.push_back(std::move(ng));
                }
              }
              branches = std::move(next_branches);
              if (branches.empty() || branches.size() > 16) {
                run_ok = false;
                break;
              }
            }

            if (branches.empty()) run_ok = false;
            for (const auto& g : branches) {
              int w_in = count_non_gray_walls(g[51], d_min, -13);
              int w_out = count_non_gray_walls(g[51], 13, d_max);
              if (w_in != 0 || w_out != 1) {
                run_ok = false;
              }
              for (int d = -12; d <= 12; ++d) {
                uint8_t exp_c = c_behind;
                if (d == d_seed) {
                  exp_c = const_seed;
                } else if ((d == d_seed + 3 || d == d_seed + 4 ||
                            d == d_seed + 6) &&
                           const_seed != c_behind) {
                  exp_c = 0;
                }
                if (g[51][d - d_min] != exp_c) {
                  run_ok = false;
                }
              }
            }

            if (run_ok) {
              ++runs_leaving_one;
            } else {
              all_ok = false;
            }
          }
        }
      }
    }

    std::vector<int> forced_deltas = {-147, 147};
    for (int d0_val = -15; d0_val <= 15; ++d0_val) {
      forced_deltas.push_back(d0_val);
    }
    int three_w = 0;
    for (int e_idx = 0; e_idx < 2; ++e_idx) {
      int e = (e_idx == 0) ? 0 : 3;
      int d_seed = (e == 3) ? 4 : 3;
      for (int orient = 0; orient < 2; ++orient) {
        uint8_t c_behind = (orient == 0) ? 1 : 2;
        uint8_t c_ahead = 3 - c_behind;
        for (int rel_class = 0; rel_class < 4; ++rel_class) {
          int d0 = -24 - rel_class;
          for (uint8_t const_seed : {uint8_t{1}, uint8_t{2}}) {
            auto wall_col = [&](int s_idx, int d_off) -> uint8_t {
              int64_t wp = d0 + FloorDiv(7LL * s_idx, 3LL) - s_idx;
              bool wg = (s_idx % 3 != 0);
              if (d_off < wp) return c_behind;
              if (d_off == wp && wg) return 0;
              return c_ahead;
            };
            std::vector<std::vector<uint8_t>> init_4(
                4, std::vector<uint8_t>(width, c_ahead));
            for (int s = 0; s < 4; ++s) {
              for (int d = d_min; d <= d_max; ++d) {
                if (d == d_seed) {
                  init_4[s][d - d_min] = const_seed;
                } else if ((d == d_seed + 3 || d == d_seed + 4 ||
                            d == d_seed + 6) &&
                           const_seed != c_ahead) {
                  init_4[s][d - d_min] = 0;
                } else {
                  init_4[s][d - d_min] = wall_col(s, d);
                }
              }
            }
            std::set<std::vector<std::vector<uint8_t>>> states = {init_4};
            std::vector<std::vector<uint8_t>> scratch_grid(
                n_sh, std::vector<uint8_t>(width, c_ahead));
            for (int s = 4; s < n_sh; ++s) {
              std::vector<uint8_t> prefix(width, c_ahead);
              for (int d = d_min; d < z0; ++d) {
                prefix[d - d_min] = wall_col(s, d);
              }
              std::set<std::vector<std::vector<uint8_t>>> next_states;
              for (const auto& st : states) {
                for (int i = 0; i < 4; ++i) {
                  scratch_grid[s - 4 + i] = st[i];
                }
                std::set<std::vector<uint8_t>> distinct_rows;
                for (int delta0 : forced_deltas) {
                  std::vector<uint8_t> cand_row;
                  bool eq51_ok = false;
                  eval_wall_row_lemma53(e_idx, s, d_seed, scratch_grid, prefix,
                                        delta0, /*force_seed=*/true, const_seed,
                                        &cand_row, &eq51_ok);
                  if (!eq51_ok) {
                    all_ok = false;
                  }
                  distinct_rows.insert(std::move(cand_row));
                }
                for (const auto& row : distinct_rows) {
                  next_states.insert({st[1], st[2], st[3], row});
                }
              }
              states = std::move(next_states);
            }
            bool has_3wall = false;
            for (const auto& st : states) {
              if (count_non_gray_walls(st[3], 13, d_max) == 3) {
                has_3wall = true;
                break;
              }
            }
            if (has_3wall) ++three_w;
          }
        }
      }
    }
    *out_32 = runs_leaving_one;
    *out_3wall = three_w;
    return all_ok && runs_leaving_one == 32 && three_w == 8;
  };

  bool ok70 =
      run_at_k0(70, &res->single_wall_runs_k70, &res->single_wall_3wall_k70);
  bool ok100 =
      run_at_k0(100, &res->single_wall_runs_k100, &res->single_wall_3wall_k100);
  bool ok1000 = run_at_k0(1000, &res->single_wall_runs_k1000,
                          &res->single_wall_3wall_k1000);
  res->single_wall_32_runs_leaving_one_wall = res->single_wall_runs_k100;
  res->single_wall_mismatched_seed_3wall_runs = res->single_wall_3wall_k100;
  if (!ok70 || !ok100 || !ok1000) {
    res->single_orbit_wall_leaves_one_wall = false;
  }
}

}  // namespace

namespace {

// Attackers of index m (the cells n whose offsets rot[dir(n)][i], with
// coordinates in [-4, 4], reach m), with the index i of the offset used.
void GetAttackersWithOffset(int64_t m, const Vec2 rot[4][4],
                            std::vector<std::pair<int64_t, int>>* out) {
  out->clear();
  int64_t mx, my, mk;
  int mdir;
  SpiralIndexToCoords(m, mx, my, mdir, mk, 4);
  for (int dx = -4; dx <= 4; ++dx) {
    for (int dy = -4; dy <= 4; ++dy) {
      if (dx == 0 && dy == 0) continue;
      const int64_t nx = mx + dx;
      const int64_t ny = my + dy;
      if (nx == 0 && ny == 0) continue;  // Null seed at origin casts no attacks
      const int64_t n = CoordsToSpiralIndex(nx, ny);
      int64_t tx, ty, tk;
      int ndir;
      SpiralIndexToCoords(n, tx, ty, ndir, tk, 4);
      for (int i = 0; i < 4; ++i) {
        if (nx + rot[ndir][i].dx == mx && ny + rot[ndir][i].dy == my) {
          out->push_back({n, i});
        }
      }
    }
  }
}

// An attacker in Table A.2: shell relative to the outgoing shell, side (0 =
// incoming side, 1 = outgoing side of its shell), end-distance on the
// incoming side or start-distance on the outgoing side, and offset (a, b).
using TableA2Entry = std::tuple<int, int, int, int, int>;
using TableA2Rows = std::vector<std::vector<TableA2Entry>>;  // [d], d >= 1

// Table A.2 of the paper: attackers of smaller index of the cell at
// start-distance d = 1..16 of the outgoing side of a regular corner.
TableA2Rows ExpectedTableA2() {
  TableA2Rows rows(17);
  rows[1] = {{-3, 0, 1, 2, 4}, {-2, 0, 1, 1, 3}, {-2, 0, 0, 1, 2}};
  rows[2] = {{-4, 0, 0, 2, 4}, {-3, 0, 0, 1, 3}};
  rows[4] = {{-1, 1, 1, 1, 2}};
  rows[5] = {{-1, 1, 1, 1, 3}, {-1, 1, 2, 1, 2}};
  rows[6] = {{-1, 1, 2, 1, 3}, {-1, 1, 3, 1, 2}};
  for (int d = 7; d <= 16; ++d) {
    rows[d] = {
        {-2, 1, d - 6, 2, 4}, {-1, 1, d - 4, 1, 3}, {-1, 1, d - 3, 1, 2}};
  }
  for (auto& row : rows) std::sort(row.begin(), row.end());
  return rows;
}

std::string FormatTableA2Entry(const TableA2Entry& en, int seed_sd) {
  const auto& [rel, side, dist, a, b] = en;
  std::ostringstream o;
  o << "(k " << (rel < 0 ? "- " : "+ ") << std::abs(rel) << ", ";
  if (side == 0) {
    if (dist == 0) {
      o << "corner";
    } else {
      o << "e.d. " << dist;
    }
  } else {
    o << dist;
    if (dist == seed_sd) o << " = balance cell";
  }
  o << ", (" << a << ", " << b << "))";
  return o.str();
}

// Table A.2 and the index distances in the proof of Lemma A.4, for
// 24 <= k <= 400, from the exact attack geometry of P6 near the three regular
// corners (NE, NW, SW of shell k) and near the shell junction (the SE corner
// of shell k - 1, followed by shell k). The window of a corner q is the last
// 16 cells of the incoming side and the first 16 (17 at the junction) cells
// of the outgoing side. Checks: (1) at each regular corner the attackers of
// smaller index of the outgoing cells at start-distance 1-16 do not depend on
// k or on the corner and form Table A.2; (2) at the junction, with k the
// outgoing shell, the rows for start-distance d + 1, d = 3..16, are the rows d
// of Table A.2 with every start-distance increased by 1, and the cells at
// start-distance 1, 2 and 3 are attacked only by corner cells, cells at
// end-distance 1 and shell-entry cells of the shells k - 4, k - 3, k - 2;
// (3) apart from the attack of m1 = m0 + 5 on m0 through (-4, -1) (m0 at
// end-distance 4, or 3 at the junction), every attacker of a window cell lies
// on another shell, and the smallest index distances below and above are
// 8k - 5 and 8k - 1 (NE), 8k - 3 and 8k + 1 (NW), 8k - 1 and 8k + 3 (SW) and
// 8k - 7 and 8k - 3 (junction).
void VerifyP6TableA2Geometry(const Vec2 rot[4][4],
                             const std::vector<Offset>& offsets,
                             QuietCornersCheckResult* res,
                             std::ostringstream* oss) {
  constexpr int64_t kMinK = 24;
  constexpr int64_t kMaxK = 400;
  const TableA2Rows expected = ExpectedTableA2();
  const int64_t exp_below[4] = {-5, -3, -1, -7};  // minus 8k
  const int64_t exp_above[4] = {-1, 1, 3, -3};
  res->table_a2_ok = true;
  res->table_a2_junction_ok = true;
  res->lemma_a4_distances_ok = true;
  for (int t = 0; t < 4; ++t) {
    res->lemma_a4_min_below[t] = INT64_MAX;
    res->lemma_a4_min_above[t] = INT64_MAX;
  }
  TableA2Rows junction_ref;
  std::vector<std::pair<int64_t, int>> att;
  for (int64_t k = kMinK; k <= kMaxK; ++k) {
    for (int t = 0; t < 4; ++t) {
      const bool junction = (t == 3);
      // Corner q = last cell of the incoming side; k is the outgoing shell.
      const int64_t q = junction
                            ? (2 * k - 1) * (2 * k - 1) - 1
                            : (2 * k - 1) * (2 * k - 1) + 2 * k * (t + 1) - 1;
      const int e_in = junction ? 3 : t;
      const int e_out = junction ? 0 : t + 1;
      const int n_out = junction ? 17 : 16;
      const int64_t m0 = junction ? q - 3 : q - 4;
      const int64_t m1 = m0 + 5;
      int64_t min_below = INT64_MAX, min_above = INT64_MAX;
      bool m1_seen = false;
      TableA2Rows rows(n_out + 1);
      for (int w = -15; w <= n_out; ++w) {
        const int64_t m = q + w;
        int64_t x, y, km;
        int dir;
        SpiralIndexToCoords(m, x, y, dir, km, 4);
        GetAttackersWithOffset(m, rot, &att);
        for (const auto& [n, i] : att) {
          int64_t nx, ny, kn;
          int ndir;
          SpiralIndexToCoords(n, nx, ny, ndir, kn, 4);
          if (m == m0 && n == m1) {
            if (offsets[i].right != -4 || offsets[i].fwd != -1) {
              res->lemma_a4_distances_ok = false;
            }
            m1_seen = true;
          } else if (kn == km) {
            res->lemma_a4_distances_ok = false;  // another same-shell attacker
          } else if (n < m) {
            min_below = std::min(min_below, m - n);
          } else {
            min_above = std::min(min_above, n - m);
          }
          if (w >= 1 && n < m) {
            const int64_t r = n - (2 * kn - 1) * (2 * kn - 1);
            const int e = static_cast<int>(r / (2 * kn));
            const int64_t pos = r % (2 * kn);
            int side = -1;
            int dist = 0;
            if (e == e_in) {
              side = 0;
              dist = static_cast<int>(2 * kn - 1 - pos);
            } else if (e == e_out) {
              side = 1;
              dist = static_cast<int>(pos + 1);
            }
            if (side < 0) res->table_a2_ok = false;
            rows[w].push_back({static_cast<int>(kn - k), side, dist,
                               offsets[i].right, offsets[i].fwd});
          }
        }
      }
      for (auto& row : rows) std::sort(row.begin(), row.end());
      if (!m1_seen) res->lemma_a4_distances_ok = false;
      res->lemma_a4_min_below[t] =
          std::min(res->lemma_a4_min_below[t], min_below - 8 * k);
      res->lemma_a4_min_above[t] =
          std::min(res->lemma_a4_min_above[t], min_above - 8 * k);
      if (min_below - 8 * k != exp_below[t] ||
          min_above - 8 * k != exp_above[t]) {
        res->lemma_a4_distances_ok = false;
      }
      if (!junction) {
        if (rows != expected) res->table_a2_ok = false;
        continue;
      }
      if (k == kMinK) junction_ref = rows;
      if (rows != junction_ref) res->table_a2_junction_ok = false;
      for (int d = 3; d <= 16; ++d) {
        std::vector<TableA2Entry> shifted = expected[d];
        for (auto& en : shifted) {
          if (std::get<1>(en) == 1) ++std::get<2>(en);
        }
        std::sort(shifted.begin(), shifted.end());
        if (rows[d + 1] != shifted) res->table_a2_junction_ok = false;
      }
      for (int d = 1; d <= 3; ++d) {
        for (const auto& [rel, side, dist, a, b] : rows[d]) {
          const bool shell_ok = (rel >= -4 && rel <= -2);
          const bool cell_ok =
              (side == 0 && dist <= 1) || (side == 1 && dist == 1);
          if (!shell_ok || !cell_ok) res->table_a2_junction_ok = false;
        }
      }
    }
  }

  *oss
      << "  - Table A.2 (attackers of smaller index of the outgoing cells at "
         "start-distance 1-16 of a regular corner of shell k): the same at the "
         "NE, NW and SW corners for "
      << kMinK << " <= k <= " << kMaxK
      << " and equal to the table of the paper: "
      << (res->table_a2_ok ? "PASS" : "FAIL") << "\n";
  for (int d = 1; d <= 16; ++d) {
    *oss << "      " << std::setw(2) << d
         << (d == 3 ? " (balance cell)" : "               ") << " | ";
    if (expected[d].empty()) *oss << "none";
    // Index order: by shell, then incoming side (decreasing end-distance)
    // before outgoing side (increasing start-distance).
    std::vector<TableA2Entry> row = expected[d];
    std::sort(row.begin(), row.end(),
              [](const TableA2Entry& x, const TableA2Entry& y) {
                auto key = [](const TableA2Entry& e) {
                  return std::make_tuple(
                      std::get<0>(e), std::get<1>(e),
                      std::get<1>(e) == 0 ? -std::get<2>(e) : std::get<2>(e));
                };
                return key(x) < key(y);
              });
    for (size_t i = 0; i < row.size(); ++i) {
      *oss << (i ? ", " : "") << FormatTableA2Entry(row[i], 3);
    }
    *oss << "\n";
  }
  *oss << "  - Shell junction (k = outgoing shell): start-distances 4-17 as "
          "rows 3-16 of Table A.2 with every start-distance increased by 1; "
          "start-distances 1-3 attacked only by corner cells, cells at "
          "end-distance 1 and shell-entry cells of the shells k - 4..k - 2 ("
       << kMinK << " <= k <= " << kMaxK
       << "): " << (res->table_a2_junction_ok ? "PASS" : "FAIL") << "\n";
  for (int d = 1; d <= 3 && !junction_ref.empty(); ++d) {
    *oss << "      " << std::setw(2) << d << "        | ";
    for (size_t i = 0; i < junction_ref[d].size(); ++i) {
      *oss << (i ? ", " : "") << FormatTableA2Entry(junction_ref[d][i], 4);
    }
    *oss << "\n";
  }
  auto eight_k = [](int64_t c) {
    std::ostringstream o;
    o << "8k " << (c < 0 ? "- " : "+ ") << std::abs(c);
    return o.str();
  };
  *oss << "  - Lemma A.4 index distances (" << kMinK << " <= k <= " << kMaxK
       << "): apart from the attack of m1 = m0 + 5 on m0 through (-4, -1), "
          "every attacker of a window cell lies on another shell, at least "
       << eight_k(res->lemma_a4_min_below[0]) << " / "
       << eight_k(res->lemma_a4_min_below[1]) << " / "
       << eight_k(res->lemma_a4_min_below[2]) << " / "
       << eight_k(res->lemma_a4_min_below[3]) << " below and "
       << eight_k(res->lemma_a4_min_above[0]) << " / "
       << eight_k(res->lemma_a4_min_above[1]) << " / "
       << eight_k(res->lemma_a4_min_above[2]) << " / "
       << eight_k(res->lemma_a4_min_above[3])
       << " above (NE / NW / SW / junction, all attained): "
       << (res->lemma_a4_distances_ok ? "PASS" : "FAIL") << "\n";
}

}  // namespace

QuietCornersCheckResult VerifyP6QuietCorners() {
  QuietCornersCheckResult res{};
  res.incoming_side_has_no_deviation = true;
  res.lemma53_verified_on_all_windows = true;
  res.window_structure_matches_oracle = true;
  const std::vector<Offset> p6 =
      ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd);
  Vec2 rot[4][4];
  for (int d = 0; d < 4; ++d) {
    for (int i = 0; i < 4; ++i) {
      rot[d][i] = RotateOffset(p6[i].fwd, p6[i].right, d);
    }
  }

  // Test at k_base = 40 (well beyond k = 20 where corner geometry is frozen).
  // For each corner type (e = 0 for regular corner NE; e = 3 for shell junction
  // SE), each monochromatic incoming side color c_in in {1 (B), 2 (R)}, both
  // seed colors in {1 (B), 2 (R)} at each seed cell across feeding shells, both
  // leading players in {1 (B), 2 (R)}, and every lead in 0..43 (plus large
  // leads >= 44 via Lemma 5.4's two-pass rule), we apply the exact decision
  // rule of Lemma 5.3 with counted pointers pi_B(m) = r'_{t_B(m)-1} and
  // pi_R(m) = b'_{t_R(m)} and sets V_B(m), V_R(m) on the 43-cell strip
  // d in [-12, 30] containing the 25-cell corner window Z = [c_e(k)-12,
  // c_e(k)+12] and extended out to d = +30 on the outgoing side to verify that
  // no deviations occur beyond start-distance 9 (regular) or 10 (junction).
  const int64_t k_base = 40;
  std::vector<std::string> printed_windows_reg_b, printed_windows_reg_r;
  std::vector<std::string> printed_windows_junc_b, printed_windows_junc_r;

  auto analyze_corner_type = [&](int e, int* out_num_b, int* out_num_r,
                                 int* out_num_total, int* out_max_start_dev,
                                 std::vector<std::string>* out_win_strs_b,
                                 std::vector<std::string>* out_win_strs_r) {
    const int num_shells = 5;
    const int k0 = k_base - (num_shells - 1);
    const int d_seed = (e == 3) ? 4 : 3;

    // Precompute for each (s in 0..num_shells-1, d in -20..30) its list of
    // attackers (sa, da) where sa in -4..num_shells+4 and da in -30..30.
    // Simultaneously verify the index-gap bounds of Appendix A.3(c): under
    // Lemma 6.4's separation bound (< 8k - 11), every attacker on an earlier
    // shell (sa < s) lies >= 8k - 5 indices below at a regular corner (>= 8k +
    // 1 at the shell junction), and every attacker on a later shell (sa > s)
    // lies
    // >= 8k - 1 indices above; hence earlier-shell attackers are always in
    // V_X(m) and later-shell attackers are never in V_X(m).
    std::vector<std::pair<int, int>> att_list[num_shells][51];
    int max_same_shell_att_minus[num_shells];
    bool has_same_shell_att_plus[num_shells];
    int64_t max_att_minus_idx[num_shells];
    int64_t min_att_plus_idx[num_shells];
    for (int s = 0; s < num_shells; ++s) {
      int64_t k = k0 + s;
      int64_t c_ek = (2 * k - 1) * (2 * k - 1) + 2 * k * (e + 1) - 1;
      int64_t z0_idx = c_ek - 12;
      int64_t z1_idx = c_ek + 30;
      max_same_shell_att_minus[s] = -1000;
      has_same_shell_att_plus[s] = false;
      max_att_minus_idx[s] = -1;
      min_att_plus_idx[s] = (1LL << 60);
      for (int d = -20; d <= 30; ++d) {
        int64_t m = c_ek + d;
        int64_t mx, my, mk;
        int mdir;
        SpiralIndexToCoords(m, mx, my, mdir, mk, 4);
        for (int dx = -4; dx <= 4; ++dx) {
          for (int dy = -4; dy <= 4; ++dy) {
            int64_t nx = mx + dx;
            int64_t ny = my + dy;
            int64_t n = CoordsToSpiralIndex(nx, ny);
            int64_t tx, ty, tk;
            int ndir;
            SpiralIndexToCoords(n, tx, ty, ndir, tk, 4);
            for (int i = 0; i < 4; ++i) {
              if (nx + rot[ndir][i].dx == mx && ny + rot[ndir][i].dy == my) {
                for (int sa = -4; sa <= num_shells + 4; ++sa) {
                  int64_t ka = k0 + sa;
                  int64_t c_eka =
                      (2 * ka - 1) * (2 * ka - 1) + 2 * ka * (e + 1) - 1;
                  int64_t da = n - c_eka;
                  if (da >= -30 && da <= 30) {
                    att_list[s][d + 20].push_back({sa, static_cast<int>(da)});
                    if (d >= -12 && d <= 30) {
                      if (n < z0_idx) {
                        max_att_minus_idx[s] =
                            std::max(max_att_minus_idx[s], n);
                      } else if (n > z1_idx) {
                        min_att_plus_idx[s] = std::min(min_att_plus_idx[s], n);
                      }
                      if (sa == s && da < -12) {
                        max_same_shell_att_minus[s] = std::max(
                            max_same_shell_att_minus[s], static_cast<int>(da));
                      } else if (sa == s && da > 30) {
                        has_same_shell_att_plus[s] = true;
                      } else if (sa < s) {
                        int64_t min_below =
                            (e == 3) ? (8 * k + 1) : (8 * k - 5);
                        if (m - n < min_below) {
                          res.lemma53_verified_on_all_windows = false;
                        }
                      } else if (sa > s) {
                        if (n - m < 8 * k - 1) {
                          res.lemma53_verified_on_all_windows = false;
                        }
                      }
                    }
                    break;
                  }
                }
                break;
              }
            }
          }
        }
      }
    }

    // Evaluates Lemma 5.3 with counted pointers pi_B(m), pi_R(m) for lead in
    // 0..43 (or Lemma 5.4's two-pass rule when lead == 44) on shell s for the
    // 43-cell strip Z = [-12, 30].
    // Note on other-shell attackers (Lemma 6.4 separation < 8k - 11):
    // Every attacker on an earlier shell (sa < s) lies >= 8k - 5 indices below
    // m at a regular corner (>= 8k + 1 at the shell junction), so it is always
    // <= pi_X(m) and hence always visible. Every attacker on a later shell
    // (sa > s) lies >= 8k - 1 indices above m, so it is always > pi_X(m) and
    // hence never visible.
    // Note on lead == 0: at lead == 0 (the round-boundary case where Black
    // moves first), leader == 1 and leader == 2 give the identical pointer
    // ranks k_r = nb and k_b = nr + 1.
    auto eval_shell_lemma53 = [&](int s, const uint8_t grid[][51], uint8_t c_in,
                                  uint8_t seed_col, uint8_t leader, int lead,
                                  uint8_t out_row[51]) {
      for (int d = -20; d < -12; ++d) out_row[d + 20] = c_in;
      bool att_b_below[51] = {false};
      bool att_r_below[51] = {false};
      for (int d = -12; d <= 30; ++d) {
        bool ab = false, ar = false;
        for (auto [sa, da] : att_list[s][d + 20]) {
          if (sa < 0) {
            if (c_in == 1)
              ab = true;
            else
              ar = true;
          } else if (sa < s || (sa == s && da < -12)) {
            uint8_t c =
                (sa < s) ? ((da >= -20 && da <= 30) ? grid[sa][da + 20] : c_in)
                         : c_in;
            if (c == 1) ab = true;
            if (c == 2) ar = true;
          }
        }
        att_b_below[d + 20] = ab;
        att_r_below[d + 20] = ar;
      }

      if (lead > 43) {
        // Lemma 5.4 two-pass rule for leads exceeding the 43-cell strip
        // Z = [z0, z1] = [-12, 30]:
        uint8_t x_col = leader;
        uint8_t y_col = 3 - x_col;
        for (int d = -12; d <= 30; ++d) {
          if (d == d_seed) {
            out_row[d + 20] = seed_col;
          } else {
            bool blocked_by_y =
                (x_col == 1) ? att_r_below[d + 20] : att_b_below[d + 20];
            out_row[d + 20] = blocked_by_y ? 0 : x_col;
          }
        }
        for (int d = -12; d <= 30; ++d) {
          if (out_row[d + 20] != 0) continue;
          bool blocked_by_x =
              (y_col == 2) ? att_b_below[d + 20] : att_r_below[d + 20];
          for (auto [sa, da] : att_list[s][d + 20]) {
            if (sa == s && da >= -12 && da <= 30 && out_row[da + 20] == x_col) {
              blocked_by_x = true;
            }
          }
          if (!blocked_by_x) out_row[d + 20] = y_col;
        }
        // Explicitly verify conditions (i)-(iii) of Lemma 5.4 on
        // Z = [z0, z1] = [c_e(k)-12, c_e(k)+30] using the computed attacker
        // bounds max Att^-(Z) and min Att^+(Z) and Lemma 6.4 separation
        // (< 8k - 11):
        int64_t k = k0 + s;
        int64_t c_ek = (2 * k - 1) * (2 * k - 1) + 2 * k * (e + 1) - 1;
        int64_t z0_idx = c_ek - 12;
        int64_t z1_idx = c_ek + 30;
        int64_t max_sep = 8 * k - 12;
        int nb_z1 = 0, nr_z1 = 0;
        for (int d = -12; d < 30; ++d) {
          if (out_row[d + 20] == 1) ++nb_z1;
          if (out_row[d + 20] == 2) ++nr_z1;
        }
        int total_b_in_z = nb_z1 + (out_row[30 + 20] == 1 ? 1 : 0);
        int total_r_in_z = nr_z1 + (out_row[30 + 20] == 2 ? 1 : 0);
        int k_opp_z1 = (x_col == 1) ? std::max(0, nb_z1 - lead)
                                    : std::max(0, nr_z1 + 1 - lead);
        int k_opp_after_z1 = (x_col == 1)
                                 ? std::max(0, total_b_in_z - lead)
                                 : std::max(0, total_r_in_z + 1 - lead);
        int k_lead_z1 = (x_col == 1) ? (nr_z1 + lead + 1) : (nb_z1 + lead);
        int total_lead_in_z = (x_col == 1) ? total_b_in_z : total_r_in_z;
        // (i) pi_X(z0) >= max Att^-(Z): on the same shell, every attacker in
        // Att^-(Z) has da <= max_same_shell_att_minus[s] <= -13 = z0 - 1 (where
        // the incoming side d <= -13 is monochromatic c_in), and every
        // earlier-shell attacker in Att^-(Z) lies >= 8k - 5 > max_sep below m;
        // (ii) pi_X(z1) < z0 (both at z1 and after z1: k_opp_z1 == 0 and
        // k_opp_after_z1 == 0);
        // (iii) z1 < pi_Y(z1) < min Att^+(Z) (no same-shell attackers above z1,
        // every cell m in Z has all later-shell attackers >= m + 8k - 1 >
        // m + max_sep, and min_att_plus_idx[s] >= z0_idx + 8k - 1 >
        // z1_idx + 2 * (k_lead_z1 - total_lead_in_z)).
        int64_t pi_y_z1_upper =
            z1_idx + 2 * static_cast<int64_t>(k_lead_z1 - total_lead_in_z);
        int64_t min_below_gap = (e == 3) ? (8 * k + 1) : (8 * k - 5);
        bool cond_i_ok = (max_same_shell_att_minus[s] == -1000) &&
                         (max_att_minus_idx[s] <= z1_idx - min_below_gap) &&
                         (z0_idx - max_sep > max_att_minus_idx[s] - 42);
        bool cond_ii_ok = (k_opp_z1 == 0) && (k_opp_after_z1 == 0);
        bool cond_iii_ok = (k_lead_z1 > total_lead_in_z) &&
                           !has_same_shell_att_plus[s] &&
                           (min_att_plus_idx[s] > z0_idx + max_sep) &&
                           (pi_y_z1_upper < min_att_plus_idx[s]);
        if (!cond_i_ok || !cond_ii_ok || !cond_iii_ok) {
          res.lemma53_verified_on_all_windows = false;
        }
      } else {
        // Lemma 5.3 with counted pointers pi_B(m) = r'_{t_B(m)-1},
        // pi_R(m) = b'_{t_R(m)} and V_B(m), V_R(m) for lead in 0..43.
        // Note: d = -4 (for e = 0) or d = -3 (for e = 3) has a same-shell
        // attacker 5 indices above it (da = +1 or +2), so we iterate to a
        // fixed point on [-12, 30] and then verify equation (5.1) at every
        // cell.
        for (int d = -12; d <= 30; ++d) {
          out_row[d + 20] = (d == d_seed) ? seed_col : c_in;
        }
        for (int pass = 0; pass < 3; ++pass) {
          std::vector<int> b_cells, r_cells;
          for (int d = -12; d <= 30; ++d) {
            if (out_row[d + 20] == 1) b_cells.push_back(d);
            if (out_row[d + 20] == 2) r_cells.push_back(d);
          }
          uint8_t next_row[51];
          for (int i = 0; i < 51; ++i) next_row[i] = out_row[i];
          int nb = 0, nr = 0;
          for (int d = -12; d <= 30; ++d) {
            if (d != d_seed) {
              int k_r = (leader == 1) ? std::max(0, nb - lead) : (nb + lead);
              int k_b =
                  (leader == 1) ? (nr + lead + 1) : std::max(0, nr + 1 - lead);
              int pi_b = (k_r == 0)
                             ? -13
                             : (k_r - 1 < static_cast<int>(r_cells.size())
                                    ? r_cells[k_r - 1]
                                    : 100);
              int pi_r = (k_b == 0)
                             ? -13
                             : (k_b - 1 < static_cast<int>(b_cells.size())
                                    ? b_cells[k_b - 1]
                                    : 100);
              bool b_blocked =
                  (out_row[d + 20] == 2 && d <= pi_b) || att_r_below[d + 20];
              bool r_blocked =
                  (out_row[d + 20] == 1 && d <= pi_r) || att_b_below[d + 20];
              for (auto [sa, da] : att_list[s][d + 20]) {
                if (sa == s && da >= -12 && da <= 30) {
                  if (out_row[da + 20] == 2 && da <= pi_b) b_blocked = true;
                  if (out_row[da + 20] == 1 && da <= pi_r) r_blocked = true;
                }
              }
              next_row[d + 20] = !b_blocked ? 1 : (!r_blocked ? 2 : 0);
            }
            if (out_row[d + 20] == 1) ++nb;
            if (out_row[d + 20] == 2) ++nr;
          }
          bool changed = false;
          for (int i = 0; i < 51; ++i) {
            if (next_row[i] != out_row[i]) changed = true;
            out_row[i] = next_row[i];
          }
          if (!changed) break;
        }
      }

      // Explicitly verify that the resulting window (for BOTH lead in 0..43 and
      // lead == 44) satisfies equation (5.1) of Lemma 5.3 at every non-seed
      // cell d in [-12, 30], including that !b_blocked and !r_blocked are never
      // simultaneously true:
      std::vector<int> b_cells, r_cells;
      for (int d = -12; d <= 30; ++d) {
        if (out_row[d + 20] == 1) b_cells.push_back(d);
        if (out_row[d + 20] == 2) r_cells.push_back(d);
      }
      int nb = 0, nr = 0;
      for (int d = -12; d <= 30; ++d) {
        if (d != d_seed) {
          int k_r = (leader == 1) ? std::max(0, nb - lead) : (nb + lead);
          int k_b =
              (leader == 1) ? (nr + lead + 1) : std::max(0, nr + 1 - lead);
          int pi_b = (k_r == 0) ? -13
                                : (k_r - 1 < static_cast<int>(r_cells.size())
                                       ? r_cells[k_r - 1]
                                       : 100);
          int pi_r = (k_b == 0) ? -13
                                : (k_b - 1 < static_cast<int>(b_cells.size())
                                       ? b_cells[k_b - 1]
                                       : 100);
          bool b_blocked =
              (out_row[d + 20] == 2 && d <= pi_b) || att_r_below[d + 20];
          bool r_blocked =
              (out_row[d + 20] == 1 && d <= pi_r) || att_b_below[d + 20];
          for (auto [sa, da] : att_list[s][d + 20]) {
            if (sa == s && da >= -12 && da <= 30) {
              if (out_row[da + 20] == 2 && da <= pi_b) b_blocked = true;
              if (out_row[da + 20] == 1 && da <= pi_r) r_blocked = true;
            }
          }
          bool both_unblocked = (!b_blocked && !r_blocked);
          bool eq51_ok = !both_unblocked &&
                         ((out_row[d + 20] == 1) == (!b_blocked)) &&
                         ((out_row[d + 20] == 2) == (!r_blocked)) &&
                         ((out_row[d + 20] == 0) == (b_blocked && r_blocked));
          if (!eq51_ok) {
            res.lemma53_verified_on_all_windows = false;
          }
        }
        if (out_row[d + 20] == 1) ++nb;
        if (out_row[d + 20] == 2) ++nr;
      }
    };

    std::set<std::vector<uint8_t>> wins_b, wins_r, wins_all;
    int max_dev = 0;
    const int total_seed_masks = 1 << num_shells;
    for (uint8_t c_in : {uint8_t{1}, uint8_t{2}}) {
      for (int seed_mask = 0; seed_mask < total_seed_masks; ++seed_mask) {
        uint8_t grid[num_shells][51] = {{0}};
        // Evolve shell by shell (s = 0..num_shells-1). At each shell s, vary
        // (leader_s, lead_s) over all valid pairs (lead_s in 0..44, leader_s
        // in {1, 2}) independently of earlier shells, and verify that all
        // choices of (leader_s, lead_s) collapse to a single row on [-12, 30]
        // for a given (c_in, seed_history).
        for (int s = 0; s < num_shells; ++s) {
          uint8_t sc = ((seed_mask >> s) & 1) ? 2 : 1;
          uint8_t ref_row[51] = {0};
          bool have_ref = false;
          for (uint8_t leader_s : {uint8_t{1}, uint8_t{2}}) {
            for (int lead_s = 0; lead_s <= 44; ++lead_s) {
              uint8_t cand_row[51] = {0};
              eval_shell_lemma53(s, grid, c_in, sc, leader_s, lead_s, cand_row);
              if (!have_ref) {
                for (int i = 0; i < 51; ++i) ref_row[i] = cand_row[i];
                have_ref = true;
              } else {
                for (int i = 0; i < 51; ++i) {
                  if (cand_row[i] != ref_row[i]) {
                    res.lemma53_verified_on_all_windows = false;
                  }
                }
              }
            }
          }
          for (int i = 0; i < 51; ++i) grid[s][i] = ref_row[i];
        }

        const int last_s = num_shells - 1;
        uint8_t seed_s = ((seed_mask >> last_s) & 1) ? 2 : 1;
        uint8_t seed_s_minus_1 = ((seed_mask >> (last_s - 1)) & 1) ? 2 : 1;
        uint8_t seed_s_minus_2 = ((seed_mask >> (last_s - 2)) & 1) ? 2 : 1;

        // Verify the exact paper structure on the entire strip d in [-12, 30]:
        // - d == d_seed: seed_s
        // - d in {d_seed + 3, d_seed + 4}: Gray (0) iff seed_{s-1} != c_in,
        //   else c_in
        // - d == d_seed + 6: Gray (0) iff seed_{s-2} != c_in, else c_in
        // - all other d in [-12, 30]: c_in.
        for (int d = -12; d <= 30; ++d) {
          uint8_t exp_c = c_in;
          if (d == d_seed) {
            exp_c = seed_s;
          } else if (d == d_seed + 3 || d == d_seed + 4) {
            exp_c = (seed_s_minus_1 != c_in) ? 0 : c_in;
          } else if (d == d_seed + 6) {
            exp_c = (seed_s_minus_2 != c_in) ? 0 : c_in;
          }
          if (grid[last_s][d + 20] != exp_c) {
            res.window_structure_matches_oracle = false;
          }
          if (grid[last_s][d + 20] != c_in) {
            if (d <= 0) {
              res.incoming_side_has_no_deviation = false;
            } else {
              max_dev = std::max(max_dev, d);
            }
          }
        }

        std::vector<uint8_t> win(25);
        for (int d = -12; d <= 12; ++d) {
          win[d + 12] = grid[last_s][d + 20];
        }
        bool is_new = (c_in == 1) ? (wins_b.find(win) == wins_b.end())
                                  : (wins_r.find(win) == wins_r.end());
        if (is_new) {
          std::string wstr;
          for (int d = -12; d <= 12; ++d) {
            wstr.push_back(ColorToChar(win[d + 12]));
            if (d == 0) wstr.push_back('|');
          }
          std::ostringstream lbl;
          lbl << "balance cells(s-2,s-1,s)=(" << ColorToChar(seed_s_minus_2)
              << "," << ColorToChar(seed_s_minus_1) << ","
              << ColorToChar(seed_s) << "): " << wstr;
          if (c_in == 1)
            out_win_strs_b->push_back(lbl.str());
          else
            out_win_strs_r->push_back(lbl.str());
        }
        if (c_in == 1)
          wins_b.insert(win);
        else
          wins_r.insert(win);
        wins_all.insert(std::move(win));
      }
    }
    *out_num_b = static_cast<int>(wins_b.size());
    *out_num_r = static_cast<int>(wins_r.size());
    *out_num_total = static_cast<int>(wins_all.size());
    *out_max_start_dev = max_dev;
  };

  analyze_corner_type(
      0, &res.reachable_windows_regular_b, &res.reachable_windows_regular_r,
      &res.reachable_windows_regular, &res.max_deviation_start_dist_regular,
      &printed_windows_reg_b, &printed_windows_reg_r);
  analyze_corner_type(
      3, &res.reachable_windows_junction_b, &res.reachable_windows_junction_r,
      &res.reachable_windows_junction, &res.max_deviation_start_dist_junction,
      &printed_windows_junc_b, &printed_windows_junc_r);

  VerifyQuietCornersSingleOrbitWall(rot, &res);

  std::ostringstream geom_oss;
  VerifyP6TableA2Geometry(rot, p6, &res, &geom_oss);

  std::ostringstream oss;
  oss << "Finite check (c) of Section 6.3 (A.3): Outgoing windows of P6 "
         "(Lemma A.4; Lemma 5.3 counted pointers, "
         "all leads 0..43 + Lemma 5.4 at lead=44):\n"
      << "  - Reachable 25-cell windows at regular corner: "
      << res.reachable_windows_regular << " ("
      << res.reachable_windows_regular_b << " for incoming B, "
      << res.reachable_windows_regular_r << " for incoming R)\n"
      << "  - Reachable 25-cell windows at shell junction: "
      << res.reachable_windows_junction << " ("
      << res.reachable_windows_junction_b << " for incoming B, "
      << res.reachable_windows_junction_r << " for incoming R)\n"
      << "  - Incoming side has 0 deviations: "
      << (res.incoming_side_has_no_deviation ? "PASS" : "FAIL") << "\n"
      << "  - Max start-distance of deviation on outgoing side (scanned up to "
         "d=30): "
      << res.max_deviation_start_dist_regular << " <= 9 (regular), "
      << res.max_deviation_start_dist_junction << " <= 10 (junction)\n"
      << "  - Window cell structure matches exact balance-cell delay oracle: "
      << (res.window_structure_matches_oracle ? "PASS" : "FAIL") << "\n"
      << "  - Lemma 5.3 equation (5.1) & Lemma 5.4 (i)-(iii) verified on all "
         "windows: "
      << (res.lemma53_verified_on_all_windows ? "PASS" : "FAIL") << "\n"
      << "  - Single orbit wall (52 shells, 32 runs) with balance cell "
         "agreeing "
         "with the running balance leaves 1 wall: k0=70: "
      << res.single_wall_runs_k70
      << "/32, k0=100: " << res.single_wall_runs_k100
      << "/32, k0=1000: " << res.single_wall_runs_k1000 << "/32 ("
      << (res.single_orbit_wall_leaves_one_wall ? "PASS" : "FAIL") << ")\n"
      << "  - Single orbit wall with balance cell forced to old corner color "
         "(new "
         "color leading by >= 3) emits 3-wall packet (B|RR|B|R): k0=70: "
      << res.single_wall_3wall_k70
      << "/32, k0=100: " << res.single_wall_3wall_k100
      << "/32, k0=1000: " << res.single_wall_3wall_k1000 << "/32\n"
      << "  - Reachable 25-cell windows d in [-12, 12] ('|' marks corner "
         "d=0):\n"
      << "    Regular corner (e=0), incoming B:\n";
  for (const auto& s : printed_windows_reg_b) oss << "      " << s << "\n";
  oss << "    Regular corner (e=0), incoming R:\n";
  for (const auto& s : printed_windows_reg_r) oss << "      " << s << "\n";
  oss << "    Shell junction (e=3), incoming B:\n";
  for (const auto& s : printed_windows_junc_b) oss << "      " << s << "\n";
  oss << "    Shell junction (e=3), incoming R:\n";
  for (const auto& s : printed_windows_junc_r) oss << "      " << s << "\n";
  oss << "Lemma A.4 attack geometry near the corners:\n" << geom_oss.str();
  res.report = oss.str();
  return res;
}

namespace {

// Strip of the seed-flip passage test (same as the single orbit wall check of
// VerifyQuietCornersSingleOrbitWall): offsets d in [-35, 130] from the corner
// cell c_e(k), evolved on Z = [-15, 130]; the incoming side d < -15 is held
// on the orbit wall.
constexpr int kPassDMin = -35;
constexpr int kPassDMax = 130;
constexpr int kPassZ0 = -15;
constexpr int kPassWidth = kPassDMax - kPassDMin + 1;  // 166
constexpr int kPassZLen = kPassDMax - kPassZ0 + 1;     // 146
constexpr int kPassMaxLead = 147;
// Pointer position beyond the strip (no such placement inside Z).
constexpr int kPassFar = 1000;

// Attackers of the cells of Z on one evolved shell s, split by where their
// colour comes from.
struct PassageShellAttackers {
  // Per Z cell j = d - z0: attackers on an earlier shell (sa < s), as
  // (sa, da) pairs.
  std::vector<std::pair<int, int>> prev[kPassZLen];
  // Per Z cell: attacked from the held incoming part (sa == s, da < z0) by a
  // Black / Red cell. Constant per shell.
  bool pre_b[kPassZLen];
  bool pre_r[kPassZLen];
  // Per Z cell: attackers in Z on the same shell, as Z indices.
  std::vector<int> inz[kPassZLen];
};

// Evaluates the row of one shell on Z for the signed lead delta0 under
// Lemma 5.3 with counted pointers (Lemma 5.4's two-pass rule for
// |delta0| > |Z|), every cell decided by (5.1); writes the Z cells to z and
// returns whether (5.1) holds at every cell of Z. This is the evaluation of
// VerifyQuietCornersSingleOrbitWall with force_seed == false, on Z indices.
bool EvalPassageRow(const std::vector<int>* inz, const bool* att_b_below,
                    const bool* att_r_below, int delta0, uint8_t* z) {
  if (std::abs(delta0) > kPassZLen) {
    const uint8_t x_col = (delta0 <= 0) ? 1 : 2;
    const uint8_t y_col = 3 - x_col;
    for (int j = 0; j < kPassZLen; ++j) {
      const bool blocked_by_y = (x_col == 1) ? att_r_below[j] : att_b_below[j];
      z[j] = blocked_by_y ? 0 : x_col;
    }
    for (int j = 0; j < kPassZLen; ++j) {
      if (z[j] != 0) continue;
      bool blocked_by_x = (y_col == 2) ? att_b_below[j] : att_r_below[j];
      for (int da : inz[j]) {
        if (z[da] == x_col) blocked_by_x = true;
      }
      if (!blocked_by_x) z[j] = y_col;
    }
  } else {
    const uint8_t init_col = (delta0 <= 0) ? 1 : 2;
    for (int j = 0; j < kPassZLen; ++j) z[j] = init_col;
    uint8_t prev_z[kPassZLen];
    int b_cells[kPassZLen];
    int r_cells[kPassZLen];
    for (int pass = 0; pass < 10; ++pass) {
      std::copy(z, z + kPassZLen, prev_z);
      int n_bc = 0, n_rc = 0;
      for (int j = 0; j < kPassZLen; ++j) {
        if (z[j] == 1) b_cells[n_bc++] = j;
        if (z[j] == 2) r_cells[n_rc++] = j;
      }
      int nb = 0, nr = 0;
      for (int j = 0; j < kPassZLen; ++j) {
        const int k_r = std::max(0, nb + delta0);
        const int k_b = std::max(0, nr + 1 - delta0);
        const int pi_b =
            (k_r == 0) ? -1 : (k_r - 1 < n_rc ? r_cells[k_r - 1] : kPassFar);
        const int pi_r =
            (k_b == 0) ? -1 : (k_b - 1 < n_bc ? b_cells[k_b - 1] : kPassFar);
        bool att_by_vb = att_r_below[j];
        bool att_by_vr = att_b_below[j];
        for (int da : inz[j]) {
          const uint8_t ca = z[da];
          if (ca == 2 && da <= pi_b) att_by_vb = true;
          if (ca == 1 && da <= pi_r) att_by_vr = true;
        }
        if (att_by_vb && att_by_vr) {
          z[j] = 0;
        } else if (!att_by_vb && att_by_vr) {
          z[j] = 1;
        } else if (att_by_vb && !att_by_vr) {
          z[j] = 2;
        } else {
          z[j] = ((nb - nr) + delta0 <= 0) ? 1 : 2;
        }
        if (z[j] == 1) ++nb;
        if (z[j] == 2) ++nr;
      }
      if (std::equal(z, z + kPassZLen, prev_z)) break;
    }
  }

  // (5.1) at every cell of Z.
  int b_cells[kPassZLen];
  int r_cells[kPassZLen];
  int n_bc = 0, n_rc = 0;
  for (int j = 0; j < kPassZLen; ++j) {
    if (z[j] == 1) b_cells[n_bc++] = j;
    if (z[j] == 2) r_cells[n_rc++] = j;
  }
  int nb = 0, nr = 0;
  bool ok = true;
  for (int j = 0; j < kPassZLen; ++j) {
    const uint8_t c = z[j];
    const int k_r = std::max(0, nb + delta0);
    const int k_b = std::max(0, nr + 1 - delta0);
    const int pi_b =
        (k_r == 0) ? -1 : (k_r - 1 < n_rc ? r_cells[k_r - 1] : kPassFar);
    const int pi_r =
        (k_b == 0) ? -1 : (k_b - 1 < n_bc ? b_cells[k_b - 1] : kPassFar);
    bool b_blocked = (c == 2 && j <= pi_b) || att_r_below[j];
    bool r_blocked = (c == 1 && j <= pi_r) || att_b_below[j];
    for (int da : inz[j]) {
      const uint8_t ca = z[da];
      if (ca == 2 && da <= pi_b) b_blocked = true;
      if (ca == 1 && da <= pi_r) r_blocked = true;
    }
    const bool both_unblocked = (!b_blocked && !r_blocked);
    const bool cell_ok = !both_unblocked && ((c == 1) == (!b_blocked)) &&
                         ((c == 2) == (!r_blocked)) &&
                         ((c == 0) == (b_blocked && r_blocked));
    if (!cell_ok) ok = false;
    if (c == 1) ++nb;
    if (c == 2) ++nr;
  }
  return ok;
}

// Number of colour changes between consecutive non-gray cells of row (one
// byte per strip cell d in [-35, 130]) on [d_lo, d_hi].
int CountPassageWalls(const char* row, int d_lo, int d_hi) {
  uint8_t last_c = 0;
  int walls = 0;
  for (int d = d_lo; d <= d_hi; ++d) {
    const uint8_t c = static_cast<uint8_t>(row[d - kPassDMin]);
    if (c == 1 || c == 2) {
      if (last_c != 0 && c != last_c) ++walls;
      last_c = c;
    }
  }
  return walls;
}

}  // namespace

CornerPassageResult RunCornerPassageFreeSeed(int config,
                                             const CornerPassageOptions& opts) {
  CornerPassageResult res;
  res.config = config;
  const int e_idx = (config >> 4) & 1;
  res.orient = (config >> 3) & 1;
  res.rel_class = (config >> 1) & 3;
  res.init_seed = (config & 1) ? 2 : 1;
  res.e = (e_idx == 0) ? 0 : 3;
  const int n_sh = opts.num_shells;
  const int e = res.e;
  const int d_seed = (e == 3) ? 4 : 3;
  const uint8_t c_behind = (res.orient == 0) ? 1 : 2;
  const uint8_t c_ahead = 3 - c_behind;
  const int d0 = -24 - res.rel_class;
  const uint8_t init_seed = static_cast<uint8_t>(res.init_seed);

  const std::vector<Offset> p6 =
      ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd);
  Vec2 rot[4][4];
  for (int d = 0; d < 4; ++d) {
    for (int i = 0; i < 4; ++i) {
      rot[d][i] = RotateOffset(p6[i].fwd, p6[i].right, d);
    }
  }

  // Colour of the incoming orbit wall at shell s_idx: the wall sits at
  // d0 + floor(7 s / 3) - s, gray on two shells out of three.
  auto wall_col = [&](int s_idx, int d_off) -> uint8_t {
    const int64_t wp = d0 + FloorDiv(7LL * s_idx, 3LL) - s_idx;
    const bool wg = (s_idx % 3 != 0);
    if (d_off < wp) return c_behind;
    if (d_off == wp && wg) return 0;
    return c_ahead;
  };

  // Attackers of every strip cell, as in VerifyQuietCornersSingleOrbitWall.
  std::vector<std::vector<std::vector<std::pair<int, int>>>> corner_att(
      n_sh, std::vector<std::vector<std::pair<int, int>>>(kPassWidth));
  for (int s = 0; s < n_sh; ++s) {
    const int64_t k = opts.k0 + s;
    const int64_t c_ek = (2 * k - 1) * (2 * k - 1) + 2 * k * (e + 1) - 1;
    for (int d = kPassZ0; d <= kPassDMax; ++d) {
      const int64_t m = c_ek + d;
      int64_t mx, my, mk;
      int mdir;
      SpiralIndexToCoords(m, mx, my, mdir, mk, 4);
      for (int dx = -4; dx <= 4; ++dx) {
        for (int dy = -4; dy <= 4; ++dy) {
          const int64_t nx = mx + dx;
          const int64_t ny = my + dy;
          const int64_t n = CoordsToSpiralIndex(nx, ny);
          int64_t tx, ty, tk;
          int ndir;
          SpiralIndexToCoords(n, tx, ty, ndir, tk, 4);
          for (int i = 0; i < 4; ++i) {
            if (nx + rot[ndir][i].dx == mx && ny + rot[ndir][i].dy == my) {
              for (int sa = std::max(0, s - 4); sa <= std::min(n_sh - 1, s + 4);
                   ++sa) {
                const int64_t ka = opts.k0 + sa;
                const int64_t c_eka =
                    (2 * ka - 1) * (2 * ka - 1) + 2 * ka * (e + 1) - 1;
                const int64_t da = n - c_eka;
                if (da >= kPassDMin && da <= kPassDMax) {
                  corner_att[s][d - kPassDMin].push_back(
                      {sa, static_cast<int>(da)});
                  break;
                }
              }
              break;
            }
          }
        }
      }
    }
  }

  // Initial 4 shells: the orbit wall, the seed cell with the initial seed
  // colour and, if that is not the colour ahead of the wall, the gray cells
  // at d_seed + 3, + 4, + 6.
  std::string init_state(4 * kPassWidth, static_cast<char>(c_ahead));
  for (int s = 0; s < 4; ++s) {
    for (int d = kPassDMin; d <= kPassDMax; ++d) {
      uint8_t c;
      if (d == d_seed) {
        c = init_seed;
      } else if ((d == d_seed + 3 || d == d_seed + 4 || d == d_seed + 6) &&
                 init_seed != c_ahead) {
        c = 0;
      } else {
        c = wall_col(s, d);
      }
      init_state[s * kPassWidth + (d - kPassDMin)] = static_cast<char>(c);
    }
  }

  std::set<std::string> states = {init_state};
  PassageShellAttackers sh;
  bool att_b[kPassZLen];
  bool att_r[kPassZLen];
  uint8_t z[kPassZLen];
  for (int s = 4; s < n_sh && !res.blowup; ++s) {
    std::string prefix(kPassWidth, static_cast<char>(c_ahead));
    for (int d = kPassDMin; d < kPassZ0; ++d) {
      prefix[d - kPassDMin] = static_cast<char>(wall_col(s, d));
    }
    for (int j = 0; j < kPassZLen; ++j) {
      sh.prev[j].clear();
      sh.inz[j].clear();
      sh.pre_b[j] = false;
      sh.pre_r[j] = false;
      for (auto [sa, da] : corner_att[s][j + kPassZ0 - kPassDMin]) {
        if (sa < s) {
          sh.prev[j].push_back({sa, da});
        } else if (sa == s && da < kPassZ0) {
          const uint8_t ca = static_cast<uint8_t>(prefix[da - kPassDMin]);
          if (ca == 1) sh.pre_b[j] = true;
          if (ca == 2) sh.pre_r[j] = true;
        } else if (sa == s && da <= kPassDMax) {
          sh.inz[j].push_back(da - kPassZ0);
        }
      }
    }
    std::set<std::string> next_states;
    for (const std::string& st : states) {
      // Row sa of the grid is row sa - (s - 4) of the state.
      for (int j = 0; j < kPassZLen; ++j) {
        bool ab = sh.pre_b[j];
        bool ar = sh.pre_r[j];
        for (const auto& [sa, da] : sh.prev[j]) {
          const uint8_t ca = static_cast<uint8_t>(
              st[(sa - (s - 4)) * kPassWidth + (da - kPassDMin)]);
          if (ca == 1) ab = true;
          if (ca == 2) ar = true;
        }
        att_b[j] = ab;
        att_r[j] = ar;
      }
      std::set<std::string> distinct_rows;
      for (int delta0 = -kPassMaxLead; delta0 <= kPassMaxLead; ++delta0) {
        if (!EvalPassageRow(sh.inz, att_b, att_r, delta0, z)) {
          res.eq51_ok = false;
          ++res.eq51_failures;
        }
        if (opts.hold_seed && z[d_seed - kPassZ0] != init_seed) continue;
        std::string row = prefix;
        for (int j = 0; j < kPassZLen; ++j) {
          row[j + kPassZ0 - kPassDMin] = static_cast<char>(z[j]);
        }
        distinct_rows.insert(std::move(row));
      }
      if (distinct_rows.empty()) ++res.states_without_successor;
      for (const std::string& row : distinct_rows) {
        const int wi = CountPassageWalls(row.data(), kPassDMin, -13);
        const int wo = CountPassageWalls(row.data(), 13, kPassDMax);
        res.max_walls_outside_zone =
            std::max(res.max_walls_outside_zone, wi + wo);
        res.max_w_out = std::max(res.max_w_out, wo);
        next_states.insert(st.substr(kPassWidth) + row);
      }
    }
    states = std::move(next_states);
    res.max_states = std::max(res.max_states, states.size());
    if (states.size() > opts.max_states_limit) res.blowup = true;
  }
  std::map<int, int64_t> final_w;
  for (const std::string& st : states) {
    ++final_w[CountPassageWalls(st.data() + 3 * kPassWidth, 13, kPassDMax)];
  }
  res.final_states = states.size();
  res.final_w_out.assign(final_w.begin(), final_w.end());
  return res;
}

std::string FormatCornerPassageLine(const CornerPassageResult& r) {
  std::ostringstream oss;
  oss << "FREE config=" << r.config << " e=" << r.e
      << " orient=" << (r.orient == 0 ? "B|R" : "R|B") << " rel=" << r.rel_class
      << " init_seed=" << (r.init_seed == 1 ? "B" : "R")
      << ": eq51=" << (r.eq51_ok ? 1 : 0)
      << " eq51_failures=" << r.eq51_failures
      << " blowup=" << (r.blowup ? 1 : 0) << " max_states=" << r.max_states
      << " final_states=" << r.final_states
      << " states_without_successor=" << r.states_without_successor
      << " max_walls_outside_zone=" << r.max_walls_outside_zone
      << " max_w_out=" << r.max_w_out << " final_w_out:";
  for (const auto& [w, n] : r.final_w_out) oss << " " << w << ":" << n;
  oss << "\n";
  return oss.str();
}

std::string FormatCornerPassageTable(
    const std::vector<CornerPassageResult>& results) {
  std::ostringstream oss;
  oss << "config | corner   | wall | rel | seed | final | w_out=1 | w_out=3 | "
         "other w_out      | max_states | (5.1) | blowup\n";
  int64_t tot_final = 0, tot_1 = 0, tot_3 = 0, tot_other = 0;
  bool all_ok = true;
  for (const CornerPassageResult& r : results) {
    int64_t n1 = 0, n3 = 0, n_other = 0;
    std::string other;
    for (const auto& [w, n] : r.final_w_out) {
      if (w == 1) {
        n1 = n;
      } else if (w == 3) {
        n3 = n;
      } else {
        n_other += n;
        other += (other.empty() ? "" : ",") + std::to_string(w) + ":" +
                 std::to_string(n);
      }
    }
    if (other.empty()) other = "-";
    tot_final += static_cast<int64_t>(r.final_states);
    tot_1 += n1;
    tot_3 += n3;
    tot_other += n_other;
    if (!r.eq51_ok || r.blowup) all_ok = false;
    char buf[256];
    std::snprintf(
        buf, sizeof(buf),
        "%6d | %-8s | %-4s | %3d | %-4s | %5lld | %7lld | %7lld | "
        "%-16s | %10zu | %-5s | %s\n",
        r.config, r.e == 0 ? "regular" : "junction",
        r.orient == 0 ? "B|R" : "R|B", r.rel_class,
        r.init_seed == 1 ? "B" : "R", static_cast<long long>(r.final_states),
        static_cast<long long>(n1), static_cast<long long>(n3), other.c_str(),
        r.max_states, r.eq51_ok ? "holds" : "FAILS", r.blowup ? "YES" : "no");
    oss << buf;
  }
  oss << "Total over " << results.size() << " configurations: " << tot_final
      << " final states, " << tot_1 << " with 1 outgoing wall, " << tot_3
      << " with 3, " << tot_other
      << " other; (5.1) and no blowup: " << (all_ok ? "PASS" : "FAIL") << "\n";
  return oss.str();
}

KoutForwardCheckResult VerifyKoutAttacksForward(int64_t max_k) {
  KoutForwardCheckResult res;
  res.max_k = max_k;
  const std::vector<Offset> kout =
      ParseOffsetList("1:2,1:-2,2:1,2:-1", OffsetOrder::kRightFwd);
  const int64_t n_end = (2 * max_k + 1) * (2 * max_k + 1);
  res.min_gap_shell1 = INT64_MAX;
  res.min_gap_minus_8k = INT64_MAX;
  // Same-shell attacks, keyed by (heading convention, side, position on the
  // side: q >= 0 counted from the first cell (0), q < 0 from the end (-1 is
  // the corner cell), offset index) -> (count, min and max of
  // target - source - 8k).
  std::map<std::tuple<int, int, int64_t, int>,
           std::tuple<int64_t, int64_t, int64_t>>
      same_shell;
  std::ostringstream oss;
  for (int entry_up = 0; entry_up < 2; ++entry_up) {
    // The origin under the six seeds: the null seed casts no attacks; the
    // directional seeds attack in their heading frame; the symmetrized seed
    // in all four.
    for (int seed = 0; seed <= 5; ++seed) {
      if (seed == 4) continue;
      for (int u = 0; u < 4; ++u) {
        if (seed != 5 && u != seed) continue;
        for (const Offset& off : kout) {
          const Vec2 v = RotateOffset(off.fwd, off.right, u);
          const int64_t t = CoordsToSpiralIndex(v.dx, v.dy);
          ++res.attacks_checked;
          if (t <= 0) ++res.backward_attacks;
        }
      }
    }
    for (int64_t n = 1; n < n_end; ++n) {
      int64_t x, y, k;
      int dir;
      SpiralIndexToCoords(n, x, y, dir, k, 4, entry_up == 1);
      for (size_t i = 0; i < kout.size(); ++i) {
        const Vec2 v = RotateOffset(kout[i].fwd, kout[i].right, dir);
        const int64_t tx = x + v.dx;
        const int64_t ty = y + v.dy;
        const int64_t t = CoordsToSpiralIndex(tx, ty);
        ++res.attacks_checked;
        if (t <= n) ++res.backward_attacks;
        const int64_t gap = t - n;
        if (k == 1) {
          res.min_gap_shell1 = std::min(res.min_gap_shell1, gap);
          continue;
        }
        res.min_gap_minus_8k = std::min(res.min_gap_minus_8k, gap - 8 * k);
        const int64_t kt = std::max(std::abs(tx), std::abs(ty));
        if (kt == k) {
          ++res.same_shell_attacks;
          const int64_t p = n - (2 * k - 1) * (2 * k - 1);
          const int side = static_cast<int>(p / (2 * k));
          const int64_t q = p % (2 * k);
          const int64_t pos = (q < k) ? q : q - 2 * k;
          auto& entry = same_shell[{entry_up, side, pos, static_cast<int>(i)}];
          if (std::get<0>(entry) == 0) {
            std::get<1>(entry) = gap - 8 * k;
            std::get<2>(entry) = gap - 8 * k;
          }
          ++std::get<0>(entry);
          std::get<1>(entry) = std::min(std::get<1>(entry), gap - 8 * k);
          std::get<2>(entry) = std::max(std::get<2>(entry), gap - 8 * k);
        }
      }
    }
  }
  res.all_forward = (res.backward_attacks == 0);
  oss << "Conjecture 7.2 / Lemma 3.1: every K_out attack goes forward "
         "(target index > source index), shells 0.."
      << max_k
      << ", shell-entry heading Right and Up (§S2), origin under all six "
         "seeds:\n"
      << "  attacks checked: " << res.attacks_checked
      << ", backward or same-index targets: " << res.backward_attacks << " ("
      << (res.all_forward ? "PASS" : "FAIL") << "), so Att+(m) is "
      << (res.all_forward ? "empty" : "NOT empty") << " for every m\n"
      << "  smallest target - source from shell 1: " << res.min_gap_shell1
      << "; smallest (target - source) - 8k from shells k >= 2: "
      << res.min_gap_minus_8k << "\n"
      << "  attacks landing on the source's own shell (k >= 2): "
      << res.same_shell_attacks
      << ", by heading convention, side, position "
         "q of the source on its side (q >= 0 from the first cell, q < 0 from "
         "the end, -1 = corner cell) and offset:\n";
  const char* kSideName[4] = {"E", "N", "W", "S"};
  for (const auto& [key, val] : same_shell) {
    const auto [entry_up, side, pos, oi] = key;
    const auto [count, lo, hi] = val;
    oss << "    entry heading " << (entry_up ? "Up   " : "Right") << " side "
        << kSideName[side] << " q=" << pos << " offset (right, fwd) = ("
        << kout[oi].right << ", " << kout[oi].fwd << "): " << count
        << " cells, target - source - 8k in [" << lo << ", " << hi << "]\n";
  }
  res.report = oss.str();
  return res;
}

Thm61SearchResult RunTheorem61ClassSearch() {
  Thm61SearchResult res{};

  // Generate all 27 outward offsets with 1 <= a <= 3 and -4 <= b <= 4.
  std::vector<Offset> all27;
  for (int a = 1; a <= 3; ++a) {
    for (int b = -4; b <= 4; ++b) {
      all27.push_back({b, a});  // {fwd=b, right=a}
    }
  }

  // Enumerate all subsets of size 2, 3, and 4: C(27,2) + C(27,3) + C(27,4) =
  // 351 + 2925 + 17550 = 20,826.
  std::vector<std::vector<Offset>> all_sets;
  all_sets.reserve(20826);
  for (int i = 0; i < 27; ++i) {
    for (int j = i + 1; j < 27; ++j) {
      all_sets.push_back({all27[i], all27[j]});
      for (int k = j + 1; k < 27; ++k) {
        all_sets.push_back({all27[i], all27[j], all27[k]});
        for (int l = k + 1; l < 27; ++l) {
          all_sets.push_back({all27[i], all27[j], all27[k], all27[l]});
        }
      }
    }
  }
  res.total_sets_tested = static_cast<int>(all_sets.size());

  // Helper: checks the hypothesis H' of Theorem 6.1 on S = {max_a * b - mu * a}
  // for a given max_a and mu: min S >= 0, max S - min S <= max_a, and S
  // contains every s in [1, max S] that max_a does not divide; or the same for
  // -S. (The earlier, stronger hypothesis S in {1, ..., max_a + 1} holds for 44
  // of the 20,826 sets; H' holds for 94.)
  auto satisfies_thm61_hyp = [](const std::vector<Offset>& p_plus, int max_a,
                                int mu) -> bool {
    std::set<int> s_pos, s_neg;
    for (const Offset& o : p_plus) {
      int s = max_a * o.fwd - mu * o.right;
      s_pos.insert(s);
      s_neg.insert(-s);
    }
    auto check_one = [&](const std::set<int>& s_set) {
      if (s_set.empty()) return false;
      int min_s = *s_set.begin();
      int max_s = *s_set.rbegin();
      if (min_s < 0 || max_s - min_s > max_a) return false;
      for (int x = 1; x <= max_s; ++x) {
        if (x % max_a != 0 && s_set.find(x) == s_set.end()) return false;
      }
      return true;
    };
    return check_one(s_pos) || check_one(s_neg);
  };

  // Helper: tests directly whether V(M_{k+1}) <= V(M_k) whenever u = 0 for a
  // given (p_plus, max_a, mu).
  // In M_k, each position p in Z has color in {1 (B), 2 (R), 0 (G)}.
  // New positions are p == 0 (mod max_a), where M_{k+1}(p) = Phi(M_k(p - s) :
  // s in S). Other positions p != 0 (mod max_a) keep M_{k+1}(p) = M_k(p).
  auto passes_empirical_variation_test = [](const std::vector<Offset>& p_plus,
                                            int max_a, int mu) -> bool {
    std::vector<int> s_vec;
    int min_s = INT32_MAX, max_s = INT32_MIN;
    for (const Offset& o : p_plus) {
      int s = max_a * o.fwd - mu * o.right;
      s_vec.push_back(s);
      min_s = std::min(min_s, s);
      max_s = std::max(max_s, s);
    }

    auto eval_step = [&](auto&& get_mk, int p_lo, int p_hi, int right_tail,
                         int* out_v_after) -> bool {
      uint8_t last_c_after = 1;
      int v_after = 0;
      for (int p = p_lo; p <= p_hi; ++p) {
        uint8_t c = 0;
        if (((p % max_a) + max_a) % max_a == 0) {
          bool hb = false, hr = false;
          for (int s : s_vec) {
            uint8_t arg = get_mk(p - s);
            if (arg == 1) hb = true;
            if (arg == 2) hr = true;
          }
          if (!hb && !hr) return false;  // undecided cell (u > 0)
          c = (hb && hr) ? 0 : (hb ? 1 : 2);
        } else {
          c = get_mk(p);
        }
        if (c != 0) {
          if (c != last_c_after) {
            ++v_after;
            last_c_after = c;
          }
        }
      }
      if (right_tail != last_c_after) ++v_after;
      *out_v_after = v_after;
      return true;
    };

    int span_lo = std::min(0, min_s) - 2 * max_a;
    int span_hi = std::max(0, max_s) + 2 * max_a;

    // Stage 1: 1-wall step configurations B...B G...G R...R at every position
    // q0 in [-max_a, max_a] and gray width gw in 0..max_a+2.
    for (int q0 = -max_a; q0 <= max_a; ++q0) {
      for (int gw = 0; gw <= max_a + 4; ++gw) {
        int q1 = q0 + gw;
        auto get_mk = [&](int p) -> uint8_t {
          if (p < q0) return 1;
          if (p < q1) return 0;
          return 2;
        };
        int v_after = 0;
        if (eval_step(get_mk, span_lo + q0, span_hi + q1, 2, &v_after)) {
          if (v_after > 1) return false;
        }
      }
    }

    // Stage 2: 2-wall configurations B...B (G...G) R...R (G...G) B...B across
    // widths up to 16 (covers wide domains where max_s - min_s > 8).
    for (int q0 = 0; q0 < max_a; ++q0) {
      for (int gw1 = 0; gw1 <= 4; ++gw1) {
        int r0 = q0 + gw1;
        for (int rw = 1; rw <= 16; ++rw) {
          int q1 = r0 + rw;
          for (int gw2 = 0; gw2 <= 4; ++gw2) {
            int b1 = q1 + gw2;
            auto get_mk = [&](int p) -> uint8_t {
              if (p < q0) return 1;
              if (p < r0) return 0;
              if (p < q1) return 2;
              if (p < b1) return 0;
              return 1;
            };
            int v_after = 0;
            if (eval_step(get_mk, span_lo, b1 + span_hi, 1, &v_after)) {
              if (v_after > 2) return false;
            }
          }
        }
      }
    }

    // Stage 3: Exhaustive check on words of length 6 first, then length 10 on
    // the few (~200) survivors.
    for (int win_len : {6, 10}) {
      int pow3 = (win_len == 6) ? 729 : 59049;
      for (int right_tail : {1, 2}) {
        for (int code = 0; code < pow3; ++code) {
          uint8_t m_k[10];
          int tmp = code;
          uint8_t last_c = 1;
          int v_before = 0;
          for (int i = 0; i < win_len; ++i) {
            m_k[i] = static_cast<uint8_t>(tmp % 3);
            tmp /= 3;
            if (m_k[i] != 0) {
              if (m_k[i] != last_c) {
                ++v_before;
                last_c = m_k[i];
              }
            }
          }
          if (right_tail != last_c) ++v_before;

          auto get_mk = [&](int p) -> uint8_t {
            if (p < 0) return 1;
            if (p >= win_len) return static_cast<uint8_t>(right_tail);
            return m_k[p];
          };
          int v_after = 0;
          if (eval_step(get_mk, span_lo, win_len + span_hi, right_tail,
                        &v_after)) {
            if (v_after > v_before) return false;
          }
        }
      }
    }
    return true;
  };

  auto normalize_set = [](std::vector<Offset> s) {
    std::sort(s.begin(), s.end(), [](const Offset& x, const Offset& y) {
      return std::tie(x.right, x.fwd) < std::tie(y.right, y.fwd);
    });
    return s;
  };

  const auto p6_plus =
      normalize_set(ParseOffsetList("1:2,1:3,2:4", OffsetOrder::kRightFwd));
  const auto p6_mirror =
      normalize_set(ParseOffsetList("1:-2,1:-3,2:-4", OffsetOrder::kRightFwd));
  const auto p2_plus =
      normalize_set(ParseOffsetList("1:3,1:4", OffsetOrder::kRightFwd));
  const auto row7_plus =
      normalize_set(ParseOffsetList("1:0,3:1", OffsetOrder::kRightFwd));
  // Row 8 has a single outward offset, so it is not among the enumerated sets
  // (two to four offsets); its hypothesis is checked separately below.
  const auto row8_plus =
      normalize_set(ParseOffsetList("2:1", OffsetOrder::kRightFwd));
  const auto row9_plus =
      normalize_set(ParseOffsetList("1:2,2:3,3:3,3:4", OffsetOrder::kRightFwd));
  const auto row10_plus =
      normalize_set(ParseOffsetList("1:3,2:4,3:4", OffsetOrder::kRightFwd));
  const auto kout_plus = normalize_set(
      ParseOffsetList("1:2,1:-2,2:1,2:-1", OffsetOrder::kRightFwd));

  // Initialize failure flags to false and set to true only when tested and
  // confirmed to fail.
  res.table7_row9_fails = false;
  res.table7_row10_fails = false;
  res.k_out_fails = false;

  for (const auto& raw_set : all_sets) {
    auto p_plus = normalize_set(raw_set);
    int max_a = 0;
    for (const Offset& o : p_plus) max_a = std::max(max_a, o.right);

    bool hyp_ok = false;
    for (int mu = -12; mu <= 12; ++mu) {
      if (Gcd64(max_a, mu) != 1) continue;
      if (satisfies_thm61_hyp(p_plus, max_a, mu)) {
        hyp_ok = true;
        break;
      }
    }
    bool var_ok = hyp_ok;
    if (!var_ok) {
      for (int mu = -12; mu <= 12; ++mu) {
        if (Gcd64(max_a, mu) != 1) continue;
        if (passes_empirical_variation_test(p_plus, max_a, mu)) {
          var_ok = true;
          break;
        }
      }
    }
    if (hyp_ok) ++res.sets_satisfying_thm61_hypothesis;
    if (var_ok) ++res.sets_passing_variation_test;

    if (p_plus == p6_plus) {
      res.p6_passes = hyp_ok && var_ok;
      res.p6_core_passes = hyp_ok && var_ok;
    }
    if (p_plus == p6_mirror) res.p6_mirror_passes = hyp_ok && var_ok;
    if (p_plus == p2_plus) res.p2_passes = hyp_ok && var_ok;
    if (p_plus == row7_plus) {
      res.table7_row7_passes = var_ok;
      res.table7_row7_hyp = hyp_ok;
    }
    if (p_plus == row9_plus) res.table7_row9_fails = !var_ok;
    if (p_plus == row10_plus) res.table7_row10_fails = !var_ok;
    if (p_plus == kout_plus) res.k_out_fails = !var_ok;
  }

  {
    int max_a = 0;
    for (const Offset& o : row8_plus) max_a = std::max(max_a, o.right);
    for (int mu = -12; mu <= 12 && !res.table7_row8_hyp; ++mu) {
      if (Gcd64(max_a, mu) != 1) continue;
      res.table7_row8_hyp = satisfies_thm61_hyp(row8_plus, max_a, mu);
    }
  }

  // Rows 6 and 11 of Table 7 (a = 4, not enumerated): the hypothesis H' and
  // the one-step test for every mu coprime to 4 with |mu| <= 12.
  std::ostringstream a4_oss;
  auto check_a4_row = [&](const char* name, const std::vector<Offset>& p_plus,
                          bool* hyp, bool* passes) {
    int max_a = 0;
    for (const Offset& o : p_plus) max_a = std::max(max_a, o.right);
    std::vector<int> hyp_mu, pass_mu;
    for (int mu = -12; mu <= 12; ++mu) {
      if (Gcd64(max_a, mu) != 1) continue;
      if (satisfies_thm61_hyp(p_plus, max_a, mu)) hyp_mu.push_back(mu);
      if (passes_empirical_variation_test(p_plus, max_a, mu)) {
        pass_mu.push_back(mu);
      }
    }
    *hyp = !hyp_mu.empty();
    *passes = *hyp || !pass_mu.empty();
    auto join = [](const std::vector<int>& v) {
      if (v.empty()) return std::string("none");
      std::string out;
      for (size_t i = 0; i < v.size(); ++i) {
        out += (i ? ", " : "") + std::to_string(v[i]);
      }
      return out;
    };
    a4_oss << "  - Table 7 " << name << " (P+ = {";
    for (size_t i = 0; i < p_plus.size(); ++i) {
      a4_oss << (i ? ", " : "") << "(" << p_plus[i].right << ","
             << p_plus[i].fwd << ")";
    }
    a4_oss << "}, a = " << max_a
           << ", mu coprime to a with |mu| <= 12): hypothesis H' holds for mu "
              "in {"
           << join(hyp_mu) << "}; one-step test passes for mu in {"
           << join(pass_mu) << "} -> "
           << (*passes ? (*hyp ? "satisfies the hypothesis"
                               : "passes the test beyond the hypothesis")
                       : "fails the test")
           << "\n";
  };
  check_a4_row(
      "row 6",
      normalize_set(ParseOffsetList("3:2,4:-1", OffsetOrder::kRightFwd)),
      &res.table7_row6_hyp, &res.table7_row6_passes);
  check_a4_row(
      "row 11",
      normalize_set(ParseOffsetList("2:2,3:0,4:3", OffsetOrder::kRightFwd)),
      &res.table7_row11_hyp, &res.table7_row11_passes);

  std::ostringstream oss;
  oss << "Theorem 6.1 Variation-Diminishing Class Search (Section 6.3):\n"
      << "  - Total outward sets P+ tested (2..4 offsets, 1<=a<=3, |b|<=4): "
      << res.total_sets_tested << "\n"
      << "  - Sets satisfying the hypothesis H' of Theorem 6.1 (min S >= 0, "
         "max S - min S <= a, every non-multiple of a up to max S in S; or "
         "-S): "
      << res.sets_satisfying_thm61_hypothesis << "\n"
      << "  - Sets passing finite one-step variation test (<=10 cells between "
         "tails) for some |mu|<=12: "
      << res.sets_passing_variation_test << " ("
      << (res.sets_passing_variation_test -
          res.sets_satisfying_thm61_hypothesis)
      << " beyond Theorem 6.1 hypothesis; "
      << (res.total_sets_tested - res.sets_passing_variation_test)
      << " have explicit counterexamples)\n"
      << "  - Specific pieces: P6/core=" << (res.p6_passes ? "PASS" : "FAIL")
      << ", P6 mirror=" << (res.p6_mirror_passes ? "PASS" : "FAIL")
      << ", P2=" << (res.p2_passes ? "PASS" : "FAIL")
      << ", Table 7 row 7=" << (res.table7_row7_passes ? "PASS" : "FAIL")
      << " (hypothesis: " << (res.table7_row7_hyp ? "yes" : "no") << ")"
      << ", Table 7 row 8 hypothesis (P+ = {(2,1)}, not enumerated): "
      << (res.table7_row8_hyp ? "yes" : "no")
      << ", Table 7 row 9 fails=" << (res.table7_row9_fails ? "yes" : "NO")
      << ", Table 7 row 10 fails=" << (res.table7_row10_fails ? "yes" : "NO")
      << ", K_out fails=" << (res.k_out_fails ? "yes" : "NO") << "\n"
      << a4_oss.str();
  res.report = oss.str();
  return res;
}

}  // namespace red_black_spiral
