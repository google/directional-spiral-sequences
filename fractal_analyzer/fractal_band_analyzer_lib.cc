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

#include "fractal_band_analyzer_lib.h"  // NOLINT(build/include)

#include <unistd.h>  // fsync

#include <algorithm>
#include <atomic>
#include <chrono>  // NOLINT(build/c++11)
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <ios>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>  // NOLINT(build/c++11)
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace red_black_spiral {

std::vector<Offset> ParseOffsetList(const std::string& text, OffsetOrder order,
                                    std::string* error) {
  if (error != nullptr) error->clear();
  std::vector<Offset> offsets;
  std::stringstream items(text);
  std::string item;
  while (std::getline(items, item, ',')) {
    const size_t colon = item.find(':');
    int a = 0, b = 0;
    bool ok = colon != std::string::npos;
    if (ok) {
      std::istringstream first(item.substr(0, colon));
      std::istringstream second(item.substr(colon + 1));
      ok = (first >> a) && first.eof() && (second >> b) && second.eof();
    }
    if (!ok) {
      if (error != nullptr) {
        *error = item.empty() ? "empty offset entry in '" + text + "'"
                              : "malformed offset '" + item +
                                    "' (expected two integers written as a:b)";
      }
      return {};
    }
    if (order == OffsetOrder::kRightFwd) {
      offsets.push_back({/*fwd=*/b, /*right=*/a});
    } else {
      offsets.push_back({/*fwd=*/a, /*right=*/b});
    }
  }
  return offsets;
}

Vec2 RotateOffset(int fwd, int right, int dir) {
  int ux = right;
  int uy = fwd;
  switch (dir) {
    case 1:
      return {ux, uy};  // Up
    case 2:
      return {-uy, ux};  // Left
    case 3:
      return {-ux, -uy};  // Down
    case 0:
      return {uy, -ux};  // Right
    default:
      return {0, 0};
  }
}

int64_t CoordsToSpiralIndex(int64_t x, int64_t y) {
  if (x == 0 && y == 0) return 0;
  int64_t ax = x >= 0 ? x : -x;
  int64_t ay = y >= 0 ? y : -y;
  int64_t k = ax >= ay ? ax : ay;
  int64_t base = (2 * k - 1) * (2 * k - 1) - 1;
  if (x == k && y > -k) return base + (y + k);
  if (y == k && x < k) return base + 2 * k + (k - x);
  if (x == -k && y < k) return base + 4 * k + (k - y);
  return base + 6 * k + (x + k);
}

void SpiralIndexToCoords(int64_t n, int64_t& x, int64_t& y, int& dir,
                         int64_t& k, int origin_seed, bool entry_heading_up) {
  if (n == 0) {
    x = 0;
    y = 0;
    dir = origin_seed;
    k = 0;
    return;
  }
  k = static_cast<int64_t>(
      std::ceil((std::sqrt(static_cast<double>(n + 1)) - 1.0) * 0.5));
  int64_t start = (2 * k - 1) * (2 * k - 1);
  while (start > n) {
    k--;
    start = (2 * k - 1) * (2 * k - 1);
  }
  while ((2 * k + 1) * (2 * k + 1) <= n) {
    k++;
    start = (2 * k - 1) * (2 * k - 1);
  }
  int64_t offset = n - start;
  if (offset == 0) {
    x = k;
    y = 1 - k;
    dir = entry_heading_up ? 1 : 0;
  } else if (offset < 2 * k) {
    x = k;
    y = (1 - k) + offset;
    dir = 1;
  } else if (offset < 4 * k) {
    x = k - (offset - 2 * k + 1);
    y = k;
    dir = 2;
  } else if (offset < 6 * k) {
    x = -k;
    y = k - (offset - 4 * k + 1);
    dir = 3;
  } else {
    x = -k + (offset - 6 * k + 1);
    y = -k;
    dir = 0;
  }
}

int64_t SideIndexShift(int fwd, int right, int64_t k, int side) {
  const int64_t dfwd = fwd;
  const int64_t dright = right;
  return dfwd + dright * (8 * k + 4 * dright + 2 * side - 3);
}

namespace {

// A simulation whose free-cell scan reaches the end of the simulated board
// while a player is still inside the visible board would be silently wrong.
// The margin of every simulator (Lemma 2.3) prevents this; if a future change
// breaks it, stop with an error instead of writing incorrect data.
[[noreturn]] void AbortAtBoardEnd(const char* where, int64_t scan_end,
                                  int64_t trailer, int64_t visible_n) {
  std::fprintf(stderr,
               "Internal error (%s): a free-cell scan reached the end of the "
               "simulated board (index %lld) while a player is at index %lld "
               "< %lld (visible board); the simulation margin is too small.\n",
               where, static_cast<long long>(scan_end),
               static_cast<long long>(trailer),
               static_cast<long long>(visible_n));
  std::abort();
}

}  // namespace

uint64_t StreamingRingCells(int64_t max_k, int64_t d_max) {
  const int64_t sim_k = max_k + std::max<int64_t>(6, d_max + 2);
  const uint64_t ring_need = static_cast<uint64_t>(
      std::max<int64_t>(128, 16 * (d_max + 2)) * (sim_k + 100));
  uint64_t ring_bits = 22;
  while ((1ULL << ring_bits) < ring_need) ring_bits++;
  return 1ULL << ring_bits;
}

std::vector<int64_t> WallBudgetWindowEdges(int64_t max_k) {
  std::vector<int64_t> edges;
  if (max_k < 10) return edges;
  edges.push_back(10);
  if (max_k == 10) return edges;
  // floor(1000 * 2.5^j) = floor(1000 * 5^j / 2^j), exactly in integers
  // (1000 * 5^j stays below 2^63 for j <= 20, i.e. edges up to 9.5 * 10^10).
  int64_t num = 1000;  // 1000 * 5^j
  int64_t den = 1;     // 2^j
  for (int j = 0; j <= 20 && num / den < max_k; ++j) {
    edges.push_back(num / den);
    num *= 5;
    den *= 2;
  }
  edges.push_back(max_k);
  return edges;
}

namespace {

inline int64_t FastShellOfIndex(int64_t n) {
  if (n <= 0) return 0;
  int64_t k = static_cast<int64_t>(
      std::ceil((std::sqrt(static_cast<double>(n + 1)) - 1.0) * 0.5));
  while (k > 0 && (2 * k - 1) * (2 * k - 1) > n) --k;
  while ((2 * k + 1) * (2 * k + 1) <= n) ++k;
  return k;
}

struct CyclicRun {
  int64_t start = 0;  // index in [0, 8k)
  int64_t len = 0;
  uint8_t color = 1;  // 1=Black, 2=Red
};

std::vector<CyclicRun> ExtractGrayFilledCyclicRuns(
    int64_t k, const std::vector<uint8_t>& shell_colors,
    std::vector<uint8_t>* out_filled = nullptr) {
  const int64_t len = 8 * k;
  std::vector<uint8_t> local_filled;
  std::vector<uint8_t>& filled =
      (out_filled != nullptr) ? *out_filled : local_filled;
  filled.assign(len, 0);
  uint8_t last_c = 1;
  for (int64_t i = 0; i < len; i++) {
    if (shell_colors[i] != 0) {
      last_c = shell_colors[i];
      break;
    }
  }
  for (int64_t i = 0; i < 2 * len; i++) {
    uint8_t c = shell_colors[i % len];
    if (c != 0) last_c = c;
    filled[i % len] = last_c;
  }

  std::vector<CyclicRun> runs;
  int64_t start = 0;
  while (start < len && filled[start] == filled[(start - 1 + len) % len]) {
    start++;
  }
  if (start == len) {
    runs.push_back({0, len, filled[0]});
  } else {
    int64_t cur_len = 0;
    int64_t cur_start = start % len;
    uint8_t cur_c = filled[start];
    for (int64_t step = 0; step < len; step++) {
      int64_t idx = (start + step) % len;
      uint8_t c = filled[idx];
      if (c == cur_c) {
        cur_len++;
      } else {
        runs.push_back({cur_start, cur_len, cur_c});
        cur_c = c;
        cur_start = idx;
        cur_len = 1;
      }
    }
    runs.push_back({cur_start, cur_len, cur_c});
  }
  return runs;
}

}  // namespace

ShellBandStats ComputeShellBandStats(int64_t k,
                                     const std::vector<uint8_t>& shell_colors) {
  ShellBandStats st{};
  st.k = k;
  int64_t len = 8 * k;
  for (int64_t i = 0; i < len; i++) {
    uint8_t c = shell_colors[i];
    if (c == 1) {
      st.black_cnt++;
    } else if (c == 2) {
      st.red_cnt++;
    } else {
      st.gray_cnt++;
    }
    if (c != shell_colors[(i + 1) % len]) {
      st.raw_transitions++;
    }
  }

  std::vector<CyclicRun> runs = ExtractGrayFilledCyclicRuns(k, shell_colors);

  st.total_runs_no_gray = static_cast<int>(runs.size());
  double dk = static_cast<double>(k);
  for (const CyclicRun& cr : runs) {
    int64_t r = cr.len;
    double dr = static_cast<double>(r);
    if (dr >= dk / 8.0) st.arms_ge_k_8++;
    if (dr >= dk / 20.0) st.arms_ge_k_20++;
    if (dr >= dk / 50.0) st.arms_ge_k_50++;
    if (dr >= dk / 100.0) st.arms_ge_k_100++;
    if (dr >= dk / 200.0) st.arms_ge_k_200++;
    if (dr >= dk / 500.0) st.arms_ge_k_500++;
    if (dr >= dk / 1000.0) st.arms_ge_k_1000++;
    if (dr >= dk / 2000.0) st.arms_ge_k_2000++;
    if (dr >= dk / 5000.0) st.arms_ge_k_5000++;
    if (r >= 2) st.arms_ge_2++;
    if (r >= 5) st.arms_ge_5++;
    if (r >= 10) st.arms_ge_10++;
    if (r >= 20) st.arms_ge_20++;
    if (r >= 50) st.arms_ge_50++;
  }
  return st;
}

namespace {

struct GeneralSegmentTracker {
  int64_t idx = 0;
  int64_t k = 1;
  int side = 0;
  int64_t side_start = 1;
  int64_t side_end = 2;
  int64_t safe_start = 100;
  int64_t safe_end = 0;
  int64_t corner_margin = 1;
  int64_t min_fast_k = 10;
  std::vector<int64_t> shifts;
  std::vector<int64_t> back_shifts;
  int64_t min_back_reach = INT64_MAX;

  void init(const std::vector<Offset>& offsets) {
    int d = 0;
    for (const auto& off : offsets) {
      d = std::max(d, std::max(std::abs(off.fwd), std::abs(off.right)));
    }
    corner_margin = 2 * static_cast<int64_t>(d) + 1;
    min_fast_k = std::max<int64_t>(10, 2 * static_cast<int64_t>(d) + 2);
    shifts.reserve(offsets.size());
    back_shifts.reserve(offsets.size());
    idx = 0;
    k = 1;
    side = 0;
    update_side(offsets);
  }

  inline void update_side(const std::vector<Offset>& offsets) {
    int64_t base = (2 * k - 1) * (2 * k - 1);
    side_start = base + side * (2 * k);
    side_end = side_start + 2 * k - 1;
    if (k >= min_fast_k) {
      safe_start = side_start + corner_margin;
      safe_end = side_end - corner_margin;
    } else {
      safe_start = side_end + 1;
      safe_end = side_start - 1;
    }
    shifts.clear();
    back_shifts.clear();
    min_back_reach = INT64_MAX;
    for (const auto& off : offsets) {
      int64_t delta = SideIndexShift(off.fwd, off.right, k, side);
      if (delta > 0) {
        shifts.push_back(delta);
      } else {
        back_shifts.push_back(delta);
        min_back_reach = std::min(min_back_reach, -delta);
      }
    }
    std::sort(shifts.begin(), shifts.end());
    std::sort(back_shifts.begin(), back_shifts.end());
  }

  inline bool backward_attacks_settled(int64_t n, int64_t opp_idx) const {
    return n - opp_idx < min_back_reach;
  }

  inline void advance_side_to(int64_t target_idx,
                              const std::vector<Offset>& offsets) {
    while (target_idx > side_end) {
      side++;
      if (side == 4) {
        side = 0;
        k++;
      }
      update_side(offsets);
    }
  }
};

struct BitRing {
  uint64_t num_words;
  uint64_t word_mask;
  std::vector<uint64_t> forbid_b;
  std::vector<uint64_t> forbid_r;
  std::vector<uint64_t> occ_b;
  std::vector<uint64_t> occ_r;

  void init(uint64_t ring_cells) {
    num_words = ring_cells >> 6;
    word_mask = num_words - 1;
    forbid_b.assign(num_words + 64, 0ULL);
    forbid_r.assign(num_words + 64, 0ULL);
    occ_b.assign(num_words + 64, 0ULL);
    occ_r.assign(num_words + 64, 0ULL);
  }

  static inline void set_bit(uint64_t* __restrict__ arr, int64_t idx,
                             uint64_t wmask) {
    uint64_t u = static_cast<uint64_t>(idx);
    arr[(u >> 6) & wmask] |= (1ULL << (u & 63));
  }

  static inline void set_range(uint64_t* __restrict__ arr, int64_t start_idx,
                               int64_t len, uint64_t wmask) {
    if (len <= 0) return;
    uint64_t u = static_cast<uint64_t>(start_idx);
    uint64_t w = (u >> 6) & wmask;
    int bit = static_cast<int>(u & 63);
    if (bit + len <= 64) {
      uint64_t mask = (len == 64) ? ~0ULL : (((1ULL << len) - 1ULL) << bit);
      arr[w] |= mask;
      return;
    }
    if (bit != 0) {
      arr[w] |= (~0ULL << bit);
      int64_t adv = 64 - bit;
      len -= adv;
      w = (w + 1) & wmask;
    }
    int64_t full_words = len >> 6;
    if (w + full_words <= wmask + 1) {
      std::memset(arr + w, 0xFF, full_words * sizeof(uint64_t));
      w = (w + full_words) & wmask;
    } else {
      int64_t first = (wmask + 1) - w;
      std::memset(arr + w, 0xFF, first * sizeof(uint64_t));
      std::memset(arr, 0xFF, (full_words - first) * sizeof(uint64_t));
      w = full_words - first;
    }
    int rem = static_cast<int>(len & 63);
    if (rem > 0) {
      arr[w] |= ((1ULL << rem) - 1ULL);
    }
  }

  static inline int64_t skip_ones(const uint64_t* __restrict__ forbid,
                                  int64_t idx, int64_t lim, uint64_t wmask) {
    if (idx > lim) return idx;
    uint64_t u = static_cast<uint64_t>(idx);
    uint64_t w = (u >> 6) & wmask;
    int bit = static_cast<int>(u & 63);
    uint64_t avail = (~forbid[w]) >> bit;
    if (avail != 0) {
      return idx + __builtin_ctzll(avail);
    }
    idx = (idx & ~static_cast<int64_t>(63)) + 64;
    while (idx <= lim) {
      w = (w + 1) & wmask;
      uint64_t fw = forbid[w];
      if (fw != ~0ULL) {
        return idx + __builtin_ctzll(~fw);
      }
      idx += 64;
    }
    return idx;
  }

  static inline int64_t count_zeros(const uint64_t* __restrict__ forbid,
                                    int64_t idx, int64_t max_len,
                                    uint64_t wmask) {
    int64_t cur = idx;
    int64_t lim = idx + max_len;
    uint64_t u = static_cast<uint64_t>(cur);
    uint64_t w = (u >> 6) & wmask;
    int bit = static_cast<int>(u & 63);
    uint64_t f = forbid[w] >> bit;
    if (f != 0) {
      int z = __builtin_ctzll(f);
      return std::min(static_cast<int64_t>(z), max_len);
    }
    cur = (cur & ~static_cast<int64_t>(63)) + 64;
    while (cur < lim) {
      w = (w + 1) & wmask;
      uint64_t fw = forbid[w];
      if (fw != 0) {
        cur += __builtin_ctzll(fw);
        return std::min(cur - idx, max_len);
      }
      cur += 64;
    }
    return max_len;
  }

  inline uint8_t get_color(int64_t idx) const {
    uint64_t u = static_cast<uint64_t>(idx);
    uint64_t w = (u >> 6) & word_mask;
    uint64_t bit = 1ULL << (u & 63);
    if (occ_b[w] & bit) return 1;
    if (occ_r[w] & bit) return 2;
    return 0;
  }

  void fast_shell_counts(int64_t start_idx, int64_t len, int64_t& b_cnt,
                         int64_t& r_cnt, int64_t& g_cnt,
                         int64_t& tan_walls) const {
    b_cnt = 0;
    r_cnt = 0;
    tan_walls = 0;
    int64_t cur = start_idx;
    int64_t end_idx = start_idx + len;
    while (cur < end_idx) {
      uint64_t u = static_cast<uint64_t>(cur);
      uint64_t w = (u >> 6) & word_mask;
      int bit = static_cast<int>(u & 63);
      int rem = static_cast<int>(
          std::min(static_cast<int64_t>(64 - bit), end_idx - cur));
      uint64_t mask = (rem == 64) ? ~0ULL : (((1ULL << rem) - 1ULL) << bit);
      uint64_t bw = occ_b[w] & mask;
      uint64_t rw = occ_r[w] & mask;
      b_cnt += __builtin_popcountll(bw);
      r_cnt += __builtin_popcountll(rw);

      uint64_t w_next = (w + 1) & word_mask;
      uint64_t bw_shift = (occ_b[w] >> 1) | (occ_b[w_next] << 63);
      uint64_t rw_shift = (occ_r[w] >> 1) | (occ_r[w_next] << 63);
      uint64_t diff = ((occ_b[w] ^ bw_shift) | (occ_r[w] ^ rw_shift)) & mask;
      tan_walls += __builtin_popcountll(diff);

      cur += rem;
    }
    g_cnt = len - b_cnt - r_cnt;
  }

  int64_t count_radial_walls_against_prev(int64_t k, int64_t start_k,
                                          int64_t start_prev) const {
    if (k <= 1) return 0;
    int64_t rad_walls = 0;
    int64_t side_len = 2 * k - 2;
    for (int s = 0; s < 4; s++) {
      int64_t idx_cur = start_k + s * (2 * k) + 1;
      int64_t idx_prv = start_prev + s * (2 * k - 2);
      int64_t rem = side_len;
      while (rem > 0) {
        int step = static_cast<int>(std::min(rem, static_cast<int64_t>(64)));
        uint64_t u_c = static_cast<uint64_t>(idx_cur);
        uint64_t w_c = (u_c >> 6) & word_mask;
        int b_c = static_cast<int>(u_c & 63);
        uint64_t bw_c = (b_c == 0)
                            ? occ_b[w_c]
                            : ((occ_b[w_c] >> b_c) |
                               (occ_b[(w_c + 1) & word_mask] << (64 - b_c)));
        uint64_t rw_c = (b_c == 0)
                            ? occ_r[w_c]
                            : ((occ_r[w_c] >> b_c) |
                               (occ_r[(w_c + 1) & word_mask] << (64 - b_c)));

        uint64_t u_p = static_cast<uint64_t>(idx_prv);
        uint64_t w_p = (u_p >> 6) & word_mask;
        int b_p = static_cast<int>(u_p & 63);
        uint64_t bw_p = (b_p == 0)
                            ? occ_b[w_p]
                            : ((occ_b[w_p] >> b_p) |
                               (occ_b[(w_p + 1) & word_mask] << (64 - b_p)));
        uint64_t rw_p = (b_p == 0)
                            ? occ_r[w_p]
                            : ((occ_r[w_p] >> b_p) |
                               (occ_r[(w_p + 1) & word_mask] << (64 - b_p)));

        uint64_t mask = (step == 64) ? ~0ULL : ((1ULL << step) - 1ULL);
        uint64_t diff = ((bw_c ^ bw_p) | (rw_c ^ rw_p)) & mask;
        rad_walls += __builtin_popcountll(diff);

        idx_cur += step;
        idx_prv += step;
        rem -= step;
      }
    }
    return rad_walls;
  }

  int64_t count_2d_domain_wall_cells(int64_t k, int64_t start_k,
                                     int64_t start_prev) const {
    if (k <= 1) return 0;
    int64_t wall_cells = 0;
    int64_t side_len = 2 * k - 2;
    for (int s = 0; s < 4; s++) {
      int64_t idx_cur = start_k + s * (2 * k) + 1;
      int64_t idx_prv = start_prev + s * (2 * k - 2);
      int64_t rem = side_len;
      while (rem > 0) {
        int step = static_cast<int>(std::min(rem, static_cast<int64_t>(64)));
        uint64_t u_c = static_cast<uint64_t>(idx_cur);
        uint64_t w_c = (u_c >> 6) & word_mask;
        int b_c = static_cast<int>(u_c & 63);
        uint64_t bw_c = (b_c == 0)
                            ? occ_b[w_c]
                            : ((occ_b[w_c] >> b_c) |
                               (occ_b[(w_c + 1) & word_mask] << (64 - b_c)));
        uint64_t rw_c = (b_c == 0)
                            ? occ_r[w_c]
                            : ((occ_r[w_c] >> b_c) |
                               (occ_r[(w_c + 1) & word_mask] << (64 - b_c)));

        uint64_t u_cn = static_cast<uint64_t>(idx_cur + 1);
        uint64_t w_cn = (u_cn >> 6) & word_mask;
        int b_cn = static_cast<int>(u_cn & 63);
        uint64_t bw_cn = (b_cn == 0)
                             ? occ_b[w_cn]
                             : ((occ_b[w_cn] >> b_cn) |
                                (occ_b[(w_cn + 1) & word_mask] << (64 - b_cn)));
        uint64_t rw_cn = (b_cn == 0)
                             ? occ_r[w_cn]
                             : ((occ_r[w_cn] >> b_cn) |
                                (occ_r[(w_cn + 1) & word_mask] << (64 - b_cn)));

        uint64_t u_p = static_cast<uint64_t>(idx_prv);
        uint64_t w_p = (u_p >> 6) & word_mask;
        int b_p = static_cast<int>(u_p & 63);
        uint64_t bw_p = (b_p == 0)
                            ? occ_b[w_p]
                            : ((occ_b[w_p] >> b_p) |
                               (occ_b[(w_p + 1) & word_mask] << (64 - b_p)));
        uint64_t rw_p = (b_p == 0)
                            ? occ_r[w_p]
                            : ((occ_r[w_p] >> b_p) |
                               (occ_r[(w_p + 1) & word_mask] << (64 - b_p)));

        uint64_t mask = (step == 64) ? ~0ULL : ((1ULL << step) - 1ULL);
        uint64_t tan_diff = (bw_c ^ bw_cn) | (rw_c ^ rw_cn);
        uint64_t rad_diff = (bw_c ^ bw_p) | (rw_c ^ rw_p);
        uint64_t any_diff = (tan_diff | rad_diff) & mask;
        wall_cells += __builtin_popcountll(any_diff);

        idx_cur += step;
        idx_prv += step;
        rem -= step;
      }
    }
    return wall_cells;
  }

  inline void clear_words(int64_t& cleared_word_idx,
                          int64_t safe_clear_cell_idx) {
    int64_t target_word = safe_clear_cell_idx >> 6;
    int64_t cnt = target_word - cleared_word_idx;
    if (cnt <= 0) return;
    uint64_t w = static_cast<uint64_t>(cleared_word_idx) & word_mask;
    if (w + cnt <= num_words) {
      std::memset(forbid_b.data() + w, 0, cnt * sizeof(uint64_t));
      std::memset(forbid_r.data() + w, 0, cnt * sizeof(uint64_t));
      std::memset(occ_b.data() + w, 0, cnt * sizeof(uint64_t));
      std::memset(occ_r.data() + w, 0, cnt * sizeof(uint64_t));
    } else {
      int64_t first = num_words - w;
      int64_t second = cnt - first;
      std::memset(forbid_b.data() + w, 0, first * sizeof(uint64_t));
      std::memset(forbid_r.data() + w, 0, first * sizeof(uint64_t));
      std::memset(occ_b.data() + w, 0, first * sizeof(uint64_t));
      std::memset(occ_r.data() + w, 0, first * sizeof(uint64_t));
      std::memset(forbid_b.data(), 0, second * sizeof(uint64_t));
      std::memset(forbid_r.data(), 0, second * sizeof(uint64_t));
      std::memset(occ_b.data(), 0, second * sizeof(uint64_t));
      std::memset(occ_r.data(), 0, second * sizeof(uint64_t));
    }
    cleared_word_idx = target_word;
  }
};

struct SideWall {
  int64_t tau = 0;           // tangential coordinate in (-k, k]
  int orient = 1;            // +1 for B->R, -1 for R->B
  int non_gray_run_len = 0;  // non-gray cells on this side since previous wall
};

struct RawDeathEvent {
  int64_t k = 0;
  int e = 0;
  int64_t tau = 0;
  int orient = 1;
  int64_t gl = 0;
  int64_t gr = 0;
  int dl = 0;
  int dr = 0;
  int ep = 0;
  int slip_k = 0;
  int ngrl = 0;
};

struct RawBirthEvent {
  int64_t k = 0;
  int e = 0;
  int64_t tau = 0;
  int orient = 1;
  int64_t gl = 0;
  int64_t gr = 0;
  int bl = 0;
  int br = 0;
  int ep = 0;
  int slip_k = 0;
  int ngrl = 0;
};

struct ShellBudgetRecord {
  int64_t k = 0;
  int ep = 0;
  int slip_k = 0;
  int n_cur = 0;
  int i_cur = 0;
  int raw_births = 0;
  int raw_deaths = 0;
  int ins = 0;
  int outs = 0;
  int raw_corner_net = 0;
};

// Formats like std::snprintf into a std::string of the exact length.
template <typename... Args>
std::string FormatString(const char* fmt, Args... args) {
  const int n = std::snprintf(nullptr, 0, fmt, args...);
  if (n <= 0) return std::string();
  std::vector<char> buf(static_cast<size_t>(n) + 1);
  std::snprintf(buf.data(), buf.size(), fmt, args...);
  return std::string(buf.data(), static_cast<size_t>(n));
}

// One row of the wall-count table (Table 8). dN/dSig is n/a without episodes,
// and the share of the net entries (entries - exits) on episode shells (Net
// entries in ep.) is n/a on windows shorter than a factor 1.25 in k or when
// fewer than 10 walls enter net.
std::string FormatBudgetRow(const WallBudgetWindow& w) {
  const std::string label =
      FormatString("(%lld, %lld]%s", static_cast<long long>(w.k_lo),
                   static_cast<long long>(w.k_hi), w.partial ? "*" : "");
  const std::string ratio =
      (w.d_sigma > 0)
          ? FormatString("%7.2f", static_cast<double>(w.d_n) / w.d_sigma)
          : std::string("    n/a");
  const int net_ep = w.entries_ep - w.exits_ep;
  const int net_all = net_ep + (w.entries_q - w.exits_q);
  const std::string emit =
      (4 * w.k_hi >= 5 * w.k_lo && std::abs(net_all) >= 10)
          ? FormatString("%6.1f%%", 100.0 * net_ep / net_all)
          : std::string("    n/a");
  const double dnq_over_n = (w.mean_n > 0.0) ? w.d_n_q / w.mean_n : 0.0;
  return FormatString(
      "   %-22s | %5d | %4d | %3d | %4d | %7s | %9s | %10s | %10s | %3d | %s "
      "| %8.3f | %10s | %9s | %s\n",
      label.c_str(), w.n_end, w.d_n, w.sigma_end, w.d_sigma,
      FormatString("%d/%d", w.births_ep, w.births_q).c_str(),
      FormatString("%d/%d", w.deaths_ep, w.deaths_q).c_str(),
      FormatString("%d/%d", w.corner_ep, w.corner_q).c_str(),
      FormatString("%d/%d", w.d_n_ep, w.d_n_q).c_str(), w.check, ratio.c_str(),
      dnq_over_n, FormatString("%d/%d", w.exits_ep, w.exits_q).c_str(),
      FormatString("%d/%d", w.entries_ep, w.entries_q).c_str(), emit.c_str());
}

bool HasBackwardMovingWalls(const std::vector<Offset>& offsets) {
  int r1_sum_fwd = 0;
  int r1_cnt = 0;
  int out_sum_fwd = 0;
  int out_cnt = 0;
  for (const Offset& o : offsets) {
    if (o.right == 1) {
      r1_sum_fwd += o.fwd;
      ++r1_cnt;
    }
    if (o.right >= 1) {
      out_sum_fwd += o.fwd;
      ++out_cnt;
    }
  }
  if (r1_cnt > 0 && r1_sum_fwd != 0) return r1_sum_fwd < 0;
  return out_cnt > 0 && out_sum_fwd < 0;
}

// ---------------------------------------------------------------------------
// Checkpoint files: a magic string, a format version, the sizes of the
// serialized structs, the run configuration (compared on resume), the state,
// and a trailing FNV-1a checksum of everything before it. Struct records are
// written as raw bytes, so a checkpoint is only valid for a binary built from
// the same sources (the struct sizes guard against accidental mismatches).
// ---------------------------------------------------------------------------

constexpr char kCheckpointMagic[8] = {'R', 'B', 'S', 'C', 'K', 'P', 'T', '1'};
constexpr uint64_t kCheckpointVersion = 1;

// FNV-1a style hash over 8-byte words (then the remaining bytes) of a block.
uint64_t CheckpointHash(uint64_t h, const void* p, size_t n) {
  const unsigned char* b = static_cast<const unsigned char*>(p);
  size_t i = 0;
  for (; i + 8 <= n; i += 8) {
    uint64_t word;
    std::memcpy(&word, b + i, 8);
    h = (h ^ word) * 1099511628211ULL;
  }
  for (; i < n; ++i) h = (h ^ b[i]) * 1099511628211ULL;
  return h;
}

class CheckpointWriter {
 public:
  explicit CheckpointWriter(std::FILE* f) : f_(f) {}
  void Raw(const void* p, size_t n) {
    if (!ok_ || n == 0) return;
    hash_ = CheckpointHash(hash_, p, n);
    if (std::fwrite(p, 1, n, f_) != n) ok_ = false;
  }
  template <typename T>
  void Pod(const T& v) {
    static_assert(std::is_trivially_copyable<T>::value, "POD only");
    Raw(&v, sizeof(T));
  }
  template <typename T>
  void Vec(const std::vector<T>& v) {
    static_assert(std::is_trivially_copyable<T>::value, "POD only");
    Pod<uint64_t>(v.size());
    Raw(v.data(), v.size() * sizeof(T));
  }
  // Words of a bit ring, with runs of zero words compressed.
  void Words(const std::vector<uint64_t>& v) {
    Pod<uint64_t>(v.size());
    size_t i = 0;
    while (i < v.size()) {
      size_t z = i;
      while (z < v.size() && v[z] == 0) ++z;
      size_t lit = z;
      while (lit < v.size() && v[lit] != 0) ++lit;
      Pod<uint64_t>(z - i);
      Pod<uint64_t>(lit - z);
      Raw(v.data() + z, (lit - z) * sizeof(uint64_t));
      i = lit;
    }
  }
  void Finish() {
    const uint64_t h = hash_;
    if (ok_ && std::fwrite(&h, 1, sizeof(h), f_) != sizeof(h)) ok_ = false;
  }
  bool ok() const { return ok_; }

 private:
  std::FILE* f_;
  bool ok_ = true;
  uint64_t hash_ = 1469598103934665603ULL;
};

class CheckpointReader {
 public:
  explicit CheckpointReader(std::FILE* f) : f_(f) {}
  void Raw(void* p, size_t n) {
    if (!ok_ || n == 0) return;
    if (std::fread(p, 1, n, f_) != n) {
      ok_ = false;
      return;
    }
    hash_ = CheckpointHash(hash_, p, n);
  }
  template <typename T>
  void Pod(T& v) {
    static_assert(std::is_trivially_copyable<T>::value, "POD only");
    Raw(&v, sizeof(T));
  }
  template <typename T>
  void Vec(std::vector<T>& v) {
    static_assert(std::is_trivially_copyable<T>::value, "POD only");
    uint64_t n = 0;
    Pod(n);
    if (!ok_ || n > (uint64_t{1} << 40) / sizeof(T)) {
      ok_ = false;
      return;
    }
    v.resize(n);
    Raw(v.data(), n * sizeof(T));
  }
  // Reads into an existing vector of the same size (keeps its storage).
  void Words(std::vector<uint64_t>& v) {
    uint64_t n = 0;
    Pod(n);
    if (!ok_ || n != v.size()) {
      ok_ = false;
      return;
    }
    size_t i = 0;
    while (ok_ && i < v.size()) {
      uint64_t z = 0, lit = 0;
      Pod(z);
      Pod(lit);
      if (!ok_ || z > v.size() - i || lit > v.size() - i - z) {
        ok_ = false;
        return;
      }
      std::fill(v.begin() + i, v.begin() + i + z, 0ULL);
      Raw(v.data() + i + z, lit * sizeof(uint64_t));
      i += z + lit;
    }
  }
  // True if the stored checksum matches and the file ends right after it.
  bool FinishAndVerify() {
    if (!ok_) return false;
    const uint64_t expect = hash_;
    uint64_t stored = 0;
    if (std::fread(&stored, 1, sizeof(stored), f_) != sizeof(stored)) {
      return false;
    }
    unsigned char extra;
    if (std::fread(&extra, 1, 1, f_) != 0) return false;
    return stored == expect;
  }
  bool ok() const { return ok_; }
  void Fail() { ok_ = false; }

 private:
  std::FILE* f_;
  bool ok_ = true;
  uint64_t hash_ = 1469598103934665603ULL;
};

// Writes `body` to `path` atomically: `path`.tmp is written and synced, an
// existing `path` is renamed to `path`.prev, and `path`.tmp is renamed to
// `path`. Returns false (and leaves the previous checkpoint in place) on
// failure.
template <typename BodyFn>
bool WriteCheckpointFile(const std::string& path, BodyFn body) {
  const std::string tmp = path + ".tmp";
  std::FILE* f = std::fopen(tmp.c_str(), "wb");
  if (f == nullptr) return false;
  std::vector<char> buf(1 << 22);
  std::setvbuf(f, buf.data(), _IOFBF, buf.size());
  CheckpointWriter w(f);
  body(w);
  w.Finish();
  bool ok = w.ok() && std::fflush(f) == 0 && ::fsync(::fileno(f)) == 0;
  ok = (std::fclose(f) == 0) && ok;
  if (!ok) {
    std::remove(tmp.c_str());
    return false;
  }
  std::FILE* existing = std::fopen(path.c_str(), "rb");
  if (existing != nullptr) {
    std::fclose(existing);
    const std::string prev = path + ".prev";
    if (std::rename(path.c_str(), prev.c_str()) != 0) return false;
  }
  return std::rename(tmp.c_str(), path.c_str()) == 0;
}

}  // namespace

std::vector<int64_t> DefaultSampleShells(int64_t max_k) {
  std::vector<int64_t> shells;
  if (max_k < 1) return shells;
  const std::vector<int64_t> milestones = {
      50, 75, 100, 150, 200, 300, 400, 500, 600, 800, 1000, 1200, 1500, 1600,
      2000, 2500, 3000, 4000, 5000, 6000, 8000, 10000, 12000, 15000, 16000,
      20000, 25000, 30000, 40000, 50000, 60000, 80000, 100000, 125000, 150000,
      200000, 250000, 300000, 350000, 400000, 450000, 500000, 600000, 700000,
      800000, 900000, 1000000,
      // Shells beyond 10^6 (the 10^5..10^6 milestones times 10); they only
      // affect runs with max_k > 10^6.
      1250000, 1500000, 2000000, 2500000, 3000000, 3500000, 4000000, 4500000,
      5000000, 6000000, 7000000, 8000000, 9000000, 10000000};
  for (int64_t m : milestones) {
    if (m <= max_k) shells.push_back(m);
  }
  for (double rk = 50.0; rk <= max_k; rk *= 1.04) {
    int64_t ik = static_cast<int64_t>(std::llround(rk));
    if (ik >= 1 && ik <= max_k) shells.push_back(ik);
  }
  shells.push_back(max_k);
  std::sort(shells.begin(), shells.end());
  shells.erase(std::unique(shells.begin(), shells.end()), shells.end());
  return shells;
}

AnalysisResult RunStreamingBandAnalysis(
    int64_t max_k, const std::vector<Offset>& base_offsets, int origin_seed,
    const std::vector<int64_t>& explicit_sample_shells, CropWindow crop_request,
    TrackingOptions tracking_opts, const CheckpointOptions& checkpoint) {
  // 0=Right, 1=Up, 2=Left, 3=Down, 4=Null seed, 5=Symmetrized seed.
  if (origin_seed < 0 || origin_seed > 5) {
    throw std::invalid_argument(
        "origin_seed must be 0 (Right), 1 (Up), 2 (Left), 3 (Down), 4 "
        "(null seed), or 5 (symmetrized seed), got " +
        std::to_string(origin_seed));
  }
  const bool need_slips =
      tracking_opts.track_slips || tracking_opts.track_walls;
  const bool need_walls = tracking_opts.track_walls;
  const bool need_p4 = tracking_opts.analyze_p4_arcs;

  AnalysisResult res{};
  res.max_k = max_k;
  res.crop = crop_request;
  if (res.crop.enabled()) {
    res.crop.pixels.assign(res.crop.width() * res.crop.height(), 0);
  }
  if (need_slips) {
    res.slip_shells.resize(max_k + 1);
    for (int64_t k = 1; k <= max_k; ++k) res.slip_shells[k].k = k;
  }

  int num_offsets = static_cast<int>(base_offsets.size());
  int64_t d_max = 0;
  std::vector<Vec2> rot[5];
  for (int d = 0; d < 4; d++) {
    rot[d].resize(num_offsets);
    for (int i = 0; i < num_offsets; i++) {
      rot[d][i] = RotateOffset(base_offsets[i].fwd, base_offsets[i].right, d);
      d_max =
          std::max<int64_t>(d_max, std::max(std::abs(base_offsets[i].fwd),
                                            std::abs(base_offsets[i].right)));
    }
  }

  int64_t sim_k = max_k + std::max<int64_t>(6, d_max + 2);
  int64_t visible_n = (2 * max_k + 1) * (2 * max_k + 1);
  int64_t sim_n = (2 * sim_k + 1) * (2 * sim_k + 1);

  const uint64_t ring_cells = StreamingRingCells(max_k, d_max);

  BitRing bring;
  bring.init(ring_cells);
  const uint64_t wmask = bring.word_mask;
  uint64_t* __restrict__ fb = bring.forbid_b.data();
  uint64_t* __restrict__ fr = bring.forbid_r.data();
  uint64_t* __restrict__ ob = bring.occ_b.data();
  uint64_t* __restrict__ or_ = bring.occ_r.data();

  GeneralSegmentTracker sb, sr;
  sb.init(base_offsets);
  sr.init(base_offsets);
  // With entry_heading_up the shell-entry cells (p = 0) take heading Up; they
  // never use the fast path, since corner_margin >= 1 excludes p = 0.

  if (!tracking_opts.custom_annuli.empty()) {
    for (const auto& [r_lo, r_hi] : tracking_opts.custom_annuli) {
      if (r_lo < max_k) {
        AnnulusBandStats a{};
        a.r_min = r_lo;
        a.r_max = std::min(r_hi, max_k + 1);
        res.dyadic_annuli.push_back(a);
      }
    }
  } else {
    for (int64_t r = 25; r < max_k; r *= 2) {
      AnnulusBandStats a{};
      a.r_min = r;
      a.r_max = std::min(r * 2, max_k + 1);
      res.dyadic_annuli.push_back(a);
    }
  }

  const std::vector<int64_t> shells_to_sample = explicit_sample_shells.empty()
                                                    ? DefaultSampleShells(max_k)
                                                    : explicit_sample_shells;
  std::vector<bool> sample_shell(max_k + 1, false);
  for (int64_t s : shells_to_sample) {
    if (s >= 1 && s <= max_k) sample_shell[s] = true;
  }

  int64_t cleared_word_idx = 0;
  int64_t next_shell_k = 1;
  int64_t next_shell_start = 1;
  int64_t next_shell_end = 9;
  int64_t prev_shell_start = 0;
  std::vector<uint8_t> cur_shell_buf;
  std::vector<uint8_t> filled_buf;

  // State of the wall tracker (§6.4) and of the P4 two-arc tracker (§S9):
  std::vector<SideWall> prev_side_walls[4];
  int prev_corner_passages[4][8] = {{0}};  // ring of last 8 shells per corner
  const bool backward_walls = HasBackwardMovingWalls(base_offsets);
  int prev_budget_total_runs = 0;
  int prev_budget_interior_walls = 0;
  std::vector<RawDeathEvent> raw_deaths;
  std::vector<RawBirthEvent> raw_births;
  std::vector<ShellBudgetRecord> shell_budget_records;
  double sum_speed_non_slip = 0.0;
  double sum_speed_slip = 0.0;
  double sum_speed_2001_5500 = 0.0;
  int64_t cnt_speed_2001_5500 = 0;
  double sum_speed_slip_2001_5500 = 0.0;  // slip shells only (§5.4)
  int64_t cnt_speed_slip_2001_5500 = 0;
  int64_t cum_gray_cells = 0;
  double prev_p4_theta_b = 0.0;
  double prev_p4_theta_r = 0.0;
  bool have_prev_p4 = false;
  double p4_speed_sum_1600_8000 = 0.0;
  int p4_speed_cnt_1600_8000 = 0;

  auto t0 = std::chrono::steady_clock::now();

  if (res.crop.enabled() && 0 >= res.crop.x_min && 0 <= res.crop.x_max &&
      0 >= res.crop.y_min && 0 <= res.crop.y_max) {
    int64_t row = res.crop.y_max - 0;
    int64_t col = 0 - res.crop.x_min;
    res.crop.pixels[row * res.crop.width() + col] =
        1;  // Origin is always Black
  }

  int64_t last_b_placed = -1;
  int64_t last_r_placed = -1;
  int64_t last_b_shell = 0;
  int64_t last_r_shell = 0;

  auto note_move_sep = [&](int64_t b_pos, int64_t r_pos, int64_t b_k,
                           int64_t r_k) {
    if (!need_slips || b_pos < 0 || r_pos < 0) return;
    int64_t trail_pos = std::min(b_pos, r_pos);
    int64_t trail_k = (b_pos <= r_pos) ? b_k : r_k;
    int64_t trail_end = (2 * trail_k + 1) * (2 * trail_k + 1);
    int64_t k_lo = std::max<int64_t>(
        1, (trail_pos + 1 >= trail_end) ? (trail_k + 1) : trail_k);
    int64_t k_hi = std::min<int64_t>(max_k, std::max(b_k, r_k));
    int64_t sep = std::abs(b_pos - r_pos);
    for (int64_t k = k_lo; k <= k_hi; ++k) {
      if (sep > res.slip_shells[k].max_move_sep_on_shell) {
        res.slip_shells[k].max_move_sep_on_shell = sep;
      }
    }
  };

  // Round-end pointer gap |b_t - r_t| of the paper, recorded after every
  // completed round whose trailing placement lies on the visible board.
  auto note_round = [&](int64_t b_pos, int64_t r_pos, int64_t b_k,
                        int64_t r_k) {
    int64_t trail = std::min(b_pos, r_pos);
    if (trail < visible_n) {
      int64_t gap = std::abs(b_pos - r_pos);
      if (gap > res.max_pointer_gap) res.max_pointer_gap = gap;
      if (need_slips) {
        int64_t tk = (b_pos <= r_pos) ? b_k : r_k;
        if (tk >= 1 && tk <= max_k) {
          if (gap > res.slip_shells[tk].max_round_end_gap) {
            res.slip_shells[tk].max_round_end_gap = gap;
          }
        }
        int64_t trail_end = (2 * tk + 1) * (2 * tk + 1);
        int64_t k_lo =
            std::max<int64_t>(1, (trail + 1 >= trail_end) ? (tk + 1) : tk);
        int64_t k_hi = std::min<int64_t>(max_k, std::max(b_k, r_k));
        for (int64_t k = k_lo; k <= k_hi; ++k) {
          if (gap > res.slip_shells[k].max_move_sep_on_shell) {
            res.slip_shells[k].max_move_sep_on_shell = gap;
          }
        }
      }
    }
  };

  // ------------------------------------------------------------------------
  // Checkpoint / resume. `transfer_state` visits every piece of state that
  // the main loop carries from one iteration to the next, in a fixed order;
  // it is used both to write (CheckpointWriter) and to read
  // (CheckpointReader) a checkpoint, so the two can never disagree. Derived
  // quantities (offsets, ring size, annulus bounds, sampled-shell flags, the
  // per-side shift tables of the segment trackers) are recomputed from the
  // configuration, which is stored in the file and must match on resume.
  // ------------------------------------------------------------------------
  res.wall_tracker.backward_walls = backward_walls;
  std::string config_blob;
  {
    auto put = [&config_blob](const void* p, size_t n) {
      config_blob.append(static_cast<const char*>(p), n);
    };
    auto put_i64 = [&put](int64_t v) { put(&v, sizeof(v)); };
    const uint64_t sizes[] = {sizeof(Offset),
                              sizeof(SideWall),
                              sizeof(RawDeathEvent),
                              sizeof(RawBirthEvent),
                              sizeof(ShellBudgetRecord),
                              sizeof(SlipShellStats),
                              sizeof(ShellBandStats),
                              sizeof(AnnulusBandStats),
                              sizeof(WallShellSummary),
                              sizeof(P4ShellArcStats),
                              sizeof(CornerShellRecord)};
    put(sizes, sizeof(sizes));
    put_i64(max_k);
    put_i64(origin_seed);
    put_i64(static_cast<int64_t>(base_offsets.size()));
    for (const Offset& o : base_offsets) {
      put_i64(o.fwd);
      put_i64(o.right);
    }
    put_i64(tracking_opts.track_slips ? 1 : 0);
    put_i64(tracking_opts.track_walls ? 1 : 0);
    put_i64(tracking_opts.analyze_p4_arcs ? 1 : 0);
    put_i64(tracking_opts.entry_heading_up ? 1 : 0);
    put_i64(static_cast<int64_t>(tracking_opts.custom_annuli.size()));
    for (const auto& [lo, hi] : tracking_opts.custom_annuli) {
      put_i64(lo);
      put_i64(hi);
    }
    put_i64(static_cast<int64_t>(explicit_sample_shells.size()));
    for (int64_t s : explicit_sample_shells) put_i64(s);
    put_i64(crop_request.x_min);
    put_i64(crop_request.x_max);
    put_i64(crop_request.y_min);
    put_i64(crop_request.y_max);
  }
  double prior_elapsed = 0.0;   // seconds spent before the loaded checkpoint
  double ckpt_elapsed = 0.0;    // elapsed time stored in a checkpoint
  int64_t ckpt_done_shell = 0;  // last complete shell stored in a checkpoint
  auto transfer_state = [&](auto& io) {
    io.Pod(ckpt_done_shell);
    io.Pod(ckpt_elapsed);
    // Simulator.
    io.Pod(sb.idx);
    io.Pod(sb.k);
    io.Pod(sb.side);
    io.Pod(sr.idx);
    io.Pod(sr.k);
    io.Pod(sr.side);
    io.Pod(cleared_word_idx);
    io.Pod(next_shell_k);
    io.Pod(next_shell_start);
    io.Pod(next_shell_end);
    io.Pod(prev_shell_start);
    io.Pod(last_b_placed);
    io.Pod(last_r_placed);
    io.Pod(last_b_shell);
    io.Pod(last_r_shell);
    io.Words(bring.forbid_b);
    io.Words(bring.forbid_r);
    io.Words(bring.occ_b);
    io.Words(bring.occ_r);
    // Results accumulated so far.
    io.Pod(res.max_pointer_gap);
    io.Vec(res.sampled_shells);
    io.Vec(res.dyadic_annuli);
    io.Vec(res.crop.pixels);
    io.Vec(res.slip_shells);
    io.Pod(res.slip_def1_def2_mismatches);
    io.Pod(res.wall_tracker.north_disp_count_non_slip);
    io.Pod(res.wall_tracker.all_non_slip_north_steps_in_2_3);
    io.Pod(res.wall_tracker.north_disp_count_slip);
    io.Pod(res.wall_tracker.total_corner_passages);
    io.Pod(res.wall_tracker.total_corner_births);
    io.Pod(res.wall_tracker.corner_births_in_episodes);
    io.Vec(res.wall_tracker.shells);
    io.Vec(res.wall_tracker.corners);
    io.Pod(res.p4_summary.all_sampled_ge_56000_have_2_runs);
    io.Pod(res.p4_summary.all_1600_to_8000_merge_to_2_runs);
    io.Pod(res.p4_summary.slip_shells_1600_8000);
    io.Pod(res.p4_summary.gray_over_sqrt_n_min);
    io.Pod(res.p4_summary.gray_over_sqrt_n_max);
    io.Vec(res.p4_summary.shells);
    // Wall-tracker and P4-tracker state.
    for (int e = 0; e < 4; ++e) io.Vec(prev_side_walls[e]);
    io.Pod(prev_corner_passages);
    io.Pod(prev_budget_total_runs);
    io.Pod(prev_budget_interior_walls);
    io.Vec(raw_deaths);
    io.Vec(raw_births);
    io.Vec(shell_budget_records);
    io.Pod(sum_speed_non_slip);
    io.Pod(sum_speed_slip);
    io.Pod(sum_speed_2001_5500);
    io.Pod(cnt_speed_2001_5500);
    io.Pod(sum_speed_slip_2001_5500);
    io.Pod(cnt_speed_slip_2001_5500);
    io.Pod(cum_gray_cells);
    io.Pod(prev_p4_theta_b);
    io.Pod(prev_p4_theta_r);
    io.Pod(have_prev_p4);
    io.Pod(p4_speed_sum_1600_8000);
    io.Pod(p4_speed_cnt_1600_8000);
  };
  const bool ckpt_enabled = !checkpoint.path.empty();
  auto elapsed_now = [&]() {
    return prior_elapsed +
           std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
               .count();
  };
  auto save_checkpoint = [&]() {
    ckpt_done_shell = next_shell_k - 1;
    ckpt_elapsed = elapsed_now();
    const auto w0 = std::chrono::steady_clock::now();
    const bool ok =
        WriteCheckpointFile(checkpoint.path, [&](CheckpointWriter& w) {
          w.Raw(kCheckpointMagic, sizeof(kCheckpointMagic));
          w.Pod(kCheckpointVersion);
          w.Pod<uint64_t>(config_blob.size());
          w.Raw(config_blob.data(), config_blob.size());
          transfer_state(w);
        });
    const double secs =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - w0)
            .count();
    if (ok) {
      ++res.checkpoints_written;
      std::fprintf(stderr, "[checkpoint] shell %lld written to %s (%.1f s)\n",
                   static_cast<long long>(ckpt_done_shell),
                   checkpoint.path.c_str(), secs);
    } else {
      std::fprintf(stderr,
                   "[checkpoint] WARNING: could not write %s at shell %lld; "
                   "continuing without it\n",
                   checkpoint.path.c_str(),
                   static_cast<long long>(ckpt_done_shell));
    }
    return ok;
  };
  auto try_load_checkpoint = [&](const std::string& file, std::string* err) {
    std::FILE* f = std::fopen(file.c_str(), "rb");
    if (f == nullptr) {
      *err = "cannot open " + file;
      return false;
    }
    std::vector<char> buf(1 << 22);
    std::setvbuf(f, buf.data(), _IOFBF, buf.size());
    CheckpointReader r(f);
    char magic[sizeof(kCheckpointMagic)] = {};
    r.Raw(magic, sizeof(magic));
    uint64_t version = 0;
    r.Pod(version);
    uint64_t cfg_size = 0;
    r.Pod(cfg_size);
    std::string cfg;
    if (r.ok() && cfg_size == config_blob.size()) {
      cfg.resize(cfg_size);
      r.Raw(&cfg[0], cfg_size);
    } else {
      r.Fail();
    }
    if (!r.ok() || std::memcmp(magic, kCheckpointMagic, sizeof(magic)) != 0 ||
        version != kCheckpointVersion || cfg != config_blob) {
      std::fclose(f);
      *err = file + " is not a checkpoint of this configuration and build";
      return false;
    }
    transfer_state(r);
    const bool ok = r.FinishAndVerify();
    std::fclose(f);
    if (!ok) *err = file + " is truncated or corrupt (checksum mismatch)";
    return ok;
  };
  if (ckpt_enabled && checkpoint.resume) {
    std::string err1, err2;
    bool loaded = try_load_checkpoint(checkpoint.path, &err1);
    std::string used = checkpoint.path;
    if (!loaded) {
      used = checkpoint.path + ".prev";
      loaded = try_load_checkpoint(used, &err2);
    }
    if (!loaded) {
      throw std::runtime_error("cannot resume: " + err1 + "; " + err2);
    }
    sb.update_side(base_offsets);
    sr.update_side(base_offsets);
    prior_elapsed = ckpt_elapsed;
    t0 = std::chrono::steady_clock::now();
    res.resumed_from_shell = ckpt_done_shell;
    std::fprintf(stderr, "[checkpoint] resumed from %s at shell %lld\n",
                 used.c_str(), static_cast<long long>(ckpt_done_shell));
  } else if (checkpoint.resume) {
    throw std::runtime_error("cannot resume without a checkpoint path");
  }
  int64_t last_ckpt_shell = next_shell_k - 1;
  auto last_ckpt_time = std::chrono::steady_clock::now();
  auto last_progress_time = last_ckpt_time;
  const int64_t progress_start_shell = next_shell_k - 1;
  const auto progress_t0 = last_ckpt_time;

  // Called after the shells below next_shell_k have been completed. Returns
  // true if the run must stop (CheckpointOptions::stop_after_shell).
  auto after_shells_completed = [&]() {
    const int64_t done = next_shell_k - 1;
    const bool stop =
        checkpoint.stop_after_shell > 0 && done >= checkpoint.stop_after_shell;
    if (!ckpt_enabled && checkpoint.progress_every_seconds <= 0.0) {
      return stop;
    }
    bool due = stop || (checkpoint.every_shells > 0 &&
                        done - last_ckpt_shell >= checkpoint.every_shells);
    const auto now = std::chrono::steady_clock::now();
    if (checkpoint.every_seconds > 0.0 &&
        std::chrono::duration<double>(now - last_ckpt_time).count() >=
            checkpoint.every_seconds) {
      due = true;
    }
    if (checkpoint.progress_every_seconds > 0.0 &&
        std::chrono::duration<double>(now - last_progress_time).count() >=
            checkpoint.progress_every_seconds) {
      last_progress_time = now;
      // Simulation cost is proportional to the number of cells, (2k + 1)^2.
      const double cells_done = std::pow(2.0 * done + 1.0, 2);
      const double cells_start = std::pow(2.0 * progress_start_shell + 1.0, 2);
      const double cells_all = std::pow(2.0 * max_k + 1.0, 2);
      const double secs =
          std::chrono::duration<double>(now - progress_t0).count();
      const double eta =
          (cells_done > cells_start)
              ? secs * (cells_all - cells_done) / (cells_done - cells_start)
              : 0.0;
      std::fprintf(stderr,
                   "[progress] shell %lld of %lld (%.3f%% of cells), "
                   "elapsed %.0f s, ETA %.0f s (%.2f days)\n",
                   static_cast<long long>(done), static_cast<long long>(max_k),
                   100.0 * cells_done / cells_all, elapsed_now(), eta,
                   eta / 86400.0);
    }
    if (ckpt_enabled && due) {
      save_checkpoint();
      last_ckpt_shell = done;
      last_ckpt_time = std::chrono::steady_clock::now();
    }
    return stop;
  };

  while (sb.idx < visible_n || sr.idx < visible_n) {
    int64_t b_idx = sb.idx;
    int64_t r_idx = sr.idx;

    if (__builtin_expect(!tracking_opts.entry_heading_up && sb.k <= max_k &&
                             sr.k <= max_k && b_idx >= sb.safe_start &&
                             b_idx <= sb.safe_end && r_idx >= sr.safe_start &&
                             r_idx <= sr.safe_end,
                         1)) {
      const int64_t b_lim = sb.safe_end;
      const int64_t r_lim = sr.safe_end;
      const int64_t* b_shifts = sb.shifts.data();
      const size_t nb_shifts = sb.shifts.size();
      const int64_t* b_bshifts = sb.back_shifts.data();
      const size_t nb_bshifts = sb.back_shifts.size();
      const int64_t* r_shifts = sr.shifts.data();
      const size_t nr_shifts = sr.shifts.size();
      const int64_t* r_bshifts = sr.back_shifts.data();
      const size_t nr_bshifts = sr.back_shifts.size();

      while (true) {
        b_idx = BitRing::skip_ones(fb, b_idx, b_lim, wmask);
        if (b_idx > b_lim) break;

        r_idx = BitRing::skip_ones(fr, r_idx, r_lim, wmask);

        if (__builtin_expect(r_idx <= r_lim, 1)) {
          int64_t gap = std::abs(b_idx - r_idx);
          int64_t max_sync = gap;
          const int64_t* t_shifts = (b_idx < r_idx) ? b_shifts : r_shifts;
          const size_t nt_shifts = (b_idx < r_idx) ? nb_shifts : nr_shifts;
          for (size_t s_i = 0; s_i < nt_shifts; ++s_i) {
            max_sync = std::min(max_sync, std::abs(gap - t_shifts[s_i]));
          }
          const int64_t* l_bshifts = (b_idx < r_idx) ? r_bshifts : b_bshifts;
          const size_t nl_bshifts = (b_idx < r_idx) ? nr_bshifts : nb_bshifts;
          for (size_t s_i = 0; s_i < nl_bshifts; ++s_i) {
            max_sync = std::min(max_sync, std::abs(gap + l_bshifts[s_i]));
          }

          if (max_sync >= 8) {
            int64_t rem_b = b_lim - b_idx + 1;
            int64_t rem_r = r_lim - r_idx + 1;
            int64_t lim_L = std::min({max_sync, rem_b, rem_r});

            if (lim_L >= 8) {
              int64_t free_b = BitRing::count_zeros(fb, b_idx, lim_L, wmask);
              if (free_b >= 8) {
                int64_t free_len =
                    BitRing::count_zeros(fr, r_idx, free_b, wmask);
                if (free_len >= 8) {
                  BitRing::set_range(fb, b_idx, free_len, wmask);
                  BitRing::set_range(fr, b_idx, free_len, wmask);
                  BitRing::set_range(ob, b_idx, free_len, wmask);
                  for (size_t s_i = 0; s_i < nb_shifts; ++s_i) {
                    BitRing::set_range(fr, b_idx + b_shifts[s_i], free_len,
                                       wmask);
                  }
                  if (b_idx > r_idx) {
                    for (size_t s_i = 0; s_i < nb_bshifts; ++s_i) {
                      if (b_idx + b_bshifts[s_i] >= r_idx + free_len) {
                        BitRing::set_range(fr, b_idx + b_bshifts[s_i], free_len,
                                           wmask);
                      }
                    }
                  }

                  BitRing::set_range(fr, r_idx, free_len, wmask);
                  BitRing::set_range(fb, r_idx, free_len, wmask);
                  BitRing::set_range(or_, r_idx, free_len, wmask);
                  for (size_t s_i = 0; s_i < nr_shifts; ++s_i) {
                    BitRing::set_range(fb, r_idx + r_shifts[s_i], free_len,
                                       wmask);
                  }
                  if (r_idx > b_idx) {
                    for (size_t s_i = 0; s_i < nr_bshifts; ++s_i) {
                      if (r_idx + r_bshifts[s_i] >= b_idx + free_len) {
                        BitRing::set_range(fb, r_idx + r_bshifts[s_i], free_len,
                                           wmask);
                      }
                    }
                  }

                  note_move_sep(b_idx, last_r_placed, sb.k, last_r_shell);
                  if (b_idx > r_idx && free_len >= 2) {
                    note_move_sep(b_idx + 1, r_idx, sb.k, sr.k);
                  }
                  note_round(b_idx, r_idx, sb.k, sr.k);
                  last_b_placed = b_idx + free_len - 1;
                  last_b_shell = sb.k;
                  last_r_placed = r_idx + free_len - 1;
                  last_r_shell = sr.k;
                  b_idx += free_len;
                  r_idx += free_len;
                  continue;
                }
              }
            }
          }
        }

        BitRing::set_bit(fb, b_idx, wmask);
        BitRing::set_bit(fr, b_idx, wmask);
        BitRing::set_bit(ob, b_idx, wmask);
        for (size_t s_i = 0; s_i < nb_shifts; ++s_i) {
          BitRing::set_bit(fr, b_idx + b_shifts[s_i], wmask);
        }
        if (b_idx > r_idx && b_idx - r_idx >= sb.min_back_reach) {
          for (size_t s_i = 0; s_i < nb_bshifts; ++s_i) {
            if (b_idx + b_bshifts[s_i] >= r_idx) {
              BitRing::set_bit(fr, b_idx + b_bshifts[s_i], wmask);
            }
          }
        }
        last_b_placed = b_idx;
        last_b_shell = sb.k;
        note_move_sep(last_b_placed, last_r_placed, last_b_shell, last_r_shell);
        b_idx++;

        r_idx = BitRing::skip_ones(fr, r_idx, r_lim, wmask);
        if (r_idx > r_lim) {
          sb.idx = b_idx;
          sr.idx = r_idx;
          sr.idx = BitRing::skip_ones(fr, sr.idx, sim_n - 1, wmask);
          if (sr.idx < sim_n) {
            sr.advance_side_to(sr.idx, base_offsets);
            int64_t ridx = sr.idx;
            BitRing::set_bit(fr, ridx, wmask);
            BitRing::set_bit(fb, ridx, wmask);
            BitRing::set_bit(or_, ridx, wmask);
            if (ridx >= sr.safe_start && ridx <= sr.safe_end &&
                (!tracking_opts.entry_heading_up || ridx > sr.side_start)) {
              for (int64_t shift : sr.shifts) {
                if (ridx + shift < sim_n) {
                  BitRing::set_bit(fb, ridx + shift, wmask);
                }
              }
              if (!sr.backward_attacks_settled(ridx, sb.idx)) {
                for (int64_t bshift : sr.back_shifts) {
                  if (ridx + bshift >= sb.idx && ridx + bshift < sim_n) {
                    BitRing::set_bit(fb, ridx + bshift, wmask);
                  }
                }
              }
            } else {
              int64_t px, py, pk;
              int d;
              SpiralIndexToCoords(ridx, px, py, d, pk, origin_seed,
                                  tracking_opts.entry_heading_up);
              if (d < 4) {
                for (int i = 0; i < num_offsets; i++) {
                  int64_t tidx =
                      CoordsToSpiralIndex(px + rot[d][i].dx, py + rot[d][i].dy);
                  if (tidx >= sb.idx && tidx < sim_n) {
                    BitRing::set_bit(fb, tidx, wmask);
                  }
                }
              }
            }
            last_r_placed = ridx;
            last_r_shell = sr.k;
            note_round(b_idx - 1, ridx, last_b_shell, last_r_shell);
            sr.idx = ridx + 1;
            sr.advance_side_to(sr.idx, base_offsets);
          }
          b_idx = sb.idx;
          r_idx = sr.idx;
          break;
        }
        BitRing::set_bit(fr, r_idx, wmask);
        BitRing::set_bit(fb, r_idx, wmask);
        BitRing::set_bit(or_, r_idx, wmask);
        for (size_t s_i = 0; s_i < nr_shifts; ++s_i) {
          BitRing::set_bit(fb, r_idx + r_shifts[s_i], wmask);
        }
        if (r_idx >= b_idx && r_idx - b_idx >= sr.min_back_reach) {
          for (size_t s_i = 0; s_i < nr_bshifts; ++s_i) {
            if (r_idx + r_bshifts[s_i] >= b_idx) {
              BitRing::set_bit(fb, r_idx + r_bshifts[s_i], wmask);
            }
          }
        }
        last_r_placed = r_idx;
        last_r_shell = sr.k;
        note_round(b_idx - 1, r_idx, last_b_shell, last_r_shell);
        r_idx++;
      }
      sb.idx = b_idx;
      sr.idx = r_idx;
      sb.advance_side_to(sb.idx, base_offsets);
      sr.advance_side_to(sr.idx, base_offsets);
    } else {
      int64_t bidx = -1;
      int64_t b_shell = sb.k;
      sb.idx = BitRing::skip_ones(fb, sb.idx, sim_n - 1, wmask);
      if (sb.idx < sim_n) {
        sb.advance_side_to(sb.idx, base_offsets);
        bidx = sb.idx;
        b_shell = (bidx == 0) ? 0 : sb.k;
        BitRing::set_bit(fb, bidx, wmask);
        BitRing::set_bit(fr, bidx, wmask);
        BitRing::set_bit(ob, bidx, wmask);
        if (bidx > 0 && bidx >= sb.safe_start && bidx <= sb.safe_end &&
            (!tracking_opts.entry_heading_up || bidx > sb.side_start)) {
          for (int64_t shift : sb.shifts) {
            if (bidx + shift < sim_n) {
              BitRing::set_bit(fr, bidx + shift, wmask);
            }
          }
          if (!sb.backward_attacks_settled(bidx, sr.idx)) {
            for (int64_t bshift : sb.back_shifts) {
              if (bidx + bshift >= sr.idx && bidx + bshift < sim_n) {
                BitRing::set_bit(fr, bidx + bshift, wmask);
              }
            }
          }
        } else if (bidx == 0) {
          // Seed at origin (n = 0):
          if (origin_seed < 4) {
            for (int i = 0; i < num_offsets; i++) {
              int64_t tidx = CoordsToSpiralIndex(rot[origin_seed][i].dx,
                                                 rot[origin_seed][i].dy);
              if (tidx >= sr.idx && tidx < sim_n) {
                BitRing::set_bit(fr, tidx, wmask);
              }
            }
          } else if (origin_seed == 5) {
            // Symmetrized seed A(0) = U_{d=0..3} R_d(P)
            for (int d = 0; d < 4; ++d) {
              for (int i = 0; i < num_offsets; ++i) {
                int64_t tidx = CoordsToSpiralIndex(rot[d][i].dx, rot[d][i].dy);
                if (tidx >= sr.idx && tidx < sim_n) {
                  BitRing::set_bit(fr, tidx, wmask);
                }
              }
            }
          }
        } else {
          int64_t px, py, pk;
          int d;
          SpiralIndexToCoords(bidx, px, py, d, pk, origin_seed,
                              tracking_opts.entry_heading_up);
          if (d < 4) {
            for (int i = 0; i < num_offsets; i++) {
              int64_t tidx =
                  CoordsToSpiralIndex(px + rot[d][i].dx, py + rot[d][i].dy);
              if (tidx >= sr.idx && tidx < sim_n) {
                BitRing::set_bit(fr, tidx, wmask);
              }
            }
          }
        }
        last_b_placed = bidx;
        last_b_shell = b_shell;
        note_move_sep(last_b_placed, last_r_placed, last_b_shell, last_r_shell);
        sb.idx = bidx + 1;
        sb.advance_side_to(sb.idx, base_offsets);
      }

      sr.idx = BitRing::skip_ones(fr, sr.idx, sim_n - 1, wmask);
      if (sr.idx < sim_n) {
        sr.advance_side_to(sr.idx, base_offsets);
        int64_t ridx = sr.idx;
        int64_t r_shell = sr.k;
        BitRing::set_bit(fr, ridx, wmask);
        BitRing::set_bit(fb, ridx, wmask);
        BitRing::set_bit(or_, ridx, wmask);
        if (ridx >= sr.safe_start && ridx <= sr.safe_end &&
            (!tracking_opts.entry_heading_up || ridx > sr.side_start)) {
          for (int64_t shift : sr.shifts) {
            if (ridx + shift < sim_n) {
              BitRing::set_bit(fb, ridx + shift, wmask);
            }
          }
          if (!sr.backward_attacks_settled(ridx, sb.idx)) {
            for (int64_t bshift : sr.back_shifts) {
              if (ridx + bshift >= sb.idx && ridx + bshift < sim_n) {
                BitRing::set_bit(fb, ridx + bshift, wmask);
              }
            }
          }
        } else {
          int64_t px, py, pk;
          int d;
          SpiralIndexToCoords(ridx, px, py, d, pk, origin_seed,
                              tracking_opts.entry_heading_up);
          if (d < 4) {
            for (int i = 0; i < num_offsets; i++) {
              int64_t tidx =
                  CoordsToSpiralIndex(px + rot[d][i].dx, py + rot[d][i].dy);
              if (tidx >= sb.idx && tidx < sim_n) {
                BitRing::set_bit(fb, tidx, wmask);
              }
            }
          }
        }
        last_r_placed = ridx;
        last_r_shell = r_shell;
        if (bidx >= 0) note_round(bidx, ridx, b_shell, r_shell);
        sr.idx = ridx + 1;
        sr.advance_side_to(sr.idx, base_offsets);
      }
    }

    if (__builtin_expect(sb.idx >= sim_n || sr.idx >= sim_n, 0) &&
        std::min(sb.idx, sr.idx) < visible_n) {
      AbortAtBoardEnd("RunStreamingBandAnalysis", sim_n,
                      std::min(sb.idx, sr.idx), visible_n);
    }
    int64_t min_ptr = std::min(sb.idx, sr.idx);
    const int64_t shells_before = next_shell_k;
    while (min_ptr >= next_shell_end && next_shell_k <= max_k) {
      bool in_any_annulus = false;
      for (const auto& a : res.dyadic_annuli) {
        if (next_shell_k >= a.r_min && next_shell_k < a.r_max) {
          in_any_annulus = true;
          break;
        }
      }
      int64_t b_cnt = 0, r_cnt = 0, g_cnt = 0, tan_walls = 0;
      int64_t rad_walls = 0, wall_2d = 0;
      if (in_any_annulus || sample_shell[next_shell_k] || need_p4 ||
          need_walls) {
        bring.fast_shell_counts(next_shell_start, 8 * next_shell_k, b_cnt,
                                r_cnt, g_cnt, tan_walls);
        cum_gray_cells += g_cnt;
      }
      if (in_any_annulus || sample_shell[next_shell_k] || need_walls) {
        rad_walls = bring.count_radial_walls_against_prev(
            next_shell_k, next_shell_start, prev_shell_start);
        wall_2d = bring.count_2d_domain_wall_cells(
            next_shell_k, next_shell_start, prev_shell_start);
      }

      for (auto& a : res.dyadic_annuli) {
        if (next_shell_k >= a.r_min && next_shell_k < a.r_max) {
          a.total_cells += 8 * next_shell_k;
          a.interior_cells += 4 * (2 * next_shell_k - 2);
          a.black_cells += b_cnt;
          a.red_cells += r_cnt;
          a.gray_cells += g_cnt;
          a.tan_walls += tan_walls;
          a.rad_walls += rad_walls;
          a.wall_2d_cells += wall_2d;
        }
      }

      // The two-arc analysis (§S9) needs the runs of the shells 1,600..8,000
      // (and of shell 1,599 for the first displacement) and of every sampled
      // shell and the shell before it; the other shells are skipped, which
      // keeps the run linear in the number of cells.
      const bool p4_shell =
          need_p4 &&
          ((next_shell_k >= 1599 && next_shell_k <= 8000) ||
           sample_shell[next_shell_k] ||
           (next_shell_k + 1 <= max_k && sample_shell[next_shell_k + 1]));
      const bool extract_shell = sample_shell[next_shell_k] || p4_shell;
      if (extract_shell) {
        cur_shell_buf.resize(8 * next_shell_k);
        for (int64_t idx = next_shell_start; idx < next_shell_end; idx++) {
          cur_shell_buf[idx - next_shell_start] = bring.get_color(idx);
        }
      }

      if (sample_shell[next_shell_k]) {
        ShellBandStats st = ComputeShellBandStats(next_shell_k, cur_shell_buf);
        st.rad_walls = rad_walls;
        st.wall_2d_cells = wall_2d;
        res.sampled_shells.push_back(st);
      }

      if (need_slips) {
        auto& sl = res.slip_shells[next_shell_k];
        sl.is_slip_def1 = (sl.max_round_end_gap > 8 * next_shell_k);
        sl.is_slip_def2 =
            (sl.max_move_sep_on_shell >= 8 * next_shell_k - 7 - d_max);
        if (next_shell_k >= 10 && sl.is_slip_def1 != sl.is_slip_def2) {
          res.slip_def1_def2_mismatches++;
        }
      }

      if (need_walls && next_shell_k >= 10) {
        const int64_t k = next_shell_k;
        WallShellSummary ws{};
        ws.k = k;
        ws.is_slip = res.slip_shells[k].is_slip_def1;
        ws.is_ep_shell =
            ws.is_slip || (k > 10 && res.slip_shells[k - 1].is_slip_def1);
        ws.gray_cells = g_cnt;
        ws.tan_walls = tan_walls;
        ws.rad_walls = rad_walls;
        ws.wall_2d_cells = wall_2d;

        // Word-level extraction of gray-filled cyclic runs and side walls
        // directly from the bit-ring occupancy arrays (ob, or_).
        uint8_t last_c = 1;
        int64_t rem_end = next_shell_end;
        while (rem_end > next_shell_start) {
          int64_t prev_idx = rem_end - 1;
          uint64_t w = (static_cast<uint64_t>(prev_idx) >> 6) & wmask;
          int b_hi = static_cast<int>(prev_idx & 63);
          int b_lo = (prev_idx - b_hi < next_shell_start)
                         ? static_cast<int>(next_shell_start & 63)
                         : 0;
          uint64_t mask = (b_hi == 63 ? ~0ULL : ((1ULL << (b_hi + 1)) - 1ULL)) ^
                          ((1ULL << b_lo) - 1ULL);
          uint64_t nz = (ob[w] | or_[w]) & mask;
          if (nz != 0) {
            int highest_b = 63 - __builtin_clzll(nz);
            last_c = ((ob[w] >> highest_b) & 1ULL) ? 1 : 2;
            break;
          }
          rem_end = prev_idx - b_hi;
        }

        int cyclic_transitions = 0;
        std::vector<SideWall> cur_side_walls[4];
        for (int e = 0; e < 4; ++e) {
          int64_t side_start = next_shell_start + 2 * k * e;
          int non_gray_since_last = 0;
          int64_t p_lo = 0;
          while (p_lo < 2 * k) {
            int64_t idx = side_start + p_lo;
            uint64_t w = (static_cast<uint64_t>(idx) >> 6) & wmask;
            int bit = static_cast<int>(idx & 63);
            int step =
                static_cast<int>(std::min<int64_t>(2 * k - p_lo, 64 - bit));
            uint64_t mask = (step == 64) ? ~0ULL : ((1ULL << step) - 1ULL);
            uint64_t bw = (ob[w] >> bit) & mask;
            uint64_t rw = (or_[w] >> bit) & mask;
            int cur_b = 0;
            if (p_lo == 0) {
              if ((bw | rw) & 1ULL) {
                uint8_t c0 = (bw & 1ULL) ? 1 : 2;
                if (c0 != last_c) {
                  ++cyclic_transitions;
                  last_c = c0;
                }
                non_gray_since_last = 1;
              }
              cur_b = 1;
            }
            while (cur_b < step) {
              uint64_t same_w = (last_c == 1) ? bw : rw;
              uint64_t opp_w = (last_c == 1) ? rw : bw;
              uint64_t opp_rem = opp_w >> cur_b;
              if (opp_rem == 0) {
                non_gray_since_last += __builtin_popcountll(same_w >> cur_b);
                break;
              }
              int dist = __builtin_ctzll(opp_rem);
              int next_b = cur_b + dist;
              if (dist > 0) {
                uint64_t between_mask = ((1ULL << dist) - 1ULL) << cur_b;
                non_gray_since_last +=
                    __builtin_popcountll(same_w & between_mask);
              }
              int64_t p = p_lo + next_b;
              int64_t tau = p - k + 1;
              int orient = (last_c == 1) ? 1 : -1;
              cur_side_walls[e].push_back({tau, orient, non_gray_since_last});
              if (std::abs(tau) <= k - 12) ws.interior_walls++;
              if (std::abs(tau) <= k - 30) ws.interior_walls_band30++;
              ++cyclic_transitions;
              last_c = 3 - last_c;
              non_gray_since_last = 1;
              cur_b = next_b + 1;
            }
            p_lo += step;
          }
        }
        ws.total_runs = (cyclic_transitions == 0) ? 1 : cyclic_transitions;

        // North-side (e = 1) wall displacement matching on |tau| <= 0.9*k:
        if (!prev_side_walls[1].empty()) {
          int64_t max_tau = static_cast<int64_t>(std::floor(0.9 * k));
          int64_t target_step = backward_walls ? -2 : 2;
          for (size_t ci = 0; ci < cur_side_walls[1].size(); ++ci) {
            const SideWall& w_cur = cur_side_walls[1][ci];
            if (std::abs(w_cur.tau) > max_tau) continue;
            int64_t best_dist = INT64_MAX;
            int64_t best_disp = 0;
            size_t best_pi = 0;
            for (size_t pi = 0; pi < prev_side_walls[1].size(); ++pi) {
              const SideWall& w_prv = prev_side_walls[1][pi];
              if (w_prv.orient != w_cur.orient) continue;
              int64_t d_tau = w_cur.tau - w_prv.tau;
              int64_t dist = std::abs(d_tau - target_step);
              if (dist < best_dist) {
                best_dist = dist;
                best_disp = d_tau;
                best_pi = pi;
              }
            }
            if (best_dist <= 8) {
              ws.matched_north_walls++;
              ws.sum_north_disp += static_cast<double>(best_disp);
              if (!ws.is_slip) {
                res.wall_tracker.north_disp_count_non_slip++;
                sum_speed_non_slip += static_cast<double>(best_disp);
                // Lemma A.3 guarantees step in {2, 3} for isolated interior
                // walls (separated by >= 7 cells from neighboring walls and
                // >= 15 cells from corners) on shells where the pointer
                // separation stays below 8j - 11 for j in {k-2, k-1, k}.
                bool isolated_prv =
                    std::abs(prev_side_walls[1][best_pi].tau) <= (k - 1) - 15 &&
                    (best_pi == 0 ||
                     prev_side_walls[1][best_pi].tau -
                             prev_side_walls[1][best_pi - 1].tau >=
                         7) &&
                    (best_pi + 1 == prev_side_walls[1].size() ||
                     prev_side_walls[1][best_pi + 1].tau -
                             prev_side_walls[1][best_pi].tau >=
                         7);
                bool isolated_cur =
                    (ci == 0 ||
                     w_cur.tau - cur_side_walls[1][ci - 1].tau >= 7) &&
                    (ci + 1 == cur_side_walls[1].size() ||
                     cur_side_walls[1][ci + 1].tau - w_cur.tau >= 7);
                bool quiet_shells =
                    k >= 12 &&
                    res.slip_shells[k].max_move_sep_on_shell < 8 * k - 11 &&
                    res.slip_shells[k - 1].max_move_sep_on_shell <
                        8 * (k - 1) - 11 &&
                    res.slip_shells[k - 2].max_move_sep_on_shell <
                        8 * (k - 2) - 11;
                int64_t abs_disp = backward_walls ? -best_disp : best_disp;
                if (isolated_prv && isolated_cur && quiet_shells) {
                  ws.north_isolated_checked++;
                  if (abs_disp < 2 || abs_disp > 3) {
                    ws.north_isolated_outside_2_3++;
                    res.wall_tracker.all_non_slip_north_steps_in_2_3 = false;
                  }
                }
              } else {
                res.wall_tracker.north_disp_count_slip++;
                sum_speed_slip += static_cast<double>(best_disp);
                if (k >= 2001 && k <= 5500) {
                  sum_speed_slip_2001_5500 += static_cast<double>(best_disp);
                  cnt_speed_slip_2001_5500++;
                }
              }
              if (k >= 2001 && k <= 5500) {
                sum_speed_2001_5500 += static_cast<double>(best_disp);
                cnt_speed_2001_5500++;
              }
            }
          }
        }

        // Matching-based wall budget and corner passages/births:
        const bool is_ep_shell = ws.is_ep_shell;
        int shell_raw_births = 0;
        int shell_raw_deaths = 0;
        int shell_ins = 0;
        int shell_outs = 0;
        const int64_t match_lo = backward_walls ? -6 : -1;
        const int64_t match_hi = backward_walls ? 1 : 6;

        // Corner passages and corner births. Corner c is the corner at the
        // end of side c (between sides c and c + 1). Forward-moving walls
        // (increasing tau) leave side e through corner e, 12..14 cells
        // before it on shell k - 1, and emerge on side e + 1 12..14 cells
        // after corner e on shell k. Backward-moving walls leave side e
        // through corner e - 1 (12..14 cells after it) and emerge on side
        // e - 1, 12..14 cells before corner e - 1. All four corners are
        // updated before the emergences are classified, so the last 8
        // shells are k - 7..k for every corner. A corner birth is an
        // emergence with no passage through its corner in the last 8 shells.
        CornerShellRecord crec;
        crec.k = k;
        {
          int passed_at[4] = {0, 0, 0, 0};
          for (int e = 0; e < 4; ++e) {
            for (const SideWall& w_prv : prev_side_walls[e]) {
              if (backward_walls) {
                if (w_prv.tau >= -(k - 1) + 12 && w_prv.tau <= -(k - 1) + 14) {
                  passed_at[(e + 3) & 3]++;
                }
              } else if (w_prv.tau >= (k - 1) - 14 &&
                         w_prv.tau <= (k - 1) - 12) {
                passed_at[e]++;
              }
            }
          }
          for (int c = 0; c < 4; ++c) {
            ws.corner_passages += passed_at[c];
            res.wall_tracker.total_corner_passages += passed_at[c];
            prev_corner_passages[c][k & 7] = passed_at[c];
            crec.pass[c] = static_cast<int16_t>(passed_at[c]);
          }
          for (int e = 0; e < 4; ++e) {
            int emerged = 0;
            for (const SideWall& w_cur : cur_side_walls[e]) {
              if (backward_walls
                      ? (w_cur.tau >= k - 14 && w_cur.tau <= k - 12)
                      : (w_cur.tau >= -k + 12 && w_cur.tau <= -k + 14)) {
                emerged++;
              }
            }
            const int incoming_c = backward_walls ? e : ((e + 3) & 3);
            crec.emerge[incoming_c] = static_cast<int16_t>(emerged);
            int recent_passed = 0;
            for (int s = 0; s < 8; ++s) {
              recent_passed += prev_corner_passages[incoming_c][s];
            }
            if (emerged > 0 && recent_passed == 0) {
              ws.corner_births += emerged;
              res.wall_tracker.total_corner_births += emerged;
              if (is_ep_shell) {
                res.wall_tracker.corner_births_in_episodes += emerged;
              }
            }
          }
        }

        for (int e = 0; e < 4; ++e) {
          if (k >= 11) {
            std::vector<const SideWall*> P, Cw;
            for (const SideWall& w : prev_side_walls[e]) {
              if (std::abs(w.tau) <= (k - 1) - 12) P.push_back(&w);
            }
            for (const SideWall& w : cur_side_walls[e]) {
              if (std::abs(w.tau) <= k - 12) Cw.push_back(&w);
            }
            std::vector<bool> matched_p(P.size(), false);
            std::vector<bool> matched_c(Cw.size(), false);
            for (size_t i = 0; i < P.size(); ++i) {
              for (size_t j = 0; j < Cw.size(); ++j) {
                if (matched_c[j] || Cw[j]->orient != P[i]->orient) continue;
                int64_t dt = Cw[j]->tau - P[i]->tau;
                if (dt >= match_lo && dt <= match_hi) {
                  matched_p[i] = true;
                  matched_c[j] = true;
                  break;
                }
              }
            }
            for (size_t i = 0; i < P.size(); ++i) {
              if (matched_p[i]) continue;
              bool is_exit = backward_walls ? (P[i]->tau <= -((k - 1) - 18))
                                            : (P[i]->tau >= (k - 1) - 18);
              if (is_exit) {
                shell_outs++;
              } else {
                shell_raw_deaths++;
                int64_t gl = (i > 0) ? (P[i]->tau - P[i - 1]->tau) : 999999;
                int64_t gr =
                    (i + 1 < P.size()) ? (P[i + 1]->tau - P[i]->tau) : 999999;
                int dl = (i > 0 && !matched_p[i - 1]) ? 1 : 0;
                int dr = (i + 1 < P.size() && !matched_p[i + 1]) ? 1 : 0;
                raw_deaths.push_back({k, e, P[i]->tau, P[i]->orient, gl, gr, dl,
                                      dr, is_ep_shell ? 1 : 0,
                                      ws.is_slip ? 1 : 0,
                                      P[i]->non_gray_run_len});
                if (std::abs(P[i]->tau) <= (k - 1) - 30) {
                  ws.interior_deaths++;
                  if (dr == 1 && gr <= 10) {
                    ws.max_closed_run_width =
                        std::max<int>(ws.max_closed_run_width, gr);
                  }
                }
              }
            }
            for (size_t j = 0; j < Cw.size(); ++j) {
              if (matched_c[j]) continue;
              bool is_entry = backward_walls ? (Cw[j]->tau >= (k - 12) - 6)
                                             : (Cw[j]->tau <= -(k - 12) + 6);
              if (is_entry) {
                shell_ins++;
              } else {
                shell_raw_births++;
                int64_t gl = (j > 0) ? (Cw[j]->tau - Cw[j - 1]->tau) : 999999;
                int64_t gr = (j + 1 < Cw.size()) ? (Cw[j + 1]->tau - Cw[j]->tau)
                                                 : 999999;
                int bl = (j > 0 && !matched_c[j - 1]) ? 1 : 0;
                int br = (j + 1 < Cw.size() && !matched_c[j + 1]) ? 1 : 0;
                raw_births.push_back({k, e, Cw[j]->tau, Cw[j]->orient, gl, gr,
                                      bl, br, is_ep_shell ? 1 : 0,
                                      ws.is_slip ? 1 : 0,
                                      Cw[j]->non_gray_run_len});
              }
            }
          }
          if (k >= 11) {
            // The same matching over every wall of the side (the walls are in
            // increasing tau), for Net entries in ep. when all walls are
            // matched: first fit, as above, and the same entry and exit
            // windows.
            const std::vector<SideWall>& pa = prev_side_walls[e];
            const std::vector<SideWall>& ca = cur_side_walls[e];
            std::vector<char> mp(pa.size(), 0), mc(ca.size(), 0);
            for (size_t i = 0; i < pa.size(); ++i) {
              size_t j = static_cast<size_t>(
                  std::lower_bound(
                      ca.begin(), ca.end(), pa[i].tau + match_lo,
                      [](const SideWall& w, int64_t t) { return w.tau < t; }) -
                  ca.begin());
              for (; j < ca.size() && ca[j].tau <= pa[i].tau + match_hi; ++j) {
                if (mc[j] || ca[j].orient != pa[i].orient) continue;
                mp[i] = 1;
                mc[j] = 1;
                break;
              }
            }
            for (size_t i = 0; i < pa.size(); ++i) {
              if (!mp[i] && (backward_walls ? (pa[i].tau <= -((k - 1) - 18))
                                            : (pa[i].tau >= (k - 1) - 18))) {
                ++crec.exits_all;
              }
            }
            for (size_t j = 0; j < ca.size(); ++j) {
              if (!mc[j] && (backward_walls ? (ca[j].tau >= (k - 12) - 6)
                                            : (ca[j].tau <= -(k - 12) + 6))) {
                ++crec.entries_all;
              }
            }
          }
          prev_side_walls[e] = std::move(cur_side_walls[e]);
        }

        if (k >= 11) {
          int dN = ws.total_runs - prev_budget_total_runs;
          int dI = ws.interior_walls - prev_budget_interior_walls;
          int dW = dN - dI;
          int raw_c_net = dW - shell_outs + shell_ins;
          ws.raw_births = shell_raw_births;
          ws.raw_deaths = shell_raw_deaths;
          ws.entries = shell_ins;
          ws.exits = shell_outs;
          ws.raw_corner_net = raw_c_net;
          shell_budget_records.push_back(
              {k, is_ep_shell ? 1 : 0, ws.is_slip ? 1 : 0, ws.total_runs,
               ws.interior_walls, shell_raw_births, shell_raw_deaths, shell_ins,
               shell_outs, raw_c_net});
        } else {
          shell_budget_records.push_back({k, is_ep_shell ? 1 : 0,
                                          ws.is_slip ? 1 : 0, ws.total_runs,
                                          ws.interior_walls, 0, 0, 0, 0, 0});
        }
        prev_budget_total_runs = ws.total_runs;
        prev_budget_interior_walls = ws.interior_walls;
        res.wall_tracker.shells.push_back(ws);
        res.wall_tracker.corners.push_back(crec);
      }

      if (need_p4 && !p4_shell) {
        // Gray-count range of every shell k >= 100 (cheap, no run extraction).
        const int64_t k = next_shell_k;
        have_prev_p4 = false;
        if (k >= 100) {
          const double g_over = static_cast<double>(cum_gray_cells) /
                                static_cast<double>(2 * k + 1);
          if (res.p4_summary.gray_over_sqrt_n_min == 0.0 ||
              g_over < res.p4_summary.gray_over_sqrt_n_min) {
            res.p4_summary.gray_over_sqrt_n_min = g_over;
          }
          if (g_over > res.p4_summary.gray_over_sqrt_n_max) {
            res.p4_summary.gray_over_sqrt_n_max = g_over;
          }
        }
      }
      if (p4_shell) {
        const int64_t k = next_shell_k;
        std::vector<CyclicRun> runs =
            ExtractGrayFilledCyclicRuns(k, cur_shell_buf);
        const int raw_runs = static_cast<int>(runs.size());
        const int64_t min_len = std::max<int64_t>(20, k / 20);
        while (runs.size() > 2) {
          size_t best_i = 0;
          for (size_t i = 1; i < runs.size(); ++i) {
            if (runs[i].len < runs[best_i].len) best_i = i;
          }
          if (runs[best_i].len >= min_len) break;
          // Merge run `best_i` into its neighbors `prev_i` and `next_i`:
          const size_t n_runs = runs.size();
          const size_t prev_i = (best_i + n_runs - 1) % n_runs;
          const size_t next_i = (best_i + 1) % n_runs;
          runs[prev_i].len += runs[best_i].len + runs[next_i].len;
          if (next_i > best_i) {
            runs.erase(runs.begin() + next_i);
            runs.erase(runs.begin() + best_i);
          } else {
            // next_i == 0 and best_i == n_runs - 1
            runs.erase(runs.begin() + best_i);
            runs.erase(runs.begin());
          }
        }

        P4ShellArcStats p4s{};
        p4s.k = k;
        p4s.raw_runs = raw_runs;
        p4s.merged_runs = static_cast<int>(runs.size());
        p4s.cum_gray_over_sqrt_n = static_cast<double>(cum_gray_cells) /
                                   static_cast<double>(2 * k + 1);
        if (k >= 56000 && sample_shell[k] && raw_runs != 2) {
          res.p4_summary.all_sampled_ge_56000_have_2_runs = false;
        }
        if (k >= 1600 && k <= 8000 && p4s.merged_runs != 2) {
          res.p4_summary.all_1600_to_8000_merge_to_2_runs = false;
        }
        if (runs.size() == 2) {
          const CyclicRun& r_b = (runs[0].color == 1) ? runs[0] : runs[1];
          const CyclicRun& r_r = (runs[0].color == 2) ? runs[0] : runs[1];
          p4s.black_start = r_b.start;
          p4s.red_start = r_r.start;
          double theta_b = static_cast<double>(r_b.start) / (8.0 * k);
          double theta_r = static_cast<double>(r_r.start) / (8.0 * k);
          if (have_prev_p4) {
            auto wrap_diff = [](double d) {
              while (d >= 0.5) d -= 1.0;
              while (d < -0.5) d += 1.0;
              return d;
            };
            p4s.disp_black = wrap_diff(theta_b - prev_p4_theta_b) * (8.0 * k);
            p4s.disp_red = wrap_diff(theta_r - prev_p4_theta_r) * (8.0 * k);
            if (std::abs(p4s.disp_black) >= 100.0 ||
                std::abs(p4s.disp_red) >= 100.0) {
              p4s.is_jump_slip = true;
            }
            if (k >= 1600 && k <= 8000) {
              if (p4s.is_jump_slip) res.p4_summary.slip_shells_1600_8000++;
              p4_speed_sum_1600_8000 +=
                  0.5 * (std::abs(p4s.disp_black) + std::abs(p4s.disp_red));
              p4_speed_cnt_1600_8000++;
            }
          }
          prev_p4_theta_b = theta_b;
          prev_p4_theta_r = theta_r;
          have_prev_p4 = true;
        } else {
          have_prev_p4 = false;
        }
        if (k >= 100) {
          if (res.p4_summary.gray_over_sqrt_n_min == 0.0 ||
              p4s.cum_gray_over_sqrt_n < res.p4_summary.gray_over_sqrt_n_min) {
            res.p4_summary.gray_over_sqrt_n_min = p4s.cum_gray_over_sqrt_n;
          }
          if (p4s.cum_gray_over_sqrt_n > res.p4_summary.gray_over_sqrt_n_max) {
            res.p4_summary.gray_over_sqrt_n_max = p4s.cum_gray_over_sqrt_n;
          }
        }
        if (sample_shell[k] || (k >= 1600 && k <= 8000)) {
          res.p4_summary.shells.push_back(p4s);
        }
      }

      if (res.crop.enabled()) {
        int64_t max_abs_crop =
            std::max({std::abs(res.crop.x_min), std::abs(res.crop.x_max),
                      std::abs(res.crop.y_min), std::abs(res.crop.y_max)});
        if (next_shell_k <= max_abs_crop) {
          int64_t k = next_shell_k;
          if (k >= res.crop.x_min && k <= res.crop.x_max) {
            int64_t y0 = std::max(1 - k, res.crop.y_min);
            int64_t y1 = std::min(k, res.crop.y_max);
            for (int64_t y = y0; y <= y1; y++) {
              int64_t idx = next_shell_start + (y - (1 - k));
              res.crop.pixels[(res.crop.y_max - y) * res.crop.width() +
                              (k - res.crop.x_min)] = bring.get_color(idx);
            }
          }
          if (k >= res.crop.y_min && k <= res.crop.y_max) {
            int64_t x0 = std::max(-k, res.crop.x_min);
            int64_t x1 = std::min(k - 1, res.crop.x_max);
            for (int64_t x = x0; x <= x1; x++) {
              int64_t idx = next_shell_start + 2 * k + (k - 1 - x);
              res.crop.pixels[(res.crop.y_max - k) * res.crop.width() +
                              (x - res.crop.x_min)] = bring.get_color(idx);
            }
          }
          if (-k >= res.crop.x_min && -k <= res.crop.x_max) {
            int64_t y0 = std::max(-k, res.crop.y_min);
            int64_t y1 = std::min(k - 1, res.crop.y_max);
            for (int64_t y = y0; y <= y1; y++) {
              int64_t idx = next_shell_start + 4 * k + (k - 1 - y);
              res.crop.pixels[(res.crop.y_max - y) * res.crop.width() +
                              (-k - res.crop.x_min)] = bring.get_color(idx);
            }
          }
          if (-k >= res.crop.y_min && -k <= res.crop.y_max) {
            int64_t x0 = std::max(1 - k, res.crop.x_min);
            int64_t x1 = std::min(k, res.crop.x_max);
            for (int64_t x = x0; x <= x1; x++) {
              int64_t idx = next_shell_start + 6 * k + (x - (1 - k));
              res.crop.pixels[(res.crop.y_max - (-k)) * res.crop.width() +
                              (x - res.crop.x_min)] = bring.get_color(idx);
            }
          }
        }
      }

      {
        // The ring must hold every cell from the oldest uncleared word to the
        // farthest cell the leader can mark (Lemma 2.3 bounds the leader's
        // lead; see StreamingRingCells). Checked once per completed shell,
        // before the words of the previous shell are cleared, so that no
        // overflow since the last check can have been erased. A piece on
        // shell kl reaches at most 4 d (2 kl + d + 1) indices ahead
        // (Lemma A.1); 64 more cover the partly cleared word.
        const int64_t leader = std::max(sb.idx, sr.idx);
        const int64_t kl = FastShellOfIndex(leader);
        const int64_t reach =
            4 * static_cast<int64_t>(d_max) * (2 * kl + d_max + 1) + 64;
        if (leader + reach - 64 * cleared_word_idx >=
            static_cast<int64_t>(ring_cells)) {
          std::fprintf(stderr,
                       "Internal error: the streaming ring (%llu cells) is too "
                       "small for shell %lld (leader at %lld, oldest live "
                       "cell %lld).\n",
                       static_cast<unsigned long long>(ring_cells),
                       static_cast<long long>(next_shell_k),
                       static_cast<long long>(leader),
                       static_cast<long long>(64 * cleared_word_idx));
          std::abort();
        }
      }
      if (prev_shell_start > 0) {
        bring.clear_words(cleared_word_idx, prev_shell_start);
      }
      prev_shell_start = next_shell_start;
      next_shell_k++;
      next_shell_start = next_shell_end;
      next_shell_end = (2 * next_shell_k + 1) * (2 * next_shell_k + 1);
    }
    if (next_shell_k != shells_before && after_shells_completed()) {
      res.stopped_early = true;
      res.elapsed_seconds = elapsed_now();
      return res;
    }
  }
  // Final checkpoint of the complete simulation: if anything after this point
  // fails, a resume skips the simulation entirely.
  if (ckpt_enabled && last_ckpt_shell < max_k) save_checkpoint();

  if (need_walls) {
    if (res.wall_tracker.north_disp_count_non_slip > 0) {
      res.wall_tracker.mean_north_speed_non_slip =
          sum_speed_non_slip / res.wall_tracker.north_disp_count_non_slip;
    }
    if (res.wall_tracker.north_disp_count_slip > 0) {
      res.wall_tracker.mean_north_speed_slip =
          sum_speed_slip / res.wall_tracker.north_disp_count_slip;
    }
    if (cnt_speed_2001_5500 > 0) {
      res.wall_tracker.mean_north_speed_2001_5500 =
          sum_speed_2001_5500 / cnt_speed_2001_5500;
    }
    res.wall_tracker.north_disp_count_slip_2001_5500 = cnt_speed_slip_2001_5500;
    if (cnt_speed_slip_2001_5500 > 0) {
      res.wall_tracker.mean_north_speed_slip_2001_5500 =
          sum_speed_slip_2001_5500 / cnt_speed_slip_2001_5500;
    }
    // Extract contiguous slip episodes for k >= 10:
    int ep_idx = 0;
    size_t n_ws = res.wall_tracker.shells.size();
    for (size_t i = 0; i < n_ws;) {
      if (!res.wall_tracker.shells[i].is_slip) {
        ++i;
        continue;
      }
      size_t j = i;
      int64_t max_g = 0;
      while (j < n_ws && res.wall_tracker.shells[j].is_slip) {
        int64_t sk = res.wall_tracker.shells[j].k;
        max_g = std::max(max_g, res.slip_shells[sk].max_round_end_gap);
        ++j;
      }
      SlipEpisode ep{};
      ep.episode_index = ++ep_idx;
      ep.k_start = res.wall_tracker.shells[i].k;
      ep.k_end = res.wall_tracker.shells[j - 1].k;
      ep.max_gap = max_g;
      ep.runs_before = (i > 0) ? res.wall_tracker.shells[i - 1].total_runs
                               : res.wall_tracker.shells[i].total_runs;
      ep.runs_after = (j < n_ws) ? res.wall_tracker.shells[j].total_runs
                                 : res.wall_tracker.shells[j - 1].total_runs;
      res.wall_tracker.episodes.push_back(ep);
      i = j;
    }
    res.wall_tracker.total_episodes =
        static_cast<int>(res.wall_tracker.episodes.size());
    res.wall_tracker.last_episode_open =
        !res.wall_tracker.episodes.empty() && n_ws > 0 &&
        res.wall_tracker.shells[n_ws - 1].is_slip;

    // Pair 1-shell blinks (death at shell k paired with birth at shell k+1 on
    // the same side e, same orientation, tau_b - tau_d in [0, 8] or [-8, 0] for
    // backward-moving walls):
    std::map<std::pair<int64_t, int>, std::vector<size_t>> b_by_ke;
    for (size_t bi = 0; bi < raw_births.size(); ++bi) {
      b_by_ke[{raw_births[bi].k, raw_births[bi].e}].push_back(bi);
    }
    std::vector<bool> dead_blink(raw_deaths.size(), false);
    std::vector<bool> born_blink(raw_births.size(), false);
    std::vector<std::pair<size_t, size_t>> blink_pairs;
    const double target_blink_dt =
        backward_walls ? (-14.0 / 3.0) : (14.0 / 3.0);
    for (size_t di = 0; di < raw_deaths.size(); ++di) {
      const auto& d = raw_deaths[di];
      auto it = b_by_ke.find({d.k + 1, d.e});
      if (it == b_by_ke.end()) continue;
      double best_score = 1e18;
      size_t best_bi = raw_births.size();
      for (size_t bi : it->second) {
        if (born_blink[bi]) continue;
        const auto& b = raw_births[bi];
        if (b.orient != d.orient) continue;
        int64_t dt = b.tau - d.tau;
        bool in_win =
            backward_walls ? (dt >= -8 && dt <= 0) : (dt >= 0 && dt <= 8);
        if (in_win) {
          double sc = std::abs(static_cast<double>(dt) - target_blink_dt);
          if (sc < best_score) {
            best_score = sc;
            best_bi = bi;
          }
        }
      }
      if (best_bi < raw_births.size()) {
        dead_blink[di] = true;
        born_blink[best_bi] = true;
        blink_pairs.push_back({di, best_bi});
      }
    }

    // Per-shell record of shell k (records exist for every k >= 10):
    auto ws_at = [&res](int64_t k) -> WallShellSummary& {
      return res.wall_tracker.shells[static_cast<size_t>(k - 10)];
    };
    for (const auto& [di, bi] : blink_pairs) {
      ws_at(raw_deaths[di].k).blink_deaths++;
      ws_at(raw_births[bi].k).blink_births++;
    }
    // Every raw event, in shell order (births and deaths of a shell are
    // listed in the order they were found: side by side, by tau).
    res.wall_tracker.events.reserve(raw_births.size() + raw_deaths.size());
    for (size_t bi = 0; bi < raw_births.size(); ++bi) {
      const auto& b = raw_births[bi];
      res.wall_tracker.events.push_back({b.k, +1, b.e, b.tau, b.orient, b.gl,
                                         b.gr, b.bl, b.br, b.ep, b.slip_k,
                                         b.ngrl, born_blink[bi] ? 1 : 0});
    }
    for (size_t di = 0; di < raw_deaths.size(); ++di) {
      const auto& d = raw_deaths[di];
      res.wall_tracker.events.push_back({d.k, -1, d.e, d.tau, d.orient, d.gl,
                                         d.gr, d.dl, d.dr, d.ep, d.slip_k,
                                         d.ngrl, dead_blink[di] ? 1 : 0});
    }
    std::stable_sort(res.wall_tracker.events.begin(),
                     res.wall_tracker.events.end(),
                     [](const WallEventRecord& a, const WallEventRecord& b) {
                       return a.k < b.k;
                     });

    // Analyze interior births/deaths (|tau| <= (k-1) - 30, blinks removed).
    // The per-shell records cover every k >= 11; the totals printed in the
    // summary count k > k_min (1000 when max_k > 1000, else 10).
    const int64_t k_min = (max_k > 1000) ? 1000 : 10;
    int int_births_cnt = 0;
    int int_deaths_cnt = 0;
    int int_deaths_slip_k = 0;
    int int_deaths_ep = 0;
    std::map<std::pair<int64_t, int>, std::vector<const RawDeathEvent*>>
        id_by_ke;
    for (size_t bi = 0; bi < raw_births.size(); ++bi) {
      if (born_blink[bi]) continue;
      const auto& b = raw_births[bi];
      if (std::abs(b.tau) <= b.k - 30) {
        ws_at(b.k).births_int_nb++;
        if (b.k > k_min) ++int_births_cnt;
      } else {
        ws_at(b.k).births_corner_nb++;
      }
    }
    for (size_t di = 0; di < raw_deaths.size(); ++di) {
      if (dead_blink[di]) continue;
      const auto& d = raw_deaths[di];
      if (std::abs(d.tau) <= (d.k - 1) - 30) {
        ws_at(d.k).deaths_int_nb++;
        id_by_ke[{d.k, d.e}].push_back(&d);
        if (d.k > k_min) {
          ++int_deaths_cnt;
          if (d.slip_k) ++int_deaths_slip_k;
          if (d.ep) ++int_deaths_ep;
        }
      } else {
        ws_at(d.k).deaths_corner_nb++;
      }
    }
    int pair_deaths = 0;
    int single_deaths = 0;
    int width_le_3_deaths = 0;
    std::map<int64_t, int> pair_widths;
    for (auto& [ke, g] : id_by_ke) {
      const bool counted = ke.first > k_min;
      std::sort(g.begin(), g.end(),
                [](const RawDeathEvent* a, const RawDeathEvent* b) {
                  return a->tau < b->tau;
                });
      size_t i = 0;
      while (i < g.size()) {
        if (i + 1 < g.size() && g[i]->dr == 1 && g[i + 1]->dl == 1 &&
            g[i]->gr == (g[i + 1]->tau - g[i]->tau)) {
          int64_t w = g[i]->gr;
          ws_at(ke.first).int_death_pairs++;
          if (w <= 3) ws_at(ke.first).int_death_pairs_w_le3++;
          if (counted) {
            pair_deaths += 2;
            pair_widths[w]++;
            if (w <= 3) width_le_3_deaths += 2;
          }
          i += 2;
        } else {
          if (counted) single_deaths += 1;
          i += 1;
        }
      }
    }
    res.wall_tracker.total_interior_deaths = int_deaths_cnt;
    res.wall_tracker.interior_deaths_on_slip_shells = int_deaths_slip_k;
    res.wall_tracker.interior_deaths_width_le_3 = width_le_3_deaths;
    res.wall_tracker.interior_births = int_births_cnt;
    res.wall_tracker.interior_death_pairs = pair_deaths / 2;
    res.wall_tracker.interior_death_singletons = single_deaths;

    // Build factor-2.5 windowed budget table (band = 30, 1-shell blinks):
    const std::vector<int64_t> edges = WallBudgetWindowEdges(max_k);

    if (edges.size() >= 2 && !shell_budget_records.empty()) {
      auto sigma_at = [&](int64_t k_lim) {
        int cnt = 0;
        for (const auto& ep : res.wall_tracker.episodes) {
          if (ep.k_start <= k_lim) ++cnt;
        }
        return cnt;
      };
      int prev_n = shell_budget_records.front().n_cur;
      int prev_sig = sigma_at(10);
      for (size_t wi = 0; wi + 1 < edges.size(); ++wi) {
        WallBudgetWindow w;
        w.k_lo = edges[wi];
        w.k_hi = edges[wi + 1];
        w.partial = 10 * w.k_hi < 24 * w.k_lo;
        const int64_t lo = w.k_lo;
        const int64_t hi = w.k_hi;
        double sum_n_runs = 0.0;
        int cnt_shells = 0;
        int n_end = prev_n;
        for (const auto& sr : shell_budget_records) {
          if (sr.k <= lo || sr.k > hi) continue;
          n_end = sr.n_cur;
          sum_n_runs += sr.n_cur;
          ++cnt_shells;
          int dN_k =
              (sr.k >= 11)
                  ? (sr.n_cur - shell_budget_records[sr.k - 10 - 1].n_cur)
                  : 0;
          if (sr.ep) {
            w.corner_ep += sr.raw_corner_net;
            w.d_n_ep += dN_k;
            w.exits_ep += sr.outs;
            w.entries_ep += sr.ins;
          } else {
            w.corner_q += sr.raw_corner_net;
            w.d_n_q += dN_k;
            w.exits_q += sr.outs;
            w.entries_q += sr.ins;
          }
        }
        for (size_t di = 0; di < raw_deaths.size(); ++di) {
          if (dead_blink[di]) continue;
          const auto& d = raw_deaths[di];
          if (d.k <= lo || d.k > hi) continue;
          if (std::abs(d.tau) > (d.k - 1) - 30) {
            (d.ep ? w.corner_ep : w.corner_q) -= 1;
          } else {
            (d.ep ? w.deaths_ep : w.deaths_q) += 1;
          }
        }
        for (size_t bi = 0; bi < raw_births.size(); ++bi) {
          if (born_blink[bi]) continue;
          const auto& b = raw_births[bi];
          if (b.k <= lo || b.k > hi) continue;
          if (std::abs(b.tau) > b.k - 30) {
            (b.ep ? w.corner_ep : w.corner_q) += 1;
          } else {
            (b.ep ? w.births_ep : w.births_q) += 1;
          }
        }
        // A blink removes one raw death and one raw birth. When the two fall
        // in different windows (or on shells of different type), the net
        // corner creation absorbs the difference so that the window identity
        // stays exact.
        for (const auto& [di, bi] : blink_pairs) {
          const auto& d = raw_deaths[di];
          const auto& b = raw_births[bi];
          const bool d_in = (d.k > lo && d.k <= hi);
          const bool b_in = (b.k > lo && b.k <= hi);
          if (d_in && (!b_in || d.ep != b.ep)) {
            (d.ep ? w.corner_ep : w.corner_q) -= 1;
          }
          if (b_in && (!d_in || d.ep != b.ep)) {
            (b.ep ? w.corner_ep : w.corner_q) += 1;
          }
        }
        w.n_end = n_end;
        w.d_n = n_end - prev_n;
        w.sigma_end = sigma_at(hi);
        w.d_sigma = w.sigma_end - prev_sig;
        w.mean_n = (cnt_shells > 0) ? (sum_n_runs / cnt_shells) : 0.0;
        w.check = (w.births_ep + w.births_q) - (w.deaths_ep + w.deaths_q) +
                  w.corner_ep + w.corner_q - w.d_n;
        res.wall_tracker.budget_windows.push_back(w);
        prev_n = w.n_end;
        prev_sig = w.sigma_end;
      }
    }

    std::ostringstream boss;
    boss << "   - Blinks removed (1-shell, band=12): " << blink_pairs.size()
         << " blinks (" << raw_deaths.size() << " raw deaths, "
         << raw_births.size() << " raw births)\n";
    boss << "   - Interior births and deaths (" << k_min << " < k <= " << max_k
         << ", at least 30 cells from a corner, blinks removed): "
         << int_births_cnt << " births, " << int_deaths_cnt << " deaths ("
         << int_deaths_slip_k << " on slip shells, " << int_deaths_ep
         << " on episode shells)\n";
    boss << "   - Adjacent dying pairs (" << k_min << " < k <= " << max_k
         << "): " << (pair_deaths / 2) << " pairs (" << pair_deaths
         << " walls), " << single_deaths << " singletons; pair-gap histogram:";
    if (pair_widths.empty()) {
      boss << " none";
    } else {
      for (const auto& [w, cnt] : pair_widths) {
        boss << " width=" << w << ":" << cnt;
      }
    }
    boss << "\n";
    if (!res.wall_tracker.budget_windows.empty()) {
      boss << "\n   Wall Counts in Factor-2.5 Windows (Table 8; band=30, "
              "1-shell blinks):\n"
           << "   Window (k_lo, k_hi]    | N_end |   dN | Sig | dSig | bI(e/q) "
              "|  dI(ep/q) |    C(ep/q) |   dN(ep/q) | chk | dN/dSig | "
              "dN_q/<N> | Exits(e/q) | Entr(e/q) | Net entries in ep.\n"
           << "   " << std::string(157, '-') << "\n";
      bool any_partial = false;
      for (const WallBudgetWindow& w : res.wall_tracker.budget_windows) {
        boss << FormatBudgetRow(w);
        any_partial = any_partial || w.partial;
      }
      if (any_partial) {
        boss << "   * partial window (less than a factor 2.4 in k)\n";
      }
    }
    res.wall_tracker.budget_report = boss.str();
  }

  if (need_p4 && p4_speed_cnt_1600_8000 > 0) {
    res.p4_summary.slip_share_1600_8000 =
        100.0 * res.p4_summary.slip_shells_1600_8000 / p4_speed_cnt_1600_8000;
    res.p4_summary.mean_speed_1600_8000 =
        p4_speed_sum_1600_8000 / p4_speed_cnt_1600_8000;
  }

  res.elapsed_seconds = elapsed_now();
  return res;
}  // NOLINT(readability/fn_size)

bool WriteCropToPPM(const CropWindow& crop, const std::string& filepath,
                    PpmPalette palette) {
  if (!crop.enabled() || crop.pixels.empty()) return false;
  std::ofstream out(filepath, std::ios::binary);
  if (!out.is_open()) return false;
  int64_t w = crop.width();
  int64_t h = crop.height();
  out << "P6\n" << w << " " << h << "\n255\n";
  // RGB of Gray, Black and Red (state 0, 1, 2).
  static constexpr uint8_t kDefaultRgb[3][3] = {
      {180, 188, 198}, {15, 23, 42}, {235, 35, 40}};
  // Colour-vision-deficiency-safe palette: pale gray #EBEBEB, black #000000,
  // vermilion #D55E00.
  static constexpr uint8_t kCvdRgb[3][3] = {
      {235, 235, 235}, {0, 0, 0}, {213, 94, 0}};
  const uint8_t (*rgb)[3] =
      (palette == PpmPalette::kCvd) ? kCvdRgb : kDefaultRgb;
  std::vector<uint8_t> row_rgb(w * 3);
  for (int64_t r = 0; r < h; r++) {
    const uint8_t* src = crop.pixels.data() + r * w;
    for (int64_t c = 0; c < w; c++) {
      const uint8_t st = (src[c] == 1 || src[c] == 2) ? src[c] : 0;
      row_rgb[3 * c + 0] = rgb[st][0];
      row_rgb[3 * c + 1] = rgb[st][1];
      row_rgb[3 * c + 2] = rgb[st][2];
    }
    out.write(reinterpret_cast<const char*>(row_rgb.data()), w * 3);
  }
  return true;
}

// =============================================================================
// Exponent and Local-Dimension Fit Calculator (§6.1, §S4)
// =============================================================================

namespace {

double FitOlsSlope(const std::vector<double>& x, const std::vector<double>& y,
                   double* out_se = nullptr) {
  const size_t n = x.size();
  if (n < 2 || y.size() != n) {
    if (out_se) *out_se = 0.0;
    return 0.0;
  }
  double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
  for (size_t i = 0; i < n; ++i) {
    sx += x[i];
    sy += y[i];
    sxx += x[i] * x[i];
    sxy += x[i] * y[i];
  }
  double denom = n * sxx - sx * sx;
  if (std::abs(denom) < 1e-15) {
    if (out_se) *out_se = 0.0;
    return 0.0;
  }
  double slope = (n * sxy - sx * sy) / denom;
  double intercept = (sy - slope * sx) / n;
  if (out_se) {
    if (n <= 2) {
      *out_se = 0.0;
    } else {
      double ssr = 0.0;
      for (size_t i = 0; i < n; ++i) {
        double res = y[i] - (intercept + slope * x[i]);
        ssr += res * res;
      }
      double sxx_centered = sxx - (sx * sx) / n;
      *out_se = std::sqrt((ssr / (n - 2)) / sxx_centered);
    }
  }
  return slope;
}

double FitAnnuliDimensionRange(const std::vector<AnnulusBandStats>& annuli,
                               int64_t r_lo, int64_t r_hi) {
  std::vector<double> lx, ly;
  for (const auto& a : annuli) {
    if (a.r_max != 2 * a.r_min) continue;  // complete dyadic annuli only
    if (a.r_min < r_lo || a.r_min > r_hi) continue;
    if (a.interior_cells <= 0 || a.wall_2d_cells <= 0) continue;
    double w = static_cast<double>(a.wall_2d_cells) /
               static_cast<double>(a.interior_cells);
    lx.push_back(std::log(static_cast<double>(a.r_min)));
    ly.push_back(std::log(w));
  }
  if (lx.size() < 2) return 0.0;
  return 2.0 + FitOlsSlope(lx, ly);
}

double FitRunExponentRange(const std::vector<ShellBandStats>& shells,
                           int64_t k_lo, int64_t k_hi) {
  std::vector<double> lx, ly;
  for (const auto& s : shells) {
    if (s.k < k_lo || s.k > k_hi || s.total_runs_no_gray <= 0) continue;
    lx.push_back(std::log(static_cast<double>(s.k)));
    ly.push_back(std::log(static_cast<double>(s.total_runs_no_gray)));
  }
  if (lx.size() < 2) return 0.0;
  return FitOlsSlope(lx, ly);
}

std::string WithThousands(int64_t v) {
  std::string digits = std::to_string(v < 0 ? -v : v);
  std::string out;
  for (size_t i = 0; i < digits.size(); ++i) {
    if (i > 0 && (digits.size() - i) % 3 == 0) out += ',';
    out += digits[i];
  }
  return (v < 0 ? "-" : "") + out;
}

// One line of the exponent-fit report: `nominal` when the fit used exactly the
// nominal window, otherwise the window actually used, or "n/a" with fewer than
// two points.
std::string FitLine(const std::string& nominal, const std::string& actual,
                    bool exact, int n_points, double value) {
  std::string label = exact ? nominal : actual;
  label += ":";
  if (label.size() < 28) label.append(28 - label.size(), ' ');
  std::ostringstream oss;
  oss << "  - " << label << " ";
  if (n_points < 2) {
    oss << "n/a";
  } else {
    oss << std::fixed << std::setprecision(3) << value;
  }
  oss << "\n";
  return oss.str();
}

// The D fit over complete annuli with r_min in [r_lo, r_hi], with its label.
std::string DFitLine(const std::vector<AnnulusBandStats>& annuli, int64_t r_lo,
                     int64_t r_hi, const std::string& nominal, double value) {
  int64_t a_lo = -1, a_hi = -1;
  int n = 0, dropped = 0;
  for (const auto& a : annuli) {
    if (a.r_max != 2 * a.r_min || a.r_min < r_lo || a.r_min > r_hi) continue;
    if (a.interior_cells <= 0 || a.wall_2d_cells <= 0) {
      ++dropped;  // no wall cells: log w undefined
      continue;
    }
    if (a_lo < 0) a_lo = a.r_min;
    a_hi = a.r_min;
    ++n;
  }
  const std::string actual = (n >= 2) ? "D (" + WithThousands(a_lo) +
                                            " <= r <= " + WithThousands(a_hi) +
                                            ", partial)"
                                      : nominal + " [no complete annuli]";
  std::string line =
      FitLine(nominal, actual,
              n >= 2 && a_lo == r_lo && a_hi == r_hi && dropped == 0, n, value);
  if (dropped > 0) {
    line.pop_back();  // '\n'
    line += " (" + std::to_string(dropped) +
            " annuli without wall cells left out)\n";
  }
  return line;
}

// The run-exponent fit over sampled shells in [k_lo, k_hi], with its label.
std::string RunExpLine(const std::vector<ShellBandStats>& shells, int64_t k_lo,
                       int64_t k_hi, const std::string& nominal, double value) {
  int64_t s_lo = -1, s_hi = -1;
  int n = 0;
  for (const auto& s : shells) {
    if (s.k < k_lo || s.k > k_hi || s.total_runs_no_gray <= 0) continue;
    if (s_lo < 0 || s.k < s_lo) s_lo = s.k;
    if (s.k > s_hi) s_hi = s.k;
    ++n;
  }
  const std::string actual = (n >= 2)
                                 ? "Run exponent (" + WithThousands(s_lo) +
                                       ".." + WithThousands(s_hi) + ", partial)"
                                 : nominal + " [no sampled shells]";
  return FitLine(nominal, actual, n >= 2 && s_lo == k_lo && s_hi == k_hi, n,
                 value);
}

}  // namespace

ExponentFitSummary ComputeExponentFits(const AnalysisResult& res) {
  ExponentFitSummary out{};
  out.d_fit_100_12800 = FitAnnuliDimensionRange(res.dyadic_annuli, 100, 12800);
  out.d_fit_3200_max =
      FitAnnuliDimensionRange(res.dyadic_annuli, 3200, res.max_k);
  out.d_fit_6400_25600 =
      FitAnnuliDimensionRange(res.dyadic_annuli, 6400, 25600);
  out.d_fit_51200_409600 =
      FitAnnuliDimensionRange(res.dyadic_annuli, 51200, 409600);
  out.d_fit_409600_3276800 =
      FitAnnuliDimensionRange(res.dyadic_annuli, 409600, 3276800);
  out.run_exp_1e4_1e5 = FitRunExponentRange(res.sampled_shells, 10000, 100000);
  out.run_exp_1e5_1e6 =
      FitRunExponentRange(res.sampled_shells, 100000, 1000000);
  out.run_exp_1e6_1e7 =
      FitRunExponentRange(res.sampled_shells, 1000000, 10000000);

  std::vector<double> dec_x, loc_d_y;
  for (size_t i = 1; i < res.dyadic_annuli.size(); ++i) {
    const auto& prev = res.dyadic_annuli[i - 1];
    const auto& cur = res.dyadic_annuli[i];
    if (prev.r_max != 2 * prev.r_min || cur.r_max != 2 * cur.r_min) continue;
    if (prev.wall_2d_cells <= 0 || cur.wall_2d_cells <= 0) continue;
    double w_prev =
        100.0 * prev.wall_2d_cells / static_cast<double>(prev.interior_cells);
    double w_cur =
        100.0 * cur.wall_2d_cells / static_cast<double>(cur.interior_cells);
    LocalExponentPoint pt{};
    pt.r = cur.r_min;
    pt.w_prev_pct = w_prev;
    pt.w_cur_pct = w_cur;
    pt.local_d = 2.0 + std::log2(w_cur / w_prev);
    pt.local_run_1_alpha =
        1.0 +
        FitRunExponentRange(res.sampled_shells, cur.r_min / 2, cur.r_min * 2);
    out.local_points.push_back(pt);

    if (pt.r >= 6400 && pt.r <= 409600) {
      dec_x.push_back(std::log10(static_cast<double>(pt.r)));
      loc_d_y.push_back(pt.local_d);
    }
  }

  if (!loc_d_y.empty()) {
    double sum = 0.0;
    for (double v : loc_d_y) sum += v;
    out.mean_local_d_6400_409600 = sum / loc_d_y.size();
    if (loc_d_y.size() >= 2) {
      double sq = 0.0;
      for (double v : loc_d_y) {
        double d = v - out.mean_local_d_6400_409600;
        sq += d * d;
      }
      // Standard error of the mean across the dyadic octaves in [6400, 409600]
      out.sd_local_d_6400_409600 =
          std::sqrt(sq / (loc_d_y.size() * (loc_d_y.size() - 1)));
      out.trend_per_decade_6400_409600 =
          FitOlsSlope(dec_x, loc_d_y, &out.trend_se_per_decade_6400_409600);
    }
  }

  std::vector<const AnnulusBandStats*> complete_ge_3200;
  for (const auto& a : res.dyadic_annuli) {
    if (a.r_max == 2 * a.r_min && a.r_min >= 3200 && a.wall_2d_cells > 0) {
      complete_ge_3200.push_back(&a);
    }
  }
  for (size_t i = 0; i + 5 < complete_ge_3200.size(); ++i) {
    int64_t r_lo = complete_ge_3200[i]->r_min;
    int64_t r_hi_min = complete_ge_3200[i + 5]->r_min;
    int64_t r_hi_max = complete_ge_3200[i + 5]->r_max;
    double d_win = FitAnnuliDimensionRange(res.dyadic_annuli, r_lo, r_hi_min);
    out.six_annuli_windows.push_back({{r_lo, r_hi_max}, d_win});
  }

  std::ostringstream oss;
  oss << std::fixed << std::setprecision(3);
  // Each fit is labeled with the window it actually used ("partial" when
  // max_k cuts the nominal window short, "n/a" with fewer than two points).
  oss << "Exponent & Fit Summary (§6.1, §S4; max_k = " << res.max_k << "):\n"
      << DFitLine(res.dyadic_annuli, 100, 12800, "D (100 <= r <= 12,800)",
                  out.d_fit_100_12800)
      << "  - D (3,200 <= r <= max_k):     " << out.d_fit_3200_max << "\n"
      << DFitLine(res.dyadic_annuli, 6400, 25600, "D (6,400 <= r <= 25,600)",
                  out.d_fit_6400_25600)
      << DFitLine(res.dyadic_annuli, 51200, 409600,
                  "D (51,200 <= r <= 409,600)", out.d_fit_51200_409600);
  if (res.max_k > 1000000) {
    oss << DFitLine(res.dyadic_annuli, 409600, 3276800,
                    "D (409,600 <= r <= 3,276,800)", out.d_fit_409600_3276800);
  }
  oss << RunExpLine(res.sampled_shells, 10000, 100000,
                    "Run exponent (10^4..10^5)", out.run_exp_1e4_1e5)
      << RunExpLine(res.sampled_shells, 100000, 1000000,
                    "Run exponent (10^5..10^6)", out.run_exp_1e5_1e6);
  if (res.max_k > 1000000) {
    oss << RunExpLine(res.sampled_shells, 1000000, 10000000,
                      "Run exponent (10^6..10^7)", out.run_exp_1e6_1e7);
  }
  if (!out.six_annuli_windows.empty()) {
    oss << "  - Full-turn 6-annuli windowed D fits (r >= 3,200):";
    for (const auto& [rng, d_val] : out.six_annuli_windows) {
      oss << " [" << rng.first << ", " << rng.second << ")=" << d_val;
    }
    oss << "\n";
  }
  if (!loc_d_y.empty()) {
    // The window actually covered: r = 6,400 .. 409,600 needs max_k >= 819,200.
    int64_t loc_r_lo = -1, loc_r_hi = -1;
    for (const LocalExponentPoint& pt : out.local_points) {
      if (pt.r < 6400 || pt.r > 409600) continue;
      if (loc_r_lo < 0) loc_r_lo = pt.r;
      loc_r_hi = pt.r;
    }
    const std::string loc_window =
        (loc_r_lo == 6400 && loc_r_hi == 409600)
            ? std::string("6,400..409,600")
            : WithThousands(loc_r_lo) + ".." + WithThousands(loc_r_hi) +
                  ", partial, " + std::to_string(loc_d_y.size()) + " point" +
                  (loc_d_y.size() == 1 ? "" : "s");
    oss << "  - Two-point telescoping local D mean (" << loc_window
        << "): " << out.mean_local_d_6400_409600 << " +/- "
        << out.sd_local_d_6400_409600
        << " (trend: " << out.trend_per_decade_6400_409600 << " +/- "
        << out.trend_se_per_decade_6400_409600 << " per decade)\n";
  }
  if (!out.local_points.empty()) {
    oss << "  - Local exponents (Figure 12): r, w(r/2) %, w(r) %, "
           "local D = 2 + log2(w(r)/w(r/2)), local 1 + alpha (sampled shells "
           "in [r/2, 2r]):\n";
    for (const LocalExponentPoint& pt : out.local_points) {
      oss << "      r = " << std::setw(9) << pt.r << "  "
          << std::setprecision(4) << std::setw(8) << pt.w_prev_pct << "  "
          << std::setw(8) << pt.w_cur_pct << "  " << std::setprecision(3)
          << std::setw(6) << pt.local_d << "  " << std::setw(6)
          << pt.local_run_1_alpha << "\n";
    }
  }
  out.report = oss.str();
  return out;
}

std::string FormatExtraFitWindows(
    const AnalysisResult& res,
    const std::vector<std::pair<int64_t, int64_t>>& windows) {
  std::ostringstream oss;
  if (windows.empty()) return "";
  oss << "Extra fit windows (--extra_fit_windows):\n";
  for (const auto& [lo, hi] : windows) {
    const std::string range =
        WithThousands(lo) + " <= r <= " + WithThousands(hi);
    oss << DFitLine(res.dyadic_annuli, lo, hi, "D (" + range + ")",
                    FitAnnuliDimensionRange(res.dyadic_annuli, lo, hi))
        << RunExpLine(res.sampled_shells, lo, hi,
                      "Run exponent (" + WithThousands(lo) + ".." +
                          WithThousands(hi) + ")",
                      FitRunExponentRange(res.sampled_shells, lo, hi));
  }
  return oss.str();
}

P4AdvanceSummary SummarizeP4Advance(const AnalysisResult& res, int64_t k_lo,
                                    int64_t k_hi) {
  P4AdvanceSummary out;
  const std::vector<P4ShellArcStats>& sh = res.p4_summary.shells;
  double sum_abs = 0.0, sum_signed = 0.0;
  double sum_between = 0.0, sum_between_abs = 0.0;
  int between = 0;
  std::vector<double> between_disps;
  for (size_t i = 1; i < sh.size(); ++i) {
    const P4ShellArcStats& cur = sh[i];
    const P4ShellArcStats& prev = sh[i - 1];
    if (cur.k < k_lo || cur.k > k_hi) continue;
    if (prev.k != cur.k - 1 || prev.merged_runs != 2 || cur.merged_runs != 2) {
      continue;
    }
    ++out.steps;
    const double adv = 0.5 * (cur.disp_black + cur.disp_red);
    sum_abs += 0.5 * (std::abs(cur.disp_black) + std::abs(cur.disp_red));
    sum_signed += adv;
    if (cur.is_jump_slip) {
      ++out.jumps;
    } else {
      ++between;
      sum_between += adv;
      sum_between_abs +=
          0.5 * (std::abs(cur.disp_black) + std::abs(cur.disp_red));
      between_disps.push_back(cur.disp_black);
      between_disps.push_back(cur.disp_red);
    }
  }
  if (out.steps > 0) {
    out.mean_abs_advance = sum_abs / out.steps;
    out.mean_signed_advance = sum_signed / out.steps;
  }
  if (between > 0) {
    out.mean_signed_between_jumps = sum_between / between;
    out.mean_abs_between_jumps = sum_between_abs / between;
    const double dir = (out.mean_signed_between_jumps >= 0.0) ? 1.0 : -1.0;
    int backward = 0, zero = 0;
    for (double d : between_disps) {
      if (d * dir < 0.0) ++backward;
      if (d == 0.0) ++zero;
    }
    out.backward_share_between_jumps =
        static_cast<double>(backward) /
        static_cast<double>(between_disps.size());
    out.zero_share_between_jumps =
        static_cast<double>(zero) / static_cast<double>(between_disps.size());
  }
  std::set<int64_t> sampled;
  for (const ShellBandStats& st : res.sampled_shells) sampled.insert(st.k);
  int64_t all_from = 0;
  for (const P4ShellArcStats& st : sh) {
    if (sampled.count(st.k) == 0) continue;
    if (st.k >= 56000) ++out.sampled_ge_56000;
    if (st.raw_runs == 2) {
      if (all_from == 0) all_from = st.k;
      if (out.first_sampled_2_run_shell == 0 && st.k > k_hi) {
        out.first_sampled_2_run_shell = st.k;
      }
    } else {
      all_from = 0;
    }
  }
  out.first_sampled_shell_all_2_runs_from = all_from;
  return out;
}

// =============================================================================
// Scale-Invariance Scanner (§5.4, §S1), Diagonal Continuity (§S1; used in §S3),
// Half-Turn Antisymmetry (§S9)
// =============================================================================

ScaleInvarianceScanResult ScanScaleInvariance(const CropWindow& board,
                                              int64_t r_min, int64_t r_max,
                                              double lam_min, double lam_max,
                                              double lam_step,
                                              double extra_lam) {
  ScaleInvarianceScanResult res{};
  if (!board.enabled() || board.pixels.empty()) return res;
  const int64_t w = board.width();
  const int64_t board_r =
      std::min({-board.x_min, board.x_max, -board.y_min, board.y_max});

  struct CellPt {
    int64_t x;
    int64_t y;
    int64_t r;
    uint8_t c;
  };
  std::vector<CellPt> inner_cells;
  int64_t max_collect_r =
      (r_max > 0)
          ? std::min(r_max, board_r)
          : std::min<int64_t>(
                board_r, static_cast<int64_t>(std::ceil((-r_max) / lam_min)));
  for (int64_t y = -max_collect_r; y <= max_collect_r; ++y) {
    for (int64_t x = -max_collect_r; x <= max_collect_r; ++x) {
      int64_t r = std::max(std::abs(x), std::abs(y));
      if (r < r_min || r > max_collect_r) continue;
      uint8_t c = board.pixels[(board.y_max - y) * w + (x - board.x_min)];
      if (c == 1 || c == 2) {
        inner_cells.push_back({x, y, r, c});
      }
    }
  }

  std::vector<double> lambdas;
  if (lam_step < 0.0) {
    // Legacy two-step grid (lam_step < 0) of the earlier §5.4 survey: step
    // 0.02 on [1.25, 4.00) and step 0.05 on [4.00, 12.00]:
    for (int step = 0;; ++step) {
      double lam = lam_min + step * 0.02;
      if (lam >= std::min(4.0, lam_max) - 1e-9) break;
      lambdas.push_back(lam);
    }
    if (lam_max >= 4.0 - 1e-9) {
      double start_hi = std::max(4.0, lam_min);
      for (int step = 0;; ++step) {
        double lam = start_hi + step * 0.05;
        if (lam > lam_max + 1e-9) break;
        lambdas.push_back(lam);
      }
    }
  } else {
    for (int step = 0;; ++step) {
      double lam = lam_min + step * lam_step;
      if (lam > lam_max + 1e-9) break;
      lambdas.push_back(lam);
    }
  }
  if (extra_lam > 1.0) {
    lambdas.push_back(extra_lam);
    std::sort(lambdas.begin(), lambdas.end());
  }

  std::vector<double> agree_grid[4];
  // Cells whose image falls outside the crop, per map and lambda (skipped).
  std::vector<int64_t> outside_grid[4];
  int64_t scanned_cells_at_best[4] = {0, 0, 0, 0};
  int64_t outside_cells_at_best[4] = {0, 0, 0, 0};
  for (int m = 0; m < 4; ++m) {
    agree_grid[m].resize(lambdas.size(), 0.0);
    outside_grid[m].resize(lambdas.size(), 0);
    for (size_t li = 0; li < lambdas.size(); ++li) {
      double lam = lambdas[li];
      int64_t eff_r_max =
          (r_max > 0) ? r_max
                      : static_cast<int64_t>(std::floor((-r_max) / lam));
      int64_t match = 0, total = 0;
      for (const CellPt& pt : inner_cells) {
        if (pt.r > eff_r_max) continue;
        double fx = 0.0, fy = 0.0;
        if (m == 0) {
          fx = lam * pt.x;
          fy = lam * pt.y;
        } else if (m == 1) {
          // z -> lambda * i * z = (-lambda * y, lambda * x) [ccw]
          fx = -lam * pt.y;
          fy = lam * pt.x;
        } else if (m == 2) {
          fx = -lam * pt.x;
          fy = -lam * pt.y;
        } else {
          // z -> lambda * (-i) * z = (lambda * y, -lambda * x) [cw]
          fx = lam * pt.y;
          fy = -lam * pt.x;
        }
        int64_t wx = std::llround(fx);
        int64_t wy = std::llround(fy);
        if (wx < board.x_min || wx > board.x_max || wy < board.y_min ||
            wy > board.y_max) {
          ++outside_grid[m][li];
          continue;
        }
        uint8_t wc = board.pixels[(board.y_max - wy) * w + (wx - board.x_min)];
        if (wc == 1 || wc == 2) {
          ++total;
          if (wc == pt.c) ++match;
        }
      }
      double ag = (total > 0) ? (static_cast<double>(match) / total) : 0.0;
      agree_grid[m][li] = ag;
      if (ag > res.best_agree[m]) {
        res.best_agree[m] = ag;
        res.best_lambda[m] = lam;
        outside_cells_at_best[m] = outside_grid[m][li];
        scanned_cells_at_best[m] = total + outside_grid[m][li];
      }
    }
    res.best_lambda_lo[m] = res.best_lambda[m];
    res.best_lambda_hi[m] = res.best_lambda[m];
    for (size_t li = 0; li < lambdas.size(); ++li) {
      if (agree_grid[m][li] >= res.best_agree[m] - 0.02) {
        res.best_lambda_lo[m] = std::min(res.best_lambda_lo[m], lambdas[li]);
        res.best_lambda_hi[m] = std::max(res.best_lambda_hi[m], lambdas[li]);
      }
    }
  }

  res.best_m = 0;
  for (int m = 1; m < 4; ++m) {
    if (res.best_agree[m] > res.best_agree[res.best_m]) res.best_m = m;
  }
  res.lambdas = lambdas;
  for (int m = 0; m < 4; ++m) res.agree_curve[m] = agree_grid[m];
  if (!inner_cells.empty()) {
    int64_t n_red = 0;
    for (const CellPt& pt : inner_cells) n_red += (pt.c == 1) ? 1 : 0;
    const double p_red =
        static_cast<double>(n_red) / static_cast<double>(inner_cells.size());
    res.unrelated_baseline = p_red * p_red + (1.0 - p_red) * (1.0 - p_red);
  }

  // Also compute Figure 6(b) preimage agreement at lambda = 2.54 (ccw, z / (lam
  // * i)):
  if (board_r >= 200) {
    const double lam_fig6 = 2.54;
    const int64_t r_fig_max = std::min<int64_t>(10000, board_r);
    int64_t match = 0, total = 0;
    for (int64_t y = -r_fig_max; y <= r_fig_max; ++y) {
      for (int64_t x = -r_fig_max; x <= r_fig_max; ++x) {
        int64_t r = std::max(std::abs(x), std::abs(y));
        if (r < 100 || r > r_fig_max) continue;
        uint8_t c = board.pixels[(board.y_max - y) * w + (x - board.x_min)];
        if (c == 0) continue;
        // Preimage of (x, y) under z -> lam * i * z is (y / lam, -x / lam):
        int64_t px = std::llround(static_cast<double>(y) / lam_fig6);
        int64_t py = std::llround(static_cast<double>(-x) / lam_fig6);
        if (px < board.x_min || px > board.x_max || py < board.y_min ||
            py > board.y_max) {
          continue;
        }
        uint8_t pc = board.pixels[(board.y_max - py) * w + (px - board.x_min)];
        if (pc != 0) {
          ++total;
          if (pc == c) ++match;
        }
      }
    }
    if (total > 0) {
      res.fig6b_preimage_agree = static_cast<double>(match) / total;
    }
  }

  std::ostringstream oss;
  oss << std::fixed << std::setprecision(3);
  const char* kMapNames[4] = {"m=0 (dilation)", "m=1 (ccw quarter-turn)",
                              "m=2 (half-turn)", "m=3 (cw quarter-turn)"};
  oss << "Scale-Invariance Scan (r in [" << r_min << ", " << r_max << "]):\n";
  for (int m = 0; m < 4; ++m) {
    oss << "  - " << kMapNames[m] << ": best lambda = " << res.best_lambda[m]
        << " (2pt range [" << res.best_lambda_lo[m] << ", "
        << res.best_lambda_hi[m]
        << "]), agreement = " << (100.0 * res.best_agree[m]) << "%\n";
  }
  if (res.fig6b_preimage_agree > 0.0) {
    oss << "  - Fig 6(b) preimage agreement (lambda=2.54, 100 <= r <= "
        << std::min<int64_t>(10000, board_r)
        << "): " << (100.0 * res.fig6b_preimage_agree) << "%\n";
  }
  for (int m = 0; m < 4; ++m) {
    if (outside_cells_at_best[m] > 0) {
      oss << "  - Warning: at the best lambda of " << kMapNames[m] << ", "
          << outside_cells_at_best[m] << " of " << scanned_cells_at_best[m]
          << " images fall outside the crop and are left out of the "
             "agreement (enlarge --crop_box or lower --scan_r_max)\n";
    }
  }
  if (res.unrelated_baseline > 0.0) {
    oss << "  - Agreement expected for unrelated cells (p_red^2 + p_black^2 "
           "of the scanned cells): "
        << (100.0 * res.unrelated_baseline) << "%\n";
  }
  res.report = oss.str();
  return res;
}

namespace {

const char* const kScaleMapNames[4] = {"dilation", "ccw quarter turn",
                                       "half turn", "cw quarter turn"};

}  // namespace

ScaleGenerator ScoreScaleGenerator(const ScaleInvarianceScanResult& scan,
                                   const GeneratorScoringOptions& opts) {
  ScaleGenerator gen;
  const std::vector<double>& lam = scan.lambdas;
  const size_t n = lam.size();
  if (n == 0) return gen;
  struct Candidate {
    int m;
    size_t i;
    bool flat;
    double lo;
    double hi;
  };
  std::vector<Candidate> cands;
  for (int m = 0; m < 4; ++m) {
    const std::vector<double>& a = scan.agree_curve[m];
    if (a.size() != n) continue;
    // A map whose global maximum reaches min_agree on a plateau (>= max -
    // 0.02) spanning a factor >= flat_ratio is flat: lambda undetermined, and
    // no candidate is taken on that plateau.
    size_t g_lo = 0, g_hi = 0;
    {
      size_t best_i = 0;
      for (size_t i = 1; i < n; ++i) {
        if (a[i] > a[best_i]) best_i = i;
      }
      g_lo = g_hi = best_i;
      while (g_lo > 0 && a[g_lo - 1] >= a[best_i] - 0.02) --g_lo;
      while (g_hi + 1 < n && a[g_hi + 1] >= a[best_i] - 0.02) ++g_hi;
      if (a[best_i] >= opts.min_agree &&
          lam[g_hi] >= opts.flat_ratio * lam[g_lo] - 1e-12) {
        gen.flat[m] = true;
        gen.flat_lo[m] = lam[g_lo];
        gen.flat_hi[m] = lam[g_hi];
      }
    }
    for (size_t i = 0; i < n; ++i) {
      if (a[i] < opts.min_agree) continue;
      if (gen.flat[m] && i >= g_lo && i <= g_hi) continue;
      if (m == 0 && lam[i] < opts.dilation_min_lambda - 1e-9) continue;
      bool is_max = true;
      for (size_t j = 0; j < n && is_max; ++j) {
        if (j == i) continue;
        if (lam[j] < lam[i] / opts.peak_window - 1e-12 ||
            lam[j] > lam[i] * opts.peak_window + 1e-12) {
          continue;
        }
        // The first grid point of a plateau is the peak.
        if (a[j] > a[i] || (a[j] == a[i] && j < i)) is_max = false;
      }
      if (!is_max) continue;
      size_t lo = i, hi = i;
      while (lo > 0 && a[lo - 1] >= a[i] - 0.02) --lo;
      while (hi + 1 < n && a[hi + 1] >= a[i] - 0.02) ++hi;
      const bool flat = lam[hi] >= opts.flat_ratio * lam[lo] - 1e-12;
      cands.push_back({m, i, flat, lam[lo], lam[hi]});
      if (flat && !gen.flat[m]) {
        gen.flat[m] = true;
        gen.flat_lo[m] = lam[lo];
        gen.flat_hi[m] = lam[hi];
      }
    }
    // A candidate that lies inside a flat plateau of its map (of another
    // candidate, or of the global maximum) is flat too, even if its own
    // plateau, measured from its slightly higher agreement, is narrower.
    // The recorded flat plateau of the map is used, so the plateau of a sharp
    // global maximum does not count as flat just because some other
    // candidate of the map is flat.
    std::vector<std::pair<double, double>> flat_ranges;
    if (gen.flat[m]) flat_ranges.push_back({gen.flat_lo[m], gen.flat_hi[m]});
    for (const Candidate& c : cands) {
      if (c.m == m && c.flat) flat_ranges.push_back({c.lo, c.hi});
    }
    for (Candidate& c : cands) {
      if (c.m != m || c.flat) continue;
      for (const auto& [f_lo, f_hi] : flat_ranges) {
        if (lam[c.i] >= f_lo - 1e-12 && lam[c.i] <= f_hi + 1e-12) {
          c.flat = true;
          break;
        }
      }
    }
  }
  gen.orbit_required = opts.require_orbit;
  double best_agree = -1.0;
  for (const Candidate& c : cands) {
    if (!c.flat) best_agree = std::max(best_agree, scan.agree_curve[c.m][c.i]);
  }
  const Candidate* best = nullptr;
  for (const Candidate& c : cands) {
    if (c.flat) continue;
    if (scan.agree_curve[c.m][c.i] <
        best_agree - opts.max_gap_to_best - 1e-12) {
      continue;
    }
    if (best == nullptr || lam[c.i] < lam[best->i] - 1e-12 ||
        (std::abs(lam[c.i] - lam[best->i]) <= 1e-12 &&
         scan.agree_curve[c.m][c.i] > scan.agree_curve[best->m][best->i])) {
      best = &c;
    }
  }
  if (best == nullptr) {
    const bool any_flat = gen.flat[0] || gen.flat[1] || gen.flat[2] ||
                          gen.flat[3] || !cands.empty();
    gen.kind = any_flat ? ScaleGeneratorKind::kUndetermined
                        : ScaleGeneratorKind::kNone;
    return gen;
  }
  gen.m = best->m;
  gen.lambda = lam[best->i];
  gen.agree = scan.agree_curve[best->m][best->i];
  gen.kind = (gen.m == 0)   ? ScaleGeneratorKind::kDilation
             : (gen.m == 2) ? ScaleGeneratorKind::kHalfTurn
                            : ScaleGeneratorKind::kQuarterTurn;
  // Predicted orbit images (map, power):
  std::vector<std::pair<int, int>> images;
  if (gen.kind == ScaleGeneratorKind::kQuarterTurn) {
    images = {{2, 2}, {4 - gen.m, 3}, {0, 4}};
  } else if (gen.kind == ScaleGeneratorKind::kHalfTurn) {
    images = {{0, 2}};
  }
  gen.orbit_consistent = true;
  for (const auto& [m, power] : images) {
    ScaleGenerator::OrbitImage img;
    img.m = m;
    img.power = power;
    img.predicted_lambda = std::pow(gen.lambda, power);
    const double tol = opts.orbit_lambda_tol * power;
    img.in_grid = img.predicted_lambda >= lam.front() * (1.0 - tol) &&
                  img.predicted_lambda <= lam.back() * (1.0 + tol);
    if (img.in_grid) {
      img.agree = -1.0;
      for (size_t i = 0; i < n; ++i) {
        if (std::abs(lam[i] / img.predicted_lambda - 1.0) > tol + 1e-12) {
          continue;
        }
        if (scan.agree_curve[m][i] > img.agree) {
          img.agree = scan.agree_curve[m][i];
          img.best_lambda = lam[i];
        }
      }
      if (img.agree < 0.0) {
        img.in_grid = false;
        img.agree = 0.0;
      } else if (img.agree < opts.min_agree - opts.orbit_agree_slack) {
        gen.orbit_consistent = false;
      }
    }
    gen.orbit.push_back(img);
  }
  return gen;
}

std::string FormatScaleGenerator(const ScaleGenerator& gen,
                                 const GeneratorScoringOptions& opts) {
  std::ostringstream oss;
  oss << FormatString(
      "Generator scoring (--scale_scoring=generator): candidates are peaks "
      "with agreement >= %.0f%% (maximum over a factor %.2f in lambda), the "
      "dilation only for lambda >= %.2f; flat if the 2-point plateau spans a "
      "factor >= %.2f; generator = smallest lambda among the candidates "
      "within %.0f points of the best; orbit images within %.0f%% x power in "
      "lambda %s %.0f%%.\n",
      100.0 * opts.min_agree, opts.peak_window, opts.dilation_min_lambda,
      opts.flat_ratio, 100.0 * opts.max_gap_to_best,
      100.0 * opts.orbit_lambda_tol,
      opts.require_orbit ? "must reach" : "are reported against",
      100.0 * (opts.min_agree - opts.orbit_agree_slack));
  for (int m = 0; m < 4; ++m) {
    if (gen.flat[m]) {
      oss << FormatString(
          "  - %s: lambda undetermined (agreement flat over [%.2f, %.2f])\n",
          kScaleMapNames[m], gen.flat_lo[m], gen.flat_hi[m]);
    }
  }
  switch (gen.kind) {
    case ScaleGeneratorKind::kNone:
      oss << "  - Generator: none (no map reaches the minimum agreement)\n";
      return oss.str();
    case ScaleGeneratorKind::kUndetermined:
      oss << "  - Generator: lambda undetermined (only flat agreement "
             "curves reach the minimum agreement)\n";
      return oss.str();
    default:
      break;
  }
  oss << FormatString("  - Generator: %s, lambda = %.2f, agreement = %.1f%%\n",
                      kScaleMapNames[gen.m], gen.lambda, 100.0 * gen.agree);
  for (const ScaleGenerator::OrbitImage& img : gen.orbit) {
    if (!img.in_grid) {
      oss << FormatString(
          "      orbit: %s at lambda^%d = %.2f: outside the grid\n",
          kScaleMapNames[img.m], img.power, img.predicted_lambda);
    } else {
      oss << FormatString(
          "      orbit: %s at lambda^%d = %.2f: best %.1f%% at lambda = %.2f\n",
          kScaleMapNames[img.m], img.power, img.predicted_lambda,
          100.0 * img.agree, img.best_lambda);
    }
  }
  oss << FormatString(
      "  - Orbit %s; quarter-turn spiral under the generator scoring: %s%s\n",
      gen.orbit.empty() || gen.orbit_checked()
          ? (gen.orbit_consistent ? "consistent" : "inconsistent")
          : "not checked (every image lies outside the grid)",
      gen.quarter_turn_spiral() ? "yes" : "no",
      gen.quarter_turn_spiral() ? (gen.m == 1 ? " (ccw)" : " (cw)") : "");
  return oss.str();
}

std::vector<std::pair<int64_t, double>> ScanBandPreimageOptima(
    const CropWindow& board, int64_t max_k, double lam_lo, double lam_hi,
    double lam_step) {
  std::vector<std::pair<int64_t, double>> out;
  if (!board.enabled() || board.pixels.empty()) return out;
  const int64_t w = board.width();
  // Only annuli [r, 2r) that lie entirely inside the crop window are scanned
  // (|x|, |y| <= 2r - 1 <= board_r); out-of-window cells are skipped as a
  // second guard.
  const int64_t board_r =
      std::min({-board.x_min, board.x_max, -board.y_min, board.y_max});
  for (int64_t r = 100; 2 * r <= max_k && 2 * r - 1 <= board_r; r *= 2) {
    int64_t stride = std::max<int64_t>(1, r / 150);
    double best_lam = 0.0;
    double best_ag = -1.0;
    const int n_steps =
        static_cast<int>(std::floor((lam_hi - lam_lo) / lam_step + 1e-9));
    for (int step = 0; step <= n_steps; ++step) {
      double lam = lam_lo + lam_step * step;
      int64_t match = 0, total = 0;
      for (int64_t y = -2 * r + 1; y <= 2 * r - 1; y += stride) {
        if (y < board.y_min || y > board.y_max) continue;
        for (int64_t x = -2 * r + 1; x <= 2 * r - 1; x += stride) {
          if (x < board.x_min || x > board.x_max) continue;
          int64_t rad = std::max(std::abs(x), std::abs(y));
          if (rad < r || rad >= 2 * r) continue;
          uint8_t c = board.pixels[(board.y_max - y) * w + (x - board.x_min)];
          if (c == 0) continue;
          int64_t px = std::llround(static_cast<double>(y) / lam);
          int64_t py = std::llround(static_cast<double>(-x) / lam);
          if (px < board.x_min || px > board.x_max || py < board.y_min ||
              py > board.y_max) {
            continue;
          }
          uint8_t pc =
              board.pixels[(board.y_max - py) * w + (px - board.x_min)];
          if (pc != 0) {
            ++total;
            if (pc == c) ++match;
          }
        }
      }
      if (total > 0) {
        double ag = static_cast<double>(match) / total;
        if (ag > best_ag) {
          best_ag = ag;
          best_lam = lam;
        }
      }
    }
    if (best_ag >= 0.0) out.push_back({r, best_lam});  // else nothing compared
  }
  return out;
}

double ComputeDiagonalContinuity(const CropWindow& board, int64_t max_k) {
  if (!board.enabled() || board.pixels.empty() || max_k < 80) return 0.0;
  const int64_t w = board.width();
  auto get_px = [&](int64_t x, int64_t y) -> uint8_t {
    if (x < board.x_min || x > board.x_max || y < board.y_min ||
        y > board.y_max) {
      return 0;
    }
    return board.pixels[(board.y_max - y) * w + (x - board.x_min)];
  };

  int64_t agree = 0, total = 0;
  for (int64_t k = std::max<int64_t>(61, max_k / 4); k <= max_k; ++k) {
    for (int d : {20, 60}) {
      // Corner 0 (NE, (k, k)): end of East (k, k - d) vs start of North (k - d,
      // k)
      uint8_t a0 = get_px(k, k - d), b0 = get_px(k - d, k);
      if (a0 != 0 && b0 != 0) {
        ++total;
        if (a0 == b0) ++agree;
      }
      // Corner 1 (NW, (-k, k)): end of North (-k + d, k) vs start of West (-k,
      // k - d)
      uint8_t a1 = get_px(-k + d, k), b1 = get_px(-k, k - d);
      if (a1 != 0 && b1 != 0) {
        ++total;
        if (a1 == b1) ++agree;
      }
      // Corner 2 (SW, (-k, -k)): end of West (-k, -k + d) vs start of South (-k
      // + d, -k)
      uint8_t a2 = get_px(-k, -k + d), b2 = get_px(-k + d, -k);
      if (a2 != 0 && b2 != 0) {
        ++total;
        if (a2 == b2) ++agree;
      }
      // Corner 3 (SE, (k, -k)): end of South (k - d, -k) vs start of East (k,
      // -k + d)
      uint8_t a3 = get_px(k - d, -k), b3 = get_px(k, -k + d);
      if (a3 != 0 && b3 != 0) {
        ++total;
        if (a3 == b3) ++agree;
      }
    }
  }
  return (total > 0) ? (static_cast<double>(agree) / total) : 0.0;
}

double ComputeHalfTurnAntisymmetry(const CropWindow& board, int64_t radius_k) {
  if (!board.enabled() || board.pixels.empty()) return 0.0;
  const int64_t w = board.width();
  int64_t anti = 0, total = 0;
  for (int64_t y = -radius_k; y <= radius_k; ++y) {
    for (int64_t x = -radius_k; x <= radius_k; ++x) {
      if (x < board.x_min || x > board.x_max || -x < board.x_min ||
          -x > board.x_max || y < board.y_min || y > board.y_max ||
          -y < board.y_min || -y > board.y_max) {
        continue;
      }
      uint8_t c1 = board.pixels[(board.y_max - y) * w + (x - board.x_min)];
      uint8_t c2 = board.pixels[(board.y_max - (-y)) * w + (-x - board.x_min)];
      ++total;
      if ((c1 == 1 && c2 == 2) || (c1 == 2 && c2 == 1)) {
        ++anti;
      }
    }
  }
  return (total > 0) ? (100.0 * static_cast<double>(anti) / total) : 0.0;
}

// =============================================================================
// Lemma 3.1 Locality & Proposition 3.2 Bound Checker (Tables 2 & S5)
// =============================================================================

LocalityCheckResult RunLocalityCheck(int64_t max_k,
                                     const std::vector<Offset>& offsets,
                                     int origin_seed) {
  LocalityCheckResult res{};
  res.min_excess_over_bound = INT64_MAX;
  int d_max = 0;
  bool has_tangential = false;
  for (const Offset& o : offsets) {
    d_max = std::max(d_max, std::max(std::abs(o.fwd), std::abs(o.right)));
    if (o.right == 0) has_tangential = true;
  }

  const int64_t sim_k = max_k + std::max<int64_t>(8, d_max + 2);
  const int64_t visible_n = (2 * max_k + 1) * (2 * max_k + 1);
  const int64_t m_tot = (2 * sim_k + 1) * (2 * sim_k + 1);

  std::vector<Vec2> rot[4];
  for (int d = 0; d < 4; ++d) {
    for (const Offset& o : offsets) {
      rot[d].push_back(RotateOffset(o.fwd, o.right, d));
    }
  }

  std::vector<uint8_t> occ(m_tot, 0);
  std::vector<uint8_t> att_b(m_tot, 0), att_r(m_tot, 0);
  std::vector<int64_t> max_ptr_after_move;
  std::vector<int64_t> min_ptr_after_move;
  std::vector<int64_t> sep_after_move;
  max_ptr_after_move.reserve(visible_n);
  min_ptr_after_move.reserve(visible_n);
  sep_after_move.reserve(visible_n);

  auto place = [&](int64_t n, uint8_t color) {
    occ[n] = color;
    auto& target_att = (color == 1) ? att_b : att_r;
    if (n == 0) {
      if (origin_seed == 4) return;
      for (int d = 0; d < 4; ++d) {
        if (origin_seed != 5 && origin_seed != d) continue;
        for (const Vec2& v : rot[d]) {
          int64_t t = CoordsToSpiralIndex(v.dx, v.dy);
          if (t >= 0 && t < m_tot) target_att[t] = 1;
        }
      }
      return;
    }
    int64_t x, y, k;
    int dir;
    SpiralIndexToCoords(n, x, y, dir, k, origin_seed);
    for (const Vec2& v : rot[dir]) {
      int64_t t = CoordsToSpiralIndex(x + v.dx, y + v.dy);
      if (t >= 0 && t < m_tot) target_att[t] = 1;
    }
  };

  int64_t p_b = -1, p_r = -1;
  while (p_b < visible_n || p_r < visible_n) {
    int64_t n = p_b + 1;
    while (n < m_tot && (occ[n] || att_r[n])) ++n;
    if (n >= m_tot) {
      if (p_r < visible_n) {
        AbortAtBoardEnd("RunLocalityCheck", m_tot, p_r, visible_n);
      }
      break;
    }
    place(n, 1);
    p_b = n;
    max_ptr_after_move.push_back(std::max(p_b, p_r));
    min_ptr_after_move.push_back(std::min(p_b, p_r));
    sep_after_move.push_back(std::abs(p_b - p_r));

    n = p_r + 1;
    while (n < m_tot && (occ[n] || att_b[n])) ++n;
    if (n >= m_tot) {
      if (p_b < visible_n) {
        AbortAtBoardEnd("RunLocalityCheck", m_tot, p_b, visible_n);
      }
      break;
    }
    place(n, 2);
    p_r = n;
    max_ptr_after_move.push_back(std::max(p_b, p_r));
    min_ptr_after_move.push_back(std::min(p_b, p_r));
    sep_after_move.push_back(std::abs(p_b - p_r));
  }

  // Precompute seed targets A(0) for fast lookup on small shells:
  std::set<int64_t> seed_targets;
  if (origin_seed != 4) {
    for (int d = 0; d < 4; ++d) {
      if (origin_seed != 5 && origin_seed != d) continue;
      for (const Vec2& v : rot[d]) {
        seed_targets.insert(CoordsToSpiralIndex(v.dx, v.dy));
      }
    }
  }

  size_t cur_j1 = 0, cur_j2 = 0;
  std::vector<int64_t> att_list;
  att_list.reserve(offsets.size() + 2);

  for (int64_t k = 1; k <= max_k; ++k) {
    int64_t base = (2 * k - 1) * (2 * k - 1);
    for (int e = 0; e < 4; ++e) {
      int64_t side_start = base + 2 * k * e;
      // On the Proposition 3.2 interior (k >= 2*d_max + 2 and |tau| <= k -
      // 2*d_max - 2), every cell within distance d_max of z has the same
      // heading e, so Att(z) = {z - R_e(v) : v in P}, which in spiral indices
      // is a constant shift per (a, b) in P!
      std::vector<int64_t> int_shifts;
      if (k >= 2 * d_max + 2) {
        int_shifts.reserve(offsets.size());
        for (const Offset& o : offsets) {
          int64_t a = o.right;
          int64_t b = o.fwd;
          int64_t kp = k - a;
          int64_t base_kp = (2 * kp - 1) * (2 * kp - 1) + 2 * kp * e;
          int_shifts.push_back((base_kp - a - b) - side_start);
        }
      }

      for (int64_t p = 0; p < 2 * k; ++p) {
        int64_t m = side_start + p;
        int64_t tau = p - k + 1;
        bool in_prop32 =
            (k >= 2 * d_max + 2 && std::abs(tau) <= k - 2 * d_max - 2);

        while (cur_j1 < max_ptr_after_move.size() &&
               max_ptr_after_move[cur_j1] < m) {
          ++cur_j1;
        }
        while (cur_j2 < min_ptr_after_move.size() &&
               min_ptr_after_move[cur_j2] < m) {
          ++cur_j2;
        }

        att_list.clear();
        if (in_prop32) {
          for (int64_t sh : int_shifts) {
            att_list.push_back(m + sh);
          }
        } else {
          int64_t mx, my, mk;
          int mdir;
          SpiralIndexToCoords(m, mx, my, mdir, mk, origin_seed);
          if (seed_targets.count(m)) att_list.push_back(0);
          for (int dx = -d_max; dx <= d_max; ++dx) {
            for (int dy = -d_max; dy <= d_max; ++dy) {
              if (dx == 0 && dy == 0) continue;
              int64_t nx = mx + dx;
              int64_t ny = my + dy;
              if (nx == 0 && ny == 0) continue;
              int64_t n = CoordsToSpiralIndex(nx, ny);
              int64_t tx, ty, tk;
              int ndir;
              SpiralIndexToCoords(n, tx, ty, ndir, tk, origin_seed);
              for (const Vec2& v : rot[ndir]) {
                if (nx + v.dx == mx && ny + v.dy == my) {
                  att_list.push_back(n);
                  break;
                }
              }
            }
          }
        }

        int64_t max_att_minus = -1;
        int64_t min_att_plus = INT64_MAX;
        bool c_has_b = false, c_has_r = false;
        for (int64_t n : att_list) {
          if (n < m) {
            max_att_minus = std::max(max_att_minus, n);
            if (occ[n] == 1) c_has_b = true;
            if (occ[n] == 2) c_has_r = true;
          } else if (n > m) {
            min_att_plus = std::min(min_att_plus, n);
          }
        }
        int64_t delta_minus =
            (max_att_minus < 0) ? INT64_MAX : (m - max_att_minus);
        int64_t delta_plus =
            (min_att_plus == INT64_MAX) ? INT64_MAX : (min_att_plus - m);

        if (in_prop32 && !has_tangential) {
          res.prop32_cells_checked++;
          int64_t bound = 8 * k - 7 - d_max;
          int64_t min_d = std::min(delta_minus, delta_plus);
          if (min_d < bound) res.prop32_bound_violations++;
          if (min_d != INT64_MAX) {
            res.min_excess_over_bound =
                std::min(res.min_excess_over_bound, min_d - bound);
          }
        }

        res.total_cells_checked++;
        int64_t sep_j1 = sep_after_move[cur_j1];
        int64_t sep_j2m1 = (cur_j2 > 0) ? sep_after_move[cur_j2 - 1] : 0;
        if (sep_j1 < delta_minus && sep_j2m1 < delta_plus) {
          res.locality_satisfied++;
          uint8_t pred = 0;
          if (c_has_b && c_has_r) {
            pred = 0;
          } else if (c_has_b) {
            pred = 1;
          } else if (c_has_r) {
            pred = 2;
          } else {
            res.c_empty_among_local++;
            pred = (cur_j1 % 2 == 0) ? 1 : 2;
          }
          if (pred != occ[m]) {
            res.lemma31_disagreements++;
          }
        }
      }
    }
  }
  return res;
}

bool RunFullLocalitySuite(int64_t max_k_override, std::string* report) {
  struct SuiteItem {
    const char* name;
    const char* offsets;
    int seed;
    int64_t default_k;
  };
  const SuiteItem items[] = {
      {"Knight K, A(0)=K", "1:2,1:-2,2:1,2:-1,-1:2,-1:-2,-2:1,-2:-1", 0, 1000},
      {"K_in", "-1:2,-1:-2,-2:1,-2:-1", 4, 1000},
      {"K_out", "1:2,1:-2,2:1,2:-1", 4, 1000},
      {"K_fwd", "1:2,-1:2,2:1,-2:1", 4, 1000},
      {"K_bwd", "1:-2,-1:-2,2:-1,-2:-1", 4, 1000},
      {"P1", "1:3,1:2,-2:1,3:0,3:-1,3:-2,-3:-3,1:-3", 4, 1000},
      {"P2", "1:4,-2:3,1:3,-3:2,-2:1,-2:-4", 4, 1000},
      {"P3 (tangential)", "0:-2,1:-2,-4:-3,1:-3,3:-4", 4, 1000},
      {"P4", "-3:4,1:0,1:-3,-2:-4", 4, 1000},
      {"P5", "4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3", 4, 1000},
      {"P6 (2001^2)", "2:4,1:3,1:2,-4:-1", 4, 1000},
      {"P6 (3001^2)", "2:4,1:3,1:2,-4:-1", 4, 1500},
      {"P6 (6001^2)", "2:4,1:3,1:2,-4:-1", 4, 3000},
      {"P6 (symmetrized, 1601^2)", "2:4,1:3,1:2,-4:-1", 5, 800},
  };

  std::ostringstream oss;
  oss << std::fixed << std::setprecision(2);
  oss << "Lemma 3.1 Locality & Proposition 3.2 Suite (Tables 2 & S5):\n";
  oss << "Piece                        | Board    | Locality % | C=empty % | "
         "Disagree | min(delta - (8k-7-d))\n";
  oss << "---------------------------------------------------------------------"
         "-----------------------------\n";

  bool all_ok = true;
  int64_t sum_checked = 0, sum_local = 0, sum_disagree = 0;
  for (const auto& it : items) {
    int64_t k = (max_k_override > 0) ? max_k_override : it.default_k;
    auto offs = ParseOffsetList(it.offsets, OffsetOrder::kRightFwd);
    LocalityCheckResult r = RunLocalityCheck(k, offs, it.seed);
    sum_checked += r.total_cells_checked;
    sum_local += r.locality_satisfied;
    sum_disagree += r.lemma31_disagreements;
    if (r.lemma31_disagreements != 0 || r.prop32_bound_violations != 0) {
      all_ok = false;
    }
    char line[256];
    std::snprintf(line, sizeof(line),
                  "%-28s | %4lld^2   | %9.2f%% | %8.3f%% | %8lld | %lld\n",
                  it.name, static_cast<long long>(2 * k + 1), r.locality_pct(),
                  r.c_empty_pct(),
                  static_cast<long long>(r.lemma31_disagreements),
                  static_cast<long long>(r.min_excess_over_bound == INT64_MAX
                                             ? -1
                                             : r.min_excess_over_bound));
    oss << line;
  }
  oss << "Total cells checked: " << sum_checked
      << ", satisfying hypothesis: " << sum_local
      << ", Lemma 3.1 disagreements: " << sum_disagree << "\n";
  if (report) *report = oss.str();
  return all_ok;
}

// =============================================================================
// Simulator Cross-Check, Tables S1 & S3, Fig 5(a), Remark 2.4, P5, §5.1
// =============================================================================

namespace {

std::vector<uint8_t> FullBoardSimulate(int64_t max_k,
                                       const std::vector<Offset>& offsets,
                                       int origin_seed,
                                       int64_t* out_max_gap = nullptr,
                                       bool entry_heading_up = false) {
  int64_t d = 0;
  for (const Offset& off : offsets) {
    d = std::max<int64_t>(d, std::max(std::abs(off.fwd), std::abs(off.right)));
  }
  const int64_t sim_k = max_k + std::max<int64_t>(8, d + 2);
  const int64_t visible_n = (2 * max_k + 1) * (2 * max_k + 1);
  const int64_t m = (2 * sim_k + 1) * (2 * sim_k + 1);
  std::vector<uint8_t> occ(m, 0);
  std::vector<uint8_t> att_b(m, 0), att_r(m, 0);
  auto place = [&](int64_t n, uint8_t color) {
    occ[n] = color;
    auto& target_att = (color == 1) ? att_b : att_r;
    if (n == 0) {
      if (origin_seed == 4) return;
      for (int dir = 0; dir < 4; ++dir) {
        if (origin_seed != 5 && origin_seed != dir) continue;
        for (const Offset& off : offsets) {
          Vec2 v = RotateOffset(off.fwd, off.right, dir);
          int64_t t = CoordsToSpiralIndex(v.dx, v.dy);
          if (t >= 0 && t < m) target_att[t] = 1;
        }
      }
      return;
    }
    int64_t x, y, k;
    int dir;
    SpiralIndexToCoords(n, x, y, dir, k, origin_seed, entry_heading_up);
    for (const Offset& off : offsets) {
      Vec2 v = RotateOffset(off.fwd, off.right, dir);
      int64_t t = CoordsToSpiralIndex(x + v.dx, y + v.dy);
      if (t >= 0 && t < m) target_att[t] = 1;
    }
  };
  int64_t p_b = -1, p_r = -1;
  int64_t gap = 0;
  while (p_b < visible_n || p_r < visible_n) {
    int64_t n = p_b + 1;
    while (n < m && (occ[n] || att_r[n])) n++;
    if (n >= m) {
      if (p_r < visible_n)
        AbortAtBoardEnd("FullBoardSimulate", m, p_r, visible_n);
      break;
    }
    place(n, 1);
    p_b = n;
    n = p_r + 1;
    while (n < m && (occ[n] || att_b[n])) n++;
    if (n >= m) {
      if (p_b < visible_n)
        AbortAtBoardEnd("FullBoardSimulate", m, p_b, visible_n);
      break;
    }
    place(n, 2);
    p_r = n;
    if (std::min(p_b, p_r) < visible_n) {
      gap = std::max(gap, std::abs(p_b - p_r));
    }
  }
  if (out_max_gap) *out_max_gap = gap;
  occ.resize(visible_n);
  return occ;
}

struct SectorDensities {
  double global[3] = {0, 0, 0};
  double east[3] = {0, 0, 0};
  double north[3] = {0, 0, 0};
  double west[3] = {0, 0, 0};
  double south[3] = {0, 0, 0};
  int64_t max_gap = 0;
};

SectorDensities ComputeBufferedSectorDensities(const CropWindow& crop,
                                               int64_t max_k, int buffer_b,
                                               int64_t max_gap) {
  SectorDensities sd{};
  sd.max_gap = max_gap;
  const int64_t w = crop.width();
  int64_t g_cnt[3] = {0, 0, 0};
  int64_t sec_cnt[4][3] = {{0}};
  for (int64_t y = -max_k; y <= max_k; ++y) {
    for (int64_t x = -max_k; x <= max_k; ++x) {
      uint8_t c = crop.pixels[(max_k - y) * w + (x + max_k)];
      int ci = (c == 1) ? 0 : (c == 2 ? 1 : 2);
      g_cnt[ci]++;
      if (x - std::abs(y) > buffer_b) sec_cnt[0][ci]++;
      if (y - std::abs(x) > buffer_b) sec_cnt[1][ci]++;
      if (-x - std::abs(y) > buffer_b) sec_cnt[2][ci]++;
      if (-y - std::abs(x) > buffer_b) sec_cnt[3][ci]++;
    }
  }
  int64_t g_tot = g_cnt[0] + g_cnt[1] + g_cnt[2];
  for (int i = 0; i < 3; ++i) sd.global[i] = 100.0 * g_cnt[i] / g_tot;
  double* dst[4] = {sd.east, sd.north, sd.west, sd.south};
  for (int s = 0; s < 4; ++s) {
    int64_t stot = sec_cnt[s][0] + sec_cnt[s][1] + sec_cnt[s][2];
    for (int i = 0; i < 3; ++i) {
      dst[s][i] = stot > 0 ? (100.0 * sec_cnt[s][i] / stot) : 0.0;
    }
  }
  return sd;
}

}  // namespace

bool RunSimulatorVerificationSuite(int64_t cross_check_k, std::string* report) {
  std::ostringstream oss;
  oss << std::fixed << std::setprecision(1);
  bool all_ok = true;

  // 1. Cross-check full-board simulator vs streaming simulator on all 11 pieces
  const char* const kTable1Pieces[][2] = {
      {"Knight K", "1:2,1:-2,2:1,2:-1,-1:2,-1:-2,-2:1,-2:-1"},
      {"K_in", "-1:2,-1:-2,-2:1,-2:-1"},
      {"K_out", "1:2,1:-2,2:1,2:-1"},
      {"K_fwd", "1:2,-1:2,2:1,-2:1"},
      {"K_bwd", "1:-2,-1:-2,2:-1,-2:-1"},
      {"P1", "1:3,1:2,-2:1,3:0,3:-1,3:-2,-3:-3,1:-3"},
      {"P2", "1:4,-2:3,1:3,-3:2,-2:1,-2:-4"},
      {"P3", "0:-2,1:-2,-4:-3,1:-3,3:-4"},
      {"P4", "-3:4,1:0,1:-3,-2:-4"},
      {"P5", "4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3"},
      {"P6", "2:4,1:3,1:2,-4:-1"},
  };
  int64_t total_mismatches = 0;
  for (const auto& item : kTable1Pieces) {
    auto offs = ParseOffsetList(item[1], OffsetOrder::kRightFwd);
    int seed = (std::string(item[0]) == "Knight K") ? 0 : 4;
    CropWindow req{
        -cross_check_k, cross_check_k, -cross_check_k, cross_check_k, {}};
    AnalysisResult stream_res =
        RunStreamingBandAnalysis(cross_check_k, offs, seed, {}, req);
    int64_t ref_gap = 0;
    std::vector<uint8_t> full_res =
        FullBoardSimulate(cross_check_k, offs, seed, &ref_gap);
    if (stream_res.max_pointer_gap != ref_gap) all_ok = false;
    int64_t w = stream_res.crop.width();
    for (int64_t y = -cross_check_k; y <= cross_check_k; ++y) {
      for (int64_t x = -cross_check_k; x <= cross_check_k; ++x) {
        uint8_t c_s =
            stream_res.crop
                .pixels[(cross_check_k - y) * w + (x + cross_check_k)];
        uint8_t c_f = full_res[CoordsToSpiralIndex(x, y)];
        if (c_s != c_f) ++total_mismatches;
      }
    }
  }
  if (total_mismatches != 0) all_ok = false;
  oss << "Cell-by-cell cross-check (11 pieces of Table 1 at k=" << cross_check_k
      << "): mismatches = " << total_mismatches << " ("
      << (total_mismatches == 0 ? "PASS" : "FAIL") << ")\n";

  // 2. Table S3 (N = 501^2, k = 250, buffer b = 5)
  oss << "\nTable S3 Buffered Sector Densities (b=5, N=501^2):\n";
  for (int i = 0; i < 5; ++i) {
    auto offs = ParseOffsetList(kTable1Pieces[i][1], OffsetOrder::kRightFwd);
    int seed = (i == 0) ? 0 : 4;
    CropWindow req{-250, 250, -250, 250, {}};
    AnalysisResult r = RunStreamingBandAnalysis(250, offs, seed, {}, req);
    SectorDensities sd =
        ComputeBufferedSectorDensities(r.crop, 250, 5, r.max_pointer_gap);
    oss << "  - " << kTable1Pieces[i][0] << ": Global=(" << sd.global[0] << ","
        << sd.global[1] << "," << sd.global[2] << "), QE=(" << sd.east[0] << ","
        << sd.east[1] << "," << sd.east[2] << "), QN=(" << sd.north[0] << ","
        << sd.north[1] << "," << sd.north[2] << "), QW=(" << sd.west[0] << ","
        << sd.west[1] << "," << sd.west[2] << "), QS=(" << sd.south[0] << ","
        << sd.south[1] << "," << sd.south[2] << "), max_gap=" << sd.max_gap
        << "\n";
  }

  // 3. Table S1 (directional seeds at N = 501^2)
  oss << "\nTable S1 Directional-Seed Buffered Sector Densities (b=5, "
         "N=501^2):\n";
  const auto kout_offs =
      ParseOffsetList("1:2,1:-2,2:1,2:-1", OffsetOrder::kRightFwd);
  const auto kfwd_offs =
      ParseOffsetList("1:2,-1:2,2:1,-2:1", OffsetOrder::kRightFwd);
  for (auto [name, offs, seed] :
       std::vector<std::tuple<const char*, std::vector<Offset>, int>>{
           {"K_out, (0,1)", kout_offs, 1},
           {"K_out, (1,0)", kout_offs, 0},
           {"K_out, (-1,0)", kout_offs, 2},
           {"K_out, (0,-1)", kout_offs, 3},
           {"K_fwd, (0,1)", kfwd_offs, 1},
           {"K_fwd, (1,0)", kfwd_offs, 0}}) {
    CropWindow req{-250, 250, -250, 250, {}};
    AnalysisResult r = RunStreamingBandAnalysis(250, offs, seed, {}, req);
    SectorDensities sd =
        ComputeBufferedSectorDensities(r.crop, 250, 5, r.max_pointer_gap);
    oss << "  - " << name << ": QE=(" << sd.east[0] << "," << sd.east[1] << ","
        << sd.east[2] << "), QN=(" << sd.north[0] << "," << sd.north[1] << ","
        << sd.north[2] << "), QW=(" << sd.west[0] << "," << sd.west[1] << ","
        << sd.west[2] << "), QS=(" << sd.south[0] << "," << sd.south[1] << ","
        << sd.south[2] << ")\n";
  }

  // 4. Remark 2.4: {(-2, -1)} under null seed alternates strictly from index 16
  {
    const auto rem_offs = ParseOffsetList("-2:-1", OffsetOrder::kRightFwd);
    std::vector<uint8_t> cols = FullBoardSimulate(30, rem_offs, 4);
    bool alt_from_16 =
        (cols[16] != 0 && (cols[15] == 0 || cols[15] == cols[16]));
    for (size_t n = 17; n < cols.size(); ++n) {
      if (cols[n] == 0 || cols[n] == cols[n - 1]) alt_from_16 = false;
    }
    if (!alt_from_16) all_ok = false;
    oss << "Remark 2.4 {(-2,-1)} alternates strictly from index 16 on: "
        << (alt_from_16 ? "PASS" : "FAIL") << "\n";
  }

  // 5. P5 equality rounds r_t - b_t = Lambda(b_t) up to 1501^2 (k = 750)
  {
    const auto p5 = ParseOffsetList(
        "4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3", OffsetOrder::kRightFwd);
    const int64_t max_k = 750;
    const int64_t sim_k = max_k + 8;
    const int64_t vis_n = (2 * max_k + 1) * (2 * max_k + 1);
    const int64_t m = (2 * sim_k + 1) * (2 * sim_k + 1);
    std::vector<uint8_t> occ(m, 0), att_b(m, 0), att_r(m, 0);
    auto place = [&](int64_t n, uint8_t col) {
      occ[n] = col;
      if (n == 0) return;
      int64_t x, y, k;
      int dir;
      SpiralIndexToCoords(n, x, y, dir, k, 4);
      auto& ta = (col == 1) ? att_b : att_r;
      for (const Offset& o : p5) {
        Vec2 v = RotateOffset(o.fwd, o.right, dir);
        int64_t t = CoordsToSpiralIndex(x + v.dx, y + v.dy);
        if (t >= 0 && t < m) ta[t] = 1;
      }
    };
    int64_t p_b = -1, p_r = -1;
    int64_t round_t = 0;
    int eq_rounds = 0;
    int64_t first_eq_t = -1;
    int64_t first_eq_b = -1;
    while (p_b < vis_n || p_r < vis_n) {
      int64_t n = p_b + 1;
      while (n < m && (occ[n] || att_r[n])) ++n;
      if (n >= m) {
        all_ok = false;
        break;
      }
      place(n, 1);
      p_b = n;
      n = p_r + 1;
      while (n < m && (occ[n] || att_b[n])) ++n;
      if (n >= m) {
        all_ok = false;
        break;
      }
      place(n, 2);
      p_r = n;
      if (std::min(p_b, p_r) < vis_n) {
        int64_t kb = FastShellOfIndex(p_b);
        int64_t lambda_bt = 4 * 4 * (2 * kb + 4 + 1) + 1;
        if (p_r - p_b == lambda_bt) {
          ++eq_rounds;
          if (first_eq_t < 0) {
            first_eq_t = round_t;
            first_eq_b = p_b;
          }
        }
      }
      ++round_t;
    }
    // Cell of b_t at the first equality round: expected (-76, -149), on the
    // south side of shell 149.
    int64_t bx = 0, by = 0, bk = 0;
    int bdir = 0;
    if (first_eq_b >= 0) SpiralIndexToCoords(first_eq_b, bx, by, bdir, bk, 4);
    // Side of the cell: east x = k (entry cell included), north y = k,
    // west x = -k, south y = -k.
    const char* bside = (bx == bk && by > -bk)   ? "east"
                        : (by == bk && bx < bk)  ? "north"
                        : (bx == -bk && by < bk) ? "west"
                                                 : "south";
    const bool first_cell_ok = (first_eq_b >= 0 && bx == -76 && by == -149 &&
                                bk == 149 && std::string(bside) == "south");
    const bool p5_ok =
        (eq_rounds == 1912 && first_eq_t == 39516 && first_cell_ok);
    if (!p5_ok) all_ok = false;
    oss << "P5 Lemma 2.3 equality r_t - b_t = Lambda(b_t) up to 1501^2: "
        << eq_rounds << " rounds, first at t = " << first_eq_t
        << " with b_t = " << first_eq_b << " at (" << bx << ", " << by
        << "), shell " << bk << ", " << bside
        << " side (expected 1912 rounds, t = 39516, (-76, -149) on the south "
           "side of shell 149) ("
        << (p5_ok ? "PASS" : "FAIL") << ")\n";
  }

  // 6. §5.1 Counterexample: P = {(-1,0),(-1,-1),(-2,0),(-2,3)} with symmetrized
  // seed has Black cells at (k, -k+7), (k, -k+8), (k, -k+9) for every k >= 10.
  {
    const auto ce_offs =
        ParseOffsetList("-1:0,-1:-1,-2:0,-2:3", OffsetOrder::kRightFwd);
    CropWindow req{-80, 80, -80, 80, {}};
    AnalysisResult r = RunStreamingBandAnalysis(80, ce_offs, 5, {}, req);
    int64_t w = r.crop.width();
    bool ce_ok = true;
    for (int64_t k = 10; k <= 80; ++k) {
      for (int dy : {7, 8, 9}) {
        uint8_t c = r.crop.pixels[(80 - (-k + dy)) * w + (k + 80)];
        if (c != 1) ce_ok = false;
      }
    }
    if (!ce_ok) all_ok = false;
    oss << "Section 5.1 counterexample (k=10..80, symmetrized seed): "
        << (ce_ok ? "PASS" : "FAIL") << "\n";
  }

  // 7. §S2 Equivariant K_fwd (entry_heading_up = true): QE 100% Black, QW 100%
  // Red
  {
    CropWindow req{-150, 150, -150, 150, {}};
    TrackingOptions topts{};
    topts.entry_heading_up = true;
    AnalysisResult r =
        RunStreamingBandAnalysis(150, kfwd_offs, 4, {}, req, topts);
    SectorDensities sd =
        ComputeBufferedSectorDensities(r.crop, 150, 5, r.max_pointer_gap);
    bool eq_ok = (sd.east[0] > 99.9 && sd.west[1] > 99.9);
    if (!eq_ok) all_ok = false;
    oss << "Section S2 equivariant K_fwd (entry_heading_up): QE Black="
        << sd.east[0] << "%, QW Red=" << sd.west[1] << "% ("
        << (eq_ok ? "PASS" : "FAIL") << ")\n";
  }

  if (report) *report = oss.str();
  return all_ok;
}

// =============================================================================
// K_out Crystal Checker (Tables 4 & S4) and Corner-Signature Periodicity
// =============================================================================

namespace {

// §S2: the K_out crystals on the lattice <(3, 3), (3, -3)> under the
// directional seeds (0, 1) (origin_seed 1) and (-1, 0) (origin_seed 2) on the
// board N = 1001^2 (k <= 500). A region is a half-sector (sector E, N, W or S,
// split by the sign of the tangential coordinate) restricted to
// 60 <= max(|x|, |y|) <= 490 and to the cells farther than 8 from the
// diagonals and from the axis. In each region the check counts the pairs of
// cells p, p + (3, 3) and p, p + (3, -3) in the region with different states
// (0 expected) and the B / R / G counts of every complete aligned 6 x 6 block
// in the region (a 6 x 6 block is two period cells of the lattice, so every
// block must hold exactly 36 times the shares). Returns true if every region
// passes.
bool CheckKoutSeedCrystals(std::ostringstream* oss) {
  const auto kout =
      ParseOffsetList("1:2,1:-2,2:1,2:-1", OffsetOrder::kRightFwd);
  constexpr int64_t kK = 500;
  constexpr int64_t kRMin = 60;
  constexpr int64_t kRMax = 490;
  constexpr int64_t kBuffer = 8;
  struct Region {
    int origin_seed;   // 1 = seed (0, 1), 2 = seed (-1, 0)
    const char* seed;  // as printed
    int sector;        // 0 = E, 1 = N, 2 = W, 3 = S
    int half;          // -1: tangential coordinate < 0, +1: > 0, 0: both
    const char* name;
    int shares36[3];     // expected B, R, G counts per 6 x 6 block
    const char* shares;  // as printed
  };
  const Region kRegions[] = {
      {1, "(0, 1)", 1, 0, "QN", {2, 26, 8}, "(1/18, 13/18, 2/9)"},
      {1, "(0, 1)", 0, 1, "QE, y > 0", {4, 20, 12}, "(1/9, 5/9, 1/3)"},
      {2, "(-1, 0)", 2, 0, "QW", {2, 26, 8}, "(1/18, 13/18, 2/9)"},
      {2, "(-1, 0)", 1, 0, "QN", {4, 20, 12}, "(1/9, 5/9, 1/3)"},
      {2, "(-1, 0)", 0, 1, "QE, y > 0", {10, 10, 16}, "(5/18, 5/18, 4/9)"},
  };
  *oss << "  - Section S2 K_out crystals on <(3,3),(3,-3)> under the seeds "
          "(0, 1) and (-1, 0), N = 1001^2\n"
       << "    (half-sectors, 60 <= max(|x|,|y|) <= 490, farther than "
       << kBuffer
       << " from the diagonals and the axis; shares (B, R, G) from the "
          "complete aligned 6 x 6 blocks = 2 period cells):\n";
  bool all_ok = true;
  for (int origin_seed : {1, 2}) {
    CropWindow req{-kK, kK, -kK, kK, {}};
    const AnalysisResult res =
        RunStreamingBandAnalysis(kK, kout, origin_seed, {kK}, req);
    const int64_t w = res.crop.width();
    auto color = [&](int64_t x, int64_t y) {
      return res.crop.pixels[(kK - y) * w + (x + kK)];
    };
    for (const Region& rg : kRegions) {
      if (rg.origin_seed != origin_seed) continue;
      auto in_region = [&](int64_t x, int64_t y) {
        const int64_t ax = std::abs(x);
        const int64_t ay = std::abs(y);
        if (ax == ay) return false;
        int sector;
        int64_t t, rad;
        if (ax > ay) {
          sector = (x > 0) ? 0 : 2;
          t = y;
          rad = ax;
        } else {
          sector = (y > 0) ? 1 : 3;
          t = x;
          rad = ay;
        }
        if (sector != rg.sector || rad < kRMin || rad > kRMax) return false;
        if (std::abs(ax - ay) <= kBuffer || std::abs(t) <= kBuffer) {
          return false;
        }
        return rg.half == 0 || (rg.half > 0) == (t > 0);
      };
      int64_t cells = 0, pairs = 0, lattice_violations = 0;
      int64_t total[3] = {0, 0, 0};  // B, R, G
      for (int64_t y = -kRMax; y <= kRMax; ++y) {
        for (int64_t x = -kRMax; x <= kRMax; ++x) {
          if (!in_region(x, y)) continue;
          const uint8_t c = color(x, y);
          ++cells;
          for (int64_t dy : {3, -3}) {
            if (!in_region(x + 3, y + dy)) continue;
            ++pairs;
            if (color(x + 3, y + dy) != c) ++lattice_violations;
          }
        }
      }
      int64_t blocks = 0, blocks_ok = 0;
      for (int64_t by = -kRMax - 6; by <= kRMax; by += 6) {
        for (int64_t bx = -kRMax - 6; bx <= kRMax; bx += 6) {
          int cnt[3] = {0, 0, 0};
          bool complete = true;
          for (int dy = 0; dy < 6 && complete; ++dy) {
            for (int dx = 0; dx < 6; ++dx) {
              if (!in_region(bx + dx, by + dy)) {
                complete = false;
                break;
              }
              const uint8_t c = color(bx + dx, by + dy);
              ++cnt[c == 1 ? 0 : (c == 2 ? 1 : 2)];
            }
          }
          if (!complete) continue;
          ++blocks;
          for (int i = 0; i < 3; ++i) total[i] += cnt[i];
          if (cnt[0] == rg.shares36[0] && cnt[1] == rg.shares36[1] &&
              cnt[2] == rg.shares36[2]) {
            ++blocks_ok;
          }
        }
      }
      const bool ok = (blocks > 0 && blocks_ok == blocks &&
                       lattice_violations == 0 && pairs > 0);
      if (!ok) all_ok = false;
      *oss << FormatString(
          "    seed %-7s %-9s expected %-18s: %lld blocks, B/R/G = "
          "%lld/%lld/%lld of %lld cells (%lld/%lld/%lld per block expected), "
          "blocks matching %lld/%lld, lattice violations %lld of %lld pairs "
          "(%lld cells): %s\n",
          rg.seed, rg.name, rg.shares, static_cast<long long>(blocks),
          static_cast<long long>(total[0]), static_cast<long long>(total[1]),
          static_cast<long long>(total[2]), static_cast<long long>(36 * blocks),
          static_cast<long long>(rg.shares36[0]),
          static_cast<long long>(rg.shares36[1]),
          static_cast<long long>(rg.shares36[2]),
          static_cast<long long>(blocks_ok), static_cast<long long>(blocks),
          static_cast<long long>(lattice_violations),
          static_cast<long long>(pairs), static_cast<long long>(cells),
          ok ? "PASS" : "FAIL");
    }
  }
  return all_ok;
}

}  // namespace

bool RunCrystalAndPeriodicityCheck(int64_t max_k, std::string* report) {
  std::ostringstream oss;
  const auto kout =
      ParseOffsetList("1:2,1:-2,2:1,2:-1", OffsetOrder::kRightFwd);
  const int64_t sim_k = (max_k > 0) ? max_k : 3000;
  CropWindow req{-sim_k, sim_k, -sim_k, sim_k, {}};
  TrackingOptions topts{};
  topts.track_slips = true;
  AnalysisResult res = RunStreamingBandAnalysis(sim_k, kout, 4, {}, req, topts);
  const int64_t w = res.crop.width();

  // Table S4 6x6 tile for Q_N left octant (x <= -2), indexed by [y mod 6][x mod
  // 6]: Table S4 rows are listed from y == 5 (top) down to y == 0 (bottom).
  const uint8_t kTableS4Tile[6][6] = {
      {2, 1, 2, 0, 2, 0},  // y == 0: R, B, R, G, R, G
      {2, 2, 0, 0, 0, 1},  // y == 1: R, R, G, G, G, B
      {1, 0, 0, 0, 2, 2},  // y == 2: B, G, G, G, R, R
      {0, 2, 0, 2, 1, 2},  // y == 3: G, R, G, R, B, R
      {0, 0, 1, 2, 2, 0},  // y == 4: G, G, B, R, R, G
      {0, 2, 2, 1, 0, 0},  // y == 5: G, R, R, B, G, G
  };
  const uint8_t kPhaseQE[6] = {2, 2, 2, 0, 1, 0};  // (R, R, R, G, B, G)
  const uint8_t kPhaseQW[6] = {1, 0, 2, 2, 0, 1};  // (B, G, R, R, G, B)
  const uint8_t kPhaseQS[6] = {0, 2, 0, 1, 1, 1};  // (G, R, G, B, B, B)

  int64_t exceptions_outside_core = 0;
  int64_t core_exceptions = 0;
  int64_t qn_mirror_exceptions = 0;

  for (int64_t y = -sim_k; y <= sim_k; ++y) {
    for (int64_t x = -sim_k; x <= sim_k; ++x) {
      if (std::abs(std::abs(x) - std::abs(y)) <= 5) continue;
      uint8_t got = res.crop.pixels[(sim_k - y) * w + (x + sim_k)];
      uint8_t exp = 255;
      if (x > std::abs(y)) {
        // Q_E
        if (y <= 1) {
          exp = 2;  // solid Red
        } else {
          int r = static_cast<int>(((3 * x + y) % 6 + 6) % 6);
          exp = kPhaseQE[r];
        }
      } else if (y > std::abs(x)) {
        // Q_N
        int rx = static_cast<int>((x % 6 + 6) % 6);
        int ry = static_cast<int>((y % 6 + 6) % 6);
        if (x <= -2) {
          exp = kTableS4Tile[ry][rx];
        } else if (x >= 1) {
          int mx = static_cast<int>(((-1 - x) % 6 + 6) % 6);
          uint8_t left_c = kTableS4Tile[ry][mx];
          exp = (left_c == 0) ? 0 : (3 - left_c);
          uint8_t actual_left =
              res.crop.pixels[(sim_k - y) * w + ((-1 - x) + sim_k)];
          uint8_t swapped_left = (actual_left == 0) ? 0 : (3 - actual_left);
          if (got != swapped_left) ++qn_mirror_exceptions;
        }
      } else if (-x > std::abs(y)) {
        // Q_W
        int r = static_cast<int>(((3 * x + y) % 6 + 6) % 6);
        exp = kPhaseQW[r];
      } else if (-y > std::abs(x)) {
        // Q_S
        if (x <= 1) {
          exp = 1;  // solid Black
        } else {
          int r = static_cast<int>(((x + 3 * y) % 6 + 6) % 6);
          exp = kPhaseQS[r];
        }
      }
      if (exp != 255 && got != exp) {
        if (std::max(std::abs(x), std::abs(y)) <= 15) {
          ++core_exceptions;
        } else {
          ++exceptions_outside_core;
        }
      }
    }
  }

  // Also check corner/axis signature periodicity in k (period 6 from shell 31)
  // and side tau-periodicity (period 6 outside 12-cell windows at corners and
  // axes) on the simulated shells in [-sim_k, sim_k]^2:
  int64_t tau_period_violations = 0;
  int64_t k_period6_violations = 0;
  auto get_shell_side_color = [&](int64_t k, int e, int64_t tau) -> uint8_t {
    int64_t x = 0, y = 0;
    if (e == 0) {
      x = k;
      y = tau;
    } else if (e == 1) {
      x = -tau;
      y = k;
    } else if (e == 2) {
      x = -k;
      y = -tau;
    } else {
      x = tau;
      y = -k;
    }
    return res.crop.pixels[(sim_k - y) * w + (x + sim_k)];
  };

  double min_gap_over_k = 1e9;
  double max_gap_over_k = 0.0;
  for (int64_t k = 31; k <= sim_k; ++k) {
    if (k < static_cast<int64_t>(res.slip_shells.size()) &&
        res.slip_shells[k].max_round_end_gap > 0) {
      double ratio =
          static_cast<double>(res.slip_shells[k].max_round_end_gap) / k;
      min_gap_over_k = std::min(min_gap_over_k, ratio);
      max_gap_over_k = std::max(max_gap_over_k, ratio);
    }
    for (int e = 0; e < 4; ++e) {
      for (int64_t tau = -k + 13; tau <= k - 13; ++tau) {
        if (tau >= -12 && tau + 6 <= 12) continue;
        if (tau < -12 && tau + 6 > -12) continue;
        if (tau + 6 <= k - 12) {
          if (get_shell_side_color(k, e, tau) !=
              get_shell_side_color(k, e, tau + 6)) {
            ++tau_period_violations;
          }
        }
      }
      if (k + 6 <= sim_k) {
        // Compare 12-cell corner windows and 12-cell axis windows between k and
        // k+6:
        for (int d = 0; d < 12; ++d) {
          if (get_shell_side_color(k, e, -k + 1 + d) !=
              get_shell_side_color(k + 6, e, -(k + 6) + 1 + d)) {
            ++k_period6_violations;
          }
          if (get_shell_side_color(k, e, k - d) !=
              get_shell_side_color(k + 6, e, (k + 6) - d)) {
            ++k_period6_violations;
          }
        }
        for (int tau = -12; tau <= 12; ++tau) {
          if (get_shell_side_color(k, e, tau) !=
              get_shell_side_color(k + 6, e, tau)) {
            ++k_period6_violations;
          }
        }
      }
    }
  }

  oss << std::fixed << std::setprecision(2)
      << "Outward Knight Crystal & Periodicity Check (Tables 4 & S4, "
         "max_k="
      << sim_k << ", N=" << (2 * sim_k + 1) << "^2):\n"
      << "  - Core exceptions (r <= 15, ||x|-|y|| > 5): " << core_exceptions
      << " (expected 5)\n"
      << "  - Exceptions outside core up to " << (2 * sim_k + 1)
      << "^2:     " << exceptions_outside_core << " (expected 0)\n"
      << "  - Q_N mirror relation exceptions:           "
      << qn_mirror_exceptions << " (expected 0)\n"
      << "  - Side tau-period 6 violations (k=31.." << sim_k
      << "): " << tau_period_violations << "\n"
      << "  - Window k-period 6 violations (k=31.." << sim_k
      << "): " << k_period6_violations << "\n"
      << "  - Per-shell max round-end gap / k (k=31.." << sim_k << "): ["
      << min_gap_over_k << "k, " << max_gap_over_k << "k] (< 2.50k)\n";

  const bool seed_crystals_ok = CheckKoutSeedCrystals(&oss);

  if (report) *report = oss.str();
  return (core_exceptions == 5 && exceptions_outside_core == 0 &&
          qn_mirror_exceptions == 0 && tau_period_violations == 0 &&
          k_period6_violations == 0 && max_gap_over_k < 2.5 &&
          seed_crystals_ok);
}

// =============================================================================
// Survey Runner ("spiral", "dim", or "staged"; §5.4, §6.2, §S3)
// =============================================================================

namespace {

// log C(n, k) for 0 <= k <= n.
double LogBinomial(int n, int k) {
  return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}

// Average ranks 1..n of `v`, with tied values sharing the mean of their ranks.
std::vector<double> AverageRanks(const std::vector<double>& v) {
  std::vector<size_t> order(v.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [&v](size_t i, size_t j) { return v[i] < v[j]; });
  std::vector<double> ranks(v.size(), 0.0);
  for (size_t i = 0; i < order.size();) {
    size_t j = i;
    while (j + 1 < order.size() && v[order[j + 1]] == v[order[i]]) ++j;
    const double avg = 0.5 * static_cast<double>(i + j) + 1.0;
    for (size_t t = i; t <= j; ++t) ranks[order[t]] = avg;
    i = j + 1;
  }
  return ranks;
}

}  // namespace

ContingencyStats ComputeContingencyStats(int a, int b, int c, int d) {
  ContingencyStats st;
  st.n = a + b + c + d;
  if (st.n <= 0) return st;
  const double n = st.n;
  st.agreement = (a + d) / n;
  const double p_pred = (a + b) / n;
  const double p_obs = (a + c) / n;
  st.baseline = p_pred * p_obs + (1.0 - p_pred) * (1.0 - p_obs);
  st.kappa = (st.baseline < 1.0 - 1e-12)
                 ? (st.agreement - st.baseline) / (1.0 - st.baseline)
                 : std::nan("");
  // Hypergeometric upper tail: X = top-left count given row total a + b and
  // column total a + c.
  const int row1 = a + b;
  const int col1 = a + c;
  const double log_total = LogBinomial(st.n, col1);
  double fisher = 0.0;
  for (int x = a; x <= std::min(row1, col1); ++x) {
    fisher += std::exp(LogBinomial(row1, x) +
                       LogBinomial(st.n - row1, col1 - x) - log_total);
  }
  st.fisher_p = std::min(1.0, fisher);
  double binom = 0.0;
  for (int j = a + d; j <= st.n; ++j) {
    binom += std::exp(LogBinomial(st.n, j) - st.n * std::log(2.0));
  }
  st.binomial_p = std::min(1.0, binom);
  return st;
}

double SpearmanRankCorrelation(const std::vector<double>& x,
                               const std::vector<double>& y) {
  if (x.size() != y.size() || x.size() < 2) return std::nan("");
  const std::vector<double> rx = AverageRanks(x);
  const std::vector<double> ry = AverageRanks(y);
  const double mean = 0.5 * (static_cast<double>(x.size()) + 1.0);
  double sxy = 0.0, sxx = 0.0, syy = 0.0;
  for (size_t i = 0; i < x.size(); ++i) {
    sxy += (rx[i] - mean) * (ry[i] - mean);
    sxx += (rx[i] - mean) * (rx[i] - mean);
    syy += (ry[i] - mean) * (ry[i] - mean);
  }
  if (sxx <= 0.0 || syy <= 0.0) return std::nan("");
  return sxy / std::sqrt(sxx * syy);
}

namespace {

void CanonicalizePattern(std::vector<Offset>* pat) {
  std::sort(pat->begin(), pat->end(), [](const Offset& a, const Offset& b) {
    if (a.right != b.right) return a.right < b.right;
    return a.fwd < b.fwd;
  });
}

std::string FormatPatternStr(const std::vector<Offset>& pat) {
  std::vector<Offset> sorted = pat;
  CanonicalizePattern(&sorted);
  std::ostringstream oss;
  for (size_t i = 0; i < sorted.size(); ++i) {
    if (i > 0) oss << ",";
    oss << sorted[i].right << ":" << sorted[i].fwd;
  }
  return oss.str();
}

// Exact rational front speed s(P) = p / q and lambda_0 for survey filtering
// and Table S2 grouping:
bool ComputeSurveyFrontSpeed(const std::vector<Offset>& offsets,
                             double* out_speed, double* out_lambda0,
                             int64_t* out_num = nullptr,
                             int64_t* out_den = nullptr) {
  std::vector<Offset> p_plus;
  for (const Offset& o : offsets) {
    if (o.right >= 1) p_plus.push_back(o);
  }
  if (p_plus.empty()) return false;
  int64_t best_num = 1000000;
  int64_t best_den = 1;
  for (const Offset& v : p_plus) {
    int64_t max_num = -1000000;
    int64_t max_den = 1;
    for (const Offset& w : p_plus) {
      int64_t num = v.fwd + w.fwd;
      int64_t den = v.right + w.right;
      if (num * max_den > max_num * den) {
        max_num = num;
        max_den = den;
      }
    }
    if (max_num * best_den < best_num * max_den) {
      best_num = max_num;
      best_den = max_den;
    }
  }
  int64_t g = std::gcd(std::abs(best_num), best_den);
  best_num /= g;
  best_den /= g;
  if (out_num) *out_num = best_num;
  if (out_den) *out_den = best_den;
  double best_v = static_cast<double>(best_num) / static_cast<double>(best_den);
  *out_speed = best_v;
  if (std::abs(best_num) > best_den) {
    *out_lambda0 = static_cast<double>(std::abs(best_num) + best_den) /
                   static_cast<double>(std::abs(best_num) - best_den);
  } else {
    *out_lambda0 = 1e9;
  }
  return true;
}

// Portable survey pattern generator using raw std::mt19937::operator() (never
// std::uniform_int_distribution, whose mapping is C++ standard-library
// dependent). Draws size m from {3, 4, 4, 5, 5, 6} via rng() % 6 and m distinct
// offsets from the 80-offset pool [-4, 4]^2 \ {(0, 0)} via rng() % 80, then
// rejects tangential offsets when !allow_tangential and enforces at least one
// odd-parity offset and at least one outward offset.
std::vector<Offset> DrawRandomSurveyPattern(std::mt19937& rng,
                                            bool allow_tangential) {
  const int kSizes[6] = {3, 4, 4, 5, 5, 6};
  std::vector<Offset> pool80;
  pool80.reserve(80);
  for (int right = -4; right <= 4; ++right) {
    for (int fwd = -4; fwd <= 4; ++fwd) {
      if (right == 0 && fwd == 0) continue;
      pool80.push_back({fwd, right});
    }
  }
  while (true) {
    int m = kSizes[rng() % 6];
    std::vector<Offset> pat;
    pat.reserve(m);
    while (static_cast<int>(pat.size()) < m) {
      const Offset& cand = pool80[rng() % 80];
      bool dup = false;
      for (const Offset& o : pat) {
        if (o.right == cand.right && o.fwd == cand.fwd) {
          dup = true;
          break;
        }
      }
      if (!dup) pat.push_back(cand);
    }
    bool has_tangential = false;
    bool has_odd = false;
    bool has_out = false;
    for (const Offset& o : pat) {
      if (o.right == 0) has_tangential = true;
      if ((std::abs(o.right) + std::abs(o.fwd)) % 2 == 1) has_odd = true;
      if (o.right >= 1) has_out = true;
    }
    if (!allow_tangential && has_tangential) continue;
    if (has_odd && has_out) {
      CanonicalizePattern(&pat);
      return pat;
    }
  }
}

// Portable implementation of Python's random.Random(seed) MT19937 generator
// (init_genrand(19650218) + init_by_array + _randbelow_with_getrandbits +
// random.sample) so the 40,000-pattern random arm of the §S3 staged survey is
// 100% deterministic and bit-for-bit reproducible in C++ across all platforms.
//
// Provenance: init_genrand, init_by_array and the state update follow the
// published MT19937 reference algorithm of M. Matsumoto and T. Nishimura
// ("mt19937ar.c", Copyright (C) 1997-2002 Makoto Matsumoto and Takuji
// Nishimura, distributed under the 3-clause BSD license), and the seeding and
// sampling steps follow the behavior of CPython's random module
// (Modules/_randommodule.c and Lib/random.py, Python Software Foundation
// License), so that the same seed gives the same patterns as Python.
class PyMT19937 {
 public:
  explicit PyMT19937(uint32_t seed_val) {
    init_genrand(19650218U);
    uint32_t key[1] = {seed_val};
    init_by_array(key, 1);
  }

  uint32_t next_u32() {
    if (index_ >= 624) twist();
    uint32_t y = mt_[index_++];
    y ^= (y >> 11);
    y ^= (y << 7) & 0x9d2c5680U;
    y ^= (y << 15) & 0xefc60000U;
    y ^= (y >> 18);
    return y;
  }

  uint32_t getrandbits(int k) { return next_u32() >> (32 - k); }

  int randbelow(int n) {
    if (n <= 1) return 0;
    int k = 32 - __builtin_clz(static_cast<unsigned int>(n));
    uint32_t r = getrandbits(k);
    while (r >= static_cast<uint32_t>(n)) {
      r = getrandbits(k);
    }
    return static_cast<int>(r);
  }

  std::vector<Offset> sample_pool80(const std::vector<Offset>& pool80, int k) {
    std::vector<Offset> res;
    res.reserve(k);
    // In Python's random.sample(population, k) with n = 80:
    // For k <= 5, setsize = 21 < 80, so it uses set-rejection sampling;
    // for k == 6, setsize = 21 + 4^3 = 85 >= 80, so it uses pool swap.
    if (k == 6) {
      std::vector<Offset> pool = pool80;
      for (int i = 0; i < k; ++i) {
        int j = randbelow(80 - i);
        res.push_back(pool[j]);
        pool[j] = pool[80 - i - 1];
      }
    } else {
      std::vector<int> selected;
      selected.reserve(k);
      for (int i = 0; i < k; ++i) {
        int j = randbelow(80);
        while (std::find(selected.begin(), selected.end(), j) !=
               selected.end()) {
          j = randbelow(80);
        }
        selected.push_back(j);
        res.push_back(pool80[j]);
      }
    }
    CanonicalizePattern(&res);
    return res;
  }

 private:
  void init_genrand(uint32_t s) {
    mt_[0] = s;
    for (int i = 1; i < 624; ++i) {
      mt_[i] = 1812433253U * (mt_[i - 1] ^ (mt_[i - 1] >> 30)) + i;
    }
    index_ = 624;
  }

  void init_by_array(const uint32_t* init_key, int key_length) {
    int i = 1, j = 0;
    for (int k = std::max(624, key_length); k > 0; --k) {
      mt_[i] = (mt_[i] ^ ((mt_[i - 1] ^ (mt_[i - 1] >> 30)) * 1664525U)) +
               init_key[j] + j;
      ++i;
      ++j;
      if (i >= 624) {
        mt_[0] = mt_[623];
        i = 1;
      }
      if (j >= key_length) j = 0;
    }
    for (int k = 623; k > 0; --k) {
      mt_[i] = (mt_[i] ^ ((mt_[i - 1] ^ (mt_[i - 1] >> 30)) * 1566083941U)) - i;
      ++i;
      if (i >= 624) {
        mt_[0] = mt_[623];
        i = 1;
      }
    }
    mt_[0] = 0x80000000U;
  }

  void twist() {
    for (int i = 0; i < 624; ++i) {
      uint32_t y = (mt_[i] & 0x80000000U) | (mt_[(i + 1) % 624] & 0x7fffffffU);
      mt_[i] = mt_[(i + 397) % 624] ^ (y >> 1);
      if (y & 1U) mt_[i] ^= 0x9908b0dfU;
    }
    index_ = 0;
  }

  uint32_t mt_[624];
  int index_ = 624;
};

double GetAnnulus2DWallDensity(const std::vector<AnnulusBandStats>& annuli,
                               int64_t r_min, int64_t r_max) {
  for (const auto& a : annuli) {
    if (a.r_min == r_min && a.r_max == r_max && a.interior_cells > 0) {
      return static_cast<double>(a.wall_2d_cells) /
             static_cast<double>(a.interior_cells);
    }
  }
  return 0.0;
}

// Worker threads of ParallelFor (the surveys); 0 = one per hardware thread.
int g_parallel_threads = 0;

template <typename Fn>
void ParallelFor(int n, const Fn& fn) {
  if (n <= 0) return;
  int num_threads =
      (g_parallel_threads > 0)
          ? g_parallel_threads
          : static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
  num_threads = std::min(num_threads, n);
  if (num_threads <= 1) {
    for (int i = 0; i < n; ++i) fn(i);
    return;
  }
  std::atomic<int> next_idx{0};
  std::vector<std::thread> workers;
  workers.reserve(num_threads);
  for (int t = 0; t < num_threads; ++t) {
    workers.emplace_back([&]() {
      while (true) {
        int i = next_idx.fetch_add(1);
        if (i >= n) break;
        fn(i);
      }
    });
  }
  for (auto& w : workers) w.join();
}

// The spiral survey's quarter-turn counts re-scored with ScoreScaleGenerator
// (--scale_scoring=generator), next to the default (margin) scoring. `Eval` is
// RunSpiralSurvey's per-board record.
template <typename Eval>
void AppendGeneratorScoringReport(const std::vector<Eval>& items,
                                  std::ostringstream* oss_ptr) {
  std::ostringstream& oss = *oss_ptr;
  struct GenClass {
    ScaleGenerator gen;
    bool self_sim = false;
    bool pred_dir = false;
    bool within_5pct = false;
  };
  auto classify = [](const Eval& ev, const GeneratorScoringOptions& o) {
    GenClass c;
    if (!ev.scanned) return c;
    c.gen = ScoreScaleGenerator(ev.curves, o);
    c.self_sim = c.gen.quarter_turn_spiral();
    if (c.self_sim) {
      c.pred_dir = (c.gen.m == 1) == (ev.s > 0);
      c.within_5pct =
          c.pred_dir && std::abs(c.gen.lambda - ev.lam0) <= 0.05 * ev.lam0;
    }
    return c;
  };
  auto median = [](std::vector<double> v) -> double {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    const size_t mid = v.size() / 2;
    return (v.size() % 2 == 1) ? v[mid] : 0.5 * (v[mid - 1] + v[mid]);
  };
  auto rho_str = [](const std::vector<double>& x,
                    const std::vector<double>& y) -> std::string {
    const double rho = SpearmanRankCorrelation(x, y);
    return std::isfinite(rho) ? FormatString("%.3f", rho) : std::string("n/a");
  };
  const GeneratorScoringOptions def_opts;

  int n_cont = 0;
  int kind_counts[5] = {0, 0, 0, 0, 0};  // indexed by ScaleGeneratorKind
  int qt_orbit_bad = 0;
  // The same counts when a consistent orbit is required.
  int ss_orbit = 0, pred_orbit = 0, within5_orbit = 0;
  GeneratorScoringOptions orbit_opts;
  orbit_opts.require_orbit = true;
  // Self-similar boards whose orbit images all lie outside the grid.
  int self_sim_unchecked = 0, pred_unchecked = 0, within5_unchecked = 0;
  int self_sim = 0, pred_dir = 0, within5 = 0;
  int sense_table[2][2] = {{0, 0}, {0, 0}};
  std::vector<double> dev_all, dev_5, lam_pred, lam0_pred;
  std::vector<double> m_lam_pred, m_lam0_pred;  // margin scoring, for rho
  int both = 0, margin_only = 0, gen_only = 0, sense_changed = 0;
  std::ostringstream diff_oss;
  int seam_pass = 0, seam_dups = 0, seam_p_plus_12 = 0;
  int seam_table[2][2] = {{0, 0}, {0, 0}};
  std::vector<double> seam_lam0, seam_lam, seam_ratio;
  std::ostringstream seam_oss;
  for (const Eval& ev : items) {
    if (ev.n3000 > 2000 || ev.n3000 <= 8 || !ev.scanned) continue;
    const GenClass c = classify(ev, def_opts);
    if (ev.cont < 0.1) {
      if (!c.self_sim) continue;
      ++seam_pass;
      if (ev.is_dup) ++seam_dups;
      const bool obs_ccw = c.gen.m == 1;
      ++seam_table[(ev.s > 0) ? 0 : 1][obs_ccw ? 0 : 1];
      int n_plus = 0;
      bool only_12 = true;
      for (const Offset& off : ev.pat) {
        if (off.right > 0) {
          ++n_plus;
          if (off.right != 1 || off.fwd != 2) only_12 = false;
        }
      }
      if (n_plus == 1 && only_12) ++seam_p_plus_12;
      seam_lam0.push_back(ev.lam0);
      seam_lam.push_back(c.gen.lambda);
      seam_ratio.push_back(c.gen.lambda / ev.lam0);
      seam_oss << FormatString(
          "      seed=%d P={%s} s=%lld/%lld lam0=%.2f generator=%s "
          "lambda=%.2f agree=%.1f%% lambda/lam0=%.3f%s\n",
          ev.seed, FormatPatternStr(ev.pat).c_str(),
          static_cast<long long>(ev.s_num), static_cast<long long>(ev.s_den),
          ev.lam0, obs_ccw ? "ccw" : "cw", c.gen.lambda, 100.0 * c.gen.agree,
          c.gen.lambda / ev.lam0, ev.is_dup ? " [DUP]" : "");
      continue;
    }
    if (ev.cont < 0.5) continue;
    ++n_cont;
    ++kind_counts[static_cast<int>(c.gen.kind)];
    if (c.gen.kind == ScaleGeneratorKind::kQuarterTurn &&
        !c.gen.orbit_consistent) {
      ++qt_orbit_bad;
    }
    {
      const GenClass co = classify(ev, orbit_opts);
      ss_orbit += co.self_sim ? 1 : 0;
      pred_orbit += co.pred_dir ? 1 : 0;
      within5_orbit += co.within_5pct ? 1 : 0;
    }
    if (c.self_sim && !c.gen.orbit_checked()) {
      ++self_sim_unchecked;
      if (c.pred_dir) ++pred_unchecked;
      if (c.within_5pct) ++within5_unchecked;
    }
    if (ev.qt_pred_dir) {
      m_lam_pred.push_back((ev.s > 0) ? ev.best_lam1 : ev.best_lam3);
      m_lam0_pred.push_back(ev.lam0);
    }
    if (c.self_sim) {
      ++self_sim;
      ++sense_table[(ev.s > 0) ? 0 : 1][(c.gen.m == 1) ? 0 : 1];
      if (c.pred_dir) {
        ++pred_dir;
        const double dev = 100.0 * std::abs(c.gen.lambda - ev.lam0) / ev.lam0;
        dev_all.push_back(dev);
        lam_pred.push_back(c.gen.lambda);
        lam0_pred.push_back(ev.lam0);
        if (c.within_5pct) {
          ++within5;
          dev_5.push_back(dev);
        }
      }
    }
    const bool m_ss = ev.qt_self_sim;
    if (m_ss && c.self_sim) ++both;
    if (m_ss && !c.self_sim) ++margin_only;
    if (!m_ss && c.self_sim) ++gen_only;
    const bool m_ccw = ev.best_ag1 > ev.best_ag3;
    const bool g_ccw = c.gen.m == 1;
    if (m_ss && c.self_sim && m_ccw != g_ccw) ++sense_changed;
    if (m_ss != c.self_sim || (m_ss && c.self_sim && m_ccw != g_ccw) ||
        (m_ss && c.self_sim && ev.qt_within_5pct != c.within_5pct)) {
      const char* gen_kind =
          (c.gen.kind == ScaleGeneratorKind::kNone)           ? "none"
          : (c.gen.kind == ScaleGeneratorKind::kUndetermined) ? "undetermined"
          : (c.gen.kind == ScaleGeneratorKind::kDilation)     ? "dilation"
          : (c.gen.kind == ScaleGeneratorKind::kHalfTurn)     ? "half turn"
          : (c.gen.m == 1)                                    ? "ccw"
                                                              : "cw";
      diff_oss << FormatString(
          "      seed=%d P={%s} s=%lld/%lld lam0=%.2f | margin: %s "
          "(ccw %.2f %.1f%%, cw %.2f %.1f%%) | generator: %s%s lambda=%.2f "
          "agree=%.1f%%%s%s\n",
          ev.seed, FormatPatternStr(ev.pat).c_str(),
          static_cast<long long>(ev.s_num), static_cast<long long>(ev.s_den),
          ev.lam0,
          m_ss ? (ev.qt_within_5pct ? "spiral, within 5%"
                                    : (ev.qt_pred_dir ? "spiral, predicted"
                                                      : "spiral, opposite"))
               : "not a spiral",
          ev.best_lam1, 100.0 * ev.best_ag1, ev.best_lam3, 100.0 * ev.best_ag3,
          gen_kind,
          (c.gen.kind == ScaleGeneratorKind::kQuarterTurn &&
           !c.gen.orbit_consistent)
              ? " (orbit inconsistent)"
              : "",
          c.gen.lambda, 100.0 * c.gen.agree,
          c.within_5pct
              ? ", within 5%"
              : (c.pred_dir ? ", predicted" : (c.self_sim ? ", opposite" : "")),
          ev.is_dup ? " [DUP]" : "");
    }
  }

  oss << "\n  Generator scoring of the quarter-turn test "
         "(--scale_scoring=generator; see ScoreScaleGenerator):\n"
      << FormatString(
             "    Settings: candidate peaks with agreement >= %.0f%% "
             "(maximum over a factor %.2f in lambda); dilation only for "
             "lambda >= %.2f; flat (lambda undetermined) if the 2-point "
             "plateau spans a factor >= %.2f; generator = smallest lambda "
             "among the candidates within %.0f points of the best; orbit "
             "images (within %.0f%% x power in lambda) consistent if >= "
             "%.0f%%, reported but not required. No margin between the two "
             "quarter turns is required.\n",
             100.0 * def_opts.min_agree, def_opts.peak_window,
             def_opts.dilation_min_lambda, def_opts.flat_ratio,
             100.0 * def_opts.max_gap_to_best,
             100.0 * def_opts.orbit_lambda_tol,
             100.0 * (def_opts.min_agree - def_opts.orbit_agree_slack))
      << FormatString(
             "    Continuous-wall boards: %d; generator: quarter turn %d "
             "(orbit "
             "consistent %d, inconsistent %d), half turn %d, dilation %d, "
             "lambda undetermined %d, none %d\n",
             n_cont,
             kind_counts[static_cast<int>(ScaleGeneratorKind::kQuarterTurn)],
             kind_counts[static_cast<int>(ScaleGeneratorKind::kQuarterTurn)] -
                 qt_orbit_bad,
             qt_orbit_bad,
             kind_counts[static_cast<int>(ScaleGeneratorKind::kHalfTurn)],
             kind_counts[static_cast<int>(ScaleGeneratorKind::kDilation)],
             kind_counts[static_cast<int>(ScaleGeneratorKind::kUndetermined)],
             kind_counts[static_cast<int>(ScaleGeneratorKind::kNone)])
      << FormatString(
             "    Quarter-turn self-similar: %d, Predicted direction: %d, "
             "Within 5%% of lambda_0: %d, Missing lambda_0 by >5%%: %d\n",
             self_sim, pred_dir, within5, pred_dir - within5)
      << FormatString(
             "    Of these, orbit not checked (every image outside the grid, "
             "i.e. lambda^2 beyond the grid): %d self-similar, %d predicted "
             "sense, %d within 5%%. Requiring a consistent orbit: %d / %d / "
             "%d\n",
             self_sim_unchecked, pred_unchecked, within5_unchecked, ss_orbit,
             pred_orbit, within5_orbit)
      << FormatString(
             "    Median |lambda - lambda_0|/lambda_0: %.1f%% (within 5%%), "
             "%.1f%% (all %d predicted-sense boards); Spearman rho(lambda, "
             "lambda_0) = %s (predicted sense, n=%zu), %s (within 5%%, "
             "n=%zu)\n",
             median(dev_5), median(dev_all), pred_dir,
             rho_str(lam_pred, lam0_pred).c_str(), lam_pred.size(),
             [&]() {
               std::vector<double> a, b;
               for (size_t i = 0; i < dev_all.size(); ++i) {
                 if (dev_all[i] <= 5.0 + 1e-9) {
                   a.push_back(lam_pred[i]);
                   b.push_back(lam0_pred[i]);
                 }
               }
               return rho_str(a, b);
             }()
                 .c_str(),
             dev_5.size())
      << FormatString(
             "    For comparison, margin scoring: Spearman rho(lambda, "
             "lambda_0) = %s over its %zu predicted-sense boards\n",
             rho_str(m_lam_pred, m_lam0_pred).c_str(), m_lam_pred.size());
  const ContingencyStats st =
      ComputeContingencyStats(sense_table[0][0], sense_table[0][1],
                              sense_table[1][0], sense_table[1][1]);
  oss << "    Predicted vs generator sense (n=" << st.n << "):\n"
      << "                              | observed ccw | observed cw | total\n";
  const char* kRows[2] = {"predicted ccw (s > 0)", "predicted cw (s < 0)"};
  for (int row = 0; row < 2; ++row) {
    oss << FormatString("      %-23s | %12d | %11d | %5d\n", kRows[row],
                        sense_table[row][0], sense_table[row][1],
                        sense_table[row][0] + sense_table[row][1]);
  }
  oss << FormatString(
             "    Agreement %d/%d = %.1f%%, independence baseline = %.1f%%, "
             "Cohen's kappa = %s, one-sided Fisher exact p = %.2e, one-sided "
             "binomial p = %.2e\n",
             sense_table[0][0] + sense_table[1][1], st.n, 100.0 * st.agreement,
             100.0 * st.baseline,
             std::isfinite(st.kappa) ? FormatString("%.3f", st.kappa).c_str()
                                     : "n/a",
             st.fisher_p, st.binomial_p)
      << FormatString(
             "    Versus margin scoring: self-similar under both %d, margin "
             "only %d, generator only %d; sense changed on %d\n",
             both, margin_only, gen_only, sense_changed);

  // Threshold sweep: minimum agreement x dilation cutoff.
  const double kAgree[3] = {0.70, 0.75, 0.80};
  const double kGap[3] = {0.03, 0.05, 0.10};
  int sweep[3][3][3] = {};
  for (const Eval& ev : items) {
    if (ev.n3000 > 2000 || ev.n3000 <= 8 || ev.cont < 0.5 || !ev.scanned) {
      continue;
    }
    for (int ai = 0; ai < 3; ++ai) {
      for (int di = 0; di < 3; ++di) {
        GeneratorScoringOptions o;
        o.min_agree = kAgree[ai];
        o.max_gap_to_best = kGap[di];
        const GenClass c = classify(ev, o);
        sweep[ai][di][0] += c.self_sim ? 1 : 0;
        sweep[ai][di][1] += c.pred_dir ? 1 : 0;
        sweep[ai][di][2] += c.within_5pct ? 1 : 0;
      }
    }
  }
  oss << "    Threshold sweep (self-similar / predicted sense / within 5%; "
         "default: agreement >= 0.75, gap to the best 5 points):\n"
      << "      agreement |   gap 0.03   |   gap 0.05   |   gap 0.10\n";
  for (int ai = 0; ai < 3; ++ai) {
    oss << FormatString("        >= %.2f", kAgree[ai]);
    for (int di = 0; di < 3; ++di) {
      oss << FormatString(" | %12s",
                          FormatString("%d/%d/%d", sweep[ai][di][0],
                                       sweep[ai][di][1], sweep[ai][di][2])
                              .c_str());
    }
    oss << "\n";
  }

  oss << FormatString(
             "    Seamed boards (continuity < 0.1) whose generator is a "
             "quarter turn: %d (%d duplicate draws); "
             "s > 0 -> ccw %d, cw %d; s < 0 -> ccw %d, cw %d\n",
             seam_pass, seam_dups, seam_table[0][0], seam_table[0][1],
             seam_table[1][0], seam_table[1][1])
      << seam_oss.str();
  if (!seam_ratio.empty()) {
    const auto [mn, mx] =
        std::minmax_element(seam_ratio.begin(), seam_ratio.end());
    oss << FormatString(
        "    Seam summary (generator): lambda/lambda_0 median %.3f, min %.3f, "
        "max %.3f; Spearman rho(lambda_0, lambda) = %s (n=%zu); P+ = {(1,2)} "
        "on %d\n",
        median(seam_ratio), *mn, *mx, rho_str(seam_lam0, seam_lam).c_str(),
        seam_ratio.size(), seam_p_plus_12);
  }
  oss << "    Continuous-wall boards classified differently by the two "
         "scorings:\n"
      << diff_oss.str();
}

void RunSpiralSurvey(int seed_start, int seed_end, int count_per_seed,
                     SurveyLambdaGrid lambda_grid, bool generator_scoring,
                     std::ostringstream* oss_ptr) {
  std::ostringstream& oss = *oss_ptr;
  struct SpiralEval {
    std::vector<Offset> pat;
    int seed = 0;
    bool is_dup = false;
    int64_t s_num = 0;
    int64_t s_den = 1;
    double s = 0.0;
    double lam0 = 0.0;
    int n3000 = 0;
    int slip_shells_3000 = 0;
    double cont = 0.0;
    double best_ag1 = 0.0;
    double best_ag3 = 0.0;
    double best_lam1 = 0.0;
    double best_lam3 = 0.0;
    bool qt_self_sim = false;
    bool qt_pred_dir = false;
    bool qt_within_5pct = false;
    bool seam_qt_pred = false;
    bool seam_qt_opp = false;
    // Agreement curves of the scan (generator scoring only).
    bool scanned = false;
    ScaleInvarianceScanResult curves;
  };

  // Quarter-turn test of a scanned board: the better quarter turn (m = 1 ccw
  // or m = 3 cw) reaches agreement `min_agree` and beats the other one by at
  // least `margin`. The sense is the predicted one if the quarter turn of
  // s(P) (ccw for s > 0) wins by at least `margin`; its best lambda is then
  // compared with lambda_0.
  struct QuarterTurnClass {
    bool self_sim = false;
    bool pred_dir = false;
    bool within_5pct = false;
  };
  auto classify_quarter_turn = [](const SpiralEval& ev, double min_agree,
                                  double margin) {
    QuarterTurnClass c;
    const double best_qt = std::max(ev.best_ag1, ev.best_ag3);
    const double diff_qt = std::abs(ev.best_ag1 - ev.best_ag3);
    if (best_qt < min_agree || diff_qt < margin) return c;
    c.self_sim = true;
    const double pred_ag = (ev.s > 0) ? ev.best_ag1 : ev.best_ag3;
    const double opp_ag = (ev.s > 0) ? ev.best_ag3 : ev.best_ag1;
    const double pred_lam = (ev.s > 0) ? ev.best_lam1 : ev.best_lam3;
    if (pred_ag >= opp_ag + margin) {
      c.pred_dir = true;
      c.within_5pct = std::abs(pred_lam - ev.lam0) <= 0.05 * ev.lam0;
    }
    return c;
  };

  std::vector<SpiralEval> items;
  std::map<std::string, int> first_seen_idx;
  for (int seed = seed_start; seed <= seed_end; ++seed) {
    std::mt19937 rng(seed);
    int drawn = 0;
    while (drawn < count_per_seed) {
      auto pat = DrawRandomSurveyPattern(rng, /*allow_tangential=*/false);
      double s = 0.0, lam0 = 0.0;
      int64_t s_num = 0, s_den = 1;
      if (!ComputeSurveyFrontSpeed(pat, &s, &lam0, &s_num, &s_den)) continue;
      if (std::abs(s) <= 1.0 + 1e-9 || lam0 > 12.0 + 1e-9) continue;
      ++drawn;
      SpiralEval ev{};
      ev.pat = pat;
      ev.seed = seed;
      ev.s_num = s_num;
      ev.s_den = s_den;
      ev.s = s;
      ev.lam0 = lam0;
      std::string key_str = FormatPatternStr(pat);
      auto it = first_seen_idx.find(key_str);
      if (it != first_seen_idx.end()) {
        ev.is_dup = true;
      } else {
        first_seen_idx[key_str] = static_cast<int>(items.size());
      }
      items.push_back(std::move(ev));
    }
  }

  ParallelFor(static_cast<int>(items.size()), [&](int idx) {
    SpiralEval& ev = items[idx];
    if (ev.is_dup) return;
    CropWindow req{-3000, 3000, -3000, 3000, {}};
    TrackingOptions topts{};
    topts.track_slips = true;
    AnalysisResult res =
        RunStreamingBandAnalysis(3000, ev.pat, 4, {3000}, req, topts);
    ev.n3000 = res.sampled_shells.back().total_runs_no_gray;
    for (int64_t k = 10; k <= 3000; ++k) {
      if (res.slip_shells[k].is_slip_def1) ++ev.slip_shells_3000;
    }
    if (ev.n3000 <= 8 || ev.n3000 > 2000) return;
    ev.cont = ComputeDiagonalContinuity(res.crop, 3000);
    if (ev.cont >= 0.5 || ev.cont < 0.1) {
      // Uniform lambda grid of step 0.01 on [1.25, 12] without lambda_0, the
      // offset grid of step 0.01 on [1.255, 12] (no integer, no lambda_0), or
      // the legacy two-step grid (0.02 on [1.25, 4) and 0.05 on [4, 12]) plus
      // lambda_0:
      const double grid_start =
          (lambda_grid == SurveyLambdaGrid::kOffset) ? 1.255 : 1.25;
      ScaleInvarianceScanResult scan =
          (lambda_grid == SurveyLambdaGrid::kLegacy)
              ? ScanScaleInvariance(res.crop, 50, 250, 1.25, 12.0, -1.0,
                                    ev.lam0)
              : ScanScaleInvariance(res.crop, 50, 250, grid_start, 12.0, 0.01,
                                    -1.0);
      ev.best_ag1 = scan.best_agree[1];
      ev.best_ag3 = scan.best_agree[3];
      ev.best_lam1 = scan.best_lambda[1];
      ev.best_lam3 = scan.best_lambda[3];
      if (generator_scoring) {
        ev.scanned = true;
        ev.curves.lambdas = std::move(scan.lambdas);
        for (int m = 0; m < 4; ++m) {
          ev.curves.agree_curve[m] = std::move(scan.agree_curve[m]);
        }
      }
      const QuarterTurnClass qt = classify_quarter_turn(ev, 0.75, 0.05);
      if (ev.cont >= 0.5) {
        ev.qt_self_sim = qt.self_sim;
        ev.qt_pred_dir = qt.pred_dir;
        ev.qt_within_5pct = qt.within_5pct;
      } else if (qt.self_sim) {
        ev.seam_qt_pred = qt.pred_dir;
        ev.seam_qt_opp = !qt.pred_dir;
      }
    }
  });

  // Copy cached results to duplicate draws:
  for (size_t i = 0; i < items.size(); ++i) {
    if (items[i].is_dup) {
      int ref = first_seen_idx[FormatPatternStr(items[i].pat)];
      bool keep_dup = true;
      int keep_seed = items[i].seed;
      items[i] = items[ref];
      items[i].is_dup = keep_dup;
      items[i].seed = keep_seed;
    }
  }

  int total = 0, textures = 0, few_runs = 0, walled = 0;
  int seams = 0, continuous = 0, intermediate = 0;
  int qt_self_sim = 0, qt_pred_dir = 0, qt_within_5pct = 0;
  int qt_at_grid_edge_12 = 0;
  int seam_qt_pred = 0, seam_qt_opp = 0;
  int dup_count = 0;
  int uniq_total = 0, uniq_textures = 0, uniq_few = 0, uniq_walled = 0;
  int uniq_seams = 0, uniq_cont = 0, uniq_inter = 0;
  int uniq_qt = 0, uniq_pred = 0, uniq_5pct = 0;
  std::vector<double> rel_devs_pct;
  std::vector<double> within5_devs_pct;
  std::vector<int> within5_n3000, miss5_n3000;
  std::vector<int> within5_slips, miss5_slips;

  struct SpeedGroup {
    int64_t abs_num = 0;
    int64_t den = 1;
    bool positive = true;
    double lam0 = 0.0;
    int count = 0;
    double best_agree = -1.0;
    double best_emp_lam = 0.0;
    std::string best_pat_str;
  };
  std::map<std::tuple<double, int64_t, int64_t, int>, SpeedGroup> speed_groups;

  // Predicted sense (rows: ccw for s > 0, cw for s < 0) vs observed sense
  // (columns: ccw if the best m = 1 agreement exceeds the best m = 3 one, else
  // cw) of the quarter-turn self-similar boards with continuous walls, and the
  // seamed boards that pass the same quarter-turn test.
  int sense_table[2][2] = {{0, 0}, {0, 0}};
  std::vector<const SpiralEval*> seam_boards;

  std::ostringstream per_piece_oss;
  per_piece_oss << std::fixed << std::setprecision(2);
  for (const auto& ev : items) {
    ++total;
    if (ev.is_dup) ++dup_count;
    if (!ev.is_dup) ++uniq_total;
    if (ev.n3000 > 2000) {
      ++textures;
      if (!ev.is_dup) ++uniq_textures;
      continue;
    }
    if (ev.n3000 <= 8) {
      ++few_runs;
      if (!ev.is_dup) ++uniq_few;
      continue;
    }
    ++walled;
    if (!ev.is_dup) ++uniq_walled;
    if (ev.cont < 0.1) {
      ++seams;
      if (!ev.is_dup) ++uniq_seams;
      if (ev.seam_qt_pred) ++seam_qt_pred;
      if (ev.seam_qt_opp) ++seam_qt_opp;
      if (ev.seam_qt_pred || ev.seam_qt_opp) seam_boards.push_back(&ev);
    } else if (ev.cont >= 0.5) {
      ++continuous;
      if (!ev.is_dup) ++uniq_cont;
      if (ev.qt_self_sim) {
        ++qt_self_sim;
        if (!ev.is_dup) ++uniq_qt;
        ++sense_table[(ev.s > 0) ? 0 : 1][(ev.best_ag1 > ev.best_ag3) ? 0 : 1];
        double pred_ag = (ev.s > 0) ? ev.best_ag1 : ev.best_ag3;
        double pred_lam = (ev.s > 0) ? ev.best_lam1 : ev.best_lam3;
        double opp_ag = (ev.s > 0) ? ev.best_ag3 : ev.best_ag1;
        double opp_lam = (ev.s > 0) ? ev.best_lam3 : ev.best_lam1;
        if (ev.qt_pred_dir) {
          ++qt_pred_dir;
          if (!ev.is_dup) ++uniq_pred;
          double dev_pct =
              100.0 * std::abs(pred_lam - ev.lam0) / std::max(1e-9, ev.lam0);
          rel_devs_pct.push_back(dev_pct);
          if (ev.qt_within_5pct) {
            ++qt_within_5pct;
            if (!ev.is_dup) ++uniq_5pct;
            within5_devs_pct.push_back(dev_pct);
            within5_n3000.push_back(ev.n3000);
            within5_slips.push_back(ev.slip_shells_3000);
            auto key = std::make_tuple(std::abs(ev.s), std::abs(ev.s_num),
                                       ev.s_den, (ev.s > 0) ? 0 : 1);
            auto& grp = speed_groups[key];
            grp.abs_num = std::abs(ev.s_num);
            grp.den = ev.s_den;
            grp.positive = (ev.s > 0);
            grp.lam0 = ev.lam0;
            ++grp.count;
            if (pred_ag > grp.best_agree) {
              grp.best_agree = pred_ag;
              grp.best_emp_lam = pred_lam;
              grp.best_pat_str = FormatPatternStr(ev.pat);
            }
          } else {
            miss5_n3000.push_back(ev.n3000);
            miss5_slips.push_back(ev.slip_shells_3000);
          }
        }
        double shown_lam = ev.qt_pred_dir ? pred_lam : opp_lam;
        double shown_ag = ev.qt_pred_dir ? pred_ag : opp_ag;
        if (shown_lam >= 12.0 - 1e-9) ++qt_at_grid_edge_12;
        per_piece_oss << "    seed=" << ev.seed << " P={"
                      << FormatPatternStr(ev.pat) << "} s=" << ev.s_num << "/"
                      << ev.s_den << " lam0=" << ev.lam0
                      << " emp_lam=" << shown_lam
                      << " agree=" << (100.0 * shown_ag) << "%"
                      << " N(3000)=" << ev.n3000
                      << " slips=" << ev.slip_shells_3000
                      << (ev.qt_pred_dir ? "" : " [OPPOSITE]")
                      << (ev.is_dup ? " [DUP]" : "") << "\n";
      }
    } else {
      ++intermediate;
      if (!ev.is_dup) ++uniq_inter;
    }
  }

  auto median_of_vec = [](std::vector<double> v) -> double {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t mid = v.size() / 2;
    return (v.size() % 2 == 1) ? v[mid] : 0.5 * (v[mid - 1] + v[mid]);
  };
  auto median_of_ints = [](std::vector<int> v) -> double {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t mid = v.size() / 2;
    return (v.size() % 2 == 1) ? static_cast<double>(v[mid])
                               : 0.5 * (v[mid - 1] + v[mid]);
  };

  int qt_miss_5pct = qt_pred_dir - qt_within_5pct;
  double median_dev_pct = median_of_vec(rel_devs_pct);
  double median_within5_dev_pct = median_of_vec(within5_devs_pct);

  oss << "Front-Driven Spiral Survey (seeds " << seed_start << ".." << seed_end
      << ", " << count_per_seed << "/seed, total=" << total
      << ", unique=" << uniq_total << ", duplicates=" << dup_count << "):\n"
      << ((lambda_grid == SurveyLambdaGrid::kLegacy)
              ? "  - Lambda grid (legacy): step 0.02 on [1.25, 4), step 0.05 "
                "on [4, 12], plus lambda_0\n"
          : (lambda_grid == SurveyLambdaGrid::kOffset)
              ? "  - Lambda grid (offset): step 0.01 on [1.255, 12] (no "
                "integer; lambda_0 not added)\n"
              : "  - Lambda grid: step 0.01 on [1.25, 12] (lambda_0 not "
                "added)\n")
      << "  - Textures (N > 2000): " << textures
      << ", Few runs (N <= 8): " << few_runs << ", Walled: " << walled
      << " (unique: " << uniq_textures << " / " << uniq_few << " / "
      << uniq_walled << ")\n"
      << "  - Seams (<0.1): " << seams << ", Continuous (>=0.5): " << continuous
      << ", Intermediate: " << intermediate << " (unique: " << uniq_seams
      << " / " << uniq_cont << " / " << uniq_inter << ")\n"
      << "  - Seamed boards passing quarter-turn spiral test: " << seam_qt_pred
      << " in predicted direction, " << seam_qt_opp
      << " in opposite direction\n"
      << "  - Quarter-turn self-similar: " << qt_self_sim
      << ", Predicted direction: " << qt_pred_dir
      << ", Within 5% of lambda_0: " << qt_within_5pct
      << ", Missing lambda_0 by >5%: " << qt_miss_5pct
      << ", Median |lambda - lambda_0|/lambda_0: " << std::setprecision(1)
      << median_within5_dev_pct << "% (within 5%), " << median_dev_pct
      << std::setprecision(2) << "% (all " << qt_pred_dir
      << ") (unique: " << uniq_qt << " / " << uniq_pred << " / " << uniq_5pct
      << ")\n"
      << "  - Within 5% (n=" << within5_n3000.size()
      << "): median N(3000) = " << median_of_ints(within5_n3000)
      << ", median slip shells (k<=3000) = " << median_of_ints(within5_slips)
      << "\n"
      << "  - Missing by >5% (n=" << miss5_n3000.size()
      << "): median N(3000) = " << median_of_ints(miss5_n3000)
      << ", median slip shells (k<=3000) = " << median_of_ints(miss5_slips)
      << "\n"
      << "  - Quarter-turn spirals with empirical lambda at grid edge 12.00: "
      << qt_at_grid_edge_12 << "\n";

  const ContingencyStats sense_stats =
      ComputeContingencyStats(sense_table[0][0], sense_table[0][1],
                              sense_table[1][0], sense_table[1][1]);
  oss << "  - Predicted vs observed sense of the quarter-turn self-similar "
         "boards (continuous walls, n="
      << sense_stats.n << "):\n"
      << "                              | observed ccw | observed cw | total\n";
  const char* kSenseRows[2] = {"predicted ccw (s > 0)", "predicted cw (s < 0)"};
  for (int row = 0; row < 2; ++row) {
    oss << FormatString("      %-23s | %12d | %11d | %5d\n", kSenseRows[row],
                        sense_table[row][0], sense_table[row][1],
                        sense_table[row][0] + sense_table[row][1]);
  }
  const std::string kappa_str = std::isfinite(sense_stats.kappa)
                                    ? FormatString("%.3f", sense_stats.kappa)
                                    : std::string("n/a");
  oss << FormatString("      %-23s | %12d | %11d | %5d\n", "total",
                      sense_table[0][0] + sense_table[1][0],
                      sense_table[0][1] + sense_table[1][1], sense_stats.n)
      << FormatString(
             "    Agreement %d/%d = %.1f%%, independence baseline p_pred*p_obs "
             "+ (1-p_pred)*(1-p_obs) = %.1f%%, Cohen's kappa = %s\n",
             sense_table[0][0] + sense_table[1][1], sense_stats.n,
             100.0 * sense_stats.agreement, 100.0 * sense_stats.baseline,
             kappa_str.c_str())
      << FormatString(
             "    One-sided Fisher exact p = %.2e (positive association), "
             "one-sided binomial p = %.2e (agreement vs 50%%)\n",
             sense_stats.fisher_p, sense_stats.binomial_p);

  // The same counts of the continuous-wall boards under other thresholds of
  // the quarter-turn test (the paper uses agreement >= 0.75, margin 0.05).
  const double kMinAgree[3] = {0.70, 0.75, 0.80};
  const double kSenseMargin[3] = {0.03, 0.05, 0.10};
  int robust[3][3][3] = {};  // [min_agree][margin][self-sim, pred., 5%]
  for (const auto& ev : items) {
    if (ev.n3000 > 2000 || ev.n3000 <= 8 || ev.cont < 0.5) continue;
    for (int ai = 0; ai < 3; ++ai) {
      for (int mi = 0; mi < 3; ++mi) {
        const QuarterTurnClass qt =
            classify_quarter_turn(ev, kMinAgree[ai], kSenseMargin[mi]);
        robust[ai][mi][0] += qt.self_sim ? 1 : 0;
        robust[ai][mi][1] += qt.pred_dir ? 1 : 0;
        robust[ai][mi][2] += qt.within_5pct ? 1 : 0;
      }
    }
  }
  oss << "  - Threshold robustness (quarter-turn self-similar / predicted "
         "sense / within 5% of lambda_0; paper: agreement >= 0.75, margin "
         "0.05):\n"
      << "      agreement | margin 0.03 | margin 0.05 | margin 0.10\n";
  for (int ai = 0; ai < 3; ++ai) {
    oss << FormatString("        >= %.2f", kMinAgree[ai]);
    for (int mi = 0; mi < 3; ++mi) {
      oss << FormatString(" | %11s",
                          FormatString("%d/%d/%d", robust[ai][mi][0],
                                       robust[ai][mi][1], robust[ai][mi][2])
                              .c_str());
    }
    oss << "\n";
  }

  oss << "  - Table S2 Summary by Front Speed |s(P)| and Sense:\n"
      << "    |s(P)| | s(P)  | lambda_0 | Sense |  n | Highest-Agreement "
         "Example P | Emp. lambda | Agreement\n";
  for (const auto& [key, grp] : speed_groups) {
    std::ostringstream s_abs, s_signed;
    if (grp.den == 1) {
      s_abs << grp.abs_num;
      s_signed << (grp.positive ? "+" : "-") << grp.abs_num;
    } else {
      s_abs << grp.abs_num << "/" << grp.den;
      s_signed << (grp.positive ? "+" : "-") << grp.abs_num << "/" << grp.den;
    }
    oss << "    " << std::setw(6) << s_abs.str() << " | " << std::setw(5)
        << s_signed.str() << " | " << std::setw(8) << grp.lam0 << " | "
        << std::setw(5) << (grp.positive ? "ccw" : "cw") << " | "
        << std::setw(2) << grp.count << " | " << std::setw(27)
        << grp.best_pat_str << " | " << std::setw(11) << grp.best_emp_lam
        << " | " << std::setprecision(1) << (100.0 * grp.best_agree)
        << std::setprecision(2) << "%\n";
  }
  oss << "  - Per-piece Quarter-Turn Spirals (" << qt_self_sim << " pieces):\n"
      << per_piece_oss.str();

  // Seamed boards (continuity < 0.1) that pass the quarter-turn test, with the
  // best lambda of the observed sense.
  int seam_table[2][2] = {{0, 0}, {0, 0}};
  int seam_dups = 0;
  // Boards whose outward part P+ (the offsets with right > 0) is {(1, 2)}.
  int seam_p_plus_12 = 0, seam_p_plus_12_dups = 0;
  std::vector<double> seam_lam0, seam_lam, seam_ratio;
  std::ostringstream seam_oss;
  for (const SpiralEval* ev : seam_boards) {
    const bool obs_ccw = ev->best_ag1 > ev->best_ag3;
    const double lam = obs_ccw ? ev->best_lam1 : ev->best_lam3;
    const double agree = obs_ccw ? ev->best_ag1 : ev->best_ag3;
    ++seam_table[(ev->s > 0) ? 0 : 1][obs_ccw ? 0 : 1];
    if (ev->is_dup) ++seam_dups;
    std::vector<Offset> p_plus;
    for (const Offset& off : ev->pat) {
      if (off.right > 0) p_plus.push_back(off);
    }
    if (p_plus.size() == 1 && p_plus[0].right == 1 && p_plus[0].fwd == 2) {
      ++seam_p_plus_12;
      if (ev->is_dup) ++seam_p_plus_12_dups;
    }
    seam_lam0.push_back(ev->lam0);
    seam_lam.push_back(lam);
    seam_ratio.push_back(lam / ev->lam0);
    seam_oss << FormatString(
        "    seed=%d P={%s} s=%lld/%lld lam0=%.2f observed=%s lambda=%.2f "
        "agree=%.1f%% lambda/lam0=%.3f%s\n",
        ev->seed, FormatPatternStr(ev->pat).c_str(),
        static_cast<long long>(ev->s_num), static_cast<long long>(ev->s_den),
        ev->lam0, obs_ccw ? "ccw" : "cw", lam, 100.0 * agree, lam / ev->lam0,
        ev->is_dup ? " [DUP]" : "");
  }
  oss << "  - Seamed boards (continuity < 0.1) passing the quarter-turn test "
         "(best agreement >= 75%, beating the other quarter turn by >= 5 "
         "points): "
      << seam_boards.size() << " (" << seam_dups << " duplicate draws):\n"
      << seam_oss.str();
  if (!seam_boards.empty()) {
    const auto [min_it, max_it] =
        std::minmax_element(seam_ratio.begin(), seam_ratio.end());
    const double rho = SpearmanRankCorrelation(seam_lam0, seam_lam);
    oss << FormatString(
               "    Seam summary: s > 0 -> observed ccw %d, observed cw %d; "
               "s < 0 -> observed ccw %d, observed cw %d\n",
               seam_table[0][0], seam_table[0][1], seam_table[1][0],
               seam_table[1][1])
        << FormatString(
               "    Seam summary: lambda/lambda_0 median %.3f, min %.3f, max "
               "%.3f; Spearman rho(lambda_0, observed lambda) = %s (n=%zu)\n",
               median_of_vec(seam_ratio), *min_it, *max_it,
               std::isfinite(rho) ? FormatString("%.3f", rho).c_str() : "n/a",
               seam_boards.size())
        << FormatString(
               "    Seam summary: P+ = {(1,2)} (outward offsets, right:fwd "
               "1:2) on %d of the %zu boards (%d of %zu distinct)\n",
               seam_p_plus_12, seam_boards.size(),
               seam_p_plus_12 - seam_p_plus_12_dups,
               seam_boards.size() - static_cast<size_t>(seam_dups));
  }
  if (generator_scoring) {
    AppendGeneratorScoringReport(items, &oss);
  }
}

void RunDimSurvey(int seed_start, int seed_end, int count_per_seed,
                  std::ostringstream* oss_ptr) {
  std::ostringstream& oss = *oss_ptr;
  struct DimEval {
    std::vector<Offset> pat;
    int seed = 0;
    bool is_dup = false;
    int n500 = 0;
    int n1000 = 0;
    int n2000 = 0;
    int n4000 = 0;
    double d_inner = 0.0;
    double d_outer = 0.0;
  };

  std::vector<DimEval> items;
  std::map<std::string, int> first_seen_idx;
  for (int seed = seed_start; seed <= seed_end; ++seed) {
    std::mt19937 rng(seed);
    for (int i = 0; i < count_per_seed; ++i) {
      auto pat = DrawRandomSurveyPattern(rng, /*allow_tangential=*/true);
      DimEval ev{};
      ev.pat = pat;
      ev.seed = seed;
      std::string key_str = FormatPatternStr(pat);
      auto it = first_seen_idx.find(key_str);
      if (it != first_seen_idx.end()) {
        ev.is_dup = true;
      } else {
        first_seen_idx[key_str] = static_cast<int>(items.size());
      }
      items.push_back(std::move(ev));
    }
  }

  ParallelFor(static_cast<int>(items.size()), [&](int idx) {
    DimEval& ev = items[idx];
    if (ev.is_dup) return;
    TrackingOptions topts{};
    topts.custom_annuli = {
        {125, 250}, {250, 500}, {500, 1000}, {1000, 2000}, {2000, 4000}};
    AnalysisResult res = RunStreamingBandAnalysis(
        4000, ev.pat, 4, {500, 1000, 2000, 4000}, {}, topts);
    ev.n500 = res.sampled_shells[0].total_runs_no_gray;
    ev.n1000 = res.sampled_shells[1].total_runs_no_gray;
    ev.n2000 = res.sampled_shells[2].total_runs_no_gray;
    ev.n4000 = res.sampled_shells[3].total_runs_no_gray;
    // §S3 annuli fits: D_outer on [500, 1000), [1000, 2000), [2000, 4000)
    // and D_inner on [125, 250), [250, 500), [500, 1000):
    ev.d_outer = FitAnnuliDimensionRange(res.dyadic_annuli, 500, 2000);
    ev.d_inner = FitAnnuliDimensionRange(res.dyadic_annuli, 125, 500);
  });

  for (size_t i = 0; i < items.size(); ++i) {
    if (items[i].is_dup) {
      int ref = first_seen_idx[FormatPatternStr(items[i].pat)];
      bool keep_dup = true;
      int keep_seed = items[i].seed;
      items[i] = items[ref];
      items[i].is_dup = keep_dup;
      items[i].seed = keep_seed;
    }
  }

  int total = 0, dup_count = 0, uniq_total = 0;
  int reg_i = 0, reg_ii = 0, inter_all = 0;
  int inter_grow_500 = 0, inter_grow_1000 = 0, inter_strict_mono = 0;
  int uniq_reg_i = 0, uniq_reg_ii = 0, uniq_inter_grow_500 = 0;
  int hist_bins[11] = {0};    // bins of width 0.1 from <1.05 to >=1.95
  int hist005_all[38] = {0};  // 0.05 bins centered at 0.50 .. 2.35
  int hist005_red[38] = {0};  // 0.05 bins for strict-growth intermediate subset
  std::ostringstream per_piece_oss;
  per_piece_oss << std::fixed << std::setprecision(6);
  for (const auto& ev : items) {
    ++total;
    if (ev.is_dup) {
      ++dup_count;
    } else {
      ++uniq_total;
    }
    int bin = static_cast<int>(std::floor((ev.d_outer - 0.95) / 0.10));
    bin = std::clamp(bin, 0, 10);
    ++hist_bins[bin];

    int b005 = static_cast<int>(std::floor((ev.d_outer - 0.475) / 0.05));
    b005 = std::clamp(b005, 0, 37);
    ++hist005_all[b005];

    bool is_red = false;
    if (ev.d_outer >= 1.85) {
      ++reg_ii;
      if (!ev.is_dup) ++uniq_reg_ii;
    } else if (ev.d_outer <= 1.15) {
      ++reg_i;
      if (!ev.is_dup) ++uniq_reg_i;
    } else {
      ++inter_all;
      if (ev.d_inner > 1.15 && ev.d_inner < 1.85) {
        if (ev.n4000 > ev.n500) {
          ++inter_grow_500;
          if (!ev.is_dup) ++uniq_inter_grow_500;
        }
        if (ev.n4000 > ev.n1000) ++inter_grow_1000;
        if (ev.n500 < ev.n1000 && ev.n1000 < ev.n2000 && ev.n2000 < ev.n4000) {
          ++inter_strict_mono;
          is_red = true;
          ++hist005_red[b005];
        }
      }
    }
    per_piece_oss << "PIECE seed=" << ev.seed << " dup=" << (ev.is_dup ? 1 : 0)
                  << " d_outer=" << ev.d_outer << " d_inner=" << ev.d_inner
                  << " n=" << ev.n500 << "," << ev.n1000 << "," << ev.n2000
                  << "," << ev.n4000 << " red=" << (is_red ? 1 : 0) << " P={"
                  << FormatPatternStr(ev.pat) << "}\n";
  }
  oss << "Dimension Survey (seeds " << seed_start << ".." << seed_end << ", "
      << count_per_seed << "/seed, total=" << total << ", unique=" << uniq_total
      << ", duplicates=" << dup_count << "):\n"
      << "  - D >= 1.85 (Regime II): " << reg_ii << " ("
      << (100.0 * reg_ii / std::max(1, total)) << "%, unique: " << uniq_reg_ii
      << ")\n"
      << "  - D <= 1.15 (Regime I):  " << reg_i << " ("
      << (100.0 * reg_i / std::max(1, total)) << "%, unique: " << uniq_reg_i
      << ")\n"
      << "  - Intermediate on outer window (1.15 < D < 1.85): " << inter_all
      << " (" << (100.0 * inter_all / std::max(1, total)) << "%)\n"
      << "  - Intermediate on both windows with N(4000) > N(500): "
      << inter_grow_500 << " (" << (100.0 * inter_grow_500 / std::max(1, total))
      << "%, unique: " << uniq_inter_grow_500 << ")\n"
      << "  - Intermediate on both windows with N(4000) > N(1000): "
      << inter_grow_1000 << " ("
      << (100.0 * inter_grow_1000 / std::max(1, total)) << "%)\n"
      << "  - Intermediate on both windows with strict growth "
         "N(500)<N(1000)<N(2000)<N(4000): "
      << inter_strict_mono << " ("
      << (100.0 * inter_strict_mono / std::max(1, total)) << "%)\n"
      << "  - Figure 10 D_outer histogram (<1.05, [1.05,1.15), ..., >=1.95):";
  for (int b = 0; b < 11; ++b) oss << " " << hist_bins[b];
  oss << "\n  - Figure 10 0.05-bin histogram (centers 0.50..2.35, all " << total
      << " pieces):";
  for (int b = 0; b < 38; ++b) oss << " " << hist005_all[b];
  oss << "\n  - Figure 10 0.05-bin histogram (centers 0.50..2.35, red subset "
      << inter_strict_mono << " pieces):";
  for (int b = 0; b < 38; ++b) oss << " " << hist005_red[b];
  oss << "\n" << per_piece_oss.str();
}

void RunStagedSurvey(int seed_start, int count_per_seed,
                     double persistence_max_run_exp,
                     std::ostringstream* oss_ptr) {
  std::ostringstream& oss = *oss_ptr;
  // §6.2 and §S3 Staged Survey:
  // Arm 1: All 384 one-offset mutations of P6 in [-4, 4]^2 \ {(0,0)}
  //        (4 deletions + 76 additions + 304 single-offset substitutions).
  // Arm 2: 40,000 random patterns with 3 <= |P| <= 6 in [-4, 4]^2 \ {(0,0)}
  //        drawn from Python's random.Random(1) (`PyMT19937(1)`).
  const std::vector<Offset> p6 =
      ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd);
  std::vector<Offset> pool80;
  pool80.reserve(80);
  for (int r = -4; r <= 4; ++r) {
    for (int f = -4; f <= 4; ++f) {
      if (r != 0 || f != 0) pool80.push_back({f, r});
    }
  }
  auto in_p6 = [&](const Offset& cand) {
    for (const Offset& o : p6) {
      if (o.right == cand.right && o.fwd == cand.fwd) return true;
    }
    return false;
  };
  auto passes_prefilter = [](const std::vector<Offset>& pat) {
    bool has_odd = false, has_out = false;
    for (const Offset& o : pat) {
      if ((std::abs(o.right) + std::abs(o.fwd)) % 2 == 1) has_odd = true;
      if (o.right >= 1) has_out = true;
    }
    return has_odd && has_out;
  };

  std::vector<std::vector<Offset>> mutations;
  mutations.reserve(384);
  // 4 deletions (|P| = 3):
  for (size_t idx = 0; idx < 4; ++idx) {
    std::vector<Offset> m;
    for (size_t j = 0; j < 4; ++j) {
      if (j != idx) m.push_back(p6[j]);
    }
    CanonicalizePattern(&m);
    mutations.push_back(std::move(m));
  }
  // 76 additions (|P| = 5):
  for (const Offset& cand : pool80) {
    if (in_p6(cand)) continue;
    auto m = p6;
    m.push_back(cand);
    CanonicalizePattern(&m);
    mutations.push_back(std::move(m));
  }
  // 304 single-offset substitutions (|P| = 4):
  for (size_t idx = 0; idx < 4; ++idx) {
    for (const Offset& cand : pool80) {
      if (in_p6(cand)) continue;
      auto m = p6;
      m[idx] = cand;
      CanonicalizePattern(&m);
      mutations.push_back(std::move(m));
    }
  }

  const bool quick_smoke = (count_per_seed > 0 && count_per_seed < 384);
  const int num_mut_to_test =
      quick_smoke ? count_per_seed : static_cast<int>(mutations.size());
  const int num_rand_to_test =
      (seed_start == 0)
          ? 0
          : (quick_smoke ? count_per_seed
                         : ((count_per_seed > 384) ? count_per_seed : 40000));

  PyMT19937 py_rng(1);
  const int kRandSizes[6] = {3, 4, 4, 5, 5, 6};
  std::vector<std::vector<Offset>> rand_pats;
  rand_pats.reserve(num_rand_to_test);
  std::set<std::string> seen_rand;
  int rand_prefiltered_draws = 0;
  int rand_dup_discarded = 0;
  while (rand_prefiltered_draws < num_rand_to_test) {
    int m = kRandSizes[py_rng.randbelow(6)];
    auto cand = py_rng.sample_pool80(pool80, m);
    if (!passes_prefilter(cand)) continue;
    ++rand_prefiltered_draws;
    if (!seen_rand.insert(FormatPatternStr(cand)).second) {
      ++rand_dup_discarded;
      continue;
    }
    rand_pats.push_back(std::move(cand));
  }

  struct StagedItem {
    std::vector<Offset> pat;
    bool pre_ok = false;
    bool s1_ok = false;
    bool s2_ok = false;
    bool s3_ok = false;
    double d_outer = 0.0;
    double d_s3 = 0.0;
    double run_exp_s3 = 0.0;
    int best_m = -1;
    double best_lambda = 0.0;
    double best_agree = 0.0;
    double qt_agree = 0.0;
    double rad_agree = 0.0;
    bool is_qt_spiral = false;
    bool is_pure_dilation = false;
    bool is_ray_fan = false;
    bool is_rad_self_sim = false;
    bool persists_1e5 = false;
    // The same test without the upper bound on the run exponent.
    bool persists_1e5_no_bound = false;
    double run_exp_1e5 = 0.0;
    double d_1e5 = 0.0;
    bool is_top_dilation = false;  // One of the 15 strongest pure dilations.
    int n_runs_25k = 0;
    int n_runs_100k = 0;
    double w_6400 = 0.0;
    double w_25600 = 0.0;
  };

  auto evaluate_staged_batch = [&](std::vector<StagedItem>* batch) {
    ParallelFor(static_cast<int>(batch->size()), [&](int idx) {
      StagedItem& it = (*batch)[idx];
      if (!passes_prefilter(it.pat)) return;
      it.pre_ok = true;

      // Stage 1: k <= 750 (1501^2), custom annuli [125, 250), [250, 500)
      // §S3: gray <= 40%, 12 <= N(750) <= 600, N(750) >= 1.15 N(250),
      // w(250) <= 30% and mu(125, 250) in (-0.97, -0.1).
      TrackingOptions t1{};
      t1.custom_annuli = {{125, 250}, {250, 500}};
      AnalysisResult r1 =
          RunStreamingBandAnalysis(750, it.pat, 4, {250, 750}, {}, t1);
      int n250 = r1.sampled_shells[0].total_runs_no_gray;
      int n750 = r1.sampled_shells[1].total_runs_no_gray;
      double g750 = 100.0 * r1.sampled_shells[1].gray_cnt / (8.0 * 750);
      double w125 = GetAnnulus2DWallDensity(r1.dyadic_annuli, 125, 250);
      double w250 = GetAnnulus2DWallDensity(r1.dyadic_annuli, 250, 500);
      if (w125 <= 0.0 || w250 <= 0.0) return;
      double mu1 = std::log2(w250 / w125);
      if (g750 > 40.0 || n750 < 12 || n750 > 600 || n750 < 1.15 * n250 ||
          w250 > 0.30 || mu1 <= -0.97 || mu1 >= -0.10) {
        return;
      }
      it.s1_ok = true;

      // Stage 2: k <= 4000 (8001^2), custom annuli [125, 250)..[2000, 4000)
      // §S3: gray <= 6%, 16 <= N(4,000) <= 600, N(4,000) >= 1.25 N(2,000),
      // N(2,000) >= 1.125 N(1,000), two-point run exponent in [0.3, 1.1] over
      // [1,000, 4,000], mu(500, 2,000) in (-0.85, -0.25), mu(1,000, 2,000) in
      // (-1, -0.15) and w(2,000) <= 4%.
      TrackingOptions t2{};
      t2.custom_annuli = {
          {125, 250}, {250, 500}, {500, 1000}, {1000, 2000}, {2000, 4000}};
      AnalysisResult r2 =
          RunStreamingBandAnalysis(4000, it.pat, 4, {1000, 2000, 4000}, {}, t2);
      int n1000 = r2.sampled_shells[0].total_runs_no_gray;
      int n2000 = r2.sampled_shells[1].total_runs_no_gray;
      int n4000 = r2.sampled_shells[2].total_runs_no_gray;
      double g4000 = 100.0 * r2.sampled_shells[2].gray_cnt / (8.0 * 4000);
      if (n1000 <= 0 || n2000 <= 0 || n4000 <= 0) return;
      double run_exp2 = 0.5 * std::log2(static_cast<double>(n4000) / n1000);
      double w500 = GetAnnulus2DWallDensity(r2.dyadic_annuli, 500, 1000);
      double w1000 = GetAnnulus2DWallDensity(r2.dyadic_annuli, 1000, 2000);
      double w2000 = GetAnnulus2DWallDensity(r2.dyadic_annuli, 2000, 4000);
      if (w500 <= 0.0 || w1000 <= 0.0 || w2000 <= 0.0) return;
      double mu_500_2000 = 0.5 * std::log2(w2000 / w500);
      double mu_1000_2000 = std::log2(w2000 / w1000);
      double d_outer = 2.0 + mu_500_2000;
      if (g4000 > 6.0 || n4000 < 16 || n4000 > 600 || n4000 < 1.25 * n2000 ||
          n2000 < 1.125 * n1000 || run_exp2 < 0.30 || run_exp2 > 1.10 ||
          mu_500_2000 <= -0.85 || mu_500_2000 >= -0.25 ||
          mu_1000_2000 <= -1.00 || mu_1000_2000 >= -0.15 || w2000 > 0.04) {
        return;
      }
      it.s2_ok = true;
      it.d_outer = d_outer;

      // Stage 3: k <= 12500 (25001^2), custom annuli [1562, 3125),
      // [6250, 12500)
      // §S3: N(2,000) < N(4,000) < N(8,000) < N(12,500), two-point run
      // exponent >= 0.25 over [4,000, 12,500], and mu(1,562, 6,250) in
      // (-0.9, -0.3).
      TrackingOptions t3{};
      t3.custom_annuli = {{1562, 3125}, {6250, 12500}};
      AnalysisResult r3 = RunStreamingBandAnalysis(
          12500, it.pat, 4, {2000, 4000, 8000, 12500}, {}, t3);
      int n8000 = r3.sampled_shells[2].total_runs_no_gray;
      int n12500 = r3.sampled_shells[3].total_runs_no_gray;
      if (n8000 <= 0 || n12500 <= 0) return;
      double run_exp3 = std::log(static_cast<double>(n12500) / n4000) /
                        std::log(12500.0 / 4000.0);
      double w1562 = GetAnnulus2DWallDensity(r3.dyadic_annuli, 1562, 3125);
      double w6250 = GetAnnulus2DWallDensity(r3.dyadic_annuli, 6250, 12500);
      if (w1562 <= 0.0 || w6250 <= 0.0) return;
      double mu_s3 = 0.5 * std::log2(w6250 / w1562);
      double d_s3 = 2.0 + mu_s3;
      if (!(n2000 < n4000 && n4000 < n8000 && n8000 < n12500) ||
          run_exp3 < 0.25 || mu_s3 <= -0.90 || mu_s3 >= -0.30) {
        return;
      }
      it.s3_ok = true;
      it.d_s3 = d_s3;
      it.run_exp_s3 = run_exp3;

      // 3001^2 scale-invariance classification (80 <= r <= 1500/lambda,
      // 1.3 <= lambda <= 4.0):
      // Below 75% best agreement nothing is recorded. At or above 75%, a
      // best map that is a quarter turn (m = 1 or 3) marks a logarithmic
      // spiral; a best map that is a pure dilation (m = 0) or a half turn
      // (m = 2) marks a radial self-similarity. It is a ray-like fan if the
      // lambdas at which that map comes within two percentage points of its
      // maximum (its 2pt range) span a factor of at least 1.5 or reach the
      // lower end 1.30 of the grid (a flat curve, or one that only rises
      // toward lambda = 1, where every board agrees with itself: no scale
      // factor), and pure dilation otherwise (§S3).
      CropWindow req{-1500, 1500, -1500, 1500, {}};
      AnalysisResult r_cls =
          RunStreamingBandAnalysis(1500, it.pat, 4, {1500}, req);
      ScaleInvarianceScanResult sc =
          ScanScaleInvariance(r_cls.crop, 80, -1500, 1.30, 4.00, 0.02);
      it.best_m = sc.best_m;
      it.best_lambda = sc.best_lambda[sc.best_m];
      it.best_agree = sc.best_agree[sc.best_m];
      it.qt_agree = std::max(sc.best_agree[1], sc.best_agree[3]);
      it.rad_agree = std::max(sc.best_agree[0], sc.best_agree[2]);
      if (it.best_agree >= 0.75) {
        if (it.best_m == 1 || it.best_m == 3) {
          it.is_qt_spiral = true;
        } else {
          it.is_rad_self_sim = true;
          const double lo = sc.best_lambda_lo[sc.best_m];
          const double hi = sc.best_lambda_hi[sc.best_m];
          if (lo > 0.0 && (hi >= 1.5 * lo - 1e-9 || lo <= 1.30 + 1e-9)) {
            it.is_ray_fan = true;
          } else {
            it.is_pure_dilation = true;
          }
        }
      }
    });
  };

  std::vector<StagedItem> mut_items(num_mut_to_test);
  for (int i = 0; i < num_mut_to_test; ++i) mut_items[i].pat = mutations[i];
  evaluate_staged_batch(&mut_items);

  const int num_rand_unique = static_cast<int>(rand_pats.size());
  std::vector<StagedItem> rand_items(num_rand_unique);
  for (int i = 0; i < num_rand_unique; ++i) rand_items[i].pat = rand_pats[i];
  evaluate_staged_batch(&rand_items);

  // k = 10^5 persistence check on Stage 3 survivors (unless quick_smoke):
  // §S3: The two-point run exponent over [25,000, 10^5] is at least 0.2 and
  // below persistence_max_run_exp (1 by default; no upper bound if it is not
  // positive or not finite), and eta(6,400, 25,600) in (-0.95, -0.2). The
  // count without the upper bound is reported as well.
  const bool run_exp_bounded =
      std::isfinite(persistence_max_run_exp) && persistence_max_run_exp > 0.0;
  if (!quick_smoke) {
    std::vector<StagedItem*> s3_ptrs;
    for (auto& it : mut_items) {
      if (it.s3_ok && it.is_qt_spiral) s3_ptrs.push_back(&it);
    }
    std::vector<StagedItem*> pure_dil_ptrs;
    for (auto& it : rand_items) {
      if (it.s3_ok && it.is_qt_spiral) {
        s3_ptrs.push_back(&it);
      } else if (it.s3_ok && it.is_pure_dilation) {
        pure_dil_ptrs.push_back(&it);
      }
    }
    std::stable_sort(pure_dil_ptrs.begin(), pure_dil_ptrs.end(),
                     [](const StagedItem* a, const StagedItem* b) {
                       return a->best_agree > b->best_agree;
                     });
    const size_t top_dil = std::min<size_t>(15, pure_dil_ptrs.size());
    for (size_t i = 0; i < top_dil; ++i) {
      s3_ptrs.push_back(pure_dil_ptrs[i]);
      pure_dil_ptrs[i]->is_top_dilation = true;
    }
    // Every other Stage 3 survivor is followed to k = 10^5 as well (§6.2 and
    // §S3). The quarter-turn spirals and the 15 strongest pure dilations come
    // first and keep their separate counts in the report.
    for (size_t i = top_dil; i < pure_dil_ptrs.size(); ++i) {
      s3_ptrs.push_back(pure_dil_ptrs[i]);
    }
    for (auto& it : mut_items) {
      if (it.s3_ok && !it.is_qt_spiral) s3_ptrs.push_back(&it);
    }
    for (auto& it : rand_items) {
      if (it.s3_ok && !it.is_qt_spiral && !it.is_pure_dilation) {
        s3_ptrs.push_back(&it);
      }
    }
    ParallelFor(static_cast<int>(s3_ptrs.size()), [&](int idx) {
      StagedItem* it = s3_ptrs[idx];
      TrackingOptions t5{};
      t5.custom_annuli = {{6400, 12800}, {25600, 51200}};
      AnalysisResult r5 =
          RunStreamingBandAnalysis(100000, it->pat, 4, {25000, 100000}, {}, t5);
      int n25k = r5.sampled_shells[0].total_runs_no_gray;
      int n100k = r5.sampled_shells[1].total_runs_no_gray;
      double w6400 = GetAnnulus2DWallDensity(r5.dyadic_annuli, 6400, 12800);
      double w25600 = GetAnnulus2DWallDensity(r5.dyadic_annuli, 25600, 51200);
      it->n_runs_25k = n25k;
      it->n_runs_100k = n100k;
      it->w_6400 = w6400;
      it->w_25600 = w25600;
      if (n25k > 0 && n100k > 0 && w6400 > 0.0 && w25600 > 0.0) {
        it->run_exp_1e5 = 0.5 * std::log2(static_cast<double>(n100k) / n25k);
        double mu_1e5 = 0.5 * std::log2(w25600 / w6400);
        it->d_1e5 = 2.0 + mu_1e5;
        if (it->run_exp_1e5 >= 0.20 && mu_1e5 > -0.95 && mu_1e5 < -0.20) {
          it->persists_1e5_no_bound = true;
          if (!run_exp_bounded || it->run_exp_1e5 < persistence_max_run_exp) {
            it->persists_1e5 = true;
          }
        }
      }
    });
  }

  // One line per Stage 3 survivor: class, scale scan, and the k = 10^5 check.
  auto format_survivor = [](std::ostringstream* o, const StagedItem& it) {
    *o << " P={" << FormatPatternStr(it.pat) << "} class="
       << (it.is_qt_spiral
               ? "quarter-turn"
               : (it.is_pure_dilation ? "pure-dilation"
                                      : (it.is_ray_fan ? "ray-fan" : "none")))
       << " m=" << it.best_m << " lam=" << it.best_lambda
       << " ag=" << (100.0 * it.best_agree) << "% D_s3=" << it.d_s3
       << " persists_1e5=" << (it.persists_1e5 ? "yes" : "no")
       << " persists_1e5_no_run_exp_bound="
       << (it.persists_1e5_no_bound ? "yes" : "no")
       << " (1-a=" << it.run_exp_1e5 << ", D=" << it.d_1e5
       << ", N(25000)=" << it.n_runs_25k << ", N(100000)=" << it.n_runs_100k
       << ")\n";
  };

  int mut_pre = 0, mut_s1 = 0, mut_s2 = 0, mut_s3 = 0;
  int mut_qt = 0, mut_rad = 0, mut_persist = 0, mut_s3_persist = 0;
  int mut_s3_persist_no_bound = 0;
  std::ostringstream mut_survivors_oss;
  mut_survivors_oss << std::fixed << std::setprecision(3);
  for (size_t i = 0; i < mut_items.size(); ++i) {
    const auto& it = mut_items[i];
    if (it.pre_ok) ++mut_pre;
    if (it.s1_ok) ++mut_s1;
    if (it.s2_ok) ++mut_s2;
    if (it.s3_ok) {
      ++mut_s3;
      if (it.persists_1e5) ++mut_s3_persist;
      if (it.persists_1e5_no_bound) ++mut_s3_persist_no_bound;
      if (it.is_qt_spiral) {
        ++mut_qt;
        if (it.persists_1e5) ++mut_persist;
      }
      if (it.is_rad_self_sim) ++mut_rad;
      mut_survivors_oss << "    mutation=#" << (i + 1);
      format_survivor(&mut_survivors_oss, it);
    }
  }

  int rand_pre = 0, rand_s1 = 0, rand_s2 = 0, rand_s3 = 0;
  int rand_qt = 0, rand_qt_ccw = 0, rand_qt_cw = 0;
  int rand_pure_dil = 0, rand_pure_dil_m0 = 0, rand_ray_fan = 0, rand_none = 0;
  // rand_dil_persist counts only the 15 strongest pure dilations, which were
  // the only ones followed before every survivor was.
  int rand_qt_persist = 0, rand_dil_persist = 0;
  int rand_s3_persist = 0, rand_dil_persist_all = 0, rand_fan_persist = 0,
      rand_none_persist = 0;
  int rand_s3_persist_no_bound = 0;
  std::ostringstream rand_survivors_oss;
  rand_survivors_oss << std::fixed << std::setprecision(3);
  for (int i = 0; i < num_rand_unique; ++i) {
    const auto& it = rand_items[i];
    if (it.pre_ok) ++rand_pre;
    if (it.s1_ok) ++rand_s1;
    if (it.s2_ok) ++rand_s2;
    if (it.s3_ok) {
      ++rand_s3;
      if (it.persists_1e5) ++rand_s3_persist;
      if (it.persists_1e5_no_bound) ++rand_s3_persist_no_bound;
      if (it.is_qt_spiral) {
        ++rand_qt;
        if (it.best_m == 1) ++rand_qt_ccw;
        if (it.best_m == 3) ++rand_qt_cw;
        if (it.persists_1e5) ++rand_qt_persist;
      } else if (it.is_pure_dilation) {
        ++rand_pure_dil;
        if (it.best_m == 0) ++rand_pure_dil_m0;
        if (it.persists_1e5) {
          ++rand_dil_persist_all;
          if (it.is_top_dilation) ++rand_dil_persist;
        }
      } else if (it.is_ray_fan) {
        ++rand_ray_fan;
        if (it.persists_1e5) ++rand_fan_persist;
      } else {
        ++rand_none;
        if (it.persists_1e5) ++rand_none_persist;
      }
      rand_survivors_oss << "    draw=#" << (i + 1);
      format_survivor(&rand_survivors_oss, it);
    }
  }

  oss << "Staged Survey (§6.2 & §S3):\n"
      << "  1. P6 One-Offset Mutations (tested=" << num_mut_to_test
      << "/384: 4 deletions + 76 additions + 304 substitutions):\n"
      << "     - Pre-filter (odd + outward): " << mut_pre << "\n"
      << "     - Stage 1 (k <= 750):         " << mut_s1 << "\n"
      << "     - Stage 2 (k <= 4,000):       " << mut_s2 << "\n"
      << "     - Stage 3 (k <= 12,500):      " << mut_s3 << "\n"
      << "     - 3001^2 classification:      " << mut_qt
      << " quarter-turn spirals, " << mut_rad << " radial/half-turn\n"
      << "     - Persist at k = 10^5:        " << mut_persist << " / " << mut_qt
      << " quarter-turn spirals\n"
      << "  2. Random Patterns from PyMT19937(1) (drawn="
      << rand_prefiltered_draws << "/40000, unique=" << num_rand_unique
      << ", duplicates discarded=" << rand_dup_discarded << "):\n"
      << "     - Pre-filter (odd + outward): " << rand_pre << "\n"
      << "     - Stage 1 (k <= 750):         " << rand_s1 << "\n"
      << "     - Stage 2 (k <= 4,000):       " << rand_s2 << "\n"
      << "     - Stage 3 (k <= 12,500):      " << rand_s3 << "\n"
      << "     - 3001^2 classification:      " << rand_qt
      << " quarter-turn spirals (" << rand_qt_ccw << " ccw, " << rand_qt_cw
      << " cw; " << rand_qt_persist << " persist at k=10^5), " << rand_pure_dil
      << " pure-dilation (" << rand_pure_dil_m0 << " with m=0, "
      << (rand_pure_dil - rand_pure_dil_m0) << " with m=2; " << rand_dil_persist
      << "/15 strongest persist at k=10^5), " << rand_ray_fan
      << " ray-like fans, " << rand_none
      << " without detected self-similarity\n"
      << "  3. Random Stage 3 Survivors:\n"
      << rand_survivors_oss.str()
      << "  4. Every Stage 3 survivor followed to k = 10^5:\n";
  if (quick_smoke) {
    oss << "     - skipped (quick smoke run)\n";
  } else {
    oss << "     - Persistence test: run exponent over [25,000, 10^5] >= 0.2"
        << (run_exp_bounded
                ? FormatString(" and < %.3g", persistence_max_run_exp)
                : std::string(" (no upper bound)"))
        << ", eta(6,400, 25,600) in (-0.95, -0.2)\n"
        << "     - Without the upper bound on the run exponent: mutations "
        << mut_s3_persist_no_bound << " / " << mut_s3 << ", random "
        << rand_s3_persist_no_bound << " / " << rand_s3 << " persist\n"
        << "     - Mutations: " << mut_s3_persist << " / " << mut_s3
        << " persist\n"
        << "     - Random:    " << rand_s3_persist << " / " << rand_s3
        << " persist (quarter-turn " << rand_qt_persist << "/" << rand_qt
        << ", pure-dilation " << rand_dil_persist_all << "/" << rand_pure_dil
        << ", ray-like fans " << rand_fan_persist << "/" << rand_ray_fan
        << ", none " << rand_none_persist << "/" << rand_none << ")\n";
  }
  oss << "  5. Mutation Stage 3 Survivors:\n" << mut_survivors_oss.str();
}

}  // namespace

void SetParallelThreads(int num_threads) {
  g_parallel_threads = std::max(0, num_threads);
}

bool RunSurveyMode(const std::string& survey_type, int seed_start, int seed_end,
                   int count_per_seed, std::string* report,
                   SurveyLambdaGrid spiral_lambda_grid,
                   double staged_persistence_max_run_exp,
                   bool spiral_generator_scoring) {
  std::ostringstream oss;
  oss << std::fixed << std::setprecision(2);
  if (survey_type == "spiral") {
    RunSpiralSurvey(seed_start, seed_end, count_per_seed, spiral_lambda_grid,
                    spiral_generator_scoring, &oss);
  } else if (survey_type == "dim") {
    RunDimSurvey(seed_start, seed_end, count_per_seed, &oss);
  } else if (survey_type == "staged") {
    RunStagedSurvey(seed_start, count_per_seed, staged_persistence_max_run_exp,
                    &oss);
  } else {
    if (report) *report = "Unknown survey_type: " + survey_type + "\n";
    return false;
  }
  if (report) *report = oss.str();
  return true;
}

void ComputeInitialTerms(const std::vector<Offset>& offsets, int origin_seed,
                         int num_terms, std::vector<int64_t>* b_terms,
                         std::vector<int64_t>* r_terms,
                         std::vector<int64_t>* gray_terms, int num_gray) {
  b_terms->clear();
  r_terms->clear();
  if (gray_terms != nullptr) gray_terms->clear();
  const size_t need_gray = (gray_terms != nullptr && num_gray > 0)
                               ? static_cast<size_t>(num_gray)
                               : 0;
  // The board of shell max_k is final, so the smallest indices of each
  // colour are read from it; max_k doubles until enough are found (a piece
  // with fewer than num_gray gray cells up to shell kMaxShell gets fewer).
  constexpr int64_t kMaxShell = 4096;
  for (int64_t max_k = 16; max_k <= kMaxShell; max_k *= 2) {
    CropWindow req{-max_k, max_k, -max_k, max_k, {}};
    AnalysisResult res =
        RunStreamingBandAnalysis(max_k, offsets, origin_seed, {max_k}, req);
    const int64_t w = res.crop.width();
    const int64_t n_end = (2 * max_k + 1) * (2 * max_k + 1);
    b_terms->clear();
    r_terms->clear();
    if (gray_terms != nullptr) gray_terms->clear();
    for (int64_t n = 0; n < n_end; ++n) {
      int64_t x, y, k;
      int dir;
      SpiralIndexToCoords(n, x, y, dir, k, origin_seed);
      const uint8_t c = res.crop.pixels[(max_k - y) * w + (x + max_k)];
      if (c == 1) b_terms->push_back(n);
      if (c == 2) r_terms->push_back(n);
      if (c == 0 && gray_terms != nullptr && gray_terms->size() < need_gray) {
        gray_terms->push_back(n);
      }
    }
    const bool enough_br = static_cast<int>(b_terms->size()) >= num_terms &&
                           static_cast<int>(r_terms->size()) >= num_terms;
    const bool enough_gray =
        gray_terms == nullptr || gray_terms->size() >= need_gray;
    if (enough_br && (enough_gray || max_k * 2 > kMaxShell)) break;
  }
  if (static_cast<int>(b_terms->size()) > num_terms) b_terms->resize(num_terms);
  if (static_cast<int>(r_terms->size()) > num_terms) r_terms->resize(num_terms);
}

std::string FormatInitialTermsTable(int num_terms, int num_gray) {
  struct Piece {
    const char* name;
    const char* offsets;  // right:fwd
    int origin_seed;      // 4 = null seed, 5 = symmetrized seed A(0) = K
  };
  const Piece kPieces[] = {
      {"K_in", "-1:2,-1:-2,-2:1,-2:-1", 4},
      {"K_out", "1:2,1:-2,2:1,2:-1", 4},
      {"K_fwd", "1:2,-1:2,2:1,-2:1", 4},
      {"K_bwd", "1:-2,-1:-2,2:-1,-2:-1", 4},
      {"P6", "2:4,1:3,1:2,-4:-1", 4},
      {"K, A(0) = K", "1:2,1:-2,2:1,2:-1,-1:2,-1:-2,-2:1,-2:-1", 5},
  };
  auto join = [](const std::vector<int64_t>& v) {
    std::string out;
    for (size_t i = 0; i < v.size(); ++i) {
      if (i > 0) out += ", ";
      out += std::to_string(v[i]);
    }
    return out;
  };
  std::ostringstream oss;
  oss << "Initial terms (Table S7, §S10) of the placement sequences of §2: "
         "b_t and r_t are the "
         "indices of the\n(t+1)-th Black and Red placements, t = 0.."
      << (num_terms - 1) << ", and the first " << num_gray
      << " gray indices; null seed A(0) = empty,\nexcept for the knight K "
         "under its own seed A(0) = K (the symmetrized seed):\n"
      << "| Piece | P (right:fwd) | b_t | r_t | gray |\n"
      << "| --- | --- | --- | --- | --- |\n";
  for (const Piece& pc : kPieces) {
    std::vector<int64_t> b, r, g;
    ComputeInitialTerms(ParseOffsetList(pc.offsets, OffsetOrder::kRightFwd),
                        pc.origin_seed, num_terms, &b, &r, &g, num_gray);
    oss << "| " << pc.name << " | " << pc.offsets << " | " << join(b) << " | "
        << join(r) << " | " << join(g) << " |\n";
  }
  return oss.str();
}

}  // namespace red_black_spiral
