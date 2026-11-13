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

#include <unistd.h>  // getpid, truncate

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "fractal_band_analyzer_lib.h"  // NOLINT(build/include)

namespace red_black_spiral {
namespace {

int g_test_failures = 0;

#define EXPECT_EQ(a, b)                                                     \
  do {                                                                      \
    auto val_a = (a);                                                       \
    auto val_b = (b);                                                       \
    if (val_a != val_b) {                                                   \
      std::cerr << __FILE__ << ":" << __LINE__ << ": EXPECT_EQ(" #a ", " #b \
                << ") failed: " << val_a << " != " << val_b << "\n";        \
      ++g_test_failures;                                                    \
    }                                                                       \
  } while (0)

#define ASSERT_EQ(a, b)                                                     \
  do {                                                                      \
    auto val_a = (a);                                                       \
    auto val_b = (b);                                                       \
    if (val_a != val_b) {                                                   \
      std::cerr << __FILE__ << ":" << __LINE__ << ": ASSERT_EQ(" #a ", " #b \
                << ") failed: " << val_a << " != " << val_b << "\n";        \
      ++g_test_failures;                                                    \
      return;                                                               \
    }                                                                       \
  } while (0)

// Plain reference implementation of the placement rule: a full board, every
// attack (forward *and* backward) marked explicitly, no shortcuts. Returns the
// color (0=Gray, 1=Black, 2=Red) of every spiral index below
// (2*max_k + 1)^2. If `max_round_gap` is given, it receives the largest
// round-end pointer gap |b_t - r_t| over the rounds whose trailing placement
// lies below (2*max_k + 1)^2.
std::vector<uint8_t> BruteForceColors(int64_t max_k,
                                      const std::vector<Offset>& offsets,
                                      int origin_seed,
                                      int64_t* max_round_gap = nullptr) {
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
    int64_t x, y, k;
    int dir;
    SpiralIndexToCoords(n, x, y, dir, k, origin_seed);
    if (dir == 4) return;  // null seed: the origin casts no attacks
    if (dir == 5) {
      for (int u = 0; u < 4; ++u) {
        for (const Offset& off : offsets) {
          Vec2 v = RotateOffset(off.fwd, off.right, u);
          int64_t t = CoordsToSpiralIndex(x + v.dx, y + v.dy);
          if (t >= 0 && t < m) (color == 1 ? att_b : att_r)[t] = 1;
        }
      }
      return;
    }
    for (const Offset& off : offsets) {
      Vec2 v = RotateOffset(off.fwd, off.right, dir);
      int64_t t = CoordsToSpiralIndex(x + v.dx, y + v.dy);
      if (t >= 0 && t < m) (color == 1 ? att_b : att_r)[t] = 1;
    }
  };
  int64_t p_b = -1, p_r = -1;
  int64_t gap = 0;
  while (p_b < visible_n || p_r < visible_n) {
    int64_t n = p_b + 1;
    while (n < m && (occ[n] || att_r[n])) n++;
    if (n >= m) break;
    place(n, 1);
    p_b = n;
    n = p_r + 1;
    while (n < m && (occ[n] || att_b[n])) n++;
    if (n >= m) break;
    place(n, 2);
    p_r = n;
    if (std::min(p_b, p_r) < visible_n) {
      gap = std::max(gap, std::abs(p_b - p_r));
    }
  }
  if (max_round_gap != nullptr) *max_round_gap = gap;
  occ.resize(visible_n);
  return occ;
}

// Compares the streaming simulator's full-board crop with the brute-force
// reference, cell by cell.
void ExpectStreamingMatchesBruteForce(int64_t max_k,
                                      const std::vector<Offset>& offsets,
                                      int origin_seed) {
  CropWindow crop_req{};
  crop_req.x_min = -max_k;
  crop_req.x_max = max_k;
  crop_req.y_min = -max_k;
  crop_req.y_max = max_k;
  AnalysisResult res =
      RunStreamingBandAnalysis(max_k, offsets, origin_seed, {}, crop_req);
  std::vector<uint8_t> ref = BruteForceColors(max_k, offsets, origin_seed);
  const int64_t w = res.crop.width();
  int64_t mismatches = 0;
  int64_t first_bad = -1;
  for (int64_t y = -max_k; y <= max_k; ++y) {
    for (int64_t x = -max_k; x <= max_k; ++x) {
      const uint8_t got = res.crop.pixels[(max_k - y) * w + (x + max_k)];
      const int64_t n = CoordsToSpiralIndex(x, y);
      if (got != ref[n]) {
        if (first_bad < 0 || n < first_bad) first_bad = n;
        ++mismatches;
      }
    }
  }
  if (mismatches != 0) {
    std::cerr << "Mismatch for seed=" << origin_seed
              << " first mismatching spiral index=" << first_bad << "\n";
  }
  EXPECT_EQ(mismatches, 0);
}

void TestSpiralCoordinateRoundTrip() {
  std::printf("[ RUN      ] SpiralCoordinateRoundTrip\n");
  for (int64_t n = 0; n < 5000; ++n) {
    int64_t x = 0, y = 0, k = 0;
    int dir = 0;
    SpiralIndexToCoords(n, x, y, dir, k, 4);
    EXPECT_EQ(CoordsToSpiralIndex(x, y), n);
  }
  std::printf("[       OK ] SpiralCoordinateRoundTrip\n");
}

void TestStreamingMatchesBruteForceFractalSpiral() {
  std::printf("[ RUN      ] StreamingMatchesBruteForceFractalSpiral\n");
  const std::vector<Offset> piece = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  for (int seed : {4, 0, 1, 2, 3}) {
    ExpectStreamingMatchesBruteForce(300, piece, seed);
  }
  std::printf("[       OK ] StreamingMatchesBruteForceFractalSpiral\n");
}

void TestStreamingMatchesBruteForceSemiKnights() {
  std::printf("[ RUN      ] StreamingMatchesBruteForceSemiKnights\n");
  const std::vector<std::vector<Offset>> pieces = {
      {{2, 1}, {2, -1}, {1, 2}, {1, -2}},      // Forward Knight
      {{-2, 1}, {-2, -1}, {-1, 2}, {-1, -2}},  // Backward Knight
      {{2, 1}, {-2, 1}, {1, 2}, {-1, 2}},      // Outward-Flank Knight
      {{2, -1}, {-2, -1}, {1, -2}, {-1, -2}},  // Inward-Flank Knight
  };
  for (const auto& piece : pieces) {
    ExpectStreamingMatchesBruteForce(250, piece, 4);
    ExpectStreamingMatchesBruteForce(250, piece, 1);
  }
  std::printf("[       OK ] StreamingMatchesBruteForceSemiKnights\n");
}

void TestStreamingMatchesBruteForceOeisKnight() {
  std::printf("[ RUN      ] StreamingMatchesBruteForceOeisKnight\n");
  const std::vector<Offset> knight = {{2, 1},  {2, -1},  {1, 2},  {1, -2},
                                      {-2, 1}, {-2, -1}, {-1, 2}, {-1, -2}};
  ExpectStreamingMatchesBruteForce(250, knight, 1);
  std::vector<uint8_t> ref = BruteForceColors(60, knight, 1);
  // First terms of OEIS A392177 (Black squares).
  const int64_t a392177[] = {0,  2,  5,  9,  11, 15, 20, 21, 30, 31, 36, 40,
                             42, 47, 48, 50, 56, 61, 65, 67, 69, 70, 71, 75};
  int64_t idx = 0;
  for (int64_t n = 0; n < 80 && idx < 24; ++n) {
    if (ref[n] == 1) {
      EXPECT_EQ(n, a392177[idx++]);
    }
  }
  EXPECT_EQ(idx, 24);
  std::printf("[       OK ] StreamingMatchesBruteForceOeisKnight\n");
}

// Pieces whose offsets reach around the corners from farther away than the
// fixed six-cell margin of earlier releases: a d = 4 pattern with (-4, 4) and
// (4, -4), a d = 6 pattern, and a dense 48-offset pattern (more offsets than
// the fixed shift table of earlier releases could hold).
void TestStreamingMatchesBruteForceWideOffsets() {
  std::printf("[ RUN      ] StreamingMatchesBruteForceWideOffsets\n");
  const std::vector<Offset> wide4 = ParseOffsetList(
      "-4:4,3:-1,2:-4,4:2,4:3,3:-4,2:3,4:-4,1:0", OffsetOrder::kRightFwd);
  ASSERT_EQ(wide4.size(), 9u);
  for (int seed : {4, 1}) {
    ExpectStreamingMatchesBruteForce(200, wide4, seed);
  }
  const std::vector<Offset> wide6 = ParseOffsetList(
      "-6:-6,-6:6,5:-6,1:2,0:-6,6:1,-1:5", OffsetOrder::kRightFwd);
  ASSERT_EQ(wide6.size(), 7u);
  ExpectStreamingMatchesBruteForce(160, wide6, 4);
  std::vector<Offset> dense;
  for (int right = -3; right <= 3; ++right) {
    for (int fwd = -3; fwd <= 3; ++fwd) {
      if (right != 0 || fwd != 0) dense.push_back({fwd, right});
    }
  }
  ASSERT_EQ(dense.size(), 48u);
  ExpectStreamingMatchesBruteForce(120, dense, 4);
  std::printf("[       OK ] StreamingMatchesBruteForceWideOffsets\n");
}

// The reported Δ_max must be the exact maximum over all rounds, including the
// rounds played inside the word-parallel fast path.
void TestMaxPointerGapMatchesBruteForce() {
  std::printf("[ RUN      ] MaxPointerGapMatchesBruteForce\n");
  const std::vector<Offset> p6 = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  int64_t ref_gap = 0;
  BruteForceColors(750, p6, 4, &ref_gap);
  AnalysisResult res = RunStreamingBandAnalysis(750, p6, 4, {750});
  EXPECT_EQ(res.max_pointer_gap, ref_gap);
  EXPECT_EQ(ref_gap, 6748);
  const std::vector<Offset> wide4 = ParseOffsetList(
      "-4:4,3:-1,2:-4,4:2,4:3,3:-4,2:3,4:-4,1:0", OffsetOrder::kRightFwd);
  BruteForceColors(200, wide4, 1, &ref_gap);
  res = RunStreamingBandAnalysis(200, wide4, 1, {200});
  EXPECT_EQ(res.max_pointer_gap, ref_gap);
  std::printf("[       OK ] MaxPointerGapMatchesBruteForce\n");
}

void TestParseOffsetList() {
  std::printf("[ RUN      ] ParseOffsetList\n");
  // P6 = {(2,4), (1,3), (1,2), (-4,-1)} in the paper's (Δright, Δfwd) order.
  std::vector<Offset> p6 =
      ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd);
  ASSERT_EQ(p6.size(), 4u);
  EXPECT_EQ(p6[0].right, 2);
  EXPECT_EQ(p6[0].fwd, 4);
  EXPECT_EQ(p6[3].right, -4);
  EXPECT_EQ(p6[3].fwd, -1);
  // The same pattern written in the legacy (Δfwd, Δright) order.
  std::vector<Offset> legacy =
      ParseOffsetList("4:2,3:1,2:1,-1:-4", OffsetOrder::kFwdRight);
  ASSERT_EQ(legacy.size(), 4u);
  for (size_t i = 0; i < 4; ++i) {
    EXPECT_EQ(legacy[i].fwd, p6[i].fwd);
    EXPECT_EQ(legacy[i].right, p6[i].right);
  }
  // A malformed entry rejects the whole list (a typo must not silently change
  // the piece); the error names the offending entry.
  std::string error;
  EXPECT_EQ(
      ParseOffsetList("1:2,x:1,0:-3", OffsetOrder::kRightFwd, &error).size(),
      0u);
  EXPECT_EQ(error.find("'x:1'") != std::string::npos, true);
  EXPECT_EQ(ParseOffsetList("1:2,3", OffsetOrder::kRightFwd, &error).size(),
            0u);
  EXPECT_EQ(error.find("'3'") != std::string::npos, true);
  EXPECT_EQ(ParseOffsetList("2:-1:5", OffsetOrder::kRightFwd, &error).size(),
            0u);
  EXPECT_EQ(error.empty(), false);
  EXPECT_EQ(ParseOffsetList("1:2,,0:-3", OffsetOrder::kRightFwd, &error).size(),
            0u);
  EXPECT_EQ(error.empty(), false);
  // The error is cleared again on success, and the null pointer is accepted.
  EXPECT_EQ(ParseOffsetList("0:-3", OffsetOrder::kRightFwd, &error).size(), 1u);
  EXPECT_EQ(error.empty(), true);
  EXPECT_EQ(ParseOffsetList("1:2,3", OffsetOrder::kRightFwd).size(), 0u);
  EXPECT_EQ(ParseOffsetList("", OffsetOrder::kRightFwd, &error).size(), 0u);
  EXPECT_EQ(error.empty(), true);
  std::printf("[       OK ] ParseOffsetList\n");
}

void TestMatchesExpectedBandCountsAtSmallScale() {
  std::printf("[ RUN      ] MatchesExpectedBandCountsAtSmallScale\n");
  // P6 = {(2,4), (1,3), (1,2), (-4,-1)} as (Δright, Δfwd); stored as {fwd,
  // right}.
  std::vector<Offset> p6 = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  AnalysisResult res =
      RunStreamingBandAnalysis(800, p6, 4, {100, 200, 400, 800});
  ASSERT_EQ(res.sampled_shells.size(), 4u);

  EXPECT_EQ(res.sampled_shells[0].k, 100);
  EXPECT_EQ(res.sampled_shells[0].arms_ge_k_8, 13);
  EXPECT_EQ(res.sampled_shells[0].arms_ge_k_20, 15);
  EXPECT_EQ(res.sampled_shells[0].arms_ge_k_100, 20);
  EXPECT_EQ(res.sampled_shells[0].total_runs_no_gray, 20);

  EXPECT_EQ(res.sampled_shells[3].k, 800);
  EXPECT_EQ(res.sampled_shells[3].arms_ge_k_8, 18);
  EXPECT_EQ(res.sampled_shells[3].arms_ge_k_20, 29);
  EXPECT_EQ(res.sampled_shells[3].arms_ge_k_100, 35);
  EXPECT_EQ(res.sampled_shells[3].total_runs_no_gray, 36);
  std::printf("[       OK ] MatchesExpectedBandCountsAtSmallScale\n");
}

void TestCropExtractionProducesValidColors() {
  std::printf("[ RUN      ] CropExtractionProducesValidColors\n");
  std::vector<Offset> p6 = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  CropWindow crop_req{};
  crop_req.x_min = -10;
  crop_req.x_max = 10;
  crop_req.y_min = -10;
  crop_req.y_max = 10;

  AnalysisResult res = RunStreamingBandAnalysis(20, p6, 4, {10}, crop_req);
  ASSERT_EQ(res.crop.pixels.size(), 21u * 21u);
  // Origin (0, 0) is at row = 10 - 0 = 10, col = 0 - (-10) = 10
  EXPECT_EQ(static_cast<int>(res.crop.pixels[10 * 21 + 10]), 1);
  std::printf("[       OK ] CropExtractionProducesValidColors\n");
}

void TestDefaultSamplingIncludesOutermostShell() {
  std::printf("[ RUN      ] DefaultSamplingIncludesOutermostShell\n");
  std::vector<Offset> p6 = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  // 1234 is neither a milestone nor on the geometric 1.04 grid (which visits
  // 1199 and 1247), so it is only sampled because it is max_k.
  AnalysisResult res = RunStreamingBandAnalysis(1234, p6, 4);
  ASSERT_EQ(res.sampled_shells.empty(), false);
  EXPECT_EQ(res.sampled_shells.back().k, 1234);
  EXPECT_EQ(res.sampled_shells.front().k, 50);
  std::printf("[       OK ] DefaultSamplingIncludesOutermostShell\n");
}

// The pieces P1..P5 of Table 1 of the paper (P6 is covered above), written as
// (Δright, Δfwd) like the paper and the --offsets flag, under the null seed.
void TestStreamingMatchesBruteForceGalleryPieces() {
  std::printf("[ RUN      ] StreamingMatchesBruteForceGalleryPieces\n");
  const char* const gallery[] = {
      "1:3,1:2,-2:1,3:0,3:-1,3:-2,-3:-3,1:-3",        // P1
      "1:4,-2:3,1:3,-3:2,-2:1,-2:-4",                 // P2
      "0:-2,1:-2,-4:-3,1:-3,3:-4",                    // P3
      "-3:4,1:0,1:-3,-2:-4",                          // P4
      "4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3",  // P5
  };
  const size_t sizes[] = {8, 6, 5, 4, 9};
  for (size_t i = 0; i < 5; ++i) {
    const std::vector<Offset> piece =
        ParseOffsetList(gallery[i], OffsetOrder::kRightFwd);
    ASSERT_EQ(piece.size(), sizes[i]);
    ExpectStreamingMatchesBruteForce(120, piece, 4);
  }
  std::printf("[       OK ] StreamingMatchesBruteForceGalleryPieces\n");
}

// Walks the counter-clockwise square spiral without using the library's
// coordinate helpers: 0 = (0,0), then (1,0), (1,1), (0,1), (-1,1), ...
std::vector<std::pair<int, int>> IndependentSpiralWalk(int count) {
  std::vector<std::pair<int, int>> cells = {{0, 0}};
  const int dx[4] = {1, 0, -1, 0};
  const int dy[4] = {0, 1, 0, -1};
  int x = 0, y = 0, dir = 0, run = 1;
  while (static_cast<int>(cells.size()) < count) {
    for (int leg = 0; leg < 2; ++leg) {
      for (int s = 0; s < run && static_cast<int>(cells.size()) < count; ++s) {
        x += dx[dir];
        y += dy[dir];
        cells.push_back({x, y});
      }
      dir = (dir + 1) & 3;
    }
    ++run;
  }
  return cells;
}

// Anchors the geometry conventions (counter-clockwise spiral, heading = the
// incoming step, offsets as (Δright, Δfwd) rotated with the heading, null
// seed) to values that do not come from this library: the first 60 colours of
// the forward knight K_fwd = {(-1,2), (1,2), (-2,1), (2,1)} were computed by a
// standalone brute-force simulator written from the paper's definitions, and
// agree with the Python simulator in application/server.py.
void TestForwardKnightNullSeedAnchor() {
  std::printf("[ RUN      ] ForwardKnightNullSeedAnchor\n");
  const char kExpected[] =
      "BRBRBRRBRBBRRBRBRR.BRB.R.RRR.BRB....BBB.RRBRBRBR.BBB..RRBRBR";
  const int count = static_cast<int>(sizeof(kExpected) - 1);
  ASSERT_EQ(count, 60);
  const std::vector<Offset> knight_fwd =
      ParseOffsetList("-1:2,1:2,-2:1,2:1", OffsetOrder::kRightFwd);
  ASSERT_EQ(knight_fwd.size(), 4u);
  const int64_t max_k = 8;
  CropWindow crop_req{};
  crop_req.x_min = -max_k;
  crop_req.x_max = max_k;
  crop_req.y_min = -max_k;
  crop_req.y_max = max_k;
  const AnalysisResult res =
      RunStreamingBandAnalysis(max_k, knight_fwd, 4, {}, crop_req);
  const std::vector<std::pair<int, int>> cells = IndependentSpiralWalk(count);
  std::string got;
  for (const auto& cell : cells) {
    const int64_t row = crop_req.y_max - cell.second;
    const int64_t col = cell.first - crop_req.x_min;
    got += ".BR"[res.crop.pixels[row * res.crop.width() + col]];
  }
  EXPECT_EQ(got, std::string(kExpected));
  std::printf("[       OK ] ForwardKnightNullSeedAnchor\n");
}

// DefaultSampleShells() is the sampling used when no explicit list is given,
// so appending shells to it (as --sample_shells does) keeps every default row
// and adds the requested ones.
void TestExplicitSamplingExtendsDefault() {
  std::printf("[ RUN      ] ExplicitSamplingExtendsDefault\n");
  const std::vector<Offset> p6 = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  const int64_t max_k = 300;
  const std::vector<int64_t> defaults = DefaultSampleShells(max_k);
  ASSERT_EQ(defaults.empty(), false);
  EXPECT_EQ(defaults.front(), 50);
  EXPECT_EQ(defaults.back(), max_k);
  EXPECT_EQ(std::is_sorted(defaults.begin(), defaults.end()), true);
  // The smallest shell above 50 that the default sampling skips.
  int64_t extra = 51;
  while (std::find(defaults.begin(), defaults.end(), extra) != defaults.end()) {
    ++extra;
  }
  ASSERT_EQ(extra < max_k, true);
  std::vector<int64_t> extended = defaults;
  extended.push_back(extra);

  const AnalysisResult by_default = RunStreamingBandAnalysis(max_k, p6, 4);
  const AnalysisResult by_extended =
      RunStreamingBandAnalysis(max_k, p6, 4, extended);
  ASSERT_EQ(by_default.sampled_shells.size(), defaults.size());
  ASSERT_EQ(by_extended.sampled_shells.size(), defaults.size() + 1);
  size_t j = 0;
  bool saw_extra = false;
  for (const ShellBandStats& st : by_extended.sampled_shells) {
    if (st.k == extra) {
      saw_extra = true;
      continue;
    }
    ASSERT_EQ(j < by_default.sampled_shells.size(), true);
    EXPECT_EQ(st.k, by_default.sampled_shells[j].k);
    EXPECT_EQ(st.total_runs_no_gray,
              by_default.sampled_shells[j].total_runs_no_gray);
    ++j;
  }
  EXPECT_EQ(saw_extra, true);
  EXPECT_EQ(j, by_default.sampled_shells.size());
  std::printf("[       OK ] ExplicitSamplingExtendsDefault\n");
}

// An origin seed outside 0..5 used to index the rotation tables out of
// bounds; it is now rejected before any memory is touched.
void TestInvalidOriginSeedIsRejected() {
  std::printf("[ RUN      ] InvalidOriginSeedIsRejected\n");
  const std::vector<Offset> p6 = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  for (int seed : {-1, 6, 100}) {
    bool threw = false;
    try {
      RunStreamingBandAnalysis(20, p6, seed);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    EXPECT_EQ(threw, true);
  }
  std::printf("[       OK ] InvalidOriginSeedIsRejected\n");
}

void TestSymmetrizedSeedAndSimulatorEquivalence() {
  std::printf("[ RUN      ] SymmetrizedSeedAndSimulatorEquivalence\n");
  const std::vector<Offset> p6 = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  ExpectStreamingMatchesBruteForce(100, p6, 5);
  std::string report;
  const bool ok = RunSimulatorVerificationSuite(120, &report);
  if (!ok) {
    std::cerr << report << "\n";
  }
  EXPECT_EQ(ok, true);
  std::printf("[       OK ] SymmetrizedSeedAndSimulatorEquivalence\n");
}

void TestSlipDetectorAndWallTracker() {
  std::printf("[ RUN      ] SlipDetectorAndWallTracker\n");
  const std::vector<Offset> p6 = {{4, 2}, {3, 1}, {2, 1}, {-1, -4}};
  TrackingOptions opts;
  opts.track_slips = true;
  opts.track_walls = true;
  CropWindow crop_req{};
  crop_req.x_min = -400;
  crop_req.x_max = 400;
  crop_req.y_min = -400;
  crop_req.y_max = 400;
  AnalysisResult res = RunStreamingBandAnalysis(
      4000, p6, 4, {100, 200, 400, 800, 1600, 3200, 4000}, crop_req, opts);
  int64_t def1_count = 0;
  int64_t def2_count = 0;
  for (int64_t k = 10; k <= 4000; ++k) {
    if (res.slip_shells[k].is_slip_def1) ++def1_count;
    if (res.slip_shells[k].is_slip_def2) ++def2_count;
  }
  EXPECT_EQ(def1_count, 1028);
  EXPECT_EQ(def2_count, 1072);
  EXPECT_EQ(res.slip_def1_def2_mismatches, 44);
  EXPECT_EQ(res.wall_tracker.total_episodes, 43);
  EXPECT_EQ(res.wall_tracker.all_non_slip_north_steps_in_2_3, true);
  EXPECT_EQ(res.wall_tracker.total_interior_deaths, 16);
  EXPECT_EQ(res.wall_tracker.interior_deaths_on_slip_shells, 16);
  EXPECT_EQ(res.wall_tracker.interior_deaths_width_le_3, 16);
  EXPECT_EQ(res.wall_tracker.interior_births, 0);
  EXPECT_EQ(res.wall_tracker.interior_death_pairs, 8);
  EXPECT_EQ(res.wall_tracker.interior_death_singletons, 0);
  // The budget identity births - deaths + net corner creation = dN_runs holds
  // exactly in every window, and no wall is born at least 30 cells from a
  // corner.
  EXPECT_EQ(res.wall_tracker.budget_windows.size(), static_cast<size_t>(3));
  int budget_d_n = 0;
  for (const WallBudgetWindow& w : res.wall_tracker.budget_windows) {
    EXPECT_EQ(w.check, 0);
    EXPECT_EQ(w.births_ep + w.births_q, 0);
    EXPECT_EQ(w.d_n_ep + w.d_n_q, w.d_n);
    budget_d_n += w.d_n;
  }
  EXPECT_EQ(budget_d_n, res.wall_tracker.shells.back().total_runs -
                            res.wall_tracker.shells.front().total_runs);
  // The word-level wall extraction of the tracker agrees with the per-cell run
  // count of the sampled shells.
  for (const ShellBandStats& st : res.sampled_shells) {
    if (st.k < 10) continue;
    const WallShellSummary& ws = res.wall_tracker.shells[st.k - 10];
    EXPECT_EQ(ws.k, st.k);
    EXPECT_EQ(ws.total_runs, st.total_runs_no_gray);
  }
  const double diag_cont = ComputeDiagonalContinuity(res.crop, 400);
  EXPECT_EQ(diag_cont > 0.5, true);
  const ScaleInvarianceScanResult scan =
      ScanScaleInvariance(res.crop, 80, 160, 2.0, 2.6, 0.2);
  EXPECT_EQ(scan.best_agree[1] > 0.5, true);
  const ExponentFitSummary fits = ComputeExponentFits(res);
  EXPECT_EQ(fits.d_fit_100_12800 > 1.3 && fits.d_fit_100_12800 < 1.7, true);
  std::printf("[       OK ] SlipDetectorAndWallTracker\n");
}

void TestLocalityChecker() {
  std::printf("[ RUN      ] LocalityChecker\n");
  std::string report;
  const bool ok = RunFullLocalitySuite(120, &report);
  if (!ok) {
    std::cerr << report << "\n";
  }
  EXPECT_EQ(ok, true);
  std::printf("[       OK ] LocalityChecker\n");
}

void TestCrystalPeriodicityChecker() {
  std::printf("[ RUN      ] CrystalPeriodicityChecker\n");
  std::string report;
  const bool ok = RunCrystalAndPeriodicityCheck(250, &report);
  if (!ok) {
    std::cerr << report << "\n";
  }
  EXPECT_EQ(ok, true);
  std::printf("[       OK ] CrystalPeriodicityChecker\n");
}

void TestP4TwoArcAnalyzer() {
  std::printf("[ RUN      ] P4TwoArcAnalyzer\n");
  const std::vector<Offset> p4 =
      ParseOffsetList("-3:4,1:0,1:-3,-2:-4", OffsetOrder::kRightFwd);
  TrackingOptions opts;
  opts.analyze_p4_arcs = true;
  const AnalysisResult res = RunStreamingBandAnalysis(
      2000, p4, 4, {100, 200, 400, 1600, 2000}, {}, opts);
  EXPECT_EQ(res.p4_summary.all_1600_to_8000_merge_to_2_runs, true);
  EXPECT_EQ(res.p4_summary.shells.empty(), false);
  std::printf("[       OK ] P4TwoArcAnalyzer\n");
}

void TestSurveyAndScaleInvarianceSmoke() {
  std::printf("[ RUN      ] SurveyAndScaleInvarianceSmoke\n");
  std::string rep_sp, rep_legacy, rep_dim, rep_stg;
  EXPECT_EQ(RunSurveyMode("spiral", 101, 101, 2, &rep_sp), true);
  EXPECT_EQ(rep_sp.find("Table S2 Summary") != std::string::npos, true);
  EXPECT_EQ(
      rep_sp.find(
          "Quarter-turn spirals with empirical lambda at grid edge 12.00:") !=
          std::string::npos,
      true);
  EXPECT_EQ(
      rep_sp.find("Lambda grid: step 0.01 on [1.25, 12]") != std::string::npos,
      true);
  EXPECT_EQ(rep_sp.find("Predicted vs observed sense") != std::string::npos,
            true);
  EXPECT_EQ(rep_sp.find("Cohen's kappa") != std::string::npos, true);
  EXPECT_EQ(rep_sp.find("Threshold robustness") != std::string::npos, true);
  EXPECT_EQ(
      rep_sp.find("Seamed boards (continuity < 0.1)") != std::string::npos,
      true);
  EXPECT_EQ(RunSurveyMode("spiral", 101, 101, 2, &rep_legacy,
                          SurveyLambdaGrid::kLegacy),
            true);
  EXPECT_EQ(rep_legacy.find("Lambda grid (legacy)") != std::string::npos, true);
  std::string rep_offset;
  EXPECT_EQ(RunSurveyMode("spiral", 101, 101, 2, &rep_offset,
                          SurveyLambdaGrid::kOffset),
            true);
  EXPECT_EQ(rep_offset.find("Lambda grid (offset): step 0.01 on [1.255, 12]") !=
                std::string::npos,
            true);
  EXPECT_EQ(RunSurveyMode("dim", 201, 201, 2, &rep_dim), true);
  EXPECT_EQ(rep_dim.find("Figure 10 D_outer histogram") != std::string::npos,
            true);
  EXPECT_EQ(
      rep_dim.find("Figure 10 0.05-bin histogram (centers 0.50..2.35, all") !=
          std::string::npos,
      true);
  EXPECT_EQ(rep_dim.find("PIECE seed=201 dup=0") != std::string::npos, true);
  EXPECT_EQ(RunSurveyMode("staged", 1, 1, 8, &rep_stg), true);
  EXPECT_EQ(rep_stg.find("P6 One-Offset Mutations") != std::string::npos, true);
  EXPECT_EQ(rep_stg.find("4. Every Stage 3 survivor followed to k = 10^5:") !=
                std::string::npos,
            true);
  EXPECT_EQ(rep_stg.find("skipped (quick smoke run)") != std::string::npos,
            true);
  std::printf("[       OK ] SurveyAndScaleInvarianceSmoke\n");
}

void TestSurveySenseStatistics() {
  std::printf("[ RUN      ] SurveySenseStatistics\n");
  auto near = [](double x, double y, double rel) {
    return std::abs(x - y) <= rel * std::abs(y);
  };
  // Rows s > 0 / s < 0, columns observed ccw / cw; reference values from
  // exact rational arithmetic.
  const ContingencyStats st = ComputeContingencyStats(57, 10, 1, 25);
  EXPECT_EQ(st.n, 93);
  EXPECT_EQ(near(st.agreement, 82.0 / 93.0, 1e-12), true);
  EXPECT_EQ(near(st.baseline, 4796.0 / 8649.0, 1e-12), true);
  EXPECT_EQ(near(st.kappa, 0.7344926031663639, 1e-9), true);
  EXPECT_EQ(near(st.fisher_p, 1.3628323092513014e-13, 1e-6), true);
  EXPECT_EQ(near(st.binomial_p, 7.079936317393217e-15, 1e-6), true);
  const ContingencyStats small = ComputeContingencyStats(3, 1, 1, 3);
  EXPECT_EQ(near(small.kappa, 0.5, 1e-12), true);
  EXPECT_EQ(near(small.fisher_p, 17.0 / 70.0, 1e-9), true);
  EXPECT_EQ(near(small.binomial_p, 37.0 / 256.0, 1e-9), true);
  EXPECT_EQ(std::isnan(ComputeContingencyStats(4, 0, 0, 0).kappa), true);

  EXPECT_EQ(near(SpearmanRankCorrelation({1, 2, 3, 4, 5}, {5, 4, 3, 2, 1}),
                 -1.0, 1e-12),
            true);
  // Average ranks for ties (reference value from the textbook formula).
  EXPECT_EQ(near(SpearmanRankCorrelation({1, 2, 3, 4, 5}, {5, 6, 7, 8, 7}),
                 0.8207826816681233, 1e-12),
            true);
  EXPECT_EQ(std::isnan(SpearmanRankCorrelation({1, 2}, {3, 3})), true);
  std::printf("[       OK ] SurveySenseStatistics\n");
}

// Index arithmetic at the shells of the long runs (k = 10^7) and beyond
// (2 * 10^7), against exact integer values computed independently (Python
// big integers): spiral indices reach 1.6 * 10^15 and must not overflow.
void TestLargeShellIndexArithmetic() {
  std::printf("[ RUN      ] LargeShellIndexArithmetic\n");
  struct Expected {
    int64_t k, entry, ne, nw, sw, se;
  };
  const Expected cases[] = {
      {10000000, 399999960000001LL, 399999980000000LL, 400000000000000LL,
       400000020000000LL, 400000040000000LL},
      {20000000, 1599999920000001LL, 1599999960000000LL, 1600000000000000LL,
       1600000040000000LL, 1600000080000000LL},
  };
  for (const Expected& c : cases) {
    const int64_t k = c.k;
    EXPECT_EQ(CoordsToSpiralIndex(k, 1 - k), c.entry);
    EXPECT_EQ(CoordsToSpiralIndex(k, k), c.ne);
    EXPECT_EQ(CoordsToSpiralIndex(-k, k), c.nw);
    EXPECT_EQ(CoordsToSpiralIndex(-k, -k), c.sw);
    EXPECT_EQ(CoordsToSpiralIndex(k, -k), c.se);
    EXPECT_EQ(c.se, (2 * k + 1) * (2 * k + 1) - 1);
    // Round trips at the first, corner, middle and last cells of each side,
    // and at the first cell of the next shell.
    for (int64_t n : {c.entry, c.ne, c.nw, c.sw, c.se, c.se + 1, c.entry + k,
                      c.ne + k, c.nw + k, c.sw + k}) {
      int64_t x = 0, y = 0, kk = 0;
      int dir = -1;
      SpiralIndexToCoords(n, x, y, dir, kk, 4);
      EXPECT_EQ(CoordsToSpiralIndex(x, y), n);
      EXPECT_EQ(kk, (n == c.se + 1) ? k + 1 : k);
    }
    // Lemma 3.1 shifts: for a cell in the middle of each side, the index of
    // the attacked cell minus the index of the cell equals SideIndexShift.
    const std::vector<Offset> pieces[] = {
        ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd),
        ParseOffsetList("-3:0,1:-3,1:-2,2:-4", OffsetOrder::kRightFwd),
        ParseOffsetList("2:-4,1:-3,1:-2,-4:-1", OffsetOrder::kRightFwd),
        ParseOffsetList("1:-2,1:-3,2:-4", OffsetOrder::kRightFwd)};
    for (int side = 0; side < 4; ++side) {
      const int64_t n = c.entry + side * 2 * k + k;
      int64_t x = 0, y = 0, kk = 0;
      int dir = -1;
      SpiralIndexToCoords(n, x, y, dir, kk, 4);
      for (const auto& piece : pieces) {
        for (const Offset& o : piece) {
          const Vec2 v = RotateOffset(o.fwd, o.right, dir);
          EXPECT_EQ(CoordsToSpiralIndex(x + v.dx, y + v.dy) - n,
                    SideIndexShift(o.fwd, o.right, k, side));
        }
      }
    }
  }
  // Exact values (P6 offsets (right, fwd) = (2, 4) and (-4, -1)).
  EXPECT_EQ(SideIndexShift(4, 2, 10000000, 0), 160000014LL);
  EXPECT_EQ(SideIndexShift(4, 2, 10000000, 1), 160000018LL);
  EXPECT_EQ(SideIndexShift(-1, -4, 10000000, 3), -319999949LL);
  EXPECT_EQ(SideIndexShift(4, 2, 20000000, 0), 320000014LL);
  EXPECT_EQ(SideIndexShift(4, 2, 20000000, 1), 320000018LL);
  EXPECT_EQ(SideIndexShift(-1, -4, 20000000, 3), -639999949LL);
  // Ring sizes: a power of two of at least 128 cells per shell.
  EXPECT_EQ(StreamingRingCells(1000000, 4), 134217728ULL);
  EXPECT_EQ(StreamingRingCells(10000000, 4), 2147483648ULL);
  EXPECT_EQ(StreamingRingCells(20000000, 4), 4294967296ULL);
  EXPECT_EQ(StreamingRingCells(20000000, 4) >= 128ULL * 20000000ULL, true);
  // Budget windows: the edges of the 10^6 run are unchanged and continue by
  // factors of 2.5 beyond 10^6.
  const std::vector<int64_t> e6 = {10,    1000,  2500,   6250,   15625,
                                   39062, 97656, 244140, 610351, 1000000};
  EXPECT_EQ(WallBudgetWindowEdges(1000000) == e6, true);
  const std::vector<int64_t> e7 = {10,      1000,    2500,    6250,   15625,
                                   39062,   97656,   244140,  610351, 1525878,
                                   3814697, 9536743, 10000000};
  EXPECT_EQ(WallBudgetWindowEdges(10000000) == e7, true);
  EXPECT_EQ(WallBudgetWindowEdges(500) == std::vector<int64_t>({10, 500}),
            true);
  EXPECT_EQ(WallBudgetWindowEdges(10) == std::vector<int64_t>({10}), true);
  // Default sampling reaches the outermost shell of the 10^7 runs.
  const std::vector<int64_t> s7 = DefaultSampleShells(10000000);
  EXPECT_EQ(s7.back(), 10000000);
  EXPECT_EQ(std::count(s7.begin(), s7.end(), 5000000), 1);
  EXPECT_EQ(std::count(s7.begin(), s7.end(), 1000000), 1);
  std::printf("[       OK ] LargeShellIndexArithmetic\n");
}

// Regression test for the out-of-bounds read in ScanBandPreimageOptima: with
// a crop window smaller than max_k, only annuli inside the window are scanned.
void TestBandPreimageScanStaysInsideCrop() {
  std::printf("[ RUN      ] BandPreimageScanStaysInsideCrop\n");
  const std::vector<Offset> p6 =
      ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd);
  CropWindow crop;
  crop.x_min = -3000;
  crop.x_max = 3000;
  crop.y_min = -3000;
  crop.y_max = 3000;
  AnalysisResult res = RunStreamingBandAnalysis(4000, p6, 4, {}, crop);
  const auto optima = ScanBandPreimageOptima(res.crop, 4000);
  ASSERT_EQ(optima.size(), static_cast<size_t>(4));  // r = 100 .. 800
  EXPECT_EQ(optima.back().first, 800);
  // An asymmetric window: only [100, 200) fits (2r - 1 <= 300).
  CropWindow small;
  small.x_min = -500;
  small.x_max = 300;
  small.y_min = -300;
  small.y_max = 500;
  small.pixels.assign(small.width() * small.height(), 1);
  const auto opt_small = ScanBandPreimageOptima(small, 1000);
  ASSERT_EQ(opt_small.size(), static_cast<size_t>(1));
  EXPECT_EQ(opt_small[0].first, 100);
  std::printf("[       OK ] BandPreimageScanStaysInsideCrop\n");
}

// Text dump of everything a streaming run returns (except timing).
std::string ResultFingerprint(const AnalysisResult& r) {
  std::ostringstream o;
  o.precision(17);
  o << "max_k " << r.max_k << " gap " << r.max_pointer_gap << " mism "
    << r.slip_def1_def2_mismatches << "\n";
  for (const auto& s : r.sampled_shells) {
    o << "S " << s.k << " " << s.black_cnt << " " << s.red_cnt << " "
      << s.gray_cnt << " " << s.raw_transitions << " " << s.total_runs_no_gray
      << " " << s.arms_ge_k_8 << " " << s.arms_ge_k_1000 << " " << s.arms_ge_50
      << " " << s.rad_walls << " " << s.wall_2d_cells << "\n";
  }
  for (const auto& a : r.dyadic_annuli) {
    o << "A " << a.r_min << " " << a.r_max << " " << a.total_cells << " "
      << a.interior_cells << " " << a.black_cells << " " << a.red_cells << " "
      << a.gray_cells << " " << a.tan_walls << " " << a.rad_walls << " "
      << a.wall_2d_cells << "\n";
  }
  for (uint8_t px : r.crop.pixels) o << static_cast<int>(px);
  o << "\n";
  for (const auto& s : r.slip_shells) {
    o << "L " << s.k << " " << s.max_round_end_gap << " "
      << s.max_move_sep_on_shell << " " << s.is_slip_def1 << s.is_slip_def2
      << "\n";
  }
  const WallTrackerSummary& w = r.wall_tracker;
  o << "W " << w.north_disp_count_non_slip << " " << w.mean_north_speed_non_slip
    << " " << w.all_non_slip_north_steps_in_2_3 << " "
    << w.north_disp_count_slip << " " << w.mean_north_speed_slip << " "
    << w.mean_north_speed_2001_5500 << " " << w.north_disp_count_slip_2001_5500
    << " " << w.mean_north_speed_slip_2001_5500 << " " << w.total_episodes
    << " " << w.total_interior_deaths << " " << w.interior_deaths_on_slip_shells
    << " " << w.interior_deaths_width_le_3 << " " << w.interior_births << " "
    << w.interior_death_pairs << " " << w.interior_death_singletons << " "
    << w.total_corner_passages << " " << w.total_corner_births << " "
    << w.corner_births_in_episodes << "\n"
    << w.budget_report << "\n";
  for (const auto& s : w.shells) {
    o << "T " << s.k << " " << s.is_slip << s.is_ep_shell << " " << s.total_runs
      << " " << s.interior_walls << " " << s.interior_walls_band30 << " "
      << s.matched_north_walls << " " << s.sum_north_disp << " "
      << s.north_isolated_checked << " " << s.north_isolated_outside_2_3 << " "
      << s.corner_passages << " " << s.corner_births << " " << s.interior_deaths
      << " " << s.max_closed_run_width << " " << s.raw_births << " "
      << s.raw_deaths << " " << s.entries << " " << s.exits << " "
      << s.raw_corner_net << " " << s.blink_deaths << " " << s.blink_births
      << " " << s.births_int_nb << " " << s.births_corner_nb << " "
      << s.deaths_int_nb << " " << s.deaths_corner_nb << " "
      << s.int_death_pairs << " " << s.int_death_pairs_w_le3 << " "
      << s.gray_cells << " " << s.tan_walls << " " << s.rad_walls << " "
      << s.wall_2d_cells << "\n";
  }
  for (const auto& e : w.episodes) {
    o << "E " << e.episode_index << " " << e.k_start << " " << e.k_end << " "
      << e.max_gap << " " << e.runs_before << " " << e.runs_after << "\n";
  }
  for (const auto& e : w.events) {
    o << "V " << e.k << " " << e.type << " " << e.e << " " << e.tau << " "
      << e.orient << " " << e.gap_left << " " << e.gap_right << " "
      << e.nbr_left_unmatched << e.nbr_right_unmatched << " " << e.ep_shell
      << e.slip_shell << " " << e.non_gray_run_len << " " << e.blink << "\n";
  }
  const P4AnalysisSummary& p = r.p4_summary;
  o << "P " << p.all_sampled_ge_56000_have_2_runs
    << p.all_1600_to_8000_merge_to_2_runs << " " << p.slip_shells_1600_8000
    << " " << p.slip_share_1600_8000 << " " << p.mean_speed_1600_8000 << " "
    << p.gray_over_sqrt_n_min << " " << p.gray_over_sqrt_n_max << "\n";
  for (const auto& s : p.shells) {
    o << "Q " << s.k << " " << s.raw_runs << " " << s.merged_runs << " "
      << s.black_start << " " << s.red_start << " " << s.disp_black << " "
      << s.disp_red << " " << s.is_jump_slip << " " << s.cum_gray_over_sqrt_n
      << "\n";
  }
  return o.str();
}

std::string TempPath(const std::string& name) {
  const char* dir = std::getenv("TEST_TMPDIR");
  std::string base = (dir != nullptr && *dir != '\0') ? dir : "/tmp";
  return base + "/" + name + "_" + std::to_string(::getpid());
}

// A run interrupted by checkpoints and resumed (twice, once from the .prev
// copy after the main checkpoint file was truncated) gives exactly the result
// of an uninterrupted run: P6 and the backward-moving row 2 of Table 7, with
// slip and wall tracking, the P4 tracker and a crop window.
void TestCheckpointResumeIsExact() {
  std::printf("[ RUN      ] CheckpointResumeIsExact\n");
  const std::vector<std::vector<Offset>> pieces = {
      ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd),
      ParseOffsetList("-3:0,1:-3,1:-2,2:-4", OffsetOrder::kRightFwd)};
  TrackingOptions topts;
  topts.track_slips = true;
  topts.track_walls = true;
  topts.analyze_p4_arcs = true;
  CropWindow crop;
  crop.x_min = -150;
  crop.x_max = 120;
  crop.y_min = -100;
  crop.y_max = 150;
  const int64_t max_k = 2500;
  int idx = 0;
  for (const auto& piece : pieces) {
    const std::string path = TempPath("ckpt" + std::to_string(idx++));
    const AnalysisResult full =
        RunStreamingBandAnalysis(max_k, piece, 4, {}, crop, topts);
    ASSERT_EQ(full.wall_tracker.shells.empty(), false);

    CheckpointOptions c1;
    c1.path = path;
    c1.every_shells = 300;
    c1.stop_after_shell = 1000;
    const AnalysisResult part1 =
        RunStreamingBandAnalysis(max_k, piece, 4, {}, crop, topts, c1);
    EXPECT_EQ(part1.stopped_early, true);
    EXPECT_EQ(part1.checkpoints_written, 4);  // shells 300, 600, 900, 1000

    CheckpointOptions c2 = c1;
    c2.resume = true;
    c2.stop_after_shell = 1700;
    const AnalysisResult part2 =
        RunStreamingBandAnalysis(max_k, piece, 4, {}, crop, topts, c2);
    EXPECT_EQ(part2.stopped_early, true);
    EXPECT_EQ(part2.resumed_from_shell, 1000);

    CheckpointOptions c3 = c1;
    c3.resume = true;
    c3.stop_after_shell = 0;
    const AnalysisResult resumed =
        RunStreamingBandAnalysis(max_k, piece, 4, {}, crop, topts, c3);
    EXPECT_EQ(resumed.stopped_early, false);
    EXPECT_EQ(resumed.resumed_from_shell, 1700);
    EXPECT_EQ(ResultFingerprint(resumed) == ResultFingerprint(full), true);

    // A crash while writing: the main file is truncated, so the resume falls
    // back to the previous checkpoint (shell 2400) and still matches.
    {
      CheckpointOptions c4 = c1;
      c4.stop_after_shell = 2450;
      c4.every_shells = 1200;
      const AnalysisResult p4 =
          RunStreamingBandAnalysis(max_k, piece, 4, {}, crop, topts, c4);
      EXPECT_EQ(p4.stopped_early, true);
      std::FILE* f = std::fopen(path.c_str(), "r+b");
      ASSERT_EQ(f != nullptr, true);
      std::fseek(f, 0, SEEK_END);
      const int64_t size = std::ftell(f);
      std::fclose(f);
      ASSERT_EQ(::truncate(path.c_str(), size / 2), 0);
      CheckpointOptions c5 = c1;
      c5.resume = true;
      c5.stop_after_shell = 0;
      const AnalysisResult from_prev =
          RunStreamingBandAnalysis(max_k, piece, 4, {}, crop, topts, c5);
      EXPECT_EQ(from_prev.resumed_from_shell, 2400);
      EXPECT_EQ(ResultFingerprint(from_prev) == ResultFingerprint(full), true);
    }
    // A checkpoint of another configuration is rejected.
    {
      CheckpointOptions c6 = c1;
      c6.resume = true;
      bool threw = false;
      try {
        RunStreamingBandAnalysis(max_k + 1, piece, 4, {}, crop, topts, c6);
      } catch (const std::runtime_error&) {
        threw = true;
      }
      EXPECT_EQ(threw, true);
    }
    std::remove(path.c_str());
    std::remove((path + ".prev").c_str());
  }
  std::printf("[       OK ] CheckpointResumeIsExact\n");
}

// The per-shell records (the --out_walls_csv columns) determine the
// factor-2.5 wall-budget table exactly: a post-processor that only reads the
// CSV reproduces every column of every window.
void TestBudgetTableFromPerShellRecords() {
  std::printf("[ RUN      ] BudgetTableFromPerShellRecords\n");
  const std::vector<std::vector<Offset>> pieces = {
      ParseOffsetList("2:4,1:3,1:2,-4:-1", OffsetOrder::kRightFwd),
      ParseOffsetList("-3:0,1:-3,1:-2,2:-4", OffsetOrder::kRightFwd),
      ParseOffsetList("1:-2,1:-3,2:-4", OffsetOrder::kRightFwd)};
  TrackingOptions topts;
  topts.track_walls = true;
  for (const auto& piece : pieces) {
    const int64_t max_k = 16000;
    const AnalysisResult res =
        RunStreamingBandAnalysis(max_k, piece, 4, {}, {}, topts);
    const auto& sh = res.wall_tracker.shells;
    ASSERT_EQ(sh.front().k, 10);
    ASSERT_EQ(static_cast<int64_t>(sh.size()), max_k - 9);
    // The per-corner records rebuild corner_passages and, with a look-back of
    // 8 shells (k - 7..k), corner_births of every shell.
    const auto& cr = res.wall_tracker.corners;
    ASSERT_EQ(cr.size(), sh.size());
    int64_t births_l20 = 0, births_l8 = 0;
    for (size_t i = 0; i < sh.size(); ++i) {
      EXPECT_EQ(cr[i].k, sh[i].k);
      int passes = 0, births8 = 0, births20 = 0;
      for (int c = 0; c < 4; ++c) {
        passes += cr[i].pass[c];
        int recent8 = 0, recent20 = 0;
        for (size_t s = 0; s < 20 && s <= i; ++s) {
          if (s < 8) recent8 += cr[i - s].pass[c];
          recent20 += cr[i - s].pass[c];
        }
        if (recent8 == 0) births8 += cr[i].emerge[c];
        if (recent20 == 0) births20 += cr[i].emerge[c];
      }
      EXPECT_EQ(passes, sh[i].corner_passages);
      EXPECT_EQ(births8, sh[i].corner_births);
      EXPECT_EQ(births20 <= births8, true);
      EXPECT_EQ(cr[i].entries_all >= 0 && cr[i].exits_all >= 0, true);
      births_l8 += births8;
      births_l20 += births20;
    }
    EXPECT_EQ(births_l8, res.wall_tracker.total_corner_births);
    EXPECT_EQ(births_l20 > 0, true);
    auto at = [&sh](int64_t k) -> const WallShellSummary& {
      return sh[static_cast<size_t>(k - 10)];
    };
    const std::vector<int64_t> edges = WallBudgetWindowEdges(max_k);
    ASSERT_EQ(res.wall_tracker.budget_windows.size(), edges.size() - 1);
    int prev_n = at(10).total_runs;
    for (size_t wi = 0; wi + 1 < edges.size(); ++wi) {
      const int64_t lo = edges[wi], hi = edges[wi + 1];
      WallBudgetWindow w;
      int n_end = prev_n;
      for (int64_t k = lo + 1; k <= hi; ++k) {
        const WallShellSummary& s = at(k);
        const bool ep = s.is_ep_shell;
        n_end = s.total_runs;
        const int dn = s.total_runs - at(k - 1).total_runs;
        (ep ? w.births_ep : w.births_q) += s.births_int_nb;
        (ep ? w.deaths_ep : w.deaths_q) += s.deaths_int_nb;
        (ep ? w.corner_ep : w.corner_q) +=
            s.raw_corner_net + s.births_corner_nb - s.deaths_corner_nb;
        (ep ? w.d_n_ep : w.d_n_q) += dn;
        (ep ? w.exits_ep : w.exits_q) += s.exits;
        (ep ? w.entries_ep : w.entries_q) += s.entries;
        // A blink (death at k, birth at k + 1) that crosses the window edge
        // or joins shells of different type moves one wall through the
        // corner budget.
        const bool next_in = k + 1 <= hi;
        const bool prev_in = k - 1 > lo;
        if (s.blink_deaths > 0 && k + 1 <= max_k &&
            (!next_in || at(k + 1).is_ep_shell != ep)) {
          (ep ? w.corner_ep : w.corner_q) -= s.blink_deaths;
        }
        if (s.blink_births > 0 && (!prev_in || at(k - 1).is_ep_shell != ep)) {
          (ep ? w.corner_ep : w.corner_q) += s.blink_births;
        }
      }
      const WallBudgetWindow& ref = res.wall_tracker.budget_windows[wi];
      EXPECT_EQ(n_end, ref.n_end);
      EXPECT_EQ(n_end - prev_n, ref.d_n);
      EXPECT_EQ(w.births_ep, ref.births_ep);
      EXPECT_EQ(w.births_q, ref.births_q);
      EXPECT_EQ(w.deaths_ep, ref.deaths_ep);
      EXPECT_EQ(w.deaths_q, ref.deaths_q);
      EXPECT_EQ(w.corner_ep, ref.corner_ep);
      EXPECT_EQ(w.corner_q, ref.corner_q);
      EXPECT_EQ(w.d_n_ep, ref.d_n_ep);
      EXPECT_EQ(w.d_n_q, ref.d_n_q);
      EXPECT_EQ(w.exits_ep, ref.exits_ep);
      EXPECT_EQ(w.exits_q, ref.exits_q);
      EXPECT_EQ(w.entries_ep, ref.entries_ep);
      EXPECT_EQ(w.entries_q, ref.entries_q);
      EXPECT_EQ(ref.check, 0);
      prev_n = n_end;
    }
    // Per-shell totals agree with the summary (k > 1000).
    int deaths = 0, births = 0;
    for (const auto& s : sh) {
      if (s.k > 1000) {
        deaths += s.deaths_int_nb;
        births += s.births_int_nb;
      }
    }
    EXPECT_EQ(deaths, res.wall_tracker.total_interior_deaths);
    EXPECT_EQ(births, res.wall_tracker.interior_births);
  }
  std::printf("[       OK ] BudgetTableFromPerShellRecords\n");
}

// --mode=initial_terms: b_t and r_t from the streaming simulator agree with
// the sorted Black and Red indices of the brute-force reference and with the
// values printed in Table S7 (§S10) of the paper.
void TestInitialTermsMatchBruteForce() {
  std::printf("[ RUN      ] InitialTermsMatchBruteForce\n");
  struct Case {
    const char* offsets;  // right:fwd
    int origin_seed;
    std::vector<int64_t> b;
    std::vector<int64_t> r;
    std::vector<int64_t> gray;  // empty: compared with brute force only
  };
  const Case kCases[] = {
      {"-1:2,-1:-2,-2:1,-2:-1",
       4,
       {0, 2, 5, 9, 11, 15, 16, 17, 20, 24, 25, 27, 30, 34, 36, 37},
       {1, 3, 4, 6, 10, 12, 13, 19, 21, 23, 26, 29, 31, 35, 40, 41},
       {}},
      {"1:2,1:-2,2:1,2:-1",
       4,
       {0, 2, 4, 7, 8, 9, 13, 14, 18, 19, 21, 28, 31, 35, 37, 42},
       {1, 3, 5, 6, 10, 11, 12, 15, 16, 17, 23, 26, 32, 36, 39, 40},
       {}},
      {"1:2,-1:2,2:1,-2:1",
       4,
       {0, 2, 4, 7, 9, 10, 13, 15, 19, 21, 29, 31, 36, 37, 38, 42},
       {1, 3, 5, 6, 8, 11, 12, 14, 16, 17, 20, 23, 25, 26, 27, 30},
       {}},
      {"1:-2,-1:-2,2:-1,-2:-1",
       4,
       {0, 2, 5, 9, 11, 15, 16, 18, 19, 21, 24, 26, 29, 31, 35, 37},
       {1, 3, 4, 6, 10, 12, 13, 17, 20, 23, 25, 28, 30, 34, 36, 39},
       {}},
      {"2:4,1:3,1:2,-4:-1",
       4,
       {0, 2, 4, 6, 8, 10, 12, 14, 17, 19, 23, 27, 29, 31, 33, 38},
       {1, 3, 5, 7, 9, 11, 13, 15, 16, 18, 20, 21, 22, 24, 28, 32},
       {}},
      // The knight K under its own seed A(0) = K (symmetrized seed).
      {"1:2,1:-2,2:1,2:-1,-1:2,-1:-2,-2:1,-2:-1",
       5,
       {0, 2, 5, 9, 11, 15, 20, 21, 30, 31, 36, 40, 42, 47, 48, 50},
       {1, 3, 4, 6, 10, 12, 24, 25, 34, 35, 37, 41, 44, 49, 55, 57},
       {7, 8, 13, 14, 16, 17, 18, 19, 22, 23}},
  };
  for (const Case& c : kCases) {
    const std::vector<Offset> offs =
        ParseOffsetList(c.offsets, OffsetOrder::kRightFwd);
    std::vector<int64_t> b, r, g;
    ComputeInitialTerms(offs, c.origin_seed, 16, &b, &r, &g, 10);
    // The brute-force board (shells <= bf_k, (2 bf_k + 1)^2 indices) must
    // reach the 10th gray index.
    int64_t bf_k = 8;
    while (!g.empty() && (2 * bf_k + 1) * (2 * bf_k + 1) <= g.back()) ++bf_k;
    const std::vector<uint8_t> ref =
        BruteForceColors(bf_k, offs, c.origin_seed);
    std::vector<int64_t> ref_b, ref_r, ref_g;
    for (size_t n = 0; n < ref.size(); ++n) {
      if (ref[n] == 1 && ref_b.size() < 16) ref_b.push_back(n);
      if (ref[n] == 2 && ref_r.size() < 16) ref_r.push_back(n);
      if (ref[n] == 0 && ref_g.size() < 10) ref_g.push_back(n);
    }
    EXPECT_EQ(b == ref_b, true);
    EXPECT_EQ(r == ref_r, true);
    EXPECT_EQ(g.size(), static_cast<size_t>(10));
    EXPECT_EQ(g == ref_g, true);
    EXPECT_EQ(b == c.b, true);
    EXPECT_EQ(r == c.r, true);
    if (!c.gray.empty()) EXPECT_EQ(g == c.gray, true);
  }
  const std::string table = FormatInitialTermsTable(16, 10);
  EXPECT_EQ(table.find("| K_out | 1:2,1:-2,2:1,2:-1 | 0, 2, 4, 7, 8, 9, 13") !=
                std::string::npos,
            true);
  EXPECT_EQ(table.find("| 7, 8, 13, 14, 16, 17, 18, 19, 22, 23 |") !=
                std::string::npos,
            true);
  std::printf("[       OK ] InitialTermsMatchBruteForce\n");
}

// --palette=cvd: PPM colours of the three states.
void TestCvdPalettePpm() {
  std::printf("[ RUN      ] CvdPalettePpm\n");
  CropWindow crop{0, 2, 0, 0, {0, 1, 2}};
  const std::string path =
      "/tmp/fba_palette_test_" + std::to_string(getpid()) + ".ppm";
  auto read_rgb = [&](PpmPalette pal) {
    std::string data;
    if (!WriteCropToPPM(crop, path, pal)) return data;
    std::ifstream in(path, std::ios::binary);
    data.assign(std::istreambuf_iterator<char>(in),
                std::istreambuf_iterator<char>());
    std::remove(path.c_str());
    const std::string header = "P6\n3 1\n255\n";
    if (data.compare(0, header.size(), header) != 0) return std::string();
    return data.substr(header.size());
  };
  const std::string cvd = read_rgb(PpmPalette::kCvd);
  const std::string expected_cvd = {'\xEB', '\xEB', '\xEB', '\x00', '\x00',
                                    '\x00', '\xD5', '\x5E', '\x00'};
  EXPECT_EQ(cvd == expected_cvd, true);
  const std::string def = read_rgb(PpmPalette::kDefault);
  const std::string expected_def = {'\xB4', '\xBC', '\xC6', '\x0F', '\x17',
                                    '\x2A', '\xEB', '\x23', '\x28'};
  EXPECT_EQ(def == expected_def, true);
  std::printf("[       OK ] CvdPalettePpm\n");
}

// Synthetic agreement curves: the generator scoring takes the smallest-lambda
// high-agreement map and checks its orbit lambda^2, lambda^3, lambda^4.
void TestScaleGeneratorScoring() {
  auto make_scan =
      [](const std::vector<std::pair<int, std::pair<double, double>>>& peaks,
         double identity_tail) {
        ScaleInvarianceScanResult scan;
        for (int i = 0; i <= 1075; ++i) scan.lambdas.push_back(1.25 + 0.01 * i);
        for (int m = 0; m < 4; ++m) {
          scan.agree_curve[m].assign(scan.lambdas.size(), 0.5);
        }
        for (size_t i = 0; i < scan.lambdas.size(); ++i) {
          const double lam = scan.lambdas[i];
          for (const auto& [m, peak] : peaks) {
            const double z = std::log(lam / peak.first) / 0.02;
            scan.agree_curve[m][i] =
                std::max(scan.agree_curve[m][i],
                         0.5 + (peak.second - 0.5) * std::exp(-0.5 * z * z));
          }
          // Near-identity bias of the dilation, decaying from lambda = 1.
          scan.agree_curve[0][i] =
              std::max(scan.agree_curve[0][i],
                       0.5 + identity_tail * std::exp(-(lam - 1.0) / 0.3));
        }
        return scan;
      };
  // A clockwise spiral with lambda = 1.34 (Table 7 row 6): the margin test
  // compares cw 0.968 with its own cube alias, ccw 0.95 at 1.34^3.
  const double lg = 1.34;
  ScaleInvarianceScanResult row6 = make_scan({{3, {lg, 0.968}},
                                              {2, {lg * lg, 0.95}},
                                              {1, {lg * lg * lg, 0.95}},
                                              {0, {lg * lg * lg * lg, 0.90}}},
                                             0.99);
  ScaleGenerator g = ScoreScaleGenerator(row6);
  EXPECT_EQ(g.kind == ScaleGeneratorKind::kQuarterTurn, true);
  EXPECT_EQ(g.m, 3);
  EXPECT_EQ(std::abs(g.lambda - 1.34) < 0.006, true);
  EXPECT_EQ(g.orbit_consistent, true);
  EXPECT_EQ(g.orbit_checked(), true);
  EXPECT_EQ(g.quarter_turn_spiral(), true);
  ASSERT_EQ(g.orbit.size(), static_cast<size_t>(3));
  EXPECT_EQ(g.orbit[1].m, 1);
  EXPECT_EQ(std::abs(g.orbit[1].best_lambda - lg * lg * lg) < 0.03, true);
  // The near-identity dilation maximum at the grid edge (93% at 1.25) is no
  // candidate; without the cutoff it would be the generator.
  GeneratorScoringOptions no_cut;
  no_cut.dilation_min_lambda = 1.0;
  EXPECT_EQ(ScoreScaleGenerator(row6, no_cut).m, 0);
  // Without the orbit images the orbit is inconsistent.
  ScaleInvarianceScanResult lone = make_scan({{1, {2.0, 0.9}}}, 0.0);
  g = ScoreScaleGenerator(lone);
  EXPECT_EQ(g.kind == ScaleGeneratorKind::kQuarterTurn, true);
  EXPECT_EQ(g.m, 1);
  EXPECT_EQ(g.orbit_consistent, false);
  EXPECT_EQ(g.quarter_turn_spiral(), true);  // the orbit is only reported
  GeneratorScoringOptions need_orbit;
  need_orbit.require_orbit = true;
  EXPECT_EQ(ScoreScaleGenerator(lone, need_orbit).quarter_turn_spiral(), false);
  // A weak peak at small lambda (cw 1.82, 79%) does not displace a strong
  // symmetry (ccw 7.00, 94%): only candidates within 5 points of the best are
  // eligible.
  g = ScoreScaleGenerator(
      make_scan({{1, {7.0, 0.943}}, {3, {1.82, 0.788}}}, 0.0));
  EXPECT_EQ(g.m, 1);
  EXPECT_EQ(std::abs(g.lambda - 7.0) < 0.006, true);
  // A generator whose orbit images all lie beyond the grid (row 9 on a grid
  // ending at 6): the orbit check is vacuous.
  ScaleInvarianceScanResult big = make_scan({{3, {3.92, 0.89}}}, 0.0);
  for (int m = 0; m < 4; ++m) big.agree_curve[m].resize(476);
  big.lambdas.resize(476);  // 1.25 .. 6.00
  g = ScoreScaleGenerator(big);
  EXPECT_EQ(g.m, 3);
  EXPECT_EQ(g.orbit_checked(), false);
  EXPECT_EQ(FormatScaleGenerator(g).find("not checked") != std::string::npos,
            true);
  // A flat dilation curve (wedges): lambda undetermined.
  ScaleInvarianceScanResult flat = make_scan({}, 0.0);
  for (size_t i = 0; i < flat.lambdas.size(); ++i) {
    if (flat.lambdas[i] >= 1.30 && flat.lambdas[i] <= 4.68) {
      flat.agree_curve[0][i] = 0.88;
    }
  }
  g = ScoreScaleGenerator(flat);
  EXPECT_EQ(g.kind == ScaleGeneratorKind::kUndetermined, true);
  EXPECT_EQ(g.flat[0], true);
  EXPECT_EQ(
      FormatScaleGenerator(g).find("lambda undetermined") != std::string::npos,
      true);
  // A higher bump (dilation 3.20, 90.5%) inside the flat plateau of another
  // candidate (dilation 2.20, 88.5%, plateau >= 86.5% over [1.30, 3.48]) is
  // flat too, so the board stays "lambda undetermined" (no dilation 3.20).
  ScaleInvarianceScanResult bump = make_scan({}, 0.0);
  for (size_t i = 0; i < bump.lambdas.size(); ++i) {
    const double lam = bump.lambdas[i];
    if (lam >= 1.30 - 1e-9 && lam <= 3.48 + 1e-9) {
      bump.agree_curve[0][i] =
          0.87 + 0.015 * std::exp(-std::pow((lam - 2.20) / 0.05, 2));
      if (std::abs(lam - 3.20) < 1e-9) bump.agree_curve[0][i] = 0.905;
    }
  }
  g = ScoreScaleGenerator(bump);
  EXPECT_EQ(g.kind == ScaleGeneratorKind::kUndetermined, true);
  EXPECT_EQ(g.flat[0], true);
  // Nothing above the minimum agreement.
  g = ScoreScaleGenerator(make_scan({{1, {2.0, 0.7}}}, 0.0));
  EXPECT_EQ(g.kind == ScaleGeneratorKind::kNone, true);
  std::printf("[       OK ] ScaleGeneratorScoring\n");
}

// SummarizeP4Advance on synthetic per-shell boundary displacements.
void TestP4AdvanceSummary() {
  AnalysisResult res;
  for (int64_t k = 1599; k <= 1610; ++k) {
    P4ShellArcStats st;
    st.k = k;
    st.merged_runs = 2;
    st.raw_runs = 2;
    // Steps: +2 and +1 alternately, -1 on k = 1605, a jump of 120 on 1608.
    st.disp_black = (k % 2 == 0) ? 2.0 : 1.0;
    st.disp_red = st.disp_black;
    if (k == 1605) st.disp_black = st.disp_red = -1.0;
    if (k == 1608) {
      st.disp_black = st.disp_red = 120.0;
      st.is_jump_slip = true;
    }
    res.p4_summary.shells.push_back(st);
  }
  const P4AdvanceSummary adv = SummarizeP4Advance(res, 1600, 1610);
  EXPECT_EQ(adv.steps, 11);
  EXPECT_EQ(adv.jumps, 1);
  // Non-jump advances: 1600..1610 without 1608; 1605 is -1.
  const double between_sum = 2 + 1 + 2 + 1 + 2 - 1 + 2 + 1 + 1 + 2;
  EXPECT_EQ(std::abs(adv.mean_signed_between_jumps - between_sum / 10) < 1e-12,
            true);
  EXPECT_EQ(
      std::abs(adv.mean_signed_advance - (between_sum + 120) / 11) < 1e-12,
      true);
  EXPECT_EQ(
      std::abs(adv.mean_abs_advance - (between_sum + 2 + 120) / 11) < 1e-12,
      true);
  EXPECT_EQ(std::abs(adv.backward_share_between_jumps - 0.1) < 1e-12, true);
  std::printf("[       OK ] P4AdvanceSummary\n");
}

}  // namespace
}  // namespace red_black_spiral

int main() {
  // The surveys run on at most 3 worker threads in the tests.
  red_black_spiral::SetParallelThreads(3);
  red_black_spiral::TestSpiralCoordinateRoundTrip();
  red_black_spiral::TestStreamingMatchesBruteForceFractalSpiral();
  red_black_spiral::TestStreamingMatchesBruteForceSemiKnights();
  red_black_spiral::TestStreamingMatchesBruteForceOeisKnight();
  red_black_spiral::TestStreamingMatchesBruteForceWideOffsets();
  red_black_spiral::TestStreamingMatchesBruteForceGalleryPieces();
  red_black_spiral::TestForwardKnightNullSeedAnchor();
  red_black_spiral::TestMaxPointerGapMatchesBruteForce();
  red_black_spiral::TestParseOffsetList();
  red_black_spiral::TestMatchesExpectedBandCountsAtSmallScale();
  red_black_spiral::TestCropExtractionProducesValidColors();
  red_black_spiral::TestDefaultSamplingIncludesOutermostShell();
  red_black_spiral::TestExplicitSamplingExtendsDefault();
  red_black_spiral::TestInvalidOriginSeedIsRejected();
  red_black_spiral::TestSymmetrizedSeedAndSimulatorEquivalence();
  red_black_spiral::TestSlipDetectorAndWallTracker();
  red_black_spiral::TestLocalityChecker();
  red_black_spiral::TestCrystalPeriodicityChecker();
  red_black_spiral::TestP4TwoArcAnalyzer();
  red_black_spiral::TestSurveyAndScaleInvarianceSmoke();
  red_black_spiral::TestSurveySenseStatistics();
  red_black_spiral::TestLargeShellIndexArithmetic();
  red_black_spiral::TestBandPreimageScanStaysInsideCrop();
  red_black_spiral::TestCheckpointResumeIsExact();
  red_black_spiral::TestBudgetTableFromPerShellRecords();
  red_black_spiral::TestInitialTermsMatchBruteForce();
  red_black_spiral::TestCvdPalettePpm();
  red_black_spiral::TestScaleGeneratorScoring();
  red_black_spiral::TestP4AdvanceSummary();

  if (red_black_spiral::g_test_failures == 0) {
    std::printf("\nAll 29 test suites passed.\n");
    return 0;
  }
  std::fprintf(stderr, "\n%d test assertion(s) failed.\n",
               red_black_spiral::g_test_failures);
  return 1;
}
