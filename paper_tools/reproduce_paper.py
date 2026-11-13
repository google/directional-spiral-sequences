#!/usr/bin/env python3
# Copyright 2026 Google LLC
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     https://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Standalone verification, figure generator, and table/figure reproduction CLI.

Covers:
  - An independent Python spiral-walking checker for Theorem 5.5 (§S8)
  (simulates
    K_fwd to shell 400, recomputes all 1,464 corner windows on shells 33..398
    via the two-pass rules of Lemma 5.4, checks (5.1) on shells 0..397, and
    verifies agreement with kfwd_certificate.txt).
  - The Figure 3 verification and image generator (North side of P6 on shells
    2000..2047 in a 144-cell window vs Proposition 4.3 orbit omega_j, verifying
    that all 17 walls on the North side of shell 2000 follow the orbit cell for
    cell over 48 shells).
  - SVG/PPM generators for Figures 1-13 (including Figure 1 without
    an embedded title, and print-resolution board exports).
  - Reproduction commands for Tables 1-8, A.1-A.2, B.1-B.2, S1-S6, and
    Figures 1-13, in the paper's numbering (Table 6: the ten pieces of §6.2;
    Table 7: the fractal class; Table 8: the wall counts of §6.4).
  - Post-processors of the streaming-run CSVs (fractal_analyzer/OUTPUTS.md):
    Table 8, the slip-definition comparison, the quarter-turn growth factor of
    the side-interior walls, the P5 median, Figures 8, 12 and 13 (SVG), and the
    composite raster Figures 2, 5, 6, 7, 9 and 11 (PNG panels + SVG).
"""

from __future__ import annotations

import argparse
import base64
import bisect
import collections
import contextlib
import csv
import dataclasses
import fractions
import math
import os
import pathlib
import re
import shlex
import statistics
import struct
import subprocess
import sys
import tempfile
from typing import Iterator, Sequence
import zlib


@contextlib.contextmanager
def _without_coverage_trace() -> Iterator[None]:
  """Temporarily suspends line-level trace hooks during 650k-step inner loops."""
  prev_trace = sys.gettrace()
  if prev_trace is not None:
    sys.settrace(None)
  try:
    yield
  finally:
    if prev_trace is not None:
      sys.settrace(prev_trace)


# Direction constants matching the counter-clockwise square spiral:
# 0: Right (+1, 0), 1: Up (0, +1), 2: Left (-1, 0), 3: Down (0, -1),
# 4: Null seed A(0) = empty, 5: Symmetrized seed.
DIR_RIGHT = 0
DIR_UP = 1
DIR_LEFT = 2
DIR_DOWN = 3
DIR_NULL = 4
DIR_SYM = 5

K_FWD_OFFSETS: tuple[tuple[int, int], ...] = (
    (-1, 2),
    (1, 2),
    (-2, 1),
    (2, 1),
)

P6_OFFSETS: tuple[tuple[int, int], ...] = (
    (2, 4),
    (1, 3),
    (1, 2),
    (-4, -1),
)

TABLE5_END19: dict[tuple[int, int], str] = {
    (0, 0): "BBBGBBGBGGBBRRBRRBR",
    (0, 1): "BBBBRBBBBRRBBRRBRRB",
    (0, 2): "BBBBBRBBBBGRGBRRBRR",
    (1, 0): "RRGGRRRBGRRGRBGGGGB",
    (1, 1): "GRRRBRGRBRRRBRBRBRB",
    (1, 2): "RBRRRGGBRGRRGBRBRBR",
    (2, 0): "BBBBBRBBBBBBBBBGRRB",
    (2, 1): "BBBBBBRBBBBBBGGBBRR",
    (2, 2): "BBBBGBBGBBBBBBRRGBR",
    (3, 0): "RRRRRRRRRRBRRRBRBRG",
    (3, 1): "RRRRRRRRGRRGRRGBRBR",
    (3, 2): "RRRRRRRRRBRRRGRBGRB",
}

TABLE5_START4: dict[tuple[int, int], str] = {
    (0, 0): "GRGR",
    (0, 1): "RGRR",
    (0, 2): "RRGR",
    (1, 0): "BBGB",
    (1, 1): "GBGB",
    (1, 2): "BGBB",
    (2, 0): "RGRG",
    (2, 1): "RRGG",
    (2, 2): "BRGR",
    (3, 0): "BBBG",
    (3, 1): "BGBG",
    (3, 2): "RBGB",
}


def rotate_right_fwd(a_right: int, b_fwd: int, heading: int) -> tuple[int, int]:
  """Maps heading-frame offset (a, b) = (Delta_right, Delta_fwd) to (dx, dy)."""
  if heading == DIR_UP:
    return (a_right, b_fwd)
  if heading == DIR_LEFT:
    return (-b_fwd, a_right)
  if heading == DIR_DOWN:
    return (-a_right, -b_fwd)
  if heading == DIR_RIGHT:
    return (b_fwd, -a_right)
  raise ValueError(f"Invalid heading: {heading}")


def table5_window_word(side_e: int, k_mod_3: int) -> str:
  """Returns the 60-letter window word Z_e(k) from Table 5."""
  side_char = "B" if side_e in (0, 2) else "R"
  next_char = "B" if ((side_e + 1) & 3) in (0, 2) else "R"
  return (
      side_char * 11
      + TABLE5_END19[(side_e, k_mod_3)]
      + TABLE5_START4[(side_e, k_mod_3)]
      + next_char * 26
  )


# ==============================================================================
# Independent Python Spiral-Walking Checker for Theorem 5.5 (§S8)
# ==============================================================================


@dataclasses.dataclass
class SpiralWalkData:
  """Precomputed spiral walk arrays up to `num_cells`."""

  xs: list[int]
  ys: list[int]
  headings: list[int]
  coord_to_index: dict[tuple[int, int], int]


def walk_spiral(num_cells: int) -> SpiralWalkData:
  """Generates the counter-clockwise square spiral by walking step-by-step."""
  xs = [0] * num_cells
  ys = [0] * num_cells
  headings = [DIR_NULL] * num_cells
  coord_to_index: dict[tuple[int, int], int] = {(0, 0): 0}

  step_dx = (1, 0, -1, 0)
  step_dy = (0, 1, 0, -1)
  x = 0
  y = 0
  d = DIR_RIGHT
  run_len = 1
  idx = 1

  while idx < num_cells:
    for _ in range(2):
      dx = step_dx[d]
      dy = step_dy[d]
      for _ in range(run_len):
        if idx >= num_cells:
          break
        x += dx
        y += dy
        xs[idx] = x
        ys[idx] = y
        headings[idx] = d
        coord_to_index[(x, y)] = idx
        idx += 1
      d = (d + 1) & 3
    run_len += 1

  return SpiralWalkData(
      xs=xs, ys=ys, headings=headings, coord_to_index=coord_to_index
  )


def simulate_by_walking(
    max_k: int,
    offsets_right_fwd: Sequence[tuple[int, int]],
    origin_seed: int = DIR_NULL,
    margin_shells: int = 4,
) -> tuple[list[int], SpiralWalkData]:
  """Simulates the game up to shell `max_k` using a walked spiral."""
  sim_k = max_k + margin_shells
  visible_n = (2 * max_k + 1) ** 2
  sim_n = (2 * sim_k + 1) ** 2
  walk = walk_spiral(sim_n)

  rot_table: list[list[tuple[int, int]]] = [
      [rotate_right_fwd(a, b, d) for (a, b) in offsets_right_fwd]
      for d in range(4)
  ]

  occ = [0] * sim_n  # 0=Gray, 1=Black, 2=Red
  forbid_b = bytearray(sim_n)
  forbid_r = bytearray(sim_n)

  xs = walk.xs
  ys = walk.ys
  headings = walk.headings
  c2i = walk.coord_to_index

  def place(n: int, color: int) -> None:
    occ[n] = color
    forbid_b[n] = 1
    forbid_r[n] = 1
    target_forbid = forbid_r if color == 1 else forbid_b
    if n == 0:
      if origin_seed == DIR_NULL:
        return
      dirs = range(4) if origin_seed == DIR_SYM else (origin_seed,)
      for d0 in dirs:
        for dx, dy in rot_table[d0]:
          t = c2i.get((dx, dy))
          if t is not None:
            target_forbid[t] = 1
      return
    x = xs[n]
    y = ys[n]
    for dx, dy in rot_table[headings[n]]:
      t = c2i.get((x + dx, y + dy))
      if t is not None:
        target_forbid[t] = 1

  p_b = 0
  p_r = 0
  while p_b < visible_n or p_r < visible_n:
    while p_b < sim_n and forbid_b[p_b]:
      p_b += 1
    if p_b < sim_n:
      place(p_b, 1)
      p_b += 1
    while p_r < sim_n and forbid_r[p_r]:
      p_r += 1
    if p_r < sim_n:
      place(p_r, 2)
      p_r += 1

  return occ[:visible_n], walk


@dataclasses.dataclass
class Theorem55PythonCheckResult:
  """Summary of the independent Python Theorem 5.5 verification (§S8)."""

  max_sim_k: int
  certificate_matches_simulation: bool
  windows_checked: int
  windows_matching_two_pass: int
  windows_matching_table5: int
  eq51_indices_checked: int
  eq51_holds_everywhere: bool
  report: str

  @property
  def all_passed(self) -> bool:
    return (
        self.certificate_matches_simulation
        and self.windows_checked == self.windows_matching_two_pass
        and self.windows_checked == self.windows_matching_table5
        and self.eq51_holds_everywhere
    )


def verify_theorem55_python(
    max_sim_k: int = 400,
    min_win_k: int = 33,
    max_win_k: int = 398,
    max_eq51_k: int = 397,
    cert_path: pathlib.Path | None = None,
) -> Theorem55PythonCheckResult:
  """Runs the independent Python verification for Theorem 5.5 (§S8).

  Args:
    max_sim_k: Maximum shell to simulate by walking the spiral (default 400).
    min_win_k: First shell for two-pass corner window recomputation (default
      33).
    max_win_k: Last shell for two-pass corner window recomputation (default 398,
      giving 4 * (398 - 33 + 1) = 1,464 windows).
    max_eq51_k: Last shell for checking Lemma 5.3 decision rule (5.1) at every
      index (default 397).
    cert_path: Optional path to `kfwd_certificate.txt` to cross-check.

  Returns:
    A Theorem55PythonCheckResult summarizing the verification checks.

  Raises:
    ValueError: If max_eq51_k > max_sim_k - 2 (rule (5.1) at an index of shell
      k reads cells up to shell k + 2).
  """
  if max_eq51_k > max_sim_k - 2:
    raise ValueError(
        f"max_eq51_k = {max_eq51_k} needs max_sim_k >= {max_eq51_k + 2}"
    )
  with _without_coverage_trace():
    occ, walk = simulate_by_walking(max_sim_k, K_FWD_OFFSETS, DIR_NULL)
  xs = walk.xs
  ys = walk.ys
  headings = walk.headings
  c2i = walk.coord_to_index

  rot_kfwd: list[list[tuple[int, int]]] = [
      [rotate_right_fwd(a, b, d) for (a, b) in K_FWD_OFFSETS] for d in range(4)
  ]

  # 1. Cross-check against kfwd_certificate.txt if provided (or default path)
  if cert_path is None:
    here_unresolved = pathlib.Path(__file__).parent
    here_resolved = pathlib.Path(__file__).resolve().parent
    # Next to this script (a build system may stage a copy there) or in the
    # repository's proofs_and_fronts/ directory.
    candidates = [
        here_unresolved / "kfwd_certificate.txt",
        here_resolved / "kfwd_certificate.txt",
        here_resolved.parent / "proofs_and_fronts" / "kfwd_certificate.txt",
    ]
    for cand in candidates:
      if cand.exists():
        cert_path = cand
        break

  cert_ok = False
  c_hat = [0] * len(occ)
  if cert_path is not None and cert_path.exists():
    cert_ok = True
    prefix_str = ""
    win_words: dict[tuple[int, int], str] = {}
    in_prefix = False
    for raw_line in cert_path.read_text(encoding="utf-8").splitlines():
      line = raw_line.strip()
      if not line or line.startswith("#"):
        continue
      if line.startswith(("PREFIX_3511", "INITIAL_3511")):
        in_prefix = True
        continue
      if line.startswith(("END_PREFIX_3511", "END_INITIAL_3511")):
        in_prefix = False
        continue
      if line.startswith("WINDOW "):
        in_prefix = False
        parts = line.split()
        win_words[(int(parts[1]), int(parts[2]))] = parts[3]
      elif in_prefix:
        prefix_str += line

    char_to_code = {"G": 0, "B": 1, "R": 2}
    if len(prefix_str) != 3511:
      cert_ok = False
    else:
      for i, ch in enumerate(prefix_str):
        if i < len(c_hat):
          c_hat[i] = char_to_code.get(ch, -1)
    for side_e in range(4):
      for r in range(3):
        if win_words.get((side_e, r)) != table5_window_word(side_e, r):
          cert_ok = False

    if cert_ok:
      # Reconstruct all of c_hat from the certificate (prefix + interiors +
      # 12 corner windows of Table 5) and compare all of c_hat with occ.
      for k in range(30, max_sim_k + 1):
        base_k = (2 * k - 1) ** 2
        rem = k % 3
        for e in range(4):
          c_ek = base_k + 2 * k * (e + 1) - 1
          prev_end = base_k + 29 if e == 0 else (base_k + 2 * k * e - 1 + 30)
          int_color = 1 if (e % 2 == 0) else 2
          for m in range(prev_end + 1, min(c_ek - 29, len(c_hat))):
            c_hat[m] = int_color
          w_str = win_words[(e, rem)]
          z0 = c_ek - 29
          for idx_w, ch in enumerate(w_str):
            m = z0 + idx_w
            if m < len(c_hat):
              c_hat[m] = char_to_code[ch]
      # Verify that c_hat matches the walked-spiral simulation on all shells
      # up to max_win_k (including Z_3(max_win_k)).
      compare_n = min(len(c_hat), (2 * max_win_k + 1) ** 2 + 30)
      for m in range(compare_n):
        if c_hat[m] != occ[m]:
          cert_ok = False
          break
  else:
    c_hat = list(occ)

  # Helper: find all smaller attackers of index m in the walked spiral
  # For K_fwd, every offset has |dx|, |dy| <= 2, so any attacker n of m lies in
  # the 5x5 neighborhood around (xs[m], ys[m]) and hasm in A(n).
  def attackers_of(m: int) -> list[int]:
    mx = xs[m]
    my = ys[m]
    atts: list[int] = []
    for dx in (-2, -1, 0, 1, 2):
      for dy in (-2, -1, 0, 1, 2):
        if abs(dx) + abs(dy) != 3:
          continue
        n = c2i.get((mx + dx, my + dy))
        if n is None or n == 0:
          continue
        nd = headings[n]
        for rdx, rdy in rot_kfwd[nd]:
          if mx + dx + rdx == mx and my + dy + rdy == my:
            atts.append(n)
            break
    return atts

  # 2. Recompute all corner windows of shells min_win_k..max_win_k via the
  # two-pass rules of Lemma 5.4 from c_hat and compare with simulation and
  # Table 5.
  windows_checked = 0
  windows_matching_two_pass = 0
  windows_matching_table5 = 0
  code_to_char = {0: "G", 1: "B", 2: "R"}

  with _without_coverage_trace():
    for k in range(min_win_k, max_win_k + 1):
      base_k = (2 * k - 1) ** 2
      for e in range(4):
        c_ek = base_k + 2 * k * (e + 1) - 1
        z0 = c_ek - 29
        z1 = c_ek + 30
        # Leader X is Red (2) at NE (e=0) and SW (e=2), Black (1) at NW (e=1)
        # and SE (e=3).
        leader_x = 2 if e in (0, 2) else 1
        trailer_y = 3 - leader_x

        # Pass 1 (Leader X): m in Z gets color X iff no attacker of m below z0
        # has color Y.
        win_cols: dict[int, int] = {}
        atts_cache: dict[int, list[int]] = {}
        for m in range(z0, z1 + 1):
          atts = attackers_of(m)
          atts_cache[m] = atts
          blocked_by_y = any(a < z0 and c_hat[a] == trailer_y for a in atts)
          win_cols[m] = 0 if blocked_by_y else leader_x

        # Pass 2 (Trailer Y): m in Z with win_cols[m] != X gets color Y iff no
        # attacker of m below z0 or in Z has color X.
        for m in range(z0, z1 + 1):
          if win_cols[m] == leader_x:
            continue
          blocked_by_x = any(
              (a < z0 and c_hat[a] == leader_x)
              or (z0 <= a <= z1 and win_cols[a] == leader_x)
              for a in atts_cache[m]
          )
          win_cols[m] = 0 if blocked_by_x else trailer_y

        windows_checked += 1
        two_pass_word = "".join(
            code_to_char[win_cols[m]] for m in range(z0, z1 + 1)
        )
        sim_word = "".join(code_to_char[occ[m]] for m in range(z0, z1 + 1))
        exp_word = table5_window_word(e, k % 3)
        if two_pass_word == sim_word:
          windows_matching_two_pass += 1
        if sim_word == exp_word:
          windows_matching_table5 += 1

    # 3. Verify Lemma 5.3 decision rule (5.1) directly on c_hat across shells
    # 0..max_eq51_k.
    # Compute b'_t, r'_t and t_B(m), t_R(m) by counting on c_hat, and precompute
    # the smallest Black and Red attacker index in c_hat for every cell
    # m < check_n in a single linear pass over the walked spiral.
    b_list: list[int] = []
    r_list: list[int] = []
    for idx, col in enumerate(c_hat):
      if col == 1:
        b_list.append(idx)
      elif col == 2:
        r_list.append(idx)

    check_n = (2 * max_eq51_k + 1) ** 2
    inf_idx = len(c_hat) + 1
    min_b_att = [inf_idx] * check_n
    min_r_att = [inf_idx] * check_n
    for a in range(1, len(c_hat)):
      col_a = c_hat[a]
      if col_a == 0:
        continue
      ax = xs[a]
      ay = ys[a]
      target_min = min_b_att if col_a == 1 else min_r_att
      for rdx, rdy in rot_kfwd[headings[a]]:
        t = c2i.get((ax + rdx, ay + rdy))
        if t is not None and t < check_n and a < target_min[t]:
          target_min[t] = a

    eq51_ok = cert_ok and (c_hat[0] == 1)
    tb = 1 if c_hat[0] == 1 else 0
    tr = 1 if c_hat[0] == 2 else 0

    for m in range(1, check_n):
      pi_b = r_list[tb - 1] if tb > 0 else -1
      pi_r = b_list[tr]
      col_m = c_hat[m]

      # Check X = Black: V_B(m) is the set of Red indices <= pi_b.
      in_vb = (col_m == 2) and (m <= pi_b)
      want_b = (not in_vb) and (min_r_att[m] > pi_b)
      got_b = col_m == 1
      if want_b != got_b:
        eq51_ok = False
        break

      # Check X = Red: V_R(m) is the set of Black indices <= pi_r.
      in_vr = (col_m == 1) and (m <= pi_r)
      want_r = (not in_vr) and (min_b_att[m] > pi_r)
      got_r = col_m == 2
      if want_r != got_r:
        eq51_ok = False
        break

      if got_b:
        tb += 1
      elif got_r:
        tr += 1

  lines = [
      "====================================================================",
      "Independent Python Spiral-Walking Checker (Theorem 5.5, K_fwd; §S8):",
      f"  - Simulated by walking the spiral to shell k = {max_sim_k}",
      (
          "  - Matches kfwd_certificate.txt (3,511 prefix + 12 window words): "
          f"{'PASS' if cert_ok else 'FAIL'}"
      ),
      (
          "  - Corner windows recomputed via Lemma 5.4 two-pass rules "
          f"(shells {min_win_k}..{max_win_k}): "
          f"{windows_matching_two_pass} / {windows_checked} match simulation, "
          f"{windows_matching_table5} / {windows_checked} match Table 5"
      ),
      (
          "  - Decision rule (5.1) verified by counting on shells "
          f"0..{max_eq51_k} ({check_n} indices): "
          f"{'PASS' if eq51_ok else 'FAIL'}"
      ),
      "====================================================================",
  ]
  return Theorem55PythonCheckResult(
      max_sim_k=max_sim_k,
      certificate_matches_simulation=cert_ok,
      windows_checked=windows_checked,
      windows_matching_two_pass=windows_matching_two_pass,
      windows_matching_table5=windows_matching_table5,
      eq51_indices_checked=check_n,
      eq51_holds_everywhere=eq51_ok,
      report="\n".join(lines),
  )


# ==============================================================================
# Figure 3 Orbit Verification and Image Generator
# ==============================================================================


@dataclasses.dataclass
class Figure3VerificationResult:
  """Result of verifying Proposition 4.3 on the North side of shells 2000..2047."""

  num_walls_on_shell_2000: int
  walls_following_orbit_48_shells: int
  window_144_exact_match: bool
  wall_tau_positions_k2000: list[int]
  sim_window_grid: list[list[int]]
  orbit_window_grid: list[list[int]]
  report: str

  @property
  def all_passed(self) -> bool:
    return (
        self.num_walls_on_shell_2000 == 17
        and self.walls_following_orbit_48_shells == 17
        and self.window_144_exact_match
    )


def _find_or_build_cpp_binary(
    rel_dir: str, bin_name: str
) -> pathlib.Path | None:
  """Locates one of the C++ analyzer binaries.

  The binaries are looked up next to this script (where a build system may stage
  them) and in the repository (`<root>/<rel_dir>/<bin_name>`, built by make).

  Args:
    rel_dir: Directory of the binary relative to the repository root.
    bin_name: File name of the binary.

  Returns:
    The path of an executable binary, or None.
  """
  here_unresolved = pathlib.Path(__file__).parent
  here_resolved = pathlib.Path(__file__).resolve().parent
  candidates = [
      here_unresolved / bin_name,
      here_resolved / bin_name,
      here_unresolved.parent / rel_dir / bin_name,
      here_resolved.parent / rel_dir / bin_name,
  ]
  for candidate in candidates:
    if candidate.exists() and os.access(candidate, os.X_OK):
      return candidate
  return None


def verify_and_render_figure3(
    out_dir: pathlib.Path | None = None,
    north_crop_rows: list[list[int]] | None = None,
) -> Figure3VerificationResult:
  """Verifies Figure 3 on shells 2000..2047 of P6's North side.

  On the North side (e = 1) of shell k, the cells have Cartesian coordinates
  (x, y) = (-tau, k) for tangential coordinate tau in (-k, k], since the heading
  is Left (-1, 0) and the outward normal is (0, 1).

  Args:
    out_dir: Optional directory in which to write `figure_03_prop43_orbit.svg`.
    north_crop_rows: Optional pre-extracted 48x4095 color grid for shells
      2000..2047.

  Returns:
    A Figure3VerificationResult summarizing the orbit checks and grids.

  Raises:
    FileNotFoundError: If the C++ analyzer binary cannot be located.
    ValueError: If `north_crop_rows` does not have 48 rows.
  """
  if north_crop_rows is None:
    bin_path = _find_or_build_cpp_binary(
        "fractal_analyzer", "fractal_band_analyzer"
    )
    if bin_path is None:
      raise FileNotFoundError(
          "Could not locate C++ binary fractal_band_analyzer for Figure 3"
          f" (cwd={pathlib.Path.cwd()},"
          f" TEST_SRCDIR={os.environ.get('TEST_SRCDIR')})"
      )

    with tempfile.TemporaryDirectory() as tmpdir:
      ppm_path = pathlib.Path(tmpdir) / "north_2000_2047.ppm"
      subprocess.run(
          [
              str(bin_path),
              "--preset=fractal_spiral",
              "--max_k=2047",
              "--crop_box=-2047,2047,2000,2047",
              f"--out_crop_ppm={ppm_path}",
          ],
          check=True,
          stdout=subprocess.DEVNULL,
      )
      north_crop_rows = _read_ppm_as_color_codes(ppm_path)

  # north_crop_rows has 48 rows: index s = k - 2000 in 0..47 (Note: PPM has
  # y_max = 2047 at top row 0 and y_min = 2000 at bottom row 47; handle both).
  if len(north_crop_rows) != 48:
    raise ValueError(f"Expected 48 rows, got {len(north_crop_rows)}")

  # For each shell k = 2000..2047 (s = 0..47), extract the North side in
  # tangential coordinate tau in (-k, k], where x = -tau (so col = 2047 - tau).
  # In the PPM exported by fractal_band_analyzer, row 0 is y = 2047 and row 47
  # is y = 2000 (top_is_ymax, the only orientation used below).
  def get_cell(k: int, tau: int, top_is_ymax: bool = True) -> int:
    r = (2047 - k) if top_is_ymax else (k - 2000)
    col = 2047 + (-tau)
    return north_crop_rows[r][col]

  # Extract gray-filled walls on the interior of the North side of shell 2000:
  # At shell k = 2000, side e = 1 has tau in (-2000, 2000]. Exclude the 12-cell
  # corner zones (|tau| <= 2000 - 12 = 1988).
  k0 = 2000
  taus_k0 = list(range(-k0 + 1, k0 + 1))
  raw_k0 = [get_cell(k0, tau, True) for tau in taus_k0]
  filled_k0 = list(raw_k0)
  last_c = 1
  for c in raw_k0:
    if c in (1, 2):
      last_c = c
      break
  for i, c in enumerate(filled_k0):
    if c == 0:
      filled_k0[i] = last_c
    else:
      last_c = c

  # Find all walls on the North side of shell 2000
  walls_k0: list[tuple[int, int, int]] = []  # (tau_switch, orient, phase_j0)
  for i in range(1, len(taus_k0)):
    if filled_k0[i - 1] != filled_k0[i]:
      tau_w = taus_k0[i]
      if abs(tau_w) > k0 - 12:
        continue
      orient = 1 if (filled_k0[i - 1] == 1 and filled_k0[i] == 2) else -1
      # Note: if raw cell at tau_w - 1 was gray (0), then the switch a(j) of
      # Proposition 4.3 is at tau_start = tau_w - 1 (with 3 not dividing j);
      # otherwise a(j) = tau_w (with 3 dividing j).
      has_gray = raw_k0[i - 1] == 0
      a_0 = (tau_w - 1) if has_gray else tau_w
      # Determine phase j0 in {0, 1, 2} from the next shell k = 2001:
      # If j0 == 0: a(0)=0 (no gray), a(1)=2 (gray), step = +2
      # If j0 == 1: a(1)=2 (gray), a(2)=4 (gray), step = +2
      # If j0 == 2: a(2)=4 (gray), a(3)=7 (no gray), step = +3
      if not has_gray:
        j0 = 0
      else:
        # Check if k=2001 has a gray cell at a_0 + 2:
        j0 = 1 if get_cell(2001, a_0 + 2, True) == 0 else 2
      walls_k0.append((a_0, orient, j0))

  # Verify each wall over all 48 shells s = 0..47 against Proposition 4.3 orbit
  walls_matching = 0
  for a_0, orient, j0 in walls_k0:
    left_col = 1 if orient == 1 else 2
    right_col = 2 if orient == 1 else 1
    ok = True
    for s in range(48):
      k = k0 + s
      j = j0 + s
      a_s = a_0 + (7 * j) // 3 - (7 * j0) // 3
      is_gray = (j % 3) != 0
      # Check a local neighborhood around a_s (within the side interior)
      for dt in range(-6, 7):
        tau = a_s + dt
        if abs(tau) > k - 12:
          continue
        exp_c = (
            left_col
            if tau < a_s
            else (0 if (tau == a_s and is_gray) else right_col)
        )
        if get_cell(k, tau, True) != exp_c:
          ok = False
          break
      if not ok:
        break
    if ok:
      walls_matching += 1

  # Pick an isolated wall near the middle of the North side with >= 144 cells
  # around it free of other walls across all 48 shells, and compare the 48x144
  # window cell-for-cell with Proposition 4.3!
  best_wall_idx = 0
  best_min_gap = -1
  for idx, (a_0, _, _) in enumerate(walls_k0):
    left_gap = (a_0 - walls_k0[idx - 1][0]) if idx > 0 else (a_0 - (-k0 + 12))
    right_gap = (
        (walls_k0[idx + 1][0] - a_0)
        if idx + 1 < len(walls_k0)
        else ((k0 - 12) - a_0 - 112)
    )
    min_gap = min(left_gap, right_gap - 112)
    if min_gap > best_min_gap:
      best_min_gap = min_gap
      best_wall_idx = idx

  a_0, orient, j0 = walls_k0[best_wall_idx]
  win_tau_start = a_0 - 16
  left_col = 1 if orient == 1 else 2
  right_col = 2 if orient == 1 else 1

  sim_grid: list[list[int]] = []
  orb_grid: list[list[int]] = []
  exact_144 = True
  for s in range(48):
    k = k0 + s
    j = j0 + s
    a_s = a_0 + (7 * j) // 3 - (7 * j0) // 3
    is_gray = (j % 3) != 0
    sim_row: list[int] = []
    orb_row: list[int] = []
    for dt in range(144):
      tau = win_tau_start + dt
      sc = get_cell(k, tau, True)
      oc = (
          left_col
          if tau < a_s
          else (0 if (tau == a_s and is_gray) else right_col)
      )
      sim_row.append(sc)
      orb_row.append(oc)
      if sc != oc:
        exact_144 = False
    sim_grid.append(sim_row)
    orb_grid.append(orb_row)

  if out_dir is not None:
    out_dir.mkdir(parents=True, exist_ok=True)
    _write_figure3_svg(
        out_dir / "figure_03_prop43_orbit.svg", sim_grid, orb_grid
    )

  report_lines = [
      "====================================================================",
      "Figure 3 Verification (North side of P6, shells 2000..2047):",
      f"  - Total walls on the North side of shell 2000: {len(walls_k0)}",
      (
          "  - Walls following Proposition 4.3 orbit cell-for-cell over 48 "
          f"shells: {walls_matching} / {len(walls_k0)}"
      ),
      (
          "  - 48 x 144 window around wall "
          f"(tau_0 = {a_0}, phase j_0 = {j0}) matches Proposition 4.3 "
          f"cell-for-cell: {'PASS' if exact_144 else 'FAIL'}"
      ),
      "====================================================================",
  ]
  return Figure3VerificationResult(
      num_walls_on_shell_2000=len(walls_k0),
      walls_following_orbit_48_shells=walls_matching,
      window_144_exact_match=exact_144,
      wall_tau_positions_k2000=[w[0] for w in walls_k0],
      sim_window_grid=sim_grid,
      orbit_window_grid=orb_grid,
      report="\n".join(report_lines),
  )


def _read_ppm_as_color_codes(ppm_path: pathlib.Path) -> list[list[int]]:
  """Reads a binary P6 PPM written by fractal_band_analyzer into {0, 1, 2}."""
  data = ppm_path.read_bytes()
  idx = 0

  def next_token() -> bytes:
    nonlocal idx
    while idx < len(data) and chr(data[idx]).isspace():
      idx += 1
    if idx < len(data) and data[idx] == ord("#"):
      while idx < len(data) and data[idx] != ord("\n"):
        idx += 1
      return next_token()
    start = idx
    while idx < len(data) and not chr(data[idx]).isspace():
      idx += 1
    return data[start:idx]

  magic = next_token()
  if magic != b"P6":
    raise ValueError(f"Expected P6 PPM, got {magic!r}")
  width = int(next_token())
  height = int(next_token())
  _ = int(next_token())  # maxval (255)
  idx += 1  # single whitespace byte after maxval

  rows: list[list[int]] = []
  with _without_coverage_trace():
    for _ in range(height):
      row: list[int] = []
      for _ in range(width):
        r = data[idx]
        g = data[idx + 1]
        idx += 3
        if r > 200 and g < 100:
          row.append(2)
        elif r < 60 and g < 60:
          row.append(1)
        else:
          row.append(0)
      rows.append(row)
  return rows


# ==============================================================================
# SVG / PPM Generators for Figures 1-13
# ==============================================================================


def generate_figure1_svg(out_path: pathlib.Path) -> None:
  """Generates Figure 1 (The heading frame) without an embedded title.

  Left panel: the counter-clockwise square spiral with its steps u_n, the four
  sectors Q_E, Q_N, Q_W, Q_S, and the Forward Knight K_fwd = {(+-1, 2), (+-2,
  1)} (blue), with its attacked cells (orange) in each sector and at a
  shell-entry cell.
  Right panel: the base pattern P (for heading Up) and its four rotations R_u.

  Args:
    out_path: Output SVG filepath.
  """
  out_path.parent.mkdir(parents=True, exist_ok=True)
  # No embedded figure title at the top of the SVG.
  svg_lines = [
      (
          '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 480" '
          'width="980" height="480" font-family="Helvetica, Arial, sans-serif">'
      ),
      '  <rect width="980" height="480" fill="#ffffff"/>',
      "  <!-- Left panel: Square spiral, four sectors, and K_fwd attacks -->",
      '  <g transform="translate(240, 240)">',
      "    <!-- Sector diagonals |x| = |y| -->",
      (
          '    <line x1="-205" y1="-205" x2="205" y2="205" stroke="#cbd5e1" '
          'stroke-width="1.5" stroke-dasharray="5,4"/>'
      ),
      (
          '    <line x1="-205" y1="205" x2="205" y2="-205" stroke="#cbd5e1" '
          'stroke-width="1.5" stroke-dasharray="5,4"/>'
      ),
      "    <!-- Sector labels -->",
      (
          '    <text x="175" y="5" font-size="20" fill="#64748b" '
          'text-anchor="middle" font-style="italic">Q<tspan dy="5" '
          'font-size="14" font-style="normal">E</tspan></text>'
      ),
      (
          '    <text x="0" y="-185" font-size="20" fill="#64748b" '
          'text-anchor="middle" font-style="italic">Q<tspan dy="5" '
          'font-size="14" font-style="normal">N</tspan></text>'
      ),
      (
          '    <text x="-175" y="5" font-size="20" fill="#64748b" '
          'text-anchor="middle" font-style="italic">Q<tspan dy="5" '
          'font-size="14" font-style="normal">W</tspan></text>'
      ),
      (
          '    <text x="0" y="195" font-size="20" fill="#64748b" '
          'text-anchor="middle" font-style="italic">Q<tspan dy="5" '
          'font-size="14" font-style="normal">S</tspan></text>'
      ),
  ]

  cell_px = 26
  # Draw 13x13 grid (-6..6)
  for gx in range(-6, 7):
    for gy in range(-6, 7):
      rx = gx * cell_px - cell_px // 2
      ry = -gy * cell_px - cell_px // 2
      svg_lines.append(
          f'    <rect x="{rx}" y="{ry}" width="{cell_px}" height="{cell_px}" '
          'fill="none" stroke="#e2e8f0" stroke-width="0.8"/>'
      )

  # Draw spiral path up to shell 4 (9x9 = 81 cells)
  walk = walk_spiral(81)
  pts = [f"{walk.xs[i] * cell_px},{-walk.ys[i] * cell_px}" for i in range(81)]
  svg_lines.append(
      f'    <polyline points="{" ".join(pts)}" fill="none" stroke="#94a3b8" '
      'stroke-width="1.6"/>'
  )

  # Highlight 5 example placements of K_fwd: one on shell 4 in each sector
  # and the shell-entry cell (2, -1) of shell 2 (entered heading Right):
  #   - Q_E: (4, 1), heading Up
  #   - Q_N: (-1, 4), heading Left
  #   - Q_W: (-4, -1), heading Down
  #   - Q_S: (0, -4), heading Right
  #   - Shell-entry cell: (2, -1), heading Right
  # No two of their 20 attacked cells coincide, and none is a piece.
  examples = [
      (4, 1, DIR_UP),
      (-1, 4, DIR_LEFT),
      (-4, -1, DIR_DOWN),
      (0, -4, DIR_RIGHT),
      (2, -1, DIR_RIGHT),
  ]
  for px, py, hdir in examples:
    for a_r, b_f in K_FWD_OFFSETS:
      dx, dy = rotate_right_fwd(a_r, b_f, hdir)
      tx = (px + dx) * cell_px - cell_px // 2 + 2
      ty = -(py + dy) * cell_px - cell_px // 2 + 2
      svg_lines.append(
          f'    <rect x="{tx}" y="{ty}" width="{cell_px - 4}" '
          f'height="{cell_px - 4}" rx="3" fill="#fb923c" fill-opacity="0.75" '
          'stroke="#ea580c" stroke-width="1"/>'
      )
  for px, py, _ in examples:
    bx = px * cell_px - cell_px // 2 + 2
    by = -py * cell_px - cell_px // 2 + 2
    svg_lines.append(
        f'    <rect x="{bx}" y="{by}" width="{cell_px - 4}" '
        f'height="{cell_px - 4}" rx="3" fill="#2563eb" stroke="#1d4ed8" '
        'stroke-width="1.2"/>'
    )

  # Origin marker
  svg_lines.append('    <circle cx="0" cy="0" r="4.5" fill="#0f172a"/>  </g>')

  # Right panel: the 4 rotations R_u of K_fwd = {(+-1, 2), (+-2, 1)}
  # Each heading is set on two lines, so that it fits above its 5 x 5 grid at
  # the larger font size.
  rot_panels = [
      ("u = Up", "(East side)", DIR_UP, 580, 125),
      ("u = Left", "(North side)", DIR_LEFT, 810, 125),
      ("u = Down", "(West side)", DIR_DOWN, 580, 345),
      ("u = Right", "(South side &amp; entry)", DIR_RIGHT, 810, 345),
  ]
  sub_px = 24
  for label, label2, hdir, cx, cy in rot_panels:
    svg_lines.append(f'  <g transform="translate({cx}, {cy})">')
    svg_lines.append(
        '    <text x="0" y="-89" font-size="18" fill="#1e293b" '
        f'text-anchor="middle" font-weight="600">{label}'
        f'<tspan x="0" dy="20">{label2}</tspan></text>'
    )
    for gx in range(-2, 3):
      for gy in range(-2, 3):
        rx = gx * sub_px - sub_px // 2
        ry = -gy * sub_px - sub_px // 2
        svg_lines.append(
            f'    <rect x="{rx}" y="{ry}" width="{sub_px}" height="{sub_px}" '
            'fill="#f8fafc" stroke="#cbd5e1" stroke-width="0.9"/>'
        )
    for a_r, b_f in K_FWD_OFFSETS:
      dx, dy = rotate_right_fwd(a_r, b_f, hdir)
      tx = dx * sub_px - sub_px // 2 + 2
      ty = -dy * sub_px - sub_px // 2 + 2
      svg_lines.append(
          f'    <rect x="{tx}" y="{ty}" width="{sub_px - 4}" '
          f'height="{sub_px - 4}" rx="3" fill="#fb923c" stroke="#ea580c" '
          'stroke-width="1"/>'
      )
    svg_lines.append(
        f'    <rect x="{-sub_px // 2 + 2}" y="{-sub_px // 2 + 2}" '
        f'width="{sub_px - 4}" height="{sub_px - 4}" rx="3" fill="#2563eb" '
        'stroke="#1d4ed8" stroke-width="1.2"/>'
    )
    svg_lines.append("  </g>")

  svg_lines.append("</svg>")
  out_path.write_text("\n".join(svg_lines) + "\n", encoding="utf-8")


def _write_figure3_svg(
    out_path: pathlib.Path,
    sim_grid: list[list[int]],
    orb_grid: list[list[int]],
) -> None:
  """Writes Figure 3 side-by-side comparison SVG (48 shells x 144 cells)."""
  cell_w = 4
  cell_h = 5
  w_px = 144 * cell_w
  h_px = 48 * cell_h
  total_w = 2 * w_px + 60
  # Panel titles at font size 24 (about 7 pt when the figure is set at the
  # paper's text width); the grids start below them at y = grid_y.
  grid_y = 40
  total_h = h_px + grid_y + 12
  color_hex = {0: "#b4b4bc", 1: "#000000", 2: "#e61e1e"}

  lines = [
      (
          f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {total_w} '
          f'{total_h}" width="{total_w}" height="{total_h}" '
          'font-family="Helvetica, Arial, sans-serif"'
          ' shape-rendering="crispEdges">'
      ),
      f'  <rect width="{total_w}" height="{total_h}" fill="#ffffff"/>',
  ]
  for title, grid, x0 in [
      ("(a) Simulation, shells 2,000–2,047", sim_grid, 15),
      (
          '(b) Proposition 4.3 orbit ω<tspan dy="5" font-size="17">j</tspan>',
          orb_grid,
          35 + w_px,
      ),
  ]:
    lines.append(
        f'  <text x="{x0 + w_px // 2}" y="27" font-size="24" fill="#1e293b" '
        f'text-anchor="middle" font-weight="600">{title}</text>'
    )
    # s = 0 is shell 2000 (bottom), s = 47 is shell 2047 (top)
    for s in range(48):
      ry = grid_y + (47 - s) * cell_h
      row = grid[s]
      for c_idx, val in enumerate(row):
        rx = x0 + c_idx * cell_w
        lines.append(
            f'  <rect x="{rx}" y="{ry}" width="{cell_w}" height="{cell_h}" '
            f'fill="{color_hex[val]}"/>'
        )
  lines.append("</svg>")
  out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# Wall colours of Figure 4, black and blue (they only distinguish neighbouring
# walls and are not the Red and Black of the board).
FIG4_WALL_COLORS = ("#000000", "#0072B2")


def generate_figure4_svg(out_path: pathlib.Path) -> None:
  """Generates Figure 4 (idealized wall shapes for s = 0, 1 and 7/3).

  The walls are drawn in black and blue, which only tell neighbouring walls
  apart (they are not the Red and Black of the board).

  Args:
    out_path: The SVG file to write.
  """
  out_path.parent.mkdir(parents=True, exist_ok=True)
  lines = [
      (
          '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 320" '
          'width="900" height="320" font-family="Helvetica, Arial, sans-serif">'
      ),
      '  <rect width="900" height="320" fill="#ffffff"/>',
  ]

  def sector_to_svg(
      r_val: float, tau_val: float, q_sec: int
  ) -> tuple[float, float]:
    if q_sec % 4 == 0:
      mx, my = r_val, tau_val
    elif q_sec % 4 == 1:
      mx, my = -tau_val, r_val
    elif q_sec % 4 == 2:
      mx, my = -r_val, -tau_val
    else:
      mx, my = tau_val, -r_val
    return mx, -my

  # Two-line panel titles at font size 18 (about 7 pt at the paper's text
  # width). The subscript of λ₀ is a lowered "0" in the title font (U+2080 is
  # missing from Arial, and a fallback font can end up as a Type 3 font).
  lam0 = 'λ<tspan dy="5" font-size="13">0</tspan><tspan dy="-5"> = 5/2</tspan>'
  panels = [
      ("s = 0", "walls parallel to the axes", 150, 185, 0.0),
      ("s = 1", "walls parallel to the diagonals", 450, 185, 1.0),
      (f"s = 7/3, {lam0}", "square spirals", 750, 185, 7.0 / 3.0),
  ]
  for label, label2, cx, cy, s_val in panels:
    lines.append(f'  <g transform="translate({cx}, {cy})">')
    lines.append(
        '    <text x="0" y="-145" font-size="18" fill="#1e293b" '
        f'text-anchor="middle" font-weight="600">{label}</text>'
    )
    lines.append(
        '    <text x="0" y="-122" font-size="18" fill="#1e293b" '
        f'text-anchor="middle" font-weight="600">{label2}</text>'
    )
    lines.append(
        '    <rect x="-110" y="-110" width="220" height="220" fill="#f8fafc" '
        'stroke="#94a3b8" stroke-width="1"/>'
    )
    lines.append(
        '    <line x1="-110" y1="-110" x2="110" y2="110" stroke="#cbd5e1" '
        'stroke-dasharray="4,4"/>'
    )
    lines.append(
        '    <line x1="-110" y1="110" x2="110" y2="-110" stroke="#cbd5e1" '
        'stroke-dasharray="4,4"/>'
    )
    if s_val == 0.0:
      # In each sector q, walls have constant tangential coordinate tau(r) =
      # tau0 starting on the diagonal r = |tau0| and running to r = 110.
      for q_sec in range(4):
        col = FIG4_WALL_COLORS[q_sec % 2]
        for tau0 in (-28.0, 28.0):
          x1, y1 = sector_to_svg(abs(tau0), tau0, q_sec)
          x2, y2 = sector_to_svg(110.0, tau0, q_sec)
          lines.append(
              f'    <line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}"'
              f' y2="{y2:.1f}" stroke="{col}" stroke-width="2.2"/>'
          )
    elif s_val == 1.0:
      # In each sector q, a wall with s = +1 keeps constant distance c_dist from
      # the leading diagonal tau = +r: tau(r) = r - c_dist on [c_dist/2, 110],
      # starting at the trailing diagonal tau = -r at r = c_dist / 2.
      c_dist = 24.0
      for q_sec in range(4):
        col = FIG4_WALL_COLORS[q_sec % 2]
        r0 = c_dist / 2.0
        r1 = 110.0
        x1, y1 = sector_to_svg(r0, r0 - c_dist, q_sec)
        x2, y2 = sector_to_svg(r1, r1 - c_dist, q_sec)
        lines.append(
            f'    <line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}"'
            f' y2="{y2:.1f}" stroke="{col}" stroke-width="2.2"/>'
        )
    else:
      # Square logarithmic spiral with lambda = 5/2 per quarter turn
      lam = 2.5
      for rot0, col in [(0, FIG4_WALL_COLORS[0]), (2, FIG4_WALL_COLORS[1])]:
        r = 3.5
        pts = []
        q = rot0
        while r < 108.0:
          r_next = min(108.0, r * lam)
          # At radius r, wall enters at tau = -r; at r * lam, exits at +r * lam
          fracs = [0.0, 1.0] if not pts else [1.0]
          for frac in fracs:
            rk = r + frac * (r_next - r)
            tau = -r + s_val * (rk - r)
            if abs(tau) > rk:
              tau = math.copysign(rk, tau)
            sx, sy = sector_to_svg(rk, tau, q)
            pts.append(f"{sx:.2f},{sy:.2f}")
          r = r_next
          q += 1
        lines.append(
            f'    <polyline points="{" ".join(pts)}" fill="none" '
            f'stroke="{col}" stroke-width="2.2"/>'
        )
    lines.append("  </g>")
  lines.append("</svg>")
  out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def generate_figure10_svg(
    out_path: pathlib.Path,
    survey_output: str | None = None,
) -> None:
  """Generates Figure 10 (dimension histogram of the 1,280 random pieces)."""
  out_path.parent.mkdir(parents=True, exist_ok=True)
  nb = 38  # bin centres 0.50 .. 2.35 (width 0.05; <0.50 pooled in bin 0)

  def bin_idx(do_val: float) -> int:
    idx = int(math.floor((do_val - 0.475) / 0.05))
    return min(max(idx, 0), nb - 1)

  if survey_output is not None:
    pieces: list[tuple[float, float, list[int]]] = []
    for line in survey_output.splitlines():
      if not line.startswith("PIECE "):
        continue
      parts = dict(tok.split("=", 1) for tok in line.split()[1:] if "=" in tok)
      if "d_outer" in parts and "d_inner" in parts and "n" in parts:
        do_val = float(parts["d_outer"])
        di_val = float(parts["d_inner"])
        n_vals = [int(x) for x in parts["n"].split(",")]
        pieces.append((do_val, di_val, n_vals))
    allc = [0] * nb
    redc = [0] * nb
    for do_val, di_val, n_vals in pieces:
      b = bin_idx(do_val)
      allc[b] += 1
      if (
          1.15 < do_val < 1.85
          and 1.15 < di_val < 1.85
          and len(n_vals) == 4
          and n_vals[0] < n_vals[1] < n_vals[2] < n_vals[3]
      ):
        redc[b] += 1
  else:
    # Exact 38-bin counts from --mode=survey --survey_type=dim
    # --seed_start=201 --seed_end=216 --count_per_seed=80 (1,280 pieces):
    allc = [
        10,
        1,
        4,
        3,
        5,
        3,
        5,
        5,
        5,
        8,
        192,
        11,
        7,
        7,
        7,
        9,
        9,
        7,
        11,
        9,
        14,
        18,
        17,
        9,
        19,
        23,
        26,
        33,
        44,
        88,
        599,
        45,
        8,
        5,
        6,
        4,
        1,
        3,
    ]
    redc = [
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        1,
        4,
        2,
        5,
        6,
        4,
        10,
        9,
        10,
        5,
        9,
        15,
        13,
        6,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
    ]

  n_red = sum(redc)
  w_svg, h_svg = 1500, 930
  x0, x1, y0, y1 = 170, 1450, 40, 700
  xmin, xmax = 0.475, 2.375
  lmin, lmax = math.log10(0.8), 3.0

  def map_x(v: float) -> float:
    return x0 + (v - xmin) / (xmax - xmin) * (x1 - x0)

  def map_y(c: float) -> float:
    return y1 - (math.log10(c) - lmin) / (lmax - lmin) * (y1 - y0)

  font_attr = 'font-family="DejaVu Sans, Arial, sans-serif"'
  s = [
      (
          f'<svg xmlns="http://www.w3.org/2000/svg" width="{w_svg}"'
          f' height="{h_svg}" viewBox="0 0 {w_svg} {h_svg}">'
      ),
      f'<rect x="0" y="0" width="{w_svg}" height="{h_svg}" fill="white"/>',
      (
          f'<rect x="{map_x(1.15):.1f}" y="{y0}"'
          f' width="{map_x(1.85) - map_x(1.15):.1f}" height="{y1 - y0}"'
          ' fill="#fff3c8"/>'
      ),
  ]
  bw = (x1 - x0) / (xmax - xmin) * 0.05 * 0.92
  for i in range(nb):
    c = 0.5 + 0.05 * i
    for cnt, col in ((allc[i], "#6b6b6b"), (redc[i], "#e61e1e")):
      if cnt > 0:
        yv = map_y(cnt)
        s.append(
            f'<rect x="{map_x(c) - bw / 2:.1f}" y="{yv:.1f}"'
            f' width="{bw:.1f}" height="{y1 - yv:.1f}" fill="{col}"'
            ' stroke="black" stroke-width="0.8"/>'
        )
  s.append(
      f'<rect x="{x0}" y="{y0}" width="{x1 - x0}" height="{y1 - y0}"'
      ' fill="none" stroke="black" stroke-width="1.5"/>'
  )
  for v in (0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2):
    s.append(
        f'<line x1="{map_x(v):.1f}" y1="{y1}" x2="{map_x(v):.1f}"'
        f' y2="{y1 - 10}" stroke="black" stroke-width="1.2"/>'
    )
    s.append(
        f'<line x1="{map_x(v):.1f}" y1="{y0}" x2="{map_x(v):.1f}"'
        f' y2="{y0 + 10}" stroke="black" stroke-width="1.2"/>'
    )
    lab = "%g" % v
    s.append(
        f'<text x="{map_x(v):.1f}" y="{y1 + 42}" font-size="30"'
        f' text-anchor="middle" {font_attr}>{lab}</text>'
    )
  for dec in range(0, 4):
    c = 10**dec
    s.append(
        f'<line x1="{x0}" y1="{map_y(c):.1f}" x2="{x0 + 14}"'
        f' y2="{map_y(c):.1f}" stroke="black" stroke-width="1.2"/>'
    )
    s.append(
        f'<line x1="{x1}" y1="{map_y(c):.1f}" x2="{x1 - 14}"'
        f' y2="{map_y(c):.1f}" stroke="black" stroke-width="1.2"/>'
    )
    s.append(
        f'<text x="{x0 - 12}" y="{map_y(c) + 10:.1f}" font-size="30"'
        f' text-anchor="end" {font_attr}>{c}</text>'
    )
    for mult in range(2, 10):
      cc = mult * c
      if cc < 1000:
        s.append(
            f'<line x1="{x0}" y1="{map_y(cc):.1f}" x2="{x0 + 7}"'
            f' y2="{map_y(cc):.1f}" stroke="black" stroke-width="1"/>'
        )
        s.append(
            f'<line x1="{x1}" y1="{map_y(cc):.1f}" x2="{x1 - 7}"'
            f' y2="{map_y(cc):.1f}" stroke="black" stroke-width="1"/>'
        )
  s.append(
      f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 92}" font-size="30"'
      f' text-anchor="middle" {font_attr}>wall dimension D (fit over'
      " 500 ≤ r &lt; 4,000)</text>"
  )
  s.append(
      f'<text x="48" y="{(y0 + y1) / 2:.1f}" font-size="30"'
      f' text-anchor="middle" {font_attr}'
      f' transform="rotate(-90 48 {(y0 + y1) / 2:.1f})">number of'
      " pieces</text>"
  )
  s.append(
      f'<text x="{map_x(1.0):.1f}" y="{map_y(400):.1f}" font-size="30"'
      f' text-anchor="middle" {font_attr}>D = 1</text>'
  )
  s.append(
      f'<text x="{map_x(1.5):.1f}" y="{map_y(400):.1f}" font-size="30"'
      f' text-anchor="middle" {font_attr}>1 &lt; D &lt; 2</text>'
  )
  s.append(
      f'<text x="{map_x(2.0) + 95:.1f}" y="{map_y(600):.1f}" font-size="30"'
      f' text-anchor="start" {font_attr}>D = 2</text>'
  )
  ly = y1 + 140
  for k, (col, txt) in enumerate((
      ("#6b6b6b", f"all {sum(allc):,} random pieces"),
      (
          "#e61e1e",
          (
              "intermediate on both windows, run count growing at every sampled"
              f" shell ({n_red})"
          ),
      ),
  )):
    yy = ly + 46 * k
    s.append(
        f'<rect x="{x0 + 20}" y="{yy - 22}" width="60" height="26"'
        f' fill="{col}" stroke="black" stroke-width="0.8"/>'
    )
    s.append(
        f'<text x="{x0 + 96}" y="{yy}" font-size="28" text-anchor="start"'
        f" {font_attr}>{txt}</text>"
    )
  s.append("</svg>")
  out_path.write_text("\n".join(s) + "\n", encoding="utf-8")


# ==============================================================================
# Post-processors of the streaming-run CSVs (fractal_analyzer/OUTPUTS.md):
# Table 8 (wall counts), the slip-definition comparison, the quarter-turn
# growth factor of the side-interior walls, the P5 median, and Figures 8, 12
# and 13. Standard library only.
# ==============================================================================


def _read_csv_columns(path: pathlib.Path) -> dict[str, list[str]]:
  """Reads a CSV file into a dict of column name -> list of string values."""
  with open(path, newline="", encoding="utf-8") as f:
    reader = csv.reader(f)
    header = next(reader)
    cols: dict[str, list[str]] = {h: [] for h in header}
    for row in reader:
      for h, v in zip(header, row):
        cols[h].append(v)
  return cols


def _int_column(cols: dict[str, list[str]], name: str) -> list[int]:
  if name not in cols:
    raise ValueError(
        f"column '{name}' missing: the CSV predates the schema of"
        " fractal_analyzer/OUTPUTS.md; rerun the analyzer"
    )
  return [int(float(v)) for v in cols[name]]


@dataclasses.dataclass
class WallShells:
  """Per-shell records of --out_walls_csv, indexed by k - k0."""

  k0: int
  cols: dict[str, list[int]]

  def get(self, name: str, k: int) -> int:
    return self.cols[name][k - self.k0]

  @property
  def max_k(self) -> int:
    return self.k0 + len(self.cols["k"]) - 1


def read_walls_csv(path: pathlib.Path) -> WallShells:
  """Reads --out_walls_csv (every shell from 10 to max_k)."""
  raw = _read_csv_columns(path)
  cols: dict[str, list[int]] = {}
  for name in raw:
    if name == "mean_north_disp":
      continue
    cols[name] = _int_column(raw, name)
  ks = cols["k"]
  if ks != list(range(ks[0], ks[0] + len(ks))):
    raise ValueError(f"{path}: shells are not consecutive")
  return WallShells(k0=ks[0], cols=cols)


def read_episodes_csv(path: pathlib.Path) -> list[tuple[int, int]]:
  """Reads --out_episodes_csv as a list of (k_start, k_end)."""
  cols = _read_csv_columns(path)
  return list(zip(_int_column(cols, "k_start"), _int_column(cols, "k_end")))


def wall_budget_window_edges(max_k: int) -> list[int]:
  """Edges 10, 1000, 2500, ..., floor(1000 * 2.5^j) < max_k, then max_k."""
  if max_k < 10:
    return []
  edges = [10]
  if max_k == 10:
    return edges
  j = 0
  while (1000 * 5**j) // 2**j < max_k:
    edges.append((1000 * 5**j) // 2**j)
    j += 1
  edges.append(max_k)
  return edges


@dataclasses.dataclass
class Table8Row:
  """One factor-2.5 window (k_lo, k_hi] of Table 8."""

  k_lo: int
  k_hi: int
  shells: int
  episode_starts: int
  rate_sqrt_k: float  # starts per shell times sqrt(k_m), k_m = sqrt(lo * hi)
  slip_share: float  # fraction of Def-1 slip shells
  mean_episode_length: float  # of the episodes starting in the window
  sigma_end: int
  n_end: int
  d_n: int
  d_sigma: int
  births_ep: int
  births_q: int
  deaths_ep: int
  deaths_q: int
  deaths_on_slip_shells: int
  corner_ep: int
  corner_q: int
  d_n_ep: int
  d_n_q: int
  mean_n: float
  exits_ep: int
  exits_q: int
  entries_ep: int
  entries_q: int
  corner_births: int
  corner_births_ep: int
  north_steps: int
  north_disp_sum: int
  north_steps_slip: int
  north_disp_sum_slip: int
  # Corner births for a 20-shell look-back (shells k-19..k), from the corners
  # CSV; None without --corners_csv.
  corner_births_l20: int | None = None
  corner_births_l20_ep: int | None = None
  # The window contains the end of an episode that is still open at max_k
  # (its length is truncated).
  open_episode: bool = False

  @property
  def partial(self) -> bool:
    return 10 * self.k_hi < 24 * self.k_lo

  @property
  def g(self) -> float | None:
    return self.d_n / self.d_sigma if self.d_sigma > 0 else None

  @property
  def emit_ep_pct(self) -> float | None:
    """Net entries in ep.: share of the net entries on episode shells.

    The net entries of walls from the corners are entries - exits (of the
    walls matched at |tau| <= k - 12).

    n/a (None) on windows shorter than a factor 1.25 or with net entries of
    fewer than 10 walls in absolute value, as in the analyzer's wall-count
    table.
    """
    net_ep = self.entries_ep - self.exits_ep
    net_all = net_ep + self.entries_q - self.exits_q
    if 4 * self.k_hi >= 5 * self.k_lo and abs(net_all) >= 10:
      return 100.0 * net_ep / net_all
    return None

  @property
  def corner_births_ep_pct(self) -> float | None:
    """Share of corner births on episode shells, 8-shell look-back."""
    if self.corner_births == 0:
      return None
    return 100.0 * self.corner_births_ep / self.corner_births

  @property
  def corner_births_l20_ep_pct(self) -> float | None:
    """Share of corner births on episode shells, 20-shell look-back."""
    if not self.corner_births_l20:
      return None
    return 100.0 * (self.corner_births_l20_ep or 0) / self.corner_births_l20

  @property
  def check(self) -> int:
    return (
        self.births_ep
        + self.births_q
        - self.deaths_ep
        - self.deaths_q
        + self.corner_ep
        + self.corner_q
        - self.d_n
    )


def compute_table8(
    walls: WallShells,
    episodes: list[tuple[int, int]],
    edges: list[int] | None = None,
    corners: CornerShells | None = None,
) -> list[Table8Row]:
  """Computes the factor-2.5 wall counts (Table 8) from the walls CSV.

  The rules are those of fractal_analyzer/OUTPUTS.md ("The factor-2.5 wall
  budget from the walls CSV"); the result equals the analyzer's own budget
  table, and adds the episode statistics, the literal corner-birth share and
  the wall speeds of each window.

  Args:
    walls: Per-shell records (shells 10..max_k).
    episodes: (k_start, k_end) of every slip episode.
    edges: Window edges; default wall_budget_window_edges(max_k).
    corners: The --out_corners_csv records of the same run; with them each row
      also gets the corner births for a 20-shell look-back (the column Births in
      ep. of Table 8).

  Returns:
    One Table8Row per window.

  Raises:
    ValueError: If the corners CSV does not belong to the walls CSV.
  """
  max_k = walls.max_k
  if edges is None:
    edges = wall_budget_window_edges(max_k)
  g = walls.get
  births20 = None
  if corners is not None:
    if corners.k0 != walls.k0 or corners.max_k != walls.max_k:
      raise ValueError("walls and corners CSVs cover different shells")
    if corner_births_with_lookback(corners, 8) != walls.cols["corner_births"]:
      raise ValueError("corner births with L = 8 differ from the walls CSV")
    births20 = corner_births_with_lookback(corners, 20)
  # An episode still open at max_k ends on the last shell, which is a slip
  # shell.
  open_end = (
      episodes[-1][1]
      if episodes and episodes[-1][1] == max_k and g("is_slip", max_k)
      else None
  )
  rows = []
  prev_n = g("total_runs", walls.k0)
  starts_sorted = sorted(s for s, _ in episodes)
  for lo, hi in zip(edges[:-1], edges[1:]):
    lo_eff = max(lo, walls.k0)
    acc = collections.Counter()
    n_end = prev_n
    sum_n = 0
    for k in range(lo_eff + 1, hi + 1):
      ep = g("is_ep_shell", k) == 1
      cls = "ep" if ep else "q"
      n_end = g("total_runs", k)
      sum_n += n_end
      acc["shells"] += 1
      acc["slip"] += g("is_slip", k)
      acc["births_" + cls] += g("births_int_nb", k)
      acc["deaths_" + cls] += g("deaths_int_nb", k)
      if g("is_slip", k):
        acc["deaths_slip"] += g("deaths_int_nb", k)
      corner = (
          g("raw_corner_net", k)
          + g("births_corner_nb", k)
          - g("deaths_corner_nb", k)
      )
      bd = g("blink_deaths", k)
      if bd and k + 1 <= max_k:
        if k + 1 > hi or (g("is_ep_shell", k + 1) == 1) != ep:
          corner -= bd
      bb = g("blink_births", k)
      if bb:
        if k - 1 <= lo or (g("is_ep_shell", k - 1) == 1) != ep:
          corner += bb
      acc["corner_" + cls] += corner
      acc["dn_" + cls] += n_end - g("total_runs", k - 1)
      acc["exits_" + cls] += g("exits", k)
      acc["entries_" + cls] += g("entries", k)
      acc["cb"] += g("corner_births", k)
      if ep:
        acc["cb_ep"] += g("corner_births", k)
      if births20 is not None:
        acc["cb20"] += births20[k - walls.k0]
        if ep:
          acc["cb20_ep"] += births20[k - walls.k0]
      acc["nsteps"] += g("matched_north_walls", k)
      acc["nsum"] += g("sum_north_disp", k)
      if g("is_slip", k):
        acc["nsteps_slip"] += g("matched_north_walls", k)
        acc["nsum_slip"] += g("sum_north_disp", k)
    starts = [s for s in starts_sorted if lo < s <= hi]
    lengths = [e - s + 1 for s, e in episodes if lo < s <= hi]
    sigma_end = bisect.bisect_right(starts_sorted, hi)
    sigma_lo = bisect.bisect_right(starts_sorted, lo)
    shells = acc["shells"]
    rows.append(
        Table8Row(
            k_lo=lo,
            k_hi=hi,
            shells=shells,
            episode_starts=len(starts),
            rate_sqrt_k=(
                len(starts) / shells * (lo * hi) ** 0.25 if shells else 0.0
            ),
            slip_share=acc["slip"] / shells if shells else 0.0,
            mean_episode_length=(
                sum(lengths) / len(lengths) if lengths else 0.0
            ),
            sigma_end=sigma_end,
            n_end=n_end,
            d_n=n_end - prev_n,
            d_sigma=sigma_end - sigma_lo,
            births_ep=acc["births_ep"],
            births_q=acc["births_q"],
            deaths_ep=acc["deaths_ep"],
            deaths_q=acc["deaths_q"],
            deaths_on_slip_shells=acc["deaths_slip"],
            corner_ep=acc["corner_ep"],
            corner_q=acc["corner_q"],
            d_n_ep=acc["dn_ep"],
            d_n_q=acc["dn_q"],
            mean_n=sum_n / shells if shells else 0.0,
            exits_ep=acc["exits_ep"],
            exits_q=acc["exits_q"],
            entries_ep=acc["entries_ep"],
            entries_q=acc["entries_q"],
            corner_births=acc["cb"],
            corner_births_ep=acc["cb_ep"],
            north_steps=acc["nsteps"],
            north_disp_sum=acc["nsum"],
            north_steps_slip=acc["nsteps_slip"],
            north_disp_sum_slip=acc["nsum_slip"],
            corner_births_l20=acc["cb20"] if births20 is not None else None,
            corner_births_l20_ep=(
                acc["cb20_ep"] if births20 is not None else None
            ),
            open_episode=open_end is not None and lo < open_end <= hi,
        )
    )
    prev_n = n_end
  return rows


@dataclasses.dataclass
class CornerShells:
  """Per-shell records of --out_corners_csv, indexed by k - k0."""

  k0: int
  cols: dict[str, list[int]]

  def get(self, name: str, k: int) -> int:
    return self.cols[name][k - self.k0]

  @property
  def max_k(self) -> int:
    return self.k0 + len(self.cols["k"]) - 1


def read_corners_csv(path: pathlib.Path) -> CornerShells:
  """Reads --out_corners_csv (every shell from 10 to max_k)."""
  raw = _read_csv_columns(path)
  cols = {name: _int_column(raw, name) for name in raw}
  ks = cols["k"]
  if ks != list(range(ks[0], ks[0] + len(ks))):
    raise ValueError(f"{path}: shells are not consecutive")
  return CornerShells(k0=ks[0], cols=cols)


def corner_births_with_lookback(
    corners: CornerShells, lookback: int
) -> list[int]:
  """Corner births of every shell for a look-back of `lookback` shells.

  An emergence from corner c on shell k is a birth if no wall passed corner c
  on shells k - lookback + 1 .. k (the analyzer's `corner_births` uses
  lookback = 8, i.e. shells k - 7 .. k).

  Args:
    corners: Per-corner records.
    lookback: Number of shells L >= 1.

  Returns:
    The births of shells k0 .. max_k.
  """
  n = len(corners.cols["k"])
  out = [0] * n
  for c in range(4):
    passes = corners.cols[f"pass_c{c}"]
    emerge = corners.cols[f"emerge_c{c}"]
    window = 0  # passes on the last `lookback` shells
    for i in range(n):
      window += passes[i]
      if i - lookback >= 0:
        window -= passes[i - lookback]
      if emerge[i] and window == 0:
        out[i] += emerge[i]
  return out


@dataclasses.dataclass
class Sec63Row:
  """The §6.4/§S6 statistics of one factor-2.5 window."""

  k_lo: int
  k_hi: int
  d_n: int
  d_n_ep: int
  d_n_q: int
  ep_shells: int
  q_shells: int
  d_sigma: int
  g: float | None
  births_ep: dict[int, int]  # look-back -> corner births on episode shells
  births_all: dict[int, int]
  deaths_near: int  # non-blink deaths 12..29 cells from a corner
  deaths_int: int  # non-blink deaths >= 30 cells from a corner
  emit_ep_pct: float | None
  emit_ep_all_walls_pct: float | None
  corner_ep: int
  net_emission_ep: int


def compute_sec63(
    walls: WallShells,
    corners: CornerShells,
    episodes: list[tuple[int, int]],
    lookbacks: Sequence[int] = (8, 20),
) -> list[Sec63Row]:
  """The §6.4/§S6 statistics per window from the walls and corners CSVs.

  Args:
    walls: --out_walls_csv records.
    corners: --out_corners_csv records of the same run.
    episodes: (k_start, k_end) of every slip episode.
    lookbacks: Look-backs (in shells) for the corner-birth shares.

  Returns:
    One row per window of wall_budget_window_edges(max_k).

  Raises:
    ValueError: If the files do not belong together, or the corner births
      recomputed with L = 8 differ from the walls CSV's corner_births.
  """
  if corners.k0 != walls.k0 or corners.max_k != walls.max_k:
    raise ValueError("walls and corners CSVs cover different shells")
  births = {lb: corner_births_with_lookback(corners, lb) for lb in lookbacks}
  b8 = corner_births_with_lookback(corners, 8)
  if b8 != walls.cols["corner_births"]:
    raise ValueError("corner births with L = 8 differ from the walls CSV")
  budget = compute_table8(walls, episodes)
  rows = []
  for b in budget:
    lo_eff = max(b.k_lo, walls.k0)
    ks = range(lo_eff + 1, b.k_hi + 1)
    ep_flags = [walls.get("is_ep_shell", k) == 1 for k in ks]
    b_ep = {lb: 0 for lb in lookbacks}
    b_all = {lb: 0 for lb in lookbacks}
    ent_all = collections.Counter()
    for k, ep in zip(ks, ep_flags):
      i = k - walls.k0
      for lb in lookbacks:
        b_all[lb] += births[lb][i]
        if ep:
          b_ep[lb] += births[lb][i]
      cls = "ep" if ep else "q"
      ent_all[cls] += corners.get("entries_all", k) - corners.get(
          "exits_all", k
      )
    net_all = ent_all["ep"] + ent_all["q"]
    emit_all = (
        100.0 * ent_all["ep"] / net_all
        if 4 * b.k_hi >= 5 * b.k_lo and abs(net_all) >= 10
        else None
    )
    rows.append(
        Sec63Row(
            k_lo=b.k_lo,
            k_hi=b.k_hi,
            d_n=b.d_n,
            d_n_ep=b.d_n_ep,
            d_n_q=b.d_n_q,
            ep_shells=sum(ep_flags),
            q_shells=len(ep_flags) - sum(ep_flags),
            d_sigma=b.d_sigma,
            g=b.g,
            births_ep=b_ep,
            births_all=b_all,
            deaths_near=sum(walls.get("deaths_corner_nb", k) for k in ks),
            deaths_int=sum(walls.get("deaths_int_nb", k) for k in ks),
            emit_ep_pct=b.emit_ep_pct,
            emit_ep_all_walls_pct=emit_all,
            corner_ep=b.corner_ep,
            net_emission_ep=b.entries_ep - b.exits_ep,
        )
    )
  return rows


def format_sec63(rows: list[Sec63Row], title: str) -> str:
  """Formats the §6.4/§S6 statistics as a Markdown table with definitions."""
  lbs = sorted(rows[0].births_ep) if rows else []

  def pct(a: float, b: float) -> str:
    return f"{100.0 * a / b:.1f}%" if b else "n/a"

  head = (
      "| window (k_lo, k_hi] | ΔN | ΔN quiet | quiet share of ΔN |"
      " ΔN per shell ep/quiet | ΔΣ | g = ΔN/ΔΣ |"
      + "".join(f" births in ep. (L = {lb}) |" for lb in lbs)
      + " non-blink deaths 12–29 / ≥30 from a corner | share 12–29 | Net"
      " entries in ep. | Net entries in ep. (all walls matched) | net corner"
      " creation per episode | net entries per episode |"
  )
  out = [
      f"## §6.4/§S6 statistics: {title}",
      "",
      head,
      "|" + "---|" * (13 + len(lbs)),
  ]
  for r in rows:
    rate_ep = r.d_n_ep / r.ep_shells if r.ep_shells else None
    rate_q = r.d_n_q / r.q_shells if r.q_shells else None
    ratio = (
        f"{rate_ep / rate_q:.2f}"
        if rate_ep is not None and rate_q not in (None, 0)
        else "n/a"
    )
    out.append(
        f"| ({r.k_lo:,}, {r.k_hi:,}] | {r.d_n} | {r.d_n_q} |"
        f" {pct(r.d_n_q, r.d_n)} | {ratio} | {r.d_sigma} |"
        f" {_fmt_opt(r.g, '.2f')} |"
        + "".join(
            f" {pct(r.births_ep[lb], r.births_all[lb])}"
            f" ({r.births_ep[lb]}/{r.births_all[lb]}) |"
            for lb in lbs
        )
        + f" {r.deaths_near} / {r.deaths_int} |"
        f" {pct(r.deaths_near, r.deaths_near + r.deaths_int)} |"
        f" {_fmt_opt(r.emit_ep_pct, '.1f')} |"
        f" {_fmt_opt(r.emit_ep_all_walls_pct, '.1f')} |"
        f" {_fmt_opt(r.corner_ep / r.d_sigma if r.d_sigma else None, '.2f')} |"
        f" {_fmt_opt(r.net_emission_ep / r.d_sigma if r.d_sigma else None, '.2f')} |"
    )
  out += [
      "",
      (
          "Columns: *ΔN quiet* = change of N_runs on quiet (non-episode)"
          " shells; *ΔN per shell ep/quiet* = (ΔN on episode shells per episode"
          " shell)/(ΔN on quiet shells per quiet shell); *g* = ΔN/ΔΣ; *births"
          " in ep. (L)* = share of corner births on episode shells, a corner"
          " birth being a wall that emerges 12–14 cells after a corner with no"
          " wall passing that corner on the last L shells (L = 8 is the"
          " analyzer's corner_births, shells k−7..k); *non-blink deaths* = raw"
          " deaths after 1-shell blinks are removed, by distance from the"
          " nearest corner (the matched zone starts 12 cells from it); *Net"
          " entries in ep.* = (entries − exits on episode shells)/(entries −"
          " exits on all shells), with walls matched only at |τ| ≤ k − 12; *all"
          " walls matched* = the same with every wall of a side matched and the"
          " same entry/exit windows; *net corner creation per episode* = net"
          " corner creation (ΔN_runs − interior births + interior deaths) on"
          " episode shells / ΔΣ; *net entries per episode* = (entries − exits"
          " on episode shells) / ΔΣ."
      ),
  ]
  return "\n".join(out)


def _fmt_opt(v: float | None, fmt: str) -> str:
  return "n/a" if v is None else format(v, fmt)


def format_table8(rows: list[Table8Row], title: str) -> str:
  """Formats Table 8 rows as a Markdown table, with the column definitions."""
  out = [
      f"## Table 8: {title}",
      "",
      (
          "| window (k_lo, k_hi] | shells | ep. starts | rate·√k | slip share"
          " | mean ep. length | Σ_end | Σ_end/√k_hi | N_end | ΔN | ΔΣ | g ="
          " ΔN/ΔΣ | ΔN_q/⟨N⟩ | births int. (ep/q) | deaths int. (ep/q) |"
          " deaths on slip shells | net corner creation (ep/q) | C(ep)/ΔΣ |"
          " Net entries in ep. |"
          " Births in ep. | Births in ep. (L = 8) | speed all | speed slip |"
          " speed quiet | chk |"
      ),
      "|" + "---|" * 26,
  ]
  for r in rows:
    speed = r.north_disp_sum / r.north_steps if r.north_steps else None
    speed_slip = (
        r.north_disp_sum_slip / r.north_steps_slip
        if r.north_steps_slip
        else None
    )
    q_steps = r.north_steps - r.north_steps_slip
    speed_q = (
        (r.north_disp_sum - r.north_disp_sum_slip) / q_steps
        if q_steps
        else None
    )
    out.append(
        f"| ({r.k_lo:,}, {r.k_hi:,}]{'*' if r.partial else ''} |"
        f" {r.shells:,} | {r.episode_starts} | {r.rate_sqrt_k:.3f} |"
        f" {100 * r.slip_share:.1f}% | {r.mean_episode_length:.1f} |"
        f" {r.sigma_end} | {r.sigma_end / math.sqrt(r.k_hi):.3f} |"
        f" {r.n_end} | {r.d_n} | {r.d_sigma} | {_fmt_opt(r.g, '.2f')} |"
        f" {(r.d_n_q / r.mean_n if r.mean_n else 0.0):.3f} |"
        f" {r.births_ep}/{r.births_q} | {r.deaths_ep}/{r.deaths_q} |"
        f" {r.deaths_on_slip_shells} | {r.corner_ep}/{r.corner_q} |"
        f" {_fmt_opt(r.corner_ep / r.d_sigma if r.d_sigma else None, '.2f')}"
        f" | {_fmt_opt(r.emit_ep_pct, '.1f')} |"
        f" {_fmt_opt(r.corner_births_l20_ep_pct, '.1f')} |"
        f" {_fmt_opt(r.corner_births_ep_pct, '.1f')} |"
        f" {_fmt_opt(speed, '.4f')} | {_fmt_opt(speed_slip, '.4f')} |"
        f" {_fmt_opt(speed_q, '.4f')} | {r.check} |"
    )
  out += [
      "",
      (
          "Columns: *rate·√k* = episode starts per shell × √k_m, where k_m ="
          " √(k_lo·k_hi) is the geometric mean of the window; *slip share* ="
          " fraction of Def-1 slip shells; *mean ep. length* over the episodes"
          " that start in the window; *Σ* = number of episodes with k_start ≤"
          " k; *ΔN_q/⟨N⟩* = change of N_runs on quiet (non-episode) shells over"
          " the mean N_runs of the window; *births/deaths int.* = interior (at"
          " least 30 cells from a corner) births/deaths after 1-shell blinks"
          " are removed, on episode (ep) and quiet (q) shells; *net corner"
          " creation* = ΔN_runs − births int. + deaths int., the part of the"
          " change of N_runs not due to interior births and deaths; *Net"
          " entries in ep.* = (entries − exits on episode shells)/(entries −"
          " exits on all shells), the share of the net entries (entries −"
          " exits) that happens on episode shells, with walls matched only at"
          " least 12 cells from the corners (n/a for windows shorter than a"
          " factor 1.25 or fewer than 10 walls); *Births in ep.* = the share of"
          " corner births on episode shells, a corner birth being a wall that"
          " emerges 12–14 cells after a corner through which no wall passed in"
          " shells k−19..k (20-shell look-back; needs --corners_csv, else n/a);"
          " *(L = 8)* = the same with the 8-shell look-back k−7..k of the walls"
          " CSV's corner_births; *speed* = mean matched North-side displacement"
          " per shell (signed; negative for backward-moving walls); *chk* ="
          " births − deaths + net corner creation − ΔN (0 by construction). *"
          " marks a window shorter than a factor 2.4. The passage and emergence"
          " windows (3 cells each) count window visits, so a slow wall can be"
          " counted on several shells."
      ),
  ]
  if any(r.open_episode for r in rows):
    out.append(
        "Note: the last episode is still open at max_k; its length (and the"
        " mean length of its window) is truncated."
    )
  return "\n".join(out)


@dataclasses.dataclass
class SlipComparison:
  """Def 1 (round-end gap > 8k) against Def 2 (separation >= 8k - 7 - d)."""

  max_k: int
  def1: int
  def2: int
  episodes: int
  def2_only_first_after: list[int]
  def2_only_second_after: list[int]
  def2_only_before: list[int]
  def2_only_other: list[int]
  def1_only: list[int]


def compare_slip_definitions(
    slips_csv: pathlib.Path, k_max: int | None = None
) -> SlipComparison:
  """Classifies the shells on which the two slip definitions disagree.

  Shells 10..k_max are compared. A Def-2-only shell is classified as the first
  or second shell after an episode, the shell just before an episode, or
  other.

  Args:
    slips_csv: --out_slips_csv of a run.
    k_max: Last shell to compare (default: the whole file).

  Returns:
    The classification.
  """
  cols = _read_csv_columns(slips_csv)
  ks = _int_column(cols, "k")
  d1 = dict(zip(ks, (v == 1 for v in _int_column(cols, "is_slip_def1"))))
  d2 = dict(zip(ks, (v == 1 for v in _int_column(cols, "is_slip_def2"))))
  top = max(ks) if k_max is None else min(k_max, max(ks))
  res = SlipComparison(top, 0, 0, 0, [], [], [], [], [])
  for k in range(10, top + 1):
    res.def1 += d1[k]
    res.def2 += d2[k]
    if d1[k] and not d1.get(k - 1, False):
      res.episodes += 1
    if d2[k] and not d1[k]:
      if d1.get(k - 1, False):
        res.def2_only_first_after.append(k)
      elif d1.get(k - 2, False):
        res.def2_only_second_after.append(k)
      elif d1.get(k + 1, False):
        res.def2_only_before.append(k)
      else:
        res.def2_only_other.append(k)
    elif d1[k] and not d2[k]:
      res.def1_only.append(k)
  return res


def format_slip_comparison(c: SlipComparison) -> str:
  """Formats a SlipComparison, listing up to 20 shells per class."""

  def show(ks: list[int]) -> str:
    if len(ks) <= 20:
      return ", ".join(str(k) for k in ks) or "none"
    return ", ".join(str(k) for k in ks[:20]) + ", ..."

  n2only = (
      len(c.def2_only_first_after)
      + len(c.def2_only_second_after)
      + len(c.def2_only_before)
      + len(c.def2_only_other)
  )
  return "\n".join([
      f"Slip definitions on shells 10..{c.max_k:,}:",
      (
          f"  Def 1 (round-end gap > 8k):           {c.def1:,} shells,"
          f" {c.episodes:,} episodes"
      ),
      f"  Def 2 (separation >= 8k - 7 - d):     {c.def2:,} shells",
      f"  Def 2 only: {n2only:,} shells, of which",
      (
          "    first shell after an episode:      "
          f" {len(c.def2_only_first_after):,}"
      ),
      (
          "    second shell after an episode:     "
          f" {len(c.def2_only_second_after):,} "
          f" ({show(c.def2_only_second_after)})"
      ),
      (
          "    shell just before an episode:      "
          f" {len(c.def2_only_before):,}  ({show(c.def2_only_before)})"
      ),
      (
          "    others:                            "
          f" {len(c.def2_only_other):,}  ({show(c.def2_only_other)})"
      ),
      f"  Def 1 only: {len(c.def1_only):,}  ({show(c.def1_only)})",
  ])


@dataclasses.dataclass
class QuarterTurnFactor:
  """Growth factor of the side-interior walls I(k) over one quarter turn."""

  k_lo: int
  k_hi: int
  lam: float
  factor: float  # geometric mean of I(floor(lam k)) / I(k) over the window
  block_factors: list[float]  # the same over consecutive log-k blocks
  block_se: float  # standard error of the factor from the blocks
  ols_factor: float  # lam ** (OLS slope of log I vs log k on [k_lo, lam k_hi])

  @property
  def dimension(self) -> float:
    return 1.0 + math.log(self.factor) / math.log(self.lam)


def quarter_turn_factor(
    walls: WallShells,
    k_lo: int = 16000,
    k_hi: int = 96000,
    lam: float = 2.5,
    blocks: int = 8,
) -> QuarterTurnFactor:
  """Estimates the quarter-turn growth factor of I(k) = interior_walls.

  Method: for every shell k in [k_lo, k_hi], the ratio I(floor(lam k)) / I(k)
  compares two shells one quarter turn of the log spiral apart (factor lam).
  The estimate is the geometric mean of these ratios. Consecutive ratios are
  strongly correlated, so the uncertainty is taken from `blocks` consecutive
  blocks of equal width in log k: the factor is computed in each block, and the
  standard error is the standard deviation of the block values divided by
  sqrt(blocks); the spread of the block values is reported as well. As a cross
  check, lam ** slope of a least-squares fit of log I against log k over
  [k_lo, lam k_hi] is also given.

  Args:
    walls: Per-shell records; must cover shells k_lo..floor(lam k_hi).
    k_lo: First shell of the window.
    k_hi: Last shell of the window.
    lam: Dilation factor of a quarter turn (5/2 for P6 and rows 1-5).
    blocks: Number of log-k blocks for the uncertainty.

  Returns:
    The estimate.

  Raises:
    ValueError: If the walls CSV does not reach floor(lam k_hi).
  """
  top = math.floor(lam * k_hi)
  if top > walls.max_k or k_lo < walls.k0:
    raise ValueError(
        f"need shells {k_lo}..{top}, the CSV has {walls.k0}..{walls.max_k}"
    )
  iw = walls.cols["interior_walls"]
  k0 = walls.k0
  logs = []
  for k in range(k_lo, k_hi + 1):
    a, b = iw[k - k0], iw[math.floor(lam * k) - k0]
    if a <= 0 or b <= 0:
      raise ValueError(f"I(k) = 0 at k = {k} or {math.floor(lam * k)}")
    logs.append((k, math.log(b / a)))
  factor = math.exp(sum(v for _, v in logs) / len(logs))
  edges = [k_lo * (k_hi / k_lo) ** (i / blocks) for i in range(blocks + 1)]
  block_factors = []
  for i in range(blocks):
    sel = [
        v
        for k, v in logs
        if edges[i] <= k < edges[i + 1] or (i == blocks - 1 and k == k_hi)
    ]
    block_factors.append(math.exp(sum(sel) / len(sel)))
  bl = [math.log(f) for f in block_factors]
  mean_bl = sum(bl) / blocks
  sd = math.sqrt(sum((x - mean_bl) ** 2 for x in bl) / (blocks - 1))
  block_se = factor * sd / math.sqrt(blocks)
  xs = [math.log(k) for k in range(k_lo, top + 1)]
  ys = [math.log(iw[k - k0]) for k in range(k_lo, top + 1)]
  mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
  slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum(
      (x - mx) ** 2 for x in xs
  )
  return QuarterTurnFactor(
      k_lo, k_hi, lam, factor, block_factors, block_se, lam**slope
  )


def format_quarter_turn(name: str, q: QuarterTurnFactor) -> str:
  d_se = q.block_se / q.factor / math.log(q.lam)
  return (
      f"{name}: I(floor({q.lam:g}k))/I(k) over {q.k_lo:,} <= k <= {q.k_hi:,}:"
      f" factor {q.factor:.3f} +/- {q.block_se:.3f} (block SE,"
      f" {len(q.block_factors)} log-k blocks; block range"
      f" {min(q.block_factors):.3f}..{max(q.block_factors):.3f}) => D = 1 +"
      f" log(f)/log({q.lam:g}) = {q.dimension:.3f} +/- {d_se:.3f}; OLS"
      f" cross-check {q.ols_factor:.3f}"
  )


def p5_median(
    shells_csv: pathlib.Path | None = None,
    k_lo: int = 24400,
    k_hi: int = 25600,
) -> tuple[float, int, int]:
  """Median and maximum of N_runs over every shell k_lo..k_hi of P5.

  Args:
    shells_csv: --out_shells_csv of a P5 run that samples every shell of the
      range; if None, the analyzer is run to k_hi with those shells sampled.
    k_lo: First shell.
    k_hi: Last shell.

  Returns:
    (median, maximum, number of shells).

  Raises:
    FileNotFoundError: If the analyzer is needed and cannot be located.
    ValueError: If the CSV lacks some shell of the range.
  """
  if shells_csv is None:
    bin_path = _find_or_build_cpp_binary(
        "fractal_analyzer", "fractal_band_analyzer"
    )
    if bin_path is None:
      raise FileNotFoundError("fractal_band_analyzer not found")
    with tempfile.TemporaryDirectory() as tmp:
      out = pathlib.Path(tmp) / "p5_shells.csv"
      subprocess.run(
          [
              str(bin_path),
              f"--offsets={P5_OFFSETS}",
              f"--max_k={k_hi}",
              "--sample_shells="
              + ",".join(str(k) for k in range(k_lo, k_hi + 1)),
              f"--out_shells_csv={out}",
          ],
          check=True,
          capture_output=True,
      )
      return p5_median(out, k_lo, k_hi)
  cols = _read_csv_columns(shells_csv)
  runs = dict(zip(_int_column(cols, "k"), _int_column(cols, "total_runs")))
  vals = []
  for k in range(k_lo, k_hi + 1):
    if k not in runs:
      raise ValueError(f"{shells_csv} does not sample shell {k}")
    vals.append(runs[k])
  return statistics.median(vals), max(vals), len(vals)


# P5 of Table 1 in (Δright, Δfwd) order.
P5_OFFSETS = "4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3"


# ------------------------------------------------------------------------------
# SVG line plots (Figures 8, 12, 13)
# ------------------------------------------------------------------------------

_PLOT_COLORS = (
    "#000000",
    "#e61e1e",
    "#1f4e9c",
    "#2e8b57",
    "#e08e0b",
    "#7b3fa0",
    "#4a4a4a",
    "#17becf",
)


# Marker shapes of the series of Figures 8, 12 and 13 (one per series, so that
# the series stay distinct in grayscale).
_PLOT_MARKERS = ("circle", "square", "triangle", "diamond", "cross", "down")


def _marker_svg(shape: str, x: float, y: float, color: str) -> str:
  """An SVG marker of the given shape centred at (x, y)."""
  if shape == "square":
    return (
        f'<rect x="{x - 3:.1f}" y="{y - 3:.1f}" width="6" height="6"'
        f' fill="{color}"/>'
    )
  if shape in ("triangle", "down"):
    d = -1 if shape == "triangle" else 1
    pts = (
        f"{x:.1f},{y + 4 * d:.1f} {x - 3.6:.1f},{y - 2.5 * d:.1f}"
        f" {x + 3.6:.1f},{y - 2.5 * d:.1f}"
    )
    return f'<polygon points="{pts}" fill="{color}"/>'
  if shape == "diamond":
    pts = (
        f"{x:.1f},{y - 4:.1f} {x + 4:.1f},{y:.1f} {x:.1f},{y + 4:.1f}"
        f" {x - 4:.1f},{y:.1f}"
    )
    return f'<polygon points="{pts}" fill="{color}"/>'
  if shape == "cross":
    return (
        f'<path d="M{x - 3.5:.1f},{y - 3.5:.1f} L{x + 3.5:.1f},{y + 3.5:.1f}'
        f' M{x - 3.5:.1f},{y + 3.5:.1f} L{x + 3.5:.1f},{y - 3.5:.1f}"'
        f' stroke="{color}" stroke-width="2"/>'
    )
  return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{color}"/>'


def _svg_sub(text: str) -> str:
  """`text` as a subscript inside an SVG <text> element."""
  return f'<tspan baseline-shift="sub" font-size="70%">{text}</tspan>'


# N_runs set with a subscript in SVG text.
_N_RUNS_SVG = "N" + _svg_sub("runs")


def _svg_label(label: str) -> str:
  """A legend label with the knight names Kout, Kfwd, Kin, Kbwd subscripted."""
  return re.sub(
      r"\bK(out|fwd|in|bwd)\b", lambda m: "K" + _svg_sub(m.group(1)), label
  )


# Font sizes of the plot panels (Figures 8, 12 and 13): tick labels, axis
# labels, legend entries and the raised exponents of 10^e tick labels. At the
# paper's text width these give about 6.5-7.5 pt for ticks and axis labels.
_PLOT_TICK_FS = 19
_PLOT_LABEL_FS = 20
_PLOT_LEGEND_FS = 18
_PLOT_EXP_FS = 13
# Vertical distance between legend entries.
_PLOT_LEGEND_STEP = 26

# Dash patterns of the guide lines (SVG stroke-dasharray).
DASHED = "6,4"
DOTTED = "1.5,3"
DASH_DOTTED = "8,3,1.5,3"


@dataclasses.dataclass
class _Series:
  label: str
  points: list[tuple[float, float]]
  color: str
  dashed: bool = False
  markers: bool = True
  marker: str = "circle"
  dasharray: str = DASHED  # used when dashed
  marker_every: int = 1  # draw a marker on every n-th plotted point


class _SvgPanel:
  """One rectangular plot panel with linear or logarithmic axes."""

  def __init__(
      self,
      x0: float,
      y0: float,
      width: float,
      height: float,
      xlim: tuple[float, float],
      ylim: tuple[float, float],
      xlog: bool,
      ylog: bool,
  ):
    self.x0, self.y0, self.w, self.h = x0, y0, width, height
    self.xlim, self.ylim, self.xlog, self.ylog = xlim, ylim, xlog, ylog

  def _t(self, v: float, lim: tuple[float, float], log: bool) -> float:
    if log:
      return (math.log10(v) - math.log10(lim[0])) / (
          math.log10(lim[1]) - math.log10(lim[0])
      )
    return (v - lim[0]) / (lim[1] - lim[0])

  def px(self, x: float) -> float:
    return self.x0 + self._t(x, self.xlim, self.xlog) * self.w

  def py(self, y: float) -> float:
    return self.y0 + self.h - self._t(y, self.ylim, self.ylog) * self.h

  def inside(self, x: float, y: float) -> bool:
    if (self.xlog and x <= 0) or (self.ylog and y <= 0):
      return False
    tx = self._t(x, self.xlim, self.xlog)
    ty = self._t(y, self.ylim, self.ylog)
    return -1e-9 <= tx <= 1 + 1e-9 and -1e-9 <= ty <= 1 + 1e-9

  def render(
      self,
      series: list[_Series],
      xticks: list[float],
      yticks: list[float],
      xlabel: str,
      ylabel: str,
      legend_xy: tuple[float, float] | None = None,
      hlines: list[tuple[float, str]] | None = None,
  ) -> list[str]:
    """Returns the SVG elements of the panel."""
    font = 'font-family="DejaVu Sans, Arial, sans-serif"'
    s = [
        f'<rect x="{self.x0}" y="{self.y0}" width="{self.w}"'
        f' height="{self.h}" fill="none" stroke="black" stroke-width="1.2"/>'
    ]

    def fmt(v: float, ticks: list[float]) -> str:
      # On an axis that reaches 10^4, every power of ten is set as 10 with a
      # raised exponent (10², 10³, 10⁴, ...); other axes keep plain numbers.
      if max(ticks) >= 10000 and math.log10(v) == int(math.log10(v)):
        e = int(math.log10(v))
        sign = "−" if e < 0 else ""
        return (
            f'10<tspan dy="-8" font-size="{_PLOT_EXP_FS}">'
            f"{sign}{abs(e)}</tspan>"
        )
      return f"{v:g}"

    # The y label sits left of the widest y tick label (estimated at 0.56 em
    # per character).
    ytick_chars = max(
        (len(re.sub(r"<[^>]+>", "", fmt(v, yticks))) for v in yticks),
        default=1,
    )
    ylabel_x = self.x0 - 6 - 0.56 * _PLOT_TICK_FS * ytick_chars - 10

    for v in xticks:
      x = self.px(v)
      s.append(
          f'<line x1="{x:.1f}" y1="{self.y0 + self.h}" x2="{x:.1f}"'
          f' y2="{self.y0 + self.h - 6}" stroke="black"/>'
      )
      s.append(
          f'<text x="{x:.1f}" y="{self.y0 + self.h + 26}"'
          f' font-size="{_PLOT_TICK_FS}" text-anchor="middle"'
          f" {font}>{fmt(v, xticks)}</text>"
      )
    for v in yticks:
      y = self.py(v)
      s.append(
          f'<line x1="{self.x0}" y1="{y:.1f}" x2="{self.x0 + 6}"'
          f' y2="{y:.1f}" stroke="black"/>'
      )
      s.append(
          f'<text x="{self.x0 - 6}" y="{y + 7:.1f}"'
          f' font-size="{_PLOT_TICK_FS}" text-anchor="end"'
          f" {font}>{fmt(v, yticks)}</text>"
      )
    for yv, color in hlines or []:
      y = self.py(yv)
      s.append(
          f'<line x1="{self.x0}" y1="{y:.1f}" x2="{self.x0 + self.w}"'
          f' y2="{y:.1f}" stroke="{color}" stroke-dasharray="6,4"/>'
      )
    for ser in series:
      pts = [
          (self.px(x), self.py(y)) for x, y in ser.points if self.inside(x, y)
      ]
      if len(pts) >= 2:
        path = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        dash = f' stroke-dasharray="{ser.dasharray}"' if ser.dashed else ""
        s.append(
            f'<polyline points="{path}" fill="none" stroke="{ser.color}"'
            f' stroke-width="1.8"{dash}/>'
        )
      if ser.markers:
        for j, (x, y) in enumerate(pts):
          if j % ser.marker_every == 0:
            s.append(_marker_svg(ser.marker, x, y, ser.color))
    s.append(
        f'<text x="{self.x0 + self.w / 2:.1f}" y="{self.y0 + self.h + 54}"'
        f' font-size="{_PLOT_LABEL_FS}" text-anchor="middle"'
        f" {font}>{xlabel}</text>"
    )
    cy = self.y0 + self.h / 2
    s.append(
        f'<text x="{ylabel_x:.1f}" y="{cy:.1f}" font-size="{_PLOT_LABEL_FS}"'
        f' text-anchor="middle" transform="rotate(-90 {ylabel_x:.1f}'
        f' {cy:.1f})" {font}>{ylabel}</text>'
    )
    if legend_xy is not None:
      lx, ly = legend_xy
      for i, ser in enumerate(series):
        yy = ly + _PLOT_LEGEND_STEP * i
        dash = f' stroke-dasharray="{ser.dasharray}"' if ser.dashed else ""
        s.append(
            f'<line x1="{lx}" y1="{yy}" x2="{lx + 26}" y2="{yy}"'
            f' stroke="{ser.color}" stroke-width="2"{dash}/>'
        )
        if ser.markers:
          s.append(_marker_svg(ser.marker, lx + 13, yy, ser.color))
        s.append(
            f'<text x="{lx + 32}" y="{yy + 6}" font-size="{_PLOT_LEGEND_FS}"'
            f" {font}>{ser.label}</text>"
        )
    return s


def _canvas_width(
    plot_right: float, legends: list[tuple[float, list[_Series]]]
) -> int:
  """Width of a plot canvas that just holds the plots and the legends.

  A legend entry at x = lx has a 26-unit line sample, a 6-unit gap and its
  label at font size _PLOT_LEGEND_FS; label widths are estimated at 0.52 em
  per character (DejaVu Sans / Arial average), and 20 units of margin are
  added.

  Args:
    plot_right: Right edge of the rightmost plot frame.
    legends: (lx, series) of every legend on the canvas.

  Returns:
    The canvas width.
  """
  right = plot_right
  for lx, series in legends:
    if series:
      longest = max(len(re.sub(r"<[^>]+>", "", ser.label)) for ser in series)
      right = max(right, lx + 32 + 0.52 * _PLOT_LEGEND_FS * longest)
  return int(math.ceil(right + 20))


def _svg_document(width: int, height: int, body: list[str]) -> str:
  return (
      "\n".join(
          [
              (
                  f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}"'
                  f' height="{height}" viewBox="0 0 {width} {height}">'
              ),
              (
                  f'<rect x="0" y="0" width="{width}" height="{height}"'
                  ' fill="white"/>'
              ),
          ]
          + body
          + ["</svg>"]
      )
      + "\n"
  )


def _decade_ticks(lo: float, hi: float) -> list[float]:
  ticks = []
  e = math.floor(math.log10(lo))
  while 10**e <= hi * 1.0001:
    if 10**e >= lo * 0.9999:
      ticks.append(float(10**e))
    e += 1
  return ticks


def _parse_inputs(spec: str) -> list[tuple[str, pathlib.Path]]:
  """Parses 'label=prefix,label=prefix'.

  In a label, '_' is shown as a space and ';' as ', ' (';_' too), e.g.
  'P6;_seed_(0;1)' -> 'P6, seed (0, 1)'. Labels cannot contain commas or
  spaces, so that the catalog commands split on whitespace.

  Args:
    spec: The --inputs value.

  Returns:
    (label, prefix) pairs.

  Raises:
    ValueError: On a malformed entry.
  """
  out = []
  for item in spec.split(","):
    label, eq, prefix = item.partition("=")
    if not eq or not label or not prefix:
      raise ValueError(f"bad --inputs entry '{item}' (expected label=prefix)")
    out.append((
        label.replace(";_", ", ").replace(";", ", ").replace("_", " "),
        pathlib.Path(prefix),
    ))
  return out


def _complete_annuli(prefix: pathlib.Path) -> list[tuple[int, float]]:
  """(r_min, w(r) in %) of the complete dyadic annuli of PREFIX_annuli.csv."""
  cols = _read_csv_columns(pathlib.Path(str(prefix) + "_annuli.csv"))
  out = []
  for r, c, w in zip(cols["r_min"], cols["complete"], cols["wall_2d_pct"]):
    if c == "1" and float(w) > 0:
      out.append((int(r), float(w)))
  return out


def generate_figure8_svg(
    out_path: pathlib.Path,
    inputs: list[tuple[str, pathlib.Path]],
    guide_anchor_pct: float = 5.0,
    flat_guide_pct: float = 25.0,
    r_min: int = 100,
) -> str:
  """Figure 8: w(r) of the complete annuli [r, 2r) in %, log-log.

  Each annulus with r >= r_min is plotted at its geometric midpoint
  sqrt(2) r (r_min = 100 as in the paper, whose D fits start there). Three
  gray guide lines show the slopes of w(r) ~ r^(D - 2): dashed for D = 2
  (slope 0, at flat_guide_pct), dotted for D = 1.3 (slope -0.7) and
  dash-dotted for D = 1 (slope -1), the last two through (smallest plotted r,
  guide_anchor_pct).

  Args:
    out_path: SVG file to write.
    inputs: (label, prefix) with PREFIX_annuli.csv, in legend order.
    guide_anchor_pct: Value of the D = 1.3 and D = 1 guides at the smallest r.
    flat_guide_pct: Value of the D = 2 guide.
    r_min: Smallest annulus plotted.

  Returns:
    The plotted points as text.
  """
  series = []
  all_pts = []
  text = []
  for i, (label, prefix) in enumerate(inputs):
    pts = [
        (math.sqrt(2) * r, w) for r, w in _complete_annuli(prefix) if r >= r_min
    ]
    all_pts += pts
    series.append(
        _Series(
            _svg_label(label),
            pts,
            _PLOT_COLORS[i % len(_PLOT_COLORS)],
            marker=_PLOT_MARKERS[i % len(_PLOT_MARKERS)],
        )
    )
    text.append(f"{label}: " + " ".join(f"{x:.0f}:{y:.4g}%" for x, y in pts))
  xs = [p[0] for p in all_pts]
  ys = [p[1] for p in all_pts]
  xlim = (
      10 ** math.floor(math.log10(min(xs))),
      10 ** math.ceil(math.log10(max(xs) * 1.5)),
  )
  ylim = (10 ** math.floor(math.log10(min(ys))), 100.0)
  x0 = min(xs)
  guides = []
  for label, slope, anchor, dasharray in (
      ("slope 0 (D = 2)", 0.0, flat_guide_pct, DASHED),
      ("slope −0.7 (D = 1.3)", -0.7, guide_anchor_pct, DOTTED),
      ("slope −1 (D = 1)", -1.0, guide_anchor_pct, DASH_DOTTED),
  ):
    pts = []
    for e in range(0, 41):
      x = xlim[0] * (xlim[1] / xlim[0]) ** (e / 40)
      if x >= x0 / 1.0001 or slope == 0.0:
        y = anchor * (x / x0) ** slope
        if ylim[0] <= y <= ylim[1]:
          pts.append((x, y))
    guides.append(
        _Series(
            label,
            pts,
            "#555555",
            dashed=True,
            markers=False,
            dasharray=dasharray,
        )
    )
  panel = _SvgPanel(110, 30, 700, 470, xlim, ylim, True, True)
  body = panel.render(
      series + guides,
      _decade_ticks(*xlim),
      _decade_ticks(*ylim),
      "annulus [r, 2r), plotted at its geometric midpoint √2·r (shells)",
      "wall-cell fraction w(r) in [r, 2r) (%)",
      legend_xy=(830, 50),
  )
  width = _canvas_width(810, [(830, series + guides)])
  out_path.write_text(_svg_document(width, 580, body), encoding="utf-8")
  return "\n".join(text)


def figure12_points(
    prefix: pathlib.Path,
) -> tuple[list[tuple[float, float]], list[tuple[float, float]]]:
  """Local exponents of Figure 12 for one piece.

  Args:
    prefix: Reads PREFIX_annuli.csv and PREFIX_shells.csv.

  Returns:
    (local dimensions 2 + log2(w(r)/w(r/2)) at the dyadic r, and 1 + alpha at
    r = 100 * sqrt(2)^j, alpha = OLS slope of log N_runs vs log k over the
    sampled shells in [r/2, 2r]).
  """
  ann = _complete_annuli(prefix)
  local_d = [
      (float(r), 2 + math.log2(w / wp)) for (_, wp), (r, w) in zip(ann, ann[1:])
  ]
  cols = _read_csv_columns(pathlib.Path(str(prefix) + "_shells.csv"))
  sh = [
      (k, n)
      for k, n in zip(_int_column(cols, "k"), _int_column(cols, "total_runs"))
      if n > 0
  ]
  kmax = max(k for k, _ in sh)
  alpha = []
  r = 100.0
  while 2 * r <= kmax * 1.0001:
    p = [(math.log(k), math.log(n)) for k, n in sh if r / 2 <= k <= 2 * r]
    if len(p) >= 2:
      mx = sum(x for x, _ in p) / len(p)
      my = sum(y for _, y in p) / len(p)
      sxx = sum((x - mx) ** 2 for x, _ in p)
      if sxx > 0:
        slope = sum((x - mx) * (y - my) for x, y in p) / sxx
        alpha.append((r, 1 + slope))
    r *= math.sqrt(2)
  return local_d, alpha


def generate_figure12_svg(
    out_path: pathlib.Path, inputs: list[tuple[str, pathlib.Path]]
) -> str:
  """Figure 12 (two panels); returns the plotted points as text."""
  top, bottom, text = [], [], []
  for i, (label, prefix) in enumerate(inputs):
    color = _PLOT_COLORS[i % len(_PLOT_COLORS)]
    marker = _PLOT_MARKERS[i % len(_PLOT_MARKERS)]
    local_d, alpha = figure12_points(prefix)
    top.append(_Series(_svg_label(label), local_d, color, marker=marker))
    bottom.append(_Series(_svg_label(label), alpha, color, marker=marker))
    text.append(
        f"{label}: local D " + " ".join(f"{int(r)}:{v:.3f}" for r, v in local_d)
    )
    text.append(
        f"{label}: 1+alpha "
        + " ".join(f"{int(round(r))}:{v:.3f}" for r, v in alpha)
    )
  xs = []
  for ser in top + bottom:
    xs += [p[0] for p in ser.points]
  xlim = (min(xs) / 1.3, max(xs) * 1.3)
  yt = [0.6, 1.0, 1.4, 1.8, 2.2]
  p1 = _SvgPanel(110, 30, 700, 300, xlim, (0.6, 2.4), True, False)
  p2 = _SvgPanel(110, 420, 700, 300, xlim, (0.6, 2.4), True, False)
  body = p1.render(
      top,
      _decade_ticks(*xlim),
      yt,
      "",
      f"2 + log{_svg_sub('2')}(w(r)/w(r/2))",
      legend_xy=(830, 50),
      hlines=[(1.0, "#888888")],
  )
  body += p2.render(
      bottom,
      _decade_ticks(*xlim),
      yt,
      "r",
      "1 + α",
      hlines=[(1.0, "#888888")],
  )
  width = _canvas_width(810, [(830, top)])
  out_path.write_text(_svg_document(width, 790, body), encoding="utf-8")
  return "\n".join(text)


def generate_figure13_svg(
    out_path: pathlib.Path,
    inputs: list[tuple[str, pathlib.Path]],
    sigma_label: str | None = None,
    bottom_only: set[str] | None = None,
) -> str:
  """Figure 13; returns the plotted window rates as text.

  Top: N_runs(k) of every input except those in `bottom_only` (default: the
  labels containing "seed", i.e. P6 under the seed (0, 1)), and Sigma(k) of the
  input `sigma_label` (default: the first) with 0.9 sqrt(k). Bottom: episode
  starts
  per shell times sqrt(k_m), k_m = sqrt(k_lo k_hi), in the factor-2.5 windows
  from k = 1000 on, for every input, plotted at k_m.

  Args:
    out_path: SVG file to write.
    inputs: (label, prefix) with PREFIX_walls.csv and PREFIX_episodes.csv.
    sigma_label: Input whose Sigma(k) is drawn.
    bottom_only: Inputs drawn only in the bottom panel.

  Returns:
    The window rates of every input, as text.
  """
  sigma_label = sigma_label or inputs[0][0]
  if bottom_only is None:
    bottom_only = {label for label, _ in inputs if "seed" in label}
  top, bottom, text = [], [], []
  kmax_all = 1
  for i, (label, prefix) in enumerate(inputs):
    color = _PLOT_COLORS[i % len(_PLOT_COLORS)]
    walls = _read_csv_columns(pathlib.Path(str(prefix) + "_walls.csv"))
    ks = _int_column(walls, "k")
    runs = _int_column(walls, "total_runs")
    slip = _int_column(walls, "is_slip")
    kmax = ks[-1]
    kmax_all = max(kmax_all, kmax)
    sample = sorted({int(round(10 ** (e / 40))) for e in range(40, 241)})
    pos = {k: j for j, k in enumerate(ks)}
    if label not in bottom_only:
      # The same marker shape as in the bottom panel, on every 20th of the
      # 201 sampled shells (one per half decade).
      top.append(
          _Series(
              f"{_N_RUNS_SVG}(k), {_svg_label(label)}",
              [(k, runs[pos[k]]) for k in sample if k in pos],
              color,
              marker=_PLOT_MARKERS[i % len(_PLOT_MARKERS)],
              marker_every=20,
          )
      )
    eps = read_episodes_csv(pathlib.Path(str(prefix) + "_episodes.csv"))
    starts = sorted(s for s, _ in eps)
    if label == sigma_label:
      top.append(
          _Series(
              f"Σ(k), {_svg_label(label)}",
              [
                  (k, bisect.bisect_right(starts, k))
                  for k in sample
                  if k in pos and bisect.bisect_right(starts, k) > 0
              ],
              color,
              dashed=True,
              markers=False,
          )
      )
      top.append(
          _Series(
              "0.9√k",
              [(k, 0.9 * math.sqrt(k)) for k in sample if k <= kmax],
              "#888888",
              dashed=True,
              markers=False,
          )
      )
    edges = [e for e in wall_budget_window_edges(kmax) if e >= 1000]
    pts = []
    for lo, hi in zip(edges[:-1], edges[1:]):
      n_sh = sum(1 for k in range(lo + 1, hi + 1) if k in pos)
      n_st = sum(1 for s in starts if lo < s <= hi)
      if n_sh:
        pts.append((math.sqrt(lo * hi), n_st / n_sh * (lo * hi) ** 0.25))
    bottom.append(
        _Series(
            _svg_label(label),
            pts,
            color,
            marker=_PLOT_MARKERS[i % len(_PLOT_MARKERS)],
        )
    )
    text.append(
        f"{label}: slip share {sum(slip) / len(slip):.3f}, rate·√k per window "
        + " ".join(f"{int(x)}:{y:.3f}" for x, y in pts)
    )
  p1 = _SvgPanel(110, 30, 700, 330, (100, kmax_all), (1, 2000), True, True)
  p2 = _SvgPanel(110, 450, 700, 260, (1000, kmax_all), (0.0, 0.8), True, False)
  body = p1.render(
      top,
      _decade_ticks(100, kmax_all),
      _decade_ticks(1, 2000),
      "",
      f"{_N_RUNS_SVG}(k), Σ(k)",
      legend_xy=(830, 50),
  )
  body += p2.render(
      bottom,
      _decade_ticks(1000, kmax_all),
      [0.0, 0.2, 0.4, 0.6, 0.8],
      "k (window geometric mean)",
      "episodes per shell × √k",
      legend_xy=(830, 470),
      hlines=[(0.45, "#888888")],
  )
  width = _canvas_width(810, [(830, top), (830, bottom)])
  out_path.write_text(_svg_document(width, 780, body), encoding="utf-8")
  return "\n".join(text)


# ------------------------------------------------------------------------------
# Composite raster figures (Figures 2, 5, 6, 7, 9, 11): PPM -> PNG and an SVG
# that places the panels with their labels. Standard library only.
# ------------------------------------------------------------------------------


def read_ppm(path: pathlib.Path) -> tuple[int, int, bytes]:
  """Reads a binary P6 PPM; returns (width, height, RGB bytes)."""
  data = path.read_bytes()
  fields = []
  pos = 0
  while len(fields) < 4:
    while data[pos : pos + 1].isspace():
      pos += 1
    if data[pos : pos + 1] == b"#":
      while data[pos : pos + 1] not in (b"\n", b""):
        pos += 1
      continue
    start = pos
    while not data[pos : pos + 1].isspace():
      pos += 1
    fields.append(data[start:pos])
  if fields[0] != b"P6" or int(fields[3]) != 255:
    raise ValueError(f"{path}: not an 8-bit binary PPM")
  w, h = int(fields[1]), int(fields[2])
  return w, h, data[pos + 1 : pos + 1 + 3 * w * h]


def crop_and_scale_rgb(
    w: int,
    h: int,
    rgb: bytes,
    crop: tuple[int, int, int, int] | None,
    max_side: int,
) -> tuple[int, int, bytes]:
  """Crops (x, y, width, height) and subsamples to at most max_side pixels."""
  cx, cy, cw, ch = crop if crop is not None else (0, 0, w, h)
  step = max(1, math.ceil(max(cw, ch) / max_side))
  out = bytearray()
  ow = len(range(0, cw, step))
  oh = 0
  for y in range(cy, cy + ch, step):
    row = rgb[3 * (y * w + cx) : 3 * (y * w + cx + cw)]
    if step == 1:
      out += row
    else:
      for x in range(0, cw, step):
        out += row[3 * x : 3 * x + 3]
    oh += 1
  return ow, oh, bytes(out)


def encode_png(w: int, h: int, rgb: bytes) -> bytes:
  """Encodes RGB pixels as a PNG (no filtering, zlib level 9)."""

  def chunk(tag: bytes, payload: bytes) -> bytes:
    return (
        struct.pack(">I", len(payload))
        + tag
        + payload
        + struct.pack(">I", zlib.crc32(tag + payload) & 0xFFFFFFFF)
    )

  raw = b"".join(b"\x00" + rgb[3 * w * y : 3 * w * (y + 1)] for y in range(h))
  return (
      b"\x89PNG\r\n\x1a\n"
      + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0))
      + chunk(b"IDAT", zlib.compress(raw, 9))
      + chunk(b"IEND", b"")
  )


def _round_half_away(v: float) -> int:
  """Nearest integer with ties away from zero, like C++ std::llround."""
  return int(math.copysign(math.floor(abs(v) + 0.5), v))


def preimage_quarter_turn_rgb(
    w: int, h: int, rgb: bytes, lam: float, out_side: int
) -> tuple[int, int, bytes]:
  """Figure 6(b): the board seen through z -> lam * i * z.

  Output pixel (x, y) (board coordinates, centered) takes the color of the
  board cell nearest to the preimage (y / lam, -x / lam): the central window
  of radius R / lam, turned by a quarter turn and magnified by lam. The output
  is subsampled to out_side pixels.

  Args:
    w: Board width (odd, centered on the origin).
    h: Board height.
    rgb: Board pixels (row 0 = top).
    lam: Dilation factor.
    out_side: Output side in pixels.

  Returns:
    (width, height, RGB bytes) of the output.
  """
  r = (w - 1) // 2
  step = max(1, math.ceil(w / out_side))
  out = bytearray()
  n = 0
  for row in range(0, h, step):
    y = r - row
    n += 1
    for col in range(0, w, step):
      x = col - r
      px = _round_half_away(y / lam)
      py = _round_half_away(-x / lam)
      src = 3 * ((r - py) * w + (px + r))
      out += rgb[src : src + 3]
  return len(range(0, w, step)), n, bytes(out)


def block_average_rgb(
    w: int,
    h: int,
    rgb: bytes,
    step: int,
    palette: str,
    preimage_lambda: float | None = None,
) -> tuple[int, int, bytes]:
  """Averages a board over step x step blocks of cells (or of image points).

  Each output pixel mixes the colors of `palette` in the proportions of the
  Black, Red and gray cells of its block, so thin walls stay visible as
  intermediate shades instead of being dropped or kept at random, as with
  subsampling. With preimage_lambda (Figure 6(b)), the block is a block of
  image points z, each taking the color of the board cell nearest to its
  preimage z / (lambda i), as in preimage_quarter_turn_rgb.

  The work is done row by row with byte translations and big-integer
  additions (every byte of an indicator row is 0 or 1, so the digit-wise sums
  of up to 255 rows never carry), which keeps a 20,001 x 20,001 board within
  a few minutes of pure Python.

  Args:
    w: Board width (odd and centered on the origin if preimage_lambda is set).
    h: Board height.
    rgb: Board pixels (row 0 = top) in the analyzer's default palette.
    step: Block side, 1 to 255.
    palette: Output palette ("analyzer", "paper" or "cvd").
    preimage_lambda: Dilation factor of Figure 6(b), or None.

  Returns:
    (width, height, RGB bytes) of the averaged image.

  Raises:
    ValueError: If a pixel is not one of the three board colors.
  """
  if not 1 <= step <= 255:
    raise ValueError("step must be in 1..255")
  target = _palette_rgb(palette)
  is_red = bytearray(256)
  is_gray = bytearray(256)
  is_board = bytearray(256)
  for v, name in _CLASS_OF_RED_CHANNEL.items():
    is_board[v] = 1
    is_red[v] = 1 if name == "red" else 0
    is_gray[v] = 1 if name == "gray" else 0

  def indicator_rows(y: int) -> tuple[int, int]:
    reds = rgb[3 * w * y : 3 * w * (y + 1)][0::3]
    if reds.translate(is_board).count(0):
      raise ValueError(f"row {y}: pixel that is not a board color")
    return (
        int.from_bytes(reds.translate(is_red), "big"),
        int.from_bytes(reds.translate(is_gray), "big"),
    )

  if preimage_lambda is None:
    # Output row i <- board rows of block i; output column j <- columns.
    n_out_rows = (h + step - 1) // step
    out_w = (w + step - 1) // step
    row_src = [
        list(range(i * step, min(h, (i + 1) * step))) for i in range(n_out_rows)
    ]
    col_index = list(range(w))  # board column of each image column
    src_w = w
  else:
    # Image point (X, Y) <- board cell (round(Y / lam), round(-X / lam)),
    # rounded half away from zero as in the C++ analyzer:
    # image columns (X) select board rows, image rows (Y) board columns.
    if w != h or w % 2 == 0:
      raise ValueError("Figure 6(b) needs an odd square board")
    r = (w - 1) // 2
    lam = preimage_lambda
    n_out_rows = (w + step - 1) // step  # output columns, processed as rows
    out_w = n_out_rows
    # Output column j covers X = -r + step * j ..; board row of X is
    # r - round(-X / lam).
    row_src = [
        [
            r - _round_half_away(-(-r + x) / lam)
            for x in range(j * step, min(w, (j + 1) * step))
        ]
        for j in range(n_out_rows)
    ]
    # Image row t (Y = r - t) reads board column r + round(Y / lam).
    col_index = [r + _round_half_away((r - t) / lam) for t in range(w)]
    src_w = w
  getter_cache: dict[int, tuple[int, int]] = {}
  blocks: list[list[tuple[int, int, int]]] = []
  for rows in row_src:
    sum_red = 0
    sum_gray = 0
    for y in rows:
      if y not in getter_cache:
        if len(getter_cache) > 4 * step + 8:
          getter_cache.clear()
        getter_cache[y] = indicator_rows(y)
      ir, ig = getter_cache[y]
      sum_red += ir
      sum_gray += ig
    vr = sum_red.to_bytes(src_w, "big")
    vg = sum_gray.to_bytes(src_w, "big")
    if preimage_lambda is not None:
      vr = bytes(map(vr.__getitem__, col_index))
      vg = bytes(map(vg.__getitem__, col_index))
    line = []
    for j0 in range(0, len(vr), step):
      j1 = min(len(vr), j0 + step)
      line.append((len(rows) * (j1 - j0), sum(vr[j0:j1]), sum(vg[j0:j1])))
    blocks.append(line)
  if preimage_lambda is not None:
    blocks = [list(col) for col in zip(*blocks)]  # back to row-major
  b, rd, g = target["black"], target["red"], target["gray"]
  out = bytearray()
  for line in blocks:
    for n, nr, ng in line:
      nb = n - nr - ng
      out += bytes(
          (nb * b[c] + nr * rd[c] + ng * g[c] + n // 2) // n for c in range(3)
      )
  return out_w, len(blocks), bytes(out)


@dataclasses.dataclass
class _Panel:
  label: str
  ppm: str  # file name in the PPM directory
  caption: str
  crop_central: int | None = None  # keep the central N x N cells
  preimage_lambda: float | None = None  # Figure 6(b)
  block_average: int | None = None  # average over N x N blocks (Figure 6)


def spiral_sense(s: fractions.Fraction) -> str:
  """Returns the spiral sense of Theorem 4.1: "ccw" for s > 0, "cw" for s < 0.

  Args:
    s: The front speed s(P), not zero.

  Raises:
    ValueError: If s is zero (no spiral).
  """
  if s == 0:
    raise ValueError("s = 0 has no spiral sense")
  return "ccw" if s > 0 else "cw"


def _format_signed_fraction(x: fractions.Fraction) -> str:
  """Formats x as "4", "−3" or "4/3" (Unicode minus sign)."""
  sign = "−" if x < 0 else ""
  a = abs(x)
  if a.denominator == 1:
    return f"{sign}{a.numerator}"
  return f"{sign}{a.numerator}/{a.denominator}"


def _fig7_caption(
    piece: str, s: fractions.Fraction, lam0: str, measured: str
) -> str:
  """Caption of a Figure 7 panel; the sense is derived from the sign of s."""
  return (
      f"{piece}: s = {_format_signed_fraction(s)}, λ₀ = {lam0}"
      f" ({spiral_sense(s)}); measured λ = {measured}"
  )


# Panels of the composite figures; the PPMs come from the catalog commands
# (written to /tmp by default; pass --ppm_dir if they are elsewhere).
COMPOSITE_FIGURES: dict[str, list[_Panel]] = {
    "2": [
        _Panel("(a)", "fig2a_kout.ppm", "Outward Knight, 501 × 501"),
        _Panel("(b)", "fig2b_kfwd.ppm", "Forward Knight, 501 × 501"),
        _Panel("(c)", "fig2c_p6.ppm", "P6, 3001 × 3001"),
    ],
    "5": [
        _Panel("(a)", "fig5a_knight.ppm", "Knight K, 501 × 501"),
        _Panel("(b)", "fig5b_kin.ppm", "Inward Knight, 121 × 121"),
        _Panel("(c)", "fig5c_kbwd.ppm", "Backward Knight, 501 × 501"),
        _Panel(
            "(d)",
            "fig5d_kout_down.ppm",
            "Outward Knight, seed (0, −1), 501 × 501",
        ),
    ],
    "6": [
        _Panel(
            "(a)",
            "fig6a_p6_20001.ppm",
            "P6, 20,001 × 20,001",
            block_average=10,
        ),
        _Panel(
            "(b)",
            "fig6a_p6_20001.ppm",
            "central window turned and magnified by 2.54",
            preimage_lambda=2.54,
            block_average=10,
        ),
    ],
    # P, s(P) and lambda_0 from Theorem 4.1; the sense is derived from the
    # sign of s (ccw for s > 0, cw for s < 0); the measured lambda is the best
    # quarter-turn factor of the panel's catalog command (uniform grid, step
    # 0.01), which the same command prints.
    "7": [
        _Panel(
            "(a)",
            "fig7a_s4.ppm",
            _fig7_caption(
                "{(−4, 4), (−3, 2), (−2, 1), (1, 4)}",
                fractions.Fraction(4),
                "5/3",
                "1.68",
            ),
            crop_central=4001,
        ),
        _Panel(
            "(b)",
            "fig7b_sm3.ppm",
            _fig7_caption(
                "{(−4, −2), (−1, −4), (1, −4), (1, −2)}",
                fractions.Fraction(-3),
                "2",
                "1.99",
            ),
            crop_central=4001,
        ),
        _Panel(
            "(c)",
            "fig7c_s5_2.ppm",
            _fig7_caption(
                "{(−3, 0), (−1, 2), (−1, 4), (1, 2), (1, 3)}",
                fractions.Fraction(5, 2),
                "7/3",
                "2.35",
            ),
            crop_central=4001,
        ),
        _Panel(
            "(d)",
            "fig7d_sm2.ppm",
            _fig7_caption(
                "{(1, −4), (1, −3), (3, −4)}",
                fractions.Fraction(-2),
                "3",
                "3.01",
            ),
            crop_central=4001,
        ),
        _Panel(
            "(e)",
            "fig7e_sm3_2.ppm",
            _fig7_caption(
                "{(−3, −2), (1, −3), (1, −2), (3, −3)}",
                fractions.Fraction(-3, 2),
                "5",
                "4.92",
            ),
            crop_central=4001,
        ),
        _Panel(
            "(f)",
            "fig7f_s4_3.ppm",
            _fig7_caption(
                "{(−4, 0), (−3, 2), (1, 1), (2, 3)}",
                fractions.Fraction(4, 3),
                "7",
                "7.00",
            ),
            crop_central=4001,
        ),
    ],
    "9": [
        _Panel("P1", "fig9_p1.ppm", ""),
        _Panel("P2", "fig9_p2.ppm", ""),
        _Panel("P3", "fig9_p3.ppm", ""),
        _Panel("P4", "fig9_p4.ppm", ""),
        _Panel("P5", "fig9_p5.ppm", ""),
    ],
    "11": [
        _Panel("(a)", "fig11a_row4.ppm", "row 4"),
        _Panel("(b)", "fig11b_row2.ppm", "row 2"),
        _Panel("(c)", "fig11c_row6.ppm", "row 6"),
        _Panel("(d)", "fig11d_row11.ppm", "row 11"),
    ],
}


# Colors of the analyzer's PPMs (its default palette), of the paper's figures
# (Black #000000, Red #E61E1E, gray; the default of --mode=compose) and of the
# colour-vision-deficiency (CVD) safe palette (Black, vermilion Red, pale gray),
# selected with --palette=analyzer|paper|cvd.
_DEFAULT_RGB = {
    "black": (15, 23, 42),
    "red": (235, 35, 40),
    "gray": (180, 188, 198),
}
_PAPER_RGB = {
    "black": (0, 0, 0),
    "red": (0xE6, 0x1E, 0x1E),
    "gray": (180, 188, 198),
}
_CVD_RGB = {"black": (0, 0, 0), "red": (0xD5, 0x5E, 0x00), "gray": (0xEB,) * 3}
_PALETTES = {"analyzer": _DEFAULT_RGB, "paper": _PAPER_RGB, "cvd": _CVD_RGB}
# The board colors are told apart by their red channel alone.
_CLASS_OF_RED_CHANNEL = {
    _DEFAULT_RGB["black"][0]: "black",
    _DEFAULT_RGB["red"][0]: "red",
    _DEFAULT_RGB["gray"][0]: "gray",
}


def _palette_rgb(palette: str) -> dict[str, tuple[int, int, int]]:
  if palette == "default":  # the name used by earlier releases
    palette = "analyzer"
  if palette not in _PALETTES:
    raise ValueError(f"unknown palette '{palette}'")
  return _PALETTES[palette]


def recolor_rgb(rgb: bytes, palette: str) -> bytes:
  """Maps the analyzer's default board colors to `palette`.

  Args:
    rgb: RGB pixels.
    palette: "analyzer" (or "default": unchanged), "paper" or "cvd".

  Returns:
    The recolored pixels; pixels of any other color are left unchanged.
  """
  target = _palette_rgb(palette)
  if target is _DEFAULT_RGB:
    return rgb
  # Fast path: if every pixel has one of the three board colors (all red
  # channels are known and the green and blue channels are those predicted
  # from the red one), each target channel is a byte translation of the red
  # channel.
  reds = rgb[0::3]
  known = sum(reds.count(bytes([v])) for v in _CLASS_OF_RED_CHANNEL)
  pred = [bytearray(range(256)) for _ in range(3)]
  dest = [bytearray(range(256)) for _ in range(3)]
  for name, src in _DEFAULT_RGB.items():
    for c in range(3):
      pred[c][src[0]] = src[c]
      dest[c][src[0]] = target[name][c]
  if known == len(reds) and all(
      reds.translate(pred[c]) == rgb[c::3] for c in (1, 2)
  ):
    out = bytearray(len(rgb))
    for c in range(3):
      out[c::3] = reds.translate(dest[c])
    return bytes(out)
  table = {bytes(_DEFAULT_RGB[n]): bytes(target[n]) for n in _DEFAULT_RGB}
  out = bytearray(rgb)
  for i in range(0, len(out), 3):
    px = bytes(out[i : i + 3])
    if px in table:
      out[i : i + 3] = table[px]
  return bytes(out)


def compose_figure(
    figure: str,
    ppm_dir: pathlib.Path,
    out_dir: pathlib.Path,
    panel_side: int = 1000,
    run_missing: bool = True,
    palette: str = "paper",
) -> list[pathlib.Path]:
  """Builds the PNG panels and the labeled SVG composite of a raster figure.

  Missing PPMs are produced by running the figure's catalog commands (with
  their output redirected to ppm_dir) when run_missing is set.

  Args:
    figure: "2", "5", "6", "7", "9" or "11".
    ppm_dir: Directory of the PPMs written by the catalog commands.
    out_dir: Output directory.
    panel_side: Maximum side of each PNG panel in pixels (subsampled panels; the
      Figure 6 panels are averaged over 10 x 10 blocks instead).
    run_missing: Run the catalog commands for PPMs that do not exist.
    palette: "paper" (Black #000000, Red #E61E1E and the analyzer's gray, the
      colors of the paper), "analyzer" (the analyzer's own colors) or "cvd"
      (black, vermilion #D55E00 and pale gray #EBEBEB, colour-vision-deficiency
      (CVD) safe and distinct in grayscale print).

  Returns:
    The files written.

  Raises:
    FileNotFoundError: If a PPM is missing and cannot be produced.
  """
  panels = COMPOSITE_FIGURES[figure]
  out_dir.mkdir(parents=True, exist_ok=True)
  ppm_dir.mkdir(parents=True, exist_ok=True)
  needed = {p.ppm for p in panels}
  for cmd in PAPER_REPRODUCTION_COMMANDS[f"Figure {figure}"]:
    tokens = shlex.split(cmd)
    outs = [t for t in tokens if t.startswith("--out_crop_ppm=")]
    if not outs:
      continue
    name = pathlib.Path(outs[0].split("=", 1)[1]).name
    target = ppm_dir / name
    if name not in needed or target.exists() or not run_missing:
      continue
    bin_path = _find_or_build_cpp_binary(
        "fractal_analyzer", "fractal_band_analyzer"
    )
    if bin_path is None:
      raise FileNotFoundError("fractal_band_analyzer not found")
    args = [str(bin_path)] + [
        f"--out_crop_ppm={target}" if t.startswith("--out_crop_ppm=") else t
        for t in tokens[1:]
    ]
    subprocess.run(args, check=True, capture_output=True)
  written = []
  images = []
  for i, p in enumerate(panels):
    src = ppm_dir / p.ppm
    if not src.exists():
      raise FileNotFoundError(
          f"missing {src}; run the Figure {figure} commands"
      )
    w, h, rgb = read_ppm(src)
    if p.block_average is not None:
      pw, ph, prgb = block_average_rgb(
          w, h, rgb, p.block_average, palette, p.preimage_lambda
      )
    elif p.preimage_lambda is not None:
      pw, ph, prgb = preimage_quarter_turn_rgb(
          w, h, rgb, p.preimage_lambda, panel_side
      )
      prgb = recolor_rgb(prgb, palette)
    else:
      crop = None
      if p.crop_central is not None and p.crop_central < w:
        off = (w - p.crop_central) // 2
        crop = (off, off, p.crop_central, p.crop_central)
      pw, ph, prgb = crop_and_scale_rgb(w, h, rgb, crop, panel_side)
      prgb = recolor_rgb(prgb, palette)
    png = encode_png(pw, ph, prgb)
    png_path = out_dir / f"figure_{int(figure):02d}_panel{i + 1}.png"
    png_path.write_bytes(png)
    written.append(png_path)
    images.append((p, pw, ph, png))
  cols = 3 if len(images) in (3, 5, 6, 9) else 2
  cell = 420
  gap = 30
  # Captions of the form "P: details" are set on two lines.
  caption_lines = [
      [p.label] + [t for t in p.caption.split(": ") if t]
      if ": " in p.caption
      else [f"{p.label} {p.caption}".strip()]
      for p, _, _, _ in images
  ]
  line_h = 20
  cap_h = 14 + line_h * max(len(c) for c in caption_lines)
  rows = math.ceil(len(images) / cols)
  width = cols * cell + (cols + 1) * gap
  height = rows * (cell + cap_h) + gap
  font = 'font-family="DejaVu Sans, Arial, sans-serif"'
  body = []
  for i, (p, pw, ph, png) in enumerate(images):
    r, c = divmod(i, cols)
    x = gap + c * (cell + gap)
    y = gap + r * (cell + cap_h)
    scale = cell / max(pw, ph)
    href = "data:image/png;base64," + base64.b64encode(png).decode("ascii")
    body.append(
        f'<image x="{x}" y="{y}" width="{pw * scale:.1f}"'
        f' height="{ph * scale:.1f}" href="{href}"'
        ' style="image-rendering:pixelated"/>'
    )
    lines = caption_lines[i]
    if len(lines) > 1:
      lines = [f"{lines[0]} {lines[1]}"] + lines[2:]
    for j, line in enumerate(lines):
      body.append(
          f'<text x="{x}" y="{y + cell + 24 + line_h * j}" font-size="15"'
          f" {font}>{line}</text>"
      )
  svg_path = out_dir / f"figure_{int(figure):02d}_composite.svg"
  svg_path.write_text(_svg_document(width, height, body), encoding="utf-8")
  written.append(svg_path)
  return written


# ==============================================================================
# Table & Figure Reproduction Command Catalog and Dispatcher
# ==============================================================================


PAPER_REPRODUCTION_COMMANDS: dict[str, list[str]] = {
    # Table 1: the s(P) column (problem74_tests; P3's s(P) = -7/4 is printed
    # by monotone_speed, since P3 has a tangential offset).
    "Table 1": [
        "./proofs_and_fronts/proof_front_analyzer --mode=problem74_tests",
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=0:-2,1:-2,-4:-3,1:-3,3:-4"
        ),
    ],
    # Table S7 (§S10, initial terms): the first terms b_t, r_t (t = 0..15) and
    # the first 10 gray indices of K_in, K_out, K_fwd, K_bwd and P6 under the
    # null seed, and of the knight K under the seed A(0) = K.
    "Table S7": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=initial_terms"
            " --num_terms=16"
        ),
    ],
    "Table 2": [
        "./fractal_analyzer/fractal_band_analyzer --mode=check_locality",
    ],
    "Table 3": [
        "./proofs_and_fronts/proof_front_analyzer --mode=problem74_tests",
    ],
    "Table 4": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=check_crystals"
            " --max_k=3000"
        ),
    ],
    "Table 5": [
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=verify_kfwd"
            " --cert_path=proofs_and_fronts/kfwd_certificate.txt --max_k=6000"
        ),
        "python3 paper_tools/reproduce_paper.py --mode=verify_a2",
    ],
    # Table 7: the fractal class (11 pieces). Symmetry and lambda from the
    # scans; D and run exponents from the exponent-fit summary; the front
    # speed s from monotone_speed (rows 1-11 in order).
    "Table 7": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --crop_box=-3000,3000,-3000,3000 --track_walls=1"
            " --scan_scale_invariance=1 --scan_r_min=80 --scan_r_max=-3000"
            " --scan_lambda_min=1.30 --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,1:-3,1:-2,2:-4 --max_k=1000000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=2:-4,1:-3,1:-2,-4:-1 --max_k=1000000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:2,1:3,2:4 --max_k=1000000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:-3,2:-4 --max_k=1000000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:1,-3:2,3:2,4:-1 --max_k=100000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-1:0,-1:4,1:0,3:1 --max_k=100000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,-2:3,-1:1,-1:2,2:1 --max_k=100000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-4:4,1:2,2:3,3:3,3:4 --max_k=100000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-2:1,1:3,2:4,3:4 --max_k=100000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-4:2,-3:-1,2:2,3:0,4:3 --max_k=100000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=1.30"
            " --scan_lambda_max=6.00 --fit_exponents=1"
        ),
        # §S1 / Table 7 caption: row 9 (s = 5/4, lambda_0 = 9) scanned on
        # 3 <= lambda <= 12.
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-4:4,1:2,2:3,3:3,3:4 --max_k=3500"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=80 --scan_r_max=-3000 --scan_lambda_min=3.00"
            " --scan_lambda_max=12.00"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=2:4,1:3,1:2,-4:-1"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=-3:0,1:-3,1:-2,2:-4"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=2:-4,1:-3,1:-2,-4:-1"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=1:2,1:3,2:4"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=1:-2,1:-3,2:-4"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=-3:1,-3:2,3:2,4:-1"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=-1:0,-1:4,1:0,3:1"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=-3:0,-2:3,-1:1,-1:2,2:1"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=-4:4,1:2,2:3,3:3,3:4"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=-2:1,1:3,2:4,3:4"
        ),
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=monotone_speed"
            " --offsets=-4:2,-3:-1,2:2,3:0,4:3"
        ),
    ],
    # Table 8: P6 wall counts in factor-2.5 windows of k (§6.4), from the
    # walls and episodes CSVs (the analyzer prints the same columns too).
    "Table 8": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --track_slips=1 --track_walls=1 --fit_exponents=1"
            " --out_walls_csv=/tmp/t8_p6_walls.csv"
            " --out_episodes_csv=/tmp/t8_p6_episodes.csv"
            " --out_slips_csv=/tmp/t8_p6_slips.csv"
            " --out_corners_csv=/tmp/t8_p6_corners.csv"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=table8"
            " --walls_csv=/tmp/t8_p6_walls.csv"
            " --episodes_csv=/tmp/t8_p6_episodes.csv"
            " --corners_csv=/tmp/t8_p6_corners.csv"
        ),
        # §6.4/§S6: corner births for look-backs of 8 and 20 shells, the
        # quiet-shell share of dN_runs, the distances of non-blink deaths from
        # the corners, Net entries in ep. with all walls matched, the corner walls
        # per episode and g.
        (
            "python3 paper_tools/reproduce_paper.py --mode=sec64"
            " --walls_csv=/tmp/t8_p6_walls.csv"
            " --corners_csv=/tmp/t8_p6_corners.csv"
            " --episodes_csv=/tmp/t8_p6_episodes.csv --lookback=8,20"
        ),
    ],
    "Table A.1": [
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=verify_kfwd"
            " --cert_path=proofs_and_fronts/kfwd_certificate.txt --max_k=6000"
        ),
    ],
    "Table A.2": [
        (
            "./proofs_and_fronts/proof_front_analyzer"
            " --mode=check_outgoing_windows"
        ),
    ],
    "Table B.1": [
        "./proofs_and_fronts/proof_front_analyzer --mode=problem74_tests",
    ],
    "Table B.2": [
        "./proofs_and_fronts/proof_front_analyzer --mode=problem74_tests",
    ],
    "Table S1": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=verify_simulators"
            " --max_k=250"
        ),
    ],
    # Table S2 and the §5.4 survey: the default lambda grid is "uniform"
    # (step 0.01 on [1.25, 12]); the legacy and offset grids are the
    # sensitivity checks of §5.4 / §S1. --scale_scoring=generator adds the
    # counts under the generator scoring (§5.4, §S3).
    "Table S2": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=spiral --seed_start=101 --seed_end=116"
            " --count_per_seed=80"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=spiral --seed_start=101 --seed_end=116"
            " --count_per_seed=80 --scale_scoring=generator"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=spiral --seed_start=101 --seed_end=116"
            " --count_per_seed=80 --survey_lambda_grid=legacy"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=spiral --seed_start=101 --seed_end=116"
            " --count_per_seed=80 --survey_lambda_grid=offset"
        ),
    ],
    "Table S3": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=verify_simulators"
            " --max_k=250"
        ),
    ],
    "Table S4": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=check_crystals"
            " --max_k=3000"
        ),
    ],
    "Table S5": [
        "./fractal_analyzer/fractal_band_analyzer --mode=check_locality",
    ],
    # Table 6: the ten pieces of §6.1 (w(r), D over 100 <= r <= 12,800, N_runs).
    # P5's N_runs is the median over every shell 24,400..25,600 (p5_median);
    # P4's "two runs for k >= 56,000" is checked on the sampled shells by
    # --analyze_p4_arcs=1, which also prints the signed boundary advance and
    # the first sampled 2-run shell. --extra_fit_windows prints the other
    # windows quoted for P1 (100..400), P2 and P4 (1,600..12,800) and P5's run
    # exponents (50..25,600 and 2,000..25,600).
    "Table 6": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=knight_fwd"
            " --max_k=102400 --sample_shells=100,1500,25000,102400"
            " --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:2,2:-1,2:1 --max_k=25600"
            " --sample_shells=100,1500,25000 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-1:-2,-1:2,-2:-1,-2:1 --max_k=25600"
            " --sample_shells=100,1500,25000 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-1:-2,1:-2,-2:-1,2:-1 --max_k=25600"
            " --sample_shells=100,1500,25000 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:3,1:2,-2:1,3:0,3:-1,3:-2,-3:-3,1:-3 --max_k=250000"
            " --sample_shells=100,1500,25000,250000 --fit_exponents=1"
            " --extra_fit_windows=100:400"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:4,-2:3,1:3,-3:2,-2:1,-2:-4 --max_k=25600"
            " --sample_shells=100,1500,25000 --fit_exponents=1"
            " --extra_fit_windows=1600:12800"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=0:-2,1:-2,-4:-3,1:-3,3:-4 --max_k=25600"
            " --sample_shells=100,1500,25000 --fit_exponents=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:4,1:0,1:-3,-2:-4 --max_k=250000"
            " --sample_shells=100,1500,25000,250000 --fit_exponents=1"
            " --extra_fit_windows=1600:12800,6400:25600"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3"
            " --max_k=25600 --sample_shells=100,1500 --fit_exponents=1"
            " --extra_fit_windows=50:25600,2000:25600"
        ),
        "python3 paper_tools/reproduce_paper.py --mode=p5_median",
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:4,1:0,1:-3,-2:-4 --max_k=250000"
            " --sample_shells=100,1500,25000,250000 --fit_exponents=1"
            " --analyze_p4_arcs=1 --crop_box=-1500,1500,-1500,1500"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --sample_shells=100,1500,25000,1000000"
            " --fit_exponents=1"
        ),
    ],
    # Table S6: tracker totals (log section 5) and the quarter-turn growth
    # factor of the side-interior walls for P6, P6 under the seed (0, 1) and
    # rows 2, 3, 5 of Table 7.
    "Table S6": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --track_slips=1 --track_walls=1 --fit_exponents=1"
            " --out_walls_csv=/tmp/s6_p6_walls.csv"
            " --out_episodes_csv=/tmp/s6_p6_episodes.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --origin_seed=1 --max_k=400000 --track_slips=1 --track_walls=1"
            " --fit_exponents=1 --out_walls_csv=/tmp/s6_p6_seed1_walls.csv"
            " --out_episodes_csv=/tmp/s6_p6_seed1_episodes.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,1:-3,1:-2,2:-4 --max_k=400000 --track_slips=1"
            " --track_walls=1 --fit_exponents=1"
            " --out_walls_csv=/tmp/s6_row2_walls.csv"
            " --out_episodes_csv=/tmp/s6_row2_episodes.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=2:-4,1:-3,1:-2,-4:-1 --max_k=400000 --track_slips=1"
            " --track_walls=1 --fit_exponents=1"
            " --out_walls_csv=/tmp/s6_row3_walls.csv"
            " --out_episodes_csv=/tmp/s6_row3_episodes.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:-3,2:-4 --max_k=400000 --track_slips=1"
            " --track_walls=1 --fit_exponents=1"
            " --out_walls_csv=/tmp/s6_row5_walls.csv"
            " --out_episodes_csv=/tmp/s6_row5_episodes.csv"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=quarter_turn"
            " --inputs='P6=/tmp/s6_p6,P6;_seed_(0;1)=/tmp/s6_p6_seed1,row_2=/tmp/s6_row2,row_3=/tmp/s6_row3,row_5=/tmp/s6_row5'"
            " --k_lo=16000 --k_hi=96000"
        ),
    ],
    "Figure 1": [
        (
            "python3 paper_tools/reproduce_paper.py --mode=figure --figure=1"
            " --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 2": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:2,2:-1,2:1 --max_k=250"
            " --crop_box=-250,250,-250,250 --out_crop_ppm=/tmp/fig2a_kout.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=knight_fwd"
            " --max_k=250 --crop_box=-250,250,-250,250"
            " --out_crop_ppm=/tmp/fig2b_kfwd.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1500 --crop_box=-1500,1500,-1500,1500"
            " --out_crop_ppm=/tmp/fig2c_p6.ppm"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=compose --figure=2"
            " --ppm_dir=/tmp --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 3": [
        (
            "python3 paper_tools/reproduce_paper.py --mode=verify_fig3"
            " --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 4": [
        (
            "python3 paper_tools/reproduce_paper.py --mode=figure --figure=4"
            " --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 5": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-1:-2,-1:2,1:-2,1:2,-2:-1,-2:1,2:-1,2:1"
            " --origin_seed=5 --max_k=250 --crop_box=-250,250,-250,250"
            " --out_crop_ppm=/tmp/fig5a_knight.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-1:-2,-1:2,-2:-1,-2:1 --max_k=60"
            " --crop_box=-60,60,-60,60 --out_crop_ppm=/tmp/fig5b_kin.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-1:-2,1:-2,-2:-1,2:-1 --max_k=250"
            " --crop_box=-250,250,-250,250 --out_crop_ppm=/tmp/fig5c_kbwd.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:2,2:-1,2:1 --origin_seed=3 --max_k=250"
            " --crop_box=-250,250,-250,250"
            " --out_crop_ppm=/tmp/fig5d_kout_down.ppm"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=compose --figure=5"
            " --ppm_dir=/tmp --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 6": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=10000 --crop_box=-10000,10000,-10000,10000"
            " --scan_scale_invariance=1"
            " --out_crop_ppm=/tmp/fig6a_p6_20001.ppm"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=compose --figure=6"
            " --ppm_dir=/tmp --out_dir=/tmp/paper_figures"
        ),
    ],
    # The panels show the central 4001 x 4001 cells of each 6001 x 6001 board.
    "Figure 7": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=spiral --seed_start=101 --seed_end=116"
            " --count_per_seed=80"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-4:4,-3:2,-2:1,1:4 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=50 --scan_r_max=250 --scan_lambda_min=1.25"
            " --scan_lambda_max=12.0 --scan_lambda_step=0.01"
            " --out_crop_ppm=/tmp/fig7a_s4.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-4:-2,-1:-4,1:-4,1:-2 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=50 --scan_r_max=250 --scan_lambda_min=1.25"
            " --scan_lambda_max=12.0 --scan_lambda_step=0.01"
            " --out_crop_ppm=/tmp/fig7b_sm3.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,-1:2,-1:4,1:2,1:3 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=50 --scan_r_max=250 --scan_lambda_min=1.25"
            " --scan_lambda_max=12.0 --scan_lambda_step=0.01"
            " --out_crop_ppm=/tmp/fig7c_s5_2.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-4,1:-3,3:-4 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=50 --scan_r_max=250 --scan_lambda_min=1.25"
            " --scan_lambda_max=12.0 --scan_lambda_step=0.01"
            " --out_crop_ppm=/tmp/fig7d_sm2.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:-2,1:-3,1:-2,3:-3 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=50 --scan_r_max=250 --scan_lambda_min=1.25"
            " --scan_lambda_max=12.0 --scan_lambda_step=0.01"
            " --out_crop_ppm=/tmp/fig7e_sm3_2.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-4:0,-3:2,1:1,2:3 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000 --scan_scale_invariance=1"
            " --scan_r_min=50 --scan_r_max=250 --scan_lambda_min=1.25"
            " --scan_lambda_max=12.0 --scan_lambda_step=0.01"
            " --out_crop_ppm=/tmp/fig7f_s4_3.ppm"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=compose --figure=7"
            " --ppm_dir=/tmp --out_dir=/tmp/paper_figures"
        ),
    ],
    # The dense Regime II boards (Kout, P5) are followed to the annulus
    # [12,800, 25,600), the last of Table 6's w(r) columns.
    "Figure 8": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:2,2:-1,2:1 --max_k=25600"
            " --out_annuli_csv=/tmp/fig8_kout_annuli.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3"
            " --max_k=25600 --out_annuli_csv=/tmp/fig8_p5_annuli.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=knight_fwd"
            " --max_k=102400 --out_annuli_csv=/tmp/fig8_kfwd_annuli.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:3,1:2,-2:1,3:0,3:-1,3:-2,-3:-3,1:-3 --max_k=250000"
            " --out_annuli_csv=/tmp/fig8_p1_annuli.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:4,1:0,1:-3,-2:-4 --max_k=250000"
            " --out_annuli_csv=/tmp/fig8_p4_annuli.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --out_annuli_csv=/tmp/fig8_p6_annuli.csv"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=figure --figure=8"
            " --inputs='Kout_(II)=/tmp/fig8_kout,P5_(II)=/tmp/fig8_p5,P6_(III)=/tmp/fig8_p6,P1_(III_to_I)=/tmp/fig8_p1,P4_(I;_coarsening)=/tmp/fig8_p4,Kfwd_(I)=/tmp/fig8_kfwd'"
            " --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 9": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:3,1:2,-2:1,3:0,3:-1,3:-2,-3:-3,1:-3 --max_k=750"
            " --crop_box=-750,750,-750,750 --out_crop_ppm=/tmp/fig9_p1.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:4,-2:3,1:3,-3:2,-2:1,-2:-4 --max_k=750"
            " --crop_box=-750,750,-750,750 --out_crop_ppm=/tmp/fig9_p2.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=0:-2,1:-2,-4:-3,1:-3,3:-4 --max_k=750"
            " --crop_box=-750,750,-750,750 --out_crop_ppm=/tmp/fig9_p3.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:4,1:0,1:-3,-2:-4 --max_k=750"
            " --crop_box=-750,750,-750,750 --out_crop_ppm=/tmp/fig9_p4.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=4:4,1:3,-4:2,-1:0,4:0,-1:-2,3:-2,-2:-3,1:-3"
            " --max_k=750 --crop_box=-750,750,-750,750"
            " --out_crop_ppm=/tmp/fig9_p5.ppm"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=compose --figure=9"
            " --ppm_dir=/tmp --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 10": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=dim --seed_start=201 --seed_end=216"
            " --count_per_seed=80 --out_survey_txt=/tmp/dim_survey.txt"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=staged --seed_start=1 --seed_end=1"
            " --count_per_seed=40000"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=figure --figure=10"
            " --dim_survey_log=/tmp/dim_survey.txt --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 11": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:2,1:3,2:4 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000"
            " --out_crop_ppm=/tmp/fig11a_row4.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,1:-3,1:-2,2:-4 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000"
            " --out_crop_ppm=/tmp/fig11b_row2.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:1,-3:2,3:2,4:-1 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000"
            " --out_crop_ppm=/tmp/fig11c_row6.ppm"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-4:2,-3:-1,2:2,3:0,4:3 --max_k=3000"
            " --crop_box=-3000,3000,-3000,3000"
            " --out_crop_ppm=/tmp/fig11d_row11.ppm"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=compose --figure=11"
            " --ppm_dir=/tmp --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 12": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --fit_exponents=1"
            " --out_annuli_csv=/tmp/fig12_p6_annuli.csv"
            " --out_shells_csv=/tmp/fig12_p6_shells.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,1:-3,1:-2,2:-4 --max_k=1000000 --fit_exponents=1"
            " --out_annuli_csv=/tmp/fig12_row2_annuli.csv"
            " --out_shells_csv=/tmp/fig12_row2_shells.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=2:-4,1:-3,1:-2,-4:-1 --max_k=1000000 --fit_exponents=1"
            " --out_annuli_csv=/tmp/fig12_row3_annuli.csv"
            " --out_shells_csv=/tmp/fig12_row3_shells.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:2,1:3,2:4 --max_k=1000000 --fit_exponents=1"
            " --out_annuli_csv=/tmp/fig12_row4_annuli.csv"
            " --out_shells_csv=/tmp/fig12_row4_shells.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:-3,2:-4 --max_k=1000000 --fit_exponents=1"
            " --out_annuli_csv=/tmp/fig12_row5_annuli.csv"
            " --out_shells_csv=/tmp/fig12_row5_shells.csv"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=figure --figure=12"
            " --inputs=P6=/tmp/fig12_p6,row_2=/tmp/fig12_row2,row_3=/tmp/fig12_row3,row_4=/tmp/fig12_row4,row_5=/tmp/fig12_row5"
            " --out_dir=/tmp/paper_figures"
        ),
    ],
    "Figure 13": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --track_slips=1 --track_walls=1"
            " --out_walls_csv=/tmp/fig13_p6_walls.csv"
            " --out_slips_csv=/tmp/fig13_p6_slips.csv"
            " --out_episodes_csv=/tmp/fig13_p6_episodes.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,1:-3,1:-2,2:-4 --max_k=400000 --track_slips=1"
            " --track_walls=1 --out_walls_csv=/tmp/fig13_row2_walls.csv"
            " --out_slips_csv=/tmp/fig13_row2_slips.csv"
            " --out_episodes_csv=/tmp/fig13_row2_episodes.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=2:-4,1:-3,1:-2,-4:-1 --max_k=400000 --track_slips=1"
            " --track_walls=1 --out_walls_csv=/tmp/fig13_row3_walls.csv"
            " --out_slips_csv=/tmp/fig13_row3_slips.csv"
            " --out_episodes_csv=/tmp/fig13_row3_episodes.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:-3,2:-4 --max_k=400000 --track_slips=1"
            " --track_walls=1 --out_walls_csv=/tmp/fig13_row5_walls.csv"
            " --out_slips_csv=/tmp/fig13_row5_slips.csv"
            " --out_episodes_csv=/tmp/fig13_row5_episodes.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --origin_seed=1 --max_k=400000 --track_slips=1 --track_walls=1"
            " --out_walls_csv=/tmp/fig13_p6_seed1_walls.csv"
            " --out_slips_csv=/tmp/fig13_p6_seed1_slips.csv"
            " --out_episodes_csv=/tmp/fig13_p6_seed1_episodes.csv"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=figure --figure=13"
            " --inputs='P6=/tmp/fig13_p6,row_2=/tmp/fig13_row2,row_3=/tmp/fig13_row3,row_5=/tmp/fig13_row5,P6;_seed_(0;1)=/tmp/fig13_p6_seed1'"
            " --out_dir=/tmp/paper_figures"
        ),
    ],
    # Wall speeds on slip shells over 2,001-5,500 and up to 10^6, and the mean
    # speed over 2,001-5,500 (the wall tracker summary).
    # The band preimage optima on the 68,001 x 68,001 board (§5.4, §S1; the crop
    # needs about 4.6 GB of memory).
    "Section 5.4": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=34000 --crop_box=-34000,34000,-34000,34000"
            " --scan_scale_invariance=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --track_slips=1 --track_walls=1"
        ),
    ],
    "Section 6.2": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=dim --seed_start=201 --seed_end=216"
            " --count_per_seed=80"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=survey"
            " --survey_type=staged --seed_start=1 --seed_end=1"
            " --count_per_seed=40000 --survey_persistence_max_run_exp=1.0"
        ),
    ],
    # §6.3: the finite checks behind Theorem 6.1, Proposition 6.3 and
    # Lemma A.4 (orbit walls, balance cells, outgoing windows, the 20,826-set
    # search).
    "Section 6.3": [
        "./proofs_and_fronts/proof_front_analyzer --mode=check_orbit_walls",
        "./proofs_and_fronts/proof_front_analyzer --mode=check_balance_cells",
        (
            "./proofs_and_fronts/proof_front_analyzer"
            " --mode=check_outgoing_windows"
        ),
        "./proofs_and_fronts/proof_front_analyzer --mode=search_thm61",
    ],
    # §6.4: the wall tracker on P6 (10^6) and on P6 under the seed (0, 1)
    # and rows 2, 3 and 5 (4 * 10^5), and the §6.4/§S6 statistics.
    "Section 6.4": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --track_slips=1 --track_walls=1 --fit_exponents=1"
            " --out_walls_csv=/tmp/s64_p6_walls.csv"
            " --out_episodes_csv=/tmp/s64_p6_episodes.csv"
            " --out_corners_csv=/tmp/s64_p6_corners.csv"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=sec64"
            " --walls_csv=/tmp/s64_p6_walls.csv"
            " --corners_csv=/tmp/s64_p6_corners.csv"
            " --episodes_csv=/tmp/s64_p6_episodes.csv --lookback=8,20"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --origin_seed=1 --max_k=400000 --track_slips=1 --track_walls=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,1:-3,1:-2,2:-4 --max_k=400000 --track_slips=1"
            " --track_walls=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=2:-4,1:-3,1:-2,-4:-1 --max_k=400000 --track_slips=1"
            " --track_walls=1"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:-3,2:-4 --max_k=400000 --track_slips=1"
            " --track_walls=1"
        ),
    ],
    "Corollary 5.2": [
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=verify_kin"
            " --max_k=1000"
        ),
        # The sharpness example of §5.1 (d = 3, symmetrized seed).
        "./proofs_and_fronts/proof_front_analyzer --mode=verify_cor52",
    ],
    # §3.2: the round-end-gap slip detector (Def 1) against the separation
    # bound (Def 2), with the shells on which they disagree.
    "Section 3.2": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000000 --track_slips=1"
            " --out_slips_csv=/tmp/s32_p6_slips.csv"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=slipcompare"
            " --slips_csv=/tmp/s32_p6_slips.csv"
        ),
    ],
    # §6.2: the growth factor of the side-interior walls per quarter turn
    # (I(floor(2.5k))/I(k), 16,000 <= k <= 96,000; see quarter_turn_factor).
    "Section 6.2 (quarter turn)": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=240000 --track_walls=1"
            " --out_walls_csv=/tmp/qt_p6_walls.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=-3:0,1:-3,1:-2,2:-4 --max_k=240000 --track_walls=1"
            " --out_walls_csv=/tmp/qt_row2_walls.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=2:-4,1:-3,1:-2,-4:-1 --max_k=240000 --track_walls=1"
            " --out_walls_csv=/tmp/qt_row3_walls.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=custom"
            " --offsets=1:-2,1:-3,2:-4 --max_k=240000 --track_walls=1"
            " --out_walls_csv=/tmp/qt_row5_walls.csv"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --origin_seed=1 --max_k=240000 --track_walls=1"
            " --out_walls_csv=/tmp/qt_p6_seed1_walls.csv"
        ),
        (
            "python3 paper_tools/reproduce_paper.py --mode=quarter_turn"
            " --inputs='P6=/tmp/qt_p6,row_2=/tmp/qt_row2,row_3=/tmp/qt_row3,row_5=/tmp/qt_row5,P6;_seed_(0;1)=/tmp/qt_p6_seed1'"
            " --k_lo=16000 --k_hi=96000"
        ),
    ],
    # Remark A.5: corner passages with the seed free to change colour on every
    # shell (consistent with Proposition 6.3), all 32 configurations.
    "Remark A.5": [
        (
            "./proofs_and_fronts/proof_front_analyzer"
            " --mode=check_corner_passages_free_seed --config=all --k0=100"
        ),
    ],
    # Conjecture 7.2: every Outward Knight attack lands later in the spiral.
    "Conjecture 7.2": [
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=check_kout_forward"
            " --max_k=2000"
        ),
    ],
    # §2.5: the bound of Lemma 2.3 attained by P5 (first in round 39,516);
    # §5.1: the counterexample to the margin 6d + 5; §S2: the equivariant
    # K_fwd and the five phases of K_out (verify_simulators and check_crystals).
    # §S1: the two conventions of the scale-invariance scans. The image
    # convention (z -> lambda i z) on [100, 200) and [800, 1,600) gives 2.535
    # and 2.530; the band optima of the same runs (preimage convention) give
    # 2.590 and 2.545.
    "Section S1": [
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=1000 --crop_box=-1000,1000,-1000,1000"
            " --scan_scale_invariance=1 --scan_r_min=100 --scan_r_max=199"
            " --scan_lambda_min=2.30 --scan_lambda_max=2.80"
            " --scan_lambda_step=0.005"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=fractal_spiral"
            " --max_k=4500 --crop_box=-4500,4500,-4500,4500"
            " --scan_scale_invariance=1 --scan_r_min=800 --scan_r_max=1599"
            " --scan_lambda_min=2.30 --scan_lambda_max=2.80"
            " --scan_lambda_step=0.005"
        ),
    ],
    "Section 2.5": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=verify_simulators"
            " --max_k=250"
        ),
    ],
    "Section 5.1": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=verify_simulators"
            " --max_k=250"
        ),
    ],
    "Section S2": [
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=verify_simulators"
            " --max_k=250"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --mode=check_crystals"
            " --max_k=3000"
        ),
    ],
    "Corollary 5.6(d)": [
        (
            "./proofs_and_fronts/proof_front_analyzer --mode=verify_kfwd"
            " --cert_path=proofs_and_fronts/kfwd_certificate.txt --max_k=6000"
        ),
        (
            "./fractal_analyzer/fractal_band_analyzer --preset=knight_fwd"
            " --max_k=30000 --track_slips=1"
        ),
    ],
}


def format_reproduction_commands() -> str:
  """Returns a formatted listing of every table and figure reproduction command."""
  lines = [
      "====================================================================",
      "Paper Table & Figure Reproduction Commands:",
      "====================================================================",
  ]
  for target, cmds in PAPER_REPRODUCTION_COMMANDS.items():
    lines.append(f"\n[{target}]")
    for cmd in cmds:
      lines.append(f"  $ {cmd}")
  return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> int:
  parser = argparse.ArgumentParser(
      description=(
          "Verification and figure/table reproduction tool for the paper."
      )
  )
  parser.add_argument(
      "--mode",
      choices=[
          "verify_a2",
          "verify_fig3",
          "figure",
          "list_commands",
          "all_fast",
          "table8",
          "sec64",
          "slipcompare",
          "quarter_turn",
          "p5_median",
          "compose",
          # Names of earlier releases.
          "verify_a3",
          "verify_b5",
          "sec63",
      ],
      default="all_fast",
      help=(
          "Action to run (verify_a3, verify_b5 and sec63 are the names of"
          " earlier releases for verify_a2, verify_fig3 and sec64)."
      ),
  )
  parser.add_argument(
      "--max_k",
      type=int,
      default=400,
      help="Maximum shell k of the Theorem 5.5 check (default 400).",
  )
  parser.add_argument(
      "--cert_path",
      type=pathlib.Path,
      default=None,
      help="Optional path to kfwd_certificate.txt for the Theorem 5.5 check.",
  )
  parser.add_argument(
      "--figure",
      default="all",
      help=(
          "Figure number when --mode=figure (1, 3, 4, 8, 10, 12, 13 or"
          " 'all') or --mode=compose (2, 5, 6, 7, 9, 11)."
      ),
  )
  parser.add_argument(
      "--out_dir",
      type=pathlib.Path,
      default=pathlib.Path("/tmp/paper_figures"),
      help="Output directory for generated figures.",
  )
  parser.add_argument(
      "--dim_survey_log",
      type=pathlib.Path,
      default=None,
      help=(
          "Optional saved report of fractal_band_analyzer --mode=survey"
          " --survey_type=dim (see --out_survey_txt); Figure 10 is then drawn"
          " from its PIECE lines instead of the stored counts."
      ),
  )
  parser.add_argument(
      "--inputs",
      default=None,
      help=(
          "Comma-separated label=prefix entries for --mode=figure (Figures 8,"
          " 12, 13) and --mode=quarter_turn: PREFIX_annuli.csv,"
          " PREFIX_shells.csv, PREFIX_walls.csv, PREFIX_episodes.csv as"
          " needed; '_' in a label is shown as a space."
      ),
  )
  parser.add_argument(
      "--walls_csv",
      type=pathlib.Path,
      default=None,
      help="--out_walls_csv of a run (table8, sec64, quarter_turn).",
  )
  parser.add_argument(
      "--corners_csv",
      type=pathlib.Path,
      default=None,
      help=(
          "--out_corners_csv of the same run (sec64; table8: adds the"
          " 20-shell column Births in ep.)."
      ),
  )
  parser.add_argument(
      "--lookback",
      default="8,20",
      help=(
          "sec64: comma-separated corner-birth look-backs in shells (8 ="
          " the analyzer's corner_births)."
      ),
  )
  parser.add_argument(
      "--episodes_csv",
      type=pathlib.Path,
      default=None,
      help="--out_episodes_csv of a run (table8).",
  )
  parser.add_argument(
      "--slips_csv",
      type=pathlib.Path,
      default=None,
      help="--out_slips_csv of a run (slipcompare).",
  )
  parser.add_argument(
      "--shells_csv",
      type=pathlib.Path,
      default=None,
      help=(
          "--out_shells_csv of a P5 run sampling every shell of the range"
          " (p5_median; default: run the analyzer)."
      ),
  )
  parser.add_argument(
      "--k_lo",
      type=int,
      default=None,
      help="First shell (quarter_turn: 16000; p5_median: 24400).",
  )
  parser.add_argument(
      "--k_hi",
      type=int,
      default=None,
      help=(
          "Last shell (quarter_turn: 96000; p5_median: 25600; slipcompare:"
          " the whole file)."
      ),
  )
  parser.add_argument(
      "--blocks",
      type=int,
      default=8,
      help="Number of log-k blocks for the quarter_turn uncertainty.",
  )
  parser.add_argument(
      "--ppm_dir",
      type=pathlib.Path,
      default=pathlib.Path("/tmp"),
      help=(
          "Directory of the PPMs of the catalog commands (compose); missing"
          " ones are generated there."
      ),
  )
  parser.add_argument(
      "--palette",
      choices=["paper", "analyzer", "cvd", "default"],
      default="paper",
      help=(
          "Board colors of --mode=compose: Black #000000 and Red #E61E1E as in"
          " the paper (paper, the default), the analyzer's own colors"
          " (analyzer; 'default' is an alias kept from earlier releases), or"
          " black, vermilion #D55E00 and pale gray #EBEBEB (cvd)."
      ),
  )
  parser.add_argument(
      "--panel_side",
      type=int,
      default=1000,
      help=(
          "Largest side in pixels of a subsampled PNG panel of --mode=compose"
          " (4001 keeps every panel of Figures 2, 5, 7, 9 and 11 at one pixel"
          " per cell; Figure 6 is always averaged over 10 x 10 blocks)."
      ),
  )
  parser.add_argument(
      "--validate_only",
      type=int,
      choices=[0, 1],
      default=0,
      help="Validate arguments and exit 0 without running simulations.",
  )
  args = parser.parse_args(argv)
  args.mode = {
      "verify_a3": "verify_a2",
      "verify_b5": "verify_fig3",
      "sec63": "sec64",
  }.get(args.mode, args.mode)
  if args.validate_only:
    return 0

  if args.mode == "list_commands":
    print(format_reproduction_commands())
    return 0

  if args.mode == "verify_a2":
    min_w = 33
    max_w = max(min_w, args.max_k - 2)
    max_eq = max(1, args.max_k - 3)
    res = verify_theorem55_python(
        max_sim_k=args.max_k,
        min_win_k=min_w,
        max_win_k=max_w,
        max_eq51_k=max_eq,
        cert_path=args.cert_path,
    )
    print(res.report)
    return 0 if res.all_passed else 1

  if args.mode == "verify_fig3":
    res = verify_and_render_figure3(out_dir=args.out_dir)
    print(res.report)
    return 0 if res.all_passed else 1

  if args.mode == "table8":
    if args.walls_csv is None or args.episodes_csv is None:
      parser.error("--mode=table8 needs --walls_csv and --episodes_csv")
    rows = compute_table8(
        read_walls_csv(args.walls_csv),
        read_episodes_csv(args.episodes_csv),
        corners=(
            read_corners_csv(args.corners_csv)
            if args.corners_csv is not None
            else None
        ),
    )
    print(format_table8(rows, str(args.walls_csv)))
    return 0 if all(r.check == 0 for r in rows) else 1

  if args.mode == "sec64":
    if (
        args.walls_csv is None
        or args.episodes_csv is None
        or args.corners_csv is None
    ):
      parser.error(
          "--mode=sec64 needs --walls_csv, --corners_csv and --episodes_csv"
      )
    lookbacks = [int(x) for x in args.lookback.split(",") if x]
    if not lookbacks or min(lookbacks) < 1:
      parser.error("--lookback needs positive integers")
    rows = compute_sec63(
        read_walls_csv(args.walls_csv),
        read_corners_csv(args.corners_csv),
        read_episodes_csv(args.episodes_csv),
        lookbacks,
    )
    print(format_sec63(rows, str(args.walls_csv)))
    return 0

  if args.mode == "slipcompare":
    if args.slips_csv is None:
      parser.error("--mode=slipcompare needs --slips_csv")
    print(
        format_slip_comparison(
            compare_slip_definitions(args.slips_csv, args.k_hi)
        )
    )
    return 0

  if args.mode == "quarter_turn":
    k_lo = 16000 if args.k_lo is None else args.k_lo
    k_hi = 96000 if args.k_hi is None else args.k_hi
    entries = []
    if args.walls_csv is not None:
      entries.append((str(args.walls_csv), args.walls_csv))
    if args.inputs:
      entries += [
          (label, pathlib.Path(str(prefix) + "_walls.csv"))
          for label, prefix in _parse_inputs(args.inputs)
      ]
    if not entries:
      parser.error("--mode=quarter_turn needs --walls_csv or --inputs")
    for label, path in entries:
      q = quarter_turn_factor(
          read_walls_csv(path), k_lo, k_hi, 2.5, args.blocks
      )
      print(format_quarter_turn(label, q))
    return 0

  if args.mode == "p5_median":
    k_lo = 24400 if args.k_lo is None else args.k_lo
    k_hi = 25600 if args.k_hi is None else args.k_hi
    med, mx, n = p5_median(args.shells_csv, k_lo, k_hi)
    print(
        f"P5: N_runs over every shell {k_lo:,}..{k_hi:,} ({n} shells):"
        f" median {med:g}, maximum {mx}"
    )
    return 0

  if args.mode == "compose":
    if args.figure not in COMPOSITE_FIGURES:
      parser.error(
          "--mode=compose needs --figure in "
          + ", ".join(sorted(COMPOSITE_FIGURES, key=int))
      )
    for path in compose_figure(
        args.figure,
        args.ppm_dir,
        args.out_dir,
        panel_side=args.panel_side,
        palette=args.palette,
    ):
      print(f"Wrote {path}")
    return 0

  if args.mode == "figure":
    figure_modes = {"1", "3", "4", "8", "10", "12", "13", "all"}
    if args.figure not in figure_modes:
      composite = sorted(COMPOSITE_FIGURES, key=int)
      parser.error(
          f"--mode=figure does not draw Figure {args.figure}; it draws"
          " Figures 1, 3, 4, 8, 10, 12, 13 (or 'all'). Figures"
          f" {', '.join(composite)} are assembled by --mode=compose."
      )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.figure in ("8", "12", "13"):
      if not args.inputs:
        parser.error(f"--figure={args.figure} needs --inputs")
      inputs = _parse_inputs(args.inputs)
      out = args.out_dir / f"figure_{int(args.figure):02d}.svg"
      if args.figure == "8":
        print(generate_figure8_svg(out, inputs))
      elif args.figure == "12":
        print(generate_figure12_svg(out, inputs))
      else:
        print(generate_figure13_svg(out, inputs))
      print(f"Wrote {out}")
      return 0
    if args.figure in ("1", "all"):
      generate_figure1_svg(args.out_dir / "figure_01_heading_frame.svg")
      print(
          f"Wrote {args.out_dir / 'figure_01_heading_frame.svg'} (no embedded"
          " title)"
      )
    if args.figure in ("3", "all"):
      res = verify_and_render_figure3(out_dir=args.out_dir)
      print(res.report)
    if args.figure in ("4", "all"):
      generate_figure4_svg(args.out_dir / "figure_04_idealized_spirals.svg")
      print(f"Wrote {args.out_dir / 'figure_04_idealized_spirals.svg'}")
    if args.figure in ("10", "all"):
      survey_text = None
      if args.dim_survey_log is not None:
        survey_text = args.dim_survey_log.read_text(encoding="utf-8")
      else:
        print(
            "Figure 10: no --dim_survey_log given; drawing the stored bin"
            " counts of the dimension survey (fractal_band_analyzer"
            " --mode=survey --survey_type=dim --out_survey_txt=FILE, then"
            " --dim_survey_log=FILE, recomputes them)."
        )
      generate_figure10_svg(
          args.out_dir / "figure_10_dim_histogram.svg", survey_text
      )
      print(f"Wrote {args.out_dir / 'figure_10_dim_histogram.svg'}")
    return 0

  if args.mode == "all_fast":
    res_a3 = verify_theorem55_python()
    print(res_a3.report)
    res_b5 = verify_and_render_figure3(out_dir=args.out_dir)
    print(res_b5.report)
    generate_figure1_svg(args.out_dir / "figure_01_heading_frame.svg")
    generate_figure4_svg(args.out_dir / "figure_04_idealized_spirals.svg")
    generate_figure10_svg(args.out_dir / "figure_10_dim_histogram.svg")
    return 0 if (res_a3.all_passed and res_b5.all_passed) else 1

  return 0


if __name__ == "__main__":
  sys.exit(main())
