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

"""Unit tests for paper_tools/reproduce_paper.py."""

import fractions
import math
import pathlib
import re
import shlex
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import reproduce_paper  # pylint: disable=g-import-not-at-top,import-error


class ReproducePaperTest(unittest.TestCase):

  def test_theorem55_python_checker(self):
    res = reproduce_paper.verify_theorem55_python(
        max_sim_k=400,
        min_win_k=33,
        max_win_k=398,
        max_eq51_k=397,
    )
    self.assertTrue(res.certificate_matches_simulation)
    self.assertEqual(res.windows_checked, 1464)
    self.assertEqual(res.windows_matching_two_pass, 1464)
    self.assertEqual(res.windows_matching_table5, 1464)
    self.assertTrue(res.eq51_holds_everywhere)
    self.assertTrue(res.all_passed)

    # Verify that a missing certificate file fails rather than passing silently.
    with tempfile.TemporaryDirectory() as tmpdir:
      missing_cert = pathlib.Path(tmpdir) / 'missing_kfwd_certificate.txt'
      res_missing = reproduce_paper.verify_theorem55_python(
          max_sim_k=40,
          min_win_k=33,
          max_win_k=38,
          max_eq51_k=37,
          cert_path=missing_cert,
      )
      self.assertFalse(res_missing.certificate_matches_simulation)
      self.assertFalse(res_missing.all_passed)

  def test_figure3_orbit_verification(self):
    with tempfile.TemporaryDirectory() as tmpdir:
      out_dir = pathlib.Path(tmpdir)
      res = reproduce_paper.verify_and_render_figure3(out_dir=out_dir)
      self.assertEqual(res.num_walls_on_shell_2000, 17)
      self.assertEqual(res.walls_following_orbit_48_shells, 17)
      self.assertTrue(res.window_144_exact_match)
      self.assertTrue(res.all_passed)
      fig3 = out_dir / 'figure_03_prop43_orbit.svg'
      self.assertTrue(fig3.exists())
      fig3_text = fig3.read_text(encoding='utf-8')
      ET.fromstring(fig3_text)
      self.assertIn('(a) Simulation, shells 2,000\u20132,047<', fig3_text)
      self.assertIn('font-size="24"', fig3_text)

  def test_figure10_from_survey_report(self):
    survey = '\n'.join([
        'Dimension Survey (seeds 201..201, 3/seed, total=3):',
        (
            'PIECE seed=201 dup=0 d_outer=1.320000 d_inner=1.410000'
            ' n=10,20,30,40 red=1 P={(1, 2)}'
        ),
        (
            'PIECE seed=201 dup=0 d_outer=1.500000 d_inner=1.600000'
            ' n=10,12,14,16 red=1 P={(1, 3)}'
        ),
        (
            'PIECE seed=201 dup=0 d_outer=1.990000 d_inner=1.950000'
            ' n=10,20,30,40 red=0 P={(2, 4)}'
        ),
    ])
    with tempfile.TemporaryDirectory() as tmpdir:
      fig10 = pathlib.Path(tmpdir) / 'figure_10_dim_histogram.svg'
      reproduce_paper.generate_figure10_svg(fig10, survey)
      text = fig10.read_text(encoding='utf-8')
      ET.fromstring(text)
      self.assertIn('all 3 random pieces', text)
      self.assertIn('sampled shell (2)', text)

  def test_figure1_and_figure4_generation(self):
    with tempfile.TemporaryDirectory() as tmpdir:
      out_dir = pathlib.Path(tmpdir)
      fig1 = out_dir / 'figure_01_heading_frame.svg'
      fig4 = out_dir / 'figure_04_idealized_spirals.svg'
      fig10 = out_dir / 'figure_10_dim_histogram.svg'
      reproduce_paper.generate_figure1_svg(fig1)
      reproduce_paper.generate_figure4_svg(fig4)
      reproduce_paper.generate_figure10_svg(fig10)
      self.assertTrue(fig1.exists())
      self.assertTrue(fig4.exists())
      self.assertTrue(fig10.exists())
      fig1_text = fig1.read_text(encoding='utf-8')
      fig4_text = fig4.read_text(encoding='utf-8')
      fig10_text = fig10.read_text(encoding='utf-8')
      # Figure 1 must not have an embedded figure title
      self.assertNotIn('Figure 1:', fig1_text)
      self.assertIn('u = Up<tspan x="0" dy="20">(East side)</tspan>', fig1_text)
      # The South example piece sits at (0, -4) (cell size 26).
      self.assertIn('x="-11" y="93" width="22"', fig1_text)
      self.assertIn('>s = 1</text>', fig4_text)
      self.assertIn('>walls parallel to the diagonals</text>', fig4_text)
      self.assertNotIn('|s|', fig4_text)
      # λ₀ with a lowered "0" in the title font (no U+2080, see the
      # generator).
      self.assertIn(
          'λ<tspan dy="5" font-size="13">0</tspan><tspan dy="-5"> = 5/2',
          fig4_text,
      )
      self.assertNotIn('₀', fig4_text)
      # Neutral wall colours only (no red or blue).
      self.assertNotIn('#2563eb', fig4_text)
      self.assertNotIn('#e12d39', fig4_text)
      self.assertIn('all 1,280 random pieces', fig10_text)
      self.assertIn('(fit over 500 ≤ r &lt; 4,000)<', fig10_text)
      self.assertIn(
          'intermediate on both windows, run count growing at every sampled'
          ' shell (100)',
          fig10_text,
      )
      # All SVGs must be well-formed XML
      ET.fromstring(fig1_text)
      ET.fromstring(fig10_text)
      root4 = ET.fromstring(fig4_text)
      ns = {'svg': 'http://www.w3.org/2000/svg'}
      groups = root4.findall('svg:g', ns)
      self.assertEqual(len(groups), 3)
      # Panel 0 (s = 0): 8 wall segments starting on a diagonal (|x1| == |y1| ==
      # 28) and staying inside one sector (never crossing from -110 to +110).
      s0_walls = [
          el
          for el in groups[0].findall('svg:line', ns)
          if el.attrib.get('stroke') in reproduce_paper.FIG4_WALL_COLORS
      ]
      self.assertEqual(len(s0_walls), 8)
      for el in s0_walls:
        x1 = float(el.attrib['x1'])
        y1 = float(el.attrib['y1'])
        x2 = float(el.attrib['x2'])
        y2 = float(el.attrib['y2'])
        self.assertAlmostEqual(abs(x1), 28.0)
        self.assertAlmostEqual(abs(y1), 28.0)
        self.assertLess(max(abs(x2 - x1), abs(y2 - y1)), 100.0)
      # Panel 1 (|s| = 1): 4 wall segments parallel to a diagonal (|dx| == |dy|)
      # and at constant non-zero distance from the leading diagonal.
      s1_walls = [
          el
          for el in groups[1].findall('svg:line', ns)
          if el.attrib.get('stroke') in reproduce_paper.FIG4_WALL_COLORS
      ]
      self.assertEqual(len(s1_walls), 4)
      for el in s1_walls:
        x1 = float(el.attrib['x1'])
        y1 = float(el.attrib['y1'])
        x2 = float(el.attrib['x2'])
        y2 = float(el.attrib['y2'])
        self.assertAlmostEqual(abs(x2 - x1), abs(y2 - y1))
        self.assertAlmostEqual(abs(abs(x2) - abs(y2)), 24.0)
      # Panel 2 (s = 7/3, lambda = 5/2): 2 polygonal spiral arms whose
      # unclipped consecutive segments make counter-clockwise turns and scale
      # in length by 5/2 = 2.5 per quarter turn.
      s73_spirals = [
          el
          for el in groups[2].findall('svg:polyline', ns)
          if el.attrib.get('stroke') in reproduce_paper.FIG4_WALL_COLORS
      ]
      self.assertEqual(len(s73_spirals), 2)
      for el in s73_spirals:
        pts = [
            tuple(float(v) for v in pair.split(','))
            for pair in el.attrib['points'].split()
        ]
        self.assertGreaterEqual(len(pts), 4)
        segs = [
            (pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1])
            for i in range(len(pts) - 1)
        ]
        # First 3 segments (before clipping at r = 108) scale by 5/2 and turn
        # counter-clockwise (cross = dx0 * dy1 - dy0 * dx1 < 0 in SVG y-down):
        for i in range(2):
          len0 = math.hypot(segs[i][0], segs[i][1])
          len1 = math.hypot(segs[i + 1][0], segs[i + 1][1])
          self.assertAlmostEqual(len1 / len0, 2.5, places=2)
          cross = segs[i][0] * segs[i + 1][1] - segs[i][1] * segs[i + 1][0]
          self.assertLess(cross, 0.0)

  def test_reproduction_commands_catalog(self):
    expected_tables = [
        'Table 1',
        'Table 2',
        'Table 3',
        'Table 4',
        'Table 5',
        'Table 6',
        'Table 7',
        'Table 8',
        'Table A.1',
        'Table A.2',
        'Table B.1',
        'Table B.2',
        'Table S1',
        'Table S2',
        'Table S3',
        'Table S4',
        'Table S5',
        'Table S6',
        'Section 3.2',
        'Section 5.4',
        'Section 6.2 (quarter turn)',
        'Remark A.5',
        'Conjecture 7.2',
        'Table S7',
        'Corollary 5.2',
        'Section 6.2',
        'Section 6.3',
        'Section 6.4',
        'Section 2.5',
        'Section 5.1',
        'Section S1',
        'Section S2',
        'Corollary 5.6(d)',
    ]
    for t in expected_tables:
      self.assertIn(t, reproduce_paper.PAPER_REPRODUCTION_COMMANDS)
    # Labels follow the paper's current numbering; the initial terms are
    # Table S7 (§S10), no longer a continuation of Table 1.
    self.assertNotIn(
        'Table 1 (continued)', reproduce_paper.PAPER_REPRODUCTION_COMMANDS
    )
    self.assertIn(
        '--mode=quarter_turn',
        ' '.join(reproduce_paper.PAPER_REPRODUCTION_COMMANDS['Table S6']),
    )
    for cmd in reproduce_paper.PAPER_REPRODUCTION_COMMANDS['Section 6.4']:
      if '--origin_seed=1' in cmd or '--preset=custom' in cmd:
        self.assertIn('--max_k=400000', cmd)
    for fig_num in range(1, 14):
      self.assertIn(
          f'Figure {fig_num}', reproduce_paper.PAPER_REPRODUCTION_COMMANDS
      )

    valid_proof_flags = {
        '--mode',
        '--cert_path',
        '--max_k',
        '--offsets',
        '--branch_undecided',
        '--config',
        '--k0',
    }
    valid_proof_modes = {
        'all',
        'verify_kfwd',
        'write_kfwd_cert',
        'verify_kin',
        'verify_cor52',
        'check_orbit_walls',
        'check_balance_cells',
        'check_outgoing_windows',
        'search_thm61',
        'front_solver',
        'monotone_speed',
        'problem74_tests',
        'check_corner_passages_free_seed',
        'check_kout_forward',
    }
    valid_fractal_flags = {
        '--mode',
        '--max_k',
        '--preset',
        '--offsets',
        '--offset_order',
        '--origin_seed',
        '--entry_heading_up',
        '--sample_shells',
        '--out_shells_csv',
        '--out_annuli_csv',
        '--crop_box',
        '--out_crop_ppm',
        '--track_slips',
        '--out_slips_csv',
        '--track_walls',
        '--out_walls_csv',
        '--out_episodes_csv',
        '--fit_exponents',
        '--analyze_p4_arcs',
        '--scan_scale_invariance',
        '--scan_r_min',
        '--scan_r_max',
        '--scan_lambda_min',
        '--scan_lambda_max',
        '--scan_lambda_step',
        '--scan_lambda0',
        '--check_diag_continuity',
        '--survey_type',
        '--seed_start',
        '--seed_end',
        '--count_per_seed',
        '--survey_lambda_grid',
        '--out_survey_txt',
        '--validate_only',
        '--survey_persistence_max_run_exp',
        '--scale_scoring',
        '--extra_fit_windows',
        '--num_terms',
        '--out_wall_events_csv',
        '--out_corners_csv',
    }
    valid_fractal_modes = {
        'stream',
        'verify_simulators',
        'check_locality',
        'check_crystals',
        'survey',
        'initial_terms',
    }
    valid_fractal_presets = {'fractal_spiral', 'knight_fwd', 'custom'}
    valid_survey_types = {'spiral', 'dim', 'staged'}
    valid_python_flags = {
        '--mode',
        '--max_k',
        '--cert_path',
        '--figure',
        '--out_dir',
        '--dim_survey_log',
        '--inputs',
        '--walls_csv',
        '--corners_csv',
        '--lookback',
        '--episodes_csv',
        '--slips_csv',
        '--shells_csv',
        '--k_lo',
        '--k_hi',
        '--blocks',
        '--ppm_dir',
        '--palette',
    }
    valid_python_modes = {
        'verify_a2',
        'verify_fig3',
        'figure',
        'list_commands',
        'all_fast',
        'table8',
        'sec64',
        'slipcompare',
        'quarter_turn',
        'p5_median',
        'compose',
    }
    for target, cmds in reproduce_paper.PAPER_REPRODUCTION_COMMANDS.items():
      for cmd in cmds:
        # Every printed command is valid shell (labels with ;() are quoted).
        syntax = subprocess.run(
            ['bash', '-n', '-c', cmd],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            syntax.returncode, 0, f'bash -n fails in {target}: {cmd}'
        )
        tokens = shlex.split(cmd)
        prog = tokens[0]
        flag_tokens = tokens[2:] if prog == 'python3' else tokens[1:]
        for tok in flag_tokens:
          self.assertTrue(tok.startswith('--'), f'Bad token {tok} in {target}')
          key, eq, val = tok.partition('=')
          self.assertEqual(eq, '=', f'Flag missing =value in {target}: {tok}')
          self.assertTrue(val, f'Empty value for {key} in {target}: {cmd}')
          if prog.endswith('proof_front_analyzer'):
            self.assertIn(key, valid_proof_flags, f'In {target}: {cmd}')
            if key == '--mode':
              self.assertIn(val, valid_proof_modes, f'In {target}: {cmd}')
              if val == 'verify_kfwd':
                self.assertIn(
                    '--cert_path=proofs_and_fronts/kfwd_certificate.txt',
                    tokens,
                    f'Missing --cert_path in {target}: {cmd}',
                )
          elif prog.endswith('fractal_band_analyzer'):
            self.assertIn(key, valid_fractal_flags, f'In {target}: {cmd}')
            if key == '--mode':
              self.assertIn(val, valid_fractal_modes, f'In {target}: {cmd}')
            elif key == '--preset':
              self.assertIn(val, valid_fractal_presets, f'In {target}: {cmd}')
            elif key == '--survey_type':
              self.assertIn(val, valid_survey_types, f'In {target}: {cmd}')
          elif prog == 'python3':
            self.assertIn(key, valid_python_flags, f'In {target}: {cmd}')
            if key == '--mode':
              self.assertIn(val, valid_python_modes, f'In {target}: {cmd}')

        # Also invoke the real CLI parser with --validate_only=1 on every
        # catalog command so parser/catalog drift is caught automatically:
        if prog == 'python3':
          rc = reproduce_paper.main(flag_tokens + ['--validate_only=1'])
          self.assertEqual(rc, 0, f'Python CLI validation failed for {cmd}')
        elif prog.endswith('proof_front_analyzer') or prog.endswith(
            'fractal_band_analyzer'
        ):
          bin_name = pathlib.Path(prog).name
          candidates = [
              pathlib.Path(prog),
              pathlib.Path(__file__).parent / bin_name,
              pathlib.Path(__file__).resolve().parent / bin_name,
              pathlib.Path(__file__).resolve().parent.parent / prog,
          ]
          bin_path = next((p for p in candidates if p.is_file()), None)
          self.assertIsNotNone(
              bin_path, f'Binary not found for validation: {prog}'
          )
          proc = subprocess.run(
              [str(bin_path)] + flag_tokens + ['--validate_only=1'],
              capture_output=True,
              text=True,
              check=False,
          )
          self.assertEqual(
              proc.returncode,
              0,
              f'CLI validation failed for {cmd}: {proc.stderr}',
          )

  def test_figure7_scans_use_uniform_lambda_grid(self):
    scans = [
        cmd
        for cmd in reproduce_paper.PAPER_REPRODUCTION_COMMANDS['Figure 7']
        if '--scan_scale_invariance=1' in cmd.split()
    ]
    self.assertEqual(len(scans), 6)
    for cmd in scans:
      tokens = cmd.split()
      self.assertIn('--scan_lambda_step=0.01', tokens, cmd)
      self.assertFalse(
          any(tok.startswith('--scan_lambda0=') for tok in tokens), cmd
      )

  def _fractal_binary(self) -> pathlib.Path:
    bin_path = reproduce_paper._find_or_build_cpp_binary(
        'fractal_analyzer', 'fractal_band_analyzer'
    )
    self.assertIsNotNone(bin_path, 'fractal_band_analyzer not found')
    assert bin_path is not None
    return bin_path

  def test_proof_front_analyzer_rejects_malformed_arguments(self):
    bin_path = reproduce_paper._find_or_build_cpp_binary(
        'proofs_and_fronts', 'proof_front_analyzer'
    )
    self.assertIsNotNone(bin_path, 'proof_front_analyzer not found')
    assert bin_path is not None
    for bad in (
        ['--max_k=50abc'],
        ['--max_k=-5'],
        ['--mode=monotone_speed', '--offsets=garbage'],
        ['--mode=no_such_mode'],
    ):
      proc = subprocess.run(
          [str(bin_path), '--validate_only=1'] + bad,
          capture_output=True,
          text=True,
          check=False,
      )
      self.assertEqual(proc.returncode, 2, bad)
    for ok in (
        ['--mode=check_outgoing_windows'],
        ['--mode=check_quiet_corners'],  # the name of earlier releases
        ['--mode=check_balance_cells'],
        ['--mode=check_seed_cells'],  # the name of earlier releases
        ['--mode=check_corner_passages_free_seed', '--hold_balance'],
        ['--mode=check_corner_passages_free_seed', '--hold_seed'],
        ['--mode', 'verify_kin', '--max_k', '1000'],  # --flag VALUE form
        ['--mode=monotone_speed', '--offsets=2:4,1:3,1:2,-4:-1'],
    ):
      proc = subprocess.run(
          [str(bin_path), '--validate_only=1'] + ok,
          capture_output=True,
          text=True,
          check=False,
      )
      self.assertEqual(proc.returncode, 0, ok)

  def test_band_preimage_scan_with_small_crop_exits_cleanly(self):
    # Regression test: the band-preimage scan used to read outside a crop
    # window smaller than max_k (SIGSEGV after the whole simulation).
    proc = subprocess.run(
        [
            str(self._fractal_binary()),
            '--preset=fractal_spiral',
            '--max_k=4000',
            '--crop_box=-3000,3000,-3000,3000',
            '--scan_scale_invariance=1',
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    self.assertEqual(proc.returncode, 0, proc.stderr)
    self.assertIn('Band preimage optima', proc.stdout)
    self.assertIn('[800, 1600): lambda', proc.stdout)
    self.assertNotIn('[1600, 3200): lambda', proc.stdout)

  def test_checkpoint_resume_reproduces_csvs_and_log(self):
    # P6 and row 2 of Table 7 (backward-moving walls), with tracking: a run
    # stopped at a checkpoint and resumed writes the same CSV files and the
    # same log as an uninterrupted run (apart from the elapsed time).
    binary = str(self._fractal_binary())
    outputs = ['shells', 'annuli', 'slips', 'walls', 'episodes', 'wall_events']
    for offsets in ('2:4,1:3,1:2,-4:-1', '-3:0,1:-3,1:-2,2:-4'):
      with tempfile.TemporaryDirectory() as tmp:
        tmp_path = pathlib.Path(tmp)

        def run(
            subdir: str, extra: list[str], tmp_path=tmp_path, offsets=offsets
        ):
          out_dir = tmp_path / subdir
          out_dir.mkdir(exist_ok=True)
          args = [
              binary,
              f'--offsets={offsets}',
              '--max_k=3000',
              '--track_slips=1',
              '--track_walls=1',
              '--fit_exponents=1',
          ] + [
              f'--out_{name}_csv={out_dir / (name + ".csv")}'
              for name in outputs
          ]
          return subprocess.run(
              args + extra, capture_output=True, text=True, check=False
          )

        full = run('full', [])
        self.assertEqual(full.returncode, 0, full.stderr)
        ckpt = [
            f'--checkpoint_path={tmp_path / "ckpt"}',
            '--checkpoint_every_shells=400',
        ]
        part = run('resumed', ckpt + ['--checkpoint_stop_after_shell=1500'])
        self.assertEqual(part.returncode, 3, part.stderr)
        resumed = run('resumed', ckpt + ['--resume=1'])
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        self.assertIn('resumed from', resumed.stderr)
        for name in outputs:
          a = (tmp_path / 'full' / f'{name}.csv').read_bytes()
          b = (tmp_path / 'resumed' / f'{name}.csv').read_bytes()
          self.assertEqual(a, b, f'{name}.csv differs for {offsets}')

        def normalize(log: str, subdir: str, tmp_path=tmp_path) -> str:
          log = log.replace(str(tmp_path / subdir), '<out>')
          return re.sub(r'Elapsed time = [0-9.]+ s', 'Elapsed time', log)

        self.assertEqual(
            normalize(full.stdout, 'full'),
            normalize(resumed.stdout, 'resumed'),
        )

  def test_table8_and_slipcompare_from_a_tracked_run(self):
    # P6 to 16,000 with tracking: Table 8 from the CSVs closes every window
    # (chk = 0) and agrees with the analyzer's own budget table.
    with tempfile.TemporaryDirectory() as tmp:
      t = pathlib.Path(tmp)
      proc = subprocess.run(
          [
              str(self._fractal_binary()),
              '--preset=fractal_spiral',
              '--max_k=16000',
              '--track_slips=1',
              '--track_walls=1',
              f'--out_walls_csv={t / "w.csv"}',
              f'--out_episodes_csv={t / "e.csv"}',
              f'--out_slips_csv={t / "s.csv"}',
              f'--out_corners_csv={t / "c.csv"}',
          ],
          capture_output=True,
          text=True,
          check=True,
      )
      # §6.4/§S6 statistics from the corners CSV: L = 8 reproduces the walls
      # CSV's corner_births (compute_sec63 checks it), a longer look-back
      # finds fewer births, and the quiet-shell share of dN is consistent.
      sec = reproduce_paper.compute_sec63(
          reproduce_paper.read_walls_csv(t / 'w.csv'),
          reproduce_paper.read_corners_csv(t / 'c.csv'),
          reproduce_paper.read_episodes_csv(t / 'e.csv'),
          (8, 20),
      )
      for r in sec:
        self.assertLessEqual(r.births_all[20], r.births_all[8])
        self.assertEqual(r.d_n_ep + r.d_n_q, r.d_n)
      sec_text = reproduce_paper.format_sec63(sec, 'P6')
      self.assertIn('births in ep. (L = 20)', sec_text)
      self.assertIn('Net entries in ep. (all walls matched)', sec_text)
      self.assertNotIn('EmitEp', sec_text)
      rows = reproduce_paper.compute_table8(
          reproduce_paper.read_walls_csv(t / 'w.csv'),
          reproduce_paper.read_episodes_csv(t / 'e.csv'),
          corners=reproduce_paper.read_corners_csv(t / 'c.csv'),
      )
      # Births in ep. (20-shell look-back) agrees with sec64's L = 20 column.
      for r, srow in zip(rows, sec):
        self.assertEqual(r.corner_births_l20, srow.births_all[20])
        self.assertEqual(r.corner_births_l20_ep, srow.births_ep[20])
      self.assertEqual(
          [(r.k_lo, r.k_hi) for r in rows],
          [
              (10, 1000),
              (1000, 2500),
              (2500, 6250),
              (6250, 15625),
              (15625, 16000),
          ],
      )
      for r in rows:
        self.assertEqual(r.check, 0)
        label = f'({r.k_lo}, {r.k_hi}]'
        line = next(
            ln
            for ln in proc.stdout.splitlines()
            if ln.strip().startswith(label)
        )
        cells = [c.strip() for c in line.split('|')]
        self.assertEqual(int(cells[1]), r.n_end)
        self.assertEqual(int(cells[2]), r.d_n)
        self.assertEqual(int(cells[3]), r.sigma_end)
        self.assertEqual(cells[5], f'{r.births_ep}/{r.births_q}')
        self.assertEqual(cells[6], f'{r.deaths_ep}/{r.deaths_q}')
        self.assertEqual(cells[7], f'{r.corner_ep}/{r.corner_q}')
        self.assertEqual(cells[12], f'{r.exits_ep}/{r.exits_q}')
      self.assertEqual(rows[1].episode_starts, 15)
      self.assertAlmostEqual(rows[1].rate_sqrt_k, 0.398, places=3)
      text = reproduce_paper.format_table8(rows, 'P6')
      self.assertIn('| Net entries in ep. |', text)
      self.assertNotIn('EmitEp', text)
      self.assertIn('| Births in ep. | Births in ep. (L = 8) |', text)
      cmp = reproduce_paper.compare_slip_definitions(t / 's.csv')
      self.assertEqual(cmp.def2_only_before, [185])
      self.assertEqual(cmp.def2_only_other, [])
      self.assertEqual(cmp.def1_only, [])

  def test_quarter_turn_factor_on_a_power_law(self):
    # I(k) = round(k^0.32): the factor per quarter turn is 2.5^0.32 and the
    # dimension 1.32.
    with tempfile.TemporaryDirectory() as tmp:
      path = pathlib.Path(tmp) / 'w.csv'
      lines = ['k,interior_walls,total_runs']
      for k in range(10, 250001):
        lines.append(f'{k},{round(1000 * k**0.32)},1')
      path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
      q = reproduce_paper.quarter_turn_factor(
          reproduce_paper.read_walls_csv(path), 16000, 96000, 2.5, 8
      )
      self.assertAlmostEqual(q.factor, 2.5**0.32, places=3)
      self.assertAlmostEqual(q.dimension, 1.32, places=3)
      self.assertAlmostEqual(q.ols_factor, 2.5**0.32, places=3)
      self.assertLess(q.block_se, 1e-3)
      with self.assertRaises(ValueError):
        reproduce_paper.quarter_turn_factor(
            reproduce_paper.read_walls_csv(path), 16000, 110000
        )

  def test_p5_median_from_csv_and_window_edges(self):
    with tempfile.TemporaryDirectory() as tmp:
      path = pathlib.Path(tmp) / 'shells.csv'
      rows = ['k,total_runs'] + [f'{k},{k % 7}' for k in range(24000, 26001)]
      path.write_text('\n'.join(rows) + '\n', encoding='utf-8')
      med, mx, n = reproduce_paper.p5_median(path)
      self.assertEqual((med, mx, n), (3, 6, 1201))
    self.assertEqual(
        reproduce_paper.wall_budget_window_edges(10**7)[-4:],
        [1525878, 3814697, 9536743, 10**7],
    )
    self.assertEqual(
        reproduce_paper.wall_budget_window_edges(10**6),
        [10, 1000, 2500, 6250, 15625, 39062, 97656, 244140, 610351, 10**6],
    )

  def test_png_encoder_and_figure_svgs(self):
    import zlib  # pylint: disable=g-import-not-at-top

    rgb = bytes([1, 2, 3, 4, 5, 6]) * 3
    png = reproduce_paper.encode_png(2, 3, rgb)
    self.assertTrue(png.startswith(b'\x89PNG\r\n\x1a\n'))
    idat = png[png.index(b'IDAT') + 4 : png.index(b'IEND') - 8]
    self.assertEqual(
        zlib.decompress(idat),
        b''.join(b'\x00' + rgb[6 * y : 6 * y + 6] for y in range(3)),
    )
    with tempfile.TemporaryDirectory() as tmp:
      t = pathlib.Path(tmp)
      (t / 'a_annuli.csv').write_text(
          'r_min,r_max,complete,wall_2d_pct\n'
          + ''.join(
              f'{25 * 2**j},{50 * 2**j},1,{10.0 / 2**(0.7 * j)}\n'
              for j in range(10)
          ),
          encoding='utf-8',
      )
      (t / 'a_shells.csv').write_text(
          'k,total_runs\n'
          + ''.join(f'{k},{int(k**0.3)}\n' for k in range(50, 13000, 37)),
          encoding='utf-8',
      )
      (t / 'a_walls.csv').write_text(
          'k,total_runs,is_slip\n'
          + ''.join(
              f'{k},{int(k**0.3)},{int(k % 9 == 0)}\n' for k in range(10, 20001)
          ),
          encoding='utf-8',
      )
      (t / 'a_episodes.csv').write_text(
          'episode_index,k_start,k_end\n'
          + ''.join(
              f'{i},{k},{k}\n' for i, k in enumerate(range(18, 20001, 90))
          ),
          encoding='utf-8',
      )
      inputs = [('A', t / 'a')]
      f8 = reproduce_paper.generate_figure8_svg(t / 'f8.svg', inputs)
      # Annulus [100, 200) (w = 10 / 2^1.4 %) is the first one, plotted at
      # 100 sqrt(2) = 141.
      self.assertIn('A: 141:3.789%', f8)
      self.assertNotIn(' 35:', f8)
      f8_svg = (t / 'f8.svg').read_text(encoding='utf-8')
      # The guide slopes are written with a minus sign (U+2212).
      for guide in (
          'slope 0 (D = 2)',
          'slope \u22120.7 (D = 1.3)',
          'slope \u22121 (D = 1)',
      ):
        self.assertIn(guide, f8_svg)
      self.assertNotIn('slope -', f8_svg)
      pts = reproduce_paper.generate_figure12_svg(t / 'f12.svg', inputs)
      self.assertIn('local D', pts)
      f12_svg = (t / 'f12.svg').read_text(encoding='utf-8')
      sub = '<tspan baseline-shift="sub" font-size="70%">{}</tspan>'
      self.assertIn(
          '>2 + log' + sub.format('2') + '(w(r)/w(r/2))</text>', f12_svg
      )
      # Tick labels: on an axis that reaches 10^4, every power of ten is set
      # as 10 with a raised exponent; the percent axis of Figure 8 stays plain.
      sup = '10<tspan dy="-8" font-size="13">{}</tspan>'
      tick_fs = reproduce_paper._PLOT_TICK_FS

      def tick_labels(svg: str, anchor: str) -> list[str]:
        return re.findall(
            rf'font-size="{tick_fs}" text-anchor="{anchor}" [^>]*>(.*?)</text>',
            svg,
        )

      self.assertEqual(
          tick_labels(f8_svg, 'middle'), [sup.format(e) for e in (2, 3, 4, 5)]
      )
      self.assertEqual(
          tick_labels(f8_svg, 'end'), ['0.1', '1', '10', '100']
      )
      self.assertEqual(
          tick_labels(f12_svg, 'middle')[:3], [sup.format(e) for e in (2, 3, 4)]
      )
      # Knight names in the legend get real subscripts, and every curve its
      # own marker shape; the text output keeps the plain labels.
      f8k = reproduce_paper.generate_figure8_svg(
          t / 'f8k.svg',
          reproduce_paper._parse_inputs(
              f'Kout_(II)={t / "a"},Kfwd_(I)={t / "a"},P6={t / "a"}'
          ),
      )
      self.assertIn('Kout (II): 141:', f8k)
      f8k_svg = (t / 'f8k.svg').read_text(encoding='utf-8')
      self.assertIn('>K' + sub.format('out') + ' (II)</text>', f8k_svg)
      self.assertIn('>K' + sub.format('fwd') + ' (I)</text>', f8k_svg)
      self.assertNotIn('Kout', f8k_svg)
      self.assertIn('<circle ', f8k_svg)
      self.assertIn('width="6" height="6"', f8k_svg)
      self.assertIn('<polygon ', f8k_svg)
      # P6 under the seed (0, 1) is drawn in the bottom panel only.
      inputs13 = reproduce_paper._parse_inputs(
          f'P6={t / "a"},P6;_seed_(0;1)={t / "a"}'
      )
      self.assertEqual([lab for lab, _ in inputs13], ['P6', 'P6, seed (0, 1)'])
      rates = reproduce_paper.generate_figure13_svg(t / 'f13.svg', inputs13)
      self.assertIn('rate', rates)
      f13_svg = (t / 'f13.svg').read_text(encoding='utf-8')
      n_runs = 'N<tspan baseline-shift="sub" font-size="70%">runs</tspan>'
      self.assertIn(f'{n_runs}(k), P6<', f13_svg)
      self.assertNotIn(f'{n_runs}(k), P6, seed', f13_svg)
      # No raw TeX-like sub- or superscripts in any text of the plots.
      for name in ('f8.svg', 'f12.svg', 'f13.svg'):
        root = ET.parse(t / name).getroot()
        for el in root.iter('{http://www.w3.org/2000/svg}text'):
          text = ''.join(el.itertext())
          self.assertNotIn('_', text, name)
          self.assertNotIn('^', text, name)
      self.assertIn('>P6, seed (0, 1)<', f13_svg)
      # Distinct marker shapes: circles for the first series, squares for the
      # second (bottom panel of Figure 13).
      self.assertIn('<circle ', f13_svg)
      self.assertIn('width="6" height="6"', f13_svg)
      pts2 = reproduce_paper.generate_figure12_svg(
          t / 'f12b.svg', [('A', t / 'a'), ('B', t / 'a')]
      )
      self.assertIn('B: local D', pts2)
      f12b_svg = (t / 'f12b.svg').read_text(encoding='utf-8')
      self.assertIn('<circle ', f12b_svg)
      self.assertIn('width="6" height="6"', f12b_svg)
      for name in ('f8.svg', 'f12.svg', 'f13.svg'):
        root = ET.parse(t / name).getroot()
        # The canvas ends just after the legend (no wide empty margin; the
        # longest legend label here is "slope −0.7 (D = 1.3)").
        self.assertLess(int(root.attrib['width']), 1100, name)
      self.assertIn('Σ(k)', f13_svg)
      # The CVD-safe palette maps the analyzer's three board colors.
      self.assertEqual(
          reproduce_paper.recolor_rgb(
              bytes([15, 23, 42, 235, 35, 40, 180, 188, 198, 1, 2, 3]), 'cvd'
          ),
          bytes([0, 0, 0, 0xD5, 0x5E, 0, 0xEB, 0xEB, 0xEB, 1, 2, 3]),
      )
      # The paper palette (the compose default): Black #000000, Red #E61E1E.
      self.assertEqual(
          reproduce_paper.recolor_rgb(
              bytes([15, 23, 42, 235, 35, 40, 180, 188, 198]), 'paper'
          ),
          bytes([0, 0, 0, 0xE6, 0x1E, 0x1E, 180, 188, 198]),
      )
      self.assertEqual(
          reproduce_paper.recolor_rgb(bytes([15, 23, 42, 1, 2, 3]), 'paper'),
          bytes([0, 0, 0, 1, 2, 3]),
      )
      # Block averaging: a 3 x 3 board (B R G / B B B / R R R) in 2 x 2
      # blocks mixes the palette colors in the proportions of each block.
      blk, red, gry = (15, 23, 42), (235, 35, 40), (180, 188, 198)
      board = [blk, red, gry, blk, blk, blk, red, red, red]
      board_rgb = b''.join(bytes(px) for px in board)
      w3, h3, avg = reproduce_paper.block_average_rgb(
          3, 3, board_rgb, 2, 'paper'
      )
      self.assertEqual((w3, h3), (2, 2))
      # Block (0, 0): 3 Black, 1 Red -> red channel (0xE6 + 2) // 4 = 58.
      self.assertEqual(tuple(avg[0:3]), (58, 8, 8))
      # Block (0, 1): 1 gray, 1 Black.
      self.assertEqual(tuple(avg[3:6]), (90, 94, 99))
      # Block (1, 1): a single Red cell.
      self.assertEqual(tuple(avg[9:12]), (0xE6, 0x1E, 0x1E))
      # With a preimage factor of 1 the image is the board turned by a
      # quarter turn: image point (X, Y) shows the cell (Y, -X).
      _, _, turned = reproduce_paper.block_average_rgb(
          3, 3, board_rgb, 1, 'analyzer', 1.0
      )
      grid = [tuple(turned[3 * i : 3 * i + 3]) for i in range(9)]
      # Image top-left (X, Y) = (-1, 1) shows cell (1, 1) = board top-right.
      self.assertEqual(grid[0], gry)
      # Image bottom-left (-1, -1) shows cell (-1, 1) = board top-left.
      self.assertEqual(grid[6], blk)
      with self.assertRaises(ValueError):
        reproduce_paper.block_average_rgb(1, 1, bytes([1, 2, 3]), 1, 'paper')
      # Decade ticks from 10^4 on are set with a raised exponent.
      self.assertIn('10<tspan dy="-8" font-size="13">', f13_svg)
      self.assertNotIn('10^', f13_svg)
      for panel in reproduce_paper.COMPOSITE_FIGURES['7']:
        self.assertIn('measured λ =', panel.caption)
      # The local dimension of w ~ r^-0.7 is 1.3.
      local_d, _ = reproduce_paper.figure12_points(t / 'a')
      for _, v in local_d:
        self.assertAlmostEqual(v, 1.3, places=6)

  def test_mode_names_of_earlier_releases_are_aliases(self):
    for old, new in (
        ('verify_a3', 'verify_a2'),
        ('verify_b5', 'verify_fig3'),
        ('sec63', 'sec64'),
    ):
      self.assertEqual(
          reproduce_paper.main([f'--mode={old}', '--validate_only=1']), 0
      )
      self.assertEqual(
          reproduce_paper.main([f'--mode={new}', '--validate_only=1']), 0
      )
    catalog = ' '.join(
        ' '.join(cmds)
        for cmds in reproduce_paper.PAPER_REPRODUCTION_COMMANDS.values()
    )
    for old in (
        '--mode=verify_a3',
        '--mode=verify_b5',
        '--mode=sec63',
        'check_quiet_corners',
        'check_seed_cells',
    ):
      self.assertNotIn(old, catalog)

  def test_round_half_away_matches_llround(self):
    for v, want in ((2.5, 3), (-2.5, -3), (0.5, 1), (1.49, 1), (-0.4, 0)):
      self.assertEqual(reproduce_paper._round_half_away(v), want, v)

  def test_figure7_sense_follows_sign_of_s(self):
    """Each Figure 7 caption's (ccw)/(cw) matches the sign of its s."""
    self.assertEqual(
        reproduce_paper.spiral_sense(fractions.Fraction(4, 3)), 'ccw'
    )
    self.assertEqual(
        reproduce_paper.spiral_sense(fractions.Fraction(-3, 2)), 'cw'
    )
    with self.assertRaises(ValueError):
      reproduce_paper.spiral_sense(fractions.Fraction(0))
    expected = {
        '(a)': ('4', 'ccw'),
        '(b)': ('−3', 'cw'),
        '(c)': ('5/2', 'ccw'),
        '(d)': ('−2', 'cw'),
        '(e)': ('−3/2', 'cw'),
        '(f)': ('4/3', 'ccw'),
    }
    panels = reproduce_paper.COMPOSITE_FIGURES['7']
    self.assertEqual([p.label for p in panels], list(expected))
    for panel in panels:
      s_str, sense = expected[panel.label]
      self.assertIn(f's = {s_str},', panel.caption)
      self.assertIn(f'({sense});', panel.caption)
      s_val = fractions.Fraction(s_str.replace('−', '-'))
      self.assertEqual(reproduce_paper.spiral_sense(s_val), sense)


if __name__ == '__main__':
  unittest.main()
