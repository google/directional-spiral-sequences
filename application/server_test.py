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

"""Unit tests for the directional spiral simulator and web server."""

import contextlib
from http import client
from http import server as http_server
import io
import pathlib
import re
import sys
import threading
from typing import Any
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import server  # pylint: disable=g-import-not-at-top,import-error


class ServerTest(unittest.TestCase):

  def test_symmetrical_knight_matches_oeis_a392177(self):
    # In OEIS A392177 the knight at the origin attacks like every other knight,
    # so a directional seed is needed; the symmetrical pattern makes all four
    # directions equivalent. (The default seed is the Null Seed A(0) = ∅.)
    black_seq, red_seq, gray_seq = server.simulate_directional_spiral(
        num_cells=140,
        base_offsets=server.SYMMETRICAL_KNIGHT_OFFSETS,
        origin_seed=server.DIR_UP,
    )

    expected_a392177_prefix = [
        0,
        2,
        5,
        9,
        11,
        15,
        20,
        21,
        30,
        31,
        36,
        40,
        42,
        47,
        48,
        50,
        56,
        61,
        65,
        67,
        69,
        70,
        71,
        75,
        76,
        81,
        83,
        85,
        87,
        89,
        93,
        99,
        109,
        110,
        111,
        112,
        116,
        117,
        126,
        132,
        133,
    ]
    self.assertEqual(black_seq[:41], expected_a392177_prefix)
    self.assertEqual(red_seq[:6], [1, 3, 4, 6, 10, 12])
    self.assertEqual(gray_seq[:2], [7, 8])

  def test_forward_knight_null_seed_first_terms(self):
    # Ground truth computed by a standalone brute-force simulator written from
    # the paper's definitions (also the anchor of the C++ tests): colours of
    # spiral cells 0..59 for the forward knight K_fwd = {(-1,2), (1,2), (-2,1),
    # (2,1)} as (Δright, Δfwd), under the Null Seed A(0) = ∅.
    expected = 'BRBRBRRBRBBRRBRBRR.BRB.R.RRR.BRB....BBB.RRBRBRBR.BBB..RRBRBR'
    fwd_knight = [(-2, -1), (-2, 1), (-1, -2), (-1, 2)]
    for call in (
        lambda: server.simulate_directional_spiral(
            num_cells=60, base_offsets=fwd_knight
        ),
        lambda: server.simulate_directional_spiral(
            num_cells=60, base_offsets=fwd_knight, origin_seed=None
        ),
        lambda: server.simulate_directional_spiral(
            num_cells=60, base_offsets=fwd_knight, origin_seed=server.DIR_NULL
        ),
    ):
      black_seq, red_seq, gray_seq = call()
      colours = ['.'] * 60
      for n in black_seq:
        colours[n] = 'B'
      for n in red_seq:
        colours[n] = 'R'
      self.assertEqual(''.join(colours), expected)
      self.assertEqual(gray_seq, [n for n in range(60) if expected[n] == '.'])

  def test_multicolor_four_players_partition(self):
    player_seqs, gray_seq = server.simulate_multicolor_directional_spiral(
        num_cells=80,
        base_offsets=server.SYMMETRICAL_KNIGHT_OFFSETS,
        num_players=4,
    )
    self.assertEqual(len(player_seqs), 4)
    # First 4 cells (0, 1, 2, 3) have no mutually attacking knights among them:
    # (0,0), (1,0), (1,1), (0,1) are all within a 2x2 square.
    self.assertEqual(player_seqs[0][0], 0)
    self.assertEqual(player_seqs[1][0], 1)
    self.assertEqual(player_seqs[2][0], 2)
    self.assertEqual(player_seqs[3][0], 3)
    all_classified = (
        set(player_seqs[0])
        | set(player_seqs[1])
        | set(player_seqs[2])
        | set(player_seqs[3])
        | set(gray_seq)
    )
    self.assertEqual(all_classified, set(range(80)))

  def test_origin_null_seed_a0_empty(self):
    # With Null Seed A(0) = ∅ (origin_seed=None), the origin piece at index 0
    # casts no directional attacks, so cell 11 at (+2, +1) is not attacked by 0.
    fwd_knight = [(-2, -1), (-2, 1), (-1, -2), (-1, 2)]
    black_null, red_null, _ = server.simulate_directional_spiral(
        num_cells=40,
        base_offsets=fwd_knight,
        origin_seed=None,
    )
    black_up, red_up, _ = server.simulate_directional_spiral(
        num_cells=40,
        base_offsets=fwd_knight,
        origin_seed=server.DIR_UP,
    )
    self.assertNotEqual((black_null, red_null), (black_up, red_up))

  def test_load_index_html_contains_9x9_grid_and_multicolor_ui(self):
    html_bytes = server.load_index_html()
    html_text = html_bytes.decode('utf-8')
    self.assertIn('Directional Chess Spiral Renderer', html_text)
    self.assertIn('pattern-grid-9x9', html_text)
    self.assertIn('select-num-colors', html_text)
    self.assertIn('select-origin-seed', html_text)
    self.assertIn('value="2501"', html_text)
    self.assertIn('value="5001"', html_text)
    self.assertIn('value="10001"', html_text)
    self.assertIn('value="25001"', html_text)
    self.assertIn('value="50001"', html_text)
    # The page is self-contained: no external scripts, stylesheets, fonts or
    # images. The only URL is the license link in the header comment.
    self.assertNotIn('cdn.tailwindcss.com', html_text)
    self.assertNotIn('gstatic.com', html_text)
    self.assertEqual(
        re.findall(r'(?:https?:)?//[A-Za-z0-9.-]+\.[a-z]{2,}', html_text),
        ['https://www.apache.org'],
    )
    self.assertNotRegex(html_text, r'<script[^>]*\ssrc=')
    self.assertNotRegex(html_text, r'<link[^>]*rel="stylesheet"')
    self.assertNotIn('@import', html_text)
    self.assertIn("default-src 'none'", html_text)

  def _paper_presets(self):
    """Returns {id: [(right, fwd), ...]} for the fromPaper(...) presets."""
    html_text = server.load_index_html().decode('utf-8')
    presets = {}
    for m in re.finditer(
        r'^\s*(\w+): fromPaper\((\[.*\])\),$', html_text, re.M
    ):
      pairs = re.findall(r'\[(-?\d+), (-?\d+)\]', m.group(2))
      presets[m.group(1)] = [(int(a), int(b)) for a, b in pairs]
    return presets

  def test_paper_presets_match_the_paper(self):
    # Pieces of the paper (Table 1) as (Δright, Δfwd).
    expected = {
        'p6': {(2, 4), (1, 3), (1, 2), (-4, -1)},
        'k_in': {(-1, -2), (-1, 2), (-2, -1), (-2, 1)},
        'p1': {
            (1, 3),
            (1, 2),
            (-2, 1),
            (3, 0),
            (3, -1),
            (3, -2),
            (-3, -3),
            (1, -3),
        },
        'p2': {(1, 4), (-2, 3), (1, 3), (-3, 2), (-2, 1), (-2, -4)},
        'p3': {(0, -2), (1, -2), (-4, -3), (1, -3), (3, -4)},
        'p4': {(-3, 4), (1, 0), (1, -3), (-2, -4)},
        'p5': {
            (4, 4),
            (1, 3),
            (-4, 2),
            (-1, 0),
            (4, 0),
            (-1, -2),
            (3, -2),
            (-2, -3),
            (1, -3),
        },
    }
    presets = self._paper_presets()
    self.assertEqual({k: set(v) for k, v in presets.items()}, expected)
    html_text = server.load_index_html().decode('utf-8')
    # P6 is the first button and the preset applied on load.
    buttons = re.findall(r'data-preset="(\w+)"', html_text)
    self.assertEqual(buttons[0], 'p6')
    self.assertIn("applyPreset('p6', false);", html_text)
    # K_out and K_fwd keep their editor encodings [dr, dc] = [-Δfwd, Δright].
    for name, paper in (
        ('knight_right', {(1, -2), (1, 2), (2, -1), (2, 1)}),
        ('knight_fwd', {(-1, 2), (1, 2), (-2, 1), (2, 1)}),
    ):
      m = re.search(name + r': \[(.*?)\]\s*\]', html_text, re.S)
      assert m is not None, name
      pairs = re.findall(r'\[(-?\d+), (-?\d+)', m.group(1) + ']')
      self.assertEqual({(int(dc), -int(dr)) for dr, dc in pairs}, paper, name)

  def test_p6_preset_null_seed_first_terms(self):
    # Colours of spiral cells 0..79 for P6 under the Null Seed, taken from the
    # C++ analyzer (fractal_band_analyzer --preset=fractal_spiral
    # --origin_seed=4 --crop_box=-8,8,-8,8 --out_crop_ppm=...). The offsets are
    # read from index.html and converted with the page's own rule
    # [dr, dc] = [-Δfwd, Δright], so this checks the preset end to end.
    expected = (
        'BRBRBRBRBRBRBRBRRBRBRRRBR..BRB.BRBR...BBB...RBRR...RBBB...BR.....'
        'RBRBBBB..BRRR..'
    )
    p6 = self._paper_presets()['p6']
    black_seq, red_seq, _ = server.simulate_directional_spiral(
        num_cells=80, base_offsets=[(-fwd, right) for right, fwd in p6]
    )
    colours = ['.'] * 80
    for n in black_seq:
      colours[n] = 'B'
    for n in red_seq:
      colours[n] = 'R'
    self.assertEqual(''.join(colours), expected)

  def test_http_handler_serves_only_the_page(self):
    class QuietHandler(server._SpiralRequestHandler):  # pylint: disable=protected-access

      def log_message(self, format: str, *args: Any) -> None:  # pylint: disable=redefined-builtin
        del format, args  # Keep the test output clean.

    httpd = http_server.ThreadingHTTPServer(('127.0.0.1', 0), QuietHandler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    try:
      port = httpd.server_address[1]
      page = server.load_index_html()
      for path, status in (
          ('/', 200),
          ('/index.html', 200),
          ('/directional_chess_spiral.html', 200),
          ('/?seed=null', 200),
          ('/index.html#p6', 200),
          ('/server.py', 404),
          ('/../server.py', 404),
          ('/index.html/../server.py', 404),
          ('/favicon.ico', 404),
      ):
        conn = client.HTTPConnection('127.0.0.1', port, timeout=10)
        conn.request('GET', path)
        resp = conn.getresponse()
        body = resp.read()
        conn.close()
        self.assertEqual(resp.status, status, path)
        if status == 200:
          self.assertEqual(body, page)
          self.assertIn(
              "default-src 'none'",
              resp.getheader('Content-Security-Policy') or '',
          )
    finally:
      httpd.shutdown()
      httpd.server_close()

  def test_parse_args_defaults_to_loopback(self):
    args = server.parse_args([])
    self.assertEqual(args.host, '127.0.0.1')
    self.assertEqual(args.port, 8080)
    args = server.parse_args(['--host=0.0.0.0', '--port=9000'])
    self.assertEqual(args.host, '0.0.0.0')
    self.assertEqual(args.port, 9000)
    # A mistyped flag is an error, not silently ignored.
    with self.assertRaises(SystemExit):
      with contextlib.redirect_stderr(io.StringIO()):
        server.parse_args(['--prot=1234'])
    self.assertEqual(server._SpiralRequestHandler.timeout, 30)  # pylint: disable=protected-access


if __name__ == '__main__':
  unittest.main()
