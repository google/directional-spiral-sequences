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

"""Web server and directional spiral simulator for OEIS A392177 variations."""

import argparse
from collections.abc import Sequence
from http import server
import logging
import pathlib
import socket
import sys
from urllib import parse

# Direction constants matching the counter-clockwise square spiral:
# 0: Right (+1, 0), 1: Up (0, +1), 2: Left (-1, 0), 3: Down (0, -1),
# 4: Null Seed A(0) = ∅ (no outgoing attacks at the origin).
DIR_RIGHT = 0
DIR_UP = 1
DIR_LEFT = 2
DIR_DOWN = 3
DIR_NULL = 4

SYMMETRICAL_KNIGHT_OFFSETS: tuple[tuple[int, int], ...] = (
    (-2, -1),
    (-2, 1),
    (-1, -2),
    (-1, 2),
    (1, -2),
    (1, 2),
    (2, -1),
    (2, 1),
)


def rotate_offset(
    row_delta: int,
    col_delta: int,
    direction: int,
    rotation_mode: str = 'heading',
) -> tuple[int, int]:
  """Rotates a grid offset (defined for UP movement) to a spiral direction.

  Args:
    row_delta: Row offset in the editor (negative is up/ahead).
    col_delta: Column offset in the editor (positive is right).
    direction: Spiral step direction (0=Right, 1=Up, 2=Left, 3=Down).
    rotation_mode: 'heading' rotates the pattern with the spiral heading (the
      paper's rule); 'fixed' keeps the editor orientation for every heading.

  Returns:
    A tuple (dx, dy) in Cartesian board coordinates (+x Right, +y Up).
  """
  up_x = col_delta
  up_y = -row_delta

  if rotation_mode == 'fixed':
    return (up_x, up_y)

  if direction == DIR_UP:
    return (up_x, up_y)
  if direction == DIR_LEFT:
    return (-up_y, up_x)
  if direction == DIR_DOWN:
    return (-up_x, -up_y)
  return (up_y, -up_x)


def simulate_multicolor_directional_spiral(
    num_cells: int,
    base_offsets: Sequence[tuple[int, int]],
    num_players: int = 2,
    rotation_mode: str = 'heading',
    origin_seed: int | None = None,
) -> tuple[list[list[int]], list[int]]:
  """Simulates an M-player (2 to 5 colors) directional piece placement spiral.

  Args:
    num_cells: Number of spiral cells (starting from index 0) to classify.
    base_offsets: Sequence of (row_delta, col_delta) attack offsets when moving
      Up.
    num_players: Number of alternating player colors (between 2 and 5).
    rotation_mode: Rotation rule ('heading' or 'fixed').
    origin_seed: Direction seed at n = 0 (DIR_RIGHT, DIR_UP, DIR_LEFT, DIR_DOWN,
      or None / DIR_NULL for the canonical Null Seed A(0) = ∅). The default is
      the Null Seed, as in the paper, the web UI and the C++ analyzer.

  Returns:
    A 2-tuple (player_sequences, gray_indices) where player_sequences[p] is the
    list of spiral indices in [0, num_cells) occupied by player p+1, and
    gray_indices is the list of unoccupied spiral indices in [0, num_cells).
  """
  if not 2 <= num_players <= 5:
    raise ValueError(f'num_players must be in [2, 5], got {num_players}.')

  sim_limit = max(num_cells * 2, num_cells + 500)
  coords: list[tuple[int, int]] = [(0, 0)]
  dir0 = DIR_NULL if origin_seed is None else origin_seed
  directions: list[int] = [dir0]
  coord_to_index: dict[tuple[int, int], int] = {(0, 0): 0}

  step_dx = (1, 0, -1, 0)
  step_dy = (0, 1, 0, -1)

  cur_x = 0
  cur_y = 0
  cur_dir = DIR_RIGHT
  run_length = 1

  while len(coords) < sim_limit:
    for _ in range(2):
      for _ in range(run_length):
        if len(coords) >= sim_limit:
          break
        cur_x += step_dx[cur_dir]
        cur_y += step_dy[cur_dir]
        coord_to_index[(cur_x, cur_y)] = len(coords)
        coords.append((cur_x, cur_y))
        directions.append(cur_dir)
      cur_dir = (cur_dir + 1) & 3
    run_length += 1

  rotated_by_dir: dict[int, list[tuple[int, int]]] = {DIR_NULL: []}
  for direction in (DIR_RIGHT, DIR_UP, DIR_LEFT, DIR_DOWN):
    dir_offsets: list[tuple[int, int]] = []
    for row_delta, col_delta in base_offsets:
      dir_offsets.append(
          rotate_offset(row_delta, col_delta, direction, rotation_mode)
      )
    rotated_by_dir[direction] = dir_offsets

  state = [0] * sim_limit
  attacked = [0] * sim_limit
  ptrs = [0] * num_players
  all_mask = (1 << num_players) - 1

  while any(p < num_cells for p in ptrs):
    any_placed = False
    for p in range(num_players):
      player_id = p + 1
      bit = 1 << p
      opp_mask = all_mask ^ bit
      ptr = ptrs[p]
      while ptr < sim_limit and (
          state[ptr] != 0 or (attacked[ptr] & opp_mask) != 0
      ):
        ptr += 1
      if ptr < sim_limit:
        state[ptr] = player_id
        px, py = coords[ptr]
        for dx, dy in rotated_by_dir[directions[ptr]]:
          target_idx = coord_to_index.get((px + dx, py + dy))
          if target_idx is not None:
            attacked[target_idx] |= bit
        ptr += 1
        any_placed = True
      ptrs[p] = ptr
    if not any_placed:
      break

  player_sequences: list[list[int]] = [[] for _ in range(num_players)]
  gray_indices: list[int] = []
  for idx in range(num_cells):
    st = state[idx]
    if st == 0:
      gray_indices.append(idx)
    else:
      player_sequences[st - 1].append(idx)

  return player_sequences, gray_indices


def simulate_directional_spiral(
    num_cells: int,
    base_offsets: Sequence[tuple[int, int]],
    rotation_mode: str = 'heading',
    origin_seed: int | None = None,
) -> tuple[list[int], list[int], list[int]]:
  """Simulates the 2-player Red and Black pieces placement along a spiral.

  The default `origin_seed=None` is the canonical Null Seed A(0) = ∅.
  """
  player_seqs, gray_indices = simulate_multicolor_directional_spiral(
      num_cells=num_cells,
      base_offsets=base_offsets,
      num_players=2,
      rotation_mode=rotation_mode,
      origin_seed=origin_seed,
  )
  return player_seqs[0], player_seqs[1], gray_indices


# The only paths served; everything else gets 404. Query strings and fragments
# are ignored, so http://127.0.0.1:8080/?x=1 serves the page as well.
SERVED_PATHS = frozenset({'/', '/index.html', '/directional_chess_spiral.html'})

# The page is self-contained (inline CSS and JavaScript, no external fonts,
# scripts or images); this policy makes the browser enforce that.
CONTENT_SECURITY_POLICY = (
    "default-src 'none'; script-src 'unsafe-inline'; "
    "style-src 'unsafe-inline'; img-src data: blob:"
)


def load_index_html() -> bytes:
  """Loads the bundled index.html file located alongside server.py."""
  index_path = pathlib.Path(__file__).parent / 'index.html'
  return index_path.read_bytes()


class _SpiralRequestHandler(server.BaseHTTPRequestHandler):
  """HTTP request handler serving the interactive spiral renderer page."""

  # Seconds a connection may stay idle, so that slow clients cannot pin the
  # server's threads.
  timeout = 30

  def do_GET(self) -> None:  # pylint: disable=invalid-name
    """Serves the main HTML application on the paths in SERVED_PATHS."""
    if parse.urlsplit(self.path).path in SERVED_PATHS:
      payload = load_index_html()
      self.send_response(200)
      self.send_header('Content-Type', 'text/html; charset=utf-8')
      self.send_header('Content-Length', str(len(payload)))
      self.send_header('Content-Security-Policy', CONTENT_SECURITY_POLICY)
      self.send_header('X-Content-Type-Options', 'nosniff')
      self.end_headers()
      self.wfile.write(payload)
      return

    self.send_error(404, 'File not found')


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
  """Parses command-line arguments for the web server."""
  parser = argparse.ArgumentParser(
      description='Serve the Directional Chess Spiral web application.'
  )
  parser.add_argument(
      '--host',
      default='127.0.0.1',
      help=(
          'Interface to bind (default: 127.0.0.1, i.e. reachable from this '
          'machine only; use 0.0.0.0 to accept connections from other hosts).'
      ),
  )
  parser.add_argument(
      '--port',
      type=int,
      default=8080,
      help='Port on which to serve the web application (default: 8080).',
  )
  return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> None:
  """Runs the HTTP server for the Directional Chess Spiral Renderer."""
  logging.basicConfig(level=logging.INFO)
  args = parse_args(argv)
  host = args.host
  port = args.port
  if host in ('', '0.0.0.0', '::'):
    display_host = socket.getfqdn() or 'localhost'
  else:
    display_host = host
  http_server = server.ThreadingHTTPServer((host, port), _SpiralRequestHandler)
  logging.info(
      'Serving Directional Chess Spiral Renderer at http://%s:%d/',
      display_host,
      port,
  )
  print(
      'Serving Directional Chess Spiral Renderer at'
      f' http://{display_host}:{port}/'
  )
  http_server.serve_forever()


if __name__ == '__main__':
  main(sys.argv[1:])
