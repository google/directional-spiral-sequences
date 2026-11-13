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

PYTHON ?= python3 -B
PORT ?= 8080
OUT_DIR ?= /tmp/paper_figures

.PHONY: all build test run-server clean \
        verify-proofs verify-fronts verify-simulators \
        figures list-commands

all: build

build:
	$(MAKE) -C fractal_analyzer all
	$(MAKE) -C proofs_and_fronts all

# The Python tests run the C++ binaries, so they are built first.
test: build
	$(PYTHON) -m unittest discover -s application -p "*_test.py" -v
	$(PYTHON) -m unittest discover -s paper_tools -p "*_test.py" -v
	$(MAKE) -C fractal_analyzer test
	$(MAKE) -C proofs_and_fronts test

run-server:
	$(PYTHON) application/server.py --port=$(PORT)

verify-proofs: build
	./proofs_and_fronts/proof_front_analyzer --mode=verify_kfwd --cert_path=proofs_and_fronts/kfwd_certificate.txt --max_k=6000
	./proofs_and_fronts/proof_front_analyzer --mode=verify_kin --max_k=1000
	./proofs_and_fronts/proof_front_analyzer --mode=verify_cor52
	./proofs_and_fronts/proof_front_analyzer --mode=check_orbit_walls
	./proofs_and_fronts/proof_front_analyzer --mode=check_balance_cells
	./proofs_and_fronts/proof_front_analyzer --mode=check_outgoing_windows
	./proofs_and_fronts/proof_front_analyzer --mode=search_thm61
	$(PYTHON) paper_tools/reproduce_paper.py --mode=verify_a2

verify-fronts: build
	./proofs_and_fronts/proof_front_analyzer --mode=problem74_tests
	$(PYTHON) paper_tools/reproduce_paper.py --mode=verify_fig3 --out_dir=$(OUT_DIR)

verify-simulators: build
	./fractal_analyzer/fractal_band_analyzer --mode=verify_simulators --max_k=250
	./fractal_analyzer/fractal_band_analyzer --mode=check_locality
	./fractal_analyzer/fractal_band_analyzer --mode=check_crystals --max_k=3000

figures: build
	$(PYTHON) paper_tools/reproduce_paper.py --mode=figure --figure=all --out_dir=$(OUT_DIR)

list-commands:
	$(PYTHON) paper_tools/reproduce_paper.py --mode=list_commands

clean:
	$(MAKE) -C fractal_analyzer clean
	$(MAKE) -C proofs_and_fronts clean
	rm -rf application/__pycache__ paper_tools/__pycache__ __pycache__
