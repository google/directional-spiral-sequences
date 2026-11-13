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

CXX ?= g++
CXXFLAGS ?= -std=c++17 -O3 -Wall -Wextra -pedantic -pthread

.PHONY: all test clean

all: proof_front_analyzer proof_front_analyzer_test

proof_front_analyzer: proof_front_analyzer.cc proof_front_analyzer_lib.cc proof_front_analyzer_lib.h ../fractal_analyzer/fractal_band_analyzer_lib.cc ../fractal_analyzer/fractal_band_analyzer_lib.h
	$(CXX) $(CXXFLAGS) proof_front_analyzer.cc proof_front_analyzer_lib.cc ../fractal_analyzer/fractal_band_analyzer_lib.cc -o proof_front_analyzer

proof_front_analyzer_test: proof_front_analyzer_test.cc proof_front_analyzer_lib.cc proof_front_analyzer_lib.h ../fractal_analyzer/fractal_band_analyzer_lib.cc ../fractal_analyzer/fractal_band_analyzer_lib.h
	$(CXX) $(CXXFLAGS) proof_front_analyzer_test.cc proof_front_analyzer_lib.cc ../fractal_analyzer/fractal_band_analyzer_lib.cc -o proof_front_analyzer_test

test: proof_front_analyzer_test
	./proof_front_analyzer_test

clean:
	rm -f proof_front_analyzer proof_front_analyzer_test
