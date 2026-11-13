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

cmake_minimum_required(VERSION 3.14)
project(proof_front_analyzer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Threads REQUIRED)

add_library(proof_front_analyzer_lib
  proof_front_analyzer_lib.cc
  proof_front_analyzer_lib.h
  ../fractal_analyzer/fractal_band_analyzer_lib.cc
  ../fractal_analyzer/fractal_band_analyzer_lib.h
)
target_link_libraries(proof_front_analyzer_lib PUBLIC Threads::Threads)

add_executable(proof_front_analyzer
  proof_front_analyzer.cc
)
target_link_libraries(proof_front_analyzer PRIVATE proof_front_analyzer_lib)

# The binaries look for kfwd_certificate.txt next to themselves first, so the
# certificate is copied into the build directory.
configure_file(kfwd_certificate.txt
  ${CMAKE_CURRENT_BINARY_DIR}/kfwd_certificate.txt COPYONLY)

enable_testing()
add_executable(proof_front_analyzer_test
  proof_front_analyzer_test.cc
)
target_link_libraries(proof_front_analyzer_test PRIVATE proof_front_analyzer_lib)
add_test(NAME proof_front_analyzer_test COMMAND proof_front_analyzer_test
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
