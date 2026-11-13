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

cmake_minimum_required(VERSION 3.16)
project(fractal_band_analyzer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Threads REQUIRED)

add_library(fractal_band_analyzer_lib
  fractal_band_analyzer_lib.cc
  fractal_band_analyzer_lib.h
)
target_include_directories(fractal_band_analyzer_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(fractal_band_analyzer_lib PUBLIC Threads::Threads)

add_executable(fractal_band_analyzer
  fractal_band_analyzer.cc
)
target_link_libraries(fractal_band_analyzer PRIVATE fractal_band_analyzer_lib)

enable_testing()
add_executable(fractal_band_analyzer_test
  fractal_band_analyzer_test.cc
)
target_link_libraries(fractal_band_analyzer_test PRIVATE fractal_band_analyzer_lib)
add_test(NAME fractal_band_analyzer_test COMMAND fractal_band_analyzer_test)
