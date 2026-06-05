cmake_minimum_required(VERSION 3.20)
project(landing LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# ---------------------------------------------------------------------------
# Eigen (header-only). Prefer a system install, otherwise fetch it.
# ---------------------------------------------------------------------------
find_package(Eigen3 3.3 QUIET NO_MODULE)
if(NOT TARGET Eigen3::Eigen)
  include(FetchContent)
  FetchContent_Declare(
    eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
    GIT_SHALLOW TRUE)
  # We only need the headers; skip Eigen's own tests/build targets.
  set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
  set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
  set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(eigen)
endif()

# ---------------------------------------------------------------------------
# Core library
# ---------------------------------------------------------------------------
add_library(landing
  src/Heightfield.cpp
  src/Geometry.cpp
  src/Lp.cpp
  src/HeuristicSolver.cpp
  src/RobustSolver.cpp
  src/LandingSolver.cpp)
target_include_directories(landing PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(landing PUBLIC Eigen3::Eigen)
target_compile_options(landing PRIVATE -Wall -Wextra -Wpedantic)

# ---------------------------------------------------------------------------
# Demo app
# ---------------------------------------------------------------------------
add_executable(demo apps/demo.cpp)
target_link_libraries(demo PRIVATE landing)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
enable_testing()

function(add_landing_test name)
  add_executable(${name} tests/${name}.cpp)
  target_link_libraries(${name} PRIVATE landing)
  target_compile_options(${name} PRIVATE -Wall -Wextra)
  add_test(NAME ${name} COMMAND ${name})
endfunction()

add_landing_test(test_geometry)
add_landing_test(test_lp)
add_landing_test(test_landing_plane)
add_landing_test(test_landing_bowl)
