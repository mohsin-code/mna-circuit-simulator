cmake_minimum_required(VERSION 3.16)
project(mna_sim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Eigen: use the system/CMake package if present, otherwise look for the headers.
find_package(Eigen3 3.3 NO_MODULE QUIET)
if(NOT TARGET Eigen3::Eigen)
  find_path(EIGEN3_INCLUDE_DIR Eigen/Dense
    HINTS ENV EIGEN3_ROOT C:/Libraries/Eigen /usr/include/eigen3 /usr/local/include/eigen3 /opt/homebrew/include/eigen3)
  if(NOT EIGEN3_INCLUDE_DIR)
    message(FATAL_ERROR "Eigen not found. Install it (libeigen3-dev / brew install eigen) or pass -DEIGEN3_INCLUDE_DIR=<path>.")
  endif()
  add_library(Eigen3::Eigen INTERFACE IMPORTED)
  set_target_properties(Eigen3::Eigen PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${EIGEN3_INCLUDE_DIR}")
endif()

add_library(simcore STATIC
  src/netlist.cpp
  src/mna.cpp src/devices.cpp
  src/analysis_basic.cpp src/transient.cpp src/reduction.cpp src/stats.cpp
  src/report.cpp)
target_include_directories(simcore PUBLIC src)
target_link_libraries(simcore PUBLIC Eigen3::Eigen)

add_executable(sim src/main.cpp)
target_link_libraries(sim PRIVATE simcore)

enable_testing()
add_executable(test_sim tests/test_sim.cpp)
target_link_libraries(test_sim PRIVATE simcore)
add_test(NAME sim COMMAND test_sim)
