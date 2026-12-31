cmake_minimum_required(VERSION 3.25)

# libMesh's own compiler wrapper, unless one is named: it brings MPI.
if(NOT CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
  find_program(LIBMESH_CONFIG libmesh-config HINTS "$ENV{LIBMESH_DIR}/bin" REQUIRED)
  execute_process(COMMAND "${LIBMESH_CONFIG}" --cxx OUTPUT_VARIABLE cxx OUTPUT_STRIP_TRAILING_WHITESPACE)
  set(CMAKE_CXX_COMPILER "${cxx}" CACHE FILEPATH "C++ compiler")
endif()

project(meshgen LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
include(cmake/LibMesh.cmake)

add_library(meshgen STATIC src/analytic.C src/bodies.C src/case.C src/columns.C src/compare.C src/competitors.C src/faults.C src/field.C src/front.C src/generator.C
                           src/grid.C src/grow.C src/lines.C src/march.C src/mesh_file.C src/nonlinear.C src/outline.C src/panels.C src/recover.C src/shell.C src/slide.C src/spacing.C src/surface.C src/volume.C src/wall_distance.C)
target_include_directories(meshgen PUBLIC src)
target_link_libraries(meshgen PUBLIC libmesh)
target_compile_options(meshgen PUBLIC -Wall -Wextra -Wno-psabi)

foreach(app mesh_check mesh_distance mesh_same mesh_sample)
  add_executable(${app} apps/${app}.C)
  target_link_libraries(${app} PRIVATE meshgen)
endforeach()

enable_testing()
add_subdirectory(test/cxx)
add_subdirectory(experiments)
