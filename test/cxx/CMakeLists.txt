find_program(NCDUMP ncdump REQUIRED HINTS "$ENV{LIBMESH_DIR}/bin") # the layout tests look at a file with it
find_program(MPIEXEC mpiexec REQUIRED HINTS "$ENV{LIBMESH_DIR}/bin")

foreach(name surface volume march grow mesh_file case faults field nonlinear front grid panels spacing lines competitors generator recover wall_distance)
  add_executable(test_${name} test_${name}.C)
  target_link_libraries(test_${name} PRIVATE meshgen)
  target_compile_definitions(test_${name} PRIVATE NCDUMP="${NCDUMP}" TEST_DATA="${PROJECT_SOURCE_DIR}/test/data")
endforeach()
foreach(name surface mesh_file case faults front grid panels recover spacing lines competitors)
  add_test(NAME ${name} COMMAND test_${name})
endforeach()
# The field's, the generator's and the wall distance's tests one group at a time, so that they run side by side
foreach(group "off-centre circles: errors at 24, 48, 96, 192 columns, and orders" "confocal ellipses: the same" "the circles' biquadratic drift, on more meshes" "straight edges" "corners: the direction's error in degrees at 48, 96, 192 columns" "linear and quadratic fields" "ends of two kinds" "a mirrored mesh"
              "a whole ring" "between spheres" "a source that varies" "a source and values" "Poisson's field over a wall" "the smoothed eikonal" "the slope outside" "multigrid and the direct solve" "side sets by name" "refusals")
  add_test(NAME "field: ${group}" COMMAND test_field "${group}")
endforeach()

add_test(NAME "nonlinear: the jacobian" COMMAND test_nonlinear "the jacobian" -nonlinear_snes_test_jacobian)
set_tests_properties("nonlinear: the jacobian" PROPERTIES FAIL_REGULAR_EXPRESSION "J\\|\\|_F = [0-9.]+(e-0[0-6]|e[+]|,);is not looked at;FAILED") # over 1e-6 of the Jacobian
foreach(group "a constant reach" "a flat wall" "a growing reach" "the p form" "nothing to do" "refusals")
  add_test(NAME "nonlinear: ${group}" COMMAND test_nonlinear "${group}")
endforeach()

foreach(group "straight columns" "a solid shell" "the exact field" "the field between spheres" "the field between ellipsoids" "refusals")
  add_test(NAME "volume: ${group}" COMMAND test_volume "${group}")
endforeach()
foreach(group "a curve in space" "over an edge" "the steps alone" "what a column keeps" "lines between spheres" "lines between ellipsoids" "a sideways velocity" "refusals")
  add_test(NAME "march: ${group}" COMMAND test_march "${group}")
endforeach()

foreach(group "three nested levels" "a cube's symmetries" "the layers" "beside straight columns" "measures" "from a file to a file" "refusals")
  add_test(NAME "grow: ${group}" COMMAND test_grow "${group}")
endforeach()

# On several ranks, by mpiexec. A rank that throws where the others do not leaves them waiting: hence the limit
foreach(run "field;several ranks;2" "field;several ranks;4" "field;Poisson's field over a wall;2" "nonlinear;several ranks;2" "nonlinear;several ranks;4" "nonlinear;a constant reach;2")
  list(GET run 0 program)
  list(GET run 1 group)
  list(GET run 2 ranks)
  add_test(NAME "${program}: ${group}, on ${ranks} ranks" COMMAND ${MPIEXEC} -n ${ranks} $<TARGET_FILE:test_${program}> "${group}")
  set_tests_properties("${program}: ${group}, on ${ranks} ranks" PROPERTIES PROCESSORS ${ranks} TIMEOUT 300)
endforeach()

foreach(group "concentric circles" "smooth shapes" "a fine nose" "a fillet" "wall sizes" "facing the stream" "a shock over a corner" "the axis rule" "the exit column" "corners" "the corner's own line"
              "a pointed tip" "a mirrored outline" "sliding" "targets" "easing" "rounding" "side numbers" "an inflow plane" "the cylinder" "refusals")
  add_test(NAME "generator: ${group}" COMMAND test_generator "${group}")
endforeach()

foreach(group "a side against a sampling of it" "two feet on one edge" "circles" "ellipses" "spheres" "other cells" "a box of other cells" "a ragged wall" "a compression corner" "a box" "directions that cancel"
              "a thin plate" "walls together" "moved" "along the columns")
  add_test(NAME "wall distance: ${group}" COMMAND test_wall_distance "${group}")
endforeach()

# The program that writes the distance to a file, and the experiments' one that looks at what it wrote
add_executable(test_mesh_distance test_mesh_distance.C)
target_link_libraries(test_mesh_distance PRIVATE meshgen)
target_compile_definitions(test_mesh_distance PRIVATE MESH_DISTANCE="$<TARGET_FILE:mesh_distance>")
add_dependencies(test_mesh_distance mesh_distance)
foreach(group "what it writes" "what it refuses")
  add_test(NAME "mesh_distance: ${group}" COMMAND test_mesh_distance "${group}")
endforeach()

# The two programs together: a sample of each cell type is written, then read and found sound.
foreach(shape annulus4 annulus9 shell8 cone4 cone9)
  add_test(NAME sample_${shape} COMMAND mesh_sample ${shape} ${shape}.e 16 64 1e-4)
  add_test(NAME check_${shape} COMMAND mesh_check ${shape}.e)
  set_tests_properties(sample_${shape} PROPERTIES FIXTURES_SETUP ${shape})
  set_tests_properties(check_${shape} PROPERTIES FIXTURES_REQUIRED ${shape} PASS_REGULAR_EXPRESSION "\nsound\n")
endforeach()
# And the one that compares: a mesh with itself, and with another
add_test(NAME same COMMAND mesh_same annulus4.e annulus4.e)
set_tests_properties(same PROPERTIES FIXTURES_REQUIRED annulus4 PASS_REGULAR_EXPRESSION "the same: ")
add_test(NAME not_same COMMAND mesh_same annulus4.e annulus9.e)
set_tests_properties(not_same PROPERTIES FIXTURES_REQUIRED "annulus4;annulus9" PASS_REGULAR_EXPRESSION "DIFFERENT: [0-9]+ and [0-9]+ nodes")
