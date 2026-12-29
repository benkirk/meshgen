find_program(NCDUMP ncdump REQUIRED HINTS "$ENV{LIBMESH_DIR}/bin") # the layout tests look at a file with it

foreach(name mesh_file faults field panels spacing lines competitors generator)
  add_executable(test_${name} test_${name}.C)
  target_link_libraries(test_${name} PRIVATE meshgen)
  target_compile_definitions(test_${name} PRIVATE NCDUMP="${NCDUMP}" TEST_DATA="${PROJECT_SOURCE_DIR}/test/data")
endforeach()
foreach(name mesh_file faults field panels spacing lines competitors)
  add_test(NAME ${name} COMMAND test_${name})
endforeach()
# The generator's tests one group at a time, so that they run side by side
foreach(group "concentric circles" "smooth shapes" "a fine nose" "a fillet" "wall sizes" "facing the stream" "a shock over a corner" "the axis rule" "the exit column" "corners" "the corner's own line"
              "a pointed tip" "a mirrored outline" "sliding" "targets" "easing" "rounding" "side numbers" "an inflow plane" "the cylinder" "refusals")
  add_test(NAME "generator: ${group}" COMMAND test_generator "${group}")
endforeach()

# A measurement and not a test: experiments/b1-field/REPORT.md
add_executable(wall_flux ${PROJECT_SOURCE_DIR}/experiments/b1-field/wall_flux.C)
target_include_directories(wall_flux PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(wall_flux PRIVATE meshgen)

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

# Another: experiments/b2-tip/REPORT.md
add_executable(tip ${PROJECT_SOURCE_DIR}/experiments/b2-tip/tip.C)
target_link_libraries(tip PRIVATE meshgen)

# Two more; heg also writes meshes: experiments/heg-cylinder/REPORT.md
foreach(name heg earlier)
  add_executable(${name} ${PROJECT_SOURCE_DIR}/experiments/heg-cylinder/${name}.C)
  target_link_libraries(${name} PRIVATE meshgen)
endforeach()

# And one that writes meshes of the stacked ellipses: experiments/b3-ellipses/REPORT.md
add_executable(ellipses ${PROJECT_SOURCE_DIR}/experiments/b3-ellipses/ellipses.C)
target_link_libraries(ellipses PRIVATE meshgen)

# And the hollow cylinder-flare's, by a case file: docs/PLAN.md, decisions 24 to 27
add_executable(flare ${PROJECT_SOURCE_DIR}/experiments/flare/flare.C)
target_link_libraries(flare PRIVATE meshgen)
add_test(NAME "flare: a made-up case" COMMAND flare ${PROJECT_SOURCE_DIR}/experiments/flare/made-up.case - 10)

# And the double cone's, for each kind of tip: decision 28
add_executable(double_cone ${PROJECT_SOURCE_DIR}/experiments/double-cone/double_cone.C)
target_link_libraries(double_cone PRIVATE meshgen)
foreach(tip block point round)
  add_test(NAME "double cone: a made-up ${tip}" COMMAND double_cone ${PROJECT_SOURCE_DIR}/experiments/double-cone/made-up-${tip}.case - 10)
endforeach()
add_test(NAME "double cone: straight columns" COMMAND double_cone ${PROJECT_SOURCE_DIR}/experiments/double-cone/made-up-round.case - straight)
