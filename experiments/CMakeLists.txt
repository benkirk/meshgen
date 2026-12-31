# The experiments' programs, one or more a directory; its REPORT.md says how each is run. A new one needs a line here, and nothing
# in the tests. They are built as build/experiments/NAME.
foreach(program b1-field/wall_flux b2-tip/tip heg-cylinder/heg heg-cylinder/earlier b3-ellipses/ellipses flare/flare double-cone/double_cone b4-wall-distance/time_search b4-wall-distance/along_columns b4-wall-distance/time_poisson b4-wall-distance/poisson_gradient b4-wall-distance/compare_poisson eikonal/shape_solve eikonal/linear_form eikonal/outer_side 3d-lines/exact_lines 3d-lines/volumes)
  get_filename_component(name ${program} NAME)
  add_executable(${name} ${program}.C)
  target_link_libraries(${name} PRIVATE meshgen)
endforeach()
foreach(name wall_flux linear_form outer_side exact_lines volumes)
  target_include_directories(${name} PRIVATE ${PROJECT_SOURCE_DIR}/test/cxx) # the exact fields that the tests use
endforeach()

# The jobs that read a case file are tests too, on made-up cases: docs/PLAN.md, decisions 24 to 28
add_test(NAME "flare: a made-up case" COMMAND flare ${CMAKE_CURRENT_SOURCE_DIR}/flare/made-up.case - 10)
foreach(tip block point round)
  add_test(NAME "double cone: a made-up ${tip}" COMMAND double_cone ${CMAKE_CURRENT_SOURCE_DIR}/double-cone/made-up-${tip}.case - 10)
endforeach()
add_test(NAME "double cone: straight columns" COMMAND double_cone ${CMAKE_CURRENT_SOURCE_DIR}/double-cone/made-up-round.case - straight)
# From a sample to the wall distance in a file to what is said of it: over the cone's 30 degree corner a column goes up the bisector, so its first
# cell is 1 / cos(15 degrees) - 1 = 3.5276% longer than it is high
add_test(NAME "wall distance: along the columns of a double cone" COMMAND bash -c "rm -f cone.e cone-distance.e && \"$1\" cone4 cone.e && \"$2\" cone.e cone-distance.e 1 && \"$3\" cone-distance.e 1"
         along $<TARGET_FILE:mesh_sample> $<TARGET_FILE:mesh_distance> $<TARGET_FILE:along_columns>)
set_tests_properties("wall distance: along the columns of a double cone" PROPERTIES PASS_REGULAR_EXPRESSION "along the column  *3\\.5276% more at most")
