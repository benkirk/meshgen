# The experiments' programs, one or more a directory; its REPORT.md says how each is run. A new one needs a line here, and nothing
# in the tests. They are built as build/experiments/NAME.
foreach(program b1-field/wall_flux b2-tip/tip heg-cylinder/heg heg-cylinder/earlier b3-ellipses/ellipses flare/flare double-cone/double_cone b4-wall-distance/time_search)
  get_filename_component(name ${program} NAME)
  add_executable(${name} ${program}.C)
  target_link_libraries(${name} PRIVATE meshgen)
endforeach()
target_include_directories(wall_flux PRIVATE ${PROJECT_SOURCE_DIR}/test/cxx) # the exact fields that the tests use

# The jobs that read a case file are tests too, on made-up cases: docs/PLAN.md, decisions 24 to 28
add_test(NAME "flare: a made-up case" COMMAND flare ${CMAKE_CURRENT_SOURCE_DIR}/flare/made-up.case - 10)
foreach(tip block point round)
  add_test(NAME "double cone: a made-up ${tip}" COMMAND double_cone ${CMAKE_CURRENT_SOURCE_DIR}/double-cone/made-up-${tip}.case - 10)
endforeach()
add_test(NAME "double cone: straight columns" COMMAND double_cone ${CMAKE_CURRENT_SOURCE_DIR}/double-cone/made-up-round.case - straight)
