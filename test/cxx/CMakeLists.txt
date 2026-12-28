find_program(NCDUMP ncdump REQUIRED HINTS "$ENV{LIBMESH_DIR}/bin") # the layout tests look at a file with it

foreach(name mesh_file faults)
  add_executable(test_${name} test_${name}.C)
  target_link_libraries(test_${name} PRIVATE meshgen)
  target_compile_definitions(test_${name} PRIVATE NCDUMP="${NCDUMP}")
  add_test(NAME ${name} COMMAND test_${name})
endforeach()

# The two programs together: a sample of each cell type is written, then read and found sound.
foreach(shape annulus4 annulus9 shell8)
  add_test(NAME sample_${shape} COMMAND mesh_sample ${shape} ${shape}.e 16 24 1e-4)
  add_test(NAME check_${shape} COMMAND mesh_check ${shape}.e)
  set_tests_properties(sample_${shape} PROPERTIES FIXTURES_SETUP ${shape})
  set_tests_properties(check_${shape} PROPERTIES FIXTURES_REQUIRED ${shape} PASS_REGULAR_EXPRESSION "\nsound\n")
endforeach()
