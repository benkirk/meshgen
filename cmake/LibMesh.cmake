# The target libmesh, from what libmesh-config prints. libMesh is looked for under LIBMESH_DIR, then on the path.
find_program(LIBMESH_CONFIG libmesh-config HINTS "$ENV{LIBMESH_DIR}/bin" REQUIRED)

function(ask_libmesh out)
  execute_process(COMMAND "${LIBMESH_CONFIG}" ${ARGN} OUTPUT_VARIABLE text OUTPUT_STRIP_TRAILING_WHITESPACE
                  COMMAND_ERROR_IS_FATAL ANY)
  separate_arguments(text UNIX_COMMAND "${text}")
  set(${out} "${text}" PARENT_SCOPE)
endfunction()

ask_libmesh(libmesh_include --include)
ask_libmesh(libmesh_flags --cppflags --cxxflags)
ask_libmesh(libmesh_libs --libs)
list(TRANSFORM libmesh_include REPLACE "^-I" "-isystem") # its headers' warnings are not ours

add_library(libmesh INTERFACE)
target_compile_options(libmesh INTERFACE ${libmesh_include} ${libmesh_flags})
target_link_options(libmesh INTERFACE ${libmesh_flags})
target_link_libraries(libmesh INTERFACE ${libmesh_libs})
