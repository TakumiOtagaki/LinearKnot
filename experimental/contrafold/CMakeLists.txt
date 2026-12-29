add_library(linearknot_contrafold_scores STATIC src/contra_scores.cc)
target_include_directories(linearknot_contrafold_scores PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_include_directories(linearknot_contrafold_scores PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/third_party/linearsampling")
target_compile_features(linearknot_contrafold_scores PUBLIC cxx_std_17)
add_library(linearknot_contrafold_fold STATIC src/fold.cc)
target_link_libraries(linearknot_contrafold_fold PUBLIC linearknot_contrafold_scores LinearKnot::scfg2_exact)
target_compile_definitions(linearknot_contrafold_fold PRIVATE PK_FIXED_CF_BRANCH=1)
add_executable(linearknot_contrafold_probe src/dp09_probe.cc)
target_compile_definitions(linearknot_contrafold_probe PRIVATE PK_FIXED_CF_BRANCH=1)
target_link_libraries(linearknot_contrafold_probe PRIVATE linearknot_contrafold_fold)
add_executable(linearknot_contrafold_score src/score_structure.cc)
target_link_libraries(linearknot_contrafold_score PRIVATE linearknot_contrafold_scores)
if(BUILD_TESTING)
  add_executable(linearknot_contrafold_span_test test/check_spans.cc)
  target_link_libraries(linearknot_contrafold_span_test PRIVATE linearknot_contrafold_fold)
  add_test(NAME contrafold_closed_spans COMMAND linearknot_contrafold_span_test)
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME contrafold_exact_backend
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test/check_backend.py"
      --probe "$<TARGET_FILE:linearknot_contrafold_probe>"
      --score "$<TARGET_FILE:linearknot_contrafold_score>")
    add_test(NAME contrafold_beam_backend
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test/check_beam.py"
      "$<TARGET_FILE:linearknot>" "$<TARGET_FILE:linearknot_contrafold_probe>")
    set_tests_properties(contrafold_beam_backend contrafold_exact_backend PROPERTIES TIMEOUT 180)
  endif()
endif()
