cmake_minimum_required(VERSION 3.13)

set(CMAKE_CXX_STANDARD 14)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_FLAGS "-Wall -Wextra")
set(CMAKE_CXX_FLAGS_DEBUG "-g")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -fno-math-errno -fno-trapping-math")

project(quasar)

FIND_PACKAGE(Boost)
IF (Boost_FOUND)
    INCLUDE_DIRECTORIES(${Boost_INCLUDE_DIR})
    ADD_DEFINITIONS( "-DHAS_BOOST" )
ENDIF()

add_executable(quasar
  ${CMAKE_SOURCE_DIR}/src/Quasar.cpp
  ${CMAKE_SOURCE_DIR}/src/Data.cpp
  ${CMAKE_SOURCE_DIR}/src/Geno.cpp
  ${CMAKE_SOURCE_DIR}/src/Utils.cpp
  ${CMAKE_SOURCE_DIR}/src/Phi.cpp 
  ${CMAKE_SOURCE_DIR}/src/Residualise.cpp 
  ${CMAKE_SOURCE_DIR}/src/ModelFit.cpp 
  ${CMAKE_SOURCE_DIR}/src/ScoreTest.cpp 
  ${CMAKE_SOURCE_DIR}/src/Saddlepoint.cpp
  ${CMAKE_SOURCE_DIR}/src/QTLMappingUtils.cpp
)
target_include_directories(quasar PRIVATE ${CMAKE_SOURCE_DIR}/src)

set(EXTERN_LIBS_PATH "${CMAKE_SOURCE_DIR}/external_libs")

target_include_directories(quasar PRIVATE ${EXTERN_LIBS_PATH}/cxxopts/include/)
target_include_directories(quasar SYSTEM PRIVATE ${EXTERN_LIBS_PATH}/eigen-3.4.0/)
target_include_directories(quasar PRIVATE ${EXTERN_LIBS_PATH}/brent/)

enable_testing()

add_executable(quasar_tests EXCLUDE_FROM_ALL
  tests/test_smoke.cpp
  ${CMAKE_SOURCE_DIR}/src/Saddlepoint.cpp
)
add_dependencies(quasar_tests quasar)
target_include_directories(quasar_tests PRIVATE
  ${CMAKE_SOURCE_DIR}/tests
  ${CMAKE_SOURCE_DIR}/src
)
target_include_directories(quasar_tests SYSTEM PRIVATE ${EXTERN_LIBS_PATH}/eigen-3.4.0/)
target_compile_definitions(quasar_tests PRIVATE
    EXAMPLE_DATA_DIR="${CMAKE_SOURCE_DIR}/example"
    QUASAR_EXECUTABLE="$<TARGET_FILE:quasar>"
    BUILD_DIR="${CMAKE_BINARY_DIR}"
)

add_test(NAME smoke_lm COMMAND quasar_tests "LM smoke test")
add_test(NAME smoke_nb_glm COMMAND quasar_tests "NB-GLM smoke test")
add_test(NAME smoke_p_glmm_id COMMAND quasar_tests "P-GLMM ID smoke test")
add_test(NAME smoke_lmm COMMAND quasar_tests "LMM smoke test")
add_test(NAME smoke_lm_cw COMMAND quasar_tests "LM_CW smoke test")
add_test(NAME spa_unit COMMAND quasar_tests "Poisson SPA")
add_test(NAME cis_window_unit COMMAND quasar_tests "Cis window edges")
