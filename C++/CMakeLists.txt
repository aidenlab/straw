cmake_minimum_required(VERSION 3.13)  # CMake version check
project(straw VERSION 1.5.0 LANGUAGES C CXX)
include(GNUInstallDirs)
set(CMAKE_CXX_STANDARD 14)            # Enable c++14 standard
if(WIN32)
  add_compile_definitions(NOMINMAX)
endif()
find_package(CURL REQUIRED)
find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED)
find_package(zstd CONFIG QUIET)
if(TARGET zstd::libzstd_static)
  set(STRAW_ZSTD_TARGET zstd::libzstd_static)
elseif(TARGET zstd::libzstd)
  set(STRAW_ZSTD_TARGET zstd::libzstd)
elseif(TARGET zstd::libzstd_shared)
  set(STRAW_ZSTD_TARGET zstd::libzstd_shared)
else()
  find_package(PkgConfig REQUIRED)
  pkg_check_modules(ZSTD REQUIRED IMPORTED_TARGET libzstd)
  set(STRAW_ZSTD_TARGET PkgConfig::ZSTD)
endif()

add_library(straw_core STATIC straw.cpp straw_v10.cpp hbs.cpp norm_vectors.cpp)
target_compile_features(straw_core PRIVATE cxx_std_17)
set_target_properties(straw_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(straw_core PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:include/straw>)
target_link_libraries(straw_core PUBLIC
  CURL::libcurl ZLIB::ZLIB Threads::Threads ${STRAW_ZSTD_TARGET})

add_executable(straw_cli main.cpp subsample.cpp compare.cpp norm_dump.cpp)
target_compile_features(straw_cli PRIVATE cxx_std_17)
set_target_properties(straw_cli PROPERTIES OUTPUT_NAME straw)
target_link_libraries(straw_cli PRIVATE straw_core)
install(TARGETS straw_cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# Small no-output query driver used by benchmarks/loop_latency.  Keeping the
# timer inside the process excludes process startup and TSV orchestration while
# exercising the same public C++ straw() entry point as the CLI.
add_executable(straw_benchmark_query benchmark_query.cpp)
target_link_libraries(straw_benchmark_query PRIVATE straw_core)

include(CTest)

if(BUILD_TESTING)
  if(MSVC)
    set(STRAW_KEEP_ASSERTIONS /UNDEBUG)
  else()
    set(STRAW_KEEP_ASSERTIONS -UNDEBUG)
  endif()
endif()

option(STRAW_BUILD_C_API "Build the stable libstraw C API" ON)
if(STRAW_BUILD_C_API)
  add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../C ${CMAKE_CURRENT_BINARY_DIR}/c_api)
endif()

if(BUILD_TESTING)
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_executable(v10_api_probe tests/v10_api_probe.cpp)
    target_include_directories(v10_api_probe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(v10_api_probe PRIVATE straw_core)
    add_test(NAME v10_reader_conformance
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_v10.py
              $<TARGET_FILE:straw_cli> $<TARGET_FILE:v10_api_probe>)
    add_test(NAME v10_derived_streaming
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_derived_stream.py
              $<TARGET_FILE:v10_api_probe>)
    add_test(NAME normalization_dump
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_norm_dump.py
              $<TARGET_FILE:straw_cli> $<TARGET_FILE:v10_api_probe>)
    add_test(NAME v9_direct_normalization_index
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_v9_index.py
              $<TARGET_FILE:straw_cli> --probe $<TARGET_FILE:v10_api_probe>)
    if(TARGET straw_c_api)
      add_test(NAME v9_c_api_direct_normalization_index
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_v9_index.py
                $<TARGET_FILE:straw_c_api> --backend c)
    endif()
    add_test(NAME subsample_short
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_subsample.py
              $<TARGET_FILE:straw_cli>)
    add_test(NAME contact_orientation
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_orientation.py
              $<TARGET_FILE:straw_cli> ${CMAKE_CURRENT_SOURCE_DIR}/../R/inst/extdata/test.hic)
    if(TARGET straw_c_trans)
      add_test(NAME c_api_v10_trans
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_trans_c.py
                $<TARGET_FILE:straw_c_trans>)
    endif()
  endif()
endif()

option(STRAW_TEST_HTTP "Run tests requiring a loopback HTTP server" OFF)
if(BUILD_TESTING AND Python3_Interpreter_FOUND AND STRAW_TEST_HTTP)
  add_test(NAME v9_direct_normalization_http_ranges
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_v9_index.py
            $<TARGET_FILE:straw_cli> --probe $<TARGET_FILE:v10_api_probe> --http)
  if(TARGET straw_c_api)
    add_test(NAME v9_c_api_direct_normalization_http_ranges
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_v9_index.py
              $<TARGET_FILE:straw_c_api> --backend c --http)
  endif()
  add_test(NAME normalization_http_ranges
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_norm_dump.py
            $<TARGET_FILE:straw_cli> $<TARGET_FILE:v10_api_probe> --http)
  add_test(NAME v10_http_ranges
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_v10.py
            $<TARGET_FILE:straw_cli> $<TARGET_FILE:v10_api_probe> --http)
  add_test(NAME v10_derived_http_streaming
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_derived_stream.py
            $<TARGET_FILE:v10_api_probe> --http)
endif()

if(BUILD_TESTING)
  add_executable(reader_extras tests/reader_extras.cpp)
  target_link_libraries(reader_extras PRIVATE straw_core)
  target_compile_options(reader_extras PRIVATE ${STRAW_KEEP_ASSERTIONS})
  add_test(NAME reader_extras COMMAND reader_extras ${CMAKE_CURRENT_SOURCE_DIR}/../R/inst/extdata/test.hic)
  if(Python3_Interpreter_FOUND AND STRAW_TEST_HTTP)
    add_test(NAME http_interrupt
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_http_reading.py
              $<TARGET_FILE:reader_extras> ${CMAKE_CURRENT_SOURCE_DIR}/../R/inst/extdata/test.hic)
  endif()
  add_executable(scaled_all_probe tests/scaled_all.cpp)
  target_include_directories(scaled_all_probe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(scaled_all_probe PRIVATE straw_core)
  # Assertions must remain enabled in Release test builds.
  target_compile_options(scaled_all_probe PRIVATE ${STRAW_KEEP_ASSERTIONS})
  add_test(NAME scaled_all COMMAND scaled_all_probe ${CMAKE_CURRENT_SOURCE_DIR}/tests/pseudo-all.hic
           ${CMAKE_CURRENT_SOURCE_DIR}/tests/kilobase-all.hic)
endif()
