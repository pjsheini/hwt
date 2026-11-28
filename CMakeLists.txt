cmake_minimum_required(VERSION 3.10)
project(hwt CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG")

find_package(OpenMP REQUIRED)
find_package(ZLIB REQUIRED)

include_directories("${PROJECT_SOURCE_DIR}/include")

# Shared input/output code
add_library(hwt_common STATIC src/kmer_io.cpp src/tool_common.cpp)
target_link_libraries(hwt_common PUBLIC OpenMP::OpenMP_CXX ZLIB::ZLIB)

add_executable(hwt src/node.cpp interface/hwt_interface.cpp)
target_link_libraries(hwt hwt_common)

# SINGLE_CORE: linscan_query runs single-threaded; the driver parallelises
# across query chunks instead.
add_executable(linscan src/linscan.cpp interface/linscan_interface.cpp)
target_compile_definitions(linscan PRIVATE SINGLE_CORE)
target_link_libraries(linscan hwt_common)

install(TARGETS hwt linscan RUNTIME DESTINATION bin)
