cmake_minimum_required(VERSION 3.16)
project(AeroCoreCpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(AeroCore STATIC
    src/AeroSolver.cpp
)

target_include_directories(AeroCore PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

if(MSVC)
    target_compile_options(AeroCore PRIVATE /O2 /fp:fast /W3 /arch:AVX2)
else()
    target_compile_options(AeroCore PRIVATE -O3 -ffast-math -Wall -Wextra)
endif()

add_executable(aero_benchmark
    src/main_benchmark.cpp
)
target_link_libraries(aero_benchmark PRIVATE AeroCore)

if(MSVC)
    target_compile_options(aero_benchmark PRIVATE /O2 /fp:fast /W3 /arch:AVX2)
else()
    target_compile_options(aero_benchmark PRIVATE -O3 -ffast-math -Wall -Wextra)
endif()
