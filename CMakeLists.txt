cmake_minimum_required(VERSION 3.20)
project(option_pricer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# --- Core library -----------------------------------------------------------
add_library(option_pricer
    src/pricing/black_scholes.cpp
)
target_include_directories(option_pricer PUBLIC include)
target_compile_options(option_pricer PRIVATE -Wall -Wextra -Wpedantic)

# --- Executable -------------------------------------------------------------
add_executable(pricer apps/main.cpp)
target_link_libraries(pricer PRIVATE option_pricer)
target_compile_options(pricer PRIVATE -Wall -Wextra -Wpedantic)

# --- Tests ------------------------------------------------------------------
enable_testing()
add_executable(test_black_scholes tests/test_black_scholes.cpp)
target_link_libraries(test_black_scholes PRIVATE option_pricer)
target_compile_options(test_black_scholes PRIVATE -Wall -Wextra -Wpedantic)
add_test(NAME black_scholes COMMAND test_black_scholes)
