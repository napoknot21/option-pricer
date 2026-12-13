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
    src/pricing/monte_carlo.cpp
    src/simulation/gbm.cpp
    src/hedging/delta_hedge.cpp
)
target_include_directories(option_pricer PUBLIC include)
target_compile_options(option_pricer PRIVATE -Wall -Wextra -Wpedantic)

# --- Executable -------------------------------------------------------------
add_executable(pricer apps/main.cpp)
target_link_libraries(pricer PRIVATE option_pricer)
target_compile_options(pricer PRIVATE -Wall -Wextra -Wpedantic)

add_executable(hedge apps/hedge.cpp)
target_link_libraries(hedge PRIVATE option_pricer)
target_compile_options(hedge PRIVATE -Wall -Wextra -Wpedantic)

add_executable(experiments apps/experiments.cpp)
target_link_libraries(experiments PRIVATE option_pricer)
target_compile_options(experiments PRIVATE -Wall -Wextra -Wpedantic)

# --- Tests ------------------------------------------------------------------
enable_testing()

foreach(name black_scholes gbm monte_carlo delta_hedge)
    add_executable(test_${name} tests/test_${name}.cpp)
    target_link_libraries(test_${name} PRIVATE option_pricer)
    target_compile_options(test_${name} PRIVATE -Wall -Wextra -Wpedantic)
    add_test(NAME ${name} COMMAND test_${name})
endforeach()
