cmake_minimum_required(VERSION 3.15)
project(TutorialFunction VERSION 1.0)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}")
find_package(AriadneFunction REQUIRED)

add_executable(tutorial_function tutorial_function.cpp)
target_link_libraries(tutorial_function PRIVATE AriadneFunction::ariadne-function)

# The installed tutorial instantiates several polynomial model backends in
# one translation unit, which can exceed the standard COFF section limit.
if(MSVC)
    target_compile_options(tutorial_function PRIVATE /bigobj)
endif()
