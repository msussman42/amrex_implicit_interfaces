cmake_minimum_required(VERSION 3.18 FATAL_ERROR)
project(data_assimilation)

find_package(Torch REQUIRED)
set(CMAKE_CXX_STANDARD 20)

add_executable(compare_all ../compare_all.cpp)
target_link_libraries(compare_all "${TORCH_LIBRARIES}")
set_property(TARGET compare_all PROPERTY CXX_STANDARD 20)

