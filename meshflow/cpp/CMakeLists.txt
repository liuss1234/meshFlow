cmake_minimum_required(VERSION 3.20)
project(meshflow_native LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(pybind11 CONFIG REQUIRED)

pybind11_add_module(_meshflow_native src/native.cpp)
target_compile_definitions(_meshflow_native PRIVATE PYBIND11_DETAILED_ERROR_MESSAGES=1)

if(MINGW)
  target_link_options(_meshflow_native PRIVATE -static-libgcc -static-libstdc++ -static)
endif()
