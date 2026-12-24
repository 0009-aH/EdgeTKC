cmake_minimum_required(VERSION 3.10)
project(EdgeTKC LANGUAGES CXX)

add_executable(EdgeTKC main.cpp Sources/EdgeTKC.cpp Sources/Baselines.cpp)
target_include_directories(EdgeTKC PRIVATE Headers)
target_compile_features(EdgeTKC PRIVATE cxx_std_17)
