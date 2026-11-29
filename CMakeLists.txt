cmake_minimum_required(VERSION 3.10)
project(Deconvolution LANGUAGES CXX)

add_executable(Deconvolution Main_Deconvolution.cpp Deconvolution.cpp)
target_compile_features(Deconvolution PRIVATE cxx_std_11)
set_target_properties(Deconvolution PROPERTIES CXX_EXTENSIONS OFF)
