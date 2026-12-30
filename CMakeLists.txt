cmake_minimum_required(VERSION 3.28)
project(CO_IMPM)

set(CMAKE_CXX_STANDARD 17)

add_executable(CO_IMPM
        main.cpp
        blosum.h
        ga_functions.h)

file(COPY Instances DESTINATION ${CMAKE_BINARY_DIR})
