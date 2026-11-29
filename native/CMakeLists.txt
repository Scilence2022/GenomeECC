cmake_minimum_required(VERSION 3.16)
project(genome_ecc_native LANGUAGES C)

find_package(OpenSSL REQUIRED COMPONENTS Crypto)
find_package(PkgConfig REQUIRED)
pkg_check_modules(JSON_C REQUIRED IMPORTED_TARGET json-c>=0.15)
find_package(ZLIB REQUIRED)

add_executable(genome-ecc-c main.c io.c archive.c rs.c assembly.c)
set_target_properties(genome-ecc-c PROPERTIES
    C_STANDARD 11
    C_STANDARD_REQUIRED YES
    C_EXTENSIONS NO)
target_compile_definitions(genome-ecc-c PRIVATE _POSIX_C_SOURCE=200809L)
target_link_libraries(genome-ecc-c PRIVATE OpenSSL::Crypto PkgConfig::JSON_C ZLIB::ZLIB m)
if(CMAKE_C_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(genome-ecc-c PRIVATE -Wall -Wextra -Wpedantic)
endif()
