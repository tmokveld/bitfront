cmake_minimum_required(VERSION 3.20)
project(bitfront LANGUAGES C)

find_program(CARGO cargo REQUIRED)
find_program(RUSTC rustc REQUIRED)
execute_process(COMMAND "${RUSTC}" --print host-tuple
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    OUTPUT_VARIABLE host OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
set(supported_hosts aarch64-apple-darwin aarch64-unknown-linux-gnu
    x86_64-unknown-linux-gnu x86_64-pc-windows-msvc)
if(NOT host IN_LIST supported_hosts OR CMAKE_CROSSCOMPILING OR NOT CMAKE_SIZEOF_VOID_P EQUAL 8
        OR (WIN32 AND NOT MSVC))
    message(FATAL_ERROR "The C SDK requires a native 64-bit build on one of: ${supported_hosts}")
endif()

# CMake does not consider an Apple -arch selection to be cross-compilation.
# Check the actual C target as well: e.g. a VS generator can select ARM64 on x64.
if(APPLE AND CMAKE_OSX_ARCHITECTURES AND NOT CMAKE_OSX_ARCHITECTURES STREQUAL "arm64")
    message(FATAL_ERROR "The macOS SDK requires arm64 only, not ${CMAKE_OSX_ARCHITECTURES}")
endif()
include(CheckCSourceCompiles)
if(host MATCHES "^aarch64-")
    set(arch_test "defined(__aarch64__)")
else()
    set(arch_test "(defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC)")
endif()
unset(bitfront_arch_matches CACHE)
check_c_source_compiles("
    #if !(${arch_test})
    #error C compiler target differs from the Rust host
    #endif
    int main(void) { return 0; }
" bitfront_arch_matches)
if(NOT bitfront_arch_matches)
    message(FATAL_ERROR "The C compiler must target the Rust host architecture: ${host}")
endif()

set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS Cargo.toml sonames.txt)
execute_process(COMMAND "${CARGO}" metadata --locked --no-deps --format-version 1
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    OUTPUT_VARIABLE metadata COMMAND_ERROR_IS_FATAL ANY)
string(JSON version GET "${metadata}" packages 0 version)
# The Cargo library target also sets the DLL name embedded in the import library.
string(JSON count LENGTH "${metadata}" packages 0 targets)
math(EXPR last "${count} - 1")
foreach(i RANGE ${last})
    string(JSON kinds GET "${metadata}" packages 0 targets ${i} kind)
    if(kinds MATCHES "\"cdylib\"")
        string(JSON crate GET "${metadata}" packages 0 targets ${i} name)
        break()
    endif()
endforeach()
if(NOT crate)
    message(FATAL_ERROR "Missing cdylib target in bitfront-c/Cargo.toml")
endif()

set(cargo_dir "${CMAKE_CURRENT_BINARY_DIR}/cargo")
set(release "${cargo_dir}/${host}/release")
if(WIN32)
    set(shared_path "bin/${crate}.dll")
    set(static_name "${crate}.lib")
    install(FILES "${release}/${crate}.dll" DESTINATION bin)
    install(FILES "${release}/${crate}.dll.lib" DESTINATION lib RENAME bitfront.lib)
    install(FILES "${release}/${static_name}" DESTINATION lib-static)
else()
    file(STRINGS sonames.txt identity REGEX "^${CMAKE_SYSTEM_NAME}=")
    if(NOT identity)
        message(FATAL_ERROR "Missing loader identity for ${CMAKE_SYSTEM_NAME} in sonames.txt")
    endif()
    string(REGEX REPLACE "^[^=]+=" "" soname "${identity}")
    get_filename_component(shared_name "${soname}" NAME)
    set(shared_path "lib/${shared_name}")
    set(static_name libbitfront_static.a)
    install(PROGRAMS "${release}/lib${crate}${CMAKE_SHARED_LIBRARY_SUFFIX}"
        DESTINATION lib RENAME "${shared_name}")
    # Keep archives outside the shared search tree. cgo checks even nested
    # archives for embedded LLVM bitcode, including that of the Rust runtime.
    install(FILES "${release}/lib${crate}.a" DESTINATION lib-static RENAME "${static_name}")

    # Install a relative linker name, not a link into Cargo's build tree.
    set(shared_link "${CMAKE_CURRENT_BINARY_DIR}/libbitfront${CMAKE_SHARED_LIBRARY_SUFFIX}")
    file(CREATE_LINK "${shared_name}" "${shared_link}" SYMBOLIC)
    install(FILES "${shared_link}" DESTINATION lib)
endif()

option(BITFRONT_HWCAPS "Also install an AVX2 build that glibc 2.33 or newer selects by itself" OFF)
if(BITFRONT_HWCAPS)
    if(NOT host STREQUAL "x86_64-unknown-linux-gnu")
        message(FATAL_ERROR "BITFRONT_HWCAPS requires x86_64-unknown-linux-gnu, not ${host}")
    endif()
    set(v3_dir "${CMAKE_CURRENT_BINARY_DIR}/cargo-v3")
    set(v3_command COMMAND "${CMAKE_COMMAND}" -E env "RUSTFLAGS=$ENV{RUSTFLAGS} -Ctarget-cpu=x86-64-v3"
        "${CARGO}" build --locked --release --lib --target "${host}" --target-dir "${v3_dir}")
    # The loader looks here first on a capable processor and ignores it on others.
    install(PROGRAMS "${v3_dir}/${host}/release/lib${crate}.so"
        DESTINATION lib/glibc-hwcaps/x86-64-v3 RENAME "${shared_name}")
endif()

# Cargo owns incremental rebuilds, including changes in the parent Rust crate.
# Ask the same rustc invocation that produces the archive for its link flags.
add_custom_target(bitfront ALL
    COMMAND "${CARGO}" rustc --locked --release --lib --target "${host}"
        --target-dir "${cargo_dir}" -- "--print=native-static-libs=${cargo_dir}/native-libs"
    COMMAND "${CMAKE_COMMAND}" "-Dout=${CMAKE_CURRENT_BINARY_DIR}" "-Dversion=${version}"
        "-Dshared_path=${shared_path}" "-Dstatic_name=${static_name}" "-Dsoname=${soname}"
        "-DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ConfigurePackage.cmake"
    ${v3_command}
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    VERBATIM)

include(CMakePackageConfigHelpers)
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/bitfront-config-version.cmake"
    VERSION "${version}" COMPATIBILITY SameMajorVersion)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/bitfront-config.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/bitfront-config-version.cmake" DESTINATION lib/cmake/bitfront)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/bitfront.pc" "${CMAKE_CURRENT_BINARY_DIR}/bitfront-static.pc"
    DESTINATION lib/pkgconfig)
install(FILES include/bitfront.h DESTINATION include)
install(FILES examples/distance.c examples/alignment.c examples/search.c examples/graph.c examples/graph_strands.c
    examples/graph_strands.cpp examples/graph_evidence.c examples/graph_evidence.cpp examples/distance.go
    DESTINATION share/bitfront/examples)
install(FILES ../LICENSE DESTINATION share/licenses/bitfront)
