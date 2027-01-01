cmake_minimum_required(VERSION 3.22)
project(bitfront_consumers LANGUAGES C CXX)

find_package(bitfront CONFIG REQUIRED)
find_package(Threads REQUIRED)
enable_testing()

option(BITFRONT_SANITIZE "Instrument native consumers with ASan and UBSan" OFF)
set(BITFRONT_BASELINE_PREFIX "" CACHE PATH "Previous installed ABI 1 SDK for the replacement test")

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_NO_SYSTEM_FROM_IMPORTED ON)
if(MSVC)
    set(CMAKE_C_STANDARD 11) # MSVC has no /std:c99 switch.
    add_compile_options(/W4)
else()
    add_compile_options(-Wall -Wextra -pedantic-errors)
endif()
if(BITFRONT_SANITIZE)
    if(MSVC OR NOT CMAKE_C_COMPILER_ID MATCHES "GNU|Clang" OR NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        message(FATAL_ERROR "BITFRONT_SANITIZE requires GCC or Clang with ASan and UBSan")
    endif()
    add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
endif()

function(consume name source library)
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE ${library} ${ARGN})
    add_test(NAME ${name} COMMAND ${name})
    if(WIN32 AND library STREQUAL "bitfront::bitfront")
        set_tests_properties(${name} PROPERTIES ENVIRONMENT_MODIFICATION
            "PATH=path_list_prepend:$<TARGET_FILE_DIR:bitfront::bitfront>")
    endif()
endfunction()

consume(c_shared consumer.c bitfront::bitfront)
consume(c_static consumer.c bitfront::bitfront_static)
set_property(TARGET c_shared c_static APPEND PROPERTY COMPILE_DEFINITIONS
    "BITFRONT_SDK_VERSION=\"${bitfront_VERSION}\"")
consume(cxx_shared consumer.cpp bitfront::bitfront Threads::Threads)
consume(cxx_static consumer.cpp bitfront::bitfront_static Threads::Threads)

consume(graph_c_shared graph.c bitfront::bitfront)
consume(graph_c_static graph.c bitfront::bitfront_static)
set_property(TARGET graph_c_shared graph_c_static APPEND PROPERTY COMPILE_DEFINITIONS
    "GRAPH_FIXTURES=\"${CMAKE_CURRENT_SOURCE_DIR}/../../tests/fixtures/graph\"")
consume(graph_cxx_shared graph.cpp bitfront::bitfront Threads::Threads)
consume(graph_cxx_static graph.cpp bitfront::bitfront_static Threads::Threads)

consume(evidence_c_shared evidence.c bitfront::bitfront)
consume(evidence_c_static evidence.c bitfront::bitfront_static)
set_property(TARGET evidence_c_shared evidence_c_static APPEND PROPERTY COMPILE_DEFINITIONS
    "GRAPH_FIXTURES=\"${CMAKE_CURRENT_SOURCE_DIR}/../../tests/fixtures/graph\"")
consume(evidence_cxx_shared evidence.cpp bitfront::bitfront Threads::Threads)
consume(evidence_cxx_static evidence.cpp bitfront::bitfront_static Threads::Threads)

# Use only sources shipped in the installed SDK, including after relocation.
get_filename_component(sdk "${bitfront_DIR}/../../.." ABSOLUTE)
foreach(example IN ITEMS distance alignment search graph graph_strands graph_evidence)
    consume(example_${example} "${sdk}/share/bitfront/examples/${example}.c" bitfront::bitfront)
endforeach()

consume(example_graph_strands_cpp "${sdk}/share/bitfront/examples/graph_strands.cpp" bitfront::bitfront)

consume(example_graph_evidence_cpp "${sdk}/share/bitfront/examples/graph_evidence.cpp" bitfront::bitfront)

# Link the frozen caller once. Never embed the SDK path: the loader must use
# the copy beside the executable, not silently fall back to the old SDK.
if(WIN32)
    set(runtime bitfront_1.dll)
elseif(APPLE)
    set(runtime libbitfront.1.dylib)
    set(origin "@loader_path")
else()
    set(runtime libbitfront.so.1)
    set(origin "$ORIGIN")
endif()
set(link_library bitfront::bitfront)
if(BITFRONT_BASELINE_PREFIX)
    if(WIN32)
        set(link_library "${BITFRONT_BASELINE_PREFIX}/lib/bitfront.lib")
        set(baseline "${BITFRONT_BASELINE_PREFIX}/bin/${runtime}")
    else()
        set(baseline "${BITFRONT_BASELINE_PREFIX}/lib/${runtime}")
        set(link_library "${baseline}")
    endif()
endif()
add_executable(abi_v1 v1.c)
target_link_libraries(abi_v1 PRIVATE "${link_library}" ${CMAKE_DL_LIBS})
set_target_properties(abi_v1 PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/v1"
    BUILD_WITH_INSTALL_RPATH YES INSTALL_RPATH "${origin}")
add_test(NAME abi_v1 COMMAND "${CMAKE_COMMAND}"
    "-Dprogram=$<TARGET_FILE:abi_v1>" "-Dbaseline=${baseline}"
    "-Dcandidate=$<TARGET_FILE_DIR:bitfront::bitfront>/${runtime}"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/replace.cmake")

# An SDK built with BITFRONT_HWCAPS has a second library. Replace the frozen
# client's copy with it too, and check that the loader picks it by itself.
set(v3 "${sdk}/lib/glibc-hwcaps/x86-64-v3/${runtime}")
if(EXISTS "${v3}")
    add_test(NAME abi_v1_avx2 COMMAND "${CMAKE_COMMAND}"
        "-Dprogram=$<TARGET_FILE:abi_v1>" "-Dbaseline=${baseline}" "-Dcandidate=${v3}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/replace.cmake")
    set_tests_properties(abi_v1 abi_v1_avx2 PROPERTIES RESOURCE_LOCK abi_v1)
    file(STRINGS /proc/cpuinfo avx2 REGEX "^flags.* avx2 " LIMIT_COUNT 1)
    if(avx2)
        add_test(NAME loader_picks_avx2 COMMAND "${CMAKE_COMMAND}" -E env LD_DEBUG=libs $<TARGET_FILE:c_shared>)
        set_tests_properties(loader_picks_avx2 PROPERTIES
            PASS_REGULAR_EXPRESSION "calling init: [^\n]*/glibc-hwcaps/x86-64-v3/libbitfront")
    endif()
endif()
