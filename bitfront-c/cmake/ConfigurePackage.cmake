cmake_minimum_required(VERSION 3.20)

# Preserve rustc's link order, including repeated system libraries.
file(READ "${out}/cargo/native-libs" pc_private)
string(STRIP "${pc_private}" pc_private)
if(WIN32)
    # rustc mixes foo.lib with linker options such as /defaultlib:msvcrt.
    # CMake treats a slash-prefixed library as a file path.
    separate_arguments(msvc_args WINDOWS_COMMAND "${pc_private}")
    foreach(arg IN LISTS msvc_args)
        if(arg MATCHES "^[-/]")
            list(APPEND cmake_options "${arg}")
            list(APPEND pc_libs "${arg}")
        else()
            string(REGEX REPLACE "\\.lib$" "" lib "${arg}")
            list(APPEND cmake_private "${lib}")
            list(APPEND pc_libs "-l${lib}")
        endif()
    endforeach()
    list(JOIN pc_libs " " pc_private)
    get_filename_component(archive "${static_name}" NAME_WE)
else()
    set(archive bitfront_static)
    if(APPLE)
        # The compiler driver already links libSystem on Darwin.
        string(REGEX REPLACE "(^| )-lSystem( |$)" " " pc_private "${pc_private}")
        string(STRIP "${pc_private}" pc_private)
    endif()
    # A framework and its name must be a single CMake link item.
    string(REPLACE "-framework " "-Wl,-framework," cmake_private "${pc_private}")
    separate_arguments(cmake_private UNIX_COMMAND "${cmake_private}")
endif()

include(CMakePackageConfigHelpers)
configure_package_config_file("${CMAKE_CURRENT_LIST_DIR}/bitfront-config.cmake.in"
    "${out}/bitfront-config.cmake" INSTALL_DESTINATION lib/cmake/bitfront
    NO_SET_AND_CHECK_MACRO)
set(link_dir lib)
set(link_flags "-lbitfront")
configure_file("${CMAKE_CURRENT_LIST_DIR}/bitfront.pc.in" "${out}/bitfront.pc" @ONLY)
set(link_dir lib-static)
set(link_flags "-l${archive} ${pc_private}")
configure_file("${CMAKE_CURRENT_LIST_DIR}/bitfront.pc.in" "${out}/bitfront-static.pc" @ONLY)
