cmake_minimum_required(VERSION 3.20)
project(TriclinicQMMM_ESP LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(MPI REQUIRED COMPONENTS CXX)
find_package(OpenMP QUIET)

# Locate FFTW3 (supports CMake config, FindFFTW3, or pkg-config)
find_package(FFTW3 QUIET)
if(NOT FFTW3_FOUND)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(FFTW3 REQUIRED IMPORTED_TARGET fftw3)
    else()
        find_path(FFTW3_INCLUDE_DIR NAMES fftw3.h REQUIRED)
        find_library(FFTW3_LIBRARY NAMES fftw3 REQUIRED)
        add_library(PkgConfig::FFTW3 UNKNOWN IMPORTED)
        set_target_properties(PkgConfig::FFTW3 PROPERTIES
            IMPORTED_LOCATION "${FFTW3_LIBRARY}"
            INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIR}"
        )
    endif()
endif()

set(FFTW3_TARGET "")
if(TARGET FFTW3::fftw3)
    set(FFTW3_TARGET FFTW3::fftw3)
elseif(TARGET PkgConfig::FFTW3)
    set(FFTW3_TARGET PkgConfig::FFTW3)
endif()

# Shared compiler optimization flags
add_library(md_common_opts INTERFACE)
target_include_directories(md_common_opts INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(md_common_opts INTERFACE MPI::MPI_CXX ${FFTW3_TARGET})
if(OpenMP_CXX_FOUND)
    target_link_libraries(md_common_opts INTERFACE OpenMP::OpenMP_CXX)
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
    target_compile_options(md_common_opts INTERFACE
        $<$<CONFIG:Release>:-O3 -march=native -ffp-contract=fast -Wall -Wextra>
        $<$<CONFIG:Debug>:-O0 -g -Wall -Wextra>
    )
endif()

# Executable 1: Pure-MM MPI Driver (32-byte cache-aligned structs + 4-way unrolled LJ)
add_executable(mm_mpi
    main_mm_mpi.cpp
    triclinic_md_aligned.hpp
    triclinic_mpi_domain.hpp
)
target_link_libraries(mm_mpi PRIVATE md_common_opts)

# Executable 2: QM/MM MPI Driver (ESP Prolate & Smooth PME + Decoupling + Charge Response)
add_executable(qmmm_mpi
    main_qmmm_mpi.cpp
    qmmm_nlist.hpp
    qmmm_mpi_driver.hpp
    esp_prolate_solver_pot.hpp
    pme_bspline_solver.hpp
    qmmm_esp_decoupling.hpp
    qmmm_dynamic_charges.hpp
    qmmm_charge_response.hpp
)
target_link_libraries(qmmm_mpi PRIVATE md_common_opts)
