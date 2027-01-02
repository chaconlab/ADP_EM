cmake_minimum_required(VERSION 3.18)

# ADP_EM: rigid-body fitting into electron density maps.
#
#   adpem      : exhaustive 6D fitting with spherical harmonics
#   adpem_opt  : simultaneous local refinement of several fitted structures
#   pdb2vol, voltool, pdbtool, rmsd : utilities, the same sources IMODFIT, korpm, ...
#                build (chaconlib's apps/); the old driver script built them too
#
# The libraries (libadp, libfrm, libvolume, libpdb, libtools) and the command-line
# parsers come from chaconlib.
#
#   cmake -B build-gcc -DCMAKE_PREFIX_PATH=<prefix with nlopt and fftw3f>
#   cmake --build build-gcc -j
#
# Executables go to ADP_BIN_DIR (default <repo>/bin).

# Ignore compiler/linker flags inherited from the shell; project() reads them,
# so this has to run first. -DADP_USE_ENV_FLAGS=ON keeps them.
option(ADP_USE_ENV_FLAGS "Honour CXXFLAGS/CFLAGS/CPPFLAGS/LDFLAGS from the environment" OFF)
if(NOT ADP_USE_ENV_FLAGS)
  foreach(_v CXXFLAGS CFLAGS CPPFLAGS LDFLAGS)
    unset(ENV{${_v}})
  endforeach()
endif()

option(ADP_INTEL "Build with the Intel oneAPI compiler (icpx) and MKL" OFF)

if(ADP_INTEL AND NOT CMAKE_CXX_COMPILER)
  find_program(ADP_ICPX icpx)
  if(NOT ADP_ICPX)
    message(FATAL_ERROR "ADP_INTEL=ON but 'icpx' was not found. "
                        "Source the oneAPI environment or pass -DCMAKE_CXX_COMPILER=<path/to/icpx>.")
  endif()
  set(CMAKE_CXX_COMPILER ${ADP_ICPX})
endif()

project(ADP_EM VERSION 2.1 LANGUAGES CXX)

# ADP_EM_WERROR=ON turns every compiler warning into an error, chaconlib included (it is
# fetched below, so it gets the flag too). The sources build without a warning under
# gcc 13 with the flags of this file; off by default so a newer compiler that adds a
# warning does not break the build. Verification builds should turn it on.
option(ADP_EM_WERROR "Treat compiler warnings as errors" OFF)
if(ADP_EM_WERROR)
  add_compile_options(-Werror)
endif()

if(ADP_INTEL AND NOT CMAKE_CXX_COMPILER_ID MATCHES "Intel")
  message(FATAL_ERROR "ADP_INTEL=ON but the C++ compiler is '${CMAKE_CXX_COMPILER}' "
                      "(id '${CMAKE_CXX_COMPILER_ID}'), not Intel.")
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()
# Flags are given per target (those of the old sbg makefiles).
foreach(_cfg RELEASE DEBUG RELWITHDEBINFO MINSIZEREL)
  set(CMAKE_CXX_FLAGS_${_cfg} "")
endforeach()

set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(ADP_BIN_DIR "${CMAKE_SOURCE_DIR}/bin" CACHE PATH "Directory receiving the executables")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${ADP_BIN_DIR})
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(ADP_INTEL)
  set(_sfx "")
else()
  set(_sfx "_gcc")
endif()
set(SRC ${CMAKE_SOURCE_DIR}/src)

#   local checkout instead of the download:
#   cmake -B build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
set(ADP_CHACONLIB_TAG "f76789babb80cedcb79480589a6917ffc9981b23" CACHE STRING "chaconlib commit or tag to build against")
include(FetchContent)
FetchContent_Declare(chaconlib
  GIT_REPOSITORY https://github.com/chaconlab/chaconlib.git
  GIT_TAG        ${ADP_CHACONLIB_TAG})
FetchContent_MakeAvailable(chaconlib)
set(LIBSRC ${CHACONLIB_SRC})

# NLopt. The sbg tree vendored nlopt.h/nlopt.hpp next to a prebuilt libnlopt;
# here headers and library come from the same installation.
find_path(ADP_NLOPT_INCLUDE_DIR nlopt.hpp)
find_library(ADP_NLOPT_LIB nlopt)
if(NOT ADP_NLOPT_INCLUDE_DIR OR NOT ADP_NLOPT_LIB)
  message(FATAL_ERROR "NLopt is required: 'sudo apt install libnlopt-cxx-dev', "
                      "'conda install -c conda-forge nlopt', or -DCMAKE_PREFIX_PATH=<prefix>.")
endif()

# FFTW3 single precision: MKL provides it in the Intel build.
if(ADP_INTEL)
  find_path(ADP_FFTW_INCLUDE_DIR fftw3.h
            HINTS $ENV{MKLROOT}/include/fftw $ENV{MKLROOT}/include)
  if(NOT ADP_FFTW_INCLUDE_DIR)
    set(ADP_FFTW_INCLUDE_DIR "")   # not fatal: icpx -qmkl may find fftw3.h on its own
  endif()
  set(ADP_FFTW3F_LIB "")
else()
  find_path(ADP_FFTW_INCLUDE_DIR fftw3.h)
  find_library(ADP_FFTW3F_LIB fftw3f)
  if(NOT ADP_FFTW_INCLUDE_DIR OR NOT ADP_FFTW3F_LIB)
    message(FATAL_ERROR "FFTW3 single precision (libfftw3f and fftw3.h) is required: "
                        "'sudo apt install libfftw3-dev', 'conda install -c conda-forge fftw', "
                        "or -DCMAKE_PREFIX_PATH=<prefix>.")
  endif()
endif()

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
# One static library per chaconlib component, from every .cpp in it.
function(adp_add_library target dir)
  cmake_parse_arguments(A "" "OUTPUT" "SOURCES;DEFINES;OPTIONS" ${ARGN})
  if(A_SOURCES)
    list(TRANSFORM A_SOURCES PREPEND ${LIBSRC}/${dir}/)
  else()
    file(GLOB A_SOURCES CONFIGURE_DEPENDS ${LIBSRC}/${dir}/*.cpp)
  endif()
  add_library(${target} STATIC ${A_SOURCES})
  set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUTPUT})
  target_include_directories(${target} PRIVATE ${LIBSRC}/${dir}/include ${LIBSRC} ${ADP_FFTW_INCLUDE_DIR})
  target_compile_definitions(${target} PRIVATE ${A_DEFINES})
  target_compile_options(${target} PRIVATE ${A_OPTIONS})
endfunction()

# SOURCE lists absolute paths: src/ here or chaconlib's apps/.
function(adp_add_tool target)
  cmake_parse_arguments(A "" "OUTPUT" "SOURCE;DEFINES;OPTIONS;LINK_OPTIONS;LIBS" ${ARGN})
  add_executable(${target} ${A_SOURCE})
  set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUTPUT})
  target_include_directories(${target} PRIVATE ${LIBSRC} ${ADP_FFTW_INCLUDE_DIR} ${ADP_NLOPT_INCLUDE_DIR})
  target_compile_definitions(${target} PRIVATE ${A_DEFINES})
  target_compile_options(${target} PRIVATE ${A_OPTIONS})
  target_link_options(${target} PRIVATE ${A_LINK_OPTIONS})
  target_link_libraries(${target} PRIVATE ${A_LIBS} chacon::cli)
endfunction()

# ---------------------------------------------------------------------------
# Libraries: flags of the old sbg Release_gcc / Release_intel makefiles, the
# same FRODOCK and IMODFIT use. -U_FORTIFY_SOURCE is not passed: it only hid the
# libpdb sym[2] overflow, fixed in chaconlib. The Intel branch builds with
# icpx 2026.2.1.
# libadp holds code that used to be compiled inside each program, so it is built
# twice, with the flags of adpem (adp) and of adpem_opt (adp_opt).
# ---------------------------------------------------------------------------
set(_I3 -O3 -inline-level=2)
if(ADP_INTEL)
  set(_adpem_opts     -qmkl=parallel -no-multibyte-chars)
  set(_adpem_opt_opts -g ${_I3} -qmkl=parallel -no-multibyte-chars -fargument-noalias) # no -std: chacon::cli asks for C++20 (TCLAP 1.6)
else()
  set(_adpem_opts     -O3 -g -Wall -Wextra -fPIC)
  set(_adpem_opt_opts -O2 -g -Wall -Wextra -fmessage-length=0)
endif()
if(ADP_INTEL)
  adp_add_library(tools  libtools  OUTPUT tools  OPTIONS ${_I3})
  adp_add_library(pdb    libpdb    OUTPUT pdb    DEFINES VOLUME_INCLUDED OPTIONS -g ${_I3})
  adp_add_library(pdb2   libpdb    OUTPUT pdb2   OPTIONS -g ${_I3})
  adp_add_library(volume libvolume OUTPUT volume OPTIONS ${_I3} -qmkl=sequential)
  adp_add_library(frm    libfrm    OUTPUT frm    DEFINES VOLUME_INCLUDED PDB_INCLUDED OPTIONS ${_I3})
  adp_add_library(adp     libadp   OUTPUT adp     DEFINES VOLUME_INCLUDED OPTIONS ${_adpem_opts})
  adp_add_library(adp_opt libadp   OUTPUT adp_opt DEFINES VOLUME_INCLUDED OPTIONS ${_adpem_opt_opts})
else()
  adp_add_library(tools  libtools  OUTPUT tools_gcc
    OPTIONS -O2 -Wall -Wextra -fmessage-length=0 -fno-omit-frame-pointer)
  adp_add_library(pdb    libpdb    OUTPUT pdb_gcc DEFINES VOLUME_INCLUDED
    OPTIONS -O2 -g -Wall -Wextra -fmessage-length=0)
  adp_add_library(pdb2   libpdb    OUTPUT pdb2_gcc
    OPTIONS -O2 -g -Wall -Wextra -fmessage-length=0)
  adp_add_library(volume libvolume OUTPUT volume_gcc
    OPTIONS -O3 -g -Wall -Wextra -fmessage-length=0 -fPIC)
  adp_add_library(frm    libfrm    OUTPUT frm_gcc DEFINES VOLUME_INCLUDED PDB_INCLUDED
    OPTIONS -O2 -g -Wall -Wextra -fno-omit-frame-pointer)
  adp_add_library(adp     libadp   OUTPUT adp_gcc     DEFINES VOLUME_INCLUDED OPTIONS ${_adpem_opts})
  adp_add_library(adp_opt libadp   OUTPUT adp_opt_gcc DEFINES VOLUME_INCLUDED OPTIONS ${_adpem_opt_opts})
endif()

# ---------------------------------------------------------------------------
# adpem, adpem_opt. The old GCC links were -static; that needs static runtimes
# and a static libnlopt, which conda and most distributions do not ship, so the
# GCC programs link dynamically here.
# ---------------------------------------------------------------------------
set(ADPEM_SOURCES adpem.cpp options.cpp maps.cpp search.cpp refine.cpp output.cpp)
list(TRANSFORM ADPEM_SOURCES PREPEND ${SRC}/adpem/)
if(ADP_INTEL)
  adp_add_tool(adpem OUTPUT adpem SOURCE ${ADPEM_SOURCES}
    DEFINES VOLUME_INCLUDED
    OPTIONS ${_adpem_opts}
    LINK_OPTIONS -qmkl=parallel
    LIBS adp frm volume pdb tools ${ADP_NLOPT_LIB})
  adp_add_tool(adpem_opt OUTPUT adpem_opt SOURCE ${SRC}/adpem_opt/main.cpp
    DEFINES VOLUME_INCLUDED
    OPTIONS ${_adpem_opt_opts}
    LINK_OPTIONS -qmkl=parallel -O3
    LIBS adp_opt volume pdb tools ${ADP_NLOPT_LIB})
else()
  adp_add_tool(adpem OUTPUT adpem_gcc SOURCE ${ADPEM_SOURCES}
    DEFINES VOLUME_INCLUDED
    OPTIONS ${_adpem_opts}
    LINK_OPTIONS -no-pie
    LIBS adp frm volume pdb tools ${ADP_FFTW3F_LIB} ${ADP_NLOPT_LIB})
  adp_add_tool(adpem_opt OUTPUT adpem_opt_gcc SOURCE ${SRC}/adpem_opt/main.cpp
    DEFINES VOLUME_INCLUDED
    OPTIONS ${_adpem_opt_opts}
    LIBS adp_opt volume pdb tools ${ADP_NLOPT_LIB} ${ADP_FFTW3F_LIB})
endif()

# ---------------------------------------------------------------------------
# pdb2vol, voltool, rmsd, pdbtool: chaconlib's apps/, with the flags IMODFIT gives
# them. voltool never had an Intel configuration, so it is GCC only, as in IMODFIT.
# ---------------------------------------------------------------------------
if(ADP_INTEL)
  adp_add_tool(pdb2vol OUTPUT pdb2vol SOURCE ${CHACONLIB_APPS}/pdb2vol/pdb2vol.cpp
    DEFINES VOLUME_INCLUDED
    OPTIONS ${_I3} -qmkl=sequential LINK_OPTIONS -qmkl=sequential -O3
    LIBS volume pdb tools)
  adp_add_tool(rmsd OUTPUT rmsd SOURCE ${CHACONLIB_APPS}/rmsd/rmsd.cpp
    OPTIONS -g ${_I3} LINK_OPTIONS -O3 LIBS pdb2 tools)
  adp_add_tool(pdbtool OUTPUT pdb SOURCE ${CHACONLIB_APPS}/pdb/pdb.cpp
    OPTIONS ${_I3} LINK_OPTIONS -O3 LIBS pdb2 tools)
else()
  adp_add_tool(pdb2vol OUTPUT pdb2vol_gcc SOURCE ${CHACONLIB_APPS}/pdb2vol/pdb2vol.cpp
    DEFINES VOLUME_INCLUDED
    OPTIONS -O3 -g -Wall -Wextra -fmessage-length=0
    LIBS volume ${ADP_FFTW3F_LIB} pdb tools)
  adp_add_tool(voltool OUTPUT voltool_gcc SOURCE ${CHACONLIB_APPS}/voltool/voltool.cpp
    DEFINES VOLUME_INCLUDED
    OPTIONS -O3 -g -Wall -Wextra -fmessage-length=0
    LIBS volume ${ADP_FFTW3F_LIB} pdb tools)
  adp_add_tool(rmsd OUTPUT rmsd_gcc SOURCE ${CHACONLIB_APPS}/rmsd/rmsd.cpp
    OPTIONS -O3 -g -Wall -Wextra -fmessage-length=0 LIBS pdb2 tools)
  adp_add_tool(pdbtool OUTPUT pdbtool_gcc SOURCE ${CHACONLIB_APPS}/pdb/pdb.cpp
    OPTIONS -O2 -g -Wall -Wextra -fmessage-length=0 LIBS pdb2 tools)
endif()

enable_testing()
add_test(NAME golden COMMAND ${CMAKE_SOURCE_DIR}/tests/golden/check.sh -b ${ADP_BIN_DIR})

# libpdb reads mmCIF and gzip files through chaconlib's libstructio (gemmi);
# every libpdb target this build defines links it (chaconlib REFACTOR.md).
foreach(_t pdb pdb2)
  if(TARGET ${_t})
    target_link_libraries(${_t} PUBLIC chacon::structio)
  endif()
endforeach()
