cmake_minimum_required(VERSION 3.0)

project(rabbitTClust)

include(CTest)

set(CMAKE_INSTALL_PREFIX ..)
option(USE_RABBITFX "parse input fasta file with RabbitFX" OFF)
option(USE_DEBUG "print the debug information" ON)
option(USE_Timer "print the time information" ON)
option(USE_GREEDY "use greedy incremental cluster" ON)
# option(USE_LEIDEN "use Leiden community detection cluster" OFF)  # DISABLED
option(USE_DBSCAN "use DBSCAN density-based clustering" OFF)
option(BUILD_CONTAINMENT_SCC "build directed FracMinHash containment-SCC module" ON)
option(BUILD_INDEXED_MODES "build indexed budget selection and strict refinement" ON)



find_package(OpenMP REQUIRED)
if(OPENMP_FOUND)
#message("openmp found")

set(CMAKE_CXX_COMPILER "/usr/bin/g++")
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
set(EXECUTABLE_OUTPUT_PATH .)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
#set(CMAKE_CXX_FLAGS "-g -O3 -D THREADPOOL_MINHASH -D DEBUG -D Timer ${CMAKE_CXX_FLAGS}")

set(CMAKE_CXX_FLAGS "-g -O3 -Wno-format -march=native -Wno-unused-result${CMAKE_CXX_FLAGS}")

if(USE_DEBUG)
	set(CMAKE_CXX_FLAGS "-D DEBUG ${CMAKE_CXX_FLAGS}")
endif()

if(USE_Timer)
	set(CMAKE_CXX_FLAGS "-D Timer ${CMAKE_CXX_FLAGS}")
endif()

if(USE_GREEDY)
	set(CMAKE_CXX_FLAGS "-D GREEDY_CLUST ${CMAKE_CXX_FLAGS}")
endif()

# if(USE_LEIDEN)  # DISABLED
# 	set(CMAKE_CXX_FLAGS "-D LEIDEN_CLUST ${CMAKE_CXX_FLAGS}")
# 	
# 	# Find igraph library (only dependency needed)
# 	find_package(PkgConfig REQUIRED)
# 	pkg_check_modules(IGRAPH REQUIRED igraph)
# 	
# 	# Add igraph include directories
# 	include_directories(${IGRAPH_INCLUDE_DIRS})
# 	link_directories(${IGRAPH_LIBRARY_DIRS})
# endif()

if(USE_DBSCAN)
	set(CMAKE_CXX_FLAGS "-D DBSCAN_CLUST ${CMAKE_CXX_FLAGS}")
endif()

set(CMAKE_CXX_FLAGS "-D THREADPOOL_MINHASH ${CMAKE_CXX_FLAGS}")
if(USE_RABBITFX)
	set(CMAKE_CXX_FLAGS "-D RABBIT_FX ${CMAKE_CXX_FLAGS}")
	include_directories(src RabbitSketch/src RabbitFX/build/include)
	link_directories(RabbitFX/build/lib)
else()
	include_directories(src RabbitSketch/src)
endif()

# Build the pinned RabbitSketch submodule as part of RabbitTClust.  The
# upstream project used to hard-code -std=c++20 and install only a subset of
# its public headers; embedding the sources here keeps one compiler/ISA setup
# for both projects and exposes every sketch selected by --sketch.
set(RABBIT_SKETCH_SOURCES
	RabbitSketch/src/BinDash.cpp
	RabbitSketch/src/HyperLogLog.cpp
	RabbitSketch/src/Kssd.cpp
	RabbitSketch/src/MinHash.cpp
	RabbitSketch/src/MurmurHash3.cpp
	RabbitSketch/src/OrderMinHash.cpp
	RabbitSketch/src/SetSketch.cpp
	RabbitSketch/src/WeightedMinHash.cpp
	RabbitSketch/src/common.cpp
	RabbitSketch/src/fastkmv.cpp
	RabbitSketch/src/fracminhash.cpp
	RabbitSketch/src/histoSketch.cpp
	RabbitSketch/src/probmh.cpp
	RabbitSketch/src/probmh_op.cpp
	RabbitSketch/src/shuffle.cpp
	RabbitSketch/src/xxhash.c
	RabbitSketch/src/api/RuntimeInfo.cpp
)
add_library(rabbitsketch_embedded STATIC ${RABBIT_SKETCH_SOURCES})
target_include_directories(rabbitsketch_embedded PUBLIC RabbitSketch/src)
target_compile_definitions(rabbitsketch_embedded PRIVATE NOPYTHON)
# RabbitTClust's DEBUG macro controls its own diagnostics. RabbitSketch also
# uses DEBUG for very verbose estimator dumps, so keep it out of this target.
target_compile_options(rabbitsketch_embedded PRIVATE -UDEBUG)
set_target_properties(rabbitsketch_embedded PROPERTIES
	CXX_STANDARD 17
	CXX_STANDARD_REQUIRED ON
	POSITION_INDEPENDENT_CODE ON)

# Add igraph include directories for Leiden (DISABLED)
# if(USE_LEIDEN)
# 	include_directories(${IGRAPH_INCLUDE_DIRS})
# 	link_directories(${IGRAPH_LIBRARY_DIRS})
# endif()

##include_directories(src RabbitSketch/build/include RabbitFX/build/include)
#include_directories(src RabbitSketch/build/include)
#
##link_directories(RabbitSketch/build/lib RabbitFX/build/io)
#link_directories(RabbitSketch/build/lib)

aux_source_directory(src DIR_SRCS)

# The containment-SCC module has its own focused CLI and does not participate
# in the legacy GREEDY/MST/DBSCAN compile-time switch below.
list(REMOVE_ITEM DIR_SRCS "${CMAKE_CURRENT_SOURCE_DIR}/src/containment_scc.cpp")
list(REMOVE_ITEM DIR_SRCS "${CMAKE_CURRENT_SOURCE_DIR}/src/containment_scc_main.cpp")
list(REMOVE_ITEM DIR_SRCS "src/containment_scc.cpp")
list(REMOVE_ITEM DIR_SRCS "src/containment_scc_main.cpp")
list(REMOVE_ITEM DIR_SRCS "${CMAKE_CURRENT_SOURCE_DIR}/src/indexed_clustering.cpp")
list(REMOVE_ITEM DIR_SRCS "${CMAKE_CURRENT_SOURCE_DIR}/src/indexed_clustering_main.cpp")
list(REMOVE_ITEM DIR_SRCS "src/indexed_clustering.cpp")
list(REMOVE_ITEM DIR_SRCS "src/indexed_clustering_main.cpp")

# Exclude leiden.cpp from compilation (always exclude since Leiden is disabled)
list(REMOVE_ITEM DIR_SRCS "${CMAKE_CURRENT_SOURCE_DIR}/src/leiden.cpp")
# Also try relative path
list(REMOVE_ITEM DIR_SRCS "src/leiden.cpp")

if(USE_GREEDY)
add_executable(clust-greedy ${DIR_SRCS})
if(USE_RABBITFX)
	target_link_libraries(clust-greedy rabbitsketch_embedded rabbitfx z)
else()
	target_link_libraries(clust-greedy rabbitsketch_embedded z)
endif()

# elseif(USE_LEIDEN)  # DISABLED
# add_executable(clust-leiden ${DIR_SRCS})
# if(USE_RABBITFX)
# 	target_link_libraries(clust-leiden rabbitsketch_static rabbitfx z ${IGRAPH_LIBRARIES} openblas gfortran)
# else()
# 	target_link_libraries(clust-leiden rabbitsketch_static z ${IGRAPH_LIBRARIES} openblas gfortran)
# endif()

elseif(USE_DBSCAN)
add_executable(clust-dbscan ${DIR_SRCS})
if(USE_RABBITFX)
	target_link_libraries(clust-dbscan rabbitsketch_embedded rabbitfx z)
else()
	target_link_libraries(clust-dbscan rabbitsketch_embedded z)
endif()

else()
add_executable(clust-mst ${DIR_SRCS})
if(USE_RABBITFX)
	target_link_libraries(clust-mst rabbitsketch_embedded rabbitfx z)
else()
	target_link_libraries(clust-mst rabbitsketch_embedded z)
endif()
endif()

if(BUILD_CONTAINMENT_SCC OR BUILD_INDEXED_MODES)
	add_library(rabbittclust_fmh STATIC src/containment_scc.cpp)
	target_link_libraries(rabbittclust_fmh PUBLIC rabbitsketch_embedded z)
endif()

if(BUILD_CONTAINMENT_SCC)
	add_executable(clust-containment
		src/containment_scc_main.cpp)
	target_link_libraries(clust-containment rabbittclust_fmh)
	install(TARGETS clust-containment DESTINATION ./)

	if(BUILD_TESTING)
		add_executable(containment-scc-test
			tests/containment_scc_test.cpp)
		target_link_libraries(containment-scc-test rabbittclust_fmh)
		target_compile_definitions(containment-scc-test PRIVATE
			RABBITTCLUST_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/data/containment_scc")
		add_test(NAME containment-scc-test COMMAND containment-scc-test)
	endif()
endif()

if(BUILD_INDEXED_MODES)
	add_library(rabbittclust_indexed STATIC src/indexed_clustering.cpp)
	target_link_libraries(rabbittclust_indexed PUBLIC rabbittclust_fmh)
	if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
		target_link_libraries(rabbittclust_indexed PUBLIC stdc++fs)
	endif()
	add_executable(clust-budget src/indexed_clustering_main.cpp)
	target_link_libraries(clust-budget rabbittclust_indexed)
	add_executable(clust-strict src/indexed_clustering_main.cpp)
	target_compile_definitions(clust-strict PRIVATE RABBIT_STRICT_CLI)
	target_link_libraries(clust-strict rabbittclust_indexed)
	install(TARGETS clust-budget clust-strict DESTINATION ./)
	if(BUILD_TESTING)
		add_executable(indexed-clustering-test tests/indexed_clustering_test.cpp)
		target_link_libraries(indexed-clustering-test rabbittclust_indexed)
		add_test(NAME indexed-clustering-test COMMAND indexed-clustering-test)
	endif()
endif()

if(BUILD_TESTING)
	add_executable(mst-tree-format-test
		tests/mst_tree_format_test.cpp
		src/TreeFormat.cpp)
	add_test(NAME mst-tree-format-test COMMAND mst-tree-format-test)
endif()



if(USE_GREEDY)
install(TARGETS clust-greedy DESTINATION ./)
# elseif(USE_LEIDEN)  # DISABLED
# install(TARGETS clust-leiden DESTINATION ./)
elseif(USE_DBSCAN)
install(TARGETS clust-dbscan DESTINATION ./)
else()
install(TARGETS clust-mst DESTINATION ./)
endif()
