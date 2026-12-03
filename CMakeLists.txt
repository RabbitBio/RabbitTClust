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
option(BUILD_BLOCK_GRAPH "build batch incremental homologous block graph prototype" ON)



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
foreach(block_source block_graph.cpp block_graph_main.cpp block_graph_sketch.cpp)
 list(REMOVE_ITEM DIR_SRCS "src/${block_source}" "${CMAKE_CURRENT_SOURCE_DIR}/src/${block_source}")
endforeach()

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

if(BUILD_BLOCK_GRAPH)
 add_library(rabbit_block_graph STATIC src/block_graph.cpp src/block_graph_sketch.cpp)
 target_link_libraries(rabbit_block_graph PUBLIC z rabbitsketch_embedded)
 if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
  target_link_libraries(rabbit_block_graph PUBLIC stdc++fs)
 endif()
 add_executable(block-graph src/block_graph_main.cpp)
 target_link_libraries(block-graph rabbit_block_graph)
 add_executable(block-graph-probe benchmark/233_block_graph/probe_main.cpp)
 target_link_libraries(block-graph-probe rabbit_block_graph)
 add_executable(block-graph-bridge-probe benchmark/233_block_graph/bridge_probe_main.cpp)
 target_link_libraries(block-graph-bridge-probe rabbit_block_graph)
 add_executable(block-graph-interval-probe benchmark/233_block_graph/interval_probe_main.cpp)
 target_link_libraries(block-graph-interval-probe rabbit_block_graph)
 # Small-fixture order ablation only; does not change the graph builder.
 add_executable(block-graph-order-distances benchmark/233_block_graph/order_distances.cpp)
 target_link_libraries(block-graph-order-distances rabbitsketch_embedded z)
 add_executable(block-graph-kssd-order-distances benchmark/233_block_graph/kssd_order_distances.cpp)
 target_link_libraries(block-graph-kssd-order-distances rabbitsketch_embedded z)
 if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
  target_link_libraries(block-graph-kssd-order-distances stdc++fs)
 endif()
 install(TARGETS block-graph DESTINATION ./)
 if(BUILD_TESTING)
  add_executable(block-graph-tiling-test tests/block_graph_tiling_test.cpp)
  target_include_directories(block-graph-tiling-test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
  add_test(NAME block-graph-tiling-arithmetic COMMAND block-graph-tiling-test)
  add_executable(block-graph-test tests/block_graph_test.cpp)
  target_link_libraries(block-graph-test rabbit_block_graph)
  add_test(NAME block-graph-test COMMAND block-graph-test)
  # White-box regression for retirement/renumbering before path publication;
  # keep these internal test fixtures out of the production library's API.
  add_executable(block-graph-recheck-test tests/block_graph_recheck_test.cpp src/block_graph_sketch.cpp)
  target_link_libraries(block-graph-recheck-test rabbitsketch_embedded z)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
   target_link_libraries(block-graph-recheck-test stdc++fs)
  endif()
  add_test(NAME block-graph-postcommit-recheck COMMAND block-graph-recheck-test)
  add_executable(block-graph-context-test tests/block_graph_context_test.cpp src/block_graph_sketch.cpp)
  target_link_libraries(block-graph-context-test rabbitsketch_embedded z)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
   target_link_libraries(block-graph-context-test stdc++fs)
  endif()
  add_test(NAME block-graph-observed-context COMMAND block-graph-context-test)
  add_executable(block-graph-endpoint-test tests/block_graph_endpoint_test.cpp src/block_graph_sketch.cpp)
  target_link_libraries(block-graph-endpoint-test rabbitsketch_embedded z)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
   target_link_libraries(block-graph-endpoint-test stdc++fs)
  endif()
  add_test(NAME block-graph-anchored-endpoints COMMAND block-graph-endpoint-test)
  add_executable(block-graph-posting-test tests/block_graph_posting_test.cpp src/block_graph_sketch.cpp)
  target_link_libraries(block-graph-posting-test rabbitsketch_embedded z)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
   target_link_libraries(block-graph-posting-test stdc++fs)
  endif()
  add_test(NAME block-graph-dense-posting-capacity COMMAND block-graph-posting-test)
  add_executable(block-graph-evidence-test tests/block_graph_evidence_test.cpp src/block_graph_sketch.cpp)
  target_link_libraries(block-graph-evidence-test rabbitsketch_embedded z)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
   target_link_libraries(block-graph-evidence-test stdc++fs)
  endif()
  add_test(NAME block-graph-preserved-evidence COMMAND block-graph-evidence-test)
  find_program(BLOCK_GRAPH_PYTHON NAMES python3)
  if(BLOCK_GRAPH_PYTHON)
   add_test(NAME block-graph-integration COMMAND ${BLOCK_GRAPH_PYTHON}
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/block_graph_integration.py $<TARGET_FILE:block-graph>)
   add_test(NAME block-graph-external-adapters COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_external.py)
   add_test(NAME block-graph-truth-probe COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_truth_probe.py
    $<TARGET_FILE:block-graph-probe> $<TARGET_FILE:block-graph>)
   add_test(NAME block-graph-rescue-error-audit COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_rescue_error_audit.py
    $<TARGET_FILE:block-graph>)
   add_test(NAME block-graph-order-ablation COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_order_ablation.py
    $<TARGET_FILE:block-graph-order-distances>)
   add_test(NAME block-graph-real-coordinate COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_real_graph_compare.py)
   add_test(NAME block-graph-coalescing COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/block_graph_coalesce_test.py $<TARGET_FILE:block-graph>)
   add_test(NAME block-graph-real-pair-arithmetic COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_real_pair_diagnose.py)
   add_test(NAME block-graph-real-bridge-arithmetic COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_real_bridge_diagnose.py
    $<TARGET_FILE:block-graph-bridge-probe>)
   add_test(NAME block-graph-real-remaining-arithmetic COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_real_remaining_diagnose.py)
   add_test(NAME block-graph-generalization-arithmetic COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_generalization_helpers.py
    $<TARGET_FILE:block-graph-interval-probe>)
   add_test(NAME block-graph-local-shadow COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_alf_stage_diagnosis.py
    $<TARGET_FILE:block-graph>)
   add_test(NAME block-graph-core-composition COMMAND ${BLOCK_GRAPH_PYTHON} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/233_block_graph/test_core_mechanisms.py)
  endif()
 endif()
endif()

if(BUILD_TESTING)
	add_executable(bindash-clustering-test tests/bindash_clustering_test.cpp
		src/bindash_index.cpp src/bindash_greedy.cpp src/bindash_mst.cpp src/numa_locality.cpp)
	target_link_libraries(bindash-clustering-test rabbitsketch_embedded z)
	add_test(NAME bindash-clustering-test COMMAND bindash-clustering-test)
	# Fixed-threshold connectivity for the opt-in phylogeny pipeline; this does
	# not change the production MST/Greedy entry points or their defaults.
	add_executable(bindash-components-test tests/bindash_components_test.cpp
		src/bindash_components.cpp src/bindash_index.cpp src/numa_locality.cpp)
	target_link_libraries(bindash-components-test rabbitsketch_embedded z)
	add_test(NAME bindash-components-exact COMMAND bindash-components-test)
	add_test(NAME bindash-components-thread-limit COMMAND bindash-components-test)
	set_tests_properties(bindash-components-thread-limit PROPERTIES ENVIRONMENT "OMP_THREAD_LIMIT=2")
	find_package(PythonInterp 3 QUIET)
	if(PYTHONINTERP_FOUND AND NOT USE_DBSCAN)
		if(USE_GREEDY)
			add_test(NAME bindash-presketched COMMAND ${PYTHON_EXECUTABLE}
				${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bindash_presketched.py
				--binary $<TARGET_FILE:clust-greedy> --mode greedy)
		else()
			add_test(NAME bindash-presketched COMMAND ${PYTHON_EXECUTABLE}
				${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bindash_presketched.py
				--binary $<TARGET_FILE:clust-mst> --mode mst)
		endif()
	endif()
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
