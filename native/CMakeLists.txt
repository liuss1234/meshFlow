cmake_minimum_required(VERSION 3.24)
project(meshflow_native LANGUAGES CXX)

# 未显式指定构建类型时默认使用 Release：几何导入、预览三角化与视口拾取
# 涉及百万级三角片循环，Debug/未优化构建会明显拖慢交互。
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_AUTOMOC ON)

if(MSVC)
  add_compile_options(/W4 /permissive-)
else()
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

option(MESHFLOW_BUILD_CLI "Build the native CLI" ON)
option(MESHFLOW_BUILD_GUI "Build the Qt GUI" ON)

option(MESHFLOW_WITH_GMSH "Build optional Gmsh CAD and fill provider" ON)
add_library(meshflow_core
  src/mesh.cpp
  src/polymesh.cpp
  src/recipe.cpp
  src/geometry.cpp
  src/geometry_cache.cpp
  src/parallel.cpp
  src/surface_check.cpp
  src/meshing.cpp
  src/polyhedral.cpp
  src/dual.cpp
  src/fv_contacts.cpp
  src/dual_grading.cpp
  src/dual_joint.cpp
  src/backend.cpp
  src/imprint.cpp
  src/layer_dual.cpp
  src/improve.cpp
  src/layer_core.cpp
  src/polygon_layers.cpp
  src/local_balance.cpp
  src/prism.cpp
  src/round.cpp
  src/providers.cpp
  src/multi_region.cpp
  src/freeform.cpp
  src/checks.cpp
  src/export.cpp
  src/runner.cpp
)

target_include_directories(meshflow_core PUBLIC include)
# The provider is an isolated process. No Netgen/OpenFOAM code is linked.
find_package(Qt6 REQUIRED COMPONENTS Core)
target_link_libraries(meshflow_core PRIVATE Qt6::Core)
target_compile_definitions(meshflow_core PRIVATE QT_NO_KEYWORDS MESHFLOW_PROVIDER_FILE="${CMAKE_CURRENT_SOURCE_DIR}/backends/worker.py")

# OCCT 头文件在严格 ANSI 模式下依赖 M_PI，需要显式开启 MinGW 数学常量。
target_compile_definitions(meshflow_core PUBLIC _USE_MATH_DEFINES)

# 配方 JSON 解析依赖 nlohmann_json（MSYS2: mingw-w64-ucrt-x86_64-nlohmann-json）。
find_package(nlohmann_json REQUIRED)
target_link_libraries(meshflow_core PUBLIC nlohmann_json::nlohmann_json)

# 几何内核 OCCT（MSYS2 opencascade）与体网格生成器 gmsh 5.0.0
# （本机 UCRT64 源码构建，头文件与导入库路径见下方 MESHFLOW_GMSH_*）。
find_package(OpenCASCADE REQUIRED)
target_include_directories(meshflow_core PUBLIC ${OpenCASCADE_INCLUDE_DIR})
target_link_directories(meshflow_core PUBLIC ${OpenCASCADE_LIBRARY_DIR})

get_filename_component(_meshflow_toolchain_bin "${CMAKE_CXX_COMPILER}" DIRECTORY)
get_filename_component(_meshflow_toolchain_prefix "${_meshflow_toolchain_bin}" DIRECTORY)

# gmsh 5.0.0（本机 UCRT64 源码构建，安装前缀见 MESHFLOW_GMSH_ROOT）。
# 源码、构建脚本与 Windows 宏冲突补丁位于 C:/Users/25832/Desktop/gmsh2/gmsh-5.0.0。
set(MESHFLOW_GMSH_ROOT "C:/Users/25832/Desktop/gmsh2/gmsh-5.0.0/install-ucrt64"
    CACHE PATH "gmsh 5.0.0 (UCRT64) install prefix")
set(MESHFLOW_GMSH_INCLUDE "${MESHFLOW_GMSH_ROOT}/include"
    CACHE PATH "gmsh include directory")
set(MESHFLOW_GMSH_LIBRARY "${MESHFLOW_GMSH_ROOT}/lib/gmsh.dll.lib"
    CACHE FILEPATH "gmsh import library")

find_path(MESHFLOW_CGNS_INCLUDE cgnslib.h PATHS "${_meshflow_toolchain_prefix}/include" NO_DEFAULT_PATH)
find_library(MESHFLOW_CGNS_LIBRARY cgns PATHS "${_meshflow_toolchain_prefix}/lib" NO_DEFAULT_PATH)
if(MESHFLOW_WITH_GMSH AND (NOT EXISTS "${MESHFLOW_GMSH_INCLUDE}/gmsh.h" OR NOT EXISTS "${MESHFLOW_GMSH_LIBRARY}"))
  message(FATAL_ERROR "gmsh headers/library not found under ${MESHFLOW_GMSH_ROOT}")
endif()
if(NOT MESHFLOW_CGNS_INCLUDE OR NOT MESHFLOW_CGNS_LIBRARY)
  message(FATAL_ERROR "CGNS headers/library not found under ${_meshflow_toolchain_prefix}")
endif()

target_include_directories(meshflow_core PUBLIC ${MESHFLOW_CGNS_INCLUDE})
if(MESHFLOW_WITH_GMSH)
  add_library(meshflow_gmsh_provider INTERFACE)
  target_include_directories(meshflow_gmsh_provider INTERFACE ${MESHFLOW_GMSH_INCLUDE})
  target_link_libraries(meshflow_gmsh_provider INTERFACE ${MESHFLOW_GMSH_LIBRARY})
  target_compile_definitions(meshflow_core PRIVATE MESHFLOW_HAS_GMSH=1)
  target_sources(meshflow_core PRIVATE src/gmsh_adapter.cpp src/pins.cpp)
  target_link_libraries(meshflow_core PRIVATE meshflow_gmsh_provider)
  if(WIN32)
    # Windows 运行时把 gmsh.dll 放到构建目录，供测试与可执行文件直接加载。
    configure_file("${MESHFLOW_GMSH_ROOT}/lib/gmsh.dll"
                   "${CMAKE_CURRENT_BINARY_DIR}/gmsh.dll" COPYONLY)
  endif()
else()
  target_sources(meshflow_core PRIVATE src/no_gmsh.cpp)
endif()
target_link_libraries(meshflow_core PUBLIC
  TKernel TKMath TKG2d TKG3d TKGeomBase TKBRep TKGeomAlgo TKTopAlgo TKPrim TKMesh TKBO
  TKCDF TKLCAF TKCAF TKVCAF TKXSBase TKDESTEP TKXCAF
  ${MESHFLOW_CGNS_LIBRARY}
)

if(MESHFLOW_BUILD_CLI)
  add_executable(meshflow src/cli/main.cpp)
  target_link_libraries(meshflow PRIVATE meshflow_core)
  if(MINGW)
    target_link_options(meshflow PRIVATE -municode)
  endif()
endif()

if(MESHFLOW_BUILD_GUI)
  find_package(Qt6 REQUIRED COMPONENTS Widgets OpenGLWidgets)
  add_library(meshflow_widgets STATIC
    src/gui/MainWindow.cpp src/gui/MainWindow.hpp
    src/gui/Workflow.cpp src/gui/Workflow.hpp
    src/gui/RegionPreview.cpp src/gui/RegionPreview.hpp
    src/gui/Icons.cpp src/gui/Icons.hpp
    src/gui/Viewport.cpp src/gui/Viewport.hpp
    src/gui/Section.cpp src/gui/Section.hpp)
  target_include_directories(meshflow_widgets PUBLIC src/gui)
  target_link_libraries(meshflow_widgets PUBLIC meshflow_core Qt6::Widgets Qt6::OpenGLWidgets)
  foreach(example box.step box.recipe.json layers.recipe.json pipe.step pipe.recipe.json annulus.step annulus.recipe.json slit.step slit.recipe.json
                  elbow.step elbow.recipe.json pins.step pins.recipe.json freeform.step freeform.recipe.json)
    if(CMAKE_RUNTIME_OUTPUT_DIRECTORY)
      configure_file(examples/polyhedra/${example} "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/examples/polyhedra/${example}" COPYONLY)
    else()
      configure_file(examples/polyhedra/${example} examples/polyhedra/${example} COPYONLY)
    endif()
  endforeach()
  add_executable(meshflow_gui WIN32 src/gui/main_gui.cpp)
  target_link_libraries(meshflow_gui PRIVATE meshflow_widgets)
  add_test(NAME gui_smoke
    COMMAND meshflow_gui --smoke)
  set_tests_properties(gui_smoke PROPERTIES
    ENVIRONMENT "QT_QPA_PLATFORM=offscreen")

  add_executable(gui_size_tests tests/test_size_hint.cpp)
  target_link_libraries(gui_size_tests PRIVATE meshflow_widgets)
  add_test(NAME gui_size COMMAND gui_size_tests)
  set_tests_properties(gui_size PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen" TIMEOUT 120)

  add_executable(gui_pick_tests tests/test_gui_pick.cpp)
  target_link_libraries(gui_pick_tests PRIVATE meshflow_widgets)
  add_test(NAME gui_pick COMMAND gui_pick_tests)
  set_tests_properties(gui_pick PROPERTIES
    ENVIRONMENT "QT_QPA_PLATFORM=offscreen")

  add_test(NAME gui_pick_hidpi COMMAND gui_pick_tests)
  set_tests_properties(gui_pick_hidpi PROPERTIES
    ENVIRONMENT "QT_QPA_PLATFORM=offscreen;QT_SCALE_FACTOR=2")

  add_executable(gui_workflow_tests tests/test_gui_workflow.cpp)
  target_link_libraries(gui_workflow_tests PRIVATE meshflow_widgets)
  add_test(NAME gui_workflow COMMAND gui_workflow_tests)
  set_tests_properties(gui_workflow PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen" TIMEOUT 180)

  add_executable(gui_ux_tests tests/test_gui_ux.cpp)
  target_link_libraries(gui_ux_tests PRIVATE meshflow_widgets)
  add_test(NAME gui_ux COMMAND gui_ux_tests)
  set_tests_properties(gui_ux PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen" TIMEOUT 180)

  add_executable(gui_run_tests tests/test_gui_run.cpp)
  target_link_libraries(gui_run_tests PRIVATE meshflow_widgets)
  add_test(NAME gui_run COMMAND gui_run_tests)
  set_tests_properties(gui_run PROPERTIES
    ENVIRONMENT "QT_QPA_PLATFORM=offscreen"
    TIMEOUT 180)
endif()

enable_testing()
add_executable(meshflow_tests tests/test_mesh.cpp)
target_link_libraries(meshflow_tests PRIVATE meshflow_core)
add_test(NAME core COMMAND meshflow_tests)

add_executable(polymesh_tests tests/test_polymesh.cpp)
target_link_libraries(polymesh_tests PRIVATE meshflow_core)
add_test(NAME polymesh COMMAND polymesh_tests)

add_executable(recipe_tests tests/test_recipe.cpp)
target_link_libraries(recipe_tests PRIVATE meshflow_core)
add_test(NAME recipe COMMAND recipe_tests)

add_executable(geometry_tests tests/test_geometry.cpp)
target_link_libraries(geometry_tests PRIVATE meshflow_core)
add_test(NAME geometry COMMAND geometry_tests)

add_executable(checks_tests tests/test_checks.cpp)
target_link_libraries(checks_tests PRIVATE meshflow_core)
add_test(NAME checks COMMAND checks_tests)

add_executable(export_tests tests/test_export.cpp)
target_link_libraries(export_tests PRIVATE meshflow_core)
add_test(NAME export COMMAND export_tests)

add_executable(runner_tests tests/test_runner.cpp)
target_link_libraries(runner_tests PRIVATE meshflow_core)
add_test(NAME runner COMMAND runner_tests)

add_executable(bend_pin_tests tests/test_bend_pins.cpp)
target_link_libraries(bend_pin_tests PRIVATE meshflow_core)
add_test(NAME bend_pin_layers COMMAND bend_pin_tests
  "${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/elbow.recipe.json"
  "${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/pins.recipe.json")

add_executable(round_tests tests/test_round.cpp)
target_link_libraries(round_tests PRIVATE meshflow_core)
add_test(NAME round_layers COMMAND round_tests
  "${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/pipe.recipe.json"
  "${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/annulus.recipe.json")

add_executable(prism_tests tests/test_prism.cpp)
target_link_libraries(prism_tests PRIVATE meshflow_core)
add_test(NAME prism COMMAND prism_tests "${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/layers.recipe.json")

add_executable(freeform_tests tests/test_freeform.cpp)
target_link_libraries(freeform_tests PRIVATE meshflow_core)
add_test(NAME freeform_layers COMMAND freeform_tests
  "${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/freeform.recipe.json")

if(MESHFLOW_BUILD_CLI)
  add_executable(cli_tests tests/test_cli.cpp)
  target_link_libraries(cli_tests PRIVATE meshflow_core Qt6::Core)
  add_test(NAME cli COMMAND cli_tests
    "$<TARGET_FILE:meshflow>"
    "${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/box.step"
    "${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/box.recipe.json")
  set_tests_properties(cli PROPERTIES TIMEOUT 240 LABELS "cli")
endif()

if(MESHFLOW_BUILD_GUI)
  set_tests_properties(gui_smoke gui_size gui_pick gui_pick_hidpi gui_workflow gui_run
    PROPERTIES LABELS "gui")
  set_tests_properties(gui_smoke gui_pick gui_pick_hidpi PROPERTIES TIMEOUT 60)
endif()
set_tests_properties(core polymesh recipe checks export PROPERTIES LABELS "unit")
set_tests_properties(geometry runner bend_pin_layers round_layers prism freeform_layers
  PROPERTIES LABELS "mesh")
set_tests_properties(core polymesh recipe checks export PROPERTIES TIMEOUT 60)
set_tests_properties(geometry PROPERTIES TIMEOUT 120)
set_tests_properties(runner bend_pin_layers round_layers prism freeform_layers
  PROPERTIES TIMEOUT 180)
