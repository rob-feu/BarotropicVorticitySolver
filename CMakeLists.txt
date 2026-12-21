cmake_minimum_required(VERSION 3.23)

project(BarotropicVorticitySolver)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON) # for connection to vs

find_package(Eigen3 REQUIRED)

# Library headers
file(GLOB_RECURSE LIBRARY_HDRS CONFIGURE_DEPENDS "include/BarotropicVorticitySolver/*.h")
# Library source
file(GLOB_RECURSE LIBRARY_SRCS CONFIGURE_DEPENDS "src/*.cpp")

add_library(${PROJECT_NAME} STATIC ${LIBRARY_SRCS} ${LIBRARY_HDRS})

target_link_libraries(${PROJECT_NAME} PUBLIC Eigen3::Eigen)
    
target_include_directories(${PROJECT_NAME} PUBLIC $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/include>
                                                  $<INSTALL_INTERFACE:include>)

install(DIRECTORY ${CMAKE_SOURCE_DIR}/include DESTINATION .)
install(TARGETS ${PROJECT_NAME} EXPORT ${PROJECT_NAME}Config)
install(EXPORT ${PROJECT_NAME}Config DESTINATION share/${PROJECT_NAME}/cmake)

# Test
# TODO: add gtest to handle unit tests
option(BUILD_TESTS "Build unit tests" ON)

if(BUILD_TESTS)
    find_package(GTest REQUIRED)
    enable_testing()

    file(GLOB_RECURSE TEST_SRCS CONFIGURE_DEPENDS "test/*.cpp")
    add_executable(${PROJECT_NAME}_test ${TEST_SRCS})

    target_link_libraries(${PROJECT_NAME}_test PRIVATE ${PROJECT_NAME} GTest::gtest_main)

    include(GoogleTest)
    gtest_discover_tests(${PROJECT_NAME}_test)
endif()