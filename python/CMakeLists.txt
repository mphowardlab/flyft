find_package(Python COMPONENTS Interpreter Development REQUIRED)
find_package(pybind11 CONFIG REQUIRED)

add_subdirectory(flyft)
if(FLYFT_TESTING)
    add_subdirectory(tests)
endif()
