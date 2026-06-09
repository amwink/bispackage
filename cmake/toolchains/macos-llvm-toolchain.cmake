# cmake/toolchains/macos-llvm-toolchain.cmake
set(CMAKE_C_COMPILER "/opt/homebrew/Cellar/llvm-latest/bin/clang" CACHE STRING "")
set(CMAKE_CXX_COMPILER "/opt/homebrew/Cellar/llvm-latest/bin/clang++" CACHE STRING "")

# Correct rpath and lib paths
set(CMAKE_LIBRARY_PATH "/opt/homebrew/Cellar/llvm-latest/lib" "/opt/homebrew/Cellar/llvm-latest/lib/c++")

# Correct rpath and lib paths
set(CMAKE_EXE_LINKER_FLAGS "-L/opt/homebrew/Cellar/llvm-latest/lib -Wl,-rpath,/opt/homebrew/Cellar/llvm-latest/lib" CACHE STRING "")
