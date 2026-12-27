# 同步检查求解器和 yaml-cpp

在 macOS、Apple Clang 21 和 libc++ 上，在新的目录中配置。`YAML_SRC`
指向本地已解压的 [yaml-cpp 0.9.0](https://github.com/jbeder/yaml-cpp/releases/tag/yaml-cpp-0.9.0)
源代码。此次使用 GitHub 标签归档的 SHA-256 为
`25cb043240f828a8c51beb830569634bc7ac603978e0f69d6b63558dadefd49a`。
另用同一套命令复核了项目固定的
[0.8.0 提交](https://github.com/jbeder/yaml-cpp/tree/f7320141120f720aecc4c32be25586e7da9eb978)，
提交归档的 SHA-256 为
`2fd3bf695ccc056835a70dd6d3046312cc1004e8338b8b5c91646918a27b7ef6`。
该提交声明兼容 CMake 3.4。在 CMake 4.5.2 上直接加载会被拒绝。
[依赖配置](../cmake/FIND_YAML_CPP.cmake)按
[CMake 对嵌入第三方工程的建议](https://cmake.org/cmake/help/latest/variable/CMAKE_POLICY_VERSION_MINIMUM.html)
仅在引入源码时将兼容级别下限设为 3.5，保留调用方设置的更高下限。
用本地源码路径和离线 FetchContent 均编译通过。

```sh
cmake -S . -B build-check -G Ninja \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo -DHREATS_BUILD_TESTS=ON \
  -DEONCARDIO1D_YAML_SOURCE_DIR="$YAML_SRC" \
  -DYAML_CPP_BUILD_TESTS=OFF -DYAML_CPP_BUILD_TOOLS=OFF \
  -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF -DEON_LEGACY_SST=OFF \
  -DUSE_OpenMP=OFF -DHREATS_STRICT_FP=ON -DHREATS_NATIVE=OFF \
  -DCMAKE_CXX_FLAGS_RELWITHDEBINFO="-O1 -gline-tables-only -DNDEBUG -fno-fast-math -ffp-contract=off" \
  -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all"
cmake --build build-check --parallel 4
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1 \
  OMP_NUM_THREADS=1 ctest --test-dir build-check --output-on-failure -j 3
```

先前将已检测的 C++ 程序链接到系统预编译 yaml-cpp 0.9.0 动态库时，
`kelvin-voigt` 和 `coupling-cell-residual` 两项在 yaml-cpp 的
`node_data::get` 附近报 `container-overflow`。
[Clang 的说明](https://clang.llvm.org/docs/AddressSanitizer.html#container-overflow-detection)
列出只检测部分代码时容器注解导致误报的可能。改为在上述构建中从同版本源码
一起编译后，两项均通过，0.9.0 和 0.8.0 的整套 98 项均未复现。新增覆盖包括 Kroon 和 Reymond 变径网络的解析解、逐步残差和失败恢复，以及节点消元、记忆场收敛判据和截锥摩擦积分。未屏蔽报告或禁用容器检测。
这个对照无法单独证明先前报告的根因。

覆盖范围是串行原生 C++ 路径。不含 OpenMP 数据竞争检查、旧 Fortran/FFTW
树或可选的 EONCardio0D。Python 回归需安装 PyYAML，频域检查另需 NumPy
和 SciPy。`ctest -N` 可核对本机实际注册的用例。
