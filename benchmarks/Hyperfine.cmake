# Hyperfine runs on the build host. Use upstream release archives, not a Rust toolchain.
set(version 2.0.0)
set(sha_x86_64_linux 38e59087bd65520930a13cf513d8a493b7043741e8ad62349a8a9929eb61bc5c)
set(sha_aarch64_linux f0591c2cb8f66f2d2624d23979cf96dc99a67cb935f9925c82b9a4e3ffe5b2e1)
set(sha_x86_64_darwin 8afe204926afefa406ad320cef0672b739e5f676c623fbd6d43d779bacd684e3)
set(sha_aarch64_darwin 590b839cfea386b384ce0b42d16daf2910277cf30950656194bb3a5f20dea81e)
set(sha_x86_64_windows 3dec51acee1060908e67948838d6bc0a7aacde0774acebfa4afb220dcf0bc078)
set(sha_aarch64_windows c2d2568368d32d0f2a000e604e10cd9fa8d98e2d04cb78f2aa7ab1a8c11b8118)
string(TOLOWER "${CMAKE_HOST_SYSTEM_PROCESSOR}" arch)
string(TOLOWER "${CMAKE_HOST_SYSTEM_NAME}" os)
if(arch STREQUAL "amd64")
  set(arch x86_64)
elseif(arch STREQUAL "arm64")
  set(arch aarch64)
endif()
set(hash "${sha_${arch}_${os}}")
if(NOT hash)
  message(FATAL_ERROR "No Hyperfine archive for ${os}/${arch}. Set HYPERFINE_EXECUTABLE manually.")
endif()
set(archive_linux unknown-linux-musl.tar.gz)
set(archive_darwin apple-darwin.tar.gz)
set(archive_windows pc-windows-msvc.zip)
set(asset "hyperfine-v${version}-${arch}-${archive_${os}}")
CPMAddPackage(
  NAME hyperfine
  VERSION ${version}
  URL "https://github.com/sharkdp/hyperfine/releases/download/v${version}/${asset}"
  URL_HASH "SHA256=${hash}"
  DOWNLOAD_ONLY YES)
set(HYPERFINE_EXECUTABLE "${hyperfine_SOURCE_DIR}/hyperfine")
if(CMAKE_HOST_WIN32)
  string(APPEND HYPERFINE_EXECUTABLE ".exe")
endif()
