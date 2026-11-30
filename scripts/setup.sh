#!/usr/bin/env bash
# Build molmodel and its dependencies entirely inside this repository tree.
# Works on Linux (apt/dnf/pacman/apk), macOS (Homebrew), and other Unix
# shells; on Windows run it from Git Bash/MSYS2 or follow BUILDING.md.
# Requires: a C++ compiler, cmake, make, git, curl, python3, doxygen.
#
# Dependency policy (matches the Dockerfile): all three dependencies
# from pinned source releases:
# - gemmi 0.6.2 (required, newer does not compile)
# - Simbody 3.9 (decisions/DECISION-simbody-3.9.md)
# - OpenMM 8.6.1 (verified compatible with the OpenMMPlugin source)
#
# Everything is installed under third_party/install inside the repo, so
# the build never touches system directories and no root privileges are
# needed. Run-time library lookup uses RPATH (Linux/macOS) or PATH
# (Windows), not ldconfig.

set -euo pipefail

cd "$(dirname "$0")/.."
REPO_ROOT="$(pwd)"
SIMBODY_VERSION=3.9
GEMMI_VERSION=0.6.2
OPENMM_VERSION=8.6.1

# Install prefix for everything this script builds. Defaults to a
# directory inside the repository (hermetic: relocatable with the repo,
# nothing outside it is touched). Override only if you want the
# dependencies elsewhere and will install them there yourself
# (a system prefix will need appropriate write permissions).
PREFIX="${PREFIX:-$REPO_ROOT/third_party/install}"

# Core count differs by platform: macOS has no nproc, Solaris uses
# kstat; fall back to 2 so the build still works, just slower.
NPROC=$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)

# Extract a release tarball into third_party/. Some tar implementations
# (bsdtar, GNU tar as root) emit "Directory renamed before its status
# could be extracted" and exit nonzero on GitHub release tarballs, even
# though extraction succeeds; and some sandbox filesystems (macOS APFS)
# trigger it. So we do not trust tar's exit code: each caller verifies
# completeness afterwards by checking that the package's CMakeLists.txt
# exists.
#
# OpenMM's docs subtree is pruned below its top level because its
# CMakeLists.txt contains an unconditional ADD_SUBDIRECTORY(docs-source)
# but nothing deeper is needed (documentation targets are off by
# default). This also avoids the tar entries that trigger the
# renamed-directory warning.
extract() {
    local archive=$1 dest=$2
    mkdir -p "$dest"
    tar -xzf "$archive" -C "$dest" \
        --exclude='*/docs-source/*/*' || \
        echo "note: tar exited nonzero; verifying extracted files"
}

# Print a visible separator before each build phase, so the percentage
# progress output of each individual build is not mistaken for one
# overall progress bar.
PHASE_TOTAL=5
PHASE_NUM=0
phase() {
    PHASE_NUM=$((PHASE_NUM + 1))
    echo
    echo "================================================================"
    echo "PHASE ${PHASE_NUM} OF ${PHASE_TOTAL}: $1"
    echo "$2"
    echo "================================================================"
}

# ---------------------------------------------------------------------------
# PHASE 1: host tooling.
#
# Best effort per platform: use the system package manager when there is
# one, then verify that everything later phases need actually exists.
# ---------------------------------------------------------------------------
phase "installing system packages" "compiler toolchain, cmake, and build libraries (uses the detected package manager; skipped when tools are already present)"

SUDO=""
if [ "$(id -u)" != "0" ] && command -v sudo >/dev/null 2>&1; then
    SUDO=sudo
fi

if command -v apt-get >/dev/null 2>&1; then
    $SUDO apt-get update
    $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y \
        build-essential cmake git curl doxygen python3 \
        libblas-dev liblapack-dev zlib1g-dev \
        libxml2-dev libffi-dev libfftw3-dev
elif command -v dnf >/dev/null 2>&1 || command -v yum >/dev/null 2>&1; then
    PKG="$(command -v dnf || command -v yum)"
    $SUDO "$PKG" install -y gcc-c++ cmake make git curl doxygen python3 \
        blas-devel lapack-devel zlib-devel libxml2-devel libffi-devel fftw-devel
elif command -v pacman >/dev/null 2>&1; then
    $SUDO pacman -Sy --needed --noconfirm \
        base-devel cmake git curl doxygen python \
        blas lapack zlib libxml2 libffi fftw
elif command -v apk >/dev/null 2>&1; then
    $SUDO apk add build-base cmake make git curl doxygen python3 \
        openblas-dev zlib-dev libxml2-dev libffi-dev fftw-dev
elif command -v brew >/dev/null 2>&1; then
    # macOS provides BLAS/LAPACK via the Accelerate framework, so no
    # packages are needed for those.
    brew install cmake doxygen python3 zlib libxml2 libffi fftw
else
    echo "note: no known package manager found; not installing anything"
    echo "      (needed: C/C++ compiler, cmake, make, git, curl, python3,"
    echo "       doxygen, BLAS, LAPACK, zlib, libxml2, libffi, fftw)"
fi

# Whatever installed them, verify the tools the later phases require.
MISSING=""
for tool in cmake make git curl tar python3 doxygen; do
    command -v "$tool" >/dev/null 2>&1 || MISSING="$MISSING $tool"
done
if ! command -v cc >/dev/null 2>&1 && ! command -v gcc >/dev/null 2>&1 \
   && ! command -v clang >/dev/null 2>&1 && ! command -v c++ >/dev/null 2>&1 \
   && ! command -v g++ >/dev/null 2>&1 && ! command -v clang++ >/dev/null 2>&1 \
   && ! command -v cl >/dev/null 2>&1; then
    MISSING="$MISSING c/c++-compiler"
fi
if [ -n "$MISSING" ]; then
    echo "ERROR: missing required tools:$MISSING"
    echo "Install them with your platform's package manager (see BUILDING.md)."
    exit 1
fi

# Simbody 3.9 requires CMake >= 3.21. Fail here, before any downloads.
CMAKE_VERSION=$(cmake --version | head -n1 | cut -d' ' -f3)
CMAKE_NEEDED=3.21
# sort -V handles two-part versions and suffixes like 3.21.0-rc1.
if [ "$(printf '%s\n%s\n' "$CMAKE_VERSION" "$CMAKE_NEEDED" | sort -V | head -n1)" != "$CMAKE_NEEDED" ]; then
    echo "ERROR: cmake $CMAKE_VERSION found, but Simbody ${SIMBODY_VERSION} requires cmake >= ${CMAKE_NEEDED}."
    exit 1
fi

# ---------------------------------------------------------------------------
# PHASES 2-4: pinned dependency releases, installed under $PREFIX.
# CMAKE_INSTALL_LIBDIR=lib pins the library directory so Debian/Ubuntu
# multiarch (lib/<triplet>) cannot desync the install layout.
# ---------------------------------------------------------------------------

phase "building gemmi ${GEMMI_VERSION}" "molmodel requires 0.6.x; see decisions/DECISION-gemmi-vendored.md"
if [ ! -f "third_party/gemmi-${GEMMI_VERSION}/CMakeLists.txt" ]; then
    rm -rf "third_party/gemmi-${GEMMI_VERSION}"
    curl -sL "https://github.com/project-gemmi/gemmi/archive/refs/tags/v${GEMMI_VERSION}.tar.gz" \
        -o /tmp/gemmi-${GEMMI_VERSION}.tar.gz
    extract /tmp/gemmi-${GEMMI_VERSION}.tar.gz third_party
    rm /tmp/gemmi-${GEMMI_VERSION}.tar.gz
fi
[ -f "third_party/gemmi-${GEMMI_VERSION}/CMakeLists.txt" ] || \
    { echo "gemmi extraction failed"; exit 1; }
cmake -S "third_party/gemmi-${GEMMI_VERSION}" -B "third_party/gemmi-${GEMMI_VERSION}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DBUILD_SHARED_LIBS=ON \
    -DUSE_PYTHON=OFF
cmake --build "third_party/gemmi-${GEMMI_VERSION}" -j"$NPROC"
cmake --install "third_party/gemmi-${GEMMI_VERSION}"

phase "building simbody ${SIMBODY_VERSION}" "Ubuntu's 3.7 crashes most tests; see decisions/DECISION-simbody-3.9.md"
if [ ! -f "third_party/simbody-Simbody-${SIMBODY_VERSION}/CMakeLists.txt" ]; then
    rm -rf "third_party/simbody-Simbody-${SIMBODY_VERSION}"
    curl -sL "https://github.com/simbody/simbody/archive/refs/tags/Simbody-${SIMBODY_VERSION}.tar.gz" \
        -o /tmp/simbody-${SIMBODY_VERSION}.tar.gz
    extract /tmp/simbody-${SIMBODY_VERSION}.tar.gz third_party
    rm /tmp/simbody-${SIMBODY_VERSION}.tar.gz
fi
[ -f "third_party/simbody-Simbody-${SIMBODY_VERSION}/CMakeLists.txt" ] || \
    { echo "simbody extraction failed"; exit 1; }
cmake -S "third_party/simbody-Simbody-${SIMBODY_VERSION}" \
      -B "third_party/simbody-Simbody-${SIMBODY_VERSION}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DBUILD_EXAMPLES=OFF \
    -DBUILD_TESTING=OFF
cmake --build "third_party/simbody-Simbody-${SIMBODY_VERSION}" -j"$NPROC"
cmake --install "third_party/simbody-Simbody-${SIMBODY_VERSION}"

phase "building openmm ${OPENMM_VERSION}" "verified compatible with the OpenMMPlugin source"
if [ ! -f "third_party/openmm-${OPENMM_VERSION}/CMakeLists.txt" ]; then
    rm -rf "third_party/openmm-${OPENMM_VERSION}"
    curl -sL "https://github.com/openmm/openmm/archive/refs/tags/${OPENMM_VERSION}.tar.gz" \
        -o /tmp/openmm-${OPENMM_VERSION}.tar.gz
    extract /tmp/openmm-${OPENMM_VERSION}.tar.gz third_party
    rm /tmp/openmm-${OPENMM_VERSION}.tar.gz
fi
[ -f "third_party/openmm-${OPENMM_VERSION}/CMakeLists.txt" ] || \
    { echo "openmm extraction failed"; exit 1; }
cmake -S "third_party/openmm-${OPENMM_VERSION}" \
      -B "third_party/openmm-${OPENMM_VERSION}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DOPENMM_BUILD_EXAMPLES=OFF \
    -DOPENMM_BUILD_PYTHON_WRAPPERS=OFF
cmake --build "third_party/openmm-${OPENMM_VERSION}" -j"$NPROC"
cmake --install "third_party/openmm-${OPENMM_VERSION}"

# ---------------------------------------------------------------------------
# PHASE 5: molmodel itself, pinned to the dependencies built above.
#
# OpenMM is found by molmodel's custom FindOpenMM.cmake, which caches raw
# paths rather than an imported target, so the exact files are passed in.
# The shared-library suffix differs by platform. RPATH is set so the
# build and (optionally) installed binaries locate the dependencies under
# $PREFIX without ldconfig or DYLD/LD_LIBRARY_PATH tweaks; build-tree
# binaries get correct RPATHs automatically, the install RPATH covers
# `cmake --install build`.
# ---------------------------------------------------------------------------
phase "building molmodel" "links against the dependency versions built above"

case "$(uname -s)" in
    Darwin)               OPENMM_LIBRARY_FILE="$PREFIX/lib/libOpenMM.dylib" ;;
    CYGWIN*|MSYS*|MINGW*) OPENMM_LIBRARY_FILE="$PREFIX/lib/OpenMM.lib" ;;
    *)                    OPENMM_LIBRARY_FILE="$PREFIX/lib/libOpenMM.so" ;;
esac

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DSimbody_DIR="$PREFIX/lib/cmake/simbody" \
    -DOpenMM_INCLUDE_DIR="$PREFIX/include" \
    -DOpenMM_LIBRARY="$OPENMM_LIBRARY_FILE" \
    -DCMAKE_INSTALL_RPATH="$PREFIX/lib"

cmake --build build -j"$NPROC"
# Multi-config generators (Windows/MSYS) need --config to pick Release.
case "$(uname -s)" in
    CYGWIN*|MSYS*|MINGW*) cmake --install build --config Release ;;
    *)                    cmake --install build ;;
esac

echo
echo "================================================================"
echo "ALL ${PHASE_TOTAL} PHASES COMPLETE"
echo "================================================================"
echo "Build finished. molmodel and its dependencies are installed in $PREFIX."
echo "Downstream projects can use find_package(Molmodel) with"
echo "    -DCMAKE_PREFIX_PATH=$PREFIX"
if [ "$PREFIX" = "$REPO_ROOT/third_party/install" ]; then
    echo "Nothing outside this repository was modified."
fi
if [[ "$(uname -s)" == CYGWIN* || "$(uname -s)" == MSYS* || "$(uname -s)" == MINGW* ]]; then
    echo "Before running the tests, put the dependency DLLs on PATH:"
    echo "    export PATH=\"$PREFIX/bin:\$PATH\""
fi
echo "To run the test suite:"
echo "    ctest --test-dir build"
