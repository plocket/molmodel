#!/usr/bin/env bash
# Build molmodel and its dependencies on a Debian/Ubuntu system.
# Requires: sudo apt, git, curl, a C++ compiler.
# See BUILDING.md for what this does and for non-Debian alternatives.
#
# Dependency policy (matches the Dockerfile): all three dependencies
# from pinned source releases:
# - gemmi 0.6.2 (required, newer does not compile)
# - Simbody 3.9 (docs/DECISION-simbody-3.9.md)
# - OpenMM 8.6.1 (verified compatible with the OpenMMPlugin source)

set -euo pipefail

cd "$(dirname "$0")/.."
REPO_ROOT="$(pwd)"
SIMBODY_VERSION=3.9
GEMMI_VERSION=0.6.2
OPENMM_VERSION=8.6.1

# Everything this script builds is installed under one prefix, and phase 5
# points molmodel back at that same prefix. Override it only if you also
# reinstall the dependencies (e.g. PREFIX=$HOME/.local ./setup.sh).
PREFIX=${PREFIX:-/usr/local}
# Pin the library dir: on Debian/Ubuntu, GNUInstallDirs can otherwise pick
# lib/<arch-triplet> (multiarch), which would desync the install paths below.

# Extract a release tarball into third_party/. Some tar implementations
# (bsdtar, GNU tar as root) emit "Directory renamed before its status
# could be extracted" and exit nonzero on GitHub release tarballs, even
# though extraction succeeds; and some sandbox filesystems (macOS APFS)
# trigger it. So we do not trust tar's exit code: the caller verifies
# completeness afterwards via the marker file.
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

phase "installing system packages (apt)" "requires sudo; installs compilers, cmake, and build libraries"
sudo apt-get update
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y \
    build-essential cmake git curl doxygen python3 \
    libblas-dev liblapack-dev zlib1g-dev \
    libxml2-dev libffi-dev libfftw3-dev

phase "building gemmi ${GEMMI_VERSION}" "molmodel requires 0.6.x; see docs/DECISION-gemmi-vendored.md"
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
cmake --build "third_party/gemmi-${GEMMI_VERSION}" -j"$(nproc)"
sudo cmake --install "third_party/gemmi-${GEMMI_VERSION}"

phase "building simbody ${SIMBODY_VERSION}" "Ubuntu's 3.7 crashes most tests; see docs/DECISION-simbody-3.9.md"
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
cmake --build "third_party/simbody-Simbody-${SIMBODY_VERSION}" -j"$(nproc)"
sudo cmake --install "third_party/simbody-Simbody-${SIMBODY_VERSION}"
sudo ldconfig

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
cmake --build "third_party/openmm-${OPENMM_VERSION}" -j"$(nproc)"
sudo cmake --install "third_party/openmm-${OPENMM_VERSION}"
sudo ldconfig

phase "building molmodel" "links against the dependency versions built above"
# Pin Simbody and OpenMM to the versions this script installed above
# (under $PREFIX), so a stray apt-installed OpenMM (or a stale CMake cache
# that found one which was later removed) cannot hijack the build. OpenMM is
# found by molmodel's custom FindOpenMM.cmake, which caches raw paths rather
# than an imported target, so pass the paths directly.
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
    -DSimbody_DIR="$PREFIX/lib/cmake/simbody" \
    -DOpenMM_INCLUDE_DIR="$PREFIX/include" \
    -DOpenMM_LIBRARY="$PREFIX/lib/libOpenMM.so"
cmake --build build -j"$(nproc)"

echo
echo "================================================================"
echo "ALL ${PHASE_TOTAL} PHASES COMPLETE"
echo "================================================================"
echo "Build finished. To install system-wide (optional):"
echo "    sudo cmake --install build && sudo ldconfig"
echo "To run the test suite:"
echo "    ctest --test-dir build"
