# Building molmodel

## Debian/Ubuntu

You can build in a Docker container that is using Debian or Ubuntu, or directly
on a computer with the Debian or Ubuntu operating system.

### Option 1: Docker

```bash
docker build -t molmodel .
docker run --rm molmodel          # runs a smoke-test program
docker run -it --rm molmodel bash # shell with molmodel built and installed
```

The image builds gemmi 0.6.2, Simbody 3.9, and OpenMM 8.6.1 from pinned
source releases. See decisions/DECISION-simbody-3.9.md for why Simbody is
pinned.

### Option 2: Direct build (any Linux distribution, macOS, Windows)

`scripts/setup.sh` does the same thing as the Dockerfile, natively, on
any Unix-like host (and from Git Bash/MSYS2 on Windows): it installs the
platform's build packages when it recognizes the package manager, then
fetches and builds gemmi 0.6.2, Simbody 3.9, and OpenMM 8.6.1 under
`third_party/`, and builds molmodel.

Everything installs into `third_party/install` **inside the repository**:
nothing outside the repo tree is modified, no root privileges are needed,
and run-time library lookup uses RPATH (Linux/macOS) or PATH (Windows)
rather than ldconfig. To relocate the install (and rebuild the
dependencies yourself), set `PREFIX`, e.g. `PREFIX=/opt/simtk ./scripts/setup.sh`.

```bash
./scripts/setup.sh
```

By hand, the steps are (PREFIX below is `third_party/install` by
absolute path; substitute your own if you set one):

```bash
# 1. System packages (Debian/Ubuntu; see the next section for other
#    platforms' package names)
sudo apt install -y build-essential cmake git curl doxygen python3 \
    libblas-dev liblapack-dev zlib1g-dev \
    libxml2-dev libffi-dev libfftw3-dev

PREFIX="$PWD/third_party/install"

# 2. gemmi 0.6.2, built in place under third_party/
mkdir -p third_party
curl -sL https://github.com/project-gemmi/gemmi/archive/refs/tags/v0.6.2.tar.gz -o /tmp/gemmi.tar.gz
tar -xzf /tmp/gemmi.tar.gz -C third_party/ && rm /tmp/gemmi.tar.gz
cmake -S third_party/gemmi-0.6.2 -B third_party/gemmi-0.6.2 \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_INSTALL_LIBDIR=lib -DBUILD_SHARED_LIBS=ON -DUSE_PYTHON=OFF
cmake --build third_party/gemmi-0.6.2 -j"$(nproc)"
cmake --install third_party/gemmi-0.6.2

# 3. Simbody 3.9 from source. Do not use Ubuntu's libsimbody-dev (3.7);
#    it crashes most of molmodel's test suite.
curl -sL https://github.com/simbody/simbody/archive/refs/tags/Simbody-3.9.tar.gz -o /tmp/simbody.tar.gz
tar -xzf /tmp/simbody.tar.gz -C third_party/ && rm /tmp/simbody.tar.gz
cmake -S third_party/simbody-Simbody-3.9 -B third_party/simbody-Simbody-3.9 \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DBUILD_EXAMPLES=OFF -DBUILD_TESTING=OFF
cmake --build third_party/simbody-Simbody-3.9 -j"$(nproc)"
cmake --install third_party/simbody-Simbody-3.9

# 4. OpenMM 8.6.1 from source. Python wrappers and examples off; molmodel
#    only needs the core library and plugin headers. The docs subtree is
#    pruned below its top level (OpenMM's build requires
#    docs-source/CMakeLists.txt to exist, but nothing deeper is needed;
#    this also avoids a "Directory renamed before its status could be
#    extracted" tar error seen on some systems).
curl -sL https://github.com/openmm/openmm/archive/refs/tags/8.6.1.tar.gz -o /tmp/openmm.tar.gz
tar -xzf /tmp/openmm.tar.gz -C third_party/ --exclude='*/docs-source/*/*' && rm /tmp/openmm.tar.gz
cmake -S third_party/openmm-8.6.1 -B third_party/openmm-8.6.1 \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DOPENMM_BUILD_EXAMPLES=OFF -DOPENMM_BUILD_PYTHON_WRAPPERS=OFF
cmake --build third_party/openmm-8.6.1 -j"$(nproc)"
cmake --install third_party/openmm-8.6.1

# 5. molmodel. GEMMI_DIR defaults to third_party/gemmi-0.6.2 in
#    CMakeLists.txt; Simbody_DIR and OpenMM paths are passed explicitly so
#    the freshly built versions are used rather than any system copies.
#    On macOS use libOpenMM.dylib; on Windows (MSVC) lib/OpenMM.lib.
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
    -DSimbody_DIR="$PREFIX/lib/cmake/simbody" \
    -DOpenMM_INCLUDE_DIR="$PREFIX/include" \
    -DOpenMM_LIBRARY="$PREFIX/lib/libOpenMM.so" \
    -DCMAKE_INSTALL_RPATH="$PREFIX/lib"
cmake --build build -j"$(nproc)"
cmake --install build   # optional
```

## Other Linux distributions or macOS

`scripts/setup.sh` detects dnf/yum, pacman, apk, and Homebrew and maps
the package names automatically (macOS gets BLAS/LAPACK from the
Accelerate framework, so no packages are needed for those). On any other
platform, install the packages listed in step 1 manually and run the
script — it verifies the required tools before building and fails with a
clear message if anything is missing. If you build gemmi somewhere else
instead, point molmodel's CMake variable `GEMMI_DIR` at it.

### Finding the package names

Search your package manager's index; the search terms are the library names,
not the tool names:

```bash
dnf search lapack blas    # Fedora/RHEL
pacman -Ss lapack blas    # Arch
brew search lapack        # macOS (Homebrew)
```

or look them up on <https://pkgs.org>, which indexes package names across
most RPM- and .deb-based distributions. What you are looking for, in terms
of what each provides:

- a C/C++ compiler, CMake, Python 3, and Doxygen (any recent versions;
  Doxygen and Python are needed by OpenMM's build)
- BLAS and LAPACK (Simbody needs them at build time)
- zlib, libxml2, libffi, FFTW (OpenMM's build needs them)

gemmi, Simbody, and OpenMM are all built from pinned source in every
recipe above, so no packages are needed for them beyond the libraries
listed.

## Versions this was verified with

- Ubuntu (arm64), GCC 15.2, CMake 4.2, hermetic prefix
  (`third_party/install`), 35/37 tests
- Simbody 3.9, OpenMM 8.6.1, gemmi 0.6.2 (all source, pinned),
  zlib 1.3.1

Details:

- **gemmi must be 0.6.x** (decisions/DECISION-gemmi-vendored.md). The source
  was adapted to gemmi 0.6 (commits
  "Adapt to gemmi 0.6", "Do not call functions from gemmi::impl
  namespace"). Newer gemmi versions do not compile against this code.
- **GEMMI_DIR must point at a built gemmi tree**
  (decisions/DECISION-gemmi-vendored.md). molmodel adds
  `${GEMMI_DIR}/include` and `${GEMMI_DIR}/lib` directly, so the tree
  needs both. The default assumes `third_party/gemmi-0.6.2` has been
  built in place (steps above do exactly that).
- **Simbody 3.9 is pinned.** See decisions/DECISION-simbody-3.9.md. Ubuntu's
  packaged 3.7 segfaults 25 of 37 tests. CMakeLists.txt refuses to
  configure against Simbody older than 3.8 and warns below 3.9. Watch
  the "Found Simbody version X" line in cmake output: a wrong
  Simbody_DIR falls back silently to a system Simbody.
- **OpenMM is a hard dependency** (`find_package(OpenMM REQUIRED)`),
  even though most of molmodel does not use it. The OpenMM plugin is
  always built. OpenMM 8.6.1 is pinned and verified compatible with the
  OpenMMPlugin source. Its build needs Python 3 and Doxygen present even
  with wrappers and examples disabled.
- **C++14** is set in CMakeLists.txt (`CMAKE_CXX_STANDARD 14`); any
  newer compiler that still defaults to a compatible standard works.

## What a successful build looks like

`ctest --test-dir build` reports 35 of 37 tests passing. The 2 failures
are known and recorded in decisions/DECISION-simbody-3.9.md:

1. `TestPdb` — a round-trip string comparison in molmodel's own
   recently modified writePdb code (tests/TestPdb.cpp:73).
2. `TestNoseHooverThermostat` — a physics tolerance assertion
   (mean energy at tolerance 0.2); a Simbody behavior change since 3.8.

Tests and examples that open a Simbody visualizer window fail on
headless systems; that is expected and not counted above.

## Layout

- `third_party/` — vendored gemmi, Simbody, and OpenMM source and
  build trees (downloaded by the script; not committed; see
  third_party/README.md)
- `build/` — CMake build directory (not committed)
- `scripts/setup.sh` — the one-command local build
- `decisions/` — decision and plan records
