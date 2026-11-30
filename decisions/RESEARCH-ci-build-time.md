# Research: CI build time

Date: 2026-11
Status: research only. No change to code or CI. This document records
facts and options for a later decision.

## First builds and repeat builds

Two different problems need different techniques. Name the problem
before choosing a technique.

- First build: someone clones the repository and builds it. No cache
  exists on the machine. Docker layer cache and ccache do not help.
- Repeat build: a CI runner rebuilds after a push. Caches from the
  previous build exist. Most techniques below target this case.

## Current CI steps

The workflow (.github/workflows/build.yml) does three steps:

1. `docker build -t molmodel .` — builds gemmi 0.6.2, Simbody 3.9,
   OpenMM 8.6.1, and molmodel from source, in that order.
2. `docker run --rm molmodel` — runs the smoke test (build/TestEthane).
3. `docker run ... ctest` — runs the 37-test suite.

Every push builds all dependencies from source. The workflow has no
cache configuration. A standard GitHub-hosted runner (ubuntu-latest)
provides 4 vCPUs.

## Where the time goes

Counted locally from the OpenMM 8.6.1 tarball:

- OpenMM is the largest part. The tarball has 790 .cpp files.
- This image builds the OpenMM core, the reference platform (111 .cpp
  files), the CPU platform (48 .cpp files), and four plugins (Amoeba,
  RPMD, Drude, CPU PME).
- Simbody 3.9 and gemmi 0.6.2 add more compile work.
- molmodel itself is small: 29 .cpp files in src/ plus the tests.

OpenMM dominates the build time. The techniques below target it.

## Techniques

### 1. Docker layer cache on the runner (recommended)

GitHub Actions can store docker layers with the GitHub cache backend
(cache type=gha). Use buildx with `--cache-from` and `--cache-to`, or
docker/build-push-action with its cache-from and cache-to inputs.

The Dockerfile order already helps: `COPY . /opt/molmodel` is the last
build step. Dependency layers stay valid when only molmodel source
changes. With a warm cache, most pushes build only molmodel.

Problems possible with this project:

- The pinned version ARGs rarely change, so the cache stays valid.
  This is a benefit.
- The GitHub cache has a 10 GB limit. Eviction is automatic after 7
  days of no use. This image is large because it keeps all build
  objects. Check the cache size report in the workflow page after the
  first cached run.

### 2. ccache in the image (record as fallback)

ccache stores object files and reuses them when inputs and compiler
flags match. Use a BuildKit cache mount:
`RUN --mount=type=cache,target=/root/.ccache`.

- ccache works with C++14. It needs no change to compile flags, only
  CMAKE_C_COMPILER_LAUNCHER and CMAKE_CXX_COMPILER_LAUNCHER.
- Value here is low while layer caching works. Layers already avoid
  rebuilds of unchanged dependencies. ccache only helps when a
  dependency version ARG changes, or when an apt package update
  invalidates a layer.
- Cost: one more apt package, two CMake flags, and one more cache
  path to manage.

Decision: do this only if measurement after step 1 shows dependency
rebuilds still cost too much time.

### 3. Smaller OpenMM build (needs verification first)

The Dockerfile already turns off OpenMM examples and Python wrappers.
It does not turn off:

- OpenMM tests. OpenMM's CMakeLists.txt calls include(CTest), so
  BUILD_TESTING is ON by default. Add -DBUILD_TESTING=OFF after
  someone confirms the current image compiles OpenMM test targets
  (check the build log for test targets before and after).
- Four plugins. OpenMM 8.6.1 builds Amoeba, RPMD, Drude, and CPU PME
  plugins by default (OPENMM_BUILD_AMOEBA_PLUGIN and three more, all
  ON in OpenMM's CMakeLists.txt). molmodel's OpenMMPlugin (1 .cpp
  file) may use their headers. Verification step: grep the OpenMMPlugin
  sources and molmodel's OpenMM API use for these headers. Turn off
  only the plugins that nothing references.
- CUDA, HIP, and OpenCL platforms. These are not built in this image
  (no SDKs present; FIND_PACKAGE(CUDAToolkit QUIET) fails). No action
  possible or needed here.

Each change here is a functional build change. Do each one as its own
commit with a full test run after it.

### 4. Prebuilt dependency image (for first builds)

Publish an image with gemmi, Simbody, and OpenMM already built (for
example to GHCR, the GitHub Container Registry). A new user's first
build then compiles only molmodel. The full dependency build takes
the longest part of a first build; this technique removes it.

Implementation sketch:

- Split the Dockerfile in two: a dependency stage and a molmodel
  stage. The molmodel stage starts FROM the dependency image.
- CI publishes the dependency image on every push of a version-pinning
  change, or on a schedule, not on every push. The pins change rarely.
- The molmodel build in the user's Dockerfile keeps the same pinned
  versions and the same flags as today.

Costs and risks:

- Users who build FROM a published image trust that image instead of
  building pinned sources themselves. Record the image digest in the
  docs so users can verify it.
- The image is large. A multi-stage build that drops build objects
  keeps it smaller, but OpenMM and Simbody headers and shared
  libraries must stay.
- A dead or moved image breaks every first build until someone
  republishes. The workflow already fails on dead tarball URLs; add
  the same check for the image.

This is the only recorded technique that changes the order of
magnitude of a first build.

### 5. Runner changes (not recommended now)

- Larger runners cost money.
- ubuntu-24.04-arm runners are free for public repositories and give
  the same 4 vCPU class. The image architecture changes from amd64 to
  arm64. The container and host architecture match, so tests still
  run. No speed gain is on record. Do not change this for speed.

### 6. Techniques not recommended

- Precompiled headers. Old code plus flag-sensitive compilation makes
  failures hard to diagnose.
- Unity builds. They merge .cpp files into single translation units.
  That changes symbol visibility and can break anonymous namespaces.
  Old code carries risk here.
- A higher C++ standard to enable faster code paths. The project
  targets C++14. Commit 5cddaa0 removed std::binary_function for
  LLVM 21. A standard bump needs a new audit. Do not do it for build
  speed alone.

## Recommended order

For repeat builds (CI):

1. Add docker layer cache to the workflow (technique 1). Largest
   gain, smallest risk. Most pushes then build only molmodel.
2. Measure. If dependency rebuilds still cost too much time, add
   ccache with a cache mount (technique 2).
3. Verify and trim OpenMM test and plugin targets (technique 3). Do
   each trim as its own change with a full test run after it.

For first builds:

1. Trim OpenMM test and plugin targets (technique 3). Same work
   serves both problems. A smaller build helps on every machine.
2. If first builds must get faster by more than a fraction, publish a
   prebuilt dependency image (technique 4). This needs a decision on
   the trust question before any work starts.

## Facts recorded

- OpenMM 8.6.1 tarball: 790 .cpp files. Reference platform: 111. CPU
  platform: 48.
- OpenMM plugins ON by default in 8.6.1: Amoeba, RPMD, Drude, CPU PME.
- OpenMM's CMakeLists.txt enables BUILD_TESTING by default.
- molmodel: 29 .cpp files in src/, 1 .cpp file in OpenMMPlugin. Builds
  shared libraries only by default (BUILD_STATIC_LIBRARIES FALSE).
- The Dockerfile already sets BUILD_TESTING=OFF and
  BUILD_EXAMPLES=OFF for Simbody, and USE_PYTHON=OFF for gemmi.
- Standard GitHub-hosted runner: 4 vCPUs. This sandbox: 14 cores.
- OpenMM's FIND_PACKAGE(CUDAToolkit QUIET) fails in this image, so the
  CUDA, HIP, and OpenCL platforms do not build. No SDKs are present.
