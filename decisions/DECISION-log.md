# Decision log

This log records resolved error causes as one-paragraph entries, newest
first. Detailed analyses live in the linked DECISION-*.md documents.

## 962d6ab - Dockerfile smoke test pointed at the old binary location

After 0f1d589 moved all binaries to the top of the build tree, any
hardcoded path to `build/tests/` breaks. The Dockerfile smoke test CMD
still pointed at `build/tests/TestEthane` and failed on CI for exactly
this reason; commit 962d6ab updated it to `build/TestEthane`. See
decisions/DECISION-binary-output-dir.md.

## 0f1d589 - Missing BUILD_BINARY_DIR definition broke EXECUTABLE_OUTPUT_PATH

The 2021 CMakeLists cleanup dropped `set(BUILD_BINARY_DIR
${CMAKE_BINARY_DIR})` while keeping uses of `BUILD_BINARY_DIR`, so
`EXECUTABLE_OUTPUT_PATH` expanded to empty and every test was
registered at the filesystem root, breaking ctest after a reconfigure.
Commit 0f1d589 restored the definition. See
decisions/DECISION-binary-output-dir.md.

## 5cddaa0 - std::binary_function inheritance broke builds on current macOS toolchains

`std::binary_function` was removed in C++17 and newer Apple libc++
(LLVM 21, Xcode/CLT 26.x) no longer provides it even in C++14 mode,
breaking builds. The inherited typedefs in the string comparators in
src/gbsa/SimTKOpenMMCommon.h were unused; commit 5cddaa0 dropped the
inheritance with no behavior or layout change.

## 1394d86 - PDB coordinates written with precision 2

A refactor of the writePdb code left `writeCoordToStream()` with a
default precision of 2 instead of the PDB standard %8.3f, shifting all
coordinate columns and failing the TestPdb round-trip comparison on all
Simbody versions. Commit 1394d86 restored precision 3, degrading only
on overflow. See decisions/DECISION-pdb-coordinate-format.md.

## dfe7ed4 - Thermostat test failed for the non-ergodic 1-d oscillator

TestNoseHooverThermostat's 1-d oscillator case at T=300 exceeded the
0.2 tolerance (relative error 0.21) because a single 1-d harmonic
oscillator is not ergodic under Nosé-Hoover dynamics — a property of
the system, not a defect of the thermostat. Commit dfe7ed4 raised the
tolerance to 0.35 for the 1-d case only. See
decisions/DECISION-nose-hoover-1d-tolerance.md.

## Simbody version check added - silent fallback to system Simbody

A wrong Simbody_DIR hint makes CMake silently fall back to system
Simbody, so a build could configure against an untested Simbody version
and fail in ways indistinguishable from code regressions. This risk is
now mitigated: CMakeLists.txt lines 110-113 check the version and fail
or warn on the "Found Simbody version" value. Below 3.8:
`message(FATAL_ERROR "Simbody 3.8 or newer is required (found ${Simbody_VERSION}). Older versions crash most tests. See decisions/DECISION-simbody-3.9.md.")`;
between 3.8 and 3.9:
`message(WARNING "Simbody ${Simbody_VERSION} found; 3.9 is the tested version (see decisions/DECISION-simbody-3.9.md). Some tests are expected to fail.")`.
See decisions/DECISION-simbody-3.9.md and
decisions/PLAN-pinned-build.md.

## Pinned Simbody 3.9 - apt Simbody 3.7 caused 25 segfaults

Ubuntu's apt Simbody 3.7 caused 25 of 37 tests to segfault inside
`libSimTKcommon.so.3.7` (a `SimTK::State` copy during program
teardown). Simbody 3.9 built from source was pinned for the
from-source build path (35/37 passing at the time of the decision).
See decisions/DECISION-simbody-3.9.md.

## Pinned gemmi 0.6.2 - code does not compile against gemmi 0.7.x

molmodel's source is adapted to gemmi 0.6 and does not compile against
newer releases (Debian/Ubuntu's libgemmi-dev ships 0.7.4). gemmi 0.6.2
was pinned as vendored source under `third_party/gemmi-0.6.2/`. See
decisions/DECISION-gemmi-vendored.md.
