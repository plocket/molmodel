# Decision: build all binaries at the top of the build tree

Date: 2026-11
Status: decided. Applied in commit 0f1d589; downstream paths updated in
commit e936067.

## Context

The 2021 CMakeLists cleanup dropped
`set(BUILD_BINARY_DIR ${CMAKE_BINARY_DIR})` while keeping the uses of
`BUILD_BINARY_DIR`, so `EXECUTABLE_OUTPUT_PATH` expanded to empty and
every `ADD_TEST` in tests/CMakeLists.txt was registered as `/TestName`
at the filesystem root, breaking ctest after a reconfigure. Commit
0f1d589 restored the missing definition, as in the original upstream
commit.

A side effect: `EXECUTABLE_OUTPUT_PATH` now points at
`${CMAKE_BINARY_DIR}` (the top of the build tree), so all test and
example binaries build to `build/` instead of their per-subdirectory
locations (`build/tests/`, `build/examples/`). This matches the intent
of the comment above the variable ("Make everything go in the same
binary directory").

## Consequences

- Any hardcoded path to a built binary must point at `build/`, not the
  old per-subdirectory location. The Dockerfile smoke test
  (`CMD ["build/tests/TestEthane"]`) broke on CI for exactly this
  reason and was updated to `CMD ["build/TestEthane"]`.
- The plan doc decisions/PLAN-pinned-build.md still refers to
  `build/tests/TestEthane`; it is a historical planning document and
  was left unchanged.
- `EXECUTABLE_OUTPUT_PATH` is deprecated in modern CMake
  (`CMAKE_RUNTIME_OUTPUT_DIRECTORY` is the replacement). Migration is
  deferred; this is an ancient project and modernizing the variable
  could have unexpected consequences.
