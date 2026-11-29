# Decision: vendor gemmi 0.6.2 in third_party/ and build it in place

Date: 2025-11
Status: decided. Implemented in CMakeLists.txt, Dockerfile,
scripts/setup.sh, and BUILDING.md. Verified end-to-end (native build and
Docker image).

## Context

molmodel's source includes code adapted to gemmi 0.6 (commits "Adapt to
gemmi 0.6", "Do not call functions from gemmi::impl namespace",
"Explicitly include <cstdint>"). Newer gemmi releases do not compile
against this code.

The dependency is consumed unusually: CMakeLists.txt links the target
name `gemmi_cpp` and adds include/link paths as
`${GEMMI_DIR}/include` and `${GEMMI_DIR}/lib`. It does not call
`find_package(gemmi)`. So whatever gemmi is used must exist as a single
tree containing both headers and built libraries, and `GEMMI_DIR` must
point at that tree. (The variable is `GEMMI_DIR`; older build recipes,
including the repo's previous Dockerfile, passed `GEMMI_PATH`, which
CMakeLists.txt silently ignores.)

The original working setup (found in the old repo's build cache) used
gemmi 0.6.2 vendored in a local directory, built in place. That layout
was preserved and moved from `libs/` to `third_party/` for clarity.

## Options considered

1. System package. Current Debian/Ubuntu ships gemmi 0.7.4
   (libgemmi-dev). This does not compile against molmodel's source, and
   distro gemmi versions move with the distro, so even a version that
   happened to work would rot. Rejected.
2. CMake FetchContent / ExternalProject. Would pin the version in
   CMake and remove the manual download step, but requires modifying
   CMakeLists.txt more deeply (the current code expects the tree to
   exist at configure time) and makes offline builds harder. Rejected
   for now; reasonable future improvement.
3. Vendored pinned source, built in place (chosen). Matches how the
   original working setup did it, requires no upstream CMake changes
   beyond the GEMMI_DIR default, and works identically in Docker and
   native builds.

## Decision

Pin gemmi 0.6.2 as vendored source under `third_party/gemmi-0.6.2/`,
downloaded by scripts/setup.sh (or the Dockerfile) and built in place.
CMakeLists.txt defaults `GEMMI_DIR` to that tree when the variable is
not passed. Recipes also install it to /usr/local so the shared library
resolves at runtime without LD_LIBRARY_PATH tweaks.

The version is a hard constraint, not a preference: 0.6.x is required
until the source is adapted to newer gemmi.

## Consequences

- `third_party/gemmi-0.6.2/` is gitignored except for
  third_party/README.md; it exists only after scripts/setup.sh or the
  Dockerfile run.
- The tree must be built in place, not just downloaded: the CMake link
  paths point into it. Running cmake on the tree twice is harmless;
  scripts/setup.sh reuses an existing tree.
- `-DGEMMI_DIR=<path>` still works and takes precedence; the Dockerfile
  uses it to point at the image's own copy under /opt.
- If molmodel's source is ever ported to gemmi 0.7+, this decision
  should be revisited: system packages would then become viable and the
  vendoring could be dropped.
