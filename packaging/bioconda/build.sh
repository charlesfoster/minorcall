#!/bin/bash
set -euo pipefail

# Third-party licences of the crates in Cargo.lock, as bioconda requires.
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml

# htslib is built from source by hts-sys with the conda C compiler.
export MINORCALL_BUILD="bioconda-${PKG_VERSION}-${PKG_BUILDNUM}"
cargo install --locked --no-track --verbose --root "${PREFIX}" --path .
