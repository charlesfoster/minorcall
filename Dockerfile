# syntax=docker/dockerfile:1
FROM rust:1-slim-bookworm AS build
# hts-sys compiles htslib and (via libz-sys) zlib-ng, which needs cmake; bindings are prebuilt, so
# no clang. The bzip2/xz headers only matter if those rust-htslib features are switched on.
# git is for build.rs.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake make pkg-config git \
        zlib1g-dev libbz2-dev liblzma-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . .
# build.rs records the git commit; pass --build-arg MINORCALL_BUILD=$(git rev-parse --short HEAD)
# when building without .git in the context.
ARG MINORCALL_BUILD=
ENV MINORCALL_BUILD=${MINORCALL_BUILD}
RUN git checkout -- benchmarks 2>/dev/null || true
RUN cargo build --release --locked

FROM debian:bookworm-slim
# zlib1g is not linked today (zlib-ng is static); kept in case libz-sys picks the system library.
RUN apt-get update && apt-get install -y --no-install-recommends zlib1g \
    && rm -rf /var/lib/apt/lists/* \
    && useradd --create-home --uid 10001 minorcall \
    && mkdir /data && chown minorcall /data
COPY --from=build /src/target/release/minorcall /usr/local/bin/minorcall
USER minorcall
WORKDIR /data
ENTRYPOINT ["minorcall"]
