# Builds Himito from this checkout. Run from the repository root:
#   docker buildx build --platform linux/amd64 --load -f docker/Dockerfile \
#     -t us.gcr.io/broad-dsp-lrma/hangsuunc/himito:<tag> .
#
# The build stage runs on the host's own architecture and cross-compiles when the
# target differs (e.g. linux/amd64 from an Apple Silicon Mac), because rustc
# crashes under QEMU emulation.

FROM --platform=$BUILDPLATFORM rust:1.84.0 AS build
ARG DEBIAN_FRONTEND=noninteractive
ARG BUILDARCH
ARG TARGETARCH
RUN if [ "$BUILDARCH" != "$TARGETARCH" ]; then dpkg --add-architecture "$TARGETARCH"; fi \
    && apt-get update \
    && apt-get install -y --no-install-recommends build-essential make cmake zlib1g-dev libclang-dev \
    && if [ "$BUILDARCH" != "$TARGETARCH" ]; then \
        apt-get install -y --no-install-recommends \
            "crossbuild-essential-$TARGETARCH" "zlib1g-dev:$TARGETARCH" "libssl-dev:$TARGETARCH"; \
    fi \
    && rm -rf /var/lib/apt/lists/*

# Rust and GNU names of the target, e.g. x86_64-unknown-linux-gnu and x86_64-linux-gnu.
RUN case "$TARGETARCH" in \
        amd64) cpu=x86_64 ;; \
        arm64) cpu=aarch64 ;; \
        *) echo "unsupported target architecture: $TARGETARCH" >&2; exit 1 ;; \
    esac \
    && rust_target="$cpu-unknown-linux-gnu" && gnu="$cpu-linux-gnu" \
    && rustup target add "$rust_target" \
    && upper=$(echo "$rust_target" | tr 'a-z-' 'A-Z_') && lower=$(echo "$rust_target" | tr '-' '_') \
    && { \
        echo "export RUST_TARGET=$rust_target"; \
        echo "export CARGO_TARGET_${upper}_LINKER=$gnu-gcc"; \
        echo "export CC_$lower=$gnu-gcc CXX_$lower=$gnu-g++ AR_$lower=$gnu-ar"; \
        echo "export PKG_CONFIG_ALLOW_CROSS=1 PKG_CONFIG_LIBDIR=/usr/lib/$gnu/pkgconfig:/usr/share/pkgconfig"; \
    } > /target.env

WORKDIR /Himito
COPY Cargo.toml Cargo.lock ./
COPY src ./src
RUN . /target.env \
    && cargo build --release --locked --target "$RUST_TARGET" \
    && mkdir -p /out/bin \
    && cp "target/$RUST_TARGET/release/Himito" /out/Himito

# msbwt2-build, used with `Himito correct`. Same version as in Cargo.toml.
RUN . /target.env \
    && cargo install msbwt2 --version 0.3.2 --locked --target "$RUST_TARGET" --root /out

FROM debian:bookworm-slim
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates \
    && rm -rf /var/lib/apt/lists/*
# The WDLs call the binary at this path.
COPY --from=build /out/Himito /Himito/target/release/Himito
COPY --from=build /out/bin/ /usr/local/bin/
RUN /Himito/target/release/Himito --version && msbwt2-build --help > /dev/null
