# ---- Build stage ----
FROM rust:1-trixie AS builder

ARG GIT_SHORT_HASH=unknown
ARG CPU_TARGET=""

WORKDIR /build
COPY Cargo.toml Cargo.lock build.rs ./
COPY src/ src/
COPY assets/ assets/

RUN HOST_TRIPLE=$(rustc -vV | awk '/^host:/ {print $2}') && \
    GIT_SHORT_HASH="${GIT_SHORT_HASH}" \
    cargo build --release --target "$HOST_TRIPLE" \
        ${CPU_TARGET:+--config "target.'$HOST_TRIPLE'.rustflags=['-C', 'target-cpu=$CPU_TARGET']"} \
    && strip "target/$HOST_TRIPLE/release/rustqc" \
    && cp "target/$HOST_TRIPLE/release/rustqc" /rustqc

# ---- Runtime stage ----
FROM debian:trixie-slim

LABEL org.opencontainers.image.source="https://github.com/seqeralabs/RustQC"

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /rustqc /usr/local/bin/rustqc

CMD ["rustqc"]
