# Build from source:  docker build -t gc-splitter .
FROM rust:1-alpine AS build
RUN apk add --no-cache musl-dev gcc
WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src ./src
RUN cargo build --release --locked

# bash is included so workflow managers (Nextflow, Snakemake) can run the image.
FROM alpine:3.22
RUN apk add --no-cache bash
COPY --from=build /src/target/release/gc-splitter /usr/local/bin/gc-splitter
ENTRYPOINT ["gc-splitter"]
