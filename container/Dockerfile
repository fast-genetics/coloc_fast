# coloc_fast, built from source. From the repository root:
#   docker build -f container/Dockerfile -t coloc_fast .
#   docker run --rm -v "$PWD":/data coloc_fast batch --loci /data/loci.tsv --datasets /data/datasets.tsv --out /data/pairs.tsv
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock rust-toolchain.toml ./
COPY src ./src
# selftest has a few bundled cases compiled in
COPY tests/golden/abf_shared_rs ./tests/golden/abf_shared_rs
COPY tests/golden/err_dup_snp ./tests/golden/err_dup_snp
COPY tests/golden/finemap_shared ./tests/golden/finemap_shared
COPY tests/golden/bf_same_snps ./tests/golden/bf_same_snps
COPY tests/golden/sens_shared ./tests/golden/sens_shared
COPY tests/golden/collate ./tests/golden/collate
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/coloc_fast /usr/local/bin/coloc_fast
ENTRYPOINT ["coloc_fast"]
