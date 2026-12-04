# coloc_fast, built from source, with the susie_fast program beside it (it makes the SuSiE
# fits of `coloc_fast susie`): the Linux x86-64 binary of a susie_fast release, its checksum
# verified. From the repository root:
#   docker build -f container/Dockerfile -t coloc_fast .
#   docker run --rm -v "$PWD":/data coloc_fast batch --loci /data/loci.tsv --datasets /data/datasets.tsv --out /data/pairs.tsv
# release.yml gives the version of susie_fast as the build argument SUSIE_FAST_VERSION; keep
# the default below the same as SUSIE_FAST_VERSION in .github/workflows/release.yml.
ARG SUSIE_FAST_VERSION=2.2.0

FROM rust:1-bookworm AS susie
ARG SUSIE_FAST_VERSION
RUN set -eu; cd /tmp; \
    URL=https://github.com/fast-genetics/susie_fast/releases/download/v$SUSIE_FAST_VERSION; \
    curl -sSfL --retry 3 -O $URL/susie_fast-x86_64-linux -O $URL/susie_fast-x86_64-linux.sha256; \
    sha256sum -c susie_fast-x86_64-linux.sha256; \
    install -m 755 susie_fast-x86_64-linux /usr/local/bin/susie_fast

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
COPY --from=susie /usr/local/bin/susie_fast /usr/local/bin/susie_fast
ENTRYPOINT ["coloc_fast"]
