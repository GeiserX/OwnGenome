#!/usr/bin/env bash
export DOCKER_CONTEXT=default
export THREADS=2 SCATTER_JOBS=1 GENOME_DIR="$PWD/${DATA:-data}" LOGDIR="$PWD/logs" CONTAINER_ENGINE="$PWD/engine" PGP_ROOT="$PWD/repo" OG="${OG:?Use the native og from this checkout}"
export REF_FASTA="$GENOME_DIR/reference/mini.fa" CALLABILITY_GENES="$GENOME_DIR/genes.tsv" CALLABILITY_EXONS="$GENOME_DIR/exons.tsv"
source repo/versions.env
