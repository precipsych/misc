#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
export NXF_SYNTAX_PARSER=v1
exec nextflow run "$ROOT/main.nf" -c "$ROOT/nextflow.config" -resume "$@"
