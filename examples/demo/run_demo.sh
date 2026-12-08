#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
protbench preflight --seq examples/demo/ecfabg_his6.fasta > examples/demo/preflight_output.json
protbench ab1 examples/demo/clone_A01.ab1 > examples/demo/sanger_qc_output.json
