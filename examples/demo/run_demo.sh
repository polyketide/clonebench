#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 -m clonebench primers sdm --cds @examples/demo/target_cds.fasta --res 36 --to A > examples/demo/sdm_D36A_output.txt
python3 -m clonebench assembly --vector @examples/demo/linear_vector.fasta --insert @examples/demo/insert_amplicon.fasta > examples/demo/assembly_output.txt
