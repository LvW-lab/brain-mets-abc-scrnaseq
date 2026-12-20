#!/bin/bash
# Submit the steps of one dataset as a chain of SLURM jobs; each step starts
# only after the previous one finished successfully.
#
#   bash slurm/submit.sh xing            # all steps
#   bash slurm/submit.sh xing 06         # from step 06 onwards
#   bash slurm/submit.sh biermann 02 03  # steps 02 to 03
#
# Run from the repository root. Partition, time and memory are set in the
# #SBATCH lines of each slurm/<dataset>/*.sbatch file.
set -euo pipefail

dataset="${1:?usage: bash slurm/submit.sh <xing|biermann> [from_step] [to_step]}"
from="${2:-00}"
to="${3:-99}"

[[ -d "slurm/${dataset}" ]] || { echo "Run from the repository root; no slurm/${dataset}/" >&2; exit 1; }
mkdir -p logs

prev=""
for job in slurm/"${dataset}"/*.sbatch; do
    step="$(basename "${job}" | cut -c1-2)"
    [[ "10#${step}" -lt "10#${from}" || "10#${step}" -gt "10#${to}" ]] && continue
    if [[ -z "${prev}" ]]; then
        prev="$(sbatch --parsable "${job}")"
    else
        prev="$(sbatch --parsable --dependency=afterok:"${prev}" "${job}")"
    fi
    echo "submitted ${job} as job ${prev}"
done
