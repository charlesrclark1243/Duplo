#!/bin/bash
#SBATCH --job-name=dev_synth_datagen
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96gb
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Regenerates the synthetic library with Duplo/experiments/synthetic/datagen:
#   inputs  -> fetch_inputs.sh (md5-verified; host + viral copied from Duplo/resources, no download)
#   dataset -> run_pipeline.sh  -> $DATA_DIR/Synth_rampsim_v2   (RAmpSim cloned + built on first run)
#   ani     -> parent_ani -M     -> $DATA_DIR/founder_ani_matrix.tsv(.ids)
#   u8      -> build_u8_matrix   -> $DATA_DIR/founder_ani_u8.npy
# STEPS picks a subset, e.g.  sbatch --export=ALL,STEPS=ani,u8 synth_datagen.sh
#
# Prerequisite: the proprietary SHIC30 probe set at
#   $DATAGEN/inputs/SHIC30_probes.fasta   (or submit with PROBES_SRC=/path/to/it)
#   sbatch slurm/dev/synth_datagen.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
set -euo pipefail

STEPS="${STEPS:-inputs,dataset,ani,u8}"
REPO=$DUPLO_REPO
DATAGEN=$REPO/experiments/synthetic/datagen
export OUT_BASE="${OUT_BASE:-$DATA_DIR/Synth_rampsim_v2}"
# RAmpSim cannot be seeded, so regenerating would replace the development library of record.
if [[ ",$STEPS," == *",dataset,"* ]] && [ -e "$OUT_BASE" ]; then
    die "$OUT_BASE exists; regenerating it would replace the development library (set OUT_BASE elsewhere)"
fi
export THREADS=${SLURM_CPUS_PER_TASK:-16}

command -v module >/dev/null 2>&1 && module load rust/1.87.0    # cargo builds RAmpSim on first use

has() { [[ ",$STEPS," == *",$1,"* ]]; }
log() { echo "[$(date '+%F %T')] $*"; }

if has inputs; then
    log "inputs: fetch + verify"
    HOST_SRC=$REPO/resources/hosts/Sus_Scrofa_ref_genome.fna.gz \
        bash "$DATAGEN/fetch_inputs.sh"
fi

if has dataset; then
    log "dataset: run_pipeline.sh -> $OUT_BASE"
    bash "$DATAGEN/run_pipeline.sh"
fi

if has ani; then
    log "ani: building parent_ani"
    make -C "$DATAGEN"
    log "ani: all-pairs founder ANI -> $DATA_DIR/founder_ani_matrix.tsv"
    ( cd "$DATA_DIR" && "$DATAGEN/parent_ani" -f "$OUT_BASE/founders.fa" -t "$OUT_BASE/founders.tsv" \
        -p "$THREADS" -o founder_ani -M "$DATA_DIR/founder_ani_matrix.tsv" )
fi

if has u8; then
    log "u8: packing -> $DATA_DIR/founder_ani_u8.npy"
    python3 "$DATAGEN/build_u8_matrix.py"
fi

log "done ($STEPS)"
