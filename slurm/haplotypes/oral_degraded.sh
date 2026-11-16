#!/bin/bash
#SBATCH --job-name=hap_oral_degraded
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Picard MarkDuplicates and SAMtools markdup on degraded viral panels, oral samples, then RVHaplo on their
# output (user, 2026-11-03). The four samples of the resampling test (oral_resample_tasks.py; PAstV4 on
# MK460231.1, whose random-subset noise is known) on two panels (oral_degraded_panels.py):
#   rand50            half the panel's accessions dropped at random (seed 2026)
#   no_suisvulgaris   every accession of the samples' haplotyped species (PAstV4) dropped
# Each task, as the oral baseline arms were made (run_titrations.sh markdup_fastq): Duplo's trimmed reads
# aligned to the panel (minimap2 -ax map-ont), marked by each tool, every read but the flagged
# duplicates kept; then within-group identity of the coordinate groups (cluster_identity.py), and for each
# tool host removal and RVHaplo on MK460231.1 alone, as oral_haplotypes.sh.
# Output: results/haplotypes_oral/degraded/<panel>/<sample>/ (align_stats.tsv, {picard,samtools}_dedup.fastq.gz,
#   cluster_identity/), and RVHaplo in results/haplotypes_oral/degraded/<panel>/<tool>_<sample>/.
#   python experiments/haplotypes/oral_degraded_panels.py --panel <TELSVirus panel>
#   sbatch -A boucher --qos=boucher --array=1-8%1 slurm/haplotypes/oral_degraded.sh
# Graded panels (oral_panel_gradient.py; user, 2026-11-03): PANEL_LIST names a file of panel names, one
# per line, whose <name>.ids are in the panels folder; a panel without a stored FASTA is built from the
# full panel (TELSVirus) in node-local scratch, and minimap2 indexes it on the fly. Tasks run sample-major:
#   n=$(wc -l < results/haplotypes_oral/degraded/panels/gradient_panels.txt)
#   sbatch -A boucher --qos=boucher --array=1-$((4 * n)) \
#       --export=ALL,PANEL_LIST=results/haplotypes_oral/degraded/panels/gradient_panels.txt slurm/haplotypes/oral_degraded.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
SAMPLES=(SRR28475878 SRR28475803 SRR28475868 SRR28475758)
if [ -n "${PANEL_LIST:-}" ]; then mapfile -t PANELS < "$PANEL_LIST"; else PANELS=(rand50 no_suisvulgaris); fi
NP=${#PANELS[@]}
ACC=MK460231.1
i=$(( ${SLURM_ARRAY_TASK_ID:?run as an array: --array=1-$((4 * NP))} - 1 ))
S=${SAMPLES[$((i / NP))]}; P=${PANELS[$((i % NP))]}
T=${SLURM_CPUS_PER_TASK:-4}
R=results/haplotypes_oral/degraded
PANEL=$R/panels/$P.fasta
READS=results/oral_samples/${S}_trimmed.fastq.gz
PD=$R/$P/$S
activate "$BENCH_ENV"
if [ ! -s "$PANEL" ]; then   # graded panel: ids only; FASTA in node-local scratch, indexed by minimap2 on the fly
    [ -s "$R/panels/$P.ids" ] || die "no $R/panels/$P.ids"
    FULL=$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta
    PANEL=$TMPDIR/$P.fasta
    seqkit grep -f "$R/panels/$P.ids" "$FULL" -o "$PANEL" 2>/dev/null || die "panel $P not built"
fi
for f in "$PANEL" "$READS" resources/$ACC.fna; do [ -s "$f" ] || die "missing $f"; done
mkdir -p "$PD"
log "task $((i + 1)): $S on $P, $T threads, $(hostname)"

# ---- alignment and marking --------------------------------------------------------------------------
IDX=$PANEL
if [ "$PANEL" = "$R/panels/$P.fasta" ]; then
    (
        flock 9
        [ -s "$PANEL.map-ont.mmi" ] || minimap2 -x map-ont -d "$PANEL.map-ont.mmi" "$PANEL" 2>/dev/null
    ) 9> "$R/panels/.lock_$P"
    [ -s "$PANEL.map-ont.mmi" ] || die "no index for $PANEL"
    IDX=$PANEL.map-ont.mmi
fi
BAM=$PD/$S.sorted.bam
if [ ! -s "$BAM.bai" ]; then
    minimap2 -ax map-ont -R "@RG\tID:${S}\tSM:${S}\tPL:ONT" -t "$T" "$IDX" "$READS" 2>/dev/null \
        | samtools sort -@ "$T" -o "$BAM" - || die "alignment failed"
    samtools index "$BAM"
fi
for tool in picard samtools; do
    out=$PD/${tool}_dedup.fastq.gz
    [ -s "$out" ] && continue
    case $tool in
        picard)   picard MarkDuplicates I="$BAM" O="$TMPDIR/marked.bam" M="$PD/$S.picard_metrics.txt" >/dev/null 2>&1 \
                      || die "picard failed" ;;
        samtools) samtools markdup "$BAM" "$TMPDIR/marked.bam" >/dev/null 2>&1 || die "samtools markdup failed" ;;
    esac
    samtools view -c -f 0x400 "$TMPDIR/marked.bam" > "$PD/${tool}_flagged.txt"
    samtools view -h -F 0x400 -b "$TMPDIR/marked.bam" | samtools fastq - 2>/dev/null | bgzip -@ "$T" -c > "$out.tmp" \
        && mv "$out.tmp" "$out" || die "$tool fastq failed"
    rm -f "$TMPDIR/marked.bam"
done
if [ ! -s "$PD/align_stats.tsv" ]; then
    total=$(zcat "$READS" | awk 'END{print NR/4}')
    aligned=$(samtools view -c -F 0x904 "$BAM")
    on_target=$(samtools view -c -F 0x904 "$BAM" "$ACC" 2>/dev/null || echo 0)
    printf 'sample\tpanel\treads\tprimary_aligned\ton_%s\tpicard_kept\tsamtools_kept\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$ACC" "$S" "$P" "$total" "$aligned" "$on_target" \
        "$(zcat "$PD/picard_dedup.fastq.gz" | awk 'END{print NR/4}')" \
        "$(zcat "$PD/samtools_dedup.fastq.gz" | awk 'END{print NR/4}')" > "$PD/align_stats.tsv"
fi
cat "$PD/align_stats.tsv"
[ -s "$PD/cluster_identity/groups.tsv" ] || python experiments/common/cluster_identity.py --samples "$S" \
    --bam-dir "$PD" --out "$PD/cluster_identity" > "$PD/cluster_identity.log" 2>&1 || log "cluster identity failed"

# ---- RVHaplo on each tool's output (host removal and RVHaplo as oral_haplotypes.sh) ---------------------
TARGETS=results/haplotypes_oral/targets_$ACC.txt
[ -s "$TARGETS" ] || echo "$ACC" > "$TARGETS"
for tool in picard samtools; do
    PT=$R/$P/${tool}_$S
    if [ -s "$PT/runs/$ACC.status" ]; then log "$tool: RVHaplo done already"; continue; fi
    mkdir -p "$PT"
    D=$TMPDIR/host_$tool; mkdir -p "$D"
    NONHOST=$D/non_host.fastq.gz
    (
        activate rvhaplo
        HOST=resources/hosts/Sus_Scrofa_ref_genome.fna.gz
        minimap2 --secondary=no -t "$T" -a "$HOST" "$PD/${tool}_dedup.fastq.gz" 2>/dev/null \
            | samtools view -Sb - | samtools sort -@ "$T" -o "$D/host_sorted.bam" - || exit 1
        samtools index "$D/host_sorted.bam"
        samtools view -h -F 2048 -b "$D/host_sorted.bam" | samtools idxstats - > "$PT/host.idxstats"
        samtools view -h -f 4 -b "$D/host_sorted.bam" -o "$D/host_removed.bam"
        samtools fastq "$D/host_removed.bam" 2>/dev/null | bgzip -@ "$T" -c > "$NONHOST" || exit 1
    ) || die "host removal failed ($tool)"
    activate "$DUPLO_ENV"
    ./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$NONHOST" --ref resources/$ACC.fna \
        --targets "$TARGETS" --outdir "$PT" --phase all --jobs 1 --threads "$T" < /dev/null
    cat "$PT"/runs/*.status 2>/dev/null
    log "$tool: haplotypes $(grep -c '>' "$PT/runs/$ACC/rvhaplo_haplotypes.fasta" 2>/dev/null || echo 0)"
    rm -rf "$D"
    activate "$BENCH_ENV"
done
log done
