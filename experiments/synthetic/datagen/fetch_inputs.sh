#!/usr/bin/env bash
# =============================================================================
# Fetch the two LARGE datagen inputs into datagen/inputs/ and verify all four against
# inputs/MANIFEST.md5. The strain table is in git. The SHIC30 probe set is PROPRIETARY and
# never distributed: copy it in yourself, or pass PROBES_SRC=/path/to/SHIC30_probes.fasta and
# this script copies it into place.
#
#   viral panel  allvirusgenomes_poly-a_removed_hand_edit.fasta  (160 MB)
#                TELSVirus's hand-edited panel; git-lfs in the TELSVirus repo, gitignored
#                copy in Duplo/resources/. Taken from the first readable FASTA among:
#                VIRAL_SRC, $REPO/resources/<name>, $TELSVIRUS_REPO/resources/test/<name>.
#   host genome  GCF_000003025.6_Sscrofa11.1_genomic.fna.gz         (781 MB)
#                Sus scrofa Sscrofa11.1, NCBI RefSeq GCF_000003025.6. The file the archived
#                library was built from is byte-identical to NCBI's download (same md5), so
#                it is copied from HOST_SRC when set, else downloaded from the NCBI FTP.
#
#   bash experiments/synthetic/datagen/fetch_inputs.sh
#   HOST_SRC=/path/to/Sus_Scrofa_ref_genome.fna.gz bash experiments/synthetic/datagen/fetch_inputs.sh
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$SCRIPT_DIR/../../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"
INPUTS="${INPUTS:-$SCRIPT_DIR/inputs}"
VIRAL_NAME=allvirusgenomes_poly-a_removed_hand_edit.fasta
HOST_NAME=GCF_000003025.6_Sscrofa11.1_genomic.fna.gz
HOST_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/003/025/GCF_000003025.6_Sscrofa11.1/$HOST_NAME"
TELSVIRUS_REPO="${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus}"

want_md5() { awk -v n="$1" '$2 == n {print $1}' "$INPUTS/MANIFEST.md5"; }
have_ok()  { [[ -f "$1" ]] && [[ "$(md5sum < "$1" | cut -d' ' -f1)" == "$2" ]]; }

# ---- viral panel ----
V="$INPUTS/$VIRAL_NAME"; VM="$(want_md5 "$VIRAL_NAME")"
if have_ok "$V" "$VM"; then
    echo "viral panel: already present and verified"
else
    found=""
    for src in "${VIRAL_SRC:-}" "$REPO/resources/$VIRAL_NAME" "$TELSVIRUS_REPO/resources/test/$VIRAL_NAME"; do
        [[ -n "$src" && -f "$src" ]] || continue
        # A git-lfs clone without `git lfs pull` leaves a ~130-byte pointer file, not a FASTA.
        [[ "$(head -c 1 "$src")" == ">" ]] || { echo "  skipping $src: not a FASTA (git-lfs pointer?)"; continue; }
        echo "viral panel: copying $src"; cp "$src" "$V"; found=1; break
    done
    [[ -n "$found" ]] || { echo "ERROR: no copy of $VIRAL_NAME found." >&2
        echo "  Clone TELSVirus and run 'git lfs pull' in it, or set VIRAL_SRC=/path/to/$VIRAL_NAME" >&2; exit 1; }
fi

# ---- host genome ----
H="$INPUTS/$HOST_NAME"; HM="$(want_md5 "$HOST_NAME")"
if have_ok "$H" "$HM"; then
    echo "host genome: already present and verified"
elif [[ -n "${HOST_SRC:-}" ]]; then
    echo "host genome: copying $HOST_SRC"; cp "$HOST_SRC" "$H"
else
    echo "host genome: downloading $HOST_URL (781 MB)"
    curl -L --fail --retry 3 -o "$H.part" "$HOST_URL" && mv "$H.part" "$H"
fi

# ---- probe set (proprietary: never fetched, only copied from a copy you hold) ----
P="$INPUTS/SHIC30_probes.fasta"
if [[ ! -f "$P" && -n "${PROBES_SRC:-}" ]]; then
    echo "probe set: copying $PROBES_SRC"; cp "$PROBES_SRC" "$P"
fi

# ---- verify everything ----
echo "verifying $INPUTS against MANIFEST.md5 ..."
( cd "$INPUTS" && md5sum -c --ignore-missing MANIFEST.md5 )
if [[ ! -f "$P" ]]; then
    echo "NOTE: SHIC30_probes.fasta is not in $INPUTS. It is proprietary and not distributed;" >&2
    echo "  copy it there (or re-run with PROBES_SRC=/path/to/it) before run_pipeline.sh." >&2
    exit 1
fi
echo "all four datagen inputs present and verified in $INPUTS"
