# trim_reads.smk - Barcode trimming rule (duplo_trim)
#
# The C++ trimmer:
# - Detects barcodes in read sequences by exact match
# - Splits reads at an interior barcode (more than 50 bp from both ends), creating _A and _B
#   pieces that are each trimmed again
# - At an end with a barcode (within 50 bp), cuts 13 bp past it; at an end without one, crops
#   crop_len bases
# - Drops reads shorter than 50 bp after trimming

# C++ binary directory (relative to workflow root)
CPP_BIN_DIR = config.get("cpp_bin_dir", "cpp/bin")

# Valgrind memory debugging (for development only - very slow!)
# Enable with: --config run_valgrind=True
RUN_VALGRIND = config.get("run_valgrind", False)
VALGRIND_CMD = "valgrind --leak-check=full --show-leak-kinds=all --track-origins=yes" if RUN_VALGRIND else ""


rule trim_reads:
    """Trim barcodes and read ends, and split chimeric reads at interior barcodes."""
    input:
        fastq=f"{OUTDIR}/{{sample}}_concat.fastq.gz",
    output:
        trimmed=f"{OUTDIR}/{{sample}}_trimmed.fastq.gz",
        logfile=f"{OUTDIR}/{{sample}}_trimmed.log",
    params:
        crop=CROPLEN,
        barcodes=BARCODES,
        cpp_bin=CPP_BIN_DIR,
        valgrind=VALGRIND_CMD,
    benchmark:
        f"{BENCHDIR}/{{sample}}_trim_reads.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_trim_reads_snakemake.log"
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_trim \
            --infile {input.fastq} \
            --logfile {output.logfile} \
            --outfile {output.trimmed} \
            --barcodes {params.barcodes} \
            --crop {params.crop}
        """
