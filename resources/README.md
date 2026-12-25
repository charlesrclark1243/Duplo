# Reference files

The reproduction scripts in `slurm/` expect their reference files in this folder. Four of them are included in the repository; the others come from TELSVirus and NCBI.

| File | Source | Used for |
|---|---|---|
| `all_prrsv.genomes.fna` | included | PRRSV reference set of the serum analysis |
| `sequences.tsv` | included | source, length and identical copies of each sequence in `all_prrsv.genomes.fna` |
| `strain_db.species.tsv` | included, built from NCBI | NCBI species of each accession of the viral database (oral analysis, Table 2); NCBI has since withdrawn MF143192.1, so it can no longer be rebuilt exactly |
| `species_map.tsv` | included, built from NCBI | the same mapping with NCBI accession versions and taxonomy ids (Table 3); written by the same run of `ncbi_species_map.py` |
| `allvirusgenomes_poly-a_removed_hand_edit.fasta` | TELSVirus | viral database |
| `strain_db.tsv` | TELSVirus | strain names of the viral database |
| `MN073106.1.fna` | NCBI | the PRRSV genome scored in the serum analysis (the genome reported in the TELSVirus study) |
| `hosts/Sus_Scrofa_ref_genome.fna.gz` | NCBI | host genome (GCF_000003025.6, Sscrofa11.1) |
| `test/` | included, from TELSVirus | ONT Rapid Barcode set and small test reads |

## PRRSV reference set

`all_prrsv.genomes.fna` holds the 2,009 PRRSV genomes (14,392 to 15,672 bp) to which the serum reads were aligned for MarkDuplicates, SAMtools markdup and FastDup, and to which every method's deduplicated reads were aligned to score PRRSV coverage.

| Source | Sequences |
|---|---|
| GenBank accessions that are also in the viral database | 1,024 |
| Further GenBank accessions | 581 |
| Genomes from MVDL, named `MVDL-PRRSv-N`, released with permission | 404 |

GenBank sequences keep their accession and GenBank description in the FASTA header.

The file contains 1,863 distinct sequences. Identical copies were kept, because the alignments used the file as it is. `sequences.tsv` gives, for each sequence, its source, its length, the MD5 of its sequence, and the first earlier sequence it is identical to, if any:

- the 404 MVDL genomes contain 281 distinct sequences;
- eight MVDL genomes (`MVDL-PRRSv-102` and `-104` to `-110`) are identical to nine GenBank genomes in the set;
- 14 GenBank sequences are identical to an earlier GenBank sequence.

```
b37831613f19f1ea5d37512eab42d873  all_prrsv.genomes.fna
2ffd1a98fbc04955dcc0e8716dbe9442  sequences.tsv
```

## Files from TELSVirus

The viral database and its strain table are in the `resources/test/` folder of [TELSVirus](https://github.com/jonathan-bravo/TELSVirus). The FASTA is stored in Git LFS. Without `git lfs pull`, the file is a pointer of about 130 bytes in place of the 160 MB FASTA, so check the checksums before copying:

```bash
git clone https://github.com/jonathan-bravo/TELSVirus.git && cd TELSVirus
git lfs install && git lfs pull
md5sum resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta resources/test/strain_db.tsv
# f0dd69363990479ac7f29ada4ab572e8  resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta
# a16e54a0debd3b708d70ffe48045e13c  resources/test/strain_db.tsv
cp resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta resources/test/strain_db.tsv \
   /path/to/Duplo/resources/
```

## Files from NCBI

The PRRSV genome MN073106.1 (header shortened to the accession, 60 bases per line) and the host genome
Sscrofa11.1 (`experiments/synthetic/datagen/fetch_inputs.sh` downloads the same file for the simulated
data):

```bash
{ echo '>MN073106.1'
  curl -s 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MN073106.1&rettype=fasta&retmode=text' \
    | grep -v '>' | tr -d '\n' | fold -w 60; echo; } > resources/MN073106.1.fna
mkdir -p resources/hosts
curl -o resources/hosts/Sus_Scrofa_ref_genome.fna.gz \
  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/003/025/GCF_000003025.6_Sscrofa11.1/GCF_000003025.6_Sscrofa11.1_genomic.fna.gz
md5sum resources/MN073106.1.fna resources/hosts/Sus_Scrofa_ref_genome.fna.gz
# d30ce6d37b25464c353155b493fb3906  resources/MN073106.1.fna
# 7e8201799720ce3e2ba63cc83f0326aa  resources/hosts/Sus_Scrofa_ref_genome.fna.gz
```
