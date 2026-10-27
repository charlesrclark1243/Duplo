# Independent seven-strain HIV validation

Requested 2026-10-21: repeat the pre-dedup / Duplo / Picard -> RVHaplo
experiment on the seven-strain HIV mixture of devider's synthetic benchmark,
with PCR duplicates simulated as for the minor-haplotype libraries
(main-text Sections 2.2.6 and 5.4.8; Supplementary Table S32).

## Provenance

Source: https://github.com/bluenote-1577/devider-test, commit
`4fad924b9c9fb6ca1a9888907ef3948d68d0b538`, `hiv_snaketest/config.yaml`, setup1.
Paper: https://doi.org/10.1101/gr.280510.125.

Truth accession order: OR483999.1, OR483988.1, OR483990.1, OR483987.1,
OR484006.1, OR484012.1, OR483993.1; abundance weights 20:10:9:7:5:3:1.
The alignment reference is OR483991.1 (not one of the seven truth haplotypes).
NCBI sequence checksums and source commit are recorded in
`/blue/boucher/cclark9/data/devider_hiv7/provenance.json`.

## Suite (9 libraries, 27 RVHaplo analyses)

Three replicates (seeds 2026, 2027, 2028) at each of 90%, 95% and 99% accuracy.
devider's own simulated reads span whole genomes and carry no PCR duplicates, so
the libraries use the chain of the minor-haplotype experiment instead: the same
RAmpSim background-fragment sampler, 20,000 founders, median length 700, log-SD 0.4.
RAmpSim samples accession proportional to abundance times genome length; weights
here are ratio/length so expected *molecule* ratios equal 20:10:9:7:5:3:1.
RAmpSim uses OS randomness; the saved fragments and their SHA256 are the data of
record. Seeds control PCR, sequencing errors, and strand mixing, not RAmpSim.
Existing PCR simulator: 10 cycles, efficiency 0.9, heritable substitution rate
1e-4, 200,000 sampled copies. PBSIM3 ONT-HQ at 90%,95%,99% mean accuracy; 50:50
strand mixing by the existing script. Founder/read truth is preserved.

Duplo uses the existing minor experiment's moderate settings (0.30 edit fraction,
0.10 Jaccard, 0.70 endpoint threshold, 37-bp crop). Picard uses the same raw input
alignment/marking convention as that experiment. The pre-dedup arm also uses raw
reads. Thus preprocessing is not identical across tools; this matches the existing
experiment and must not be described as a matched-trimming comparison.
All three RVHaplo arms use full tool outputs, OR483991.1, and the same existing
RVHaplo wrapper/settings. No tuning to the new truth genomes.

## Scoring (declared before results)

The existing two-haplotype scorer cannot handle seven unequal/indel-containing
genomes. This scorer projects truth/predicted sequences onto OR483991.1 with edlib,
tests both orientations, and uses polymorphic SNP positions with unambiguous bases
in all seven truth genomes. Indel-only distinctions are not scored.
One-to-one matching maximizes the number of qualifying truth matches, then minimizes
SNP error. A qualifying match covers >=80% of reference bases and informative SNP
sites and has <=10% errors at called informative SNPs. Partial/extra predictions
are retained in the detailed output. Thresholded recovery is not exact-sequence
recovery, nor is it devider's published fractional-SNP-recovery metric.

Outputs include predicted count, signed count error, recovered truth haplotypes,
unmatched predictions, rarest-strain recovery, and abundance L1 error using matched
predictions (unrecovered strains assigned zero). Truth abundance is the observed
distinct-founder fraction; all-founder fractions are also saved. Completed runs with no haplotypes are scored as zero
recovery; unfinished tasks are explicitly labelled and excluded from success claims.

## Molecules kept

`molecules_kept.py` counts, from the truth labels, how many of the ~20,000 sequenced molecules each
arm's output represents and how many surplus sequences it carries from incompletely collapsed
duplicate families, over all output sequences and over those aligned to OR483991.1 (RVHaplo's
input). An output sequence stands for the molecule contributing most of its reads, ties included,
as in main-text Section 5.4.5. Writes `results/devider_hiv7/molecules_kept.tsv`; Supplementary
Table S32 uses the aligned columns.

## Jobs

`slurm/synthetic/devider_hiv_prepare.sh`: three tasks (one per replicate), each prepares three libraries.
`slurm/synthetic/devider_hiv_rvhaplo.sh`: 27 tasks (library x tool), after preparation.
`slurm/synthetic/ground_truth_score.sh`: scoring after all RVHaplo tasks end, including failures (benchmark.py score, depth-control arms, molecules_kept.py, compare_results.py, threshold_robustness.py).
Preparation and per-reference completion markers support resubmission. Runs interrupted
mid-inference restart that reference; there is no internal RVHaplo checkpoint.
