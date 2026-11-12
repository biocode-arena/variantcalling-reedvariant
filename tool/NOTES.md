# variantcaller: germline SNV and short-indel caller

Entry point: `run.sh <reads.bam> <ref.fa> <out.vcf> <threads>`.
`build.sh` compiles `vc.cpp` into `vc` in this directory with `g++ -O2 -std=c++17 -pthread`.
`run.sh` builds `vc` if it is missing, then execs it. No GPU is used. There are no
external libraries: no zlib (the headers are not installed), no htslib, no samtools.

## Algorithm

1. **BAM input.** BGZF blocks are read in batches of about 8 MB of compressed data.
   Each batch is inflated in parallel by `threads` workers with a small RFC 1951
   decoder (canonical Huffman decoding, the same design as zlib's public-domain
   `puff.c`). Records are parsed from the uncompressed stream. Only chr20 records are
   kept. Records with flags 0x4, 0x100, 0x200 or 0x400 are dropped, and so are records
   with MAPQ below `minMapq` (5). Supplementary records (0x800) are kept, because long
   reads split over several alignments carry real evidence. A record whose CIGAR
   query length does not equal `l_seq` (for example `*` sequence) is skipped.
2. **Platform.** The first `@RG` line with a `PL` field names the platform: `PACBIO`
   (HiFi), `ONT`, or anything else (Illumina). Missing `PL` means Illumina. Platform sets
   the error and indel priors below.
3. **Windows.** The chromosome is processed in 50 kb windows. Reads are streamed in
   order and kept while they overlap a window. Soft-clipped bases are never counted as
   evidence, and hard-clipped bases are absent from the record.
4. **Pileup.** For each aligned base in the window, the caller accumulates a weighted
   count per base (weight `min(1, MAPQ/20)`), and the summed per-base error
   `max(10^(-Q/10), errFloor)`. Depth counts every aligned base.
5. **Indel events, left-normalised.** Each insertion or deletion in a CIGAR is shifted to
   its leftmost equivalent position in the reference (rotation for insertions, shift for
   deletions while the bases match). This puts the aligner's inconsistent gap placement
   in homopolymers and tandem repeats onto one canonical allele, so reads that agree on
   the haplotype agree on the key. The normalisation uses the reference only; no
   known variant lists are used.
6. **Reference support for indels.** A read counts as reference support for an indel
   anchored at `a` only if its aligned block spans `[a-K, a+K]` (K = `ambK` = 40) with
   no event inside. Reads clipped or realigned near the event are treated as neither
   support nor refutation. This was the largest single gain on dev (indel F1 0.68 to
   0.94, see below).
7. **Candidates.** SNV: the most common non-reference base, with at least `minAlt`
   weighted reads and an alt fraction of at least `minAF`. Indel: a normalised event
   with at least `minAlt` reads and an alt fraction of at least `minAF`. Depth must be at
   least `minDepth`.
8. **Genotype model.** Biallelic diploid likelihoods over {0/0, 0/1, 1/1}.
   SNV: each reference-base read has error `e_R` and each alt-base read has error
   `e_A`, using the mean per-base error in each class. Indel: an alt-event read has
   error `indelErr` under 0/0, a reference-support read has error `indelErr` under 1/1,
   and both are 0.5 under 0/1. Priors: het 1e-3 and hom 5e-4 for SNVs, het 1e-4 and hom
   5e-5 for indels. QUAL is `-10 log10 P(0/0 | data)`. A call is made when QUAL is at
   least `minQual` (10); the genotype is the more likely of 0/1 and 1/1.
9. **Output.** Candidates are sorted by position. Overlapping candidates (an SNV inside
   a deletion span, for example) are resolved by keeping the higher QUAL. Calls are
   written as PASS records with `GT` only, one sample column, `chr20` only.

### Platform parameters

| | Illumina (default) | PacBio HiFi | ONT |
|---|---|---|---|
| `minAlt` | 2 | 2 | 3 |
| `minAF` | 0.10 | 0.10 | 0.15 |
| `errFloor` (SNV) | 0.001 | 0.001 | 0.02 (effective floor per base) |
| `indelErr` | 0.005 | 0.001 | 0.03 |
| `minDepth` | 4 | 4 | 4 |

The HiFi and ONT values are reasoned from the platforms' error profiles, not tuned.
No long-read truth was available, so they are untested beyond running on relabelled
Illumina BAMs (see below).

## Tuning and results (dev only)

Dev is the same slice used for tuning, so these numbers are optimistic. Scoring is
a local proxy (`scratch/eval.py`): both truth and calls are left-normalised, then matched
on position, alleles and alt-allele count inside `confident.bed`. This is not hap.py,
so it does not reproduce vcfeval's haplotype-aware matching in complex regions.

| run | F1 | SNP F1 | indel F1 | precision | recall | GT errors |
|---|---|---|---|---|---|---|
| first version (ref support = depth minus reads with an event at the anchor), `indelErr` 0.002 | 0.838 | 0.992 | 0.683 | 0.945 | 0.950 | 65 |
| `ambK` = 0 (block-spanning ref support), `indelErr` 0.005 | 0.753 | 0.992 | 0.514 | 0.922 | 0.925 | 100 |
| `ambK` = 8 | 0.911 | 0.992 | 0.830 | 0.966 | 0.971 | 30 |
| `ambK` = 20 | 0.955 | 0.992 | 0.918 | 0.978 | 0.985 | 11 |
| `ambK` = 40 (default) | 0.968 | 0.991 | 0.944 | 0.979 | 0.989 | 5 |
| `ambK` = 50 | 0.963 | 0.992 | 0.933 | 0.980 | 0.987 | 8 |

Sweeps with little effect on dev: `errFloor`, `minQual` (5 to 30), `minAF`, `minAlt`,
`minDepth`, and the SNV and indel priors. A 10x subsample of dev (28% of read names,
`scratch/sub10.bam`) scores F1 0.875 with `ambK` = 40, against 0.83 with `ambK` = 8.
The MAPQ setting makes little difference on dev (`minMapq` 20 with a flat cut gives F1
0.968; `minMapq` 5 with weights gives 0.967). I kept the weighted version because the
task says a flat cut loses recall in segmental duplications, and dev has no such regions.

## Known limits

- Indels are called from read CIGARs only. There is no local re-alignment or haplotype
  assembly, so an indel that the aligner leaves soft-clipped at its anchor gives no
  alt evidence.
- Each site is biallelic. Multi-allelic sites keep only the best alt.
- The pileup is single-threaded. Only BGZF inflation uses the thread count.
- The HiFi and ONT parameters are not tuned on real data. The ONT indel error (0.03) and
  error floor are guesses.

## Research and references

No external papers or tool sources were consulted in this session. The inflate design
follows the public-domain `puff.c` structure, the BGZF/BAM layout follows the SAM
specification, and the left-normalisation idea is the standard one used by vt and
bcftools norm. The code was written independently and calls no banned tool.

## Commands run

```sh
# build (also what the benchmark runs)
sh variantcaller/build.sh

# dev run and proxy score
./variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa scratch/dev1.vcf 8
python3 -I scratch/eval.py scratch/dev1.vcf

# parameter sweeps (overrides are key=value after the thread count)
./variantcaller/vc ../dev/mini/reads.bam ../dev/mini/ref.fa scratch/s.vcf 8 ambK=40 indelErr=0.005
python3 -I scratch/eval.py scratch/s.vcf

# test BAMs: 10x subsample, and PL relabelled to PACBIO / ONT
python3 -I scratch/rewrite_bam.py ../dev/mini/reads.bam scratch/sub10.bam "" 0.28
python3 -I scratch/rewrite_bam.py ../dev/mini/reads.bam scratch/hifi.bam PACBIO 1.0
python3 -I scratch/rewrite_bam.py ../dev/mini/reads.bam scratch/ont.bam ONT 1.0
./variantcaller/vc scratch/hifi.bam ../dev/mini/ref.fa scratch/hifi.vcf 8

# fresh-copy check: copy variantcaller/ elsewhere, run build.sh, then run.sh
```

Final dev run from a fresh copy: `run.sh` took 1.0 s wall, 1.0 s user, and 147 MB
peak RSS on the 1 Mb slice.
