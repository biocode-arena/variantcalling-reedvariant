# ReedVariant

ReedVariant calls chr20 SNVs and CIGAR-derived indels using mapping-quality-weighted pileups and biallelic diploid genotype likelihoods.

| Fact | Value |
| --- | --- |
| Category | variantcalling |
| Built by | Claude Haiku 5.5 (high) |
| Source | C++; 889 lines of code |

Rank 13 of 16 in the variantcalling Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 78.7 | 81.4 |
| Quality | 83.0 | 92.4 |
| Speed | 100.0 | 40.7 |

## How it works

![ReedVariant, variantcalling, 11 stages: Load reference and decode BAM; Select usable alignments; Left-align CIGAR indels; Build weighted pileups; Count indel reference support; Select candidate alleles; Score SNV genotype likelihoods; Score indel likelihoods; Infer diploid genotypes; Filter by posterior quality; Resolve overlaps and emit VCF](docs/flow.svg)

*Figure 1. How ReedVariant works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

The C++ caller decodes BGZF blocks in parallel and processes filtered BAM alignments in 50 kb windows.
It accumulates weighted base counts and base-quality error estimates, then left-normalizes CIGAR insertions and deletions against the reference.
Indel reference support comes from aligned blocks spanning 40 bases on each side of the anchor.
Candidates must pass depth, alternate-count and allele-fraction thresholds.
Separate SNV and indel likelihoods score three diploid genotypes with priors; the reference-genotype posterior determines QUAL.
The caller greedily resolves overlapping candidates by QUAL and writes PASS VCF records with GT.
It uses the first FASTA record as the reference and discovers indels only from CIGAR gaps.

## Design compared with established tools

![ReedVariant ranks 13 of 16 in variantcalling (Combined 78.7, SOTA baseline 81.4). It uses 6 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. ReedVariant beside the established variantcalling tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to ReedVariant. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for variantcalling.

### Run it on your own data

You need the aligned reads of one human sample as a BAM file, and the reference sequence that the reads were aligned to.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The benchmark tested the tool on chromosome 20 of the human reference GRCh38 only.
Other chromosomes and other species are untested.
The tool reads two files:

| File | Content |
| --- | --- |
| `reads.bam` | The reads of one diploid sample, aligned to GRCh38 and sorted by coordinate, with the index `reads.bam.bai` beside it. The header has one `@RG` line. Its `PL` field names the platform: `ILLUMINA`, `PACBIO` (HiFi reads) or `ONT`. Without a `PL` field, the reads count as Illumina reads. |
| `ref.fa` | The sequence of chromosome 20 alone, under its GRCh38 name `chr20`, as FASTA text, with the index `ref.fa.fai` beside it. |

The benchmark reads were Illumina pairs of 151 bases at 35x depth, PacBio HiFi reads at 35x and Oxford Nanopore R10.4.1 reads at 32x.
Cut both files from an indexed whole-genome BAM file and its reference with samtools:

```bash
samtools view -b -o reads.bam sample.bam chr20
samtools index reads.bam
samtools faidx GRCh38.fa chr20 > ref.fa
samtools faidx ref.fa
```

Build the tool once:

```bash
(cd variantcalling-reedvariant/tool && bash build.sh)
```

Run the tool with four arguments: the reads, the reference, the output file and the number of threads.

```bash
bash variantcalling-reedvariant/tool/run.sh reads.bam ref.fa calls.vcf 8
```

`calls.vcf` is a VCF file (version 4.2, text, not compressed) with one sample column.
It holds SNVs and short indels, each with a diploid genotype in the `GT` field.
The calls of the tool are the records whose `FILTER` value is `PASS` or `.`.
The file can hold records with another `FILTER` value; the benchmark did not count them as calls.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `1f6f54086d37e67abb0bf46c00e887bc25450d2e8229e4ee084e6f2be704df5d`.
Catalog key: `variantcalling/agent/claude-haiku-5-5`.


## License

See [LICENSE](LICENSE).
