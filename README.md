# Yunnan pig WGS — analysis workflow

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22657408.svg)](https://doi.org/10.5281/zenodo.22657408)

Whole-genome sequencing workflow for *A whole-genome variant dataset for 234 indigenous pigs from
nine breeds in Yunnan, China*.

- Raw reads: NCBI SRA [PRJNA1510310](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1510310)
- Variants: EMBL-EBI EVA [PRJEB125594](https://www.ebi.ac.uk/eva/?eva-study=PRJEB125594)
- Reference: *Sus scrofa* Sscrofa11.1 (GCA_000003025.6 / GCF_000003025.6)

## Scripts

| Script | Step | Output |
| --- | --- | --- |
| `00_config.sh` | Paths, tool locations and thresholds — the only file to edit | — |
| `01_fastp_fastqc.sh` | Read filtering (fastp) and quality assessment (FastQC) | Table 1 |
| `02_mapping_bwa_mem2.sh` | `bwa-mem2 mem -M` piped into `samtools sort`, then read groups | BAM |
| `03_markdup.sh` | Duplicate removal (Sambamba markdup) | Analysis-ready BAM |
| `04_bam_qc_depth.sh` | `samtools flagstat` and `mosdepth` | Table 2 |
| `05_haplotypecaller_gvcf.sh` | GATK HaplotypeCaller in `-ERC GVCF` mode, 1 Mb windows | Per-sample GVCF |
| `06_combine_genotype.sh` | GATK CombineGVCFs and GenotypeGVCFs (joint genotyping) | Raw cohort VCF |
| `07_filter_release.sh` | Biallelic records of the 234 pigs, AC/AN/AF recomputed, GATK hard filters written to FILTER (BCFtools), release set = PASS and missing rate ≤ 0.1 | `yunnan234.all.vcf.gz`, `yunnan234.release.vcf.gz` |
| `08_annovar_annotate.sh` | ANNOVAR against Ensembl release 116 (release set) | Figure 4 |
| `09_variant_stats.sh` | Ti/Tv, mutation spectrum, variants per 1 Mb window on the 18 autosomes (release set) | Figure 2, Figure 3 |
| `10_report_actual_parameters.sh` | Collects the command lines each tool recorded in its own output | Provenance report |
| `run_all.sh` | Driver for all steps, or a subset | — |

`example/` holds a sample sheet (`samples.tsv`) and the Sscrofa11.1 chromosome list
(`chr_length.tsv`) in the formats the scripts expect.

## Requirements

fastp 1.0.1 · FastQC 0.12.1 · BWA-MEM2 2.2.1 · SAMtools 1.17 · Sambamba 1.0.1 · mosdepth 0.3.6 ·
GATK 4.6.2.0 · BCFtools 1.22 (plugins `fill-tags`, `setGT`) · PLINK 2.0 · ANNOVAR 2019Oct24
(with UCSC `gtfToGenePred`) · Python 3.6+ (standard library only)

## Usage

Point `00_config.sh` at your reference genome, sample sheet and tool paths, then:

```bash
bash run_all.sh          # every step
bash run_all.sh 01 02 03 # selected steps
```

Every step detects finished output and skips it, so an interrupted run can be restarted by
re-issuing the same command. The published dataset was produced by running these same commands
with samples scheduled in parallel across a compute cluster.

## Read filtering parameters

`01_fastp_fastqc.sh` invokes fastp with `-w 6 -z 7` (threads, gzip level) and otherwise relies on the
defaults of fastp v1.0.1, which are:

- adapters trimmed by per-pair overlap analysis (paired-end reads need no adapter sequence list)
- `-q 15 -u 40` — discard a read when more than 40% of its bases fall below Phred quality 15
- `-n 5` — discard a read containing more than 5 ambiguous (N) bases
- `-l 15` — discard reads shorter than 15 bp after trimming

Changing `FASTP_OPTS` produces a different clean read set from the one deposited under
PRJNA1510310. `10_report_actual_parameters.sh` reads the command line fastp records in each of its
JSON reports, so the settings behind the deposited data can always be confirmed directly.

## Variant filtering

Joint genotyping produced one cohort VCF. `07_filter_release.sh` keeps the 234 pigs and the biallelic
records with an alternative allele among them, sets half calls (`./1`) to missing, recomputes
AC/AN/AF from the 234 genotypes, keeps duplicate records once and writes the GATK hard-filter result
to the FILTER column (records are flagged, not removed):

- SNPs: `QD < 2 || FS > 60 || MQ < 40 || MQRankSum < -12.5 || ReadPosRankSum < -8 || SOR > 3`
- InDels: `QD < 2 || FS > 200 || ReadPosRankSum < -20 || SOR > 10`

The release set holds the PASS records with a genotype missing rate ≤ 0.1. No allele-frequency
filter is applied. Only the 18 autosomes are released.

## Base quality score recalibration

BQSR is not applied. Variants are called with GATK HaplotypeCaller, which reassembles reads locally
and models base qualities in its pair-HMM. Benchmarks on samples with a known truth set found that
BQSR changed HaplotypeCaller calls little and, at 10–20× coverage, reduced SNP sensitivity
(Tian et al. 2016, BMC Bioinformatics 17:403, doi:10.1186/s12859-016-1279-z); pre-processing
including BQSR had a modest effect on concordance (Warden et al. 2014, PeerJ 2:e600,
doi:10.7717/peerj.600). BQSR also needs a known-sites VCF, which is not available for these breeds.

## Citation

See `CITATION.cff`. Please cite both this workflow and the associated data descriptor.

## License

MIT — see `LICENSE`.
