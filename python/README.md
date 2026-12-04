# scphasedcn (Python extractor)

Extraction layer of the [scphasedcn](https://github.com/ljwharbers/scphasedcn) single-cell copy-number caller (the R package of the same name). One pass
per chromosome over a SPLONGGET DNA BAM (10x Multiome barcodes in the `CB` tag, Oxford Nanopore reads) writes the
directory the scphasedcn R package reads:

- `bins_<tag>.h5ad` (`bins_100kb.h5ad` at the default 100 kb bins; the name follows `--binsize`): fragment counts
  per cell x bin, with GC, blacklist / tandem-repeat fractions and centromere flags per bin;
- `fragments.tsv.gz` + `.tbi`: one row per fragment with cell, flags, haplotype (from phased heterozygous SNPs) and
  phase set;
- `cells_qc.tsv`: per-cell QC; `alleles_dna.h5ad`: allele counts per cell x SNP; `summary.json` (written last: a
  directory without it holds an unfinished merge; its `format_version`, also in the `uns` of the h5ad files, is the
  version of this layout, which the R package checks before it reads the directory).

What the R caller reads: of the bins file, `X` (clean fragment counts, cells x bins), `obs` (per-cell QC) and `var`
(per-bin annotation); the fragment table (the haplotype-assigned fragments: the molecule votes of the allele
channel); and `cells_qc.tsv`. The rest is for other uses: the bins file's `layers` (`frag_long`, `frag_short`, `span`, `hapA`,
`hapB`, `hap_ambig`) and `obsm` (fragment-length and MAPQ histograms per cell), `alleles_dna.h5ad` (per-SNP allele
counts, e.g. for SNP-level analyses), `summary.json` (counts and parameters of the run) and `partials/` (the
per-chromosome inputs of `merge`).

Coordinates: bins (`var` `start` / `end` of the bins file) and fragments (`start` / `end` of the fragment table, also
`--region`) are 0-based, half-open, as in BED. SNP positions (`pos` in a partial's `snps.tsv` and in the `var` of
`alleles_dna.h5ad`, and in the SNP names `chrom:posREF>ALT` there) are 1-based, as in the VCF.

```bash
pip install ./python            # or: the scphasedcn container / conda environment
scphasedcn run --bam sample.bam --barcodes barcodes.tsv.gz --fasta GRCh38.fa \
    --snps het_phased.vcf.gz --phased --out results/sample/extract --jobs 8
```

`scphasedcn run` extracts every chromosome in parallel and merges; `scphasedcn extract --chrom <c>` and
`scphasedcn merge` are the same steps for one cluster job per chromosome. `scphasedcn select-hets` selects the
heterozygous SNVs of a phased VCF (Clair3 + longphase) for `--snps` (optionally only sites of a population `--loci`
file, whose contig names may differ by the `chr` prefix; selecting no site is an error, selecting no autosomal site a loud warning). `scphasedcn hybrid-phase` orients those
read-backed phase blocks with a population-phased VCF of the same sample and writes one phase set per chromosome
(recommended for the normal-tissue mode of the caller; see below). `scphasedcn index-check` checks the BAM index
(exit status 1 when it is missing or older than the BAM) and can write a fresh one to a separate path (`--reindex`,
then `--index` in `extract` / `run`). `extract` and `run` make the same check before they read the BAM and stop on a
missing or older index (`.bai` or `.csi`); `--allow-stale-index` accepts an older index that is known to match, with a
warning.
See `scphasedcn <command> --help` and the scphasedcn documentation for the input requirements and the phasing recipe.

Options worth knowing:

- `--barcode-map`: a TSV with columns `atac_barcode` and `rna_barcode`. A whitelist in RNA-barcode space (10x
  Multiome GEX barcodes) is translated to the ATAC barcodes of the BAM's `CB` tag.
- `--peaks`: an optional peak BED file (a file, not a directory) for FRiP per cell and `peak_bp` per bin (QC only).
- `--layers`: a comma list of `depth`, `alleles`, `fragments` (default: all three, which is what the R package
  reads; the per-cell QC tables are written with `depth` and `alleles`, and the old name `qc` is accepted and
  ignored). `--layers alleles,fragments` recomputes the allele layer alone, e.g. with a new VCF. With `--snps`, the
  fragment table gets its haplotype votes also when the `alleles` layer is not written.
- `--snps`: a bgzipped, tabix-indexed VCF whose contig names match the BAM (`chr2`, not `2`); both are checked before
  the BAM pass. Phased genotypes without a `PS` field (e.g. population phasing) form one phase set per contig, with
  a warning: population-only phasing has switch errors every few megabases, so read-based phase sets are preferable.
  A VCF with several samples needs `--vcf-sample` (yaml: `vcf_sample`).
- `--vote-ps first|majority`: how a fragment's haplotype vote treats phase sets. `first` (default): the majority over
  all phased SNPs the fragment covers, filed under the phase set of the first one. Phase sets are not oriented
  relative to each other, so a fragment across a phase-block junction mixes unrelated haplotype labels; `majority`
  lets only the SNPs of the phase set holding most of the fragment's phased SNP observations vote and files the
  fragment under that phase set (a tie between phase sets: ambiguous, hap 3). Recorded in `params.json` and in
  `DONE` with the inputs of the alleles and fragments layers: `merge` refuses partials with different `--vote-ps`.
- `--binsize` (default 100000) and `--tag`: the bins are written to `bins_<tag>.h5ad`, the tag by default named after
  the bin size (`100kb` for 100000, `50kb`, `1Mb`; `<n>bp` for a size that is not a whole number of kb; `merge` takes
  the bin size of the partials). The R caller finds the bins file of the directory (`bins_100kb.h5ad` when present,
  else the single `bins_<tag>.h5ad`): one bins file per extraction directory, so `merge` removes any other
  `bins_*.h5ad` there (e.g. of an earlier run at another bin size) when it writes its own.
- Cell barcodes: a trailing `-1` is optional on both sides (whitelist and BAM `CB`). A chromosome where no record
  is in a whitelisted cell while many are in other barcodes stops the extraction (wrong whitelist).
- `merge` without `--chroms` (and without `chroms` in the yaml sample) merges the chromosomes `run` extracts: the main
  chromosomes (chr1-22, X, Y, M) in the header of the BAM recorded in the partials (when that BAM cannot be read, the
  main chromosomes with a partial directory, finished or not). It fails when a chromosome to merge has no finished
  partial (an extract job that died or never ran), naming it; `--allow-missing` merges without it and lists it as
  `missing` in `summary.json`. A partial directory without `DONE` is always reported. It also fails when the partials were extracted from different inputs (cells, bin size, BAM, SNP file, `--vote-ps`, masks: recorded in each
  partial's `DONE`). `--region` writes `partials/region_<chrom>_<start>-<end>`, which `merge` does not merge.

`scphasedcn alleles-cdna` + `scphasedcn merge-cdna` (optional): the cDNA allele layer of the same nuclei, from a
SPLONGGET cDNA BAM (genome-aligned, deduplicated, cell barcode in `CB`, UMI in a tag). This restores a channel of the
pre-release extractor that was removed before 0.1.0; it is read only by the R function `cdna_support()`
(tumour mode) and never changes the DNA outputs of the directory.

```bash
for c in $(echo chr{1..22} chrX); do       # one cluster job per chromosome
  scphasedcn alleles-cdna --bam cdna.genome.dedup.bam --snps het_phased.vcf.gz --phased \
      --barcodes barcodes.tsv.gz --barcode-map barcode_mapping.tsv --umi-tag UB --chrom $c --out results/sample/cdna
done
scphasedcn merge-cdna --out results/sample/cdna
```

- `--snps`: the same VCF as the DNA extraction (`cdna_support()` refuses a layer whose SNP table differs from that of
  `alleles_dna.h5ad`). SNPs inside an intron gap (CIGAR `N`) of a spliced read are not observed.
- `--umi-tag` is required (no default: pipelines differ; e.g. `UB` = corrected UMI, `UR` = raw UMI). A chromosome on
  which no passing read with a cell barcode carries the tag stops with an error naming it.
- Cell barcodes: the cDNA `CB` is in RNA-barcode space. With `--barcode-map` a read's barcode is translated to its
  ATAC partner when the map lists it, and is looked up as is otherwise; the whitelist may be in either space.
- UMI collapse: per cell x UMI x SNP the majority allele (ties dropped) gives one count to `alleles_cdna.h5ad`
  (the layout of `alleles_dna.h5ad`: `X` = depth, `layers/AD` = alt count, the same `var`).
- Votes: per cell x UMI x unit one haplotype vote (the majority over the UMI's phased SNP calls in the unit, ties
  dropped), unit = phase set and `--binsize` bin (default 100 kb) of the SNP: `cdna_votes.tsv.gz` (`cell`, `chrom`,
  `ps`, `bin_start`, `nA`, `nB`). The pre-release extractor filed one whole-UMI vote under the phase set of the UMI's
  first SNP (dropping the UMI when that SNP was unphased); the two rules agree on UMIs within one unit.
- Records kept: primary, not duplicate, not QC-fail, MAPQ >= `--min-mapq` (30); bases at `--min-bq` (10).
- Output: `partials_cdna/<chrom>/` per chromosome; `merge-cdna` writes `alleles_cdna.h5ad`, `cdna_votes.tsv.gz` and
  `summary_cdna.json` and refuses partials of different cells or inputs.

Fragments whose start lies in the blacklist are flagged (`flags` bit 8) and left out of the depth layers (the
"clean" fragments, `n_clean`), but their SNP observations stay in the allele counts and their `hap` / `ps` in the
fragments table; the R caller's `votes_clean` parameter drops them from the molecule votes.

`scphasedcn hybrid-phase`:

```bash
scphasedcn hybrid-phase --blocks hets.vcf.gz --population popphased_{chrom}.vcf.gz --out hybrid.vcf.gz \
    --block-tsv hybrid_blocks.tsv --chrom-tsv hybrid_chroms.tsv
```

- `--blocks`: the read-backed phased VCF (GT `|` + PS, e.g. longphase or the `select-hets` output).
- `--population`: the same sample's genotypes phased with a reference panel (e.g. Beagle 5 or SHAPEIT), one VCF or a
  pattern with `{chrom}` for one file per chromosome. Contig names may differ by the `chr` prefix; plain, gzip or bgzip,
  with or without an index.
- A site votes when it is a heterozygous biallelic SNV with the same REF / ALT in both files; population markers with
  the INFO flag `--imputed-flag` (default `IMP`) never vote. Each block takes the majority orientation and joins the
  chromosome's phase set; blocks with a tie or fewer than `--min-votes` votes keep their own PS. `--fill-unphased`
  gives hets outside the blocks the population phase. INFO `PHASE_SRC` / `POP_VOTE` record the source and the vote of
  each site; the TSV reports give per block and per chromosome the votes, blocks oriented / flipped, the
  switch-disagreement rate and the minority fraction.

## Options by command

`scphasedcn --version` prints the version; `scphasedcn <command> --help` gives the same list. A dash means no default.

`extract` (one chromosome) and `run` (every chromosome, then `merge`) share these options:

| option | default | meaning |
|---|---|---|
| `--config`, `--sample` | - | sample yaml and its sample key (layout: `inst/extdata/sample_template.yaml` of the R package); options given on the command line win |
| `--bam` | - | DNA BAM (coordinate sorted, indexed, cell barcode in `CB`) |
| `--index` | next to the BAM | `.bai` / `.csi` to use instead (e.g. one written by `index-check --reindex`) |
| `--allow-stale-index` | off | use an index that is older than the BAM (by modification time) with a warning instead of stopping: for an index known to match its BAM, e.g. files copied with new modification times |
| `--barcodes` | - | cell whitelist, one barcode per line |
| `--barcode-map` | - | TSV `atac_barcode`, `rna_barcode`: translate a whitelist in RNA-barcode space |
| `--out` | - | sample output directory (`partials/<chrom>/` is created in it) |
| `--binsize` | 100000 | bin size (bp) |
| `--assign` | `start` | fragment position counted in a bin: `start`, `midpoint`, `end5` (5' end) or `overlap` (every bin it overlaps) |
| `--snps` | - | bgzipped, indexed VCF of heterozygous SNPs (allele layer) |
| `--phased` | off | use the phase of `--snps` (phased GT and `PS`; haplotype votes) |
| `--vcf-sample` | the only sample | sample column of `--snps` (required when it has several) |
| `--no-snps` | off | no allele layer: ignore `--snps` and the yaml VCF |
| `--vote-ps` | `first` | phase sets in a fragment's haplotype vote: `first` or `majority` (see above) |
| `--peaks` | - | peak BED (FRiP per cell, `peak_bp` per bin; QC only) |
| `--min-mapq` | 30 | records with a lower MAPQ are skipped |
| `--min-bq` | 10 | SNP bases with a lower base quality are not observed |
| `--layers` | `depth,alleles,fragments` | layers to write |
| `--fasta` | - | reference FASTA; required (GC per bin) unless `--no-gc` |
| `--blacklist` | bundled ENCODE hg38 v2 | blacklist BED (mask BED files may be tab- or space-separated and use `chr1`- or `1`-style contig names) |
| `--trf` | - | tandem-repeat BED |
| `--centromeres` | bundled hg38 table | centromere table |
| `--chrom-sizes` | bundled hg38 sizes | chromosome sizes |
| `--no-gc` | off | no FASTA, no GC per bin (the R caller cannot call this output) |
| `--no-trf` | off | no tandem-repeat mask |
| `--no-masks` | off | no blacklist, tandem-repeat or centromere masks |

`extract` only:

| option | default | meaning |
|---|---|---|
| `--chrom` | - | the chromosome to extract (or `--region`) |
| `--region` | - | `chrom:start-end` (0-based half-open, records by start), written to `partials/region_<chrom>_<start>-<end>`, which `merge` does not merge (testing / inspection) |

`run` only:

| option | default | meaning |
|---|---|---|
| `--chroms` | the yaml sample's `chroms`, else chr1-22, X, Y, M in the BAM | comma list of chromosomes |
| `--jobs` | 4 | chromosomes extracted in parallel (memory: a few GB each) |
| `--tag` | from `--binsize` (`100kb`, `50kb`, `1Mb`, else `<n>bp`) | name of `bins_<tag>.h5ad` |

`merge`:

| option | default | meaning |
|---|---|---|
| `--config`, `--sample` | - | sample yaml and key (output directory, BAM and `chroms` from it) |
| `--out` | - | sample output directory |
| `--chroms` | the yaml sample's `chroms`, else as `run` | comma list of chromosomes to merge |
| `--tag` | from the partials' bin size | name of `bins_<tag>.h5ad` |
| `--allow-missing` | off | merge although some chromosomes have no finished partial (listed as `missing` in `summary.json`) |

A merge writes the outputs of the layers its partials have and removes those of an earlier merge whose layer is gone
(e.g. `alleles_dna.h5ad` after a re-extraction with `--no-snps`).

`select-hets`:

| option | default | meaning |
|---|---|---|
| `--vcf` | required | phased VCF (bgzip + tabix), e.g. Clair3 + longphase |
| `--out` | required | output `.vcf.gz` (a `.tbi` is written next to it) |
| `--loci` | - | population sites VCF (bgzip + tabix; recommended, e.g. 1000 Genomes SNVs) |
| `--sample` | the only sample | sample column of `--vcf` (required when it has several) |
| `--contigs` | chr1-22, chrX | comma list of contigs |
| `--no-loci-contigs` | `chrX` | contigs kept without the `--loci` intersect (`''` for none) |
| `--min-gq` | 10 | minimum genotype quality |
| `--min-dp` | 20 | minimum depth |
| `--dp-quantile` | 0.99 | maximum depth as a quantile of the candidates' depth (collapsed repeats) |
| `--stats` | - | per-contig counts TSV |

`hybrid-phase`:

| option | default | meaning |
|---|---|---|
| `--blocks` | required | read-backed phased VCF (phased GT + PS), e.g. longphase or the `select-hets` output |
| `--population` | required | population-phased VCF of the same sample, or a pattern with `{chrom}` |
| `--out` | required | output `.vcf.gz` (a `.tbi` is written next to it) |
| `--contigs` | all | comma list of contigs to orient (the others are written unchanged) |
| `--sample` | the only one | sample of `--blocks` |
| `--population-sample` | the `--blocks` sample, else the only one | sample of `--population` |
| `--imputed-flag` | `IMP` | INFO flag of imputed population markers, which never vote (`''` for none) |
| `--min-votes` | 1 | minimum voting sites to orient a block |
| `--fill-unphased` | off | hets outside the blocks take the population phase |
| `--block-tsv`, `--chrom-tsv` | - | per-block and per-contig report TSVs |

`alleles-cdna` (one chromosome) and `merge-cdna`:

| option | default | meaning |
|---|---|---|
| `--bam` | - | cDNA BAM (coordinate sorted, indexed; `CB` and a UMI tag) |
| `--index`, `--allow-stale-index` | | as `extract` |
| `--snps`, `--phased`, `--vcf-sample` | - | as `extract`; use the VCF of the DNA extraction |
| `--barcodes`, `--barcode-map` | - | cell whitelist; GEX -> ATAC barcode map (see above) |
| `--umi-tag` | required | UMI tag (`UB`, `UR`, ...) |
| `--cb-tag` | `CB` | cell barcode tag |
| `--chrom` | - | the chromosome |
| `--binsize` | 100000 | bin of the vote unit (phase set x bin) |
| `--min-mapq`, `--min-bq` | 30, 10 | as `extract` |
| `--out` | - | output directory (`partials_cdna/<chrom>/`; `merge-cdna --out` the same directory, `--chroms` a comma list, default every finished partial) |

`index-check`:

| option | default | meaning |
|---|---|---|
| `--bam` | required | the BAM |
| `--index` | next to the BAM | existing `.bai` / `.csi` to check |
| `--reindex` | - | write a fresh `.bai` to this path when the index is missing or stale |
| `--force` | off | with `--reindex`: rebuild even when the index is fresh |
| `--threads` | 8 | threads of the index build |

Genome: GRCh38 / hg38 with `chr` names (bundled chromosome sizes, ENCODE blacklist v2 and centromeres; see
`src/scphasedcn/resources/README.md`). Before the BAM pass, each chromosome must be a reference of the BAM and, when a
FASTA is given, of the FASTA, with the same length in the chromosome sizes, the BAM header and the FASTA; otherwise the
extraction stops and names the file that disagrees (for another assembly give its `--chrom-sizes`). Exception: a
FASTA without chrM, or with another chrM length, is a warning, and chrM's bins have no GC content (the caller uses
chrM only as a per-cell read count).
