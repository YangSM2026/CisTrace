# CisTrace 1.1.0

CisTrace screens human DNA for candidate intergenic cis-regulatory elements. It runs locally in a modern web browser.

## Start the app

1. [Download the repository ZIP](https://github.com/YangSM2026/CisTrace/archive/refs/heads/main.zip) and extract the entire folder.
2. Open [dist/index.html](dist/index.html) from the extracted folder in Chrome or Firefox. Keep all four GRCh38 JavaScript files beside it. The app works offline without a server or installation.
3. Choose a region or use **New screen** to analyze your own VCF or FASTA. Keep patient files and private results out of the repository.

For a single portable HTML file, run `python3 build.py` from the extracted project folder. This uses the four local data files to reconstruct `reference/GRCh38.json` and create `dist/CisTrace_1.1.0.html`. The portable file is byte-identical to the standalone 1.1.0 release. Its SHA-256 digest is `b6a009e1d19c92ad688442d77c3983c9fef6b46eb1bef7663ec84b65022f2c44`.

The first screen uses public Genome in a Bottle (GIAB) HG002 variant calls from NCBI. Select the **MC4R**, **MEN1**, **AIP** or **GH1** region. **Switch to FASTA** loads NCBI RefSeq DNA from the same region. **Scan full region** then screens the continuous RefSeq interval without preselecting enhancers. Select **Patterns** for recurring motifs and short DNA words, **Run log** for exclusions and provenance, or **Guide → Regional files** to save inputs. **New screen** starts a local analysis. The browser does not upload files. Clear the session by reloading or using **Clear session**. Keep your own inputs and exports secure.

The default GRCh38 tracks include NCBI Homo sapiens Annotation Release 110 and the ENCODE SCREEN v4 registry on chromosomes 1–22, X and Y. The offline app contains these tracks, 32 versioned human JASPAR profiles and the four regional examples. It includes reference DNA only for the examples. For your own data, explicitly provide matching DNA for allele scoring, even if your variants fall in an example region. See [METHODS.md](METHODS.md) for the exact rules and limitations.

## Inputs and results

| Question | Query | Other inputs | Main result |
| --- | --- | --- | --- |
| Does a called variant change a motif? | VCF, VCF.gz or tab-separated CHROM, POS, REF, ALT | The default GRCh38 annotations support interval screening. Include matching reference FASTA to score SNVs. | REF and ALT scores at the same window and strand, direction, carrier count and overlaps |
| Do regions share sequence patterns? | Multi-FASTA | Mapped coordinates and gene models for location filtering. Add independent matched background DNA for enrichment. | Profile hits, recurring 4–8-mers, counts, one-sided Fisher P and BH-adjusted P |
| Do known intervals carry a regulatory signal? | BED3 or BED4 | Full gene models and either regulatory BED or reference FASTA | Element intersections and optional sequence analysis |

Use **Require annotation** to exclude full annotated gene bodies, including exons and introns, and configurable promoters. If you have DNA alone, choose **Allow unverified locations**. Records without a usable annotation remain unverified. Provide a full transcript set so that alternative starts and noncoding genes are covered.

## Reproduce the NCBI screens

Choose **New screen**, keep human GRCh38, the bundled annotations, **Require annotation** and the default thresholds. Choose one folder under `examples`. Each folder holds a real regional reference and these inputs.

- **VCF** uses `calls.vcf` with `reference.fa` under Reference DNA. The public calls are sites-only subsets of HG002 GRCh38 v4.2.1. INFO and sample columns were removed. Genotypes and carrier counts are unavailable in the examples.
- **FASTA** uses `sequences.fa` with `background.fa` for enrichment. The queries are 101-base windows of RefSeq DNA centered on distal enhancer-like signatures (dELS). The controls are separate RefSeq windows of the same length from the same region, selected outside the gene, promoter and element tracks with a preference for similar GC content.
- **Full regional FASTA** uses `reference.fa` as the FASTA **query**. Check **Keep intergenic stretches within long FASTA records** and leave the background empty. Short motif windows are never joined across an excluded base. The genomic coordinates in each result identify one remaining stretch. The input ID and source number identify the parent sequence.
- **BED** uses `regions.bed` with `reference.fa` and `background.fa`. Its sequence results reproduce the FASTA windows.

| Region | VCF sites | Alternate alleles | Outside masks | SNVs scored | Element overlap | Motif change | Both | FASTA input | FASTA retained | Controls |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| MC4R | 142 | 143 | 137 | 111 | 10 | 43 | 3 | 61 | 58 | 58 |
| MEN1 | 348 | 352 | 38 | 28 | 22 | 15 | 11 | 353 | 38 | 38 |
| AIP | 220 | 221 | 119 | 97 | 35 | 47 | 17 | 268 | 88 | 88 |
| GH1 | 557 | 559 | 221 | 186 | 64 | 74 | 24 | 257 | 98 | 98 |
| **Total** | **1,267** | **1,275** | **515** | **422** | **131** | **179** | **55** | **939** | **282** | **282** |

Each alternate allele is counted once. **Both** identifies an allele that falls inside a candidate element and has a passing motif change at that position. The default cutoffs are a relative score of at least 85% in either allele and an absolute change of at least 2 bits. The remaining 93 retained alleles were indels or multi-base changes, assessed for interval evidence alone. The regional labels describe location. They do not establish target genes.

The example FASTA queries were selected using dELS coordinates. Their overlap with those same annotations is expected and cannot validate predictions. The queries are human reference DNA, separate from the HG002 calls. No expression or case–control phenotype data are included. A single benchmark genome and these reference windows test software behavior. They cannot measure functional sensitivity, specificity, disease risk or regulatory effects.

The separate full-region scan uses all four NCBI intervals without selecting dELS. Of 1,250,000 bases, 553,208 remain in 37 continuous stretches. The 35,364 reported motif matches can overlap or refer to related profiles. Their large number illustrates why the app reports supporting evidence for review. Treat the counts as descriptive. The table under `results/screen_summary.tsv` distinguishes these scans from the 101-base queries above.

Find the 55 selected variants in `results/CisTrace_NCBI_candidates.tsv`, the counts in `results/screen_summary.tsv` and complete exports under `results/<region>/VCF`, `results/<region>/FASTA` and `results/<region>/Regional_FASTA`. Each PowerPoint shows one example selection from its screen. Check `sites.tsv` for all motifs and `records.tsv` for all retained records. The SHA-256 digests and links for the source data are in `examples/sources.json` and `reference/sources.json`.

## Preparing your own inputs

1. Use the same assembly for the variant caller, gene models, interval files and DNA. For GRCh38 the bundled tracks are enabled by default. Supplying an external file replaces the corresponding track. For other assemblies, supply compatible files. [GENCODE](https://www.gencodegenes.org/human/) and [ENCODE SCREEN](https://screen.wenglab.org/downloads) provide additional human annotations. Use tissue-matched data when available. Review the release and use terms of each source.
2. Use a GTF containing gene or transcript rows, or a tab-separated BED6 of full gene or transcript spans with strand. Exon-only BED is incorrect. By default, the screen discards mapped windows that intersect a mask. For long genomic FASTA inputs, select **Keep intergenic stretches** under **Require annotation** to preserve the unmasked portions.
3. Add a SCREEN cCRE BED, UCSC ENCODE4 text BED or custom tab-separated track. In a custom track, use columns chrom, start, end, ID, class, tissue, linked_gene, method. The last three are optional. Use tokens dELS, pELS, Silencer, CTCF, Insulator or PLS. PLS is excluded. Use BED, not binary bigBed. Confirm the classes parsed as expected in the results.
4. For a whole chromosome or genome, choose an uncompressed reference FASTA and its matching samtools faidx index. For targeted reference tiles, use forward genomic DNA with unique headers such as **>chr11:100001-100061** and no index. The named span must contain exactly 61 bases in that example. For SNVs include at least 20 flanking bases on each side for the bundled panel, or 63 for a panel with 64-base motifs. A reference with a bare chromosome identifier starts at position 1. Plain FASTA query names are always treated as unmapped.
5. For enrichment, supply independent background windows that have already undergone equivalent selection and masking. Match length, base composition, mappability, repeat content and the assay's capture design. Control FASTA records are never remasked. Both sets should be free of overlapping or duplicate sampling units. No matched-pair model is fitted.
6. Open **Run log** before interpreting results. Check exclusion counts, REF discrepancies, missing contigs and incomplete flanks. Use **Patterns** to link each signal back to its records. The locus view covers all retained records in its window, including those outside a table filter.

VCF and GTF coordinates are 1-based inclusive. FASTA coordinate headers are 1-based inclusive. BED uses a 0-based start and exclusive end. Reference tiles use forward genomic sequence even for a locus on the minus strand. The app recognizes versioned GRCh38 nuclear RefSeq chromosome accessions, common chr prefixes and mitochondrial MT/M aliases. It performs no coordinate conversion between genome builds. Assembled contigs, unaligned reads and CDS-only FASTA cannot establish that an observed sequence is intergenic.

## Retrieve another real NCBI interval

The optional online Python helper requests the public chromosome accession and coordinates from NCBI. Use it only for intervals you are comfortable sending to NCBI. It never reads your samples. The app itself works offline. For example, this downloads the AIP region and generates a regional sites-only VCF from the archived public HG002 autosomal release.

```bash
python3 -B tools/ncbi_region.py --region chr11:67350001-67650000 --hg002 --out AIP_public
```

Omit `--hg002` for RefSeq DNA alone. The HG002 option reads the full compressed public VCF, about 156 MB. To reuse an existing copy replace that option with `--local-giab HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`. Choose a new output directory and an interval of at most 2 Mb. Include flanks in the requested range. Very long FASTA records can exceed the screen's site limit or intersect a mask. Use chromosome tiles as **Reference DNA** for variants or as FASTA queries with **Keep intergenic stretches** enabled. The default strict filter discards a query in full if any part intersects a gene body or promoter.

## Regional preparation for large files

The offline helper uses Python 3.10 or later and the standard library. From the unzipped project, run the following command with local paths and an appropriate interval. It creates a new folder. It refuses to overwrite an existing folder.

```bash
python3 tools/prepare_region.py --region chr11:64000000-65000000 \
    --vcf calls.vcf.gz --genes genes.gtf.gz \
    --elements cCREs.bed --reference genome.fa.gz --out chr11_region
```

Each input flag is optional. The example interval is arbitrary. The helper streams common gzip, BGZF and uncompressed text. It filters VCF records by POS within one range, preserves GT when present, replaces sample headers with serial labels, and drops IDs, INFO and extra FORMAT fields. VCF files with samples must provide GT. A genotype-bearing subset is still sensitive. Do not distribute it. It also retains chromosome-wide gene and transcript spans for nearest-TSS review, nearby BED rows within 500 kb and a local reference tile with 64-base flanks. Reference extraction expects a chromosome-level FASTA. Keep the full original reference when assessing long alleles. Verify the build yourself after conversion. Inputs are not lifted over.

The browser accepts at most 100,000 distinct records after initial variant parsing, 8 Mb of query or background sequence per set, a separate 80 Mb unindexed reference, 1,500 JASPAR profiles and 250,000 reported query sites. A further workload limit of 280 million profile-position units applies per set. A single control sequence cannot exceed 250,000 hits. Split large datasets upstream. Never pool batch-level P values or interpret separate subsets as independent replications. This release is designed for regional review. A whole-genome VCF generally needs preprocessing. No variant calling, phasing, read mapping or raw FASTQ/BAM/CRAM analysis is included.

## Outputs

- **Full results** contains records.tsv, sites.tsv, motifs.tsv, elements.tsv, words.tsv, exclusions.tsv and run.json. It always covers the whole run. The manifest omits original paths and sample names. Archive your original inputs, assembly, annotation release, custom matrices and run parameters locally for exact reproduction.
- **Filtered records** and **Filtered motif sites** reflect the current search, sorting and filters. **Mapped intervals** exports BED mask footprints. Neither nearest-TSS distance nor a supplied link is a causal gene assignment.
- **Editable locus** exports a PowerPoint slide of the selected locus and selected site. Its labels and marks are native objects. Dense plots are limited to 350 features per track and 500 markers on the slide. The full tables remain authoritative. Sequence text is in forward genomic orientation.
- Text fields beginning with a spreadsheet formula prefix are escaped with a leading apostrophe. Derived files can contain coordinates, sequence fragments, locus IDs, annotations and carrier counts. Treat them as sensitive.

## Build and verify

Run from the project root. Run the build first so the local tests can read the reconstructed reference file. After building, use `sha256sum -c SHA256SUMS.txt` on Linux or `shasum -a 256 -c SHA256SUMS.txt` on macOS to verify the release. Node 22 or newer is recommended for tests. Python 3 standard library builds the single-file app. Only the optional export inspection uses python-pptx. The statistical cross-check additionally uses SciPy. No dependency installation is required to use the HTML app.

```bash
python3 build.py
node --test tests/*.test.js
python3 -B tests/test_prep.py
for region in MC4R MEN1 AIP GH1
do
    node tests/exports.js "test-output/$region" "$region"
    python3 tests/verify_exports.py "test-output/$region" "$region"
    python3 tests/check_stats.py "test-output/$region" "$region"
done
python3 tools/collect_results.py test-output reproduced-results
```

The last step requires a fresh destination. The statistical checks compare one-sided Fisher and full-family BH results to SciPy. The PowerPoint check parses native shapes, slide boundaries, and internal relationships. Only the isolated parser and edge-case tests use constructed fixtures under `tests`. The built-in screens, example files, integration results, candidate tables and figures all use public human data.

The pinned JASPAR data are in `src/human.jaspar`. The blank slide template is embedded in `src/blank.json`. The script `tools/blank.py` regenerates it using python-pptx and lxml. The included compact annotations and examples are sufficient for an offline build. To rebuild them from the original public files in a fresh copy of the source tree, follow the URLs and check the hashes in the two source manifests. Supply the four original RefSeq files in a directory named `raw` as `MC4R.fa`, `MEN1.fa`, `AIP.fa` and `GH1.fa`. Run these commands before building the HTML.

```bash
python3 -B tools/compile_tracks.py raw/RefSeq.gff.gz raw/GRCh38-cCREs.bed
python3 -B tools/regions.py raw raw/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
python3 build.py
```
