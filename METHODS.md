# CisTrace methods and interpretation

## Biological question

The screen asks which observed DNA segments or called variants lie outside known gene bodies and promoter windows and have sequence or annotation evidence consistent with a possible regulatory role. This is a deliberately restricted search. Functional elements can also occur inside genes. Enhancer-like, silencer and CTCF-associated labels come from supplied annotations. A sequence motif alone does not determine these classes. A CTCF site alone does not prove insulation.

## Coordinates and exclusions

All intersections use zero-based half-open intervals internally. A reference position p in a VCF starts at p−1, and a GTF interval [a,b] becomes [a−1,b). An SNV occupies one reference base. For an indel or multi-base allele the footprint covers the full REF span, including the padding base. When ALT is longer than REF the footprint also includes the next reference base to account for the insertion boundary. This is a conservative screening convention, not breakpoint reconstruction. Structural and symbolic alleles, spanning deletion markers, reference-only calls and ambiguous alleles are excluded.

Every supplied full gene and transcript span contributes to the gene-body mask. The TSS is the first base on the plus strand and the last base on the minus strand. In strand-oriented coordinates, the default promoter window covers the TSS and the interval from 2,000 bases upstream to 500 bases downstream, inclusive. These distances are editable screening choices. Recognized PLS intervals provide additional promoter masks. No other regulatory class is automatically discarded. For SNV scanning, neighboring masks also truncate the flanking sequence so that a scored motif cannot cross the exclusion boundary.

In the optional full-region FASTA mode, the engine subtracts the union of genes, promoter intervals and PLS from each mapped input. It scans each contiguous unmasked block separately. It never joins across gaps. Entirely masked parents appear in the exclusions log. For partially masked inputs, the run log reports the base counts and the results identify all retained coordinates. Multiple retained stretches may refer to the same parent. Pattern counts describe stretches, whose lengths can vary markedly. This option is useful for discovery across a long interval. Use separate fixed-size windows and comparable controls for enrichment.

A strict run requires a matching contig with gene or transcript data. This does not prove completeness. A partial gene track can miss genes, alternative promoters or unannotated transcripts. A query FASTA with a generic name requires the exploratory setting. Coordinate-free sequences receive relative offsets. The software cannot infer intergenic status by sequence alone.

Multi-allelic VCF records are split by ALT index. When GT is present a called ALT copy must appear in at least one sample. Carrier counts are sample counts, independent of allele dosage. FILTER accepts PASS and, by default, a dot. The first qualifying instance of a duplicate key survives. The screen does not left-normalize, merge adjacent variants, apply genotype quality thresholds or model phased haplotypes. Normalize and quality filter calls before screening. If no GT is present, listed alleles are screened at the site level. With a supplied reference, REF mismatches are rejected. Missing reference coverage keeps interval-only evidence. Alternative sequence is reconstructed one SNV at a time.

## Motif scores

The built-in panel contains 32 selected human JASPAR CORE profiles. It is a starting panel, not a complete collection or a tissue-specific model. Additional JASPAR count matrices can replace the panel. For base b and position i, let C(b,i) be the position count. The weight in bits is

    w(b,i) = log2(4 × [C(b,i) + 0.5] / [sum_b C(b,i) + 2])

A site score S sums the weights over the window. Both genomic orientations are scanned. Ambiguous bases break usable windows. The reported fraction is (S − Smin) / (Smax − Smin), where Smin and Smax sum the per-column minima and maxima. This relative score is not a binding probability, P value or calibrated effect estimate. A short or degenerate motif may produce frequent matches at the same cutoff as a highly specific motif.

Each single-nucleotide substitution is compared on the same overlapping window and strand. Δ is S(ALT) − S(REF). At least one allele must meet the relative cutoff, initially 85%, and |Δ| must meet the bit cutoff, initially 2. A gain or loss crosses the relative threshold. Stronger or weaker means both pass. The classifications say nothing about activation or repression. Thresholds are editable, unvalidated defaults. Reference-only sequence scans apply the relative cutoff alone. The screen ranks SNV sites by absolute change, and sequence sites by relative score. Similar profiles and palindromes can produce multiple sites in one region.

A query can overlap a BED feature without a passing motif at that position. The record summary distinguishes co-occurring evidence at an overlapping site from evidence at separate positions. The sites table contains each hit and any overlapping element IDs. The nearest supplied transcription start is an unsigned genomic distance. The field is not a target assignment. Supplied links or methods are preserved separately.

## Pattern statistics

Each retained sequence contributes at most once to a given profile or canonical word. A k-mer and its reverse complement are represented by the lexicographically smaller form. For VCF, only words spanning the SNV and present on exactly one allele are counted. Motif changes count once per profile, direction and retained allele. Recurrence is not a carrier burden or a case–control association.

For FASTA or BED with reference DNA, a preselected independent background FASTA enables a one-sided Fisher exact test for higher presence in query windows. A profile's denominator includes records containing at least one uninterrupted A/C/G/T stretch of that profile's length. A k-mer denominator includes records with at least one callable word of length k. Fold enrichment is the ratio of presence fractions. It is undefined if the control fraction is zero. Results list patterns observed in the query and use the full family size for Benjamini–Hochberg adjustment. Unobserved patterns contribute no discoveries. Separate families are the complete matrix panel and the (4^k + I[k even] × 4^(k/2)) / 2 canonical words for this k. Repeated exploration of different k values, thresholds, panels or subsets is not corrected across runs.

Fisher tests assume independent units. Overlap, relatives, duplicate samples, composition bias and repeated measures can invalidate nominal inference. Windows of different lengths have unequal opportunities for a match. QC summaries help assess these concerns but do not solve them. Use independent regions and validate promising patterns in another dataset. Evidence from a relevant cell type, expression association or chromatin contacts may help prioritize follow-up. The screen establishes neither expression effects nor pathogenicity. No clinical classification or patient recommendation is produced.

## Public example design and limitations

The bundled mask uses 108,547 distinct combinations of location, label and strand from NCBI gene and RNA features on the 24 nuclear chromosomes of GRCh38.p14. It includes pseudogenes and noncoding transcripts. The 2,348,854 elements come from the ENCODE SCREEN v4 human registry. The app shortens CA-CTCF to CTCF. The PLS class adds to the promoter mask. The cCRE registry integrates many cellular contexts, so an overlap alone cannot establish activity in pituitary or other specific tissue. Predicted silencer or insulator function requires separate evidence.

The four intervals were selected to illustrate endocrine research questions. All GIAB VCF sites with POS in the stated ranges were extracted, with each REF directly checked against that interval's RefSeq bases. Only the first seven site columns were kept, with a missing INFO field. The archived autosomal release gives a fixed reference for testing the screen. The GIAB benchmark pertains to variant calls. It provides no regulatory truth labels.

Each complete 101-base dELS-centered window was taken directly from the matching RefSeq chromosome. The controls are drawn without replacement from a non-overlapping 101-base grid on each interval. Grid windows overlapping any cCRE, query window, gene body or default promoter or containing N were removed. For each retained query in order, the unused control minimizing absolute GC count difference was chosen with distance as a tie-breaker. The controls are neither confirmed negatives nor fully matched for repeat content, mappability or chromatin state. Genomic clustering and control selection can violate independent sampling assumptions. Treat enrichment as descriptive. The example analysis does not adjust across the four regions. Each region has its own hypothesis families.

## Data provenance

- [Genome in a Bottle, NIST](https://www.nist.gov/programs-projects/genome-bottle). [Public NCBI archive, HG002 GRCh38 v4.2.1](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/).
- [NCBI Homo sapiens Annotation Release 110](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Homo_sapiens/110/). RefSeq GRCh38.p14, GCF_000001405.40. Regional DNA comes from [NC_000011.10](https://www.ncbi.nlm.nih.gov/nuccore/NC_000011.10), [NC_000017.11](https://www.ncbi.nlm.nih.gov/nuccore/NC_000017.11) and [NC_000018.10](https://www.ncbi.nlm.nih.gov/nuccore/NC_000018.10). The source manifests include links and SHA-256 checksums.

- Moore et al. An expanded registry of candidate cis-regulatory elements. Nature (2026). [DOI 10.1038/s41586-025-09909-9](https://doi.org/10.1038/s41586-025-09909-9). [ENCODE SCREEN downloads](https://screen.wenglab.org/downloads).
- Ovek Baydar et al. JASPAR 2026. Nucleic Acids Research (2026). [DOI 10.1093/nar/gkaf1209](https://doi.org/10.1093/nar/gkaf1209). The supplied frequency counts were transcribed programmatically from the versioned JASPAR pages below and reformatted into a single file. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Weights are recalculated at run time.
- Coetzee et al. motifbreakR. Bioinformatics (2015). [DOI 10.1093/bioinformatics/btv470](https://doi.org/10.1093/bioinformatics/btv470). A related approach to assessing allele-dependent motif scores. CisTrace is an independent implementation and does not reproduce that package's scoring options.
- [GENCODE GTF specification](https://www.gencodegenes.org/pages/data_format.html), [VCF specification](https://samtools.github.io/hts-specs/), [FASTA indexing](https://www.htslib.org/doc/samtools-faidx.html).

## Pinned profiles

| Factor | JASPAR ID | Width (bp) |
| --- | --- | ---: |
| CREB1 | [MA0018.3](https://jaspar.elixir.no/matrix/MA0018.3/) | 12 |
| CTCF | [MA0139.1](https://jaspar.elixir.no/matrix/MA0139.1/) | 19 |
| ELK4 | [MA0076.2](https://jaspar.elixir.no/matrix/MA0076.2/) | 11 |
| ESR1 | [MA0112.3](https://jaspar.elixir.no/matrix/MA0112.3/) | 17 |
| ESR2 | [MA0258.1](https://jaspar.elixir.no/matrix/MA0258.1/) | 18 |
| ETS1 | [MA0098.3](https://jaspar.elixir.no/matrix/MA0098.3/) | 10 |
| FOS::JUN | [MA0099.4](https://jaspar.elixir.no/matrix/MA0099.4/) | 9 |
| FOXA1 | [MA0148.4](https://jaspar.elixir.no/matrix/MA0148.4/) | 12 |
| FOXA2 | [MA0047.3](https://jaspar.elixir.no/matrix/MA0047.3/) | 11 |
| FOXP1 | [MA0481.3](https://jaspar.elixir.no/matrix/MA0481.3/) | 11 |
| GABPA | [MA0062.3](https://jaspar.elixir.no/matrix/MA0062.3/) | 14 |
| GATA1::TAL1 | [MA0140.2](https://jaspar.elixir.no/matrix/MA0140.2/) | 18 |
| GATA2 | [MA0036.2](https://jaspar.elixir.no/matrix/MA0036.2/) | 14 |
| GATA6 | [MA1104.2](https://jaspar.elixir.no/matrix/MA1104.2/) | 13 |
| HNF1A | [MA0046.3](https://jaspar.elixir.no/matrix/MA0046.3/) | 13 |
| HNF4A | [MA0114.4](https://jaspar.elixir.no/matrix/MA0114.4/) | 13 |
| KLF1 | [MA0493.2](https://jaspar.elixir.no/matrix/MA0493.2/) | 9 |
| MAX | [MA0058.3](https://jaspar.elixir.no/matrix/MA0058.3/) | 10 |
| MYC | [MA0147.3](https://jaspar.elixir.no/matrix/MA0147.3/) | 12 |
| MYCN | [MA0104.4](https://jaspar.elixir.no/matrix/MA0104.4/) | 12 |
| NR3C1 | [MA0113.3](https://jaspar.elixir.no/matrix/MA0113.3/) | 17 |
| NR5A1 | [MA1540.1](https://jaspar.elixir.no/matrix/MA1540.1/) | 11 |
| PDX1 | [MA0132.2](https://jaspar.elixir.no/matrix/MA0132.2/) | 8 |
| POU1F1 | [MA0784.1](https://jaspar.elixir.no/matrix/MA0784.1/) | 14 |
| PROX1 | [MA0794.1](https://jaspar.elixir.no/matrix/MA0794.1/) | 12 |
| REST | [MA0138.2](https://jaspar.elixir.no/matrix/MA0138.2/) | 21 |
| SOX2 | [MA0143.4](https://jaspar.elixir.no/matrix/MA0143.4/) | 11 |
| SP1 | [MA0079.3](https://jaspar.elixir.no/matrix/MA0079.3/) | 11 |
| SP2 | [MA0516.1](https://jaspar.elixir.no/matrix/MA0516.1/) | 15 |
| SPI1 | [MA0080.5](https://jaspar.elixir.no/matrix/MA0080.5/) | 20 |
| STAT1 | [MA0137.4](https://jaspar.elixir.no/matrix/MA0137.4/) | 9 |
| TP53 | [MA0106.3](https://jaspar.elixir.no/matrix/MA0106.3/) | 18 |
