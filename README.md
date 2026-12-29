# A human DPH5 exon responds differently to RNA surveillance inhibition on two splice backgrounds

Robin Gounder and Samuel Schmidt

Research manuscript and analysis archive, 14 December 2026. [Versioned preprint and SHA-256 checksums](https://github.com/Kohze/dph5-rna-surveillance/releases/tag/preprint-2026-12-29). Start with article.pdf. Figure S1 and Tables S1 and S2 are in the same file. The paper is a retrospective analysis of public human RNA data. The measured outcome is a change in RNA composition. The analysis does not measure splice production or establish selective decay of either form.

## Reading the result

Forms a and b have the longer upstream exon. Forms c and d have the shorter exon and the same predicted early stop. Forms b and d contain the 104-nucleotide cassette. Compare the treatment change in d/(c+d) with the change in b/(a+b). Within each donor, average over available cell types before averaging across donors. The difference was 57.6 percentage points across seven lung donors. The stratified bootstrap interval of 51.0 to 63.7 points describes variability among these donors. The selected locus emerged from an exploratory screen.

The complementary statistic L is the base-two log odds ratio with a half count added to each cell. A positive change in L can mean that an initially negative association weakened. A positive change alone does not establish a positive final association.

## Reproducing the manuscript from the supplied data

Work in a copy. Regeneration writes tables and figures. SHA256SUMS.txt describes the supplied files before regeneration. PDF metadata, SVG identifiers and fonts may vary across machines.

Tested with Python 3.11.5, NumPy 1.26.4, pandas 2.0.3, SciPy 1.11.1 and Matplotlib 3.7.2. Run the following in the directory containing article.tex.

    python -B donors.py
    python -B composition.py
    python -B plots.py
    python -B mixture_plot.py
    python -B audit_article.py
    python -B screen_check.py
    xelatex -no-shell-escape -halt-on-error article.tex
    xelatex -no-shell-escape -halt-on-error article.tex

The composition script combines the source-level counts, verifies agreement with the locus and expanded tables, and generates the inputs for Figure 2. The donor script enumerates all 6,912 ordered bootstrap samples within the two groups, all 128 donor sign allocations and the conditional fits. The audit independently checks the donor interval, transcript counts, coding sequence digests, read counts, alignments, conditional intervals, supplementary rows and bibliography size. Keep assertions enabled. XeLaTeX uses Times New Roman with TeX Gyre Termes as a fallback. The references are self-contained.

## Locating the evidence

- Figure 1, Table 1 and Figure S1 use locus_counts.tsv, locus_forms.tsv, translation_check.tsv, DPH5_effects.tsv and donor_summary.tsv. The donor summary uses the principal four transcripts. The gene-level screen can include more than one quartet per gene.
- Figure 2 uses source_locus.tsv, annotated_paths.tsv, mixture_by_cell.tsv, mixture_by_donor.tsv, mixture_summary.tsv and mixture_sizes.tsv. The mixture calculations start from the counts of each transcript in each sample. The suffixes _0 and _1 identify the baseline and perturbed states. Unsuffixed changes are paired differences. All reported proportions are fractions in the files. Multiply by 100 for percentages or percentage points.
- The four nested selections are the exact shared quartet (matched), local paths passing the original coding checks (verified), the local chain from variable acceptor through the final junction (local) and the two diagnostic splice junctions without requiring intermediate or cassette exit junctions (two_sites). The single-junction comparison in entry_counts.tsv ignores the upstream acceptor. Counts refer to transcript assignments. The PacBio read analysis is separate.
- coverage_check.tsv uses the lower of the two early-stop counts per comparison for the threshold, then averages retained cell types within donor. The leave_one_path.tsv table recomputes the 36-model lung result after excluding each model in turn, retaining all other paths. Those descriptive checks and the decomposition were added after seeing the initial results.
- Figure 3 and Tables S1 and S2 use read_calls.tsv, read_chain_check.tsv, remap.tsv, hela_phased.tsv, phasing_plot.tsv and read_conditional.tsv. The table intervals condition on counts and omit biological variation. The two HCT116 analyses share a source experiment. The NCI-H838 libraries are technical replicates. HeLa used a different alignment procedure.
- Figure 4 and the model comparisons use the performance, coefficient, paired_tv and balanced gene tables. The predictions use measured RNA under inhibition. The model was evaluated on held-out genes, while the two-step simplification was informed by the fitted curve.
- The expanded tables test sensitivity to transcript definitions. The kinetics and rate_pairs tables provide the separate rate comparison. The reference_audit table records citation metadata. All tables are under data. Vector PDF and SVG files are the preferred originals for printing. PNGs are exported at 600 dpi.
- The figures directory includes print PDFs, editable SVGs and PNG previews. The 47 references and the plain-text correspondence line contain no embedded links.

## Model and screen verification

The offline screen_check.py script takes the recorded coding classifications, candidate membership and gene splits as inputs. It checks all four transcript identities, the common start, assignment thresholds, donor eligibility and the binary and two-step contrasts against the extracted matrices. It refits seven primary models in the 541 training genes, checks individual gene errors in both test panels, verifies the overlap of test genes and checks the published classifications of the two early-stop forms. Regenerating the original candidate universe from genome annotations is a separate upstream computation.

The screen_population.tsv.gz rows include all 7,456 lung and 311 HCT116 eligible quartets before restriction by binary contrast. The status named protected in the original code denotes four forms with zero qualifying junctions. The variable step is the signed contrast of indicators for at least two junctions. The count matrices lung_screen_counts.tsv.gz and hct_screen_counts.tsv.gz contain the union of rows needed to verify the screen and primary models. Only the columns for the original long-read design are used.

## Provenance and larger analyses

See [Source credits and terms](SOURCES.md) for study attribution, source records, transformations and the original data deposit terms.

The main regeneration commands run offline using the extracted data. The original source archives, aligner executables, large intermediates and complete sequencing libraries are excluded. The files data/sources.tsv, data/inputs.tsv, data/sample_map.tsv, data/run_prefixes.tsv and data/hela_files.tsv identify underlying material. The run prefixes are the first million records from each of ten PacBio runs, with sequence digests in blocks of 250,000. The block order may affect these samples.

With requests and pyahocorasick installed, python -B read_analysis/checks.py rechecks run labels, splice paths, stop positions and downstream junction counts from the packaged data. The reference segment in read_analysis/region.txt is UCSC hg38 chr1 [100988000,101028000), forward genomic orientation. Negative coordinates in the transcript tables encode the minus strand.

To repeat the independent DPH5 extraction, run python -B extract_locus.py PATH_TO_SOURCE from a working copy. PATH_TO_SOURCE must contain atlas.gtf.gz and atlaslong.csv.gz, with deep/nmd_isocall_4ct.gtf.gz and deep/nmd_isocall_counts_4ct.csv below it. Extract NMDRHT/NMDRHT_final_selection.sort.gtf and NMDRHT/Bambu/Bambu_NMDRHT_quant_FLreads.csv from Boehm et al. Resources.zip and gzip the original bytes as atlas.gtf.gz and atlaslong.csv.gz. The script checks the recorded SHA-256 values and accepts identical uncompressed HCT116 payloads with different gzip headers. It reconstructs the intron chains from both GTFs, compares all annotated model totals, checks all screen count rows against source matrices and regenerates source_locus.tsv. It requires Python 3.11 or newer. The existing coding eligibility labels come from the upstream analysis. The separate checks.py retranslation covers the four selected forms per dataset.

For provenance, read_analysis contains the optional Windows extraction scripts. These use NTFS sparse files, substantial disk space and network access. Use a separate working copy on a sparse-capable volume with ample free space. The scripts expect VDB 3.4.1 as vdb-dump-orig.exe and minimap2 as minimap2-wgse.exe alongside them. The original order was direct.py 37, phase.py, summary.py, full_chain.py, checks.py and remap.py. The acquisition code depends on the archived SRA layout. Verify the resulting sequence digests against the preserved manifest. The HeLa script separately expects a directory of accession subdirectories with local.sam files.

The upstream directory is a snapshot of earlier analysis code and the study plan. It retains the original analysis/human_geometry workspace layout assumptions and requires source archives and derived caches to repeat the genome-wide processing. The earlier effect.py is included for provenance. Use donors.py for the final exhaustive calculation.
