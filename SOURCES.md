# Source credits and terms

This package contains a reanalysis of public data. The following terms refer to the respective source material. They do not assign a blanket licence to the new manuscript.

## Primary human lung samples

[Long Read RNA Sequencing in Primary Lung Cell Types Reveals Principles of Nonsense-Mediated Decay, v7](https://doi.org/10.5281/zenodo.22691785)

Leshem, Yul ? Kasai, Yoshiyuki ? Eskandar, Masih ? Thakur, Sanika M. ? Santos Cabrera, Jose ? Runyan, Matthew ? Paul, Ayan ? Ziniti, John ? Boueiz, Adel ? Saferali, Aabida ? De Marzio, Margherita ? Dy, Jennifer ? Laederach, Alain ? Tata, Aleksandra ? Tata, Purushothama Rao ? Randell, Scott H. ? Castaldi, Peter J.

The deposit specifies [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). The reanalysis selected transcript and sample rows, checked coding coordinates, grouped splice paths, transformed counts into proportions and fitted models. The source investigators did not prepare these analyses.

## HCT116 cells

[Resource data for Rapid UPF1 depletion illuminates the temporal dynamics of the NMD-regulated human transcriptome](https://doi.org/10.5281/zenodo.15047819)

Boehm, Volker ? Wallmeroth, Damaris ? Wulf, Paul O. ? Popp, Oliver ? Teixeira Alves, Luiz Gustavo ? Reinecke, Lucie ? Riedel, Maximilian ? Wyler, Emanuel ? Franitza, Marek ? Becker, Kerstin ? Polkovnychenko, Karina ? Del Giudice, Simone ? Benlasfer, Nouhad ? Mertins, Philipp ? Landthaler, Markus ? Gehring, Niels H.

The deposit specifies [GNU GPL version 3 or later](Boehm_GPL-3.0.txt). The accompanying text is from [SPDX](https://github.com/spdx/license-list-data/blob/main/text/GPL-3.0-or-later.txt). Source material from this deposit retains its stated terms. The extracted data are supplied as editable tables. On 14 December 2026 the reanalysis selected count columns and transcripts, reconstructed intron chains, calculated contrasts and summarised rates. See extract_locus.py and screen_check.py for source matching and refitting.

The transcript annotations and expression clusters in data/Boehm_S3_DPH5.tsv are seven selected entries and eight fields from the NMDRHT_MainTable sheet in [Boehm et al., Molecular Cell, Supplementary Table S3](https://doi.org/10.1016/j.molcel.2025.08.015). The SHA-256 of the source workbook used here was 1ac9d7d8b6971cc70f5ea2f7fecf1a31a53852fa4963c66931f753ea16d321ef. The table annotation is prior evidence from the same study as the HCT116 counts.

## Read and reference sources

Boehm et al. [E-MTAB-14725](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14725), Burger et al. [GSE354640](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE354640) and Karousis et al. [E-MTAB-10452](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-10452) supplied the read data. This archive contains accession metadata, read indices and derived calls. See data/sample_map.tsv, data/run_prefixes.tsv and data/hela_files.tsv.

Reference coordinates and sequence use [GENCODE release 49](https://www.gencodegenes.org/human/release_49.html), MANE Select and [UCSC hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/). The regional reference is extracted from chromosome 1. See data/sources.tsv, data/inputs.tsv and the manuscript references for study and file details.
