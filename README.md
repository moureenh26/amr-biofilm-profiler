# amr-biofilm-profiler

Comparative genomics of antimicrobial resistance (AMR) genes and
biofilm-associated genes in public *Escherichia coli* and *Staphylococcus
aureus* genomes from human isolates in South Asia.

## Setup

~~~bash
conda create -n amrbio -c conda-forge -c bioconda python=3.11 ncbi-datasets-cli \
  ncbi-amrfinderplus abricate mlst pandas numpy scipy matplotlib seaborn pyyaml pytest
conda activate amrbio
amrfinder -u
abricate --setupdb

# add the custom biofilm panel
mkdir -p $CONDA_PREFIX/db/biofilm
cp config/biofilm_genes.fasta $CONDA_PREFIX/db/biofilm/sequences
abricate --setupdb
~~~

## Run (from the repository root)

~~~bash
bash scripts/01_fetch_metadata.sh
python scripts/02_qc_filter.py

# download genomes
tail -n +2 results/qc_passed_metadata.tsv | cut -f1 > results/accessions.txt
datasets download genome accession --inputfile results/accessions.txt \
  --include genome --dehydrated --filename data/raw/genomes.zip
unzip -q data/raw/genomes.zip -d data/raw/genomes
datasets rehydrate --directory data/raw/genomes

# screen: AMRFinderPlus and VFDB, then the custom panel
bash scripts/03_screen_genes.sh
for d in data/raw/genomes/ncbi_dataset/data/GCA_*; do
  acc=$(basename $d)
  abricate --quiet --db biofilm --minid 80 --mincov 80 $d/*_genomic.fna \
    > results/screen/abricate/$acc.biofilm.tsv
done

# MLST with a fixed scheme per species
tail -n +2 results/qc_passed_metadata.tsv | cut -f1,10 | while IFS=$'\t' read -r acc sp; do
  case "$sp" in Ecoli) sch=ecoli_achtman_4 ;; Saureus) sch=saureus ;; esac
  mlst --quiet --scheme $sch data/raw/genomes/ncbi_dataset/data/$acc/*_genomic.fna
done > results/mlst_forced.tsv

python scripts/04_build_matrix.py
python scripts/05_analyze_and_plot.py
python scripts/06_stratified.py
pytest -q
~~~

## Methods

**Cohort.** GenBank assemblies from Bangladesh, India, Pakistan, Nepal and Sri
Lanka with host *Homo sapiens*, one genome per BioSample (fewest contigs, then
highest N50). In the December 2026 run, 256 genomes passed QC (190 *E. coli*,
66 *S. aureus*). NCBI content changes, so a rerun may give different numbers.

**Assembly QC**

| Species | Length (Mb) | Max contigs | Min N50 |
|---|---|---|---|
| *E. coli* | 4.5-5.6 | 300 | 30 kb |
| *S. aureus* | 2.6-3.1 | 150 | 30 kb |

**Gene detection.** AMRFinderPlus (--plus, organism-specific; only AMR-type hits
used). Abricate with VFDB and a custom panel, at 80% minimum identity and
coverage.

**Drug classes and MDR.** MDR means acquired or mutational resistance
determinants in 3 or more drug classes. This is a genotypic definition, not
phenotypic susceptibility. Excluded: the EFFLUX class, *blaEC*, *mepA*,
*tet(38)*, *blaI*, *blaR1*, *mecR1* and *mecI*.

**Statistics.** Tests use features with 10-90% prevalence and at least 5
isolates in the smaller group.

- Gene by drug class: Fisher's exact test; odds ratio and 95% CI with a 0.5
  correction.
- Gene carriage by number of drug classes: Mann-Whitney U, rank-biserial effect
  size.
- Benjamini-Hochberg correction within each species, analysis and test family.
- Both tests are repeated with one isolate per sequence type (ST) per country
  (untyped isolates all kept).
- Within-ST check: Cochran-Mantel-Haenszel test on the pooled pairs, requiring
  at least 10 isolates in informative STs; untyped isolates excluded.

## Limitations

- Public genomes are a convenience sample, not a surveillance sample.
- Gene presence does not show expression, resistance phenotype or biofilm
  formation.
- Country and ST composition can confound pooled associations.
