# Reproduce the 1000 Genomes analyses

Run commands from the repository root. Use R 4.5 or later.

## 1. Packages and tools

Install BEDMatrix from the R console to run either analysis.

```r
install.packages("BEDMatrix")
```

To run either notebook, install [JupyterLab](https://jupyter.org/install). With the `jupyter` command available in your terminal, start R from that terminal and run the following to register the R kernel and install the plotting package.

```r
install.packages(c("IRkernel", "ggplot2"))
IRkernel::installspec()
```

Launch JupyterLab with `jupyter lab` from the repository root and select the **R** kernel. The notebooks use paths relative to the repository root. If `getwd()` shows that your kernel started in the repository's `R/` folder, run `setwd("..")` before running the notebook cells.

Install `ensembldb` and `locuszoomr` to render the Part 1 notebook's regional plot. The main analysis reads the downloaded GTF using base R.

```r
install.packages("BiocManager")
BiocManager::install(c("locuszoomr", "ensembldb"), update = FALSE)
```

Part 2 uses PLINK 2 for LD clumping against the 1000 Genomes reference panel.
Download [PLINK 2](https://www.cog-genomics.org/plink/2.0/) and place `plink2` (`plink2.exe` for Windows) in a `bin/` folder at the repository root.

## 2. Get the input data

Inputs data for the analyses should be placed in `data/raw/`.

| File | Source |
| --- | --- |
|  `LDREF.tar.bz2` | [FUSION download](https://data.broadinstitute.org/alkesgroup/FUSION/LDREF.tar.bz2) |
| `GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz` | [Geuvadis on Zenodo](https://zenodo.org/records/15596289#files) |
| `ensembl_GRCh37_2013_09.genes.gtf.gz` | [Ensembl GRCh37.p13 September 2013 gene annotation](https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/001/405/14/ensembl/2013_09/geneset/genes.gtf.gz) |
| `Height.gwas.txt.gz` | [Height GWAS download](https://drive.google.com/file/d/1RWjk49QNZj9zvJHc9X_wyZ51fdy6xQjv/view) |

Leave the `.gz` files compressed. Extract `LDREF.tar.bz2` and place the extracted `LDREF` folder in `data/processed/`.

Check that `data/processed/LDREF/` contains the `.bed`, `.bim`, and `.fam` files for each of `1000G.EUR.1` through `1000G.EUR.22`.

## 3. Run Part 1

Download `genes.gtf.gz` from the linked Ensembl directory and save it as `data/raw/ensembl_GRCh37_2013_09.genes.gtf.gz`. Keep it compressed. The file header identifies GRCh37.p13 (GCA_000001405.14) and the September 2013 gene build.

Both the script and the notebook extract autosomal gene records into `data/processed/gene_annot_ensembl_grch37_2013_09.tsv.gz` automatically if it is missing. Protein-coding genes are then matched to the expression data. Gene coordinates remain 1-based and inclusive, and cis windows extend 500 kb on either side of each gene.

The notebook builds `data/processed/ensembl_grch37_2013_09.sqlite` from the same GTF on its first regional plot. This step uses `ensembldb` and can take several minutes. The database is reused on later runs. Use a new results directory when rerunning the analysis with this annotation.

Run the analysis across all 22 autosomes.

```powershell
# Run in PowerShell from the repository root.
Rscript --vanilla -e "source('R/part1.R'); run_part1('data/derived/part1_grch37_2013_09')"
```

Check that `COMPLETE.txt`, `chromosome_summary.tsv`, and `top_hit_per_gene.tsv` appear in `data/derived/part1_grch37_2013_09`. The per-chromosome association results are saved as `chr*_cis_eqtl.tsv.gz`.

### Reproduce the Part 1 notebook figures

Run `R/part1_runner_notebook.ipynb` with the notebook's working directory set to the repository root.

## 4. Run Part 2

Part 2 scores a single 1000 Genomes sample from the European reference panel you downloaded in step 2. The notebook uses `HG00096` by default. To score another individual, set `sample_id` in the notebook's final cell to an individual ID (the second column of the `.fam` files) present on all 22 chromosomes.

The selected sample is held out of LD clumping and the comparison distribution. Its score and the reference scores use the same clumped variants and height GWAS weights.

### Reproduce the Part 2 notebook figure

Run `R/part2_runner_notebook.ipynb` with the notebook's working directory set to the repository root.

## AI use

OpenAI's Codex was used to help draft and debug R code, prepare figures, and verify results. I directed the analysis and reviewed the changes. See [AI_USE.md](AI_USE.md) for details.
