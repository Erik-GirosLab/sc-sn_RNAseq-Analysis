# sc-sn_RNAseq-Analysis

Quantification of dopamine receptor (*Drd1*, *Drd2*) expression in *Aif1*-positive cells of the mouse striatum and motor cortex, using two publicly available whole-brain single-cell and single-nucleus RNA-seq atlases. 

**NOTE: Although the script uses the appropriate Ensembl gene ID for *Aif1*, it renames the gene to IBA1 (which is the protein encoded by *Aif1*) for its outputs. Thus, when reading the script, IBA1 is only ever refering to the underlying gene *Aif1***

## Purpose

This analysis was designed to **supplement an RNAscope experiment** in which microglia were identified using Aif1 as the sole marker. To allow a direct comparison with those results, the sequencing analysis deliberately uses the same criterion: any cell with detectable *Aif1* expression is treated as Aif1-positive, and the proportion of these cells expressing *Drd1* and/or *Drd2* is counted.

Because of this, the scripts do **not** use the atlases' transcriptomic cell type annotations to define microglia. This is intentional, so that the cell population matches the one identified by RNAscope as closely as possible.

## Datasets

| Folder | Dataset | Technology | Reference |
|---|---|---|---|
| `Yao et al - scRNA-seq/` | Allen Brain Cell Atlas, whole mouse brain (Zeng lab) | scRNA-seq (10x v3) | Yao et al. (2023), *Nature*. https://doi.org/10.1038/s41586-023-06812-z |
| `Langlieb et al - snRNA-seq/` | Macosko lab mouse brain atlas | snRNA-seq | Langlieb et al. (2023), *Nature*. https://doi.org/10.1038/s41586-023-06818-7 |

## Regions analysed

| Dataset | Region | Filter used |
|---|---|---|
| Yao et al. | Dorsal striatum | `region_of_interest_acronym == "STRd"` |
| Yao et al. | Ventral striatum | `region_of_interest_acronym == "STRv"` |
| Langlieb et al. | Caudoputamen (striatum, excluding lateral septum) | `sub_region == "CP"` |
| Langlieb et al. | Primary motor cortex | `brain_struct == "Isocortex"`, `region == "MOp"`, `sub_region` in `A`, `M` |

Note: the motor cortex output sheet is named `FrtCTX`, but the filter selects primary motor cortex (MOp) and excludes prefrontal areas.

## Genes

| Gene | Ensembl ID | Role in analysis |
|---|---|---|
| *Drd1* | ENSMUSG00000021478 | Dopamine D1 receptor |
| *Drd2* | ENSMUSG00000032259 | Dopamine D2 receptor |
| *Aif1* (Iba1) | ENSMUSG00000024397 | Marker used to select Iba1-positive cells |

## Requirements

- R with `renv`
- R packages: `anndata`, `reticulate`, `data.table`, `dplyr`, `tidyr`, `xlsx`
- Python (via `reticulate`) with `scanpy`

The first lines of each script set up an `renv` environment and install these packages. They only need to be run once; comment them out afterwards.

## Data setup

Each analysis expects its data files in the R project directory. The expression files are large and are not included in this repository.

**Yao et al.** (download from the [ABC Atlas data access page](https://alleninstitute.github.io/abc_atlas_access/intro.html) or the [ABC Atlas S3 bucket](https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/index.html)):

- `WMB-10Xv3-STR-log2.h5ad`
- `cell_metadata_with_cluster_annotation.csv`
- `region_of_interest_metadata.csv`

**Langlieb et al.** (download from [braincelldata.org](https://docs.braincelldata.org/downloads/index.html)):

- `Macosko_Mouse_Atlas_Single_Nuclei.Use_Backed.h5ad`
- `Library_Metadata.tsv`

## Usage

1. Create a new R project and place the required data files in its directory.
2. Copy the relevant script into the project.
3. Run the script. Expression files are opened in backed mode, so only the three genes of interest are loaded into memory.

## Output

Each script writes an Excel file with one sheet per region:

- `Zeng-Output-Raw.xlsx` (Yao et al.)
- `Macosko-Output-Raw.xlsx` (Langlieb et al.)

Each sheet lists the total number of *Aif1*-positive cells in the region and how many of them have non-zero *Drd1* and *Drd2* expression. Percentages are calculated relative to the *Aif1*-positive total.

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) for details.
