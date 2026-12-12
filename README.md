# Deep Generative Models for Single-Cell Oncology

This repository explores single-cell transcriptomics for personalised oncology. Single-cell RNA-seq measures gene expression across tens of thousands of cells. Data is high-dimensional, sparse and affected by technical and patient effects. We implement different methods such as PCA or variational autoencoders with count likelihoods (scVI) along with some others such as MrVI to obtain a low-dimensional latent space where cells can be clustered. 

The goal of this project is to assess how effectively deep generative latent spaces capture underlying transcriptional profiles and cell-type heterogeneity across breast cancer single cells while controlling for patient-level technical variation.

# Abstract

Breast cancer is treated according to its subtype (ER+, HER2+ or TNBC), but single-cell RNA-seq data mix biological signal with patient-specific and technical variation. We assess how well low-dimensional latent spaces preserve cell-type structure while mixing cells across patients. Using the Wu et al. (2021) breast cancer atlas (100,064 cells from 26 primary tumours), we built a patient-level protocol: 5 patient-level folds stratified by subtype, 2,500 highly variable genes selected on training cells only (plus ESR1, PGR and ERBB2), and 10 latent dimensions for every model. We compared a PCA baseline with scVI (with and without patient as batch), LDVAE (standard and with positive, sparse loadings), MrVI and scANVI. Each model was scored on the test patients' cells for biological conservation (ARI, NMI, cell-type silhouette) and patient mixing (normalised k-NN patient entropy). MrVI's cell-state latent *u* gave the best NMI (0.814 ± 0.070) and cell-type silhouette (0.712 ± 0.015). PCA gave the highest ARI (0.734 ± 0.078) but the lowest NMI (0.757 ± 0.026). scVI with patient as batch mixed patients best (entropy 0.283 ± 0.045). In that scVI latent, immune and stromal cells mix across patients, while cancer epithelial cells stay patient-specific. Without seeing the subtype, the proliferation and ER/luminal dimensions of the positive, sparse LDVAE separate TNBC from ER+ tumours. Fold-to-fold variance is large (ARI std up to 0.18), so with only 26 patients the differences between models must be read with caution.

# How to reproduce the results

Follow these steps, in order, to reproduce every figure and table of the poster.

## Environment

Python 3.12 was used for every notebook except `LDVAE.ipynb`, which was run with Python 3.11. From the project root:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

`requirements.txt` needs Python 3.12 (scvi-tools 1.5.2 does not support older versions). `torch` 2.15 has wheels for Linux, Windows and Apple-silicon Macs (macOS 14+), not for Intel Macs.

`LDVAE.ipynb` was run with Python 3.11 and scvi-tools 1.4.2. To reproduce it exactly, use a separate environment:

```bash
python3.11 -m venv .venv-ldvae && source .venv-ldvae/bin/activate
pip install scvi-tools==1.4.2 scanpy seaborn pyarrow certifi ipykernel
```

A GPU is recommended for scVI, LDVAE and MrVI. `scVI.ipynb` can run in Google Colab: its first cell installs the packages, clones the repo and downloads the data. On Apple silicon, use the CPU rather than the MPS backend.

## Data

The dataset is the Wu et al. (2021) breast cancer atlas from [CELLxGENE](https://cellxgene.cziscience.com/collections/dea97145-f712-431c-a223-6b5f565f362a): 100,064 cells, 26 patients, raw counts. The `.h5ad` file (about 850 MB) is gitignored. Download it to `data/wu_2021_breast_cancer.h5ad` with:

```bash
python -c "from src.data import download_from_cellxgene; download_from_cellxgene()"
```

Run it from the project root. This step is optional: `D.load_adata()` in `src/data.py` downloads the file the first time it does not find it. It also finds the file at `../wu2021_brca.h5ad` or `./wu2021_brca.h5ad`.

## Patient-level splits

`data/splits.parquet` is already included. It assigns every patient to a fold: 5 folds, stratified by subtype, with no patient in both train and test. Every model notebook reads this file through `src/data.py`, so all models use the same folds. The split logic (seed 42) is in `src/splits.py`.

## Run the notebooks

All notebooks are in the project root. They import `src` and read and write `models/` and `results/` relative to the working directory, so run them from the project root. Run each one top to bottom. The trained models are not in the repository (`models/` is gitignored because of its size): each notebook trains a model when it does not find it in `models/`, and loads it otherwise. Every model notebook does the same steps for each of the 5 folds:
1. Select HVGs on the train cells (`src/hvg.py`). Defaults to 2500.
2. Fit the model.
3. Embed the test patients.
4. Score them with `src/metrics.py`.

| Order | Notebook | What it produces |
|---|---|---|
| 1 | `EDA.ipynb` | Data overview; cells per patient and cell-type composition (poster Figure 1) |
| 2 | `PCA.ipynb` | Choice of the number of HVGs (poster Figure 2) and of 10 latent dimensions; PCA 5-fold metrics |
| 3 | `scVI.ipynb` | PCA, scVI without batch and scVI with batch = patient over the 5 folds; patient mixing per cell type (poster Figure 3, saved as `results/scvi_fold0_entropy_per_celltype.png`); posterior predictive check |
| 4 | `LDVAE.ipynb` | LDVAE and LDVAE with positive, sparse loadings over the 5 folds; gene programs; subtype axes (poster Figure 5, saved directly to `poster/figures/ldvae_latent_subtype.png`) |
| 5 | `MrVI.ipynb` | MrVI over the 5 folds (latent *u* on test patients), *u* vs *z* comparison on training patients, UMAPs of both latents (poster Figure 4) |
| 6 | `SCANVI.ipynb` | scANVI (no batch) over the 5 folds, trained with the cell-type labels; test cells embedded without labels |

Figures 1, 2 and 4 are shown in their notebooks and were exported by hand to `poster/figures/` (`celltype-EDA.png`, `hvg_choice.png`, `mrvi_umap.png`). The other PNGs in `poster/figures/` are extra figures not used in the poster.

Expected runtime: PCA takes minutes on a CPU. Each deep model trains 5 times, once per fold.

## Poster table: where each row comes from

Each row is the mean ± std over the 5 folds, computed on the test patients' cells with `src/metrics.py` (same function, same cells and k = 50 neighbours for every model):

| Row | Source |
|---|---|
| PCA, scVI (no batch), scVI (batch = patient) | 5-fold summary table printed in `scVI.ipynb` (also `results/scvi_5fold_summary.csv`) |
| LDVAE, LDVAE (positive, sparse) | 5-fold summary table printed in `LDVAE.ipynb` (also `results/ldvae_5fold_summary.csv`) |
| MrVI (*u*) | Printed output of the cross-validation cell in `MrVI.ipynb` ("u on TEST patients") |
| scANVI | Printed output of the 5-fold evaluation cell in `SCANVI.ipynb` |

Metrics: ARI and NMI between k-means clusters of the latent space (k = number of cell types in the test cells) and the cell types; ASW = cell-type silhouette rescaled to [0, 1]; patient entropy = entropy of patients among the 50 nearest neighbours, normalised by the number of test patients (1 = fully mixed).

## Build the poster

Building the poster needs a TeX installation with LuaLaTeX and `latexmk`, plus the Raleway and Lato fonts.

```bash
cd poster
make
```

The output is `poster/poster.pdf`. The figures it uses are in `poster/figures/`; copy any regenerated figure there before rebuilding.

# Project structure

```
.
├── data/
│   ├── splits.parquet               # patient → fold assignment (5 folds, stratified by subtype)
│   └── wu_2021_breast_cancer.h5ad   # dataset (downloaded, gitignored)
├── src/
│   ├── data.py                      # data download and loading
│   ├── splits.py                    # patient-level fold generation
│   ├── hvg.py                       # train-only highly variable gene selection
│   └── metrics.py                   # evaluation metrics
├── poster/                          # LaTeX source, figures and compiled poster.pdf
├── models/                          # trained models, created by the notebooks (gitignored)
├── results/                         # metric tables and figures, created by the notebooks
├── EDA.ipynb                        # exploratory data analysis
├── PCA.ipynb                        # baseline, HVG and latent-size selection
├── scVI.ipynb                       # scVI with and without patient as batch
├── LDVAE.ipynb                      # linear-decoder VAE and gene-program interpretation
├── MrVI.ipynb                       # MrVI, u vs z latents
├── SCANVI.ipynb                     # semi-supervised scANVI
├── requirements.txt
└── README.md
```
