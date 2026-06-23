# AnnData to Seurat Object Conversion (via Matrix Market)

A minimal workflow for **converting an AnnData (`.h5ad`) object into a Seurat object** in R, when tools like SeuratDisk, sceasy, and zellkonverter fail on a real (integrated, normalized) AnnData object.

Most conversion tools expect a simple, clean `.h5ad` file. If your object has been through a real pipeline — integration, normalization, custom embeddings — those tools tend to fail silently or throw cryptic errors. This workflow sidesteps that by exporting each piece of the AnnData object to **Matrix Market (`.mtx`) format** plus CSV metadata — formats R reads natively — then reassembling them into a Seurat object by hand with `Matrix::readMM` and `CreateSeuratObject`.

The Python script exports the AnnData object. The R script imports it as a Seurat object. Every piece is accounted for, nothing is silently dropped.

Companion write-up: [AnnData to Seurat Object Conversion via Matrix Market](https://mohsenrsh.github.io/anndata-to-seurat.html).

---

## What gets exported

| File | Contents |
|------|----------|
| `matrix_counts.mtx` | Raw counts (genes × cells, Matrix Market) |
| `matrix_data.mtx` | Normalized data (genes × cells, Matrix Market) |
| `features.tsv.gz` | Gene IDs and symbols (10x format) |
| `barcodes.tsv.gz` | Cell barcodes (10x format) |
| `obs_metadata.csv` | Cell-level metadata |

---

## Setup

```bash
conda env create -f environment.yml
conda activate anndata-to-seurat
```

R requirements (Seurat v5):
```r
install.packages("Matrix")
install.packages("Seurat")
```

---

## Usage

**Step 1 — Export from Python**

```bash
python export_anndata.py --input path/to/your_file.h5ad --output-dir export_for_R
```

**Step 2 — Import into R**

Set `EXPORT_DIR` at the top of `import_to_seurat.R` to match `--output-dir`, then run the script.

---

## Customization

The only thing you need to edit for your own data is the `OBS_COLUMNS` list near the top of `export_anndata.py`:

```python
OBS_COLUMNS = ["cell_type", "batch"]
```

Change these to whatever cell metadata columns exist in your object. To see what is available:

```bash
python -c "import anndata as ad; a = ad.read_h5ad('your_file.h5ad'); print(list(a.obs.columns))"
```

Everything else — matrix export, gene/barcode lists, sparse format handling — works on any `.h5ad` file without modification.

---

*Part of a series documenting challenges and solutions from my bioinformatics work. Read the companion blog post at [mohsenrsh.github.io](https://mohsenrsh.github.io).*
