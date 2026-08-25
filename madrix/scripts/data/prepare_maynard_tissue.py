#!/usr/bin/env python3
"""Convert downloaded 3CA Maynard files into a raw AnnData object."""

from __future__ import annotations

import argparse
import json
import pathlib
import re

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from madrix.scripts.common.paths import REPO_ROOT

ROOT = REPO_ROOT
DEFAULT_RAW = ROOT / "datasets" / "tissue_maynard" / "raw"
DEFAULT_OUT = ROOT / "datasets" / "tissue_maynard" / "maynard2020_3ca_raw.h5ad"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build maynard2020_3ca_raw.h5ad from 3CA files.")
    p.add_argument("--raw-dir", type=pathlib.Path, default=DEFAULT_RAW)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUT)
    p.add_argument("--matrix", type=pathlib.Path, default=None)
    p.add_argument("--metadata", type=pathlib.Path, default=None)
    p.add_argument("--genes", type=pathlib.Path, default=None)
    p.add_argument("--samples", type=pathlib.Path, default=None)
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def all_files(raw_dir: pathlib.Path) -> list[pathlib.Path]:
    return sorted(
        p
        for p in raw_dir.rglob("*")
        if p.is_file()
        and not p.name.endswith(".part")
        and p.suffix.lower() not in {".html", ".json"}
        and ".tar" not in "".join(p.suffixes).lower()
    )


def score_file(path: pathlib.Path, include: list[str], exclude: list[str]) -> int:
    name = path.name.lower()
    score = sum(4 for term in include if term in name)
    score -= sum(6 for term in exclude if term in name)
    if path.suffix.lower() in {".gz", ".csv", ".tsv", ".txt", ".mtx", ".xlsx"}:
        score += 1
    return score


def pick_file(files: list[pathlib.Path], include: list[str], exclude: list[str]) -> pathlib.Path | None:
    scored = [(score_file(p, include, exclude), p) for p in files]
    scored = [(s, p) for s, p in scored if s > 0]
    return max(scored, default=(None, None))[1]


def read_table(path: pathlib.Path, index_col: int | None = None) -> pd.DataFrame:
    suffixes = "".join(path.suffixes).lower()
    if suffixes.endswith(".xlsx"):
        return pd.read_excel(path, index_col=index_col)
    if path.suffix.lower() == ".csv" or suffixes.endswith(".csv.gz"):
        return pd.read_csv(path, index_col=index_col)
    if path.suffix.lower() in {".tsv", ".txt"} or suffixes.endswith((".tsv.gz", ".txt.gz")):
        return pd.read_csv(path, sep="\t", index_col=index_col)
    return pd.read_csv(path, sep=None, engine="python", index_col=index_col)


def first_matching_column(df: pd.DataFrame, patterns: list[str]) -> str | None:
    for col in df.columns:
        c = str(col).lower()
        if any(re.search(p, c) for p in patterns):
            return col
    return None


def id_column(df: pd.DataFrame, kind: str) -> str | None:
    if kind == "cell":
        return first_matching_column(df, [r"^cell(_|\\b)", r"barcode", r"cell.*id", r"sample.*cell"])
    return first_matching_column(df, [r"ensembl", r"gene.*id", r"^gene$", r"symbol", r"gene.*name"])


def read_metadata(path: pathlib.Path | None) -> pd.DataFrame | None:
    if path is None:
        return None
    df = read_table(path)
    col = id_column(df, "cell")
    if col is not None:
        df = df.set_index(col, drop=False)
    elif df.columns.size and not pd.api.types.is_numeric_dtype(df.iloc[:, 0]):
        df = df.set_index(df.columns[0], drop=False)
    df.index = df.index.astype(str)
    return df


def read_genes(path: pathlib.Path | None) -> pd.DataFrame | None:
    if path is None:
        return None
    if path.name.lower().startswith("genes") and path.suffix.lower() in {".txt", ".tsv"}:
        df = pd.read_csv(path, sep="\t", header=None, names=["gene_symbol"])
        df["gene_symbol"] = df["gene_symbol"].astype(str)
        df = df.set_index("gene_symbol", drop=False)
        return df
    df = read_table(path)
    col = id_column(df, "gene")
    if col is not None:
        df = df.set_index(col, drop=False)
    elif df.columns.size and not pd.api.types.is_numeric_dtype(df.iloc[:, 0]):
        df = df.set_index(df.columns[0], drop=False)
    df.index = df.index.astype(str)
    return df


def read_samples(path: pathlib.Path | None) -> pd.DataFrame | None:
    if path is None:
        return None
    df = read_table(path)
    sample_col = next((c for c in df.columns if str(c).lower() == "sample"), None)
    if sample_col is None:
        sample_col = next((c for c in df.columns if "sample" in str(c).lower()), None)
    if sample_col is None:
        return None
    df = df.set_index(sample_col, drop=False)
    df.index = df.index.astype(str)
    return df


def merge_sample_metadata(meta: pd.DataFrame | None, samples: pd.DataFrame | None) -> pd.DataFrame | None:
    if meta is None or samples is None:
        return meta
    sample_col = next((c for c in meta.columns if str(c).lower() == "sample"), None)
    if sample_col is None:
        return meta
    sample_cols = [c for c in samples.columns if c not in set(meta.columns) or c == sample_col]
    sample_meta = samples[sample_cols].copy()
    merged = meta.join(sample_meta, on=sample_col, rsuffix="_sample")
    return merged


def gene_labels(genes: pd.DataFrame | None, n: int, fallback: list[str] | None = None) -> list[str]:
    if fallback is not None and len(fallback) == n:
        return [str(x) for x in fallback]
    if genes is not None and len(genes) == n:
        return [str(x) for x in genes.index]
    return [f"gene_{i}" for i in range(n)]


def cell_labels(meta: pd.DataFrame | None, n: int, fallback: list[str] | None = None) -> list[str]:
    if fallback is not None and len(fallback) == n:
        return [str(x) for x in fallback]
    if meta is not None and len(meta) == n:
        return [str(x) for x in meta.index]
    return [f"cell_{i}" for i in range(n)]


def read_expression_table(path: pathlib.Path):
    df = read_table(path)
    first = df.columns[0] if len(df.columns) else None
    if first is not None:
        converted = pd.to_numeric(df[first], errors="coerce")
        if converted.isna().mean() > 0.5:
            df = df.set_index(first)
    row_labels = [str(x) for x in df.index]
    col_labels = [str(x) for x in df.columns]
    matrix = df.apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy(dtype=np.float32)
    return matrix, row_labels, col_labels


def infer_orientation(
    matrix,
    row_labels: list[str] | None,
    col_labels: list[str] | None,
    meta: pd.DataFrame | None,
    genes: pd.DataFrame | None,
):
    n_rows, n_cols = matrix.shape
    cell_ids = set(meta.index.astype(str)) if meta is not None else set()
    gene_ids = set(genes.index.astype(str)) if genes is not None else set()
    row_set = set(row_labels or [])
    col_set = set(col_labels or [])

    rows_are_cells = len(row_set & cell_ids)
    cols_are_cells = len(col_set & cell_ids)
    rows_are_genes = len(row_set & gene_ids)
    cols_are_genes = len(col_set & gene_ids)

    if rows_are_cells > cols_are_cells or cols_are_genes > rows_are_genes:
        obs_names = cell_labels(meta, n_rows, row_labels)
        var_names = gene_labels(genes, n_cols, col_labels)
        return matrix, obs_names, var_names, "cells_x_genes"

    if cols_are_cells > rows_are_cells or rows_are_genes > cols_are_genes:
        obs_names = cell_labels(meta, n_cols, col_labels)
        var_names = gene_labels(genes, n_rows, row_labels)
        return matrix.T, obs_names, var_names, "genes_x_cells"

    if meta is not None and genes is not None:
        if n_rows == len(meta) and n_cols == len(genes):
            return matrix, cell_labels(meta, n_rows), gene_labels(genes, n_cols), "cells_x_genes_shape"
        if n_rows == len(genes) and n_cols == len(meta):
            return matrix.T, cell_labels(meta, n_cols), gene_labels(genes, n_rows), "genes_x_cells_shape"

    if n_rows < n_cols:
        return matrix.T, cell_labels(meta, n_cols, col_labels), gene_labels(genes, n_rows, row_labels), "genes_x_cells_guess"
    return matrix, cell_labels(meta, n_rows, row_labels), gene_labels(genes, n_cols, col_labels), "cells_x_genes_guess"


def read_matrix(path: pathlib.Path, meta: pd.DataFrame | None, genes: pd.DataFrame | None):
    suffixes = "".join(path.suffixes).lower()
    if path.suffix.lower() == ".mtx" or suffixes.endswith(".mtx.gz"):
        matrix = scipy.io.mmread(path)
        if not sp.issparse(matrix):
            matrix = sp.csr_matrix(matrix)
        oriented, obs_names, var_names, orientation = infer_orientation(matrix, None, None, meta, genes)
    else:
        matrix, row_labels, col_labels = read_expression_table(path)
        oriented, obs_names, var_names, orientation = infer_orientation(
            matrix,
            row_labels,
            col_labels,
            meta,
            genes,
        )
    if sp.issparse(oriented):
        oriented = oriented.tocsr()
    return oriented, obs_names, var_names, orientation


def build_var(var_names: list[str], genes: pd.DataFrame | None) -> pd.DataFrame:
    var = pd.DataFrame(index=pd.Index(var_names, name="gene_id"))
    var["gene_symbol"] = var.index.astype(str)
    var["ensembl_id"] = ""
    if genes is not None:
        for col in genes.columns:
            c = str(col).lower()
            if "symbol" in c or "gene_name" in c or c == "gene":
                values = genes.reindex(var.index)[col]
                var.loc[values.notna(), "gene_symbol"] = values.dropna().astype(str)
            if "ensembl" in c:
                values = genes.reindex(var.index)[col]
                var.loc[values.notna(), "ensembl_id"] = values.dropna().astype(str)
    if var["ensembl_id"].eq("").all():
        ensembl_like = var.index.astype(str).str.startswith("ENSG")
        var.loc[ensembl_like, "ensembl_id"] = var.index[ensembl_like].astype(str)
    return var


def main() -> None:
    args = parse_args()
    files = all_files(args.raw_dir)
    matrix_path = args.matrix or pick_file(
        files,
        ["matrix", "expr", "expression", "data", "count", "tpm"],
        ["meta", "metadata", "cell_type", "cell-cycle", "umap", "cna", "program"],
    )
    metadata_path = args.metadata or pick_file(
        files,
        ["metadata", "meta", "cell", "annotation"],
        ["matrix", "expr", "expression", "genes", "data"],
    )
    genes_path = args.genes or pick_file(files, ["gene", "feature"], ["cell", "meta", "matrix", "expr"])
    samples_path = args.samples or pick_file(
        files,
        ["samples", "sample"],
        ["cell", "genes", "matrix", "expr"],
    )

    summary = {
        "raw_dir": str(args.raw_dir),
        "n_files": len(files),
        "matrix": str(matrix_path) if matrix_path else None,
        "metadata": str(metadata_path) if metadata_path else None,
        "genes": str(genes_path) if genes_path else None,
        "samples": str(samples_path) if samples_path else None,
    }
    print(json.dumps(summary, indent=2))

    if args.dry_run:
        return
    if matrix_path is None:
        raise FileNotFoundError("Could not auto-discover expression matrix; pass --matrix")

    meta = read_metadata(metadata_path)
    samples = read_samples(samples_path)
    meta = merge_sample_metadata(meta, samples)
    genes = read_genes(genes_path)
    matrix, obs_names, var_names, orientation = read_matrix(matrix_path, meta, genes)
    obs = pd.DataFrame(index=pd.Index(obs_names, name="cell_id"))
    if meta is not None:
        obs = obs.join(meta, how="left", rsuffix="_3ca")
    var = build_var(var_names, genes)

    adata = ad.AnnData(X=matrix, obs=obs, var=var)
    adata.obs_names_make_unique()
    adata.var_names_make_unique()
    adata.layers["tpm_or_3ca_expr"] = adata.X.copy()
    adata.uns["source"] = {
        "dataset": "Maynard et al. 2020",
        "source": "3CA Lung",
        "matrix": str(matrix_path),
        "metadata": str(metadata_path) if metadata_path else None,
        "genes": str(genes_path) if genes_path else None,
        "orientation": orientation,
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.output)
    print(f"wrote {args.output} {adata.shape} orientation={orientation}")


if __name__ == "__main__":
    main()
