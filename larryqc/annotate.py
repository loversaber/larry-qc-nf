"""Add the clones of one group to its gene expression matrices and make one AnnData."""
import gzip
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy.io import mmread


def _open(folder, name):
    """Cell Ranger compresses the matrix files and STARsolo does not."""
    path = Path(folder) / name
    return open(path, "rb") if path.exists() else gzip.open(f"{path}.gz", "rb")


def read_matrix(folder):
    """Read barcodes, features and matrix.mtx of a filtered matrix folder into cells x genes."""
    with _open(folder, "matrix.mtx") as handle:
        x = mmread(handle).T.tocsr().astype("float32")
    with _open(folder, "barcodes.tsv") as handle:
        cells = pd.read_csv(handle, sep="\t", header=None, dtype=str)[0]
    feature_file = "features.tsv" if any((Path(folder) / f).exists() for f in ("features.tsv", "features.tsv.gz")) \
        else "genes.tsv"
    with _open(folder, feature_file) as handle:
        genes = pd.read_csv(handle, sep="\t", header=None, dtype=str)
    var = pd.DataFrame({"gene_symbols": genes[1].to_numpy() if genes.shape[1] > 1 else genes[0].to_numpy()},
                       index=genes[0].to_numpy())
    return ad.AnnData(x, obs=pd.DataFrame(index=cells.to_numpy()), var=var)


def annotate_group(group, samples, prefixes, gex_folders, cells_table):
    """One AnnData of all samples of a group; cells without a clone have an empty clone."""
    parts = []
    for sample, prefix, folder in zip(samples, prefixes, gex_folders, strict=True):
        part = read_matrix(folder)
        part.obs["sample"] = sample
        part.obs_names = [f"{prefix}_{name.split('-')[0]}" for name in part.obs_names]
        parts.append(part)
    adata = ad.concat(parts, merge="same")
    adata.obs["group"] = group
    info = pd.read_csv(cells_table, sep="\t").set_index("cell_id")
    missing = info.index.difference(adata.obs_names)
    if len(missing):
        raise ValueError(f"{len(missing)} cells with a clone are not in the expression data, e.g. {missing[0]}")
    for column, name in [("clone", "clone"), ("barcodes", "larry_barcodes"),
                         ("n_barcodes", "n_larry_barcodes"), ("umis", "larry_umis")]:
        adata.obs[name] = info[column].reindex(adata.obs_names)
    return adata
