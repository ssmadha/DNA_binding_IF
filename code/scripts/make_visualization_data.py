"""Build the D3 visualization's data files (visualization/asif/) from a
TF ASIF table written by bin/compute_asif.py.

Writes, in the same layouts the pages already read:
- ASIF.csv: Gene ID, Gene Name, then one column per tissue. Gene ASIF =
  the highest transcript ASIF in that tissue. Rows and columns are in
  cluster order.
- ASIF_melted.csv: Gene ID, Gene Name, Tissue, ASIF, ASIF Weighted Mean,
  Expression. ASIF = the highest transcript ASIF (as in ASIF.csv); ASIF
  Weighted Mean = the expression-weighted mean impact factor,
  sum(transcript ASIF) / sum(transcript relative expression) over the
  gene's transcripts (= sum TPM * IF / sum TPM), 0 where the gene has no
  expression. Expression = the gene's TPM in that tissue summed over its
  transcripts in the ASIF table (each transcript's mean TPM over the
  tissue's HPA samples); then Top Transcript (the gene's highest-ASIF transcript in
  that tissue, ties broken by TPM) and its DBD Coverage, DBD Domains, PPI
  Coverage, PPI Domains (see transcript_coverage.csv).
- transcript_coverage.csv: Gene, Transcript, DBD Domains, DBD Coverage,
  PPI Domains, PPI Coverage. Coverage = mean over the transcript's
  DNA-binding / PPI domains of each domain's covered fraction (blank when
  it has none).
- gene_clusters.csv / tissue_clusters.csv: one header row of gene IDs /
  tissues in cluster order and one row of 0-based cluster numbers
  (cluster 0 has the highest mean ASIF). k-means on the max gene-level
  ASIF (not the weighted mean), k
  picked by the elbow method, as in PPI_Paper_Figures/Figure_3_a.py.
- ASIF_transcript_melted_no0.csv: Gene, Tissue, Transcript, ASIF,
  Expression (transcript mean TPM), Percent Expression (transcript TPM /
  the gene's summed TPM); rows with Expression 0 are left out.

Run from the repo root.
"""
import argparse
import ast
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_hpa_expression_table import tissue_mean_tpm

GENE_K_VALUES = range(3, 50)
TISSUE_K_VALUES = range(2, 21)
KMEANS_SEED = 42


def gene_names(gtf_file):
    """gene_id -> gene_name from the GTF's gene lines."""
    names = {}
    with gzip.open(gtf_file, "rt") as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) > 8 and fields[2] == "gene":
                gene_id = re.search(r'gene_id "([^"]+)"', fields[8]).group(1)
                name = re.search(r'gene_name "([^"]+)"', fields[8])
                if name:
                    names[gene_id] = name.group(1)
    return names


def mean_coverage(coverages):
    """Mean of a coverage list written as text ('[1.0, 0.5]'); NaN if empty."""
    values = ast.literal_eval(coverages) if isinstance(coverages, str) else []
    return float(np.mean(values)) if values else np.nan


def elbow_kmeans(values, k_values, name):
    """k-means for each k; return the fit at the elbow (the (k, inertia)
    point farthest from the line joining the curve's ends, both axes
    scaled to 0-1). Same rule as Figure_3_a.py."""
    k_values = [k for k in k_values if k < len(values)]
    fits = {
        k: KMeans(n_clusters=k, n_init=10, random_state=KMEANS_SEED).fit(values)
        for k in k_values
    }
    ks = np.array(list(fits))
    inertias = np.array([fits[k].inertia_ for k in ks])
    x = (ks - ks[0]) / (ks[-1] - ks[0])
    y = (inertias - inertias[-1]) / (inertias[0] - inertias[-1])
    best_k = int(ks[np.argmax(np.abs(x + y - 1) / np.sqrt(2))])
    print(f"Elbow for {name}: k = {best_k}")
    return fits[best_k]


def cluster_order(values, labels):
    """Order clusters by mean value (highest first), members likewise.
    Returns (order, 0-based cluster rank per row)."""
    row_mean = values.mean(axis=1)
    cluster_means = pd.Series(row_mean).groupby(labels).mean()
    rank = cluster_means.rank(ascending=False, method="first").astype(int) - 1
    cluster_rank = rank.loc[labels].to_numpy()
    return np.lexsort((-row_mean, cluster_rank)), cluster_rank


def get_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-a", "--asif",
                        default="results_tf_dbi_ppi_mane/"
                                "hpa_transcript_tissue_relative_to_max_protein_coding_TPM_ASIF.tsv",
                        help="Transcript ASIF table. Default: %(default)s")
    parser.add_argument("-i", "--hpa", default="../transcript_rna_tissue.tsv",
                        help="HPA transcript_rna_tissue.tsv. Default: %(default)s")
    parser.add_argument("-g", "--gtf", default="reference_data/Homo_sapiens.GRCh38.109.gtf.gz",
                        help="Ensembl GTF for gene names. Default: %(default)s")
    parser.add_argument("-o", "--outdir", default="visualization/asif",
                        help="Output folder. Default: %(default)s")
    return parser.parse_args()


if __name__ == "__main__":
    args = get_args()

    table = pd.read_table(args.asif)
    tissues = [c[:-len("_asif")] for c in table.columns if c.endswith("_asif")]
    transcript_asif = table.set_index(["gene_id", "transcript_id"])[[t + "_asif" for t in tissues]]
    transcript_asif.columns = tissues

    # Absolute TPM (mean over the tissue's samples) of the table's transcripts
    means = tissue_mean_tpm(args.hpa)
    means = means[means["transcript_id"].isin(table["transcript_id"])]
    transcript_tpm = (
        means.set_index("transcript_id")[tissues]
        .reindex(transcript_asif.index.get_level_values("transcript_id"))
        .fillna(0)
    )
    transcript_tpm.index = transcript_asif.index
    n_missing = (~table["transcript_id"].isin(means["transcript_id"])).sum()
    if n_missing:
        print(f"{n_missing} ASIF transcripts are not in the HPA file (TPM set to 0)")

    names = gene_names(args.gtf)

    # Gene-level ASIF and expression
    gene_asif = transcript_asif.groupby(level="gene_id").max()
    gene_tpm = transcript_tpm.groupby(level="gene_id").sum()
    # Expression-weighted mean IF: the table's <tissue>_tpm columns are the
    # relative expression r_i that ASIF_i = IF_i * r_i was computed with, so
    # sum(ASIF) / sum(r) = sum r_i IF_i / sum r_i; 0 where the gene has none
    relative_tpm = table.set_index(["gene_id", "transcript_id"])[[t + "_tpm" for t in tissues]]
    relative_tpm.columns = tissues
    relative_sum = relative_tpm.groupby(level="gene_id").sum()
    gene_wmean = (
        transcript_asif.groupby(level="gene_id").sum()
        .div(relative_sum.where(relative_sum > 0))
        .fillna(0)
    )

    # Clusters
    values = gene_asif.to_numpy()
    gene_fit = elbow_kmeans(values, GENE_K_VALUES, "genes")
    tissue_fit = elbow_kmeans(values.T, TISSUE_K_VALUES, "tissues")
    gene_order, gene_clusters = cluster_order(values, gene_fit.labels_)
    tissue_order, tissue_clusters = cluster_order(values.T, tissue_fit.labels_)
    ordered_genes = gene_asif.index[gene_order]
    ordered_tissues = [tissues[i] for i in tissue_order]

    os.makedirs(args.outdir, exist_ok=True)

    # ASIF.csv
    wide = gene_asif.loc[ordered_genes, ordered_tissues]
    wide.insert(0, "Gene Name", [names.get(g, g) for g in wide.index])
    wide.index.name = "Gene ID"
    wide.to_csv(os.path.join(args.outdir, "ASIF.csv"))

    # Cluster files: header row of names, one row of cluster numbers
    pd.DataFrame([gene_clusters[gene_order]], columns=ordered_genes).to_csv(
        os.path.join(args.outdir, "gene_clusters.csv"), index=False)
    pd.DataFrame([tissue_clusters[tissue_order]], columns=ordered_tissues).to_csv(
        os.path.join(args.outdir, "tissue_clusters.csv"), index=False)

    # ASIF_melted.csv
    melted = (
        gene_asif.loc[ordered_genes, ordered_tissues]
        .rename_axis("Gene ID").reset_index()
        .melt(id_vars="Gene ID", var_name="Tissue", value_name="ASIF")
    )
    melted["ASIF Weighted Mean"] = [
        gene_wmean.at[g, t] for g, t in zip(melted["Gene ID"], melted["Tissue"])
    ]
    melted["Expression"] = [gene_tpm.at[g, t] for g, t in zip(melted["Gene ID"], melted["Tissue"])]
    melted.insert(1, "Gene Name", melted["Gene ID"].map(lambda g: names.get(g, g)))

    # Domain coverage per transcript (mean over its DBD / PPI domains)
    coverage = pd.DataFrame({
        "DBD Domains": table["n_dna_binding_domains"].to_numpy(),
        "DBD Coverage": table["dna_binding_coverage"].map(mean_coverage).round(4).to_numpy(),
        "PPI Domains": table["n_ppi_domains"].to_numpy(),
        "PPI Coverage": table["ppi_coverage"].map(mean_coverage).round(4).to_numpy(),
    }, index=transcript_asif.index)
    coverage.rename_axis(["Gene", "Transcript"]).reset_index().to_csv(
        os.path.join(args.outdir, "transcript_coverage.csv"), index=False)

    # Each gene's highest-ASIF transcript per tissue (ties: higher TPM)
    top = {}
    for tissue in tissues:
        ranked = pd.DataFrame({"asif": transcript_asif[tissue], "tpm": transcript_tpm[tissue]})
        ranked = ranked.sort_values(["asif", "tpm"], ascending=False, kind="mergesort")
        first = ranked.reset_index().drop_duplicates("gene_id")
        top[tissue] = dict(zip(first["gene_id"], first["transcript_id"]))
    melted["Top Transcript"] = [top[t][g] for g, t in zip(melted["Gene ID"], melted["Tissue"])]
    top_coverage = coverage.droplevel("gene_id").loc[melted["Top Transcript"]]
    for column in coverage.columns:
        melted[column] = top_coverage[column].to_numpy()
    melted.to_csv(os.path.join(args.outdir, "ASIF_melted.csv"), index=False)

    # ASIF_transcript_melted_no0.csv
    tx = (
        transcript_asif.stack().rename("ASIF").to_frame()
        .join(transcript_tpm.stack().rename("Expression"))
        .rename_axis(["Gene", "Transcript", "Tissue"]).reset_index()
    )
    tx = tx[tx["Expression"] != 0].copy()
    tx["Percent Expression"] = tx["Expression"] / [
        gene_tpm.at[g, t] for g, t in zip(tx["Gene"], tx["Tissue"])
    ]
    tx = tx[["Gene", "Tissue", "Transcript", "ASIF", "Expression", "Percent Expression"]]
    tx.to_csv(os.path.join(args.outdir, "ASIF_transcript_melted_no0.csv"), index=False)

    print(f"{len(gene_asif)} genes x {len(tissues)} tissues; "
          f"{gene_fit.n_clusters} gene clusters, {tissue_fit.n_clusters} tissue clusters; "
          f"{len(tx)} transcript rows -> {args.outdir}")