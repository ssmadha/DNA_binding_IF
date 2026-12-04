"""Gene expression behind the PPI ASIF heatmaps (Figure_2_d, Figure_3_a).

The frozen PPI run (results_segment_ppi/) stores each transcript's
expression as a fraction of its gene's TPM. Gene TPM here is the HPA
tissue-mean TPM summed over the gene's transcripts in the run's expression
input, which reproduces the run's relative values exactly.
"""
import numpy as np
import pandas as pd

# Expression input of the frozen run and the HPA file it was built from
EXPRESSION_FILE = "expressed_coding_isoforms_with_relative_tpm_threshold_1.tsv"
HPA_FILE = "../transcript_rna_tissue.tsv"


def gene_tpm(tissues, expression_file=EXPRESSION_FILE, hpa_file=HPA_FILE):
    """Gene TPM per tissue (genes x tissues).

    HPA samples are averaged per tissue and summed over the gene's
    transcripts in the run's expression input.
    """
    header = pd.read_csv(hpa_file, sep="\t", nrows=0).columns
    tpm_columns = [col for col in header if col.startswith("TPM.")]
    hpa = pd.read_csv(hpa_file, sep="\t", usecols=["enstid"] + tpm_columns)
    hpa_mean = pd.DataFrame({
        tissue: hpa[[col for col in tpm_columns
                     if col.split(".")[1] == tissue]].mean(axis=1)
        for tissue in tissues
    })
    hpa_mean.index = hpa["enstid"].str.split(".").str[0]

    transcripts = pd.read_csv(
        expression_file, sep="\t", usecols=["gene_id", "transcript_id"]
    )
    return (
        hpa_mean.loc[transcripts["transcript_id"]]
        .set_axis(transcripts["gene_id"])
        .groupby(level=0)
        .sum()
    )


def asif_transcripts(ppi_df, tissues):
    """Transcript the gene's ASIF comes from, and its relative expression.

    Per gene and tissue: the transcript with the highest ASIF (the per-gene
    max the heatmaps use); ties, e.g. all 0, go to the transcript with the
    highest relative expression. Returns two genes x tissues DataFrames:
    transcript IDs and their relative expression.
    """
    transcript = {}
    relative = {}
    for tissue in tissues:
        per_tissue = ppi_df[
            ["gene_id", "transcript_id", f"{tissue}_asif", f"{tissue}_tpm"]
        ].sort_values(
            [f"{tissue}_asif", f"{tissue}_tpm"],
            ascending=False,
            kind="stable"
        ).drop_duplicates("gene_id").set_index("gene_id")
        transcript[tissue] = per_tissue["transcript_id"]
        relative[tissue] = per_tissue[f"{tissue}_tpm"]
    return pd.DataFrame(transcript), pd.DataFrame(relative)


def log_tpm_scale(log_values, percentile):
    """Upper end of a log10(TPM + 1) color scale (at least 1, i.e. 9 TPM)."""
    return max(np.nanpercentile(np.asarray(log_values), percentile), 1)


def tpm_ticks(vmax):
    """Round TPM values and their positions on a log10(TPM + 1) scale."""
    ticks = [t for t in [0, 1, 10, 100, 1000, 10000, 100000]
             if np.log10(t + 1) <= vmax]
    return [np.log10(t + 1) for t in ticks], [f"{t:,}" for t in ticks]
