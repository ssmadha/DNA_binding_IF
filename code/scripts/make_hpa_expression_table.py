#!/usr/bin/env python
"""
Build a transcript expression table for compute_asif.py from the Human
Protein Atlas transcript tissue RNA file (transcript_rna_tissue.tsv).

The HPA file has ensgid, enstid, then per-sample "TPM.<tissue>.<n>" and
"est_counts.<tissue>.<n>" columns. Samples are averaged per tissue (as in
getTFIsoforms.ipynb), and with the default scaling each transcript's mean
TPM is divided by the highest mean TPM among its gene's transcripts in that
tissue (all HPA transcripts of the gene, so the top isoform is 1). Tissues
where the gene has no expression get 0. With --protein-coding-gtf, only
transcripts that are protein_coding in that Ensembl GTF are kept, so they
are also the only ones the maximum is taken over.

Output: TSV with gene_id, transcript_id, then "<tissue>_TPM" per tissue in
the HPA file's column order.

Optional long output (--long-output, relative_to_max only): one row per
transcript and tissue with TranscriptID, Highest (the gene's top transcript
in that tissue, i.e. the denominator; blank where the gene has no
expression), Tissue, Expression (the relative value), TPM (the
transcript's mean TPM) and HighestTPM (the Highest transcript's mean TPM,
0 where the gene has no expression). --transcripts
limits it to the transcripts of a results/ASIF table.
"""
import argparse
import gzip
import re

import pandas as pd


def protein_coding_transcripts(gtf_file):
    """
    Transcript IDs whose transcript_biotype is protein_coding.

    Parameters
    ----------
    gtf_file: str
        Path to an Ensembl GTF (gzipped or plain).

    Returns
    -------
    set of str
    """
    opener = gzip.open if gtf_file.endswith(".gz") else open
    transcripts = set()
    with opener(gtf_file, "rt") as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) > 8 and fields[2] == "transcript" \
                    and 'transcript_biotype "protein_coding"' in fields[8]:
                transcripts.add(re.search(r'transcript_id "([^"]+)"', fields[8]).group(1))
    return transcripts


def tissue_mean_tpm(hpa_file):
    """
    Read the HPA file and average its TPM samples per tissue.

    Parameters
    ----------
    hpa_file: str
        Path to transcript_rna_tissue.tsv.

    Returns
    -------
    pandas.DataFrame
        gene_id, transcript_id, then one mean-TPM column per tissue.
    """
    header = pd.read_csv(hpa_file, sep="\t", nrows=0).columns
    tpm_columns = [column for column in header if column.startswith("TPM.")]
    hpa = pd.read_csv(hpa_file, sep="\t", usecols=["ensgid", "enstid"] + tpm_columns)
    tissues = list(dict.fromkeys(column.split(".")[1] for column in tpm_columns))
    means = pd.DataFrame({tissue: hpa[[column for column in tpm_columns
                                       if column.split(".")[1] == tissue]].mean(axis=1)
                          for tissue in tissues})
    means.insert(0, "transcript_id", hpa["enstid"])
    means.insert(0, "gene_id", hpa["ensgid"])
    return means


def relative_to_max(means):
    """
    Divide each transcript's per-tissue TPM by its gene's highest
    transcript TPM in that tissue; 0 where the gene's maximum is 0.

    Parameters
    ----------
    means: pandas.DataFrame
        Output of tissue_mean_tpm.

    Returns
    -------
    pandas.DataFrame
    """
    tissues = means.columns[2:]
    gene_max = means.groupby("gene_id")[tissues].transform("max")
    relative = means.copy()
    relative[tissues] = (means[tissues] / gene_max).fillna(0)
    return relative


def highest_transcripts(means):
    """
    The transcript each relative_to_max value was divided by: per gene and
    tissue, the transcript with the highest mean TPM (first one on ties),
    or NaN where the gene's maximum is 0.

    Parameters
    ----------
    means: pandas.DataFrame
        Output of tissue_mean_tpm.

    Returns
    -------
    pandas.DataFrame
        gene_id, then one column per tissue holding the top transcript ID.
    """
    tissues = means.columns[2:]
    by_gene = means.groupby("gene_id")
    highest = pd.DataFrame({
        tissue: means.loc[by_gene[tissue].idxmax(), "transcript_id"].to_numpy()
        for tissue in tissues
    }, index=by_gene[tissues[0]].idxmax().index)
    highest = highest.where(by_gene[tissues].max() > 0)
    return highest.reset_index()


def long_expression_table(means, transcripts=None):
    """
    Long table of the relative expression used for ASIF, with the
    transcript it was divided by.

    Parameters
    ----------
    means: pandas.DataFrame
        Output of tissue_mean_tpm.
    transcripts: collection of str, optional
        Keep only these transcript IDs.

    Returns
    -------
    pandas.DataFrame
        TranscriptID, Highest, Tissue, Expression, TPM (the transcript's
        mean TPM) and HighestTPM (the Highest transcript's mean TPM, i.e.
        the denominator).
    """
    tissues = list(means.columns[2:])
    relative = relative_to_max(means)
    gene_max = means.groupby("gene_id")[tissues].max().reset_index()
    absolute = means
    if transcripts is not None:
        relative = relative[relative["transcript_id"].isin(transcripts)]
        absolute = absolute[absolute["transcript_id"].isin(transcripts)]

    expression = relative.melt(id_vars=["gene_id", "transcript_id"], value_vars=tissues,
                               var_name="Tissue", value_name="Expression")
    tpm = absolute.melt(id_vars=["gene_id", "transcript_id"], value_vars=tissues,
                        var_name="Tissue", value_name="TPM")
    highest = highest_transcripts(means).melt(id_vars="gene_id", value_vars=tissues,
                                              var_name="Tissue", value_name="Highest")
    highest_tpm = gene_max.melt(id_vars="gene_id", value_vars=tissues,
                                var_name="Tissue", value_name="HighestTPM")
    table = expression.merge(tpm, on=["gene_id", "transcript_id", "Tissue"], how="left")
    table = table.merge(highest, on=["gene_id", "Tissue"], how="left")
    table = table.merge(highest_tpm, on=["gene_id", "Tissue"], how="left")
    table = table.rename(columns={"transcript_id": "TranscriptID"})
    # Transcript-major order, tissues in the HPA file's order
    table["Tissue"] = pd.Categorical(table["Tissue"], categories=tissues, ordered=True)
    table = table.sort_values(["TranscriptID", "Tissue"], kind="stable")
    return table[["TranscriptID", "Highest", "Tissue", "Expression", "TPM", "HighestTPM"]]


def get_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", default="../transcript_rna_tissue.tsv",
                        help="HPA transcript_rna_tissue.tsv. Default: %(default)s")
    parser.add_argument("-o", "--output",
                        help="Path to write the expression TSV to")
    parser.add_argument("-s", "--scaling", choices=["relative_to_max", "absolute"],
                        default="relative_to_max",
                        help="relative_to_max: TPM / gene's top transcript TPM per tissue; "
                             "absolute: mean TPM. Default: %(default)s")
    parser.add_argument("-l", "--long-output",
                        help="Path to write the long table (TranscriptID, Highest, Tissue, "
                             "Expression, TPM, HighestTPM) to; relative_to_max only")
    parser.add_argument("-p", "--protein-coding-gtf",
                        help="Ensembl GTF; keep only its protein_coding transcripts, so the "
                             "gene's top transcript is the top protein-coding one")
    parser.add_argument("-t", "--transcripts",
                        help="Results or ASIF TSV with a transcript_id column; the long "
                             "table only covers its transcripts")
    args = parser.parse_args()
    if args.output is None and args.long_output is None:
        parser.error("give --output and/or --long-output")
    if args.long_output is not None and args.scaling != "relative_to_max":
        parser.error("--long-output needs --scaling relative_to_max")
    return args


if __name__ == "__main__":
    args = get_args()
    means = tissue_mean_tpm(args.input)
    if args.protein_coding_gtf is not None:
        coding = protein_coding_transcripts(args.protein_coding_gtf)
        n_before = len(means)
        means = means[means["transcript_id"].isin(coding)].reset_index(drop=True)
        print("Kept %d of %d HPA transcripts (protein_coding in %s)"
              % (len(means), n_before, args.protein_coding_gtf))

    if args.output is not None:
        table = relative_to_max(means) if args.scaling == "relative_to_max" else means.copy()
        table.columns = list(table.columns[:2]) + [tissue + "_TPM" for tissue in table.columns[2:]]
        table.to_csv(args.output, sep="\t", index=False)
        print("Wrote %d transcripts x %d tissues (%s) -> %s"
              % (len(table), len(table.columns) - 2, args.scaling, args.output))

    if args.long_output is not None:
        transcripts = None
        if args.transcripts is not None:
            transcripts = set(pd.read_csv(args.transcripts, sep="\t",
                                          usecols=["transcript_id"])["transcript_id"])
        long_table = long_expression_table(means, transcripts)
        long_table.to_csv(args.long_output, sep="\t", index=False)
        print("Wrote %d rows (%d transcripts) -> %s"
              % (len(long_table), long_table["TranscriptID"].nunique(), args.long_output))
        if transcripts is not None:
            missing = transcripts - set(long_table["TranscriptID"])
            if missing:
                print("%d transcripts from %s are not in the HPA file"
                      % (len(missing), args.transcripts))