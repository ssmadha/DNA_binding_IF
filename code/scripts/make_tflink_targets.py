"""Build visualization/asif/TFLink_Ensembl_ID.csv (TF -> target edges for
the TF graph page) from the TFLink file, offline.

Replaces convert_uniprot_ensembl_targetFile.py, which mapped UniProt IDs
with a live BioMart query: IDs BioMart didn't return were left blank, and
when a UniProt ID matched several genes the last one won, sometimes an
alternate-haplotype copy (e.g. HSPA1A ENSG00000215328) that HPA doesn't
have.

Keeps TFLink's small-scale-evidence interactions (the "SS" subset) and maps
each UniProt ID to primary-assembly Ensembl genes (the release 109 GTF has
no alternate haplotypes):
1. Ensembl's UniProt cross-references (Homo_sapiens.GRCh38.109.uniprot.tsv.gz).
   If that gives several genes and some carry one of TFLink's names for the
   protein, those are kept (HBA2 -> HBA2, not HBA1 too).
2. Otherwise TFLink's gene name(s), matched to GTF gene names.
A protein shared by several genes (histone clusters, HBA1/HBA2) gives one
row per gene. Proteins neither step can place are left out and listed.

Columns: TF, target, target_symbol (GTF gene name). Run from the repo root.
"""
import argparse
import collections
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_visualization_data import gene_names


def uniprot_genes(uniprot_file, genes):
    """UniProt accession (isoform suffix dropped) -> set of gene IDs in `genes`."""
    mapping = collections.defaultdict(set)
    with gzip.open(uniprot_file, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["gene_stable_id"] in genes:
                mapping[row["xref"].split("-")[0]].add(row["gene_stable_id"])
    return mapping


def get_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-t", "--tflink",
                        default="TFLink_Homo_sapiens_interactions_All_simpleFormat_v1.0.tsv.gz",
                        help="TFLink simple-format file (.tsv or .tsv.gz). Default: %(default)s")
    parser.add_argument("-u", "--uniprot",
                        default="reference_data/Homo_sapiens.GRCh38.109.uniprot.tsv.gz",
                        help="Ensembl UniProt cross-references. Default: %(default)s")
    parser.add_argument("-g", "--gtf", default="reference_data/Homo_sapiens.GRCh38.109.gtf.gz",
                        help="Ensembl GTF (gene names). Default: %(default)s")
    parser.add_argument("-o", "--output", default="visualization/asif/TFLink_Ensembl_ID.csv",
                        help="Output CSV. Default: %(default)s")
    return parser.parse_args()


if __name__ == "__main__":
    args = get_args()

    names = gene_names(args.gtf)
    by_name = collections.defaultdict(set)
    for gene, name in names.items():
        by_name[name].add(gene)
    by_uniprot = uniprot_genes(args.uniprot, names)

    unplaced = collections.Counter()

    def resolve(uniprot, tflink_names):
        """Gene IDs for one TFLink protein (UniProt ID + ';'-joined names)."""
        tflink_names = [n for n in tflink_names.split(";") if n and n != "-"]
        genes = by_uniprot.get(uniprot, set())
        named = {g for g in genes if names.get(g) in tflink_names}
        if named:
            genes = named
        if not genes:
            genes = set().union(*(by_name.get(n, set()) for n in tflink_names))
        if not genes:
            unplaced[(uniprot, ";".join(tflink_names) or "-")] += 1
        return sorted(genes)

    opener = gzip.open if args.tflink.endswith(".gz") else open
    edges = set()
    n_interactions = 0
    with opener(args.tflink, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["Small-scale.evidence"] != "Yes":
                continue
            n_interactions += 1
            tfs = resolve(row["UniprotID.TF"], row["Name.TF"])
            targets = resolve(row["UniprotID.Target"], row["Name.Target"])
            edges.update((tf, target) for tf in tfs for target in targets)

    with open(args.output, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["TF", "target", "target_symbol"])
        for tf, target in sorted(edges):
            writer.writerow([tf, target, names.get(target, "")])

    print(f"{n_interactions} small-scale interactions -> {len(edges)} TF-target gene pairs "
          f"({len({tf for tf, _ in edges})} TFs, {len({t for _, t in edges})} targets) "
          f"-> {args.output}")
    if unplaced:
        print(f"Left out (no primary-assembly gene): "
              f"{sum(unplaced.values())} protein mentions, {len(unplaced)} proteins:")
        for (uniprot, name), count in sorted(unplaced.items()):
            print(f"  {uniprot}\t{name}\t{count}")