import glob
import gzip
import json
import os
import re

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from scipy.stats import pearsonr, gaussian_kde, binomtest, kruskal, mannwhitneyu, chi2_contingency
from statsmodels.stats.multitest import multipletests

#don't automatically show the plots
plt.ioff()

# Transcript-level ASIF from the TF pipeline run (DNA-binding + PPI domains,
# fitted per-type sigmoid, HPA expression relative to the gene's top
# protein-coding transcript)
asif_file = "results_tf_dbi_ppi_fitted/hpa_transcript_tissue_relative_to_max_protein_coding_TPM_ASIF.tsv"
# Gene names come from the same Ensembl GTF the pipeline uses
gtf_file = "reference_data/Homo_sapiens.GRCh38.109.gtf.gz"

output_dir = "kulakovskiy_data/results_tf_dbi_ppi_fitted"
for subdir in ["corr_graphs_bymotif", "corr_graphs_DBD"] + [
    f"corr_graphs_bymotif/Category{i}" for i in range(1, 7)
]:
    os.makedirs(os.path.join(output_dir, subdir), exist_ok=True)
    # Remove plots from earlier runs, so a motif or gene that is no longer
    # plotted (or now falls in another category) leaves nothing behind
    for old_plot in glob.glob(os.path.join(output_dir, subdir, "*.png")):
        os.remove(old_plot)

# Statistics are printed and also written to this file
stats_file = open(f"{output_dir}/statistics.txt", "w")

def report(text=""):
    print(text)
    stats_file.write(f"{text}\n")

maradoner_df = pd.read_table("kulakovskiy_data/MARAdoner_activities.tsv", index_col=0)
maradoner_df = maradoner_df.set_index(maradoner_df.index.map(lambda x: x.split(".")[0]), append=True)
maradoner_df.index = maradoner_df.index.set_names(["MotifID", "GeneID"])

motif_info = pd.read_excel("kulakovskiy_data/SupplementaryTable11_MARA_Clusters.v2026.2.xlsx", sheet_name="TableS11")

motif_families = dict()
for i in motif_info.index:
    this_rep_motif = motif_info.loc[i, "Representative_Motif"]
    family_members = motif_info.loc[i, "Clustered_Motifs_Gene_Symbols"].split("; ")
    motif_families[this_rep_motif] = family_members


pipeline_df = pd.read_table(asif_file)

gene_map = {}
with gzip.open(gtf_file, "rt") as handle:
    for line in handle:
        fields = line.split("\t")
        if len(fields) > 8 and fields[2] == "gene":
            gene_id = re.search(r'gene_id "([^"]+)"', fields[8]).group(1)
            name = re.search(r'gene_name "([^"]+)"', fields[8])
            if name:
                gene_map[gene_id] = name.group(1)

pipeline_df["Gene Name"] = pipeline_df["gene_id"].map(gene_map)
pipeline_df = pipeline_df.rename(columns={"gene_id": "Gene ID", "transcript_id": "Transcript ID"})

# Per-tissue ASIF and relative expression, with the suffixes stripped so the
# columns are plain tissue names
asif_columns = {col: col[:-len("_asif")] for col in pipeline_df.columns if col.endswith("_asif")}
exp_columns = {col: col[:-len("_tpm")] for col in pipeline_df.columns if col.endswith("_tpm")}

asif_transcript_df = (
    pipeline_df
    .set_index(["Gene ID", "Transcript ID", "Gene Name"])[list(asif_columns)]
    .rename(columns=asif_columns)
    .sort_index()
)

exp_transcript_df = (
    pipeline_df
    .set_index(["Gene ID", "Transcript ID"])[list(exp_columns)]
    .rename(columns=exp_columns)
    .sort_index()
)

# Gene-level ASIF: the highest transcript ASIF in each tissue
asif_df = asif_transcript_df.groupby(level=["Gene ID", "Gene Name"]).max()

def function_lost(coverage_column):
    """Per transcript: 1 - mean coverage of its domains of one type.

    Returns dict[gene_id][transcript_id]; transcripts without a domain of
    that type are left out (NaN downstream).
    """
    lost = {}
    for gene_id, transcript_id, coverage_str in zip(
        pipeline_df["Gene ID"],
        pipeline_df["Transcript ID"],
        pipeline_df[coverage_column]
    ):
        coverages = json.loads(coverage_str)
        if coverages:
            lost.setdefault(gene_id, {})[transcript_id] = 1 - np.mean(coverages)
    return lost


# DNA binding and PPI lost per transcript
DNA_binding_lost = function_lost("dna_binding_coverage")
PPI_lost = function_lost("ppi_coverage")

common_columns = {"breast": "breast_adult",
                  "epididymis": "epididymis_adult",
                  "appendix": "appendix_adult",
                  "spleen": "spleen_adult",
                  "skin": "skin_adult",
                  "tonsil": "tonsil_adult",
                  "thymus": "thymus_adult",
                  "salivary gland": "salivary_gland_adult",
                  "prostate": "prostate_adult",
                  "kidney": "kidney_adult",
                  "adipose tissue": "adipose_tissue_adult",
                  "urinary bladder": "bladder_adult",
                  "esophagus": "esophagus_adult",
                  "thyroid gland": "thyroid_adult",
                  "adrenal gland": "adrenal_gland_adult",
                  "smooth muscle": "smooth_muscle_adult",
                  "cervix": "cervix_adult",
                  "gallbladder": "gall_bladder_adult",
                  "colon": "colon_adult",
                  "seminal vesicle": "seminal_vesicle_adult",
                  "placenta": "placenta_adult",
                  "ovary": "ovary_adult",
                  "lung": "lung_adult",
                  "liver": "liver_adult",
                  "skeletal muscle": "skeletal_muscle_adult",
                  "small intestine": "small_intestine_adult",
                  "pancreas": "pancreas_adult",
                  "testis": "testis_adult",
                  "bone marrow": "bone_marrow_adult",
                  "tongue": "tongue_adult"
}

common_genes = maradoner_df.index.get_level_values(1).intersection(asif_df.index.get_level_values(1)).tolist()

asif_df_common = asif_df.loc[:, common_columns.keys()]
asif_df_common = asif_df_common.rename(columns=common_columns)

asif_transcript_df_common = asif_transcript_df.loc[:, common_columns.keys()]
asif_transcript_df_common = (
    asif_transcript_df
    .loc[:, common_columns.keys()]
    .rename(columns=common_columns)
)

maradoner_df_common = maradoner_df.loc[:, common_columns.values()]

gene_name_to_id = (
    asif_df.index.to_frame(index=False)
    .drop_duplicates("Gene Name")
    .set_index("Gene Name")["Gene ID"]
)

corrs = dict()
corrs1 = dict()
corrs2 = dict()
corrs3 = dict()
corrs4 = dict()
corrs5 = dict()
corrs6 = dict()
for rep_motif, family_members in motif_families.items():
    print(rep_motif)
    # Skip motifs that aren't present in the Maradoner dataframe
    mask_maradoner = (
        maradoner_df_common.index.get_level_values("MotifID") == rep_motif
    )

    if not mask_maradoner.any():
        continue

    y = maradoner_df_common.loc[mask_maradoner].mean(axis=0).to_numpy()

    max_x = float("-inf")

    plt.figure(figsize=(6, 6))

    for family_gene in family_members:
        print(family_gene)
        mask_asif = (
            asif_df_common.index.get_level_values("Gene Name") == family_gene
        )

        if not mask_asif.any():
            continue

        x = asif_df_common.loc[mask_asif].mean(axis=0).to_numpy()

        valid = ~(np.isnan(x) | np.isnan(y))

        x_valid = x[valid]
        y_valid = y[valid]

        if len(x_valid) < 2:
            continue

        corr, pval = pearsonr(x_valid, y_valid)
        corrs[(rep_motif, family_gene)] = {
            "r": corr,
            "p": pval
        }

        max_x = max(max_x, np.max(x_valid))

        plt.scatter(
            x_valid,
            y_valid,
            label=f"{family_gene} (r={corr:.2f}, p={pval:.2g})"
        )

        gene_id = gene_name_to_id.get(family_gene)

        # if gene_id is not None:
        #
            # mask_transcripts = (
            #         asif_transcript_df_common.index.get_level_values("Gene ID")
            #         == gene_id
            # )
            #
            # transcript_df = asif_transcript_df_common.loc[mask_transcripts]
            #
            # for (_, transcript_id, _), row in transcript_df.iterrows():
            #     xt = row.to_numpy()
            #
            #     valid = ~(np.isnan(xt) | np.isnan(y))
            #
            #     plt.scatter(
            #         xt[valid],
            #         y[valid],
            #         marker="x",
            #         s=20,
            #         alpha=0.5,
            #         label=transcript_id
            #     )

    # No family gene has ASIF values (e.g. the AP-2 family), nothing to plot
    if max_x == float("-inf"):
        plt.close()
        continue

    plt.xlabel("ASIF")
    plt.ylabel("Maradoner")
    plt.title(rep_motif)
    plt.legend(
        fontsize=7,
        bbox_to_anchor=(1.02, 1),
        loc="upper left"
    )

    label_x = max_x + 0.03  # adjust spacing as needed

    for tissue, yi in zip(common_columns.keys(), y):
        if np.isnan(yi):
            continue

        plt.text(
            label_x,
            yi,
            tissue,
            fontsize=7,
            va="center",
            ha="left"
        )
    xmin, xmax = plt.xlim()
    plt.xlim(xmin, label_x + 0.05)

    plt.tight_layout()

    save_folder = ""
    if x.var() < 0.01:
        save_folder = "Category6/"
        corrs6[rep_motif] = corr
    #Category 1: As expected negatively correlated
    elif corr < -0.1:
        save_folder = "Category1/"
        corrs1[rep_motif] = corr
    #Category 2: Anti-expected positive correlated
    elif corr > 0.1:
        save_folder = "Category2/"
        corrs2[rep_motif] = corr
    #Category 3: Not much change at 0
    elif -2 < y.mean() < 2:
        save_folder = "Category3/"
        corrs3[rep_motif] = corr
    #Category 4: Not much change positive
    elif y.mean() > 2:
        save_folder = "Category4/"
        corrs4[rep_motif] = corr
    #Category 5: Not much change negative
    elif y.mean() < -2:
        save_folder = "Category5/"
        corrs5[rep_motif] = corr
    #Category 6: random
    else:
        save_folder = "Category6/"
        corrs6[rep_motif] = corr

    # Save plot
    plt.savefig(f"{output_dir}/corr_graphs_bymotif/{save_folder}{rep_motif}_scatter.png", dpi=300, bbox_inches="tight")

    plt.savefig(f"{output_dir}/corr_graphs_bymotif/{rep_motif}_scatter.png", dpi=300, bbox_inches="tight")

    plt.close()

plt.figure(figsize=(6, 6))
for rep_motif, family_members in motif_families.items():
    #print(rep_motif)
    # Skip motifs that aren't present in the Maradoner dataframe
    mask_maradoner = (
        maradoner_df_common.index.get_level_values("MotifID") == rep_motif
    )

    if not mask_maradoner.any():
        continue

    y = maradoner_df_common.loc[mask_maradoner].mean(axis=0).to_numpy()

    # if -2 < y.mean() < 2:
    #     continue
    for family_gene in family_members:
        #print(family_gene)
        mask_asif = (
            asif_df_common.index.get_level_values("Gene Name") == family_gene
        )

        if not mask_asif.any():
            continue

        x = asif_df_common.loc[mask_asif].mean(axis=0).to_numpy()

        valid = ~(np.isnan(x) | np.isnan(y))

        x_valid = x[valid]
        y_valid = y[valid]

        no_zero = (-2 > y_valid) | (y_valid > 2)

        x_no_zero = x_valid[no_zero]
        y_no_zero = y_valid[no_zero]

        if len(x_no_zero) < 2:
            continue

        plt.scatter(
            x_valid,
            y_valid,
            label=f"{family_gene}",
            color="grey",
            alpha=0.2
        )

plt.xlabel("ASIF")
plt.ylabel("MARADONER")
plt.tight_layout()
plt.savefig(f"{output_dir}/ASIF_vs_MARADONER_scatter.png", dpi=300, bbox_inches="tight")
plt.show()

plt.close()

all_x = []
all_y = []

for rep_motif, family_members in motif_families.items():

    mask_maradoner = (
        maradoner_df_common.index
        .get_level_values("MotifID") == rep_motif
    )

    if not mask_maradoner.any():
        continue

    y = maradoner_df_common.loc[mask_maradoner].mean(axis=0).to_numpy()

    if -2 < y.mean() < 2:
        continue

    for family_gene in family_members:

        mask_asif = (
            asif_df_common.index
            .get_level_values("Gene Name") == family_gene
        )

        if not mask_asif.any():
            continue

        x = asif_df_common.loc[mask_asif].mean(axis=0).to_numpy()

        valid = ~(np.isnan(x) | np.isnan(y))

        x_valid = x[valid]
        y_valid = y[valid]

        no_zero = (-2 > y_valid) | (y_valid > 2)

        x_no_zero = x_valid[no_zero]
        y_no_zero = y_valid[no_zero]

        all_x.extend(x_no_zero)
        all_y.extend(y_no_zero)

# Convert to arrays
all_x = np.asarray(all_x)
all_y = np.asarray(all_y)

# KDE
xy = np.vstack([all_x, all_y])
kde = gaussian_kde(xy)

# Create grid
xmin, xmax = all_x.min(), all_x.max()
ymin, ymax = all_y.min(), all_y.max()

#ymin, ymax = 10, -10

xx, yy = np.meshgrid(
    np.linspace(xmin, xmax, 200),
    np.linspace(ymin, ymax, 200)
)

grid_coords = np.vstack([xx.ravel(), yy.ravel()])
density = kde(grid_coords).reshape(xx.shape)

levels = np.linspace(
    density.min(),
    density.max(),
    40
)

plt.figure(figsize=(7, 7))

contours = plt.contour(
    xx,
    yy,
    density,
    levels=levels
)

# Small smooth colour bar over the contour levels' range, inside the
# (empty) top-right corner of the plot
ax_cbar = plt.gca().inset_axes([0.6, 0.9, 0.35, 0.03])
colorbar = plt.colorbar(
    ScalarMappable(norm=contours.norm, cmap=contours.cmap),
    cax=ax_cbar,
    orientation="horizontal"
)
colorbar.set_label("Point density", fontsize=8)
colorbar.ax.xaxis.set_label_position("top")
colorbar.ax.tick_params(labelsize=7)

plt.xlabel("ASIF")
plt.ylabel("MARADONER")
plt.title("ASIF vs MARADONER point density")

plt.tight_layout()
plt.savefig(f"{output_dir}/ASIF_vs_MARADONER_density.png", dpi=300, bbox_inches="tight")
plt.show()

rows = []

for rep_motif, family_members in motif_families.items():

    # Get Maradoner values for this motif family
    mask_maradoner = (
        maradoner_df_common.index.get_level_values("MotifID") == rep_motif
    )

    if not mask_maradoner.any():
        continue

    maradoner_subset = maradoner_df_common.loc[mask_maradoner]
    maradoner_mean = maradoner_subset.mean(axis=0)

    # Process every gene in this motif family
    for family_gene in family_members:

        mask_asif = (
            asif_df_common.index.get_level_values("Gene Name")
            == family_gene
        )

        if not mask_asif.any():
            continue

        # Get Gene ID
        gene_id = gene_name_to_id.get(family_gene)

        # Get all transcript-level ASIF values for this gene
        if gene_id is not None:
            mask_transcripts = (
                asif_transcript_df_common.index
                .get_level_values("Gene ID") == gene_id
            )

            transcript_subset = asif_transcript_df_common.loc[
                mask_transcripts
            ]
        else:
            transcript_subset = pd.DataFrame()

        # One row for every tissue
        for tissue in common_columns.values():

            maradoner_value = maradoner_mean.get(tissue, np.nan)

            # Find transcript with maximum ASIF in this tissue
            if (
                not transcript_subset.empty
                and tissue in transcript_subset.columns
            ):

                transcript_values = transcript_subset[tissue]

                if transcript_values.notna().any():

                    max_transcript_idx = transcript_values.idxmax()
                    asif_max = transcript_values.loc[max_transcript_idx]

                    # Transcript ID is level 1 of the MultiIndex
                    if isinstance(max_transcript_idx, tuple):
                        transcript_id = max_transcript_idx[1]
                    else:
                        transcript_id = max_transcript_idx

                else:
                    asif_max = np.nan
                    transcript_id = np.nan

            else:
                asif_max = np.nan
                transcript_id = np.nan

            rows.append({
                "Maradoner": maradoner_value,
                "ASIF_MAX": asif_max,
                "Gene name": family_gene,
                "Gene ID": gene_id,
                "Tissue": tissue,
                "Specific Isoform that has the Max ASIF": transcript_id,
                "Motif Family": rep_motif
            })


combined_df = pd.DataFrame(rows)

combined_df["DNA_binding_lost"] = combined_df.apply(
    lambda row: DNA_binding_lost
        .get(row["Gene ID"], {})
        .get(row["Specific Isoform that has the Max ASIF"], np.nan),
    axis=1
)

combined_df["PPI_lost"] = combined_df.apply(
    lambda row: PPI_lost
        .get(row["Gene ID"], {})
        .get(row["Specific Isoform that has the Max ASIF"], np.nan),
    axis=1
)

combined_df.to_csv(f"{output_dir}/Maradoner_ASIF_table.tsv", sep="\t", index=False)

subset_near_zero = combined_df[
    combined_df["Maradoner"].between(-2, 2, inclusive="neither")
].copy()

subset_near_zero["ASIF_category"] = np.where(
    subset_near_zero["ASIF_MAX"] >= 0.5,
    "High ASIF",
    "Low ASIF"
)

counts = subset_near_zero["ASIF_category"].value_counts()

high = counts.get("High ASIF", 0)
low = counts.get("Low ASIF", 0)

result = binomtest(
    high,
    n=high + low,
    p=0.5,
    alternative="two-sided"
)

report("Near-zero MARADONER (-2 to 2): ASIF_MAX >= 0.5 vs < 0.5, binomial test")
report(f"High ASIF: {high}")
report(f"Low ASIF: {low}")
report(f"p-value: {result.pvalue:.4g}")
report()

subset_far_zero = combined_df[
    ~combined_df["Maradoner"].between(-2, 2, )
].copy()

subset_far_zero["ASIF_category"] = np.where(
    subset_far_zero["ASIF_MAX"] >= 0.5,
    "High ASIF",
    "Low ASIF"
)

report("MARADONER outside -2 to 2: ASIF_MAX >= 0.5 vs < 0.5")
report(subset_far_zero["ASIF_category"].value_counts().to_string())
report()

subset = combined_df.dropna(subset=["Maradoner", "ASIF_MAX"]).copy()

subset["Maradoner_bin"] = pd.cut(
    subset["Maradoner"],
    bins=[-np.inf, -5, -2, 2, 5, np.inf],
    labels=["< -5", "-5 to -2", "-2 to 2", "2 to 5", "> 5"]
)

summary = (
    subset.groupby("Maradoner_bin", observed=True)["ASIF_MAX"]
    .agg(
        count="count",
        mean="mean",
        median="median",
        std="std",
        below_0_2=lambda x: (x < 0.2).sum(),
        above_0_8=lambda x: (x >= 0.8).sum()
    )
)
summary["pct_below_0_2"] = (
    summary["below_0_2"] / summary["count"] * 100
)

summary["pct_above_0_8"] = (
    summary["above_0_8"] / summary["count"] * 100
)

report("ASIF_MAX by MARADONER bin")
report(summary.to_string())
report()

bin_order = [
    "< -5",
    "-5 to -2",
    "-2 to 2",
    "2 to 5",
    "> 5"
]

# Get ASIF values for each bin
box_data = [
    subset.loc[
        subset["Maradoner_bin"] == bin_name,
        "ASIF_MAX"
    ].values
    for bin_name in bin_order
]

plt.figure(figsize=(9, 6))

plt.boxplot(
    box_data,
    tick_labels=bin_order,
    showfliers=False,
    orientation="horizontal"
)

# Add jittered individual observations
for i, values in enumerate(box_data, start=1):
    jitter = np.random.normal(
        i,
        0.05,
        size=len(values)
    )

    plt.scatter(
        values,
        jitter,
        alpha=0.25,
        s=12
    )

plt.xlim(0, 1)

plt.xlabel("ASIF")
plt.ylabel("Maradoner score")
plt.title("ASIF distribution across Maradoner score ranges")

plt.tight_layout()
plt.savefig(f"{output_dir}/ASIF_by_MARADONER_bin_boxplot.png", dpi=300, bbox_inches="tight")
plt.show()

# Get ASIF values for each Maradoner bin
violin_data = [
    subset.loc[
        subset["Maradoner_bin"] == bin_name,
        "ASIF_MAX"
    ].values
    for bin_name in bin_order
]

plt.figure(figsize=(9, 6))

parts = plt.violinplot(
    violin_data,
    positions=np.arange(1, len(bin_order) + 1),
    showmeans=False,
    showmedians=True,
    showextrema=True
)

# ASIF ranges from 0 to 1
plt.ylim(0, 1)

# Reference line at ASIF = 0.5
plt.axhline(
    0.5,
    linestyle="--",
    linewidth=1
)

plt.xticks(
    np.arange(1, len(bin_order) + 1),
    bin_order
)

plt.xlabel("Maradoner score")
plt.ylabel("ASIF")
plt.title("ASIF distribution across Maradoner score ranges")

plt.tight_layout()
plt.savefig(f"{output_dir}/ASIF_by_MARADONER_bin_violin.png", dpi=300, bbox_inches="tight")
plt.show()

# Data for each group
groups = {
    b: subset.loc[
        subset["Maradoner_bin"] == b,
        "ASIF_MAX"
    ].values
    for b in bin_order
}

# Remove empty groups
groups = {
    k: v for k, v in groups.items()
    if len(v) > 0
}

# --------------------------------------------------
# Overall Kruskal-Wallis test
# --------------------------------------------------

kw_stat, kw_p = kruskal(*groups.values())

report("Kruskal-Wallis test")
report(f"H = {kw_stat:.3f}")
report(f"p = {kw_p:.4g}")
report()


# --------------------------------------------------
# Pairwise Mann-Whitney U tests
# --------------------------------------------------

results = []

group_names = list(groups.keys())

for i in range(len(group_names)):
    for j in range(i + 1, len(group_names)):

        group1 = group_names[i]
        group2 = group_names[j]

        x = groups[group1]
        y = groups[group2]

        stat, p = mannwhitneyu(
            x,
            y,
            alternative="two-sided"
        )

        results.append({
            "Group 1": group1,
            "Group 2": group2,
            "n1": len(x),
            "n2": len(y),
            "U": stat,
            "p": p
        })

results_df = pd.DataFrame(results)

# --------------------------------------------------
# FDR correction
# --------------------------------------------------

results_df["p_adj"] = multipletests(
    results_df["p"],
    method="fdr_bh"
)[1]

results_df["Significant"] = results_df["p_adj"] < 0.05

report("Pairwise Mann-Whitney U tests (BH FDR)")
report(results_df.to_string())
report()

# --------------------------------------------------
# Chi^2 test
# --------------------------------------------------

# Categorize ASIF
subset["ASIF_category"] = pd.cut(
    subset["ASIF_MAX"],
    bins=[-np.inf, 0.2, 0.8, np.inf],
    labels=["Low (<0.2)", "Intermediate (0.2-0.8)", "High (>=0.8)"]
)

# Contingency table
contingency = pd.crosstab(
    subset["Maradoner_bin"],
    subset["ASIF_category"]
)

report("Chi-square test: MARADONER bin x ASIF category")
report(contingency.to_string())

chi2, p, dof, expected = chi2_contingency(contingency)

report(f"Chi-square = {chi2:.3f}")
report(f"Degrees of freedom = {dof}")
report(f"p-value = {p:.4g}")
report()

report("Mean Pearson r, ASIF vs MARADONER")

def print_mean_r(name, rs):
    # Genes with ASIF constant across tissues (e.g. 0 everywhere) give r = NaN
    rs = np.array(list(rs), dtype=float)
    report(f"{name}: mean r = {np.nanmean(rs):.3f} (n = {np.isfinite(rs).sum()} of {len(rs)} with a defined r)")


print_mean_r("All motif-gene pairs", (c["r"] for c in corrs.values()))

unique_motifs = motif_info.loc[motif_info["Cluster_Size"]<2, "Representative_Motif"].tolist()

# corrs is keyed by (motif, gene); single-gene motifs are named after their gene
unique_corrs = {
    motif.split(".")[0]: corrs[(motif, motif.split(".")[0])]["r"]
    for motif in unique_motifs
    if motif.split(".")[0] in common_genes and (motif, motif.split(".")[0]) in corrs
}

print_mean_r("Single-gene motifs", unique_corrs.values())


asif_DBD_df_common = asif_df.loc[pd.IndexSlice[:, common_genes], common_columns.keys()]
asif_DBD_df_common = asif_DBD_df_common.rename(columns=common_columns)

corrs_DBD = dict()
for gene in common_genes:
    mask_asif = asif_DBD_df_common.index.get_level_values("Gene Name").isin([gene])
    mask_maradoner = maradoner_df_common.index.get_level_values("GeneID").isin([gene])
    print(gene)
    x = asif_DBD_df_common.loc[mask_asif, :].to_numpy().ravel()
    y = maradoner_df_common.loc[mask_maradoner, :].mean(axis=0).to_numpy()

    # Remove NaN pairs
    valid = ~(pd.isna(x) | pd.isna(y))
    x = x[valid]
    y = y[valid]

    corr = pd.Series(x).corr(pd.Series(y))
    corrs_DBD[gene] = corr

    print(f"{gene}: {corr:.3f}")

    plt.figure(figsize=(5, 5))
    plt.scatter(x, y)
    plt.xlabel("ASIF")
    plt.ylabel("Maradoner (mean)")
    plt.title(f"{gene}\nPearson r = {corr:.3f}")
    plt.tight_layout()

    # Save plot
    plt.savefig(f"{output_dir}/corr_graphs_DBD/{gene}_scatter.png", dpi=300, bbox_inches="tight")

    plt.close()


print_mean_r("Genes with their own motif", corrs_DBD.values())

unique_motifs = motif_info.loc[motif_info["Cluster_Size"]<2, "Representative_Motif"].map(lambda x: x.split(".")[0]).tolist()

unique_corrs_DBD = {str(gene): corrs_DBD[gene] for gene in unique_motifs if gene in common_genes}

print_mean_r("Genes with their own single-gene motif", unique_corrs_DBD.values())

stats_file.close()
