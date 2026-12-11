
import pandas as pd
from pathlib import Path

# Paths
BASE_DIR = Path(__file__).resolve().parent.parent
NETWORK_FILES = {
    "Disease-gene network": BASE_DIR / "network_outputs/statistics/disease_gene_disease_statistics.csv",
    "Disease-symptom network": BASE_DIR / "network_outputs/statistics/disease_symptom_disease_statistics.csv"
}
OUTPUT_FILE = BASE_DIR / "network_outputs/statistics/important_diseases.txt"
DISEASE_METADATA = BASE_DIR / "network_outputs/disease_node_metadata.csv"

disease_metadata = pd.read_csv(DISEASE_METADATA)

# Mapping from disease ID to disease name
disease_names = dict(zip(disease_metadata["identifier"], disease_metadata["name"]))

TOP_N = 10
BOTTOM_N = 10

# Rank metric (high to low)
def format_section(df, metric, title, ascending=False):
    ranked = df.sort_values(metric, ascending=ascending).head(TOP_N)

    lines = [
        title,
        "-" * len(title),
        ranked[
            ["disease_name", "degree", "strength",
             "clustering", "weighted_clustering"]
        ].to_string(index=False, float_format=lambda x: f"{x:.4f}"),  # convert to text
        ""
    ]

    return "\n".join(lines)

# Will contain the important results, then write to separate file when done
report = []

for network_name, filepath in NETWORK_FILES.items():
    df = pd.read_csv(filepath)
    df["disease_name"] = df["disease_id"].map(disease_names)
    metric_columns = ["degree", "strength", "clustering", "weighted_clustering"]

    for col in metric_columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    report.append("-" * 75)  # spacer in report
    report.append(network_name.upper())
    report.append("-" * 75)  # spacer
    report.append(f"Number of diseases: {len(df)}")
    report.append("")

    # Highest degree
    report.append(format_section(df, "degree", "Top 10 diseases by degree"))

    # Highest strength
    report.append(format_section(df, "strength", "Top 10 diseases by strength"))

    # Highest clustering, excluding diseases with fewer than 2 neighbors
    connected = df[df["degree"] >= 2]
    report.append(format_section(connected, "clustering", "Top 10 diseases by clustering coefficient"))
    report.append(format_section(connected, "weighted_clustering", "Top 10 diseases by weighted clustering coefficient"))

    # Lowest degree
    report.append(format_section(df, "degree", "Bottom 10 diseases by degree", ascending=True))

    # Isolated diseases
    isolated = df[df["degree"] == 0]
    report.append("Isolated diseases (degree = 0)")
    report.append("-" * 35)

    if len(isolated) > 0:
        report.append(isolated["disease_name"].to_string(index=False))
    else:
        report.append("None")

    report.append("")

# Write everything to one text file
OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
OUTPUT_FILE.write_text("\n".join(report), encoding="utf-8")

print(f"Report saved to: {OUTPUT_FILE}")
