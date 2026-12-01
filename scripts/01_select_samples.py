import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

INPUT = ROOT / "metadata/master_samples.tsv"
OUTPUT = ROOT / "metadata/pilot_samples.tsv"

celiac = [
    "012", "014", "042", "043", "046",
    "060", "064", "065", "068", "069"
]

healthy = [
    "001", "002", "007", "008", "010",
    "022", "023", "027", "054", "055"
]

with INPUT.open() as f:
    reader = csv.DictReader(f, delimiter="\t")
    columns = reader.fieldnames
    rows = list(reader)

selected = []

for group, subjects, timepoints in [
    ("Celiac", celiac, ["V2", "V4"]),
    ("Healthy", healthy, ["V2"])
]:
    print(f"\n{group}:")

    for sid in subjects:
        for tp in timepoints:
            matches = [
                r for r in rows
                if r["subject"].strip() == f"MARCO {sid}"
                and r["timepoint"].strip().upper() == tp
            ]

            if len(matches) != 1:
                raise ValueError(
                    f"MARCO {sid} {tp}: "
                    f"found {len(matches)} matching runs"
                )

            row = matches[0]
            selected.append(row)

            depth = float(row["seq_Gbp"])
            warning = " [LOW DEPTH]" if depth < 3 else ""

            print(
                f"MARCO {sid}  {tp}  {row['run']}  "
                f"{depth:.2f} Gbp  "
                f"{row['fastq_GB']} GB{warning}"
            )

assert len(selected) == 30
assert len({r["run"] for r in selected}) == 30

with OUTPUT.open("w") as f:
    writer = csv.DictWriter(
        f, fieldnames=columns, delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(selected)

total = sum(float(r["fastq_GB"]) for r in selected)

print(f"\nSelected samples: {len(selected)}")
print(f"Total compressed FASTQ: {total:.2f} GB")
print(f"Saved to: {OUTPUT}")
