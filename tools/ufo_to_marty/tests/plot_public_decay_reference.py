#!/usr/bin/env python3
"""Plot MARTY/UFO-decays.py default-point comparisons by public model."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def read_rows(path: Path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def label(row):
    return f"{row['parent']}→{row['first']} {row['second']}"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()

    import matplotlib.pyplot as plt

    groups = defaultdict(list)
    for row in read_rows(args.input):
        groups[row["model"]].append(row)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for model, rows in groups.items():
        labels = [label(row) for row in rows]
        imported = [float(row["integrated"]) for row in rows]
        reference = [float(row["reference"]) for row in rows]
        errors = [max(float(row["relative_error"]), 1.0e-18) for row in rows]
        statuses = [row.get("status", "") for row in rows]
        positions = list(range(len(rows)))

        # Draw the reference as a bar and MARTY as a marker at exactly the same
        # x coordinate.  The previous side-by-side bars visually looked
        # separated even for 1e-15-level agreement, notably in W decays.
        fig, ax = plt.subplots(figsize=(max(7.0, 1.55 * len(rows)), 4.8))
        ax.bar(
            positions,
            reference,
            width=0.58,
            alpha=0.45,
            label="UFO decays.py",
        )
        ax.scatter(
            positions,
            imported,
            marker="x",
            s=85,
            linewidths=2.0,
            label="MARTY imported",
            zorder=3,
        )
        ax.set_yscale("log")
        ax.set_ylabel("Partial width [GeV]")
        ax.set_title(model.replace("_", " "))
        ax.set_xticks(positions, labels, rotation=30, ha="right")

        for x, imported_value, reference_value, status in zip(
            positions,
            imported,
            reference,
            statuses,
        ):
            if reference_value <= 0.0:
                continue
            ratio = imported_value / reference_value
            if status == "FAIL" or abs(ratio - 1.0) > 2.0e-7:
                ax.annotate(
                    f"×{ratio:.3g}",
                    (x, max(imported_value, reference_value)),
                    xytext=(0, 7),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=9,
                )

        ax.legend()
        fig.tight_layout()
        fig.savefig(args.output_dir / f"{model}_widths.pdf")
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(max(7.0, 1.55 * len(rows)), 4.2))
        ax.bar(positions, errors)
        ax.set_yscale("log")
        ax.set_ylabel("Relative difference")
        ax.set_title(model.replace("_", " ") + " — MARTY vs UFO decays.py")
        ax.set_xticks(positions, labels, rotation=30, ha="right")
        ax.axhline(2.0e-7, linestyle="--", label="CTest tolerance")
        for x, error in zip(positions, errors):
            ax.annotate(
                f"{error:.2e}",
                (x, error),
                xytext=(0, 5),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=8,
                rotation=20,
            )
        ax.legend()
        fig.tight_layout()
        fig.savefig(args.output_dir / f"{model}_relative_errors.pdf")
        plt.close(fig)

    print(f"Wrote {2 * len(groups)} public-decay comparison plots to {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
