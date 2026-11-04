#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def grouped(rows: list[dict[str, str]], model: str) -> dict[str, list[dict[str, str]]]:
    result: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        if row["model"] == model:
            result[row["channel"]].append(row)
    for values in result.values():
        values.sort(key=lambda row: float(row["mass"]))
    return dict(result)


def plot_widths(rows: list[dict[str, str]], model: str, output: Path) -> None:
    data = grouped(rows, model)
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for channel, values in data.items():
        masses = [float(row["mass"]) for row in values]
        imported = [float(row["integrated"]) for row in values]
        analytic = [float(row["analytic"]) for row in values]
        positive = [(m, y) for m, y in zip(masses, imported) if y > 0.0]
        if positive:
            ax.plot(
                [item[0] for item in positive],
                [item[1] for item in positive],
                label=f"{channel} — MARTY/UFO",
            )
        positive_analytic = [(m, y) for m, y in zip(masses, analytic) if y > 0.0]
        if positive_analytic:
            ax.plot(
                [item[0] for item in positive_analytic],
                [item[1] for item in positive_analytic],
                linestyle="--",
                label=f"{channel} — analytic",
            )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Parent mass [GeV]")
    ax.set_ylabel("Partial width [GeV]")
    ax.set_title("Dark Photon partial widths" if model == "dark_photon" else "Heavy-neutrino partial widths")
    ax.legend(fontsize=8, ncol=2)
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(output)
    plt.close(fig)


def plot_relative_error(rows: list[dict[str, str]], output: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for model in ("dark_photon", "heavy_n"):
        for channel, values in grouped(rows, model).items():
            points = [
                (float(row["mass"]), float(row["relative_error"]))
                for row in values
                if float(row["integrated"]) > 0.0
            ]
            if not points:
                continue
            ax.plot(
                [item[0] for item in points],
                [max(item[1], 1.0e-18) for item in points],
                label=f"{model}:{channel}",
            )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Parent mass [GeV]")
    ax.set_ylabel(r"$|\Gamma_{\mathrm{UFO}}/\Gamma_{\mathrm{analytic}}-1|$")
    ax.set_title("Numerical-library validation residuals")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(output)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()

    rows = read_rows(args.csv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plot_widths(rows, "dark_photon", args.output_dir / "dark_photon_widths.pdf")
    plot_widths(rows, "heavy_n", args.output_dir / "heavy_n_widths.pdf")
    plot_relative_error(rows, args.output_dir / "width_validation_residuals.pdf")
    print(f"Wrote validation plots to {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
