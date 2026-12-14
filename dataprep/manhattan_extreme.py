"""Show all matched effects, including samples without a usable robust scale."""
import argparse
import os
from pathlib import Path

if __package__:
    from .robust import analyze, figure, write_csv
else:
    from robust import analyze, figure, write_csv


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data_dir", type=Path)
    parser.add_argument("-o", "--output_dir", type=Path)
    parser.add_argument("--energy-type", required=True, choices=["Energy","EnergyLeft","EnergyRight"])
    parser.add_argument("--fdr-alpha", type=float, help="Compatibility only. No tests on Z.")
    parser.add_argument("--no-png", action="store_true")
    parser.add_argument("--no-recurse", action="store_true")
    args = parser.parse_args()
    output = args.output_dir or args.data_dir
    output.mkdir(parents=True, exist_ok=True)
    pattern = "*_master_data.json" if args.no_recurse else "**/*_master_data.json"
    groups = list(analyze(sorted(args.data_dir.glob(pattern)), args.energy_type))
    sites = [s["snp"] for s, _ in groups]
    if not groups:
        parser.error("No matched pairs")
    fig = figure(groups, args.energy_type, sites=None not in sites and len(set(sites)) == len(sites))
    base = output / f"{args.energy_type}_manhattan"
    fig.write_html(base.with_suffix(".html"), include_plotlyjs=os.environ.get("MITO_PLOTLY_JS", True))
    write_csv(output / f"{args.energy_type}_data.csv", [r for _, rows in groups for r in rows])
    if not args.no_png:
        fig.write_image(base.with_suffix(".png"))


if __name__ == "__main__":
    main()
