"""Standalone commands and convenience entry point for the parent checkout."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command")
    for name in ("full", "generate"):
        cmd = sub.add_parser(name)
        cmd.add_argument("--region", choices=("Short_Test", "Full"), default="Short_Test")
        if name == "full":
            cmd.add_argument("--input", type=Path, default=ROOT / "fastas")
            cmd.add_argument("--engine", choices=("native", "docker"), default="native")
        else:
            source = cmd.add_mutually_exclusive_group()
            source.add_argument("--csv", type=Path)
            source.add_argument("--excel", type=Path)
            cmd.add_argument("--synonymous-only", action="store_true", help="Require unchanged amino acid in every overlapping CDS")
            cmd.add_argument("--fdr", type=float)
            cmd.add_argument("--positions")
            cmd.add_argument("--trait")
            cmd.add_argument("--interval", help="Inclusive chrM:start-end filter")
            cmd.add_argument("--exclude-snps", default="", help="Comma-separated substitutions, e.g. 73A>G")
            cmd.add_argument("--output", type=Path, required=True)
            cmd.add_argument("--run-id", type=int, default=1)
    sub.add_parser("report").add_argument("run", type=Path)
    analyze = sub.add_parser("analyze")
    analyze.add_argument("data_dir", type=Path)
    analyze.add_argument("-r", "--ref_data_dir")
    analyze.add_argument("-o", "--analysis-output-dir")
    analyze.add_argument("--summary-only", action="store_true")
    args = parser.parse_args()
    if args.command is None:
        parser.print_help()
        return
    if args.command == "report":
        from dataprep.report import report
        report(args.run)
    elif args.command == "generate":
        from dataprep.mt_builder import generate_csv
        import re
        bounds = None
        if args.interval:
            hit = re.fullmatch(r"chrM:(\d+)-(\d+)", args.interval)
            if not hit or not 1 <= int(hit[1]) <= int(hit[2]) <= 16569:
                parser.error("Expected chrM:start-end within 1..16569")
            bounds = (int(hit[1]), int(hit[2]))
        exclude = {item.strip().upper() for item in args.exclude_snps.split(",") if item.strip()}
        if any(not re.fullmatch(r"[1-9]\d*[ACGT]>[ACGT]", x) for x in exclude):
            parser.error("Expected substitutions such as 73A>G")
        if args.positions and not re.fullmatch(r"\d+(?:, *\d+)*", args.positions):
            parser.error("Expected comma-separated integer positions")
        if args.run_id < 0:
            parser.error("Run ID must be nonnegative")
        if args.excel:
            from tempfile import TemporaryDirectory
            from dataprep.mt_builder import csv_constructor
            if args.fdr is None or not 0 < args.fdr <= 1:
                parser.error("--excel requires an explicit --fdr in (0, 1]")
            with TemporaryDirectory() as temp:
                csv_path = Path(temp) / "selected.csv"
                data = csv_constructor(args.excel, csv_path, position_filter=args.positions,
                                       trait_filter=args.trait, fdr_threshold=args.fdr)
                if data.empty:
                    parser.error("No variants selected from workbook")
                generate_csv(csv_path, args.output, args.region, args.run_id, bounds, exclude, synonymous_only=args.synonymous_only)
        else:
            if any(x is not None for x in (args.fdr, args.positions, args.trait)):
                parser.error("Filters require --excel")
            generate_csv(args.csv or ROOT / "snv_csv/snvs.csv", args.output, args.region, args.run_id, bounds, exclude, synonymous_only=args.synonymous_only, unordered=args.csv is None)
    elif args.command == "full":
        wrapper = ROOT.parent / "pipeline.py"
        if not wrapper.is_file():
            parser.error("full requires the parent mitofragility_pipeline checkout")
        subprocess.run([sys.executable, str(wrapper), "--input", str(args.input),
                        "--region", args.region, "--engine", args.engine], check=True)
    else:
        files = list(args.data_dir.rglob("*_master_data.json"))
        if not files:
            parser.error("No *_master_data.json in input directory")
        if args.summary_only:
            from dataprep.data_loader import extract_energy_data_from_master_json
            for path in files:
                data = extract_energy_data_from_master_json(str(path))
                if not data:
                    raise ValueError(f"No valid energies in {path}")
                print(path, {key: len(value["ref"]) for key, value in data.items()})
            return
        command = [sys.executable, "-m", "dataprep.main", str(args.data_dir.resolve())]
        for flag, value in (("-r", args.ref_data_dir), ("-o", args.analysis_output_dir)):
            if value:
                command.extend([flag, str(Path(value).resolve())])
        subprocess.run(command, cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
