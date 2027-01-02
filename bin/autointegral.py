#!/usr/bin/env python3
"""Run all supported IAEA experimental benchmarks applicable to an evaluation."""

import argparse
import copy
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import fns_decayheat as fns
from datetime import datetime, timezone

REPO = "open-benchmarks"
URL = "https://github.com/IAEA-NDS/open-benchmarks.git"
FIELDS = (
    "benchmark", "run", "openmc_version", "openmc_directory",
    "input_form", "input_files", "experiment_directory",
    "experimental_files", "status",
)
OKTAVIAN_MATERIALS = {symbol: symbol for symbol in
                      ("Al", "Co", "Cr", "Cu", "Mn", "Mo", "Si", "Ti", "W", "Zr")}
OKTAVIAN_MATERIALS.update({"Li": "LiF", "F": "LiF"})


def git(repo, *args):
    return subprocess.check_output(
        ["git", "-C", str(repo), *args], text=True,
        stderr=subprocess.PIPE,
    ).strip()


def repository(benchmarks):
    """Accept the parent directory or the IAEA checkout itself."""
    path = benchmarks.expanduser().resolve()
    repo = path if (path / "jade_open_benchmarks").is_dir() else path / REPO
    if not (repo / ".git").exists():
        raise FileNotFoundError(f"IAEA benchmark Git checkout not found: {repo}")
    if Path(git(repo, "rev-parse", "--show-toplevel")).resolve() != repo.resolve():
        raise ValueError(f"Not an independent benchmark checkout: {repo}")
    revision = git(repo, "rev-parse", "--verify", "HEAD")
    state = "modified" if git(repo, "status", "--porcelain") else "clean"
    source = repo / "jade_open_benchmarks"
    inputs = source / "inputs"
    experiments = source / "exp_results"
    for directory in (inputs, experiments):
        if not directory.is_dir():
            raise FileNotFoundError(f"Expected benchmark directory missing: {directory}")
    return repo, revision, state, inputs, experiments


def metadata(benchmark):
    for name in ("benchmark_metadata.json", "benchmark_metada.json"):
        path = benchmark / name
        if path.is_file():
            try:
                data = json.loads(path.read_text(encoding="utf-8"))
                version = data.get("version", {})
                return str(version.get("openmc", "")) if isinstance(version, dict) else ""
            except (OSError, ValueError, AttributeError) as exc:
                print(f"AUTOINTEGRAL warning: invalid metadata {path}: {exc}", file=sys.stderr)
    return ""


def files_below(directory):
    if not directory.is_dir():
        return []
    return sorted(p for p in directory.rglob("*")
                  if p.is_file() and not p.is_symlink())


def relative_files(directory, files):
    return ";".join(str(path.relative_to(directory)) for path in files)


def input_form(files, directory):
    names = {path.name for path in files if path.parent == directory}
    if "model.xml" in names:
        return "model.xml"
    if {"materials.xml", "geometry.xml", "settings.xml"} <= names:
        return "separate XML"
    if any(path.suffix.lower() == ".py" for path in files):
        return "Python/template"
    return "other/template"


def catalogue(repo, inputs, experiments):
    """Find OpenMC inputs and same-name experimental directories.

    A matching directory is a candidate only; the observable, units,
    geometry, source, nuclide relevance and data pairing are not inferred.
    """
    rows = []
    for benchmark in sorted(p for p in inputs.iterdir() if p.is_dir()):
        version = metadata(benchmark)
        experimental = experiments / benchmark.name
        experimental_files = files_below(experimental)
        for directory in sorted(p for p in benchmark.rglob("openmc")
                                if p.is_dir() and not p.is_symlink()):
            files = files_below(directory)
            if not files:
                state = "EMPTY_INPUT"
            elif experimental_files:
                state = "CANDIDATE"
            else:
                state = "NO_MATCHING_EXPERIMENT_DIRECTORY"
            rows.append((
                benchmark.name, str(directory.parent.relative_to(benchmark)),
                version, str(directory.relative_to(repo)),
                input_form(files, directory), relative_files(directory, files),
                str(experimental.relative_to(repo)) if experimental.is_dir() else "",
                str(len(experimental_files)), state,
            ))
    for case in fns.discover(inputs, experiments):
        directory = case.deck.parent
        rows.append(("FNS-DecayHeat", case.name, "", str(directory.relative_to(repo)),
                     "CoNDERC prescribed flux", relative_files(directory, [case.deck, case.spectrum]),
                     str(case.experiment.parent.relative_to(repo)),
                     str(int(case.experiment.is_file())),
                     "CANDIDATE" if all(p.is_file() for p in (case.deck,case.spectrum,case.experiment))
                     else "MISSING_FNS_SOURCE"))
    return rows


def checksum(filename):
    digest = hashlib.sha256()
    with filename.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_status(directory, state, detail):
    (directory / "status.txt").write_text(
        f"STATUS: {state}\n{detail}\n", encoding="utf-8")


def write_catalogue(stream, rows):
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows(rows)


def main():
    home = Path(os.environ.get("AUTOTALYS_HOME", Path.home() / "autotalys"))
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("-check", action="store_true", help="check the IAEA checkout")
    modes.add_argument("-list", action="store_true", help="list supported benchmark input candidates as TSV")
    parser.add_argument("-file", type=Path, help="new ENDF evaluation")
    parser.add_argument("-element")
    parser.add_argument("-mass", type=int)
    parser.add_argument("-benchmarks", type=Path,
                        default=os.environ.get("BENCHMARKS_DIR", home / "benchmarks"))
    parser.add_argument("-outdir", type=Path, default="integral")
    parser.add_argument("-libraries", type=Path, default=os.environ.get("LIBRARIES_DIR", Path.home() / "libraries"))
    parser.add_argument("-cache-dir", type=Path)
    parser.add_argument("-photon-xs", type=Path,
                        default=os.environ.get("OPENMC_CROSS_SECTIONS") or
                        Path.home() / "libraries.all/photoatomic/endfb8.1/cross_sections.xml")
    parser.add_argument("-baseline-library", default="tendl.2025")
    parser.add_argument("-family", choices=("all", "oktavian", "fns"), default="all",
                        help="Default all applicable supported benchmark families")
    parser.add_argument("-fns-chain", type=Path, help="Complete fixed OpenMC decay chain XML")
    parser.add_argument("-fns-baseline", default=os.environ.get("AUTOINTEGRAL_FNS_BASELINE", "tendl.2025"),
                        help="Fixed background activation library for other sample isotopes")
    parser.add_argument("-baseline-file", action="append", default=[], metavar="NUCLIDE=ENDF",
                        help="Override one fixed isotope with a specific ENDF file; repeat as needed")
    parser.add_argument("-njoybin", default="njoy")
    parser.add_argument("-temperature", type=float, default=293.6)
    parser.add_argument("-particles", type=int, default=os.environ.get("AUTOINTEGRAL_PARTICLES"))
    parser.add_argument("-batches", type=int, default=os.environ.get("AUTOINTEGRAL_BATCHES"))
    parser.add_argument("-threads", type=int, default=4)
    parser.add_argument("-seed", type=int, default=12345)
    parser.add_argument("-stage", choices=("auto", "test", "full"), default="auto")
    args = parser.parse_args()
    prepare = not (args.check or args.list)
    if prepare:
        if args.stage in ("auto", "full") and args.file is None:
            parser.error("Supply -file for the NEW evaluation")
        if args.file is not None and (not args.file.expanduser().is_file() or
                                      args.file.expanduser().stat().st_size == 0):
            parser.error("-file must name a nonempty ENDF evaluation")
        if args.file is not None:
            args.file = args.file.expanduser().resolve()
        args.element = (args.element or "").capitalize()
        if args.element not in fns.Z or args.mass is None or args.mass < 1:
            parser.error("Supply a valid -element and positive -mass")
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.fns_baseline) or args.fns_baseline == "all":
            parser.error("Invalid -fns-baseline library")
        args.nuclide = f"{args.element}{args.mass}"
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.baseline_library) or args.baseline_library == "all":
            parser.error("-baseline-library must name one library, such as endfb8.1 or tendl.2025")
        baseline_files = {}
        for item in args.baseline_file:
            nuclide, separator, filename = item.partition("=")
            if not separator or not re.fullmatch(r"[A-Z][a-z]?[1-9][0-9]*", nuclide) or not filename:
                parser.error(f"Invalid -baseline-file {item!r}; use NUCLIDE=ENDF")
            if nuclide == args.nuclide:
                parser.error(f"Use -file to change the target {args.nuclide} evaluation")
            if nuclide in baseline_files:
                parser.error(f"Duplicate -baseline-file for {nuclide}")
            path = Path(filename).expanduser().resolve()
            if not path.is_file() or path.stat().st_size == 0:
                parser.error(f"Baseline ENDF file is missing or empty: {path}")
            baseline_files[nuclide] = path
        args.baseline_files = baseline_files
        args.particles = args.particles or (1000 if args.stage == "test" else 20000)
        args.batches = args.batches or (2 if args.stage == "test" else 10)
        if min(args.particles, args.batches, args.threads) < 1 or args.temperature <= 0:
            parser.error("Particles, batches, threads and temperature must be positive")
        if args.family == "oktavian" and args.stage in ("auto", "full") and args.particles * args.batches < 20000:
            parser.error("Full stage requires at least 20,000 histories")
        args.outdir = args.outdir.expanduser().resolve()
        args.outdir.mkdir(parents=True, exist_ok=True)
        write_status(args.outdir, "RUNNING", f"Selecting IAEA integral benchmarks for {args.nuclide}")

    try:
        repo, revision, state, inputs, experiments = repository(args.benchmarks)
        rows = catalogue(repo, inputs, experiments)
        candidates = sum(row[-1] == "CANDIDATE" for row in rows)
        if state != "clean":
            print(f"AUTOINTEGRAL warning: modified benchmark checkout: {repo}", file=sys.stderr)
        if args.check:
            print(f"AUTOINTEGRAL: IAEA repository available: {repo}")
            print(f"Revision: {revision}")
            print(f"Benchmark input directories: {len(rows)}; candidates with experimental files: {candidates}")
            print(f"FNS prescribed-flux cases: {sum(row[0] == 'FNS-DecayHeat' for row in rows)}")
            return 0
        if args.list:
            write_catalogue(sys.stdout, rows)
            return 0

        with (args.outdir / "benchmark_sources.tsv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("repository", "upstream_url", "commit", "checkout_state", "local_path"))
            writer.writerow((REPO, URL, revision, state, str(repo)))
        with (args.outdir / "benchmark_catalogue.tsv").open("w", newline="", encoding="utf-8") as stream:
            write_catalogue(stream, rows)
        if args.file:
            (args.outdir / "evaluation.txt").write_text(
                f"Particle: neutron\nElement: {args.element}\nMass: {args.mass}\n"
                f"ENDF file: {args.file}\nSHA256: {checksum(args.file)}\n"
                f"Prepared UTC: {datetime.now(timezone.utc).isoformat()}\n",
                encoding="utf-8")
        if args.photon_xs is not None:
            args.photon_xs = args.photon_xs.expanduser().resolve()
        args.libraries = args.libraries.expanduser().resolve()
        if args.cache_dir:
            args.cache_dir = args.cache_dir.expanduser().resolve()
        summary = []
        def run_case(family, name, directory, runner):
            directory.mkdir(parents=True, exist_ok=True)
            write_status(directory, "RUNNING", name)
            print(f"AUTOINTEGRAL: START {family}/{name}", flush=True)
            try:
                status, detail = runner()
            except Exception as exc:
                status, detail = "FAILED", str(exc)
            write_status(directory, status, detail)
            summary.append((family, name, status, detail, str(directory)))
            print(f"AUTOINTEGRAL: {status} {family}/{name}: {detail}", flush=True)

        if args.family in ("all", "oktavian") and args.element in OKTAVIAN_MATERIALS:
            name = f"Oktavian_{OKTAVIAN_MATERIALS[args.element]}"
            directory = args.outdir / name
            def run_oktavian():
                from oktavian import execute, cards, composition
                oa = copy.copy(args)
                oa.benchmark_name = name
                deck = cards(inputs / "Oktavian" / name / "mcnp" / f"{name}.i")
                _, target = composition(deck["m1"])
                if args.nuclide not in {n for n,_ in target}:
                    return "NOT_APPLICABLE", "Isotope not in OKTAVIAN sample"
                _, other = composition(deck["m2"])
                used = {n for n,_ in target+other} - {args.nuclide}
                oa.baseline_files = {n:p for n,p in args.baseline_files.items() if n in used}
                if args.stage in ("auto", "full") and args.particles * args.batches < 20000:
                    raise ValueError("Full OKTAVIAN stage requires at least 20,000 histories")
                if oa.stage == "auto":
                    test_args = copy.copy(oa)
                    test_args.stage = "test"
                    test_args.particles = 1000
                    test_args.batches = 2
                    test_dir = directory / "low_statistics"
                    execute(test_args, repo, test_dir)
                    with (test_dir / "neutron_comparison.csv").open(newline="") as stream:
                        source_peak = [float(row["C_over_E"]) for row in csv.DictReader(stream)
                                       if row["evaluation"] == "NEW" and
                                       14.0 <= float(row["upper_MeV"]) <= 16.0]
                    if not any(math.isfinite(value) and value > 0 for value in source_peak):
                        raise ValueError("Low-statistics neutron source peak has no positive finite C/E")
                    oa.stage = "full"
                result = execute(oa, repo, directory)
                status = "PARTIAL" if result.get("failed") else "COMPLETED"
                return status, f"Stage {oa.stage}; {len(result['runs'])} successful evaluations"
            run_case("Oktavian", name, directory, run_oktavian)

        if args.family in ("all", "fns"):
            fns_cases = list(fns.discover(inputs, experiments))
            if not fns_cases:
                detail = "No imported CoNDERC FNS cases; check install_fns.py and fns.zip"
                print(f"AUTOINTEGRAL warning: {detail}", file=sys.stderr)
                summary.append(("FNS-DecayHeat", "-", "UNREADABLE_INPUT", detail, ""))
            for case in fns_cases:
                try:
                    _, composition, _, _, _ = fns.read_deck(case.deck)
                except Exception as exc:
                    print(f"AUTOINTEGRAL FNS catalogue warning: {case.name}: {exc}", file=sys.stderr)
                    summary.append(("FNS-DecayHeat", case.name, "UNREADABLE_INPUT", str(exc), ""))
                    continue
                # Select only the principal element of the FNS sample.
                if composition.get(args.element, 0) <= 0:
                    continue

                if composition[args.element] < max(composition.values()):
                    continue
                # Check actual natural isotopic composition in the calculation
                # environment. List/check use no external Python dependencies.
                def run_fns():
                    result = fns.execute(args, case, args.outdir / "FNS-DecayHeat" / case.name)
                    return result["status"], result["detail"]
                run_case("FNS-DecayHeat", case.name, args.outdir / "FNS-DecayHeat" / case.name, run_fns)

        with (args.outdir / "benchmark_summary.tsv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("family","case","status","detail","output"))
            writer.writerows(summary)
        failed = sum(row[2] == "FAILED" for row in summary)
        ok = sum(row[2] in ("COMPLETED","PARTIAL") for row in summary)
        incomplete = sum(row[2] in ("PARTIAL","UNREADABLE_INPUT") for row in summary)
        status = ("PARTIAL" if ok and (failed or incomplete) else
                  "FAILED" if failed else "COMPLETED" if ok else
                  "PARTIAL" if incomplete else "NO_APPLICABLE_BENCHMARK")
        write_status(args.outdir, status,
                     f"Successful cases: {ok}; failed: {failed}; incomplete: {incomplete}\n"
                     f"Results: {args.outdir / 'benchmark_summary.tsv'}")
        return 1 if failed else 0
    except Exception as exc:
        if prepare:
            write_status(args.outdir, "FAILED", str(exc))
        print(f"AUTOINTEGRAL error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
