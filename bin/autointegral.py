#!/usr/bin/env python3
"""AUTOTALYS experimental integral validation (first adapter: OKTAVIAN-Al).

Run through the autointegral Conda launcher, like autoopenmc. No upstream
benchmark source or reference library is modified. Only the Al27 neutron
evaluation is replaced in the second calculation.
"""

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import traceback
import xml.etree.ElementTree as ET

REPOSITORIES = {
    "open-benchmarks": "https://github.com/IAEA-NDS/open-benchmarks.git",
    "openmc_fusion_benchmarks": "https://github.com/eepeterson/openmc_fusion_benchmarks.git",
    "openmc_validation": "https://github.com/openmc-dev/validation.git",
    "mit_benchmarks": "https://github.com/mit-crpg/benchmarks.git",
}
CATALOGUE = {"Al27": ("oktavian_al",)}
SOURCE_NOTE = (
    "OFB OKTAVIAN-Al adapter: interpret the single full-angle bin [0,360] "
    "as isotropic and the near-unit-sum source histogram weights as "
    "integrated bin probabilities; divide by bin widths and normalize. "
    "This avoids the current OFB angle conversion and histogram-density "
    "issues; verify the interpretation against the benchmark documentation."
)


def checksum(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


def status(outdir, state, detail):
    (outdir / "status.txt").write_text(f"STATUS: {state}\n{detail}\n")


def repositories(root):
    rows = []
    for name, url in REPOSITORIES.items():
        path = root / name
        if not (path / ".git").exists():
            raise FileNotFoundError(f"Missing Git checkout: {path}")
        def git(*args):
            return subprocess.check_output(
                ["git", "-C", str(path), *args], text=True
            ).strip()
        revision = git("rev-parse", "--verify", "HEAD")
        dirty = bool(git("status", "--porcelain"))
        rows.append((name, url, revision, "modified" if dirty else "clean", str(path)))
    return rows


def ofb_environment(benchmarks):
    import openmc
    import openmc_fusion_benchmarks as ofb
    import yaml

    checkout = (benchmarks / "openmc_fusion_benchmarks").resolve()
    package = Path(ofb.__file__).resolve().parent
    if not package.is_relative_to(checkout / "src"):
        raise RuntimeError(
            f"OFB was imported from {package}, not the selected checkout. "
            f"Install it in the OpenMC environment with pip install -e {checkout}"
        )
    spec_path = package / "benchmarks/oktavian_al/specifications.yaml"
    spec = yaml.safe_load(spec_path.read_text())
    cad = checkout / "lfs/benchmarks" / spec["geometry"]["cad_file"]
    if not cad.is_file() or cad.stat().st_size == 0:
        raise FileNotFoundError(f"Missing OFB CAD asset: {cad}")
    with cad.open("rb") as stream:
        if stream.read(128).startswith(b"version https://git-lfs.github.com/spec/v1"):
            raise RuntimeError(f"Git LFS pointer, not actual CAD geometry: {cad}")

    experiment = ofb.BenchmarkResults.from_database(
        benchmark="oktavian_al", filename="experiment.h5")
    if "neutron_leakage" not in experiment.tallies:
        raise ValueError("OFB experimental database has no neutron_leakage tally")
    return openmc, ofb, spec, spec_path, cad, experiment


def read_index(filename):
    """Read an OpenMC XML index with absolute paths; never change the input."""
    filename = Path(filename).expanduser().resolve(strict=True)
    root = ET.parse(filename).getroot()
    if root.tag != "cross_sections":
        raise ValueError(f"Not an OpenMC cross-section index: {filename}")
    directory = Path(root.findtext("directory") or ".").expanduser()
    if not directory.is_absolute():
        directory = filename.parent / directory
    entries = {}
    for entry in root.findall("library"):
        kind = entry.attrib["type"]
        path = (directory / Path(entry.attrib["path"]).expanduser()).resolve()
        for material in entry.attrib["materials"].split():
            key = (kind, material)
            if key in entries and entries[key] != path:
                raise ValueError(f"Ambiguous {key} entry in {filename}")
            entries[key] = path
    return entries


def write_index(path, entries):
    """Write a private index with one validated entry per benchmark material."""
    root = ET.Element("cross_sections")
    groups = {}
    for (kind, material), filename in sorted(entries.items()):
        if not filename.is_file():
            raise FileNotFoundError(f"Missing {kind} HDF5 for {material}: {filename}")
        groups.setdefault((kind, filename), []).append(material)
    for (kind, filename), materials in groups.items():
        ET.SubElement(root, "library", type=kind, path=str(filename),
                      materials=" ".join(materials))
    tree = ET.ElementTree(root)
    ET.indent(tree, space="  ")
    tree.write(path, encoding="utf-8", xml_declaration=True)


def required_data(spec):
    """Extract the exact nuclides from the explicit OFB Al benchmark materials."""
    nuclides = set()
    for material in spec["materials"]:
        composition = material["composition"]
        if composition["composition_type"] != "nuclide":
            raise ValueError("This adapter requires explicit nuclide compositions")
        nuclides.update(composition["data"])
    elements = set()
    for nuclide in nuclides:
        match = re.fullmatch(r"([A-Z][a-z]?)([0-9]+)", nuclide)
        if not match:
            raise ValueError(f"Unsupported nuclide in OFB specification: {nuclide}")
        elements.add(match[1])
    return sorted(nuclides), sorted(elements)


def process_file(label, path, cache, nuclide, njoy, temperature):
    # Reuse the existing AUTOTALYS processing implementation and its hash cache.
    from autoopenmc import process_endf
    index, _ = process_endf(label, path, cache, nuclide, njoy, temperature)
    return read_index(index)[("neutron", nuclide)]


def nuclear_data(args, spec, run_dir, outdir):
    nuclides, elements = required_data(spec)
    if "Al27" not in nuclides:
        raise ValueError("OFB specification no longer contains Al27")
    cache = args.cache_dir or outdir.parent / "openmc/cache"
    cache.mkdir(parents=True, exist_ok=True)
    njoy = shutil.which(args.njoybin)
    if not njoy:
        raise FileNotFoundError(f"NJOY executable not found: {args.njoybin}")

    reference = {}
    provenance = {}
    supplied = read_index(args.reference_xs) if args.reference_xs else {}
    if args.reference_xs:
        for nuclide in nuclides:
            key = ("neutron", nuclide)
            if key not in supplied:
                raise ValueError(f"Reference index has no neutron data for {nuclide}")
            reference[key] = supplied[key]
    else:
        # AUTOTALYS already stores reference evaluations in this layout.
        sources = {}
        for nuclide in nuclides:
            match = re.fullmatch(r"([A-Z][a-z]?)([0-9]+)", nuclide)
            isotope = f"{match[1]}{int(match[2]):03d}"
            filename = (args.libraries / "n" / isotope / args.reference /
                        "files" / f"n-{isotope}.{args.reference}")
            sources[nuclide] = filename
        missing = [str(p) for p in sources.values() if not p.is_file()]
        if missing:
            raise FileNotFoundError(
                "Missing reference ENDF files; install them or set "
                "AUTOINTEGRAL_REFERENCE_XS to a complete OpenMC index:\n"
                + "\n".join(missing))
        for nuclide, filename in sources.items():
            reference[("neutron", nuclide)] = process_file(
                args.reference, filename, cache, nuclide, njoy, args.temperature)
            provenance[nuclide] = {"endf": str(filename), "sha256": checksum(filename)}

    if spec["settings"]["photon_transport"]:
        # Keep photon transport as specified by OFB. The same photoatomic data
        # are used for both calculations.
        default_photo = args.libraries / "photoatomic/endfb8.1/cross_sections.xml"
        photo_index = args.photon_xs
        if photo_index:
            photons = read_index(photo_index)
        elif all(("photon", el) in supplied for el in elements):
            photons = supplied
        else:
            photons = read_index(default_photo)
        for el in elements:
            key = ("photon", el)
            if key not in photons:
                raise ValueError(f"Photoatomic data for {el} missing in selected index")
            reference[key] = photons[key]

    new = reference.copy()
    new[("neutron", "Al27")] = process_file(
        "new_tendl", args.file, cache, "Al27", njoy, args.temperature)
    if new[("neutron", "Al27")] == reference[("neutron", "Al27")]:
        raise ValueError("NEW and reference Al27 unexpectedly point to the same file")
    reference_xml = run_dir / "reference_cross_sections.xml"
    new_xml = run_dir / "new_cross_sections.xml"
    write_index(reference_xml, reference)
    write_index(new_xml, new)
    changes = [f"{k[0]}:{k[1]}" for k in reference if reference[k] != new[k]]
    if changes != ["neutron:Al27"]:
        raise RuntimeError(f"Unexpected library differences: {changes}")
    write_json(run_dir / "nuclear_data.json", {
        "reference": args.reference if not args.reference_xs else str(args.reference_xs),
        "njoy": njoy, "temperature_K": args.temperature,
        "reference_endf": provenance,
        "new_endf_sha256": checksum(args.file),
        "reference_entries": {f"{k[0]}:{k[1]}": str(v) for k, v in reference.items()},
        "new_Al27": str(new[("neutron", "Al27")]),
        "reference_Al27_hdf5_sha256": checksum(reference[("neutron", "Al27")]),
        "new_Al27_hdf5_sha256": checksum(new[("neutron", "Al27")]),
        "changed_entries": changes,
    })
    return reference_xml, new_xml


def build_source(openmc, spec):
    """Explicit, narrow source adapter; fail if the upstream definition changes."""
    import numpy as np
    sources = spec["sources"]
    if len(sources) != 1:
        raise ValueError("Expected exactly one OKTAVIAN-Al source")
    source = sources[0]
    dist = source["angular_energy_distribution"]
    energy = dist["energy"]
    if (source["particle"] != "neutron" or
            source["spatial_distribution"]["type"] != "point" or
            dist["angle"]["units"] != "degrees" or
            dist["angle"]["bins"] != [0.0, 360.0] or
            dist["strength"]["data"] != [1.0] or
            energy["units"] != "eV" or energy["interpolation"] != "histogram"):
        raise ValueError("OFB source definition changed; review the adapter")
    edges = np.asarray(energy["values"], dtype=float)
    weights = np.asarray(dist["weights"], dtype=float)
    if (weights.shape != (1, len(edges)) or not np.all(np.isfinite(edges)) or
            not np.all(np.isfinite(weights)) or np.any(weights < 0) or
            np.any(np.diff(edges) <= 0) or weights[0, -1] != 0 or
            not np.isclose(weights.sum(), 1, atol=0.02, rtol=0)):
        raise ValueError("Unexpected OFB source histogram; review input")
    probabilities = weights[0, :-1] / weights.sum()
    density = np.r_[probabilities / np.diff(edges), 0.0]
    return openmc.IndependentSource(
        particle="neutron",
        space=openmc.stats.Point(source["spatial_distribution"]["center"]),
        angle=openmc.stats.Isotropic(),
        energy=openmc.stats.Tabular(edges, density, interpolation="histogram"),
        strength=1.0)


def transport(openmc, ofb, spec, index, directory, args, seed, mesh=None):
    """Use OFB geometry, material composition, transport settings and tallies."""
    class OktavianAl(ofb.OpenmcBenchmark):
        def _build_source(self):
            return build_source(openmc, self._benchmark_spec)

    directory.mkdir()
    if mesh is not None:
        shutil.copy2(mesh, directory / "mesh.h5m")
    old_cwd = Path.cwd()
    old_env = os.environ.get("OPENMC_CROSS_SECTIONS")
    old_config = openmc.config.get("cross_sections")
    try:
        os.chdir(directory)
        os.environ["OPENMC_CROSS_SECTIONS"] = str(index)
        openmc.config["cross_sections"] = str(index)
        benchmark = OktavianAl(name="oktavian_al")
        benchmark.model.materials.cross_sections = str(index)
        for material in benchmark.model.materials:
            material.temperature = args.temperature
        settings = benchmark.model.settings
        if settings.run_mode != "fixed source":
            raise ValueError("This adapter is restricted to fixed-source validation")
        if args.batches is not None:
            settings.batches = args.batches
        if args.particles is not None:
            settings.particles = args.particles
        settings.seed = seed
        print(f"Running {directory.name}: {settings.batches} batches x "
              f"{settings.particles} particles", flush=True)
        benchmark.run(threads=args.threads)
        result = directory / "benchmark_results.h5"
        if not result.is_file():
            raise RuntimeError(f"OFB did not produce {result}")
        if not (directory / "mesh.h5m").is_file():
            raise RuntimeError("OFB did not produce the expected mesh")
        return ofb.BenchmarkResults.from_file(result)
    finally:
        os.chdir(old_cwd)
        if old_env is None:
            os.environ.pop("OPENMC_CROSS_SECTIONS", None)
        else:
            os.environ["OPENMC_CROSS_SECTIONS"] = old_env
        if old_config is None:
            openmc.config.pop("cross_sections", None)
        else:
            openmc.config["cross_sections"] = old_config


def tally_columns(results):
    import numpy as np
    tally = results.get_tally("neutron_leakage")
    if tally.sizes.get("realization") != 1:
        raise ValueError("Expected one baseline realization per tally")
    names = ("energy low [eV]", "energy high [eV]", "mean", "std. dev.")
    columns = [np.asarray(tally.sel(column=name).isel(realization=0).values,
                          dtype=float).reshape(-1) for name in names]
    lo, hi, mean, uncertainty = columns
    order = np.argsort(lo)
    lo, hi, mean, uncertainty = (v[order] for v in columns)
    if (not all(np.all(np.isfinite(v)) for v in (lo, hi, mean, uncertainty)) or
            np.any(hi <= lo) or np.any(uncertainty < 0)):
        raise ValueError("Invalid neutron leakage tally")
    return lo, hi, mean, uncertainty


def compare(experiment, reference, new, run_dir):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    lo, hi, exp, dexp = tally_columns(experiment)
    rl, rh, ref, dref = tally_columns(reference)
    nl, nh, calc, dcalc = tally_columns(new)
    for left, right in ((rl, rh), (nl, nh)):
        if (left.shape != lo.shape or not np.allclose(lo, left, atol=1e-3, rtol=1e-8)
                or not np.allclose(hi, right, atol=1e-3, rtol=1e-8)):
            raise ValueError("Experimental and calculated energy bins do not match")
    valid = exp > 0
    if not np.any(valid):
        raise ValueError("No positive experimental leakage values for C/E")
    if np.any(exp < 0):
        raise ValueError("Negative experimental leakage values; inspect dataset")

    def ratio(c, dc):
        value = np.full(exp.shape, np.nan)
        error = value.copy()
        value[valid] = c[valid] / exp[valid]
        error[valid] = np.hypot(dc[valid] / exp[valid],
                                value[valid] * dexp[valid] / exp[valid])
        return value, error

    r, dr = ratio(ref, dref)
    n, dn = ratio(calc, dcalc)
    table = np.column_stack((lo, hi, exp, dexp, ref, dref, calc, dcalc, r, dr, n, dn))
    np.savetxt(run_dir / "neutron_leakage.csv", table, delimiter=",", comments="",
               header="energy_low_eV,energy_high_eV,experiment,experiment_sd,"
                      "reference,reference_sd,new,new_sd,reference_CE,reference_CE_sd,"
                      "new_CE,new_CE_sd")

    center = (lo + hi) / 2e6
    edges = np.r_[lo, hi[-1]] / 1e6
    if not np.allclose(hi[:-1], lo[1:], atol=1e-3, rtol=1e-8):
        raise ValueError("Expected contiguous OFB energy bins")
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(9, 8), sharex=True,
                                 gridspec_kw={"height_ratios": [2, 1]})
    for values, errors, label, color in (
        (exp, dexp, "Experiment", "black"),
        (ref, dref, "Reference", "tab:blue"),
        (calc, dcalc, "New evaluation", "tab:red"),
    ):
        positive = values > 0
        ax.stairs(np.where(positive, values, np.nan), edges, label=label, color=color)
        ax.errorbar(center[positive], values[positive], yerr=errors[positive],
                    fmt="none", ecolor=color, alpha=0.4)
    ax.set_yscale("log")
    ax.set_ylabel("Leakage per energy bin (per source / cm²)")
    ax.legend()
    ax.set_title("OKTAVIAN-Al: experimental neutron leakage")
    bx.axhline(1.0, color="gray", linestyle="--")
    for value, error, label, color in ((r, dr, "Reference", "tab:blue"),
                                       (n, dn, "New", "tab:red")):
        bx.errorbar(center[valid], value[valid], yerr=error[valid],
                    fmt=".", color=color, markersize=3, capsize=0, label=label)
    bx.set_xscale("log")
    bx.set_xlabel("Neutron energy (MeV)")
    bx.set_ylabel("C/E")
    bx.legend()
    fig.tight_layout()
    fig.savefig(run_dir / "neutron_leakage.png", dpi=180)
    plt.close(fig)
    write_json(run_dir / "summary.json", {
        "bins": len(lo), "valid_CE_bins": int(valid.sum()),
        "reference_mean_absolute_CE_deviation": float(np.mean(np.abs(r[valid] - 1))),
        "new_mean_absolute_CE_deviation": float(np.mean(np.abs(n[valid] - 1))),
        "units": "particles per source per cm^2 per energy bin (OFB convention)",
        "uncertainty_note": "C/E uncertainty assumes independent experimental and Monte Carlo errors; no covariance used.",
        "source_assumption": SOURCE_NOTE,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    home = Path(os.environ.get("AUTOTALYS_HOME", Path.home() / "autotalys"))
    parser.add_argument("-check", action="store_true")
    parser.add_argument("-file", type=Path)
    parser.add_argument("-element")
    parser.add_argument("-mass", type=int)
    parser.add_argument("-benchmarks", type=Path,
                        default=os.environ.get("BENCHMARKS_DIR", home / "benchmarks"))
    parser.add_argument("-outdir", type=Path, default="integral")
    parser.add_argument("-libraries", type=Path,
                        default=os.environ.get("LIBRARIES_DIR", Path.home() / "libraries"))
    parser.add_argument("-reference", default=os.environ.get("AUTOINTEGRAL_REFERENCE", "endfb8.1"))
    parser.add_argument("-reference-xs", type=Path,
                        default=os.environ.get("AUTOINTEGRAL_REFERENCE_XS"))
    parser.add_argument("-photon-xs", type=Path, default=os.environ.get("AUTOINTEGRAL_PHOTON_XS"))
    parser.add_argument("-cache-dir", type=Path)
    parser.add_argument("-njoybin", default="njoy")
    parser.add_argument("-temperature", type=float, default=293.6)
    parser.add_argument("-batches", type=int, default=os.environ.get("AUTOINTEGRAL_BATCHES"))
    parser.add_argument("-particles", type=int, default=os.environ.get("AUTOINTEGRAL_PARTICLES"))
    parser.add_argument("-threads", type=int, default=os.environ.get("AUTOINTEGRAL_THREADS", "4"))
    parser.add_argument("-seed", type=int, default=12345)
    args = parser.parse_args()
    for name in ("file", "benchmarks", "outdir", "libraries", "reference_xs", "photon_xs", "cache_dir"):
        value = getattr(args, name)
        if value is not None:
            setattr(args, name, value.expanduser().resolve())
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.reference) or args.reference in (".", ".."):
        parser.error("Invalid reference library name")
    if (args.batches is not None and args.batches < 2 or
            args.particles is not None and args.particles < 1 or args.threads < 1 or
            not 0 < args.temperature < float("inf") or not 1 <= args.seed < 2**31 - 1):
        parser.error("Use at least two batches, positive particles/threads/temperature, and a valid seed")
    if not args.check:
        if (args.file is None or not args.file.is_file() or args.file.stat().st_size == 0 or
                not args.element or not re.fullmatch(r"[A-Z][a-z]?", args.element) or
                not args.mass or args.mass < 1):
            parser.error("Supply a nonempty -file, valid -element, and positive -mass")
        args.outdir.mkdir(parents=True, exist_ok=True)
        status(args.outdir, "RUNNING", "Preparing experimental validation")

    try:
        rows = repositories(args.benchmarks)
        if args.check:
            openmc, _, _, _, _, _ = ofb_environment(args.benchmarks)
            print(f"AUTOINTEGRAL check OK: four repositories, OFB assets and experimental data; "
                  f"OpenMC {openmc.__version__}")
            return 0
        outdir = args.outdir
        with (outdir / "benchmark_sources.tsv").open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(("repository", "upstream_url", "commit", "checkout_state", "local_path"))
            writer.writerows(rows)
        nuclide = f"{args.element}{args.mass}"
        (outdir / "evaluation.txt").write_text(
            f"Particle: neutron\nElement: {args.element}\nMass: {args.mass}\n"
            f"ENDF file: {args.file}\nSHA256: {checksum(args.file)}\n")
        if nuclide not in CATALOGUE:
            status(outdir, "NO_BENCHMARK", f"No implemented experimental adapter for {nuclide}")
            print(f"AUTOINTEGRAL: no implemented experimental benchmark for {nuclide}")
            return 0
        openmc, ofb, spec, spec_path, cad, experiment = ofb_environment(args.benchmarks)
        base = outdir / CATALOGUE[nuclide][0]
        base.mkdir(exist_ok=True)
        run_dir = Path(tempfile.mkdtemp(prefix=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ-"), dir=base))
        status(outdir, "RUNNING", f"Run directory: {run_dir}")
        print(f"AUTOINTEGRAL: {run_dir}\n{SOURCE_NOTE}", flush=True)
        write_json(run_dir / "manifest.json", {
            "benchmark": "oktavian_al", "nuclide": nuclide,
            "openmc_version": openmc.__version__, "ofb_version": getattr(ofb, "__version__", "unknown"),
            "specification": str(spec_path), "specification_sha256": checksum(spec_path),
            "cad_sha256": checksum(cad), "experimental_data_sha256": checksum(experiment.filepath),
            "evaluation_sha256": checksum(args.file),
            "source_assumption": SOURCE_NOTE,
            "batches": args.batches or int(spec["settings"]["batches"]),
            "particles_per_batch": args.particles or int(spec["settings"]["particles_per_batch"]),
            "threads": args.threads, "reference_seed": args.seed, "new_seed": args.seed + 1,
            "temperature_K": args.temperature,
        })
        ref_xml, new_xml = nuclear_data(args, spec, run_dir, outdir)
        reference = transport(openmc, ofb, spec, ref_xml, run_dir / "reference", args, args.seed)
        new = transport(openmc, ofb, spec, new_xml, run_dir / "new", args, args.seed + 1,
                        mesh=run_dir / "reference/mesh.h5m")
        compare(experiment, reference, new, run_dir)
        status(outdir, "COMPLETED", f"Run directory: {run_dir}\n"
               "Experimental neutron C/E: computed; source interpretation requires review.")
        print(f"AUTOINTEGRAL: results in {run_dir}", flush=True)
        return 0
    except Exception as exc:
        if not args.check:
            # Preserve the run directory if available for diagnostics.
            detail = f"{type(exc).__name__}: {exc}"
            if "run_dir" in locals():
                detail += f"\nRun directory: {run_dir}"
            status(args.outdir, "FAILED", detail)
        print(f"AUTOINTEGRAL error: {exc}", file=sys.stderr)
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main())
