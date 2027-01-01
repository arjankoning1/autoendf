"""Native OpenMC adapter for the IAEA OKTAVIAN material benchmarks.

Geometry is read from IAEA OpenMC XML. All other physical input is parsed from
the corresponding MCNP deck; the incomplete IAEA materials XML is not used.
"""

import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openmc

from autoopenmc import find_libraries, process_endf, PLOT_STYLES


LABELS = (("NEW", None), ("TENDL-2025", "tendl.2025"),
          ("ENDF/B-VIII.1", "endfb8.1"), ("JEFF-4.0", "jeff4.0"),
          ("JENDL-5.0", "jendl5.0"))


def log_event(path, benchmark_name, message):
    line = f"{datetime.now(timezone.utc).isoformat()} AUTOTALYS {benchmark_name} {message}\n"
    with path.open("a", encoding="utf-8") as stream:
        stream.write(line)
    print(line.rstrip(), flush=True)


def cards(path):
    """Return MCNP data cards, retaining continuation lines and source table."""
    result = {}
    current = None
    source = []
    in_source = False
    densities = {}
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.split("$", 1)[0].strip()
        cell = re.match(r"^[1-6]\s+([12])\s+(-\d+(?:\.\d+)?)\s+", line)
        if cell:
            material_id, density = int(cell.group(1)), abs(float(cell.group(2)))
            if material_id in densities and densities[material_id] != density:
                raise ValueError(f"Inconsistent density for MCNP m{material_id}")
            densities[material_id] = density
        if line.lower().startswith("c ") or line.lower() == "c":
            continue
        if line.startswith("#") and "si1" in line.lower():
            in_source = True
            current = None
            continue
        if in_source:
            if not line:
                continue
            numbers = line.split()
            if len(numbers) == 2:
                source.append((float(numbers[0]), float(numbers[1])))
            continue
        if not line:
            current = None
            continue
        match = re.match(r"^(m[12]|e21|e41|sdef|f21:n|f41:p)\s+(.*)$", line, re.I)
        if match:
            current = match.group(1).lower()
            result[current] = match.group(2).split()
        elif current:
            result[current].extend(line.split())
    if not source or not all(k in result for k in ("m1", "m2", "e21", "sdef", "f21:n")):
        raise ValueError(f"Incomplete OKTAVIAN MCNP input: {path}")
    if ("e41" in result) != ("f41:p" in result):
        raise ValueError(f"Incomplete photon tally in OKTAVIAN MCNP input: {path}")
    result["source"] = source
    if set(densities) != {1, 2}:
        raise ValueError("Missing MCNP material densities")
    result["densities"] = densities
    return result


def composition(tokens):
    if len(tokens) % 2:
        raise ValueError("Odd number of MCNP material fields")
    pairs = []
    for raw_za, raw_amount in zip(tokens[::2], tokens[1::2]):
        za = int(raw_za.split(".", 1)[0])
        symbol = openmc.data.ATOMIC_SYMBOL.get(za // 1000)
        if symbol is None:
            raise ValueError(f"Unsupported isotope in benchmark material: {za}")
        pairs.append((symbol, za % 1000, float(raw_amount)))
    signs = {amount > 0 for _, _, amount in pairs}
    if len(signs) != 1:
        raise ValueError("Mixed atom and weight fractions in MCNP material")
    fraction = "ao" if True in signs else "wo"
    expanded = []
    for symbol, mass, value in pairs:
        if mass:
            expanded.append((f"{symbol}{mass}", abs(value)))
            continue
        natural = [(name, abundance) for name, abundance in openmc.data.NATURAL_ABUNDANCE.items()
                   if re.fullmatch(rf"{symbol}[0-9]+", name)]
        if not natural:
            raise ValueError(f"No natural isotope abundances for {symbol}")
        if fraction == "wo":
            natural = [(name, abundance * openmc.data.atomic_mass(name))
                       for name, abundance in natural]
        total = sum(weight for _, weight in natural)
        expanded.extend((name, abs(value) * weight / total) for name, weight in natural)
    return fraction, expanded


def read_experiment(directory, benchmark_name, particle, upper):
    name = "Neutron" if particle == "neutron" else "Gamma"
    path = directory / f"{benchmark_name} {name} flux.csv"
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != len(upper):
        raise ValueError(f"{path}: {len(rows)} rows vs {len(upper)} MCNP bins")
    energy = np.array([float(r["Energy"]) for r in rows])
    value = np.array([float(r["Value"]) for r in rows])
    error = np.array([float(r["Error"]) for r in rows])
    # Several IAEA CSVs retain one more decimal than the MCNP deck edges.
    if not np.allclose(energy, upper, rtol=0, atol=5.1e-6):
        raise ValueError(f"{path}: energy boundaries differ from MCNP tally")
    if not (np.all(value >= 0) and np.all(error >= 0) and np.all(np.diff(energy) > 0)):
        raise ValueError(f"{path}: invalid experimental values, errors or edges")
    return path, value, error


def data_index(label, target_xs, target, baseline, photon_index, used_elements, output):
    library = openmc.data.DataLibrary()
    for h5 in sorted(baseline.values()):
        library.register_file(str(h5))
    target_lib = openmc.data.DataLibrary.from_xml(str(target_xs))
    target_files = [Path(x["path"]) for x in target_lib if x["type"] == "neutron"]
    if len(target_files) != 1:
        raise ValueError(f"{label}: expected exactly one {target} HDF5 entry")
    target_h5 = target_files[0]
    if not target_h5.is_absolute():
        target_h5 = (target_xs.parent / target_h5).resolve()
    library.register_file(str(target_h5))
    if not used_elements:
        index = output / "cross_sections.xml"
        library.export_to_xml(str(index))
        return index
    if photon_index is None or not photon_index.is_file():
        raise FileNotFoundError(f"Photoatomic cross-section index unavailable: {photon_index}")
    photon = openmc.data.DataLibrary.from_xml(str(photon_index))
    photon_files = {}
    for entry in photon:
        if entry["type"] == "photon":
            for element in entry["materials"]:
                if element in used_elements:
                    photon_files[element] = Path(entry["path"])
    missing = used_elements - photon_files.keys()
    if missing:
        raise ValueError(f"Missing photoatomic HDF5 for {sorted(missing)}")
    for element in sorted(used_elements):
        h5 = photon_files[element]
        if not h5.is_absolute():
            h5 = (photon_index.parent / h5).resolve()
        library.register_file(str(h5))
    index = output / "cross_sections.xml"
    library.export_to_xml(str(index))
    return index


def build_model(geometry_xml, deck, index, particle_count, batches, seed):
    openmc.reset_auto_ids()
    materials = openmc.Materials()
    for id_, density in sorted(deck["densities"].items()):
        material = openmc.Material(material_id=id_, name=f"MCNP m{id_}")
        fraction, isotopes = composition(deck[f"m{id_}"])
        for nuclide, amount in isotopes:
            material.add_nuclide(nuclide, amount, percent_type=fraction)
        material.set_density("g/cm3", density)
        materials.append(material)
    materials.cross_sections = str(index)
    geometry = openmc.Geometry.from_xml(str(geometry_xml), materials=materials)
    surface = next(s for s in geometry.get_all_surfaces().values() if s.id == 6)
    source = np.asarray(deck["source"], dtype=float)
    if source[0, 1] != 0 or np.any(np.diff(source[:, 0]) <= 0) or np.any(source[:, 1] < 0):
        raise ValueError("Invalid MCNP SI1/SP1 histogram")
    # MCNP SP1(i) is interval probability; OpenMC Tabular expects density.
    interval_density = source[1:, 1] / np.diff(source[:, 0])
    density = np.r_[interval_density, interval_density[-1]]
    energy = openmc.stats.Tabular(source[:, 0] * 1e6, density,
                                  interpolation="histogram")
    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0, 0, 0)), angle=openmc.stats.Isotropic(),
        energy=energy, particle="neutron")
    settings.particles = particle_count
    settings.batches = batches
    settings.seed = seed
    settings.photon_transport = "e41" in deck
    tallies = openmc.Tallies()
    for particle, card in (("neutron", "e21"), ("photon", "e41")):
        if card not in deck:
            continue
        upper = np.asarray([float(x) for x in deck[card]], dtype=float)
        edges = np.r_[0., upper] * 1e6
        tally = openmc.Tally(name=f"{particle}_current")
        tally.filters = [openmc.SurfaceFilter(surface), openmc.ParticleFilter([particle]),
                         openmc.EnergyFilter(edges)]
        tally.scores = ["current"]
        tallies.append(tally)
    return openmc.Model(geometry=geometry, materials=materials, settings=settings, tallies=tallies)


def run_model(model, directory, threads, particles):
    directory.mkdir(parents=True, exist_ok=True)
    executable = shutil.which("openmc") or str(Path(sys.prefix) / "bin/openmc")
    if not Path(executable).is_file():
        raise FileNotFoundError(f"OpenMC executable unavailable: {executable}")
    statepoint = model.run(cwd=str(directory), threads=threads, output=True,
                           openmc_exec=executable)
    result = {}
    with openmc.StatePoint(statepoint) as sp:
        for particle in particles:
            tally = sp.get_tally(name=f"{particle}_current")
            result[particle] = (tally.mean.ravel().copy(), tally.std_dev.ravel().copy())
    return result, Path(statepoint)


def write_comparison(outdir, benchmark_name, particle, upper, experimental, runs):
    exp, exp_err = experimental
    lower = np.r_[0., upper[:-1]]
    widths = np.full(len(upper), np.nan)
    widths[1:] = np.log(upper[1:] / lower[1:])
    path = outdir / f"{particle}_comparison.csv"
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("lower_MeV", "upper_MeV", "experimental_per_lethargy",
                         "experimental_absolute_error", "evaluation",
                         "calculated_per_lethargy", "calculated_absolute_1sigma",
                         "C_over_E", "C_over_E_propagated_error"))
        for label, (current, stderr) in runs.items():
            calc, calc_err = current / widths, stderr / widths
            ratio = np.divide(calc, exp, out=np.full_like(calc, np.nan), where=exp > 0)
            ratio_err = np.sqrt(
                np.divide(calc_err, exp, out=np.full_like(calc, np.nan), where=exp > 0)**2 +
                np.divide(calc * exp_err, exp**2,
                          out=np.full_like(calc, np.nan), where=exp > 0)**2)
            for i in range(len(upper)):
                writer.writerow((lower[i], upper[i], exp[i], exp_err[i], label,
                                 calc[i], calc_err[i], ratio[i], ratio_err[i]))
    for ratio_panel in (False, True):
        fig, ax = plt.subplots(figsize=(10, 5))
        if ratio_panel:
            ax.axhline(1, color="gray", lw=1)
            relative_error = np.divide(exp_err, exp, out=np.zeros_like(exp), where=exp > 0)
            ax.fill_between(upper[1:], 1 - relative_error[1:],
                            1 + relative_error[1:], color="gray", alpha=.2,
                            label="Experimental supplied error")
        else:
            ax.errorbar(upper, exp, yerr=exp_err, fmt=".", ms=3, color="black",
                        label="IAEA experiment", zorder=5)
        for label, (current, _) in runs.items():
            style = PLOT_STYLES.get({"NEW": "new_tendl", "TENDL-2025": "tendl.2025",
                                     "ENDF/B-VIII.1": "endfb8.1", "JEFF-4.0": "jeff4.0",
                                     "JENDL-5.0": "jendl5.0"}.get(label, ""), {})
            y = current / widths
            if ratio_panel:
                y = np.divide(y, exp, out=np.full_like(y, np.nan), where=exp > 0)
            ax.step(upper[1:], y[1:], where="pre", label=label,
                    color=style.get("color"), linestyle=style.get("linestyle", "-"))
        ax.set(xlabel="Upper energy boundary (MeV)",
               ylabel="C/E" if ratio_panel else "Current / source / unit lethargy",
               title=f"{benchmark_name} {particle} {'C/E' if ratio_panel else 'spectrum'}")
        if not ratio_panel:
            ax.set_yscale("log")
        ax.grid(alpha=.3)
        ax.legend()
        fig.tight_layout()
        fig.savefig(outdir / f"{particle}_{'ce' if ratio_panel else 'spectrum'}.png", dpi=160)
        plt.close(fig)
    return path


def write_summary(outdir, manifest, experimental, runs):
    lines = [f"# {manifest['benchmark']} OpenMC benchmark", "",
             f"Stage: {manifest['stage']}; {manifest['particles_per_batch']} particles per batch; "
             f"{manifest['batches']} batches.", "",
             "IAEA OpenMC geometry and MCNP material, source and F1 surface-6 tally "
             "definitions are used. The MCNP SI1/SP1 histogram is normalized to one "
             f"source neutron. The same fixed neutron HDF5 files are used for every "
             f"evaluation; only {manifest['target']} neutron HDF5 changes.", "",
             "Experimental `Energy` is each MCNP upper bin edge. `Value` and `Error` "
             "are treated as the measured value "
             "and its supplied absolute error per unit natural-log lethargy. The "
             "CSV does not state a confidence level or covariance; propagated "
             "C/E errors assume independent bins and are indicative only. Calculated "
             "F1 current and OpenMC 1-sigma standard error are divided by "
             "ln(E_upper/E_lower). The MCNP first bin begins at zero, so its "
             "lethargy value and C/E are undefined and excluded.", "",
             "The low-statistics test checks execution and basic normalization, "
             "not fine-bin agreement. Detector response broadening and source "
             "anisotropy are absent from this IAEA MCNP deck.", "",
             "Benchmark source: https://github.com/IAEA-NDS/open-benchmarks", "",
             "| Particle | Evaluation | Positive experimental bins | Median C/E | 10–20 MeV current / source |", 
             "|---|---|---:|---:|---:|"]
    for particle, group in runs.items():
        upper, exp, _ = experimental[particle]
        widths = np.full(len(upper), np.nan)
        widths[1:] = np.log(upper[1:] / upper[:-1])
        for label, (current, _) in group.items():
            ratio = np.divide(current / widths, exp,
                              out=np.full_like(current, np.nan), where=exp > 0)
            valid = np.isfinite(ratio) & (ratio > 0)
            median = float(np.median(ratio[valid])) if np.any(valid) else float('nan')
            high = float(np.sum(current[(upper > 10) & (upper <= 20)]))
            lines.append(f"| {particle} | {label} | {np.count_nonzero(valid)} | "
                         f"{median:.4g} | {high:.4g} |")
    if manifest["failed"]:
        lines += ["", "Failed evaluations:"] + [f"- {k}: {v}" for k, v in manifest["failed"].items()]
    (outdir / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def execute(args, repo, outdir):
    root = repo / "jade_open_benchmarks"
    benchmark = root / "inputs/Oktavian" / args.benchmark_name
    deck_path = benchmark / "mcnp" / f"{args.benchmark_name}.i"
    geometry_path = benchmark / "openmc/geometry.xml"
    experiment_dir = root / "exp_results/Oktavian"
    if not deck_path.is_file() or not geometry_path.is_file():
        raise FileNotFoundError(f"Missing {args.benchmark_name} MCNP deck or OpenMC geometry")
    deck = cards(deck_path)
    if (deck["f21:n"] != ["6"] or
            ("f41:p" in deck and deck["f41:p"] != ["6"]) or
            "pos=0" not in " ".join(deck["sdef"])):
        raise ValueError("Unrecognized OKTAVIAN source or surface tallies")
    _, material1 = composition(deck["m1"])
    _, material2 = composition(deck["m2"])
    if args.nuclide not in {name for name, _ in material1}:
        raise ValueError(f"{args.nuclide} is absent from {args.benchmark_name} target material")
    nuclides = sorted({n for n, _ in material1 + material2})
    unused_overrides = set(args.baseline_files) - (set(nuclides) - {args.nuclide})
    if unused_overrides:
        raise ValueError(f"Baseline overrides are absent from this benchmark: {sorted(unused_overrides)}")
    measured = {"neutron": "e21"}
    if "e41" in deck:
        measured["photon"] = "e41"
    experimental = {}
    provenance = {"benchmark": args.benchmark_name, "target": args.nuclide,
                  "geometry": str(geometry_path), "mcnp_input": str(deck_path),
                  "normalization": "MCNP F1 outward current per source divided by natural-log energy-bin width",
                  "uncertainty": "CSV Error is treated as absolute; confidence level/covariance unspecified. OpenMC std_dev is Monte Carlo 1-sigma",
                  "first_bin": "MCNP starts at zero; first per-lethargy bin and C/E undefined"}
    for particle, card in measured.items():
        upper = np.array([float(x) for x in deck[card]])
        path, value, error = read_experiment(experiment_dir, args.benchmark_name,
                                             particle, upper)
        experimental[particle] = (upper, value, error)
        provenance[f"{particle}_csv"] = str(path)
    outdir.mkdir(parents=True, exist_ok=True)
    log = outdir / "AUTOTALYS.log"
    cache = args.cache_dir or args.outdir / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    njoy = shutil.which(args.njoybin)
    if not njoy:
        raise FileNotFoundError(f"NJOY executable unavailable: {args.njoybin}")
    library_root = args.libraries
    used_elements = ({re.match(r"[A-Za-z]+", n).group() for n in nuclides}
                     if "photon" in measured else set())
    baseline = {}
    baseline_sources = {}
    log_event(log, args.benchmark_name,
              f"START baseline data processing; isotopes={','.join(nuclides)}")
    for nuclide in nuclides:
        if nuclide == args.nuclide:
            continue
        symbol = re.match(r"[A-Za-z]+", nuclide).group()
        mass = int(nuclide[len(symbol):])
        source = args.baseline_files.get(nuclide)
        label = "baseline_custom" if source is not None else f"baseline_{args.baseline_library}"
        if source is None:
            source = next(find_libraries(library_root, symbol, mass,
                                         args.baseline_library))[1]
        if source is None or not source.is_file():
            raise FileNotFoundError(f"Missing fixed baseline {nuclide}: {source}")
        xs, digest = process_endf(label, source, cache, nuclide, njoy, args.temperature)
        index = openmc.data.DataLibrary.from_xml(str(xs))
        h5 = Path(next(x["path"] for x in index if x["type"] == "neutron"))
        baseline[nuclide] = h5 if h5.is_absolute() else (xs.parent / h5).resolve()
        baseline_sources[nuclide] = {"source": str(source), "sha256": digest,
                                     "selection": label}
    available = []
    if args.file:
        available.append(("NEW", args.file))
    for label, code in LABELS[1:]:
        candidate = next(find_libraries(library_root, args.element, args.mass, code))[1]
        if candidate.is_file():
            available.append((label, candidate))
        else:
            log_event(log, args.benchmark_name,
                      f"SKIP {label}: evaluation unavailable at {candidate}")
    if not available:
        raise ValueError(f"No {args.nuclide} evaluations available")
    if args.stage == "test":
        available = available[:1]
    runs = {particle: {} for particle in measured}
    manifest = {**provenance, "baseline_library": args.baseline_library,
                "baseline_sources": baseline_sources,
                "baseline_hdf5": {k: str(v) for k, v in baseline.items()},
                "photoatomic_index": str(args.photon_xs) if used_elements else None,
                "openmc_version": openmc.__version__,
                "stage": args.stage,
                "particles_per_batch": args.particles, "batches": args.batches,
                "runs": {}, "failed": {}}
    for label, source in available:
        directory = outdir / "runs" / label.replace("/", "_")
        directory.mkdir(parents=True, exist_ok=True)
        try:
            log_event(log, args.benchmark_name,
                      f"RUN {label} {args.particles * args.batches} histories")
            heatr = not (label == "JENDL-5.0" and args.nuclide == "Al27")
            xs, digest = process_endf(label.replace("/", "_"), source, cache, args.nuclide,
                                      njoy, args.temperature, heatr=heatr)
            index = data_index(label, xs, args.nuclide, baseline, args.photon_xs,
                               used_elements, directory)
            model = build_model(geometry_path, deck, index, args.particles,
                                args.batches, args.seed)
            result, statepoint = run_model(model, directory, args.threads, measured)
            for particle in runs:
                runs[particle][label] = result[particle]
            manifest["runs"][label] = {"source": str(source), "sha256": digest,
                                       "index": str(index), "statepoint": str(statepoint),
                                       "histories": args.particles * args.batches,
                                       "heatr": heatr}
            log_event(log, args.benchmark_name,
                      f"SUCCEEDED {label} statepoint={statepoint}")
        except Exception as exc:
            manifest["failed"][label] = str(exc)
            log_event(log, args.benchmark_name, f"FAILED {label}: {exc}")
    for particle, group in runs.items():
        if group:
            upper, value, error = experimental[particle]
            write_comparison(outdir, args.benchmark_name, particle, upper,
                             (value, error), group)
    write_summary(outdir, manifest, experimental, runs)
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if manifest["failed"] or not manifest["runs"]:
        raise RuntimeError(f"{len(manifest['failed'])} run(s) failed; see {log}")
    log_event(log, args.benchmark_name,
              f"COMPLETED {args.stage}: {len(manifest['runs'])} OpenMC run(s) succeeded")
    return manifest
