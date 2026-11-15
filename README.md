# AUTOENDF

AUTOENDF is a collection of Bash scripts for automatically checking and processing ENDF-6 formatted nuclear data files with several widely used nuclear-data tools. It can run the BNL checking codes, PREPRO, NJOY and FUDGE, generate the required input files, and extract errors and warnings from their output into compact diagnostic files.

The main scripts are:

- `autobnl` for CHECKR, FIZCON, PSYCHE and INTER
- `autoprepro` for PREPRO
- `autonjoy` for NJOY
- `autofudge` for FUDGE
- `autoopenmc` for optional OpenMC Monte Carlo transport validation, using `autoopenmc.py`

Each script prints its available options when invoked without arguments.

## Documentation and reference

A description of AUTOENDF and its options can be found in the [AUTOENDF tutorial (pdf)](https://github.com/arjankoning1/autoendf/blob/main/doc/tools.pdf).

The reference to be used for AUTOENDF is:

A.J. Koning, D. Rochman, J.-Ch. Sublet, N. Dzysiuk, M. Fleming, and S. van der Marck, *TENDL: Complete Nuclear Data Library for innovative Nuclear Science and Technology*, Nuclear Data Sheets 155, 1 (2019).

## Installation

### Prerequisites

AUTOENDF itself consists of Bash scripts and does not require compilation.

The following are required for full use of AUTOENDF:

- a Bash shell environment and standard Unix command-line utilities
- the BNL ENDF checking codes CHECKR, FIZCON, PSYCHE and INTER
- PREPRO
- NJOY
- FUDGE
- for the optional `autoopenmc` workflow: OpenMC installed in a Conda environment, NJOY, Python packages `numpy` and `matplotlib`, and a neutron ENDF evaluation; photoatomic OpenMC HDF5 data only for coupled neutron–photon transport
- git, only when AUTOENDF is downloaded using `git clone`

The external packages are available from:

- [PREPRO](https://github.com/IAEA-NDS/PREPRO)
- [BNL ENDF utility codes](https://github.com/IAEA-NDS/ENDF-utility-codes)
- [NJOY](https://github.com/njoy)
- [FUDGE](https://github.com/LLNL/fudge)

### Downloads

AUTOENDF can be downloaded in one of the following ways.

#### 1. Latest version without git

Users who do not have git can download a snapshot of the current `main` branch directly from GitHub:

```bash
curl -L \
  -o autoendf-main.tar.gz \
  https://github.com/arjankoning1/autoendf/archive/refs/heads/main.tar.gz

tar zxf autoendf-main.tar.gz
mv autoendf-main autoendf
```

This produces the same `autoendf/` directory structure as the git version, but without the git history.

The downloaded snapshot contains the latest version of the `main` branch at the time of download. To obtain a newer version later, download the snapshot again.

#### 2. Latest version using git

Users with git can clone the repository with

```bash
git clone https://github.com/arjankoning1/autoendf.git
```

The advantage of this method is that the local AUTOENDF installation can subsequently be updated with

```bash
cd autoendf
git pull --ff-only
```

### Runtime configuration

The AUTOENDF scripts are located in `autoendf/bin/`. To run them from anywhere, add this directory to `PATH`, for example:

```bash
export PATH="/path/to/autoendf/bin:$PATH"
```

The external executables can be selected in two ways.

#### 1. Specify the executable directory on the command line

The scripts accept a `-bin` option. For example:

```bash
autobnl    -file myfile.endf -bin /path/to/bnl/bin/
autoprepro -file myfile.endf -bin /path/to/prepro/bin/
autonjoy   -file myfile.endf -bin /path/to/njoy/bin/
autofudge  -file myfile.endf -bin /path/to/fudge/.venv/bin/
```

For NJOY, the default executable name is `xnjoy`; another name can be selected with `-version`.

#### 2. Use AUTOENDF_HOME

For the legacy processing wrappers (`autobnl`, `autoprepro`, `autonjoy`, `autofudge`), if `-bin` is not specified, the scripts derive their default external-code locations from `AUTOENDF_HOME`. If `AUTOENDF_HOME` is not defined, `$HOME` is used. This is a **standalone/legacy layout**, not the directory layout created by the current AUTOTALYS assembly script.

The default layout is:

```text
$AUTOENDF_HOME/
├── bin/
│   ├── checkr
│   ├── fizcon
│   ├── psyche
│   ├── inter
│   ├── linear
│   ├── recent
│   ├── sigma1
│   ├── ...
│   └── xnjoy
└── tools/
    └── fudge/
        └── .venv/
            └── bin/
                ├── endf2gnds.py
                ├── gnds2endf.py
                └── checkGNDS.py
```

For such an installation, set for example:

```bash
export AUTOENDF_HOME="/path/to/your/nuclear-data-tools"
```

This line and the AUTOENDF `PATH` setting can be added to `~/.zshrc` or `~/.profile`.

When AUTOENDF is used through the assembled AUTOTALYS installation, the main installer creates links in `<autotalys>/bin/` to the wrappers and places NJOY in `<autotalys>/NJOY2016/build/njoy`, PREPRO in `<autotalys>/PREPRO/bin/`, BNL tools in `<autotalys>/ENDF-utility-codes/bin/`, and FUDGE in `<autotalys>/fudge/.venv/`. The `autoopenmc` launcher belongs to `<autotalys>/autoendf/bin/`; its Conda configuration is stored in `<autotalys>/config/openmc.conf`. To run wrappers directly, ensure the appropriate external executables are discoverable (via `-bin`, relevant environment settings, or `PATH`).

It is not necessary to edit `Thome` or `bin` inside the AUTOENDF scripts.

## Running AUTOENDF

Each wrapper requires an ENDF-6 file through the `-file` option. Typical examples are:

```bash
autobnl    -file myfile.endf
autoprepro -file myfile.endf
autonjoy   -file myfile.endf
autofudge  -file myfile.endf
```

The scripts generate the required input files, run the corresponding external programs and, by default, perform a simple diagnosis of their output.

For ENDF-6 format validation, particularly useful files are the diagnostic `*.ers` files such as:

```text
checkr.ers
fizcon.ers
psyche.ers
inter.ers
njoy.ers
fudge.ers
```

A non-empty diagnostic file indicates that AUTOENDF found messages matching its error or warning criteria. The corresponding full output file, such as `checkr.out`, `njoy.out` or `fudge.out`, should then be inspected for details.

## Optional OpenMC transport validation

`autoopenmc` is a Bash launcher for `bin/autoopenmc.py`. It invokes OpenMC inside a Conda environment **without activating that environment in the calling shell**. The OpenMC executable and Python package are **not part of this Git repository**.

Within an assembled AUTOTALYS installation, opt in to installation with:

```bash
cd "$HOME/autotalys"
INSTALL_OPENMC=1 ./install_autotalys.bash
```

The installer searches for Conda or Miniforge, installs/checks an environment named `openmc`, and writes `config/openmc.conf`. You can override the executable via `OPENMC_CONDA` and the environment name via `OPENMC_ENV`. For standalone usage, provide an existing Conda environment with OpenMC, NumPy and Matplotlib. NJOY must also be installed and accessible, since the wrapper processes neutron ENDF evaluations into OpenMC HDF5 data.

**Neutron-only example** (no world-library download or photoatomic data needed):

```bash
/path/to/autoendf/bin/autoopenmc \
  -file n-Fe056.tendl -element Fe -mass 56 \
  -worldlibs none -no-photons \
  -njoybin /path/to/njoy
```

**Comparison with installed evaluated data**:

```bash
autoopenmc -file n-Fe056.tendl -element Fe -mass 56 \
  -libraries "$HOME/libraries" -worldlibs all -no-photons
```

Missing world evaluations are reported and skipped; the user-provided evaluation is always tested. The `-worldlibs` argument can also take `none` or comma-separated library names. `LIBRARIES_DIR` defaults to `$HOME/libraries` and provides optional comparative *neutron evaluations*, not the photoatomic HDF5 index.

**Coupled neutron–photon transport** requires photoatomic HDF5 for the target element, plus an OpenMC `cross_sections.xml` indexing those files. Specify `-photon-xs /path/to/cross_sections.xml` or export `OPENMC_CROSS_SECTIONS`, and omit `-no-photons`. The installer does not download photoatomic data or produce this XML file automatically.

The main geometric and computational controls are `-energy` (source energy in MeV, default 14), `-radius` (sphere radius in cm, default 10), `-density` (g/cm³, default 7.874), `-temperature` (K, default 293.6), `-particles` (per batch, default 50000), `-batches` (default 20), `-threads` (default 4), and `-outdir`. **Always set an appropriate density for the material being tested**; the default is an iron-like test density.

Outputs include neutron leakage spectra and plots, photon spectra and plots when enabled, individual OpenMC run folders, cached ENDF-to-HDF5 conversions, and a `manifest.json` identifying input evaluations, conversion parameters, successful runs and failures.

The integrated `autotalys/bin/autotalys -openmc` path currently supports neutron-projectile, general-purpose ENDF production and calls `autoopenmc` with `-no-photons`; it does not yet enable coupled neutron–photon transport through the driver. Call `autoopenmc` directly when photon transport is needed.

## Sample case

A successful installation can be tested with the supplied Nb-93 TENDL-2025 evaluation:

```bash
cd autoendf/samples
./verify
```

The verification script runs:

```text
autobnl
autoprepro
autonjoy
autofudge
```

on:

```text
n-Nb093.tendl.2025
```

The required external codes must be available through the default `AUTOENDF_HOME` layout described above for this unmodified verification script.

## The AUTOENDF package

The `autoendf/` directory contains:

- `README.md` this README file
- `LICENSE` the license file
- `bin/` the AUTOENDF scripts `autobnl`, `autoprepro`, `autonjoy`, `autofudge`, `automcnp`, `autoopenmc` and `autoopenmc.py`
- `doc/` the AUTOENDF documentation
- `samples/` the Nb-93 ENDF-6 test file and the `verify` script

The `automcnp` script is included in the repository but is not part of the standard `samples/verify` sequence.

Approximately 500 MB of free working space is recommended when running the full sample processing chain.

## License and Copyright

This software is distributed and copyrighted according to the [LICENSE](LICENSE) file.
