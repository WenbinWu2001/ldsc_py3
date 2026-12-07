# Installation

Last updated on: 2026-12-07

LDSC3 is installed from its Git repository into a conda environment or a Python virtual environment, as an editable package so that source updates take effect immediately.
Choose the stable `main` branch for routine use, or the `restructure` branch for the current development version.
Name the branch when you clone: a plain `git clone` checks out whichever branch the repository currently sets as its default.

## Stable version

Clone the `main` branch into a directory `ldsc3`:

```bash
git clone --branch main https://github.com/WenbinWu2001/ldsc_py3.git ldsc3
cd ldsc3
```

Create the conda environment and install the package with development extras:

```bash
conda env create -f environment.yml
conda activate ldsc3
python -m pip install -e ".[dev]"
```

Activate the environment before running LDSC3 commands or scripts in later sessions:

```bash
conda activate ldsc3
```

To update, pull the latest changes from `main`:

```bash
cd ldsc3
git pull origin main
conda activate ldsc3
```

If `environment.yml` or the package dependencies changed, also update the environment and reinstall the package:

```bash
conda env update -f environment.yml --prune
python -m pip install -e ".[dev]"
```

## Development version

Clone the `restructure` branch into a directory `ldsc3-dev`:

```bash
git clone --branch restructure https://github.com/WenbinWu2001/ldsc_py3.git ldsc3-dev
cd ldsc3-dev
```

Create a separate development environment and install the package with development extras:

```bash
conda env create -f environment.yml -n ldsc3-dev
conda activate ldsc3-dev
python -m pip install -e ".[dev]"
```

Activate it in later sessions with `conda activate ldsc3-dev`.
To update, run `git pull origin restructure` in `ldsc3-dev`, and if `environment.yml` or the dependencies changed, run:

```bash
conda env update -f environment.yml -n ldsc3-dev --prune
python -m pip install -e ".[dev]"
```

## Without conda

Without conda, install LDSC3 into a virtual environment made by Python's built-in `venv` module.
The conda environment supplies only Python and its packaging tools; pip installs every dependency in `environment.yml`, so both routes install the same packages.
The commands below are for macOS and Linux shells.

Check that Python is version 3.11, 3.12 or 3.13:

```bash
python3 --version
```

If `python3` is another version, call an installed interpreter of a supported version by name, such as `python3.12`, in the `venv` command below.
On Debian and Ubuntu, `venv` is a separate system package (for example `python3.12-venv`); if `python3 -m venv` reports that `ensurepip` is not available, install that package or ask your system administrator.

Clone the branch you want, create and activate the environment, and install the package with development extras:

```bash
git clone --branch main https://github.com/WenbinWu2001/ldsc_py3.git ldsc3
cd ldsc3
python3 -m venv ~/.venvs/ldsc3
source ~/.venvs/ldsc3/bin/activate
python -m pip install -e ".[dev]"
```

The environment lives outside the clone, in `~/.venvs/ldsc3`, so that it does not appear as an untracked directory in `git status`.
For the development version, clone with `--branch restructure` into `ldsc3-dev` and create a separate environment such as `~/.venvs/ldsc3-dev`.

Activate the environment before running LDSC3 commands or scripts in later sessions:

```bash
source ~/.venvs/ldsc3/bin/activate
```

To update, pull the latest changes with the environment active, and reinstall the package if its dependencies changed:

```bash
cd ldsc3
git pull origin main
python -m pip install -e ".[dev]"
```

## Python versions and extras

LDSC3 supports Python 3.11 to 3.13.
The base installation includes NumPy, pandas, SciPy, PyArrow, Matplotlib, threadpoolctl and joblib; threadpoolctl limits native numerical libraries inside workers, and joblib supplies the detected CPU budget ([parallel execution](../reference/parallel-execution.md)).
Matplotlib is installed by default, but plotting never runs automatically and is imported only when a figure is made.
BED and gene-list interval projection uses NumPy from the base installation; no extra package or external BED tool is needed.

| Extra | Installs | Needed for |
| --- | --- | --- |
| `.[plink]` | `bitarray` | LD-score computation from PLINK files |
| `.[liftover]` | `pyliftover` | Chain-file liftover in `munge-sumstats` and `build-r2-matrix` |
| `.[dev]` | the PLINK and liftover extras plus pytest | Development and the test suite |
| `.[docs]` | Sphinx, the PyData theme, MyST-Parser, numpydoc and Sphinx extensions | Building the documentation site |

## Check the installation

```bash
ldsc --help
python -m ldsc --help
```

Both commands list the same subcommands; continue with the [guided tutorial](guided-tutorial.md).
