from pathlib import Path

from setuptools import find_packages, setup


INSTALL_REQUIRES = [
    "scipy>=1.15,<1.18",
    "numpy>=2.1,<2.5",
    "pandas>=2.3,<3.0",
    # Required for canonical parquet I/O, row-group pruning, and LDSC schema metadata.
    "pyarrow>=21,<24",
    "matplotlib>=3.9,<4",
    "threadpoolctl>=3.6,<4",
    "joblib>=1.5,<2",
]

PLINK_REQUIRES = [
    "bitarray>=3.0,<4",
]

LIFTOVER_REQUIRES = [
    "pyliftover>=0.4.1,<0.5",
]

TEST_REQUIRES = [
    "pytest>=8,<10",
]

DOCS_REQUIRES = [
    "sphinx>=9.1,<10",
    "pydata-sphinx-theme>=0.24,<0.25",
    "myst-parser>=5.0,<6",
    "numpydoc>=1.11,<2",
    "sphinx-argparse>=0.6,<0.7",
    "sphinxcontrib-mermaid>=2.0,<3",
    "sphinx-copybutton>=0.5.2,<0.6",
]

ALL_REQUIRES = PLINK_REQUIRES + LIFTOVER_REQUIRES


setup(
    name="ldsc",
    version="2.0b0",
    description="LD score regression (LDSC)",
    long_description=Path(__file__).with_name("README.md").read_text(encoding="utf-8"),
    long_description_content_type="text/markdown",
    url="https://github.com/WenbinWu2001/ldsc_py3",
    author="Wenbin Wu, Anthony Abrantes, Brendan Bulik-Sullivan, and Hilary Finucane",
    author_email="Wenbin Wu <drkwu999@gmail.com>",
    maintainer="Wenbin Wu",
    maintainer_email="drkwu999@gmail.com",
    project_urls={
        "Documentation": "https://wenbinwu2001.github.io/ldsc_py3/",
        "Source": "https://github.com/WenbinWu2001/ldsc_py3",
        "Issues": "https://github.com/WenbinWu2001/ldsc_py3/issues",
        "License": "https://github.com/WenbinWu2001/ldsc_py3/blob/main/LICENSE",
    },
    # Upstream declares GPLv3 without an explicit only/or-later grant; see NOTICE.
    license="GPLv3",
    license_files=("LICENSE", "NOTICE"),
    package_dir={"": "src"},
    # The data directories hold no Python modules; list them as packages so
    # setuptools installs their files without a missing-package warning.
    packages=[*find_packages(where="src"), "ldsc.data", "ldsc.data.regions"],
    include_package_data=True,
    package_data={"ldsc.data": ["*.tsv.gz", "*.txt"], "ldsc.data.regions": ["*.bed"]},
    entry_points={
        "console_scripts": [
            "ldsc=ldsc.cli:run_cli",
        ]
    },
    python_requires=">=3.11,<3.14",
    install_requires=INSTALL_REQUIRES,
    extras_require={
        "all": ALL_REQUIRES,
        "dev": ALL_REQUIRES + TEST_REQUIRES,
        "docs": DOCS_REQUIRES,
        "liftover": LIFTOVER_REQUIRES,
        "plink": PLINK_REQUIRES,
        "test": TEST_REQUIRES,
    },
)
