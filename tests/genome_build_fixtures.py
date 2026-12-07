"""Coordinate fixtures for genome-build inference, built from the packaged HM3 reference."""

import numpy as np
import pandas as pd

from ldsc._genome.build_inference import load_packaged_reference_table


def dense_sorted_chromosome(chrom=1, build="hg19", fillers_per_snp=30):
    """Return a position-sorted chromosome shaped like a full imputed GWAS.

    Every packaged reference SNP of ``chrom`` appears at its ``build``
    position, and ``fillers_per_snp`` other variants follow each one at
    100 bp spacing. The first 5,000 rows therefore reach far fewer than the
    200 reference SNPs that inference requires, while the whole chromosome
    reaches all of them. No filler sits on a position that any reference SNP
    could take under one of the four hypotheses (hg19 or hg38, 1-based or
    0-based), so the true build has full support.
    """
    reference = load_packaged_reference_table()
    rows = reference.loc[reference.CHR.astype(str).eq(str(chrom))]
    true_positions = rows[f"{build}_POS"].to_numpy()
    candidates = np.concatenate([rows[column].to_numpy() + shift
                                 for column in ("hg19_POS", "hg38_POS") for shift in (0, -1)])
    fillers = (true_positions[:, None] + 100 * np.arange(1, fillers_per_snp + 1)).ravel()
    fillers = fillers[~np.isin(fillers, candidates)]
    positions = np.unique(np.concatenate([true_positions, fillers]))
    return pd.DataFrame({"CHR": str(chrom), "POS": positions})
