"""Reading structural-variant callsets stored as HDF5.

The file holds one callset: a table of variants and, for each variant, one row
per sample carrying that sample's evidence. On disk:

    VariantDataset/
        features/                 variants x attributes, written by pandas
        genotypes/
            id                    variant id, one entry per genotype row
            samples               sample id, one entry per genotype row
            records/<column>      the evidence values, one array per column
        header                    json describing the source vcf

Genotype rows are laid out variant-major — variant *i* occupies rows
``[i*n_samples, (i+1)*n_samples)`` in the same order as the features table — so a
caller that needs a handful of variants can slice them out instead of reading
tens of millions of rows.
"""

import json

import h5py
import pandas as pd

from svdata.logging import get_logger

logger = get_logger()

ROOT_GROUP = "VariantDataset"


def _decode(value):
    return value.decode() if isinstance(value, bytes) else str(value)


class GenotypeTable:
    """The variant x sample evidence rows of a callset."""

    def __init__(self, frame):
        self._frame = frame

    def __len__(self):
        return len(self._frame)

    @property
    def shape(self):
        return self._frame.shape

    def to_evidence_matrix(self):
        """Flat table of one row per variant x sample, keyed by id/SampleName."""
        return self._frame.copy()


class VariantDataset:
    """A structural-variant callset: variant attributes plus per-sample evidence."""

    def __init__(self, features_df=None, genotypes=None, header=None):
        self.features_df = features_df if features_df is not None else pd.DataFrame()
        self.gt = GenotypeTable(genotypes if genotypes is not None else pd.DataFrame())
        self.header = header

    @classmethod
    def load(cls, path):
        """Read a callset from an HDF5 file."""
        path = str(path)
        logger.info(f"reading variant dataset from {path}")

        # features is a pandas frame; let pandas rebuild it rather than
        # reassembling its block layout by hand, which differs between files.
        features = pd.read_hdf(path, key=f"{ROOT_GROUP}/features")

        with h5py.File(path, "r") as handle:
            group = handle[ROOT_GROUP]
            genotypes = group["genotypes"]

            columns = {name: genotypes["records"][name][:]
                       for name in genotypes["records"]}
            columns["id"] = [_decode(x) for x in genotypes["id"][:]]
            columns["SampleName"] = [_decode(x) for x in genotypes["samples"][:]]
            frame = pd.DataFrame(columns)

            header = None
            if "header" in group:
                header = json.loads(_decode(group["header"][0]))

        logger.info(f"loaded {len(features)} variants x "
                    f"{frame.SampleName.nunique() if len(frame) else 0} samples")
        return cls(features_df=features, genotypes=frame, header=header)

    @property
    def contigs(self):
        """(name, length) pairs declared by the source vcf, if it recorded any."""
        for block in self.header or []:
            # The contig block is the one holding (name, length) pairs.
            if (isinstance(block, (list, tuple)) and block
                    and isinstance(block[0], (list, tuple))
                    and len(block[0]) == 2 and isinstance(block[0][1], int)):
                return [(str(name), int(length)) for name, length in block]
        return []

    @property
    def shape(self):
        return (len(self.features_df), self.gt.shape[0])
