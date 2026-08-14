"""Reading structural-variant callsets for the annotation platform."""

from svdata.dataset import GenotypeTable, VariantDataset
from svdata.logging import get_logger, set_level

__all__ = ["VariantDataset", "GenotypeTable", "get_logger", "set_level"]
