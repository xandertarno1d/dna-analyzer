"""pytest fixtures for DNA analyzer tests."""

import pytest
from pathlib import Path


@pytest.fixture
def samples_dir():
    """Return path to sample DNA files."""
    return Path(__file__).parent / "samples"


@pytest.fixture
def sample_23andme(samples_dir):
    """Return path to sample 23andMe file."""
    return samples_dir / "sample_23andme.txt"


@pytest.fixture
def sample_ancestry(samples_dir):
    """Return path to sample AncestryDNA file."""
    return samples_dir / "sample_ancestry.txt"


@pytest.fixture
def sample_ftdna(samples_dir):
    """Return path to sample FTDNA file."""
    return samples_dir / "sample_ftdna.csv"


@pytest.fixture
def sample_myheritage(samples_dir):
    """Return path to sample MyHeritage file."""
    return samples_dir / "sample_myheritage.csv"


@pytest.fixture
def sample_vcf(samples_dir):
    """Return path to sample VCF file."""
    return samples_dir / "sample.vcf"


# Expected SNPs in all sample files
EXPECTED_SNPS = {
    'rs1801133': 'CT',  # MTHFR C677T
    'rs1801131': 'AC',  # MTHFR A1298C
    'rs4680': 'AG',     # COMT Val158Met
    'rs1815739': 'CC',  # ACTN3
    'rs429358': 'TT',   # APOE
    'rs7412': 'CC',     # APOE
    'rs1800497': 'AG',  # DRD2
    'rs4988235': 'CT',  # Lactase
    'rs762551': 'AC',   # CYP1A2 caffeine
    'rs1799971': 'AG',  # OPRM1
}
