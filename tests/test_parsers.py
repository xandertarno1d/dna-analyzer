"""Tests for DNA file format parsers."""

import pytest
from snpedia_tool.parsers import (
    detect_format,
    parse_23andme,
    parse_ancestry,
    parse_ftdna,
    parse_myheritage,
    parse_dna_file,
)
from tests.conftest import EXPECTED_SNPS


class TestFormatDetection:
    """Test auto-detection of DNA file formats."""

    def test_detect_23andme(self, sample_23andme):
        assert detect_format(sample_23andme) == '23andme'

    def test_detect_ancestry(self, sample_ancestry):
        assert detect_format(sample_ancestry) == 'ancestry'

    def test_detect_ftdna(self, sample_ftdna):
        assert detect_format(sample_ftdna) == 'ftdna'

    def test_detect_myheritage(self, sample_myheritage):
        assert detect_format(sample_myheritage) == 'myheritage'

    def test_detect_vcf(self, sample_vcf):
        assert detect_format(sample_vcf) == 'vcf'


class TestParsers:
    """Test individual format parsers."""

    def test_parse_23andme(self, sample_23andme):
        results = list(parse_23andme(sample_23andme))
        assert len(results) == 10

        # Check MTHFR is present
        mthfr = next(r for r in results if r['rsid'] == 'rs1801133')
        assert mthfr['genotype'] == 'CT'
        assert mthfr['chromosome'] == '1'
        assert mthfr['position'] == 11856378

    def test_parse_ancestry(self, sample_ancestry):
        results = list(parse_ancestry(sample_ancestry))
        assert len(results) == 10

        mthfr = next(r for r in results if r['rsid'] == 'rs1801133')
        assert mthfr['genotype'] == 'CT'

    def test_parse_ftdna(self, sample_ftdna):
        results = list(parse_ftdna(sample_ftdna))
        assert len(results) == 10

        mthfr = next(r for r in results if r['rsid'] == 'rs1801133')
        assert mthfr['genotype'] == 'CT'

    def test_parse_myheritage(self, sample_myheritage):
        results = list(parse_myheritage(sample_myheritage))
        assert len(results) == 10

        mthfr = next(r for r in results if r['rsid'] == 'rs1801133')
        assert mthfr['genotype'] == 'CT'


class TestParseDnaFile:
    """Test the unified parse_dna_file function."""

    def test_parse_23andme_unified(self, sample_23andme):
        results = parse_dna_file(sample_23andme)
        assert len(results) == 10
        rsids = {r['rsid']: r['genotype'] for r in results}
        for rsid, genotype in EXPECTED_SNPS.items():
            assert rsids.get(rsid) == genotype, f"{rsid} mismatch"

    def test_parse_ancestry_unified(self, sample_ancestry):
        results = parse_dna_file(sample_ancestry)
        assert len(results) == 10

    def test_parse_ftdna_unified(self, sample_ftdna):
        results = parse_dna_file(sample_ftdna)
        assert len(results) == 10

    def test_parse_myheritage_unified(self, sample_myheritage):
        results = parse_dna_file(sample_myheritage)
        assert len(results) == 10

    def test_vcf_raises_error(self, sample_vcf):
        with pytest.raises(ValueError, match="VCF files should be processed"):
            parse_dna_file(sample_vcf)

    def test_file_not_found(self):
        with pytest.raises(FileNotFoundError):
            parse_dna_file("/nonexistent/file.txt")
