"""
DNA file format parsers for 23andMe, AncestryDNA, FTDNA, MyHeritage.

All parsers return a list of dicts with keys: rsid, chromosome, position, genotype
"""

import csv
import gzip
from pathlib import Path
from typing import Iterator


def detect_format(file_path: Path) -> str:
    """Auto-detect DNA file format based on extension and content."""
    name = file_path.name.lower()

    # Check extension first
    if name.endswith('.vcf') or name.endswith('.vcf.gz'):
        return 'vcf'

    # Read first few lines to detect format
    opener = gzip.open if name.endswith('.gz') else open
    mode = 'rt' if name.endswith('.gz') else 'r'

    with opener(file_path, mode) as f:
        lines = []
        for i, line in enumerate(f):
            if i >= 20:
                break
            lines.append(line)

    content = ''.join(lines)

    # 23andMe: starts with # comments, then "rsid\tchromosome\tposition\tgenotype"
    if '# rsid\tchromosome\tposition\tgenotype' in content.lower():
        return '23andme'
    if 'rsid\tchromosome\tposition\tgenotype' in content.lower():
        return '23andme'

    # AncestryDNA: CSV with header "rsid,chromosome,position,allele1,allele2"
    if 'rsid,chromosome,position,allele1,allele2' in content.lower():
        return 'ancestry'

    # FTDNA: CSV with header "RSID,CHROMOSOME,POSITION,RESULT"
    if 'rsid,chromosome,position,result' in content.lower():
        return 'ftdna'

    # MyHeritage: CSV with quoted fields "RSID","CHROMOSOME","POSITION","RESULT"
    if '"rsid","chromosome","position","result"' in content.lower():
        return 'myheritage'

    # Check if it looks like a VCF
    if content.startswith('##fileformat=VCF'):
        return 'vcf'

    # Try to detect by structure
    for line in lines:
        if line.startswith('#'):
            continue
        parts = line.strip().split('\t')
        if len(parts) >= 4 and parts[0].startswith('rs'):
            return '23andme'
        parts = line.strip().split(',')
        if len(parts) >= 4 and parts[0].startswith('rs'):
            return 'ancestry'
        break

    raise ValueError(f"Could not detect format of {file_path}")


def parse_23andme(file_path: Path) -> Iterator[dict]:
    """
    Parse 23andMe raw data format.

    Format:
    # rsid  chromosome  position  genotype
    rs4477212  1  82154  AA
    rs3094315  1  752566  AG
    """
    opener = gzip.open if str(file_path).endswith('.gz') else open
    mode = 'rt' if str(file_path).endswith('.gz') else 'r'

    with opener(file_path, mode) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            parts = line.split('\t')
            if len(parts) < 4:
                continue

            rsid, chrom, pos, genotype = parts[0], parts[1], parts[2], parts[3]

            # Skip non-rsID entries (like internal IDs)
            if not rsid.startswith('rs'):
                continue

            # Skip no-calls
            if genotype == '--' or genotype == '00':
                continue

            yield {
                'rsid': rsid,
                'chromosome': chrom,
                'position': int(pos),
                'genotype': genotype
            }


def parse_ancestry(file_path: Path) -> Iterator[dict]:
    """
    Parse AncestryDNA raw data format.

    Format (CSV):
    rsid,chromosome,position,allele1,allele2
    rs4477212,1,82154,A,A
    rs3094315,1,752566,A,G
    """
    opener = gzip.open if str(file_path).endswith('.gz') else open
    mode = 'rt' if str(file_path).endswith('.gz') else 'r'

    with opener(file_path, mode) as f:
        # Skip comment lines
        for line in f:
            if not line.startswith('#'):
                # This is the header or first data line
                break

        # Reset and use csv reader
        f.seek(0)

        # Skip comments again
        lines = (line for line in f if not line.startswith('#'))
        reader = csv.DictReader(lines)

        for row in reader:
            rsid = row.get('rsid', row.get('RSID', ''))
            if not rsid.startswith('rs'):
                continue

            allele1 = row.get('allele1', row.get('ALLELE1', ''))
            allele2 = row.get('allele2', row.get('ALLELE2', ''))

            # Skip no-calls
            if allele1 == '0' or allele2 == '0':
                continue

            genotype = allele1 + allele2

            yield {
                'rsid': rsid,
                'chromosome': row.get('chromosome', row.get('CHROMOSOME', '')),
                'position': int(row.get('position', row.get('POSITION', 0))),
                'genotype': genotype
            }


def parse_ftdna(file_path: Path) -> Iterator[dict]:
    """
    Parse FamilyTreeDNA raw data format.

    Format (CSV):
    RSID,CHROMOSOME,POSITION,RESULT
    rs4477212,1,82154,AA
    """
    opener = gzip.open if str(file_path).endswith('.gz') else open
    mode = 'rt' if str(file_path).endswith('.gz') else 'r'

    with opener(file_path, mode) as f:
        # Skip comment lines
        lines = (line for line in f if not line.startswith('#'))
        reader = csv.DictReader(lines)

        for row in reader:
            rsid = row.get('RSID', row.get('rsid', ''))
            if not rsid.startswith('rs'):
                continue

            genotype = row.get('RESULT', row.get('result', ''))

            # Skip no-calls
            if genotype == '--' or not genotype:
                continue

            yield {
                'rsid': rsid,
                'chromosome': row.get('CHROMOSOME', row.get('chromosome', '')),
                'position': int(row.get('POSITION', row.get('position', 0))),
                'genotype': genotype
            }


def parse_myheritage(file_path: Path) -> Iterator[dict]:
    """
    Parse MyHeritage raw data format.

    Format (CSV with quoted fields):
    "RSID","CHROMOSOME","POSITION","RESULT"
    "rs4477212","1","82154","AA"
    """
    opener = gzip.open if str(file_path).endswith('.gz') else open
    mode = 'rt' if str(file_path).endswith('.gz') else 'r'

    with opener(file_path, mode) as f:
        # Skip comment lines
        lines = (line for line in f if not line.startswith('#'))
        reader = csv.DictReader(lines)

        for row in reader:
            rsid = row.get('RSID', row.get('rsid', ''))
            if not rsid.startswith('rs'):
                continue

            genotype = row.get('RESULT', row.get('result', ''))

            # Skip no-calls
            if genotype == '--' or not genotype:
                continue

            yield {
                'rsid': rsid,
                'chromosome': row.get('CHROMOSOME', row.get('chromosome', '')),
                'position': int(row.get('POSITION', row.get('position', 0))),
                'genotype': genotype
            }


def parse_dna_file(file_path: Path) -> list[dict]:
    """
    Parse any supported DNA file format.

    Returns list of dicts with keys: rsid, chromosome, position, genotype
    """
    file_path = Path(file_path)

    if not file_path.exists():
        raise FileNotFoundError(f"File not found: {file_path}")

    format_type = detect_format(file_path)

    parsers = {
        '23andme': parse_23andme,
        'ancestry': parse_ancestry,
        'ftdna': parse_ftdna,
        'myheritage': parse_myheritage,
    }

    if format_type == 'vcf':
        raise ValueError("VCF files should be processed with vcf_matcher.py")

    parser = parsers.get(format_type)
    if not parser:
        raise ValueError(f"Unsupported format: {format_type}")

    print(f"Detected format: {format_type}")
    return list(parser(file_path))
