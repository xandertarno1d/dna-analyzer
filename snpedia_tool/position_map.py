"""
Build and manage the chromosome:position to rsID mapping.

This module creates a fast lookup table from SNPedia's GFF data,
allowing us to match VCF positions to rsIDs.
"""

import pickle
from pathlib import Path
from typing import Optional

from .fetch_snpedia import download_gff, parse_gff, get_cache_dir


def build_position_map(snps: list[dict]) -> dict:
    """
    Build a lookup dictionary: (chromosome, position) -> rsID

    Args:
        snps: List of SNP dicts from parse_gff()

    Returns:
        Dict mapping (chr, pos) tuples to rsID strings
    """
    position_map = {}

    for snp in snps:
        # Key is (chromosome, position) tuple
        # Store both with and without 'chr' prefix for flexibility
        chrom = snp['chromosome']  # Already normalized (no 'chr')
        pos = snp['position']
        rsid = snp['rsid']

        # Primary key without 'chr' prefix
        position_map[(chrom, pos)] = rsid

        # Also store with 'chr' prefix for VCFs that use it
        position_map[(f"chr{chrom}", pos)] = rsid

    return position_map


def save_position_map(position_map: dict, path: Optional[Path] = None) -> Path:
    """
    Save position map to a pickle file for fast loading.

    Args:
        position_map: The (chr, pos) -> rsID dictionary
        path: Where to save (default: cache/position_map.pkl)

    Returns:
        Path to the saved file
    """
    if path is None:
        path = get_cache_dir() / "position_map.pkl"

    print(f"Saving position map to {path}")
    with open(path, 'wb') as f:
        pickle.dump(position_map, f)

    # Also save a human-readable version for debugging
    txt_path = path.with_suffix('.txt')
    with open(txt_path, 'w') as f:
        f.write(f"# Position map: {len(position_map)} entries\n")
        f.write("# Format: chromosome:position -> rsID\n")
        f.write("#\n")
        # Just save first 1000 for reference
        for i, ((chrom, pos), rsid) in enumerate(position_map.items()):
            if i >= 1000:
                f.write(f"# ... and {len(position_map) - 1000} more\n")
                break
            if not str(chrom).startswith('chr'):  # Skip duplicates
                f.write(f"{chrom}:{pos}\t{rsid}\n")

    print(f"  Saved {len(position_map):,} entries")
    return path


def load_position_map(path: Optional[Path] = None) -> dict:
    """
    Load position map from pickle file.

    Args:
        path: Path to pickle file (default: cache/position_map.pkl)

    Returns:
        The (chr, pos) -> rsID dictionary
    """
    if path is None:
        path = get_cache_dir() / "position_map.pkl"

    if not path.exists():
        raise FileNotFoundError(f"Position map not found: {path}. Run build first.")

    print(f"Loading position map from {path}")
    with open(path, 'rb') as f:
        position_map = pickle.load(f)

    print(f"  Loaded {len(position_map):,} entries")
    return position_map


def get_or_build_position_map(force_rebuild: bool = False) -> dict:
    """
    Get the position map, building it if necessary.

    Args:
        force_rebuild: If True, rebuild even if cache exists

    Returns:
        The (chr, pos) -> rsID dictionary
    """
    cache_path = get_cache_dir() / "position_map.pkl"

    if cache_path.exists() and not force_rebuild:
        return load_position_map(cache_path)

    print("Building position map from SNPedia GFF...")

    # Download GFF if needed
    gff_path = download_gff(force=force_rebuild)

    # Parse GFF
    snps = parse_gff(gff_path)

    # Build map
    position_map = build_position_map(snps)

    # Save for next time
    save_position_map(position_map, cache_path)

    return position_map


def lookup_rsid(position_map: dict, chromosome: str, position: int) -> Optional[str]:
    """
    Look up rsID for a given chromosome and position.

    Args:
        position_map: The (chr, pos) -> rsID dictionary
        chromosome: Chromosome name (with or without 'chr' prefix)
        position: 1-based position

    Returns:
        rsID if found, None otherwise
    """
    # Try exact match first
    rsid = position_map.get((chromosome, position))
    if rsid:
        return rsid

    # Try with/without 'chr' prefix
    if chromosome.startswith('chr'):
        return position_map.get((chromosome[3:], position))
    else:
        return position_map.get((f"chr{chromosome}", position))


if __name__ == "__main__":
    # Test: build and query position map
    position_map = get_or_build_position_map()

    # Test some known SNPs
    test_positions = [
        ("1", 11856378, "rs1801133"),   # MTHFR C677T
        ("chr1", 11856378, "rs1801133"), # Same with chr prefix
        ("1", 11854476, "rs1801131"),   # MTHFR A1298C
        ("22", 19963748, "rs4680"),      # COMT
    ]

    print("\nTesting position lookups:")
    for chrom, pos, expected in test_positions:
        found = lookup_rsid(position_map, chrom, pos)
        status = "OK" if found == expected else f"MISMATCH (expected {expected})"
        print(f"  {chrom}:{pos} -> {found} {status}")
