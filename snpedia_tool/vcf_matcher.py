"""
Match VCF file positions against the SNPedia position map.

Streams through a VCF file and identifies variants that have
corresponding entries in SNPedia.
"""

import gzip
from pathlib import Path
from typing import Generator, Optional

from .position_map import get_or_build_position_map, lookup_rsid


def convert_genotype(ref: str, alt: str, gt: str) -> Optional[str]:
    """
    Convert VCF genotype notation to actual bases.

    Args:
        ref: Reference allele (e.g., 'G')
        alt: Alternate allele(s) (e.g., 'A' or 'A,C')
        gt: Genotype string (e.g., '0/1', '1/1', '0|1')

    Returns:
        Genotype as bases (e.g., 'GA', 'AA') or None if invalid
    """
    # Build allele list: [ref, alt1, alt2, ...]
    alleles = [ref] + alt.split(',')

    # Parse genotype (handle both / and | separators)
    separator = '|' if '|' in gt else '/'
    try:
        indices = gt.split(separator)
        idx1 = int(indices[0])
        idx2 = int(indices[1])

        base1 = alleles[idx1]
        base2 = alleles[idx2]

        # Sort alphabetically for consistency
        return ''.join(sorted([base1, base2]))

    except (ValueError, IndexError):
        return None


def stream_vcf(vcf_path: Path) -> Generator[dict, None, None]:
    """
    Stream through a VCF file, yielding one variant at a time.

    Handles both gzipped and plain text VCF files.

    Yields:
        Dict with: chromosome, position, ref, alt, genotype, quality, filter
    """
    # Open file (gzipped or plain)
    if str(vcf_path).endswith('.gz'):
        file_handle = gzip.open(vcf_path, 'rt')
    else:
        file_handle = open(vcf_path, 'r')

    with file_handle as f:
        for line in f:
            # Skip header lines
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue

            try:
                chrom = fields[0]
                pos = int(fields[1])
                rsid_vcf = fields[2]  # Usually '.' in our case
                ref = fields[3]
                alt = fields[4]
                qual = fields[5]
                filt = fields[6]
                info = fields[7]
                fmt = fields[8]
                sample = fields[9]

                # Extract genotype from sample column
                format_fields = fmt.split(':')
                sample_fields = sample.split(':')

                try:
                    gt_idx = format_fields.index('GT')
                    gt_raw = sample_fields[gt_idx]
                except ValueError:
                    gt_raw = sample_fields[0] if sample_fields else None

                # Convert to bases
                genotype = convert_genotype(ref, alt, gt_raw) if gt_raw else None

                yield {
                    'chromosome': chrom,
                    'position': pos,
                    'rsid_vcf': rsid_vcf,
                    'ref': ref,
                    'alt': alt,
                    'genotype': genotype,
                    'genotype_raw': gt_raw,
                    'quality': qual,
                    'filter': filt
                }

            except (ValueError, IndexError):
                continue


def match_vcf_to_snpedia(vcf_path: Path, position_map: Optional[dict] = None) -> list[dict]:
    """
    Match a VCF file against SNPedia positions.

    Args:
        vcf_path: Path to VCF file (can be gzipped)
        position_map: Pre-loaded position map (or None to load/build)

    Returns:
        List of matched variants with rsID and genotype
    """
    # Load position map if not provided
    if position_map is None:
        position_map = get_or_build_position_map()

    matches = []
    total_variants = 0
    snp_only_count = 0

    print(f"Matching VCF against SNPedia positions...")
    print(f"  VCF file: {vcf_path}")

    for variant in stream_vcf(vcf_path):
        total_variants += 1

        # Skip indels (only match SNPs)
        if len(variant['ref']) > 1 or len(variant['alt'].split(',')[0]) > 1:
            continue

        snp_only_count += 1

        # Look up position in SNPedia map
        rsid = lookup_rsid(position_map, variant['chromosome'], variant['position'])

        if rsid:
            matches.append({
                'rsid': rsid,
                'chromosome': variant['chromosome'],
                'position': variant['position'],
                'ref': variant['ref'],
                'alt': variant['alt'],
                'genotype': variant['genotype'],
                'genotype_raw': variant['genotype_raw'],
                'quality': variant['quality'],
                'filter': variant['filter']
            })

        # Progress indicator
        if total_variants % 500000 == 0:
            print(f"\r  Processed {total_variants:,} variants, found {len(matches):,} SNPedia matches...", end="", flush=True)

    print(f"\r  Processed {total_variants:,} total variants")
    print(f"  SNPs only: {snp_only_count:,}")
    print(f"  SNPedia matches: {len(matches):,}")

    return matches


def save_matches(matches: list[dict], output_path: Path) -> None:
    """
    Save matched variants to a TSV file.

    Args:
        matches: List of matched variants
        output_path: Where to save
    """
    import json

    # Save as JSON
    json_path = output_path.with_suffix('.json')
    with open(json_path, 'w') as f:
        json.dump(matches, f, indent=2)
    print(f"Saved matches to {json_path}")

    # Save as TSV
    tsv_path = output_path.with_suffix('.tsv')
    with open(tsv_path, 'w') as f:
        f.write("rsid\tchromosome\tposition\tgenotype\tref\talt\tquality\tfilter\n")
        for m in matches:
            f.write(f"{m['rsid']}\t{m['chromosome']}\t{m['position']}\t{m['genotype']}\t{m['ref']}\t{m['alt']}\t{m['quality']}\t{m['filter']}\n")
    print(f"Saved matches to {tsv_path}")


if __name__ == "__main__":
    import sys

    # Default VCF path
    default_vcf = Path(__file__).parent.parent / "vcf" / "Miro_Bucko_nucleus_dna_download_vcf_NU-EDPW-0304.vcf.gz"

    vcf_path = Path(sys.argv[1]) if len(sys.argv) > 1 else default_vcf

    if not vcf_path.exists():
        print(f"VCF file not found: {vcf_path}")
        sys.exit(1)

    # Match VCF
    matches = match_vcf_to_snpedia(vcf_path)

    # Save results
    output_path = Path(__file__).parent.parent / "output" / "matches"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    save_matches(matches, output_path)

    # Show sample matches
    print(f"\nSample matches:")
    for m in matches[:10]:
        print(f"  {m['rsid']}: {m['chromosome']}:{m['position']} {m['genotype']}")
