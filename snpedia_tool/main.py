#!/usr/bin/env python3
"""
DNA Analyzer - Main CLI Entry Point

Analyzes WGS VCF files against SNPedia to generate health reports.

Usage:
    python -m snpedia_tool --vcf ~/OneDrive/dna/vcf/YOUR_FILE.vcf.gz
    python -m snpedia_tool --data-dir ~/OneDrive/dna
    python -m snpedia_tool --update-cache
"""

import argparse
import sys
from pathlib import Path

# Default data directory
DEFAULT_DATA_DIR = Path.home() / "OneDrive" / "dna"


def main():
    parser = argparse.ArgumentParser(
        description="Analyze DNA VCF files against SNPedia",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python -m snpedia_tool --vcf ~/OneDrive/dna/vcf/YOUR_FILE.vcf.gz
  python -m snpedia_tool --data-dir ~/OneDrive/dna
  python -m snpedia_tool --update-cache
  python -m snpedia_tool --report-only
        """
    )

    parser.add_argument(
        "--vcf",
        type=Path,
        help="Path to VCF file (can be .vcf or .vcf.gz)"
    )

    parser.add_argument(
        "--data-dir",
        type=Path,
        default=DEFAULT_DATA_DIR,
        help=f"Data directory for cache/output (default: {DEFAULT_DATA_DIR})"
    )

    parser.add_argument(
        "--update-cache",
        action="store_true",
        help="Re-download SNPedia data (GFF file)"
    )

    parser.add_argument(
        "--report-only",
        action="store_true",
        help="Generate report from cached matches (skip VCF processing)"
    )

    parser.add_argument(
        "--skip-interpret",
        action="store_true",
        help="Skip fetching interpretations from SNPedia API"
    )

    args = parser.parse_args()

    # Set up directories
    data_dir = args.data_dir.expanduser().resolve()
    cache_dir = data_dir / "cache"
    output_dir = data_dir / "output"
    vcf_dir = data_dir / "vcf"

    cache_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("DNA Analyzer - SNPedia Analysis Tool")
    print("=" * 60)
    print(f"Data directory: {data_dir}")
    print(f"Cache directory: {cache_dir}")
    print(f"Output directory: {output_dir}")
    print()

    # Import modules (after setting up paths)
    from .fetch_snpedia import download_gff, get_cache_dir
    from .position_map import get_or_build_position_map
    from .vcf_matcher import match_vcf_to_snpedia, save_matches
    from .interpreter import interpret_matches, enrich_with_categories
    from .report import generate_all_reports

    # Override default cache dir
    import snpedia_tool.fetch_snpedia as fetch_module
    fetch_module.DEFAULT_CACHE_DIR = cache_dir

    # Step 1: Update cache if requested
    if args.update_cache:
        print("\n[1/5] Updating SNPedia cache...")
        download_gff(force=True)
        get_or_build_position_map(force_rebuild=True)
        print("Cache updated successfully!")
        if not args.vcf and not args.report_only:
            return 0

    # Step 2: Build/load position map
    print("\n[2/5] Loading SNPedia position map...")
    position_map = get_or_build_position_map()

    # Step 3: Match VCF or load cached matches
    matches_file = cache_dir / "matches.json"

    if args.report_only and matches_file.exists():
        print("\n[3/5] Loading cached matches...")
        import json
        with open(matches_file) as f:
            matches = json.load(f)
        print(f"  Loaded {len(matches):,} cached matches")
    else:
        # Find VCF file
        vcf_path = args.vcf
        if not vcf_path:
            # Look for VCF files in data_dir/vcf/
            vcf_files = list(vcf_dir.glob("*.vcf.gz")) + list(vcf_dir.glob("*.vcf"))
            if vcf_files:
                vcf_path = vcf_files[0]
                print(f"  Auto-detected VCF: {vcf_path.name}")
            else:
                print(f"ERROR: No VCF file specified and none found in {vcf_dir}")
                print("Use --vcf to specify a VCF file")
                return 1

        vcf_path = vcf_path.expanduser().resolve()
        if not vcf_path.exists():
            print(f"ERROR: VCF file not found: {vcf_path}")
            return 1

        print(f"\n[3/5] Matching VCF against SNPedia...")
        print(f"  VCF: {vcf_path}")
        matches = match_vcf_to_snpedia(vcf_path, position_map)

        # Save matches
        import json
        with open(matches_file, 'w') as f:
            json.dump(matches, f, indent=2)
        print(f"  Saved {len(matches):,} matches to {matches_file}")

    if not matches:
        print("\nERROR: No SNPedia matches found in VCF!")
        print("This could mean:")
        print("  - VCF uses different chromosome naming (chr1 vs 1)")
        print("  - VCF positions don't overlap with SNPedia")
        return 1

    # Step 4: Fetch interpretations
    if args.skip_interpret:
        print("\n[4/5] Skipping interpretation (--skip-interpret)")
        interpreted = matches
    else:
        print("\n[4/5] Fetching interpretations from SNPedia...")
        print("  (This may take a while for first run - results are cached)")
        interpreted = interpret_matches(matches, delay=0.3)

    # Add categories
    interpreted = enrich_with_categories(interpreted)

    # Step 5: Generate reports
    print("\n[5/5] Generating reports...")
    reports = generate_all_reports(interpreted, output_dir, "dna_report")

    print("\n" + "=" * 60)
    print("ANALYSIS COMPLETE!")
    print("=" * 60)
    print(f"\nTotal SNPs analyzed: {len(interpreted):,}")
    print(f"High importance (magnitude >= 3): {len([s for s in interpreted if s.get('magnitude', 0) >= 3]):,}")
    print(f"\nReports generated:")
    print(f"  HTML: {reports['html']}")
    print(f"  JSON: {reports['json']}")
    print(f"  TSV:  {reports['tsv']}")
    print(f"\nOpen the HTML report in your browser to explore your results!")

    return 0


if __name__ == "__main__":
    sys.exit(main())
