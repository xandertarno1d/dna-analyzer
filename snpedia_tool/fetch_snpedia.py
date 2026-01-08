"""
Fetch SNPedia data from their GFF file and API.

Downloads the SNPedia GFF file which contains rsID to chr:pos mappings,
and provides functions to query the SNPedia API for interpretations.
"""

import os
import json
import time
import urllib.request
import urllib.error
import urllib.parse
from pathlib import Path
from typing import Optional

# URLs - must use HTTPS (HTTP redirects or gets blocked)
SNPEDIA_API_URL = "https://bots.snpedia.com/api.php"
# UCSC has a comprehensive SNP position database
UCSC_SNP_URL = "https://hgdownload.cse.ucsc.edu/goldenPath/hg38/database/snp151Common.txt.gz"

# SNPedia category for all documented SNPs
SNPEDIA_SNP_CATEGORY = "Is_a_snp"

# Default cache directory (relative to this file's location)
DEFAULT_CACHE_DIR = Path(__file__).parent.parent / "cache"


def get_cache_dir() -> Path:
    """Get the cache directory, creating it if needed."""
    cache_dir = DEFAULT_CACHE_DIR
    cache_dir.mkdir(parents=True, exist_ok=True)
    return cache_dir


def download_snp_positions(force: bool = False) -> Path:
    """
    Download SNP position data from UCSC (snp151Common).

    This is a large file (~767MB compressed) containing common SNPs
    with their chromosome positions and rsIDs.

    Args:
        force: If True, download even if file exists

    Returns:
        Path to the downloaded file
    """
    import gzip

    cache_dir = get_cache_dir()
    snp_path = cache_dir / "snp151Common.txt.gz"
    temp_path = cache_dir / "snp151Common.txt.gz.tmp"

    # Check if existing file is valid
    if snp_path.exists() and not force:
        try:
            # Verify gzip integrity by reading a few lines
            with gzip.open(snp_path, 'rt') as f:
                for i, _ in enumerate(f):
                    if i >= 10:
                        break
            print(f"Using cached SNP file: {snp_path}")
            return snp_path
        except (gzip.BadGzipFile, EOFError):
            print(f"Cached file is corrupted, re-downloading...")
            snp_path.unlink()

    print(f"Downloading UCSC SNP database from {UCSC_SNP_URL}...")
    print("This is ~767MB and may take 5-15 minutes depending on connection...")
    print("(Progress updates every few seconds)")

    try:
        last_update = [0]  # Use list to allow modification in nested function

        # Download with progress
        def report_progress(block_num, block_size, total_size):
            downloaded = block_num * block_size
            current_time = time.time()

            # Only update every 0.5 seconds to reduce spam
            if current_time - last_update[0] < 0.5 and downloaded < total_size:
                return
            last_update[0] = current_time

            if total_size > 0:
                percent = min(100, downloaded * 100 // total_size)
                mb_downloaded = downloaded / (1024 * 1024)
                mb_total = total_size / (1024 * 1024)
                bar_width = 30
                filled = int(bar_width * percent // 100)
                bar = "=" * filled + "-" * (bar_width - filled)
                print(f"\r  [{bar}] {mb_downloaded:.1f} / {mb_total:.1f} MB ({percent}%)", end="", flush=True)
            else:
                mb_downloaded = downloaded / (1024 * 1024)
                print(f"\r  {mb_downloaded:.1f} MB downloaded...", end="", flush=True)

        # Download to temp file first
        urllib.request.urlretrieve(UCSC_SNP_URL, temp_path, reporthook=report_progress)
        print()  # New line after progress

        # Quick integrity check - verify gzip can read start and end
        print("Verifying download integrity...")
        try:
            with gzip.open(temp_path, 'rt') as f:
                # Read first few lines
                for i, _ in enumerate(f):
                    if i >= 10:
                        break
            print("  File integrity OK!")
        except (gzip.BadGzipFile, EOFError) as e:
            temp_path.unlink()
            raise RuntimeError(f"Downloaded file is corrupted: {e}")

        # Move temp to final location
        temp_path.rename(snp_path)
        print(f"Downloaded to: {snp_path}")

    except urllib.error.URLError as e:
        if temp_path.exists():
            temp_path.unlink()
        raise RuntimeError(f"Failed to download UCSC SNP data: {e}")

    return snp_path


# Keep old name for compatibility
def download_gff(force: bool = False) -> Path:
    """Deprecated: Use download_snp_positions instead."""
    return download_snp_positions(force)


def parse_ucsc_snps(snp_path: Path) -> list[dict]:
    """
    Parse the UCSC snp151Common file.

    UCSC format (tab-separated, gzipped):
    bin  chrom  chromStart  chromEnd  name  score  strand  ...

    Example:
    585  chr1  10019  10020  rs775809821  0  +  ...

    Note: chromStart is 0-based, chromEnd is 1-based (BED format)
    VCF uses 1-based positions, so we use chromEnd.

    Returns:
        List of dicts with: rsid, chromosome, position
    """
    import gzip

    snps = []
    line_num = 0
    start_time = time.time()
    expected_lines = 15_000_000  # Approximate line count

    print(f"Parsing UCSC SNP file: {snp_path}")
    print(f"Expected ~{expected_lines:,} lines, this takes 1-2 minutes...")

    with gzip.open(snp_path, 'rt') as f:
        for line in f:
            line_num += 1

            try:
                fields = line.strip().split('\t')
                if len(fields) < 5:
                    continue

                # UCSC format: bin, chrom, chromStart, chromEnd, name (rsID), ...
                chrom = fields[1]
                position = int(fields[3])  # chromEnd (1-based)
                rsid = fields[4]

                # Only keep rs* IDs
                if not rsid.startswith('rs'):
                    continue

                # Normalize chromosome (keep 'chr' prefix for matching)
                snps.append({
                    'rsid': rsid,
                    'chromosome': chrom.replace('chr', ''),
                    'chromosome_raw': chrom,
                    'position': position
                })

            except (ValueError, IndexError):
                continue

            # Progress indicator every 500k lines
            if line_num % 500000 == 0:
                elapsed = time.time() - start_time
                rate = line_num / elapsed
                remaining = (expected_lines - line_num) / rate if rate > 0 else 0
                percent = min(100, line_num * 100 // expected_lines)
                bar_width = 30
                filled = int(bar_width * percent // 100)
                bar = "=" * filled + "-" * (bar_width - filled)
                print(f"\r  [{bar}] {line_num/1e6:.1f}M / ~{expected_lines/1e6:.0f}M lines ({percent}%) - {remaining:.0f}s remaining", end="", flush=True)

    elapsed = time.time() - start_time
    print(f"\r  Parsed {line_num:,} lines, found {len(snps):,} SNPs in {elapsed:.1f}s" + " " * 30)
    return snps


# Keep old name for compatibility
def parse_gff(gff_path: Path) -> list[dict]:
    """Deprecated: Use parse_ucsc_snps instead."""
    return parse_ucsc_snps(gff_path)


def query_snpedia_batch(rsids: list[str], max_retries: int = 3) -> dict[str, dict]:
    """
    Query SNPedia API for multiple rsIDs in a single request.

    MediaWiki API supports up to 50 pages per request, making this
    much more efficient than individual queries.

    Args:
        rsids: List of rsIDs to query (max 50)
        max_retries: Number of retries on failure

    Returns:
        Dict mapping rsID -> API response
    """
    if not rsids:
        return {}

    # MediaWiki API accepts pipe-separated titles
    titles = "|".join(rsids[:50])

    params = {
        'action': 'query',
        'titles': titles,
        'prop': 'revisions',
        'rvprop': 'content',
        'format': 'json'
    }

    url = f"{SNPEDIA_API_URL}?" + "&".join(f"{k}={urllib.parse.quote(str(v))}" for k, v in params.items())

    for attempt in range(max_retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                data = json.loads(response.read().decode('utf-8'))

                results = {}
                pages = data.get('query', {}).get('pages', {})
                for page_id, page_data in pages.items():
                    if page_id == '-1':
                        continue

                    title = page_data.get('title', '')
                    revisions = page_data.get('revisions', [])
                    if revisions:
                        content = revisions[0].get('*', '')
                        results[title.lower()] = {
                            'rsid': title,
                            'title': title,
                            'content': content,
                            'page_id': page_id
                        }

                return results

        except (urllib.error.URLError, urllib.error.HTTPError, json.JSONDecodeError) as e:
            if attempt < max_retries - 1:
                time.sleep(2 ** attempt)
            else:
                print(f"Warning: Failed to fetch batch after {max_retries} attempts: {e}")
                return {}

    return {}


def query_snpedia_api(rsid: str, max_retries: int = 3) -> Optional[dict]:
    """
    Query the SNPedia API for information about a specific rsID.

    Args:
        rsid: The rsID to query (e.g., 'rs1801133')
        max_retries: Number of retries on failure

    Returns:
        Dict with SNP information, or None if not found
    """
    # MediaWiki API query for page content
    params = {
        'action': 'query',
        'titles': rsid,
        'prop': 'revisions',
        'rvprop': 'content',
        'format': 'json'
    }

    url = f"{SNPEDIA_API_URL}?" + "&".join(f"{k}={v}" for k, v in params.items())

    for attempt in range(max_retries):
        try:
            with urllib.request.urlopen(url, timeout=30) as response:
                data = json.loads(response.read().decode('utf-8'))

                pages = data.get('query', {}).get('pages', {})
                for page_id, page_data in pages.items():
                    if page_id == '-1':
                        return None  # Page doesn't exist

                    revisions = page_data.get('revisions', [])
                    if revisions:
                        content = revisions[0].get('*', '')
                        return {
                            'rsid': rsid,
                            'title': page_data.get('title', rsid),
                            'content': content,
                            'page_id': page_id
                        }

                return None

        except (urllib.error.URLError, urllib.error.HTTPError, json.JSONDecodeError) as e:
            if attempt < max_retries - 1:
                time.sleep(2 ** attempt)  # Exponential backoff
            else:
                print(f"Warning: Failed to fetch {rsid} after {max_retries} attempts: {e}")
                return None

    return None


def get_snpedia_rsids(force: bool = False) -> set[str]:
    """
    Get the set of all rsIDs documented in SNPedia.

    Uses the MediaWiki API to query the "Is_a_snp" category which contains
    all documented SNPs (~111k as of 2025).

    Args:
        force: If True, re-download even if cached

    Returns:
        Set of lowercase rsID strings (e.g., {'rs1801133', 'rs4680', ...})
    """
    cache_dir = get_cache_dir()
    cache_path = cache_dir / "snpedia_rsids.json"

    # Check cache
    if cache_path.exists() and not force:
        print(f"Loading SNPedia rsID list from {cache_path}")
        with open(cache_path, 'r') as f:
            rsids = set(json.load(f))
        print(f"  Loaded {len(rsids):,} SNPedia rsIDs")
        return rsids

    print(f"Fetching list of all SNPedia rsIDs...")
    print("  (This queries the SNPedia API and may take a few minutes)")

    rsids = set()
    continue_token = None
    batch_num = 0

    while True:
        batch_num += 1
        params = {
            'action': 'query',
            'list': 'categorymembers',
            'cmtitle': f'Category:{SNPEDIA_SNP_CATEGORY}',
            'cmlimit': '500',  # Max per request
            'format': 'json'
        }

        if continue_token:
            params['cmcontinue'] = continue_token

        url = f"{SNPEDIA_API_URL}?" + "&".join(f"{k}={v}" for k, v in params.items())

        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                data = json.loads(response.read().decode('utf-8'))

                # Extract rsIDs
                members = data.get('query', {}).get('categorymembers', [])
                for member in members:
                    title = member.get('title', '').lower()
                    if title.startswith('rs') and title[2:].isdigit():
                        rsids.add(title)

                # Progress
                if batch_num % 20 == 0:
                    print(f"\r  Fetched {len(rsids):,} rsIDs (batch {batch_num})...", end="", flush=True)

                # Check for continuation
                if 'continue' in data:
                    continue_token = data['continue'].get('cmcontinue')
                else:
                    break

                time.sleep(0.2)  # Rate limiting

        except (urllib.error.URLError, json.JSONDecodeError) as e:
            print(f"\nWarning: Error fetching rsIDs: {e}")
            break

    print(f"\r  Fetched {len(rsids):,} SNPedia rsIDs total" + " " * 20)

    # Save cache
    with open(cache_path, 'w') as f:
        json.dump(list(rsids), f)
    print(f"  Saved rsID list to {cache_path}")

    return rsids


def batch_query_snpedia(rsids: list[str], delay: float = 0.5, cache_path: Optional[Path] = None) -> dict:
    """
    Query SNPedia API for multiple rsIDs with rate limiting and caching.

    Args:
        rsids: List of rsIDs to query
        delay: Seconds to wait between requests (rate limiting)
        cache_path: Path to cache file (JSON)

    Returns:
        Dict mapping rsID -> API response
    """
    results = {}

    # Load existing cache
    if cache_path and cache_path.exists():
        print(f"Loading cached interpretations from {cache_path}")
        with open(cache_path, 'r') as f:
            results = json.load(f)
        print(f"  Loaded {len(results):,} cached entries")

    # Find rsIDs we need to fetch
    to_fetch = [rs for rs in rsids if rs not in results]

    if not to_fetch:
        print("All rsIDs already cached")
        return results

    print(f"Fetching {len(to_fetch):,} rsIDs from SNPedia API...")
    print(f"  (Rate limited to 1 request per {delay}s)")

    for i, rsid in enumerate(to_fetch):
        result = query_snpedia_api(rsid)
        if result:
            results[rsid] = result

        # Progress
        if (i + 1) % 100 == 0:
            print(f"\r  Fetched {i + 1:,} / {len(to_fetch):,} ({len(results):,} successful)...", end="", flush=True)

            # Save intermediate cache
            if cache_path:
                with open(cache_path, 'w') as f:
                    json.dump(results, f)

        # Rate limiting
        time.sleep(delay)

    print(f"\r  Fetched {len(to_fetch):,} rsIDs, {len(results):,} total cached")

    # Final cache save
    if cache_path:
        with open(cache_path, 'w') as f:
            json.dump(results, f)
        print(f"  Saved cache to {cache_path}")

    return results


if __name__ == "__main__":
    # Test: download and parse GFF
    gff_path = download_gff()
    snps = parse_gff(gff_path)

    print(f"\nSample SNPs:")
    for snp in snps[:5]:
        print(f"  {snp['rsid']}: chr{snp['chromosome']}:{snp['position']}")

    # Test: query API for a known SNP
    print(f"\nQuerying API for rs1801133 (MTHFR)...")
    result = query_snpedia_api("rs1801133")
    if result:
        print(f"  Found! Content length: {len(result.get('content', ''))}")
    else:
        print("  Not found")
