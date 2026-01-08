"""
Interpret SNPedia data for matched variants.

Parses SNPedia wikitext to extract meaningful information like
magnitude, summary, genotype interpretations, and categories.
"""

import re
import json
import time
import os
from pathlib import Path
from typing import Optional
from concurrent.futures import ThreadPoolExecutor, as_completed

from .fetch_snpedia import query_snpedia_api, query_snpedia_batch, get_cache_dir, get_snpedia_rsids


def parse_snpedia_wikitext(content: str) -> dict:
    """
    Parse SNPedia wikitext to extract structured information.

    SNPedia uses MediaWiki templates like:
    {{Rsnum
    |rsid=rs1801133
    |Gene=MTHFR
    |Chromosome=1
    |position=11856378
    |Orientation=plus
    |Summary=...
    }}

    And genotype pages have:
    {{Genotype
    |rsid=rs1801133
    |allele1=A
    |allele2=A
    |magnitude=3
    |repute=bad
    |summary=...
    }}

    Args:
        content: Raw wikitext from SNPedia

    Returns:
        Dict with parsed fields
    """
    result = {
        'gene': None,
        'chromosome': None,
        'position': None,
        'orientation': None,
        'summary': None,
        'magnitude': 0,
        'repute': None,
        'categories': [],
        'genotypes': {},
        'raw_content': content
    }

    if not content:
        return result

    # Extract template parameters
    # Pattern: |key=value (may span multiple lines until next |)
    param_pattern = r'\|(\w+)=([^|}\n]+(?:\n(?!\||\}).*)*)'

    for match in re.finditer(param_pattern, content, re.IGNORECASE):
        key = match.group(1).lower().strip()
        value = match.group(2).strip()

        if key == 'gene':
            result['gene'] = value
        elif key == 'chromosome':
            result['chromosome'] = value
        elif key in ('position', 'pos'):
            try:
                result['position'] = int(value.replace(',', ''))
            except ValueError:
                pass
        elif key == 'orientation':
            result['orientation'] = value.lower()
        elif key == 'summary':
            result['summary'] = clean_wikitext(value)
        elif key == 'magnitude':
            try:
                result['magnitude'] = float(value)
            except ValueError:
                pass
        elif key == 'repute':
            result['repute'] = value.lower()

    # Extract categories [[Category:Name]]
    cat_pattern = r'\[\[Category:([^\]]+)\]\]'
    result['categories'] = re.findall(cat_pattern, content, re.IGNORECASE)

    # Look for genotype references like (A;A), (A;G), etc.
    geno_pattern = r'\(([ACGT]);([ACGT])\)'
    for match in re.finditer(geno_pattern, content):
        g1, g2 = match.groups()
        genotype = ''.join(sorted([g1, g2]))
        if genotype not in result['genotypes']:
            result['genotypes'][genotype] = {'found': True}

    # If no summary found, try to extract useful text from after the templates
    if not result['summary']:
        # Remove all {{ }} templates (including nested)
        text = content
        while '{{' in text:
            text = re.sub(r'\{\{[^{}]*\}\}', '', text)

        # Clean up the remaining text
        text = clean_wikitext(text)

        # Only use if it's meaningful (more than just whitespace/punctuation)
        if text and len(text) > 20:
            # Truncate if too long
            if len(text) > 300:
                text = text[:297] + '...'
            result['summary'] = text

    return result


def clean_wikitext(text: str) -> str:
    """
    Remove wiki markup from text.

    Args:
        text: Raw wikitext

    Returns:
        Clean plain text
    """
    if not text:
        return ""

    # Remove [[ ]] links, keeping the display text
    text = re.sub(r'\[\[(?:[^|\]]*\|)?([^\]]+)\]\]', r'\1', text)

    # Remove {{ }} templates
    text = re.sub(r'\{\{[^}]+\}\}', '', text)

    # Remove HTML tags
    text = re.sub(r'<[^>]+>', '', text)

    # Remove multiple whitespace
    text = re.sub(r'\s+', ' ', text)

    return text.strip()


def get_genotype_interpretation(rsid: str, genotype: str, cache: dict) -> Optional[dict]:
    """
    Get interpretation for a specific genotype.

    SNPedia has separate pages for each genotype, e.g., Rs1801133(A;A)

    Args:
        rsid: The rsID (e.g., 'rs1801133')
        genotype: The genotype as sorted bases (e.g., 'AA', 'AG')
        cache: Cache dict to store/retrieve results

    Returns:
        Dict with genotype-specific interpretation
    """
    # Format genotype page name: Rs1801133(A;A)
    # Note: SNPedia uses semicolon separator and sorted alleles
    g1, g2 = genotype[0], genotype[1] if len(genotype) > 1 else genotype[0]
    alleles = sorted([g1, g2])
    page_name = f"{rsid.capitalize()}({alleles[0]};{alleles[1]})"

    # Check cache
    if page_name in cache:
        return cache[page_name]

    # Query API
    result = query_snpedia_api(page_name)

    if result and result.get('content'):
        parsed = parse_snpedia_wikitext(result['content'])
        cache[page_name] = parsed
        return parsed

    return None


def _fetch_batch(batch: list[str]) -> dict:
    """
    Fetch and parse a single batch of rsIDs.

    Args:
        batch: List of rsIDs to fetch (max 50)

    Returns:
        Dict mapping rsid_lower -> parsed data
    """
    results = {}
    api_results = query_snpedia_batch(batch)

    for rsid_lower, data in api_results.items():
        if data.get('content'):
            results[rsid_lower] = parse_snpedia_wikitext(data['content'])
        else:
            results[rsid_lower] = {'gene': None, 'summary': None, 'magnitude': 0}

    # Mark missing rsIDs
    for rsid in batch:
        if rsid.lower() not in results:
            results[rsid.lower()] = {'gene': None, 'summary': None, 'magnitude': 0}

    return results


def interpret_matches(matches: list[dict], max_workers: int = None) -> list[dict]:
    """
    Fetch interpretations for matched variants that have SNPedia pages.

    This first filters matches to only those rsIDs that exist in SNPedia
    (~111k documented SNPs), then queries interpretations only for those.

    Uses parallel fetching with ThreadPoolExecutor for I/O-bound API calls.

    Args:
        matches: List of matched variants from vcf_matcher
        max_workers: Number of parallel threads (default: CPU count * 2)

    Returns:
        List of matches enriched with interpretations
    """
    if max_workers is None:
        max_workers = min(32, (os.cpu_count() or 1) * 2)

    cache_path = get_cache_dir() / "interpretations.json"

    # Get list of known SNPedia rsIDs
    print("Checking which matches have SNPedia pages...")
    snpedia_rsids = get_snpedia_rsids()

    # Filter matches to only those with SNPedia pages
    snpedia_matches = [m for m in matches if m['rsid'].lower() in snpedia_rsids]
    other_matches = [m for m in matches if m['rsid'].lower() not in snpedia_rsids]

    print(f"  {len(snpedia_matches):,} matches have SNPedia pages (will query)")
    print(f"  {len(other_matches):,} matches have no SNPedia page (skipping)")

    # Load existing cache
    cache = {}
    if cache_path.exists():
        print(f"Loading interpretation cache from {cache_path}")
        with open(cache_path, 'r') as f:
            cache = json.load(f)
        print(f"  Loaded {len(cache):,} cached interpretations")

    # Collect rsIDs that need fetching (deduplicated)
    rsids_to_fetch = list(set(m['rsid'] for m in snpedia_matches if m['rsid'].lower() not in cache))
    print(f"  {len(rsids_to_fetch):,} rsIDs need fetching ({len(snpedia_matches) - len(rsids_to_fetch):,} already cached)")

    if rsids_to_fetch:
        # Split into batches of 50 (MediaWiki API limit)
        batch_size = 50
        batches = [rsids_to_fetch[i:i + batch_size] for i in range(0, len(rsids_to_fetch), batch_size)]
        total_batches = len(batches)

        print(f"Fetching {len(rsids_to_fetch):,} SNPs in {total_batches} batches using {max_workers} threads...")
        start_time = time.time()
        completed = 0

        # Parallel fetch using ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = {executor.submit(_fetch_batch, batch): i for i, batch in enumerate(batches)}

            for future in as_completed(futures):
                batch_results = future.result()
                cache.update(batch_results)
                completed += 1

                # Progress update
                if completed % 10 == 0 or completed == total_batches:
                    elapsed = time.time() - start_time
                    rate = completed / elapsed if elapsed > 0 else 0
                    remaining = (total_batches - completed) / rate if rate > 0 else 0
                    print(f"\r  Completed {completed}/{total_batches} batches ({rate:.1f} batches/sec, ~{remaining:.0f}s remaining)...", end="", flush=True)

        elapsed = time.time() - start_time
        print(f"\r  Fetched {len(rsids_to_fetch):,} SNPs in {elapsed:.1f}s ({len(rsids_to_fetch)/elapsed:.0f} SNPs/sec)" + " " * 20)

    # Now build enriched matches from cache
    print(f"Building interpreted results for {len(snpedia_matches):,} variants...")
    interpreted = []

    for match in snpedia_matches:
        rsid = match['rsid'].lower()
        snp_info = cache.get(rsid, {})

        enriched = {
            **match,
            'gene': snp_info.get('gene'),
            'summary': snp_info.get('summary'),
            'magnitude': snp_info.get('magnitude', 0),
            'repute': snp_info.get('repute'),
            'orientation': snp_info.get('orientation'),
            'categories': snp_info.get('categories', []),
            'has_snpedia_page': True
        }
        interpreted.append(enriched)

    print(f"  Built {len(interpreted):,} interpreted variants")

    # Add non-SNPedia matches without interpretation (for completeness)
    for match in other_matches:
        interpreted.append({
            **match,
            'gene': None,
            'summary': None,
            'magnitude': 0,
            'repute': None,
            'orientation': None,
            'categories': [],
            'has_snpedia_page': False
        })

    # Final cache save
    with open(cache_path, 'w') as f:
        json.dump(cache, f)
    print(f"  Saved interpretation cache to {cache_path}")

    return interpreted


def categorize_snp(snp: dict) -> str:
    """
    Determine the primary category for a SNP.

    Args:
        snp: Enriched SNP dict

    Returns:
        Category string
    """
    categories = snp.get('categories', [])
    summary = (snp.get('summary') or '').lower()
    gene = (snp.get('gene') or '').lower()

    # Check categories first
    cat_lower = [c.lower() for c in categories]

    if any('pharmacogenomic' in c or 'drug' in c or 'medicine' in c for c in cat_lower):
        return 'Drug Response'

    if any('nutrition' in c or 'diet' in c or 'vitamin' in c or 'metabolism' in c for c in cat_lower):
        return 'Nutrition'

    if any('disease' in c or 'cancer' in c or 'risk' in c for c in cat_lower):
        return 'Health Risk'

    if any('trait' in c or 'physical' in c for c in cat_lower):
        return 'Traits'

    # Check summary/gene for keywords
    nutrition_keywords = ['vitamin', 'folate', 'caffeine', 'lactose', 'alcohol', 'omega', 'b12', 'mthfr', 'comt']
    if any(kw in summary or kw in gene for kw in nutrition_keywords):
        return 'Nutrition'

    drug_keywords = ['drug', 'medication', 'warfarin', 'clopidogrel', 'statin', 'cyp', 'metabolizer']
    if any(kw in summary or kw in gene for kw in drug_keywords):
        return 'Drug Response'

    health_keywords = ['risk', 'disease', 'cancer', 'diabetes', 'heart', 'alzheimer']
    if any(kw in summary for kw in health_keywords):
        return 'Health Risk'

    return 'Other'


def enrich_with_categories(interpreted: list[dict]) -> list[dict]:
    """
    Add category field to all interpreted SNPs.

    Args:
        interpreted: List of interpreted SNPs

    Returns:
        Same list with 'category' field added
    """
    for snp in interpreted:
        snp['category'] = categorize_snp(snp)
    return interpreted


if __name__ == "__main__":
    # Test: parse some wikitext
    test_content = """
    {{Rsnum
    |rsid=rs1801133
    |Gene=MTHFR
    |Chromosome=1
    |position=11856378
    |Orientation=plus
    |Summary=The MTHFR C677T polymorphism
    }}
    [[Category:Is a snp]]
    [[Category:On chip 23andMe v3]]
    """

    parsed = parse_snpedia_wikitext(test_content)
    print("Parsed wikitext:")
    for k, v in parsed.items():
        if k != 'raw_content':
            print(f"  {k}: {v}")
