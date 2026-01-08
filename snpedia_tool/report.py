"""
Generate reports from interpreted SNP data.

Outputs:
- Interactive HTML report with filtering and search
- JSON for machine processing
- TSV for spreadsheets
"""

import json
from pathlib import Path
from datetime import datetime
from typing import Optional


def generate_html_report(snps: list[dict], output_path: Path, title: str = "DNA Analysis Report") -> Path:
    """
    Generate an interactive HTML report.

    Features:
    - Filter by category (Nutrition, Drug Response, Health Risk, Traits)
    - Search by gene name, rsID, or summary text
    - Sort by magnitude
    - Color-coded by repute (good/bad/neutral)

    Only includes SNPs with actual interpretation data (magnitude > 0 or summary exists)
    to keep file size manageable.

    Args:
        snps: List of interpreted SNPs
        output_path: Where to save the HTML file
        title: Report title

    Returns:
        Path to generated HTML file
    """
    # Filter to only SNPs with meaningful data
    snps_with_data = [s for s in snps if s.get('magnitude', 0) > 0 or s.get('summary') or s.get('gene')]
    print(f"  Including {len(snps_with_data):,} SNPs with interpretation data in HTML (from {len(snps):,} total)")

    # Sort by magnitude (highest first)
    snps_sorted = sorted(snps_with_data, key=lambda x: x.get('magnitude', 0), reverse=True)

    # Count by category
    categories = {}
    for snp in snps_sorted:
        cat = snp.get('category', 'Other')
        categories[cat] = categories.get(cat, 0) + 1

    # Generate HTML
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>{title}</title>
    <style>
        * {{
            box-sizing: border-box;
            margin: 0;
            padding: 0;
        }}
        body {{
            font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Oxygen, Ubuntu, sans-serif;
            background: #0d1117;
            color: #e6edf3;
            line-height: 1.6;
        }}
        .container {{
            max-width: 1200px;
            margin: 0 auto;
            padding: 20px;
        }}
        header {{
            background: #161b22;
            padding: 30px;
            margin-bottom: 20px;
            border-radius: 12px;
            border: 1px solid #30363d;
        }}
        h1 {{
            color: #fff;
            margin-bottom: 10px;
            font-weight: 600;
        }}
        .stats {{
            display: flex;
            gap: 20px;
            flex-wrap: wrap;
            margin-top: 15px;
        }}
        .stat {{
            background: #21262d;
            padding: 15px 25px;
            border-radius: 8px;
            border: 1px solid #30363d;
        }}
        .stat-value {{
            font-size: 24px;
            font-weight: bold;
            color: #58a6ff;
        }}
        .stat-label {{
            font-size: 12px;
            color: #8b949e;
            text-transform: uppercase;
            letter-spacing: 0.5px;
        }}
        .controls {{
            background: #161b22;
            padding: 20px;
            border-radius: 12px;
            margin-bottom: 20px;
            display: flex;
            gap: 15px;
            flex-wrap: wrap;
            align-items: center;
            border: 1px solid #30363d;
        }}
        .search-box {{
            flex: 1;
            min-width: 200px;
        }}
        .search-box input {{
            width: 100%;
            padding: 12px 15px;
            border: 1px solid #30363d;
            border-radius: 8px;
            background: #0d1117;
            color: #e6edf3;
            font-size: 14px;
        }}
        .search-box input:focus {{
            outline: none;
            border-color: #58a6ff;
            box-shadow: 0 0 0 3px rgba(88, 166, 255, 0.15);
        }}
        .search-box input::placeholder {{
            color: #6e7681;
        }}
        .filter-buttons {{
            display: flex;
            gap: 10px;
            flex-wrap: wrap;
        }}
        .filter-btn {{
            padding: 10px 20px;
            border: 1px solid #30363d;
            border-radius: 8px;
            background: #21262d;
            color: #e6edf3;
            cursor: pointer;
            transition: all 0.2s;
            font-size: 14px;
        }}
        .filter-btn:hover {{
            background: #30363d;
            border-color: #8b949e;
        }}
        .filter-btn.active {{
            background: #238636;
            border-color: #238636;
            color: #fff;
        }}
        .filter-btn .count {{
            background: rgba(255,255,255,0.15);
            padding: 2px 8px;
            border-radius: 10px;
            margin-left: 8px;
            font-size: 12px;
        }}
        .results-info {{
            color: #8b949e;
            margin-bottom: 15px;
            font-size: 14px;
        }}
        .snp-list {{
            display: flex;
            flex-direction: column;
            gap: 12px;
        }}
        .snp-card {{
            background: #161b22;
            border-radius: 12px;
            padding: 20px;
            border: 1px solid #30363d;
            border-left: 4px solid #30363d;
            transition: all 0.2s;
        }}
        .snp-card:hover {{
            border-color: #8b949e;
            transform: translateX(3px);
        }}
        .snp-card.repute-bad {{
            border-left-color: #f85149;
        }}
        .snp-card.repute-good {{
            border-left-color: #3fb950;
        }}
        .snp-card.repute-neutral {{
            border-left-color: #d29922;
        }}
        .snp-header {{
            display: flex;
            justify-content: space-between;
            align-items: flex-start;
            margin-bottom: 10px;
        }}
        .snp-title {{
            display: flex;
            align-items: center;
            gap: 10px;
        }}
        .rsid {{
            font-weight: 600;
            color: #58a6ff;
            font-size: 16px;
        }}
        .rsid a {{
            color: inherit;
            text-decoration: none;
        }}
        .rsid a:hover {{
            text-decoration: underline;
        }}
        .gene {{
            background: #21262d;
            padding: 3px 10px;
            border-radius: 6px;
            font-size: 12px;
            color: #3fb950;
            border: 1px solid #30363d;
        }}
        .magnitude {{
            background: #f85149;
            color: #fff;
            padding: 5px 12px;
            border-radius: 6px;
            font-weight: 600;
            font-size: 14px;
        }}
        .magnitude.low {{
            background: #238636;
        }}
        .magnitude.medium {{
            background: #d29922;
            color: #fff;
        }}
        .snp-meta {{
            display: flex;
            gap: 15px;
            margin-bottom: 10px;
            font-size: 13px;
            color: #8b949e;
        }}
        .genotype {{
            font-family: ui-monospace, SFMono-Regular, 'SF Mono', Menlo, Consolas, monospace;
            background: #21262d;
            padding: 2px 8px;
            border-radius: 4px;
            color: #e6edf3;
            border: 1px solid #30363d;
        }}
        .category-badge {{
            background: #21262d;
            padding: 2px 10px;
            border-radius: 6px;
            font-size: 12px;
            border: 1px solid #30363d;
        }}
        .snp-summary {{
            color: #c9d1d9;
            line-height: 1.6;
        }}
        .snp-summary.no-data {{
            color: #6e7681;
            font-style: italic;
        }}
        .no-results {{
            text-align: center;
            padding: 50px;
            color: #6e7681;
        }}
        footer {{
            margin-top: 40px;
            text-align: center;
            color: #6e7681;
            font-size: 12px;
        }}
        footer a {{
            color: #58a6ff;
            text-decoration: none;
        }}
        footer a:hover {{
            text-decoration: underline;
        }}
        @media (max-width: 600px) {{
            .controls {{
                flex-direction: column;
            }}
            .filter-buttons {{
                width: 100%;
                justify-content: center;
            }}
        }}
    </style>
</head>
<body>
    <div class="container">
        <header>
            <h1>{title}</h1>
            <p style="color: #888;">Generated {datetime.now().strftime('%Y-%m-%d %H:%M')}</p>
            <div class="stats">
                <div class="stat">
                    <div class="stat-value">{len(snps_sorted):,}</div>
                    <div class="stat-label">Total SNPs</div>
                </div>
                <div class="stat">
                    <div class="stat-value">{len([s for s in snps_sorted if s.get('magnitude', 0) >= 3]):,}</div>
                    <div class="stat-label">High Importance</div>
                </div>
                <div class="stat">
                    <div class="stat-value">{categories.get('Nutrition', 0):,}</div>
                    <div class="stat-label">Nutrition</div>
                </div>
                <div class="stat">
                    <div class="stat-value">{categories.get('Drug Response', 0):,}</div>
                    <div class="stat-label">Drug Response</div>
                </div>
            </div>
        </header>

        <div class="controls">
            <div class="search-box">
                <input type="text" id="search" placeholder="Search by gene, rsID, or keyword...">
            </div>
            <div class="filter-buttons">
                <button class="filter-btn active" data-filter="all">
                    All <span class="count">{len(snps_sorted)}</span>
                </button>
                <button class="filter-btn" data-filter="Nutrition">
                    Nutrition <span class="count">{categories.get('Nutrition', 0)}</span>
                </button>
                <button class="filter-btn" data-filter="Drug Response">
                    Drugs <span class="count">{categories.get('Drug Response', 0)}</span>
                </button>
                <button class="filter-btn" data-filter="Health Risk">
                    Health <span class="count">{categories.get('Health Risk', 0)}</span>
                </button>
                <button class="filter-btn" data-filter="Traits">
                    Traits <span class="count">{categories.get('Traits', 0)}</span>
                </button>
            </div>
        </div>

        <div class="results-info">
            Showing <span id="visible-count">{len(snps_sorted)}</span> of {len(snps_sorted)} SNPs
        </div>

        <div class="snp-list" id="snp-list">
"""

    # Generate SNP cards
    for snp in snps_sorted:
        rsid = snp.get('rsid', 'Unknown')
        gene = snp.get('gene') or ''
        genotype = snp.get('genotype') or snp.get('genotype_raw', 'N/A')
        magnitude = snp.get('magnitude', 0)
        repute = snp.get('repute') or 'neutral'
        summary = snp.get('summary')
        has_summary = bool(summary)
        if not summary:
            summary = 'No detailed interpretation on SNPedia'
        category = snp.get('category', 'Other')
        chrom = snp.get('chromosome', '').replace('chr', '')  # Normalize for display
        pos = snp.get('position', '')

        # Magnitude class
        if magnitude >= 3:
            mag_class = ''  # high (red)
        elif magnitude >= 1:
            mag_class = 'medium'
        else:
            mag_class = 'low'

        # Repute class
        repute_class = f"repute-{repute}" if repute in ('good', 'bad') else 'repute-neutral'

        html += f"""
            <div class="snp-card {repute_class}" data-category="{category}" data-rsid="{rsid}" data-gene="{gene}" data-summary="{summary[:200]}">
                <div class="snp-header">
                    <div class="snp-title">
                        <span class="rsid"><a href="https://www.snpedia.com/index.php/{rsid}" target="_blank">{rsid}</a></span>
                        {f'<span class="gene">{gene}</span>' if gene else ''}
                    </div>
                    <span class="magnitude {mag_class}">{magnitude:.1f}</span>
                </div>
                <div class="snp-meta">
                    <span>Genotype: <span class="genotype">{genotype}</span></span>
                    <span>Chr{chrom}:{pos}</span>
                    <span class="category-badge">{category}</span>
                </div>
                <div class="snp-summary{' no-data' if not has_summary else ''}">{summary}</div>
            </div>
"""

    html += """
        </div>

        <div class="no-results" id="no-results" style="display: none;">
            No SNPs match your search criteria.
        </div>

        <footer>
            <p>Data sourced from <a href="https://snpedia.com" target="_blank" style="color: #e94560;">SNPedia</a></p>
            <p>This report is for informational purposes only. Consult a healthcare provider for medical advice.</p>
        </footer>
    </div>

    <script>
        // Filter and search functionality
        const snpList = document.getElementById('snp-list');
        const snpCards = document.querySelectorAll('.snp-card');
        const filterBtns = document.querySelectorAll('.filter-btn');
        const searchInput = document.getElementById('search');
        const visibleCount = document.getElementById('visible-count');
        const noResults = document.getElementById('no-results');

        let currentFilter = 'all';
        let currentSearch = '';

        function updateDisplay() {
            let visible = 0;
            snpCards.forEach(card => {
                const matchesFilter = currentFilter === 'all' || card.dataset.category === currentFilter;
                const searchText = (card.dataset.rsid + ' ' + card.dataset.gene + ' ' + card.dataset.summary).toLowerCase();
                const matchesSearch = !currentSearch || searchText.includes(currentSearch.toLowerCase());

                if (matchesFilter && matchesSearch) {
                    card.style.display = 'block';
                    visible++;
                } else {
                    card.style.display = 'none';
                }
            });

            visibleCount.textContent = visible;
            noResults.style.display = visible === 0 ? 'block' : 'none';
        }

        filterBtns.forEach(btn => {
            btn.addEventListener('click', () => {
                filterBtns.forEach(b => b.classList.remove('active'));
                btn.classList.add('active');
                currentFilter = btn.dataset.filter;
                updateDisplay();
            });
        });

        searchInput.addEventListener('input', (e) => {
            currentSearch = e.target.value;
            updateDisplay();
        });
    </script>
</body>
</html>
"""

    # Write HTML file
    html_path = output_path.with_suffix('.html')
    with open(html_path, 'w') as f:
        f.write(html)

    print(f"Generated HTML report: {html_path}")
    return html_path


def generate_json_report(snps: list[dict], output_path: Path) -> Path:
    """
    Generate JSON report.

    Args:
        snps: List of interpreted SNPs
        output_path: Where to save

    Returns:
        Path to generated JSON file
    """
    json_path = output_path.with_suffix('.json')

    # Sort by magnitude
    snps_sorted = sorted(snps, key=lambda x: x.get('magnitude', 0), reverse=True)

    report = {
        'generated': datetime.now().isoformat(),
        'total_snps': len(snps_sorted),
        'snps': snps_sorted
    }

    with open(json_path, 'w') as f:
        json.dump(report, f, indent=2)

    print(f"Generated JSON report: {json_path}")
    return json_path


def generate_tsv_report(snps: list[dict], output_path: Path) -> Path:
    """
    Generate TSV report for spreadsheets.

    Args:
        snps: List of interpreted SNPs
        output_path: Where to save

    Returns:
        Path to generated TSV file
    """
    tsv_path = output_path.with_suffix('.tsv')

    # Sort by magnitude
    snps_sorted = sorted(snps, key=lambda x: x.get('magnitude', 0), reverse=True)

    with open(tsv_path, 'w') as f:
        # Header
        f.write("rsID\\tGene\\tGenotype\\tMagnitude\\tRepute\\tCategory\\tChromosome\\tPosition\\tSummary\\n")

        for snp in snps_sorted:
            rsid = snp.get('rsid', '')
            gene = snp.get('gene') or ''
            genotype = snp.get('genotype') or ''
            magnitude = snp.get('magnitude', 0)
            repute = snp.get('repute') or ''
            category = snp.get('category', '')
            chrom = snp.get('chromosome', '').replace('chr', '')
            pos = snp.get('position', '')
            summary = (snp.get('summary') or '').replace('\\t', ' ').replace('\\n', ' ')

            f.write(f"{rsid}\\t{gene}\\t{genotype}\\t{magnitude}\\t{repute}\\t{category}\\t{chrom}\\t{pos}\\t{summary}\\n")

    print(f"Generated TSV report: {tsv_path}")
    return tsv_path


def generate_all_reports(snps: list[dict], output_dir: Path, name: str = "report") -> dict:
    """
    Generate all report formats.

    Args:
        snps: List of interpreted SNPs
        output_dir: Directory to save reports
        name: Base name for report files

    Returns:
        Dict with paths to generated files
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / name

    return {
        'html': generate_html_report(snps, output_path),
        'json': generate_json_report(snps, output_path),
        'tsv': generate_tsv_report(snps, output_path)
    }


if __name__ == "__main__":
    # Test: generate sample report
    sample_snps = [
        {
            'rsid': 'rs1801133',
            'gene': 'MTHFR',
            'genotype': 'AG',
            'magnitude': 2.5,
            'repute': 'bad',
            'category': 'Nutrition',
            'chromosome': '1',
            'position': 11856378,
            'summary': 'MTHFR C677T heterozygous. Reduced enzyme efficiency for folate metabolism.'
        },
        {
            'rsid': 'rs4680',
            'gene': 'COMT',
            'genotype': 'AA',
            'magnitude': 2.0,
            'repute': 'neutral',
            'category': 'Drug Response',
            'chromosome': '22',
            'position': 19963748,
            'summary': 'COMT Val158Met. Worrier genotype with lower enzyme activity.'
        },
    ]

    output_dir = Path(__file__).parent.parent / "output"
    generate_all_reports(sample_snps, output_dir, "test_report")
