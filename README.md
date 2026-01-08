# DNA Analyzer

Analyze your DNA data using the free SNPedia database. Works with consumer DNA tests (23andMe, AncestryDNA, etc.) and clinical sequencing data. A free, local alternative to Promethease.

## Supported Formats

- **23andMe** - Raw data export (.txt)
- **AncestryDNA** - Raw data export (.txt)
- **FTDNA** (FamilyTreeDNA) - Raw data export (.csv)
- **MyHeritage** - Raw data export (.csv)
- **VCF** (.vcf, .vcf.gz) - Clinical/WGS sequencing data

## Features

- Matches your genetic variants against 70,000+ documented SNPs in SNPedia
- Fetches health interpretations for each match
- Generates interactive HTML report with filtering and search
- Curated health report with nutrition, disease risk, drug response, and traits
- 100% local - your DNA data never leaves your machine

## Requirements

- Python 3.8+
- No external packages (uses standard library only)

## Installation

```bash
git clone https://github.com/mbucko/dna-analyzer.git
cd dna-analyzer
```

## Quick Start

```bash
# Analyze 23andMe data
python -m snpedia_tool --input your_23andme.txt

# Analyze VCF file
python -m snpedia_tool --vcf your_genome.vcf.gz

# Analyze AncestryDNA
python -m snpedia_tool --input your_ancestry.txt
```

The tool auto-detects the format based on file extension and contents.

## Output

Reports are saved to `./output/`:

- **dna_report.html** - Interactive web report with all SNPedia matches
- **health_report.html** - Curated report with actionable insights
- **dna_report.json** - Machine-readable data
- **dna_report.tsv** - Spreadsheet-compatible export

## Command Options

```bash
# Full analysis with auto-format detection
python -m snpedia_tool --input YOUR_DNA_FILE

# VCF files specifically
python -m snpedia_tool --vcf YOUR_FILE.vcf.gz

# Update SNPedia cache only
python -m snpedia_tool --update-cache

# Regenerate reports from cached matches
python -m snpedia_tool --report-only

# Specify custom data directory
python -m snpedia_tool --data-dir /path/to/data
```

## Understanding Your Report

### Magnitude Scale (0-10)

| Magnitude | Meaning |
|-----------|---------|
| 0-1 | Common variants, minimal significance |
| 2-3 | Interesting but not critical |
| 4-6 | Clinically relevant |
| 7+ | High importance |

### Categories

- **Nutrition** - Vitamins, food sensitivities, caffeine metabolism
- **Drug Response** - How you metabolize medications
- **Disease Risk** - Genetic predispositions (for awareness, not diagnosis)
- **Traits** - Physical characteristics, taste preferences
- **Carrier Status** - Recessive disease carrier status

### Risk Indicators

- **Good** (green) - Beneficial variant
- **Bad** (red) - Unfavorable variant
- **Neutral** (yellow) - No clear association

## Privacy

- All analysis runs 100% locally on your machine
- Only outbound connections are to SNPedia API for SNP interpretations
- Your DNA file is never uploaded anywhere
- Cache stored locally in `./cache/`

## How It Works

1. **Parse** - Reads your DNA file (VCF, 23andMe, etc.)
2. **Match** - Compares variants against SNPedia's 70k+ documented SNPs
3. **Interpret** - Fetches interpretations from SNPedia API (cached locally)
4. **Report** - Generates interactive HTML reports

## Development

```bash
# Run tests
pip install pytest
pytest

# Run with verbose output
python -m snpedia_tool --input FILE --verbose
```

## Disclaimer

**For educational and informational purposes only. This is not medical advice.**

Genetic variants are just one factor in health outcomes. Many conditions involve complex interactions between multiple genes, environment, and lifestyle. Always consult a qualified healthcare provider for medical decisions.

The interpretations provided are based on published research compiled in SNPedia, but genetic science is constantly evolving.

## Data Sources

- [SNPedia](https://snpedia.com) - Community-curated genetic wiki
- [UCSC Genome Browser](https://genome.ucsc.edu) - SNP position data

## License

MIT License - see [LICENSE](LICENSE) file.
