# Synthetic BAM Generator

A Python script to generate synthetic simulated BAM files by introducing specified variants into an input BAM file.

## Features

- Supports Single Nucleotide Variants (SNVs)
- Supports Insertions (INS)
- Supports Deletions (DEL)
- Supports Inversions (INV)
- Supports Duplications (DUP)
- Supports Copy Number Variations (CNVs) with Gain/Loss simulation
- Variable Allele Frequency (VAF) support

## Requirements

- Python 3.x
- `pysam`

## Installation

1. Clone the repository:
   ```bash
   git clone https://github.com/vinsilicoAI/Synthetic-BAM-Generator.git
   cd Synthetic-BAM-Generator
   ```

2. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```

## Usage

```bash
python3 synthetic_bam_generator.py --input_bam <input.bam> --variants <variants.txt> --output_bam <output.bam> [options]
```

### Arguments

- `--input_bam`: Path to the input BAM file.
- `--variants`: Path to the file containing variants to introduce.
- `--output_bam`: Path to save the generated synthetic BAM file.
- `--default_chrom`: (Optional) Default chromosome if not specified in the variants file.

### Variants File Format

The variants file is a tab-delimited or space-delimited text file. Each line represents a variant.

**Format:**
```
Chromosome Start End Strand Type [VAF]
```

**Example:**
```
chr1	100	101	+	SNV:G>C	0.5
chr1	200	205	+	DEL	1.0
chr1	300	300	+	INS:ATGC	0.5
chr1	0	100	+	CNV:GAIN:2
chr1	0	100	+	CNV:LOSS:0.5
```

- **Type**:
  - `SNV:Ref>Alt`: Single Nucleotide Variant (e.g., `SNV:G>C`)
  - `INS:Sequence`: Insertion (e.g., `INS:ATGC`)
  - `DEL`: Deletion
  - `INV`: Inversion
  - `DUP`: Duplication
  - `CNV:GAIN:Val`: Copy Number Gain (Val is multiplier, e.g., 2)
  - `CNV:LOSS:Val`: Copy Number Loss (Val is probability of loss, e.g., 0.5)

- **VAF** (Variant Allele Frequency): Optional. Defaults to 1.0 if not specified.

## Testing

To run the included test script:

```bash
python3 test_synthetic_bam.py
```
