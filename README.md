# BSAgo: A Fast and Lightweight Toolkit for Bulked Segregant Analysis (BSA)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

**BSAgo** is a suite of high-performance Go tools for conducting **Bulked Segregant Analysis (BSA)** using variant data from VCF files. It supports full pipeline analysis including:
- Preprocessing multi-allelic sites
- Calculating SNP-index and ΔSNP-index
- Simulating significance thresholds with depth-aware modeling
- Sliding-window or gene-based averaging
- Extracting significant regions and annotating VCFs

All tools are designed to be **fast**, **concurrent**, and **easy to integrate into shell pipelines**.

> Perfect for mutant mapping, QTL detection, and trait-gene association in plants and animals!

---

## 🧰 Tools Overview

| Tool | File | Function |
|------|------|---------|
| Split Chromosomes | `vcfSplitChr.go` | Split one VCF into multiple by chromosome |
| Merge Chromosomes | `vcfMergeChr.go` | Merge per-chromosome VCFs into one |
| Preprocess VCF | `vcfPreProcess.go` | Split multi-allelic SNPs, filter low-depth, reorder samples |
| Calculate Index | `vcfCalAFindexGo.go` | Compute SNP-index and ΔSNP-index, initial filtering |
| Simulate Significance | `vcfDpSimSigConCurGo.go` | Simulate confidence intervals based on read depth and population structure |
| Sliding Window | `vcfSlidingWindowsIndexConCurGo.go` | Average index values in sliding windows |
| Gene-based Window | `vcfGeneIndexConCurGo.go` | Average index values over gene or custom BED regions |
| Annotate & Extract | `vcfRetrieveVcfSigGo.go` | Add INFO annotations and extract significantly associated SNPs/regions |

> 💡 All tools can be used independently or chained together via intermediate TSV/VCF files.

---

## 📦 Installation

### Option 1: Build from Source (Recommended)

You need [Go ≥ 1.19](https://golang.org/dl/) installed:

```bash
git clone https://github.com/zpqu/BSAgo.git
cd BSAgo

# Build all tools
go build -o bin/vcfSplitChr    vcfSplitChr.go
go build -o bin/vcfMergeChr    vcfMergeChr.go
go build -o bin/vcfPreProcess  vcfPreProcess.go
go build -o bin/calculateIndex vcfCalAFindexGo.go
go build -o bin/simulateSig    vcfDpSimSigConCurGo.go
go build -o bin/slidingWindow  vcfSlidingWindowsIndexConCurGo.go
go build -o bin/geneWindow     vcfGeneIndexConCurGo.go
go build -o bin/annotateSig    vcfRetrieveVcfSigGo.go

# Optional: create symlink
export PATH=$PATH:$(pwd)/bin
```

## 🧪 Typical Workflow

Here's a complete BSA analysis pipeline:


### Step 1: Input Preparation (Optional)

Depending on your variant calling strategy, you may need to split or merge VCFs by chromosome.

- **Merge per-chromosome VCFs** (if called separately):

```bash
./bin/vcfMergeChr \
    -chr1 chr1.vcf \
    -chr2 chr2.vcf \
    -chr3 chr3.vcf \
    # ... up to chr10
    -out merged.vcf
```
- **Split one VCF into chromosomes** (if needed for parallel processing):

```bash
./bin/vcfSplitChr \
    -in merged.vcf \
    -chr1 chr1.vcf \
    -chr2 chr2.vcf \
    -chrUn unplaced.vcf
```

### Step 2: Preprocess VCF 

Split multi-allelic sites, filter low-depth SNPs, and standardize sample order. 

Ensure your VCF has genotypes (`GT`), depth (`DP`), and allele counts if possible.

```bash
./bin/vcfPreProcess \
    -in merged.vcf \
    -out cleaned.vcf
```
✅ Output: cleaned.vcf with only bi-allelic SNPs and depth > 9 for all samples.

### Step 3:Calculate SNP-index 

Compute ΔSNP-index and get passed SNPs: 

```bash
./bin/calculateIndex \
    -in cleaned.vcf \
    -pass pass.tsv \
    -fail fail.tsv \
    -skip skip.vcf
```

📊 This step outputs:

    pass.tsv: High-quality SNPs with reliable index values
    fail.tsv: SNPs failing criteria
    skip.vcf: Missing genotype entries

### Step 4: Simulate Significance Thresholds 

Generate confidence intervals using depth-aware simulation based on population structure. 

```bash
./bin/simulateSig \
    -in pass.tsv \
    -out sig.tsv \
    -dp dp_sim.tsv \
    -p F2 \
    -n 20 \
    -r 10000 \
    -c 4
```

🔬 Uses binomial sampling to model expected ΔSNP-index under null hypothesis.

### Step 5: Window-based Averaging

Smooth noise and enhance signal via regional averaging.

**Option A: Sliding Window**

Use fixed-size windows across the genome:

```bash
echo "1	30427671" > chrom.size  # chr1 size example
echo "2	19698289" >> chrom.size
# ... add more chromosomes

./bin/slidingWindow \
    -chr chrom.size \
    -vcf sig_merged.tsv \
    -out window_sliding.tsv \
    -w 2000000 \     # 2 Mb window
    -s 50000 \       # 50 kb step
    -c 4
```

**Option B: Gene-based Window** 

Aggregate over genes or custom BED regions: 

```bash
./bin/geneWindow \
    -bed genes.bed \
    -vcf sig_merged.tsv \
    -out window_gene.tsv \
    -up 1000 \        # 1 kb upstream
    -down 1000 \      # 1 kb downstream
    -c 4
```

### Step 6: Extract Significant Regions 

Annotate significant SNPs and extract those falling in confident regions. 

```bash
./bin/annotateSig \
    -vcf cleaned.vcf \
    -pass pass.tsv \
    -bin window.tsv \
    -passOut annotated_pass.vcf \
    -sigOut significant.vcf \
    -sigBin sig_bins.tsv
```

📌 Outputs:

    significant_snps.vcf: SNPs with ΔSNP-index exceeding simulated thresholds
    sig_regions.tsv: Genomic windows showing strong association
    All output VCFs include enriched INFO fields (e.g., DeltaIdxF2, P95H)

## License
MIT License - See [LICENSE](LICENSE) for details.

