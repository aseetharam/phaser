#!/usr/bin/env python3
"""
Create minimal test data files for phaser tests.

Run this script to generate test data:
    python tests/data/create_test_data.py
"""

import gzip
import random
from pathlib import Path


def create_test_fai():
    """Create test FASTA index."""
    content = """chr1\t10000000\t5\t80\t81
chr2\t8000000\t10125005\t80\t81
chr3\t6000000\t18250010\t80\t81
"""
    return content


def create_test_populations():
    """Create test populations file."""
    content = """sample\tpopulation\trole\tploidy
B73\tB73\tfounder\t2
Mo17\tMo17\tfounder\t2
W22\tW22\tfounder\t2
RIL_001\tderived\tderived\t2
RIL_002\tderived\tderived\t2
RIL_003\tderived\tderived\t2
"""
    return content


def create_test_vcf():
    """Create minimal test VCF."""
    header = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000000>
##contig=<ID=chr2,length=8000000>
##contig=<ID=chr3,length=6000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB73\tMo17\tW22\tRIL_001\tRIL_002\tRIL_003
"""

    # Create variants with clear founder-specific patterns
    variants = []

    # chr1 variants - B73 vs Mo17 diagnostic
    for pos in range(100000, 5000000, 100000):
        # B73 = 0/0, Mo17 = 1/1, W22 = 0/0
        variants.append(
            f"chr1\t{pos}\t.\tA\tG\t100\tPASS\t.\tGT:DP\t"
            f"0/0:30\t1/1:30\t0/0:30\t0/0:25\t1/1:25\t0/0:25"
        )

    # chr2 variants
    for pos in range(100000, 4000000, 100000):
        variants.append(
            f"chr2\t{pos}\t.\tC\tT\t100\tPASS\t.\tGT:DP\t"
            f"0/0:30\t1/1:30\t0/1:30\t0/0:25\t0/1:25\t1/1:25"
        )

    return header + "\n".join(variants) + "\n"


def create_test_haplotypes():
    """Create test haplotype blocks BED."""
    content = """#chrom\tstart\tend\tfounder\tscore\tstrand
chr1\t0\t2500000\tB73\t1000\t.
chr1\t2500000\t5000000\tMo17\t1000\t.
chr1\t5000000\t7500000\tB73\t1000\t.
chr1\t7500000\t10000000\tMo17\t1000\t.
chr2\t0\t4000000\tB73\t1000\t.
chr2\t4000000\t8000000\tW22\t1000\t.
chr3\t0\t3000000\tMo17\t1000\t.
chr3\t3000000\t6000000\tB73\t1000\t.
"""
    return content


def create_test_genetic_map():
    """Create test genetic map."""
    content = """marker\tchrom\tposition\tcM
mk1\tchr1\t100000\t0.5
mk2\tchr1\t500000\t2.5
mk3\tchr1\t1000000\t5.0
mk4\tchr1\t2000000\t10.0
mk5\tchr1\t3000000\t15.0
mk6\tchr1\t5000000\t25.0
mk7\tchr2\t100000\t0.5
mk8\tchr2\t1000000\t5.0
mk9\tchr2\t3000000\t15.0
"""
    return content


def create_test_expression():
    """Create test expression matrix."""
    header = "gene_id\tsample1\tsample2\tsample3\tsample4\tsample5\tsample6"
    rows = []

    # Create 100 genes with varying expression
    random.seed(42)

    for i in range(100):
        gene = f"gene_{i:04d}"
        values = [random.uniform(0.1, 100) for _ in range(6)]
        rows.append(f"{gene}\t" + "\t".join(f"{v:.2f}" for v in values))

    return header + "\n" + "\n".join(rows) + "\n"


def create_test_homeologs():
    """Create test homeolog pairs."""
    content = """gene1_id\tgene1_chrom\tgene1_start\tgene1_end\tgene2_id\tgene2_chrom\tgene2_start\tgene2_end\tsubgenome1\tsubgenome2
gene_0001\tchr1\t100000\t102000\tgene_0002\tchr2\t150000\t152000\tmaize1\tmaize2
gene_0003\tchr1\t200000\t203000\tgene_0004\tchr2\t250000\t253000\tmaize1\tmaize2
gene_0005\tchr1\t300000\t304000\tgene_0006\tchr2\t350000\t354000\tmaize1\tmaize2
gene_0007\tchr1\t400000\t405000\tgene_0008\tchr2\t450000\t455000\tmaize1\tmaize2
gene_0009\tchr1\t500000\t506000\tgene_0010\tchr2\t550000\t556000\tmaize1\tmaize2
"""
    return content


def create_test_synteny():
    """Create test synteny PAF."""
    content = """contig1\t1000000\t0\t1000000\t+\tchr1\t10000000\t0\t1000000\t950000\t1000000\t60
contig2\t800000\t0\t800000\t+\tchr1\t10000000\t1500000\t2300000\t760000\t800000\t60
contig3\t1200000\t0\t1200000\t-\tchr1\t10000000\t3000000\t4200000\t1140000\t1200000\t60
contig4\t500000\t0\t500000\t+\tchr2\t8000000\t0\t500000\t475000\t500000\t60
"""
    return content


def create_test_assembly():
    """Create minimal test assembly FASTA."""
    content = """>contig1
ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
>contig2
TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA
>contig3
AAAACCCCGGGGTTTTAAAACCCCGGGGTTTTAAAACCCCGGGGTTTTAAAA
"""
    return content


def create_maize_subgenomes():
    """Create maize subgenome assignments BED file."""
    # Format: chrom, start, end, subgenome, score, strand
    # Maize has two subgenomes: maize1 and maize2
    content = """chr1\t0\t5000000\tmaize1\t1000\t.
chr1\t5000000\t10000000\tmaize2\t1000\t.
chr2\t0\t4000000\tmaize2\t1000\t.
chr2\t4000000\t8000000\tmaize1\t1000\t.
chr3\t0\t3000000\tmaize1\t1000\t.
chr3\t3000000\t6000000\tmaize2\t1000\t.
"""
    return content


def main():
    """Create all test data files."""
    data_dir = Path(__file__).parent

    # Create files
    files = {
        "test.fa.fai": create_test_fai(),
        "test_populations.tsv": create_test_populations(),
        "test_haplotypes.bed": create_test_haplotypes(),
        "test_genetic_map.tsv": create_test_genetic_map(),
        "test_expression.tsv": create_test_expression(),
        "test_homeologs.tsv": create_test_homeologs(),
        "test_synteny.paf": create_test_synteny(),
        "test_assembly.fa": create_test_assembly(),
        "maize_subgenomes.bed": create_maize_subgenomes(),
    }

    for filename, content in files.items():
        path = data_dir / filename
        with open(path, "w") as f:
            f.write(content)
        print(f"Created {path}")

    # Create gzipped VCF
    vcf_content = create_test_vcf()
    vcf_path = data_dir / "test.vcf.gz"
    with gzip.open(vcf_path, "wt") as f:
        f.write(vcf_content)
    print(f"Created {vcf_path}")

    print("\nAll test data files created successfully!")


if __name__ == "__main__":
    main()
