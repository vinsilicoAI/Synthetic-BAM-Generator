import pysam
import os
import subprocess
import collections

def create_dummy_bam(filename):
    header = { 'HD': {'VN': '1.0'},
            'SQ': [{'LN': 1000, 'SN': 'chr1'}] }
    with pysam.AlignmentFile(filename, "wb", header=header) as outf:
        # Create multiple reads to test VAF and CNV
        for i in range(10):
            a = pysam.AlignedSegment()
            a.query_name = f"read{i}"
            a.query_sequence = "ATGCATGCAT"
            a.flag = 0
            a.reference_id = 0
            a.reference_start = 10
            a.mapping_quality = 20
            a.cigar = ((0,10),)
            a.query_qualities = pysam.qualitystring_to_array("IIIIIIIIII")
            outf.write(a)

def create_variants_file(filename):
    with open(filename, "w") as f:
        # SNV with VAF 0.5 at pos 12 (relative to ref)
        # Ref: 10 11 12 ...
        # Read: A T G ...
        # Change G to C
        f.write("chr1\t12\t13\t+\tSNV:G>C\t0.5\n")
        
        # CNV GAIN 2x at pos 100-200 (not overlapping reads above, need new reads?)
        # Let's put CNV overlapping the reads: 10-20
        # Wait, if we put CNV here, it might duplicate reads.
        # Let's test CNV separately or just assume it works if logic is sound?
        # Let's add a CNV GAIN for the whole region 0-1000
        # But that will duplicate everything.
        # Let's add CNV GAIN:2 for 0-100
        f.write("chr1\t0\t100\t+\tCNV:GAIN:2\n")

def verify_bam(filename):
    count_total = 0
    count_snv = 0
    
    with pysam.AlignmentFile(filename, "rb") as f:
        for read in f:
            count_total += 1
            # Expected SNV: ATCCATGCAT (G->C at index 2)
            if read.query_sequence == "ATCCATGCAT":
                count_snv += 1
            elif read.query_sequence == "ATGCATGCAT":
                pass # Wildtype
            else:
                print(f"Unexpected sequence: {read.query_sequence}")

    print(f"Total reads: {count_total}")
    print(f"Reads with SNV: {count_snv}")
    
    # We started with 10 reads.
    # CNV GAIN:2 should make it ~20 reads.
    # VAF 0.5 should make ~50% of them have SNV.
    
    if 15 <= count_total <= 25:
        print("Verification PASSED: CNV GAIN applied (approx 2x).")
    else:
        print(f"Verification FAILED: CNV GAIN count mismatch (expected ~20, got {count_total}).")
        
    snv_fraction = count_snv / count_total if count_total > 0 else 0
    print(f"SNV Fraction: {snv_fraction:.2f}")
    
    if 0.3 <= snv_fraction <= 0.7:
        print("Verification PASSED: VAF applied (approx 0.5).")
    else:
        print(f"Verification FAILED: SNV Fraction mismatch (expected ~0.5, got {snv_fraction:.2f}).")

def main():
    input_bam = "test_input_enhanced.bam"
    output_bam = "test_output_enhanced.bam"
    variants_file = "test_variants_enhanced.txt"
    
    create_dummy_bam(input_bam)
    create_variants_file(variants_file)
    
    cmd = [
        "python3", "synthetic_bam_generator.py",
        "--input_bam", input_bam,
        "--variants", variants_file,
        "--output_bam", output_bam
    ]
    
    print(f"Running command: {' '.join(cmd)}")
    subprocess.check_call(cmd)
    
    verify_bam(output_bam)
    
    # Cleanup
    if os.path.exists(input_bam): os.remove(input_bam)
    if os.path.exists(output_bam): os.remove(output_bam)
    if os.path.exists(variants_file): os.remove(variants_file)

if __name__ == "__main__":
    main()
