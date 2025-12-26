import argparse
import pysam
import sys
import random

def parse_variants(variants_file, default_chrom=None):
    """
    Parses the variants file.
    Expected format: Chromosome Start End Strand Type [VAF]
    If default_chrom is provided, it can be: Start End Strand Type [VAF]
    """
    variants = {}
    with open(variants_file, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.strip().split()
            
            vaf = 1.0
            
            if len(parts) >= 4 and default_chrom:
                chrom = default_chrom
                start, end, strand, vtype = parts[:4]
                if len(parts) > 4:
                    try:
                        vaf = float(parts[4])
                    except ValueError:
                        pass # Optional VAF might be missing or invalid
            elif len(parts) >= 5:
                chrom = parts[0]
                start, end, strand, vtype = parts[1:5]
                if len(parts) > 5:
                    try:
                        vaf = float(parts[5])
                    except ValueError:
                        pass
            else:
                print(f"Warning: Skipping malformed line: {line.strip()}", file=sys.stderr)
                continue
            
            try:
                start = int(start)
                end = int(end)
            except ValueError:
                print(f"Warning: Invalid coordinates in line: {line.strip()}", file=sys.stderr)
                continue

            if chrom not in variants:
                variants[chrom] = []
            variants[chrom].append({
                'start': start,
                'end': end,
                'strand': strand,
                'type': vtype,
                'vaf': vaf
            })
    
    # Sort variants by start position for each chromosome
    for chrom in variants:
        variants[chrom].sort(key=lambda x: x['start'])
    
    return variants

def get_complement_base(base):
    complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N', 
                  'a': 't', 't': 'a', 'c': 'g', 'g': 'c', 'n': 'n'}
    return complement.get(base, base)

def reverse_complement(seq):
    return "".join(get_complement_base(b) for b in reversed(seq))

def apply_snv(seq, qual, read_pos, ref_base, alt_base):
    """Applies a Single Nucleotide Variant."""
    new_seq = list(seq)
    if 0 <= read_pos < len(new_seq):
        new_seq[read_pos] = alt_base
        return "".join(new_seq), qual
    return seq, qual

def apply_ins(seq, qual, read_pos, ins_seq):
    """Applies an Insertion."""
    new_seq = seq[:read_pos] + ins_seq + seq[read_pos:]
    ins_qual = qual[read_pos] * len(ins_seq) if read_pos < len(qual) else qual[-1] * len(ins_seq)
    new_qual = qual[:read_pos] + ins_qual + qual[read_pos:]
    return new_seq, new_qual

def apply_del(seq, qual, read_pos, del_len):
    """Applies a Deletion."""
    if read_pos + del_len <= len(seq):
        new_seq = seq[:read_pos] + seq[read_pos+del_len:]
        new_qual = qual[:read_pos] + qual[read_pos+del_len:]
        return new_seq, new_qual
    return seq, qual

def apply_inv(seq, qual, read_pos, inv_len):
    """Applies an Inversion."""
    if read_pos + inv_len <= len(seq):
        segment = seq[read_pos:read_pos+inv_len]
        inv_segment = reverse_complement(segment)
        new_seq = seq[:read_pos] + inv_segment + seq[read_pos+inv_len:]
        # Qualities are also reversed? Usually yes for physical inversion, 
        # but sequencing quality is position dependent. 
        # Let's keep qualities as is for simplicity or reverse them if we assume the physical DNA inverted.
        # Reversing qualities makes sense if the read actually sequenced the inverted DNA.
        new_qual = qual[:read_pos] + qual[read_pos:read_pos+inv_len][::-1] + qual[read_pos+inv_len:]
        return new_seq, new_qual
    return seq, qual

def apply_dup(seq, qual, read_pos, dup_len):
    """Applies a Duplication."""
    if read_pos + dup_len <= len(seq):
        segment = seq[read_pos:read_pos+dup_len]
        segment_qual = qual[read_pos:read_pos+dup_len]
        new_seq = seq[:read_pos] + segment + segment + seq[read_pos+dup_len:]
        new_qual = qual[:read_pos] + segment_qual + segment_qual + qual[read_pos+dup_len:]
        return new_seq, new_qual
    return seq, qual

def modify_read(read, variants_in_region):
    """
    Modifies a read based on overlapping variants.
    """
    aligned_pairs = read.get_aligned_pairs(matches_only=False)
    ref_to_query = {r: q for q, r in aligned_pairs if q is not None and r is not None}
    
    modified = False
    new_seq = read.query_sequence
    new_qual = read.query_qualities
    
    variants_to_apply = []
    
    for var in variants_in_region:
        if var['strand'] != '.' and var['strand'] != ('-' if read.is_reverse else '+'):
            continue
        
        # VAF Check
        if random.random() > var['vaf']:
            continue

        if var['start'] in ref_to_query:
             variants_to_apply.append(var)
    
    variants_to_apply.sort(key=lambda x: x['start'], reverse=True)
    
    for var in variants_to_apply:
        ref_start = var['start']
        if ref_start not in ref_to_query:
            continue
            
        read_pos = ref_to_query[ref_start]
        vtype = var['type']
        
        if vtype.startswith('SNV'):
            parts = vtype.split(':')
            if len(parts) > 1:
                change = parts[1]
                alt = change.split('>')[1] if '>' in change else change
                s_list = list(new_seq)
                if read_pos < len(s_list):
                    s_list[read_pos] = alt
                    new_seq = "".join(s_list)
                    modified = True

        elif vtype.startswith('INS'):
            parts = vtype.split(':')
            if len(parts) > 1:
                ins_seq = parts[1]
                new_seq, new_qual = apply_ins(new_seq, new_qual, read_pos, ins_seq)
                modified = True

        elif vtype == 'DEL':
            length = var['end'] - var['start']
            if length > 0:
                new_seq, new_qual = apply_del(new_seq, new_qual, read_pos, length)
                modified = True
        
        elif vtype == 'INV':
            length = var['end'] - var['start']
            if length > 0:
                new_seq, new_qual = apply_inv(new_seq, new_qual, read_pos, length)
                modified = True
        
        elif vtype == 'DUP':
            length = var['end'] - var['start']
            if length > 0:
                new_seq, new_qual = apply_dup(new_seq, new_qual, read_pos, length)
                modified = True
    
    if modified:
        read.query_sequence = new_seq
        read.query_qualities = new_qual
        
    return read

def main():
    parser = argparse.ArgumentParser(description="Generate synthetic BAM with variants.")
    parser.add_argument("--input_bam", required=True, help="Input BAM file")
    parser.add_argument("--variants", required=True, help="Variants file")
    parser.add_argument("--output_bam", required=True, help="Output BAM file")
    parser.add_argument("--default_chrom", help="Default chromosome if not in variants file")
    
    args = parser.parse_args()
    
    variants = parse_variants(args.variants, args.default_chrom)
    
    print(f"Loaded variants for {len(variants)} chromosomes.")
    
    with pysam.AlignmentFile(args.input_bam, "rb") as infile:
        with pysam.AlignmentFile(args.output_bam, "wb", template=infile) as outfile:
            for read in infile:
                if read.is_unmapped:
                    outfile.write(read)
                    continue
                
                chrom = read.reference_name
                
                # Check for CNV variants first (global for the region)
                # We need to find if this read overlaps a CNV region
                cnv_action = None
                cnv_val = 0
                
                if chrom in variants:
                    read_start = read.reference_start
                    read_end = read.reference_end
                    
                    # Separate CNVs from other variants
                    cnv_variants = [v for v in variants[chrom] if v['type'].startswith('CNV')]
                    other_variants = [v for v in variants[chrom] if not v['type'].startswith('CNV')]
                    
                    # Check CNV overlap
                    # If multiple CNVs overlap, last one wins or undefined behavior. 
                    # We'll take the first one found for simplicity.
                    for cnv in cnv_variants:
                        if cnv['start'] < read_end and cnv['end'] > read_start:
                            # Parse CNV type
                            parts = cnv['type'].split(':')
                            if len(parts) >= 3:
                                action = parts[1] # GAIN or LOSS
                                try:
                                    val = float(parts[2])
                                    cnv_action = action
                                    cnv_val = val
                                    break
                                except ValueError:
                                    pass
                    
                    # Apply CNV logic
                    if cnv_action == 'LOSS':
                        # Downsample
                        if random.random() > cnv_val:
                            continue # Skip this read (loss)
                    
                    reads_to_write = [read]
                    if cnv_action == 'GAIN':
                        # Duplicate read
                        # val is multiplier. e.g. 2.0 = 2x reads.
                        # If val is integer, simple. If float, probabilistic.
                        # e.g. 1.5 -> 1 copy sure, 50% chance of 2nd copy.
                        base_copies = int(cnv_val)
                        remainder = cnv_val - base_copies
                        
                        # Original read is 1 copy. We need (base_copies - 1) more.
                        # Wait, GAIN:2 means total 2x? Or add 2x? Usually total.
                        # If GAIN:2, we want 2 reads total.
                        
                        num_extras = base_copies - 1
                        if random.random() < remainder:
                            num_extras += 1
                        
                        for i in range(num_extras):
                            new_read = read.__copy__() # Shallow copy might be enough if we don't modify mutable internals yet
                            new_read.query_name += f"_dup{i}"
                            reads_to_write.append(new_read)

                    # Now process each read (original + duplicates) for other variants
                    for r in reads_to_write:
                        relevant_variants = [
                            v for v in other_variants
                            if v['start'] < r.reference_end and v['end'] > r.reference_start
                        ]
                        
                        if relevant_variants:
                            r = modify_read(r, relevant_variants)
                        
                        outfile.write(r)
                else:
                    outfile.write(read)

if __name__ == "__main__":
    main()
