# import csv
# import os

# def separate_up_down_genes(results_file, p_threshold=0.05, output_prefix=None):
#     """
#     Separate significant genes into up and down-regulated lists for GSEA.
    
#     Parameters:
#     - results_file: Path to CSV containing paired t-test results
#     - p_threshold: Significance threshold (default 0.05)
#     - output_prefix: Prefix for output files (default: use input filename base)
    
#     Returns:
#     - Paths to up and down regulated gene list files
#     """
#     print(f"\n=== Processing file: {results_file} ===")
#     print(f"Using p-value threshold: {p_threshold}")
    
#     if output_prefix is None:
#         output_prefix = os.path.splitext(os.path.basename(results_file))[0]
    
#     # Output files
#     up_file = f"{output_prefix}_increased_in_LPS.txt"
#     down_file = f"{output_prefix}_decreased_in_LPS.txt"
#     all_sig_file = f"{output_prefix}_all_significant.txt"
    
#     print(f"Output files will be created with prefix: {output_prefix}")
    
#     # Initialize gene lists
#     up_genes = []
#     down_genes = []
#     all_genes = []
    
#     # Debug counters
#     total_lines = 0
#     total_parsed = 0
#     failed_gene_id = 0
#     failed_p_value = 0
#     invalid_direction = 0
    
#     # Read the results file
#     print("\nReading and processing results file...")
#     try:
#         with open(results_file, 'r') as f:
#             reader = csv.DictReader(f)
#             # Print header to verify expected columns
#             print(f"File columns: {', '.join(reader.fieldnames)}")
            
#             total = 0
#             sig_count = 0
#             up_count = 0
#             down_count = 0
            
#             for row in reader:
#                 total_lines += 1
                
#                 if total_lines % 1000 == 0:
#                     print(f"  Processed {total_lines} lines...")
                
#                 # Get gene ID from transcript ID
#                 transcript_id = row['transcript_id']
#                 gene_id = None
                
#                 # Extract ENSMUSG ID pattern
#                 if '_ENSMUSG' in transcript_id:
#                     parts = transcript_id.split('_ENSMUSG')
#                     if len(parts) > 1:
#                         gene_id = 'ENSMUSG' + parts[1].split('.')[0]
#                 elif 'ENSMUSG' in transcript_id:
#                     # Handle case where ENSMUSG may appear differently
#                     parts = transcript_id.split('ENSMUSG')
#                     if len(parts) > 1:
#                         gene_id = 'ENSMUSG' + parts[1].split('.')[0]
                
#                 # Skip if we can't extract a gene ID
#                 if not gene_id:
#                     failed_gene_id += 1
#                     if failed_gene_id <= 5:
#                         print(f"  WARNING: Could not extract gene ID from transcript: {transcript_id}")
#                     continue
                
#                 total_parsed += 1
                    
#                 try:
#                     # Check if significant
#                     p_value = float(row['p_value'])
#                     is_significant = p_value < p_threshold
                    
#                     if is_significant:
#                         sig_count += 1
#                         direction = row.get('direction', '')
                        
#                         # Sample printout of significant genes
#                         if sig_count <= 5:
#                             print(f"  Significant gene found: {gene_id}, p-value: {p_value:.6f}, direction: {direction}")
                        
#                         # Add to appropriate list based on direction
#                         if 'Increased in LPS' in direction:
#                             up_genes.append(gene_id)
#                             up_count += 1
#                         elif 'Decreased in LPS' in direction:
#                             down_genes.append(gene_id)
#                             down_count += 1
#                         else:
#                             invalid_direction += 1
#                             if invalid_direction <= 5:
#                                 print(f"  WARNING: Unknown direction '{direction}' for gene {gene_id}")
#                             continue
                        
#                         # Add to all significant genes
#                         all_genes.append(gene_id)
                        
#                         # Debug sample of first few genes
#                         total += 1
                        
#                 except (ValueError, KeyError) as e:
#                     failed_p_value += 1
#                     if failed_p_value <= 5:
#                         print(f"  WARNING: Could not process p-value for {transcript_id}: {e}")
#                     continue
#     except Exception as e:
#         print(f"ERROR opening or reading file: {e}")
#         return None, None, None
    
#     # Print some sample genes
#     print("\nSample of identified genes:")
#     print("  Up-regulated (Increased in LPS):")
#     for i, gene in enumerate(up_genes[:5]):
#         print(f"    {i+1}. {gene}")
#     if len(up_genes) > 5:
#         print(f"    ... plus {len(up_genes)-5} more")
        
#     print("  Down-regulated (Decreased in LPS):")
#     for i, gene in enumerate(down_genes[:5]):
#         print(f"    {i+1}. {gene}")
#     if len(down_genes) > 5:
#         print(f"    ... plus {len(down_genes)-5} more")
    
#     # Check for duplicates
#     up_unique = len(set(up_genes))
#     down_unique = len(set(down_genes))
#     all_unique = len(set(all_genes))
    
#     print(f"\nUnique gene counts:")
#     print(f"  Up-regulated: {up_unique} (vs {len(up_genes)} total)")
#     print(f"  Down-regulated: {down_unique} (vs {len(down_genes)} total)")
#     print(f"  All significant: {all_unique} (vs {len(all_genes)} total)")
    
#     # Remove duplicates for the output files
#     up_genes = list(set(up_genes))
#     down_genes = list(set(down_genes))
#     all_genes = list(set(all_genes))
    
#     # Write output files
#     print("\nWriting output files...")
#     try:
#         with open(up_file, 'w') as f:
#             for gene in up_genes:
#                 f.write(f"{gene}\n")
#         print(f"  Wrote {len(up_genes)} genes to {up_file}")
        
#         with open(down_file, 'w') as f:
#             for gene in down_genes:
#                 f.write(f"{gene}\n")
#         print(f"  Wrote {len(down_genes)} genes to {down_file}")
        
#         with open(all_sig_file, 'w') as f:
#             for gene in all_genes:
#                 f.write(f"{gene}\n")
#         print(f"  Wrote {len(all_genes)} genes to {all_sig_file}")
    
#     except Exception as e:
#         print(f"ERROR writing output files: {e}")
    
#     # Print processing stats
#     print("\n=== Processing Summary ===")
#     print(f"Total lines in file: {total_lines}")
#     print(f"Successfully parsed transcript IDs: {total_parsed}")
#     print(f"Failed to extract gene ID: {failed_gene_id}")
#     print(f"Failed to process p-value: {failed_p_value}")
#     print(f"Invalid direction values: {invalid_direction}")
#     print(f"Significant genes: {sig_count} ({sig_count/total_parsed*100:.2f}% of parsed)")
#     print(f"Increased in LPS: {up_count} ({up_count/sig_count*100:.2f}% of significant)")
#     print(f"Decreased in LPS: {down_count} ({down_count/sig_count*100:.2f}% of significant)")
    
#     return up_file, down_file, all_sig_file

# def main():
#     # Using your specific file path
#     results_file = "/private/groups/brookslab/ayibrahi/scripts/paired_ttest_results_withchecksplice_Dataset_2.csv"
    
#     # Separate genes
#     up_file, down_file, all_file = separate_up_down_genes(results_file, p_threshold=0.05)
    
#     if not up_file or not down_file or not all_file:
#         print("ERROR: File processing failed. Please check the error messages above.")
#         return
    
#     # Instructions for PANTHER GSEA
#     print("\n=== Instructions for PANTHER GSEA Analysis ===")
#     print("1. Go to http://pantherdb.org/")
#     print("2. Select 'Statistical overrepresentation test'")
#     print("3. Upload your gene list (increased/decreased/all)")
#     print("4. Select 'Mus musculus' as the organism")
#     print("5. For reference list, use 'all genes in database' or upload a custom list of all tested genes")
#     print("6. Select annotation dataset (e.g., GO Biological Process, Reactome pathways)")
#     print("7. Run the analysis")
    
#     print("\nNote: For best results, use the unique gene sets produced by this script.")

# if __name__ == "__main__":
#     main()

import csv
import os

def separate_up_down_genes(results_file, p_threshold=0.05, output_prefix=None):
    """
    Separate significant genes into up and down-regulated lists for GSEA.
    Include additional values in the output files.
    Also track transcripts that failed gene ID extraction.
    
    Parameters:
    - results_file: Path to CSV containing paired t-test results
    - p_threshold: Significance threshold (default 0.05)
    - output_prefix: Prefix for output files (default: use input filename base)
    
    Returns:
    - Paths to up and down regulated gene list files
    """
    print(f"\n=== Processing file: {results_file} ===")
    print(f"Using p-value threshold: {p_threshold}")
    
    if output_prefix is None:
        output_prefix = os.path.splitext(os.path.basename(results_file))[0]
    
    # Output files
    up_file = f"{output_prefix}_increased_in_LPS.csv"
    down_file = f"{output_prefix}_decreased_in_LPS.csv"
    all_sig_file = f"{output_prefix}_all_significant.csv"
    failed_extract_file = f"{output_prefix}_failed_gene_extraction.csv"
    
    # Simple gene list files for PANTHER (now with transcript_id)
    up_list_file = f"{output_prefix}_increased_in_LPS_genelist.txt"
    down_list_file = f"{output_prefix}_decreased_in_LPS_genelist.txt"
    all_list_file = f"{output_prefix}_all_significant_genelist.txt"
    
    print(f"Output files will be created with prefix: {output_prefix}")
    
    # Initialize result lists
    up_results = []
    down_results = []
    all_results = []
    failed_extract_results = []
    
    # Track transcript to gene mapping to handle duplicates
    transcript_to_gene = {}
    gene_to_best_result = {}
    
    # Debug counters
    total_lines = 0
    total_parsed = 0
    failed_gene_id = 0
    failed_p_value = 0
    
    # Read the results file
    print("\nReading and processing results file...")
    try:
        with open(results_file, 'r') as f:
            reader = csv.DictReader(f)
            # Print header to verify expected columns
            print(f"File columns: {', '.join(reader.fieldnames)}")
            
            total = 0
            sig_count = 0
            up_count = 0
            down_count = 0
            
            for row in reader:
                total_lines += 1
                
                if total_lines % 1000 == 0:
                    print(f"  Processed {total_lines} lines...")
                
                # Get gene ID from transcript ID
                transcript_id = row['transcript_id']
                gene_id = None
                
                # Extract ENSMUSG ID pattern
                if '_ENSMUSG' in transcript_id:
                    parts = transcript_id.split('_ENSMUSG')
                    if len(parts) > 1:
                        gene_id = 'ENSMUSG' + parts[1].split('.')[0]
                elif 'ENSMUSG' in transcript_id:
                    # Handle case where ENSMUSG may appear differently
                    parts = transcript_id.split('ENSMUSG')
                    if len(parts) > 1:
                        gene_id = 'ENSMUSG' + parts[1].split('.')[0]
                
                # Check if we can't extract a gene ID
                if not gene_id:
                    failed_gene_id += 1
                    if failed_gene_id <= 5:
                        print(f"  WARNING: Could not extract gene ID from transcript: {transcript_id}")
                    
                    # Add to failed extraction results
                    try:
                        p_value = float(row['p_value'])
                        is_significant = p_value < p_threshold
                        
                        failed_result = {
                            'transcript_id': transcript_id,
                            'p_value': p_value,
                            'mean_diff': float(row.get('mean_diff', 0)),
                            'control_mean': float(row.get('control_mean', 0)),
                            'lps_mean': float(row.get('lps_mean', 0)),
                            'num_sites': int(row.get('num_sites', 0)),
                            't_statistic': float(row.get('t_statistic', 0)),
                            'direction': row.get('direction', ''),
                            'significant': is_significant
                        }
                        failed_extract_results.append(failed_result)
                    except (ValueError, KeyError) as e:
                        # Skip if we can't parse values
                        pass
                    
                    continue
                
                # Map transcript to gene
                transcript_to_gene[transcript_id] = gene_id
                
                total_parsed += 1
                    
                try:
                    # Check if significant
                    p_value = float(row['p_value'])
                    is_significant = p_value < p_threshold
                    
                    if is_significant:
                        sig_count += 1
                        direction = row.get('direction', '')
                        
                        # Create result record with all relevant values
                        result = {
                            'gene_id': gene_id,
                            'transcript_id': transcript_id,
                            'p_value': p_value,
                            'mean_diff': float(row.get('mean_diff', 0)),
                            'control_mean': float(row.get('control_mean', 0)),
                            'lps_mean': float(row.get('lps_mean', 0)),
                            'num_sites': int(row.get('num_sites', 0)),
                            't_statistic': float(row.get('t_statistic', 0)),
                            'direction': direction
                        }
                        
                        # Sample printout of significant genes
                        if sig_count <= 5:
                            print(f"  Significant gene found: {gene_id}, p-value: {p_value:.6f}, direction: {direction}")
                        
                        # Track best result per gene (lowest p-value)
                        if gene_id not in gene_to_best_result or p_value < gene_to_best_result[gene_id]['p_value']:
                            gene_to_best_result[gene_id] = result
                        
                        # Add to appropriate list based on direction
                        if 'Increased in LPS' in direction:
                            up_results.append(result)
                            up_count += 1
                        elif 'Decreased in LPS' in direction:
                            down_results.append(result)
                            down_count += 1
                        
                        # Add to all significant genes
                        all_results.append(result)
                        
                        total += 1
                        
                except (ValueError, KeyError) as e:
                    failed_p_value += 1
                    if failed_p_value <= 5:
                        print(f"  WARNING: Could not process p-value for {transcript_id}: {e}")
                    continue
    except Exception as e:
        print(f"ERROR opening or reading file: {e}")
        return None, None, None
    
    # Get unique gene IDs (keeping the best result for each)
    up_genes = {r['gene_id']: r for r in up_results}.values()
    down_genes = {r['gene_id']: r for r in down_results}.values()
    all_genes = {r['gene_id']: r for r in all_results}.values()
    
    # Print some sample genes
    print("\nSample of identified genes:")
    print("  Up-regulated (Increased in LPS):")
    for i, result in enumerate(list(up_genes)[:5]):
        print(f"    {i+1}. {result['gene_id']}: p={result['p_value']:.6f}, diff={result['mean_diff']:.4f}, sites={result['num_sites']}")
        print(f"       transcript: {result['transcript_id']}")
    if len(up_genes) > 5:
        print(f"    ... plus {len(up_genes)-5} more")
        
    print("  Down-regulated (Decreased in LPS):")
    for i, result in enumerate(list(down_genes)[:5]):
        print(f"    {i+1}. {result['gene_id']}: p={result['p_value']:.6f}, diff={result['mean_diff']:.4f}, sites={result['num_sites']}")
        print(f"       transcript: {result['transcript_id']}")
    if len(down_genes) > 5:
        print(f"    ... plus {len(down_genes)-5} more")
    
    # Print info about failed extractions
    print("\nFailed gene ID extractions:")
    sig_failed = sum(1 for r in failed_extract_results if r['significant'])
    print(f"  Total transcripts without gene ID: {len(failed_extract_results)}")
    print(f"  Significant transcripts without gene ID: {sig_failed}")
    if failed_extract_results:
        print("  Examples of transcripts without gene ID:")
        for i, result in enumerate(failed_extract_results[:5]):
            print(f"    {i+1}. {result['transcript_id']}: p={result['p_value']:.6f}, diff={result['mean_diff']:.4f}, sites={result['num_sites']}")
    
    # Print unique counts
    print(f"\nUnique gene counts:")
    print(f"  Up-regulated: {len(up_genes)} (from {up_count} total transcript results)")
    print(f"  Down-regulated: {len(down_genes)} (from {down_count} total transcript results)")
    print(f"  All significant: {len(all_genes)} (from {len(all_results)} total transcript results)")
    
    # Write detailed output files with values
    print("\nWriting output files...")
    try:
        # Detailed CSV files with all values
        fieldnames = ['gene_id', 'transcript_id', 'p_value', 'mean_diff', 'control_mean', 
                     'lps_mean', 'num_sites', 't_statistic', 'direction']
        
        # Write up-regulated results
        with open(up_file, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for result in up_results:
                writer.writerow(result)
        print(f"  Wrote {len(up_results)} results to {up_file}")
        
        # Write down-regulated results
        with open(down_file, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for result in down_results:
                writer.writerow(result)
        print(f"  Wrote {len(down_results)} results to {down_file}")
        
        # Write all significant results
        with open(all_sig_file, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for result in all_results:
                writer.writerow(result)
        print(f"  Wrote {len(all_results)} results to {all_sig_file}")
        
        # Write failed gene ID extraction results
        failed_fieldnames = ['transcript_id', 'p_value', 'mean_diff', 'control_mean', 
                           'lps_mean', 'num_sites', 't_statistic', 'direction', 'significant']
        with open(failed_extract_file, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=failed_fieldnames)
            writer.writeheader()
            for result in failed_extract_results:
                writer.writerow(result)
        print(f"  Wrote {len(failed_extract_results)} results to {failed_extract_file}")
        
        # Write gene list files for PANTHER (now including transcript_id)
        with open(up_list_file, 'w') as f:
            # Write header
            f.write("gene_id\ttranscript_id\tp_value\tmean_diff\n")
            # Write data
            for result in up_results:
                f.write(f"{result['gene_id']}\t{result['transcript_id']}\t{result['p_value']}\t{result['mean_diff']}\n")
        print(f"  Wrote {len(up_results)} entries to {up_list_file}")
        
        with open(down_list_file, 'w') as f:
            # Write header
            f.write("gene_id\ttranscript_id\tp_value\tmean_diff\n")
            # Write data
            for result in down_results:
                f.write(f"{result['gene_id']}\t{result['transcript_id']}\t{result['p_value']}\t{result['mean_diff']}\n")
        print(f"  Wrote {len(down_results)} entries to {down_list_file}")
        
        with open(all_list_file, 'w') as f:
            # Write header
            f.write("gene_id\ttranscript_id\tp_value\tmean_diff\n")
            # Write data
            for result in all_results:
                f.write(f"{result['gene_id']}\t{result['transcript_id']}\t{result['p_value']}\t{result['mean_diff']}\n")
        print(f"  Wrote {len(all_results)} entries to {all_list_file}")
        
    except Exception as e:
        print(f"ERROR writing output files: {e}")
    
    # Print processing stats
    print("\n=== Processing Summary ===")
    print(f"Total lines in file: {total_lines}")
    print(f"Successfully parsed transcript IDs: {total_parsed}")
    print(f"Failed to extract gene ID: {failed_gene_id}")
    print(f"Failed to process p-value: {failed_p_value}")
    print(f"Significant genes: {sig_count} ({sig_count/total_parsed*100:.2f}% of parsed)")
    print(f"Increased in LPS: {up_count} ({up_count/sig_count*100:.2f}% of significant)")
    print(f"Decreased in LPS: {down_count} ({down_count/sig_count*100:.2f}% of significant)")
    print(f"Unique increased genes: {len(up_genes)}")
    print(f"Unique decreased genes: {len(down_genes)}")
    print(f"Total unique significant genes: {len(all_genes)}")
    
    return up_list_file, down_list_file, all_list_file

def main():
    # Using your specific file path
    results_file = "/private/groups/brookslab/ayibrahi/scripts/paired_ttest_results_withchecksplice_Dataset_2.csv"
    
    # Separate genes
    up_file, down_file, all_file = separate_up_down_genes(results_file, p_threshold=0.05)
    
    if not up_file or not down_file or not all_file:
        print("ERROR: File processing failed. Please check the error messages above.")
        return
    
    # Instructions for PANTHER GSEA
    print("\n=== Instructions for PANTHER GSEA Analysis ===")
    print("1. Go to http://pantherdb.org/")
    print("2. Select 'Statistical overrepresentation test'")
    print("3. For PANTHER, upload only the gene_id column from the gene list files")
    print("   (you'll need to extract just the first column)")
    print("4. Select 'Mus musculus' as the organism")
    print("5. For reference list, use 'all genes in database' or upload a custom list of all tested genes")
    print("6. Select annotation dataset (e.g., GO Biological Process, Reactome pathways)")
    print("7. Run the analysis")
    
    print("\nNote: The gene list text files now include transcript_id, p-value, and mean_diff")
    print("for additional analysis or filtering. The CSV files contain full details.")
    print("Check the failed_gene_extraction.csv file to review transcripts that couldn't be mapped to genes.")

if __name__ == "__main__":
    main()