import gzip
import os
import subprocess
import pandas as pd
import requests

# --- Configuration ---
PGS_FILE_PATH = "PGS000768.txt.gz"
SAMPLE_NAME = "NA12878"
OUTPUT_PREFIX = "prs_result"
PLINK2_PATH = "plink2"  # Assume plink2 is in the system's PATH
BCFTOOLS_PATH = "bcftools" # Assume bcftools is in the system's PATH

# --- Functions ---

def parse_pgs_file(pgs_file_path):
    """
    Parses the gzipped PGS catalog score file.
    
    Args:
        pgs_file_path (str): Path to the PGS score file.

    Returns:
        pd.DataFrame: A DataFrame containing the required columns for PRS calculation.
    """
    print("Parsing PGS file...")
    with gzip.open(pgs_file_path, 'rt') as f:
        # Skip header lines
        lines = [line for line in f if not line.startswith('#')]
    
    # Create a DataFrame
    # The file seems to be tab-separated, let's try reading it with pandas
    from io import StringIO
    pgs_data = pd.read_csv(StringIO(''.join(lines)), sep='\t')

    # Select and rename columns for clarity and plink compatibility
    required_cols = {
        'rsID': 'ID',
        'chr_name': 'CHR',
        'chr_position': 'POS',
        'effect_allele': 'A1',
        'effect_weight': 'BETA'
    }
    
    # Check if all required columns are in the dataframe
    if not all(col in pgs_data.columns for col in required_cols.keys()):
        # Try to find alternative columns if they exist
        # For example, some files use 'hm_rsID' instead of 'rsID'
        if 'hm_rsID' in pgs_data.columns and 'rsID' not in pgs_data.columns:
            pgs_data.rename(columns={'hm_rsID': 'rsID'}, inplace=True)
        # Add other potential renamings here if needed
    
    pgs_df = pgs_data[list(required_cols.keys())].copy()
    pgs_df.rename(columns=required_cols, inplace=True)

    # Ensure chromosome column has 'chr' prefix
    pgs_df['CHR'] = pgs_df['CHR'].astype(str)
    pgs_df['CHR'] = pgs_df['CHR'].apply(lambda x: x if x.startswith('chr') else 'chr' + x)
    
    print(f"Successfully parsed {len(pgs_df)} variants from the PGS file.")
    return pgs_df

def liftover_coordinates(pgs_df, from_build='hg38', to_build='hg19'):
    """
    Converts genomic coordinates from one build to another using the pyliftover library.
    This is a more robust method than the previous API scraping.
    
    Args:
        pgs_df (pd.DataFrame): DataFrame with CHR and POS columns.
        from_build (str): The original genome build.
        to_build (str): The target genome build.

    Returns:
        pd.DataFrame: DataFrame with updated POS column, and unmapped rows removed.
    """
    # This implementation is specific to hg38 -> hg19 (GRCh37)
    if from_build != 'hg38' or to_build != 'hg19':
        print(f"  Warning: This liftover implementation only supports hg38 to hg19. Skipping.")
        return pgs_df
        
    try:
        from pyliftover import LiftOver
    except ImportError:
        print("  Error: pyliftover library not found.")
        print("  Please install it by running: pip install pyliftover")
        # Return the original dataframe to avoid crashing the whole script
        return pgs_df

    print(f"Performing liftover from {from_build} to {to_build} using pyliftover...")

    # Define chain file URL and local path
    chain_file_name = 'hg38ToHg19.over.chain.gz'
    chain_file_url = f'http://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/{chain_file_name}'

    # Helper function to download the chain file
    def download_chain_file(url, filename):
        print(f"Downloading required chain file: {filename}...")
        try:
            with requests.get(url, stream=True) as r:
                r.raise_for_status()
                with open(filename, 'wb') as f:
                    for chunk in r.iter_content(chunk_size=8192):
                        f.write(chunk)
            print("Download complete.")
            return True
        except requests.exceptions.RequestException as e:
            print(f"  Error: Could not download chain file for liftover: {e}")
            return False

    # Download chain file if it doesn't exist
    if not os.path.exists(chain_file_name):
        if not download_chain_file(chain_file_url, chain_file_name):
            print("  Skipping liftover due to download failure.")
            return pgs_df

    # Initialize LiftOver
    try:
        lo = LiftOver(chain_file_name)
    except Exception as e:
        print(f"  Error initializing LiftOver with chain file: {e}")
        print("  Skipping liftover.")
        return pgs_df

    new_coords_list = []
    unmapped_count = 0

    # Ensure 'chr' prefix for pyliftover
    pgs_df['CHR_liftover'] = pgs_df['CHR'].astype(str).apply(lambda x: x if x.startswith('chr') else 'chr' + x)

    for _, row in pgs_df.iterrows():
        lifted = lo.convert_coordinate(row['CHR_liftover'], row['POS'])
        
        if lifted:
            # Take the first and best mapping, ensure chromosome format is consistent
            new_chrom = lifted[0][0]
            new_pos = lifted[0][1]
            new_coords_list.append({'ID': row['ID'], 'CHR': new_chrom, 'POS': new_pos})
        else:
            unmapped_count += 1
            
    pgs_df.drop(columns=['CHR_liftover'], inplace=True)

    if not new_coords_list:
        print(f"  Error: Liftover resulted in 0 mapped variants. {unmapped_count} variants failed to map.")
        return pd.DataFrame()
        
    # Create a new dataframe from the lifted-over coordinates
    lifted_df = pd.DataFrame(new_coords_list)
    
    # Merge back with original dataframe to keep other columns (A1, BETA)
    # Use 'ID' (rsID) as the key
    merged_df = pd.merge(lifted_df, pgs_df.drop(columns=['CHR', 'POS']), on='ID')
    
    print(f"  Liftover successful: {len(merged_df)} of {len(pgs_df)} variants were mapped.")
    if unmapped_count > 0:
        print(f"  {unmapped_count} variants could not be mapped and were discarded.")
        
    return merged_df


def fetch_genotypes_from_1000g(pgs_df, sample_name, output_vcf_path):
    """
    Fetches genotypes for the specified sample and variants from the 1000 Genomes public FTP server.

    Args:
        pgs_df (pd.DataFrame): DataFrame with variant information (CHR, POS).
        sample_name (str): The sample ID to extract (e.g., NA12878).
        output_vcf_path (str): Path to save the output VCF file.
    """
    print("Fetching genotypes from 1000 Genomes...")
    
    # Base URL for 1000 Genomes phase 3 data on AWS S3
    base_url = "http://s3.amazonaws.com/1000genomes/release/20130502/"
    
    vcf_files = []

    # Group by chromosome to query one chromosome at a time
    for chrom, group in pgs_df.groupby('CHR'):
        print(f"  Fetching variants on {chrom}...")
        
        # --- CRITICAL FIX ---
        # The regions file needs chromosome names WITHOUT the 'chr' prefix
        # to match the contig names inside the 1000G VCF files (which are e.g., '1', '2').
        regions_df = group.copy()
        regions_df['CHR'] = regions_df['CHR'].str.replace('chr', '', regex=False)

        # Create a regions file for bcftools
        regions_file = f"{OUTPUT_PREFIX}_{chrom}_regions.txt"
        regions_df[['CHR', 'POS']].to_csv(regions_file, sep='\t', header=False, index=False)
        
        # The URL for the filename on the server DOES use the 'chr' prefix.
        vcf_url = (f"{base_url}ALL.{chrom}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz")
        
        # Define the output file for this chromosome
        temp_vcf = f"{OUTPUT_PREFIX}_{chrom}.vcf.gz"
        
        # Construct and run the bcftools command
        # We will query the 1000G VCF, select our sample, and save to a temporary file
        cmd = [
            BCFTOOLS_PATH, 'view',
            '--regions-file', regions_file,
            '--samples', sample_name,
            '--output-type', 'z',  # Compressed VCF
            '--output-file', temp_vcf,
            vcf_url
        ]
        
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            vcf_files.append(temp_vcf)
            print(f"  Successfully fetched variants for {chrom}.")
        except subprocess.CalledProcessError as e:
            print(f"  Error fetching variants for {chrom}: {e.stderr}")
        finally:
            # Clean up the regions file
            os.remove(regions_file)

    # Merge the individual chromosome VCFs into one
    if vcf_files:
        print("Merging VCF files...")
        merge_cmd = [BCFTOOLS_PATH, 'concat', '-o', output_vcf_path, '-O', 'v'] + vcf_files
        try:
            subprocess.run(merge_cmd, check=True)
            print(f"Successfully created merged VCF file: {output_vcf_path}")
        except subprocess.CalledProcessError as e:
            print(f"Error merging VCF files: {e.stderr}")
        finally:
            # Clean up temporary VCF files
            for f in vcf_files:
                os.remove(f)
    else:
        print("No variants were fetched. Cannot create a VCF file.")


def fix_vcf_ids(vcf_path, pgs_df, output_path):
    """
    Fix VCF file by replacing variant IDs with rsIDs from our scoring data.
    This enables proper matching between VCF and scoring file.
    """
    print("Fixing VCF variant IDs...")
    
    # Create a position-to-rsID mapping
    # Remove 'chr' prefix for matching with VCF format
    pgs_df_clean = pgs_df.copy()
    pgs_df_clean['CHR'] = pgs_df_clean['CHR'].str.replace('chr', '', regex=False)
    
    # Create mapping: "chr:pos" -> "rsID"
    pos_to_rsid = {}
    for _, row in pgs_df_clean.iterrows():
        key = f"{row['CHR']}:{row['POS']}"
        pos_to_rsid[key] = row['ID']
    
    # Read and modify VCF file
    with open(vcf_path, 'r') as infile, open(output_path, 'w') as outfile:
        for line in infile:
            if line.startswith('#'):
                # Copy header lines as-is
                outfile.write(line)
            else:
                # Modify variant lines
                fields = line.strip().split('\t')
                if len(fields) >= 3:
                    chrom = fields[0]
                    pos = fields[1]
                    key = f"{chrom}:{pos}"
                    
                    # Replace ID if we have a matching rsID
                    if key in pos_to_rsid:
                        fields[2] = pos_to_rsid[key]
                
                outfile.write('\t'.join(fields) + '\n')
    
    print(f"Fixed VCF written to: {output_path}")

def run_plink_prs(vcf_path, pgs_df, output_prefix):
    """
    Runs plink2 to calculate the PRS.

    Args:
        vcf_path (str): Path to the VCF file with genotypes.
        pgs_df (pd.DataFrame): DataFrame with PGS information.
        output_prefix (str): Prefix for plink2 output files.
    """
    print("Running plink2 for PRS calculation...")
    
    # 1. Prepare the scoring file for plink2
    # FINAL SOLUTION: Simple 3-column format: ID A1 BETA
    scoring_file = f"{output_prefix}_scoring.txt"
    
    # Create simple scoring file: ID A1 BETA (no header)
    pgs_df[['ID', 'A1', 'BETA']].to_csv(scoring_file, sep='\t', index=False, header=False)
    
    # 2. Construct the plink2 command
    # FINAL SOLUTION: Simplest possible format
    cmd = [
        PLINK2_PATH,
        '--vcf', vcf_path,
        '--score', scoring_file, 'no-mean-imputation',
        '--out', output_prefix
    ]
    
    # 3. Run the command
    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        print("plink2 ran successfully.")
        print("plink2 stdout:", result.stdout)
        
        # 4. Report the result
        sscore_file = f"{output_prefix}.sscore"
        if os.path.exists(sscore_file):
            print(f"PRS calculation complete. Results are in: {sscore_file}")
            result_df = pd.read_csv(sscore_file, delim_whitespace=True)
            print("PRS Result:")
            print(result_df)
        else:
            print("Error: plink2 .sscore file was not created.")
            
    except subprocess.CalledProcessError as e:
        print("Error running plink2:")
        print("Exit code:", e.returncode)
        print("stdout:", e.stdout)
        print("stderr:", e.stderr)


def main():
    """
    Main function to orchestrate the PRS calculation pipeline.
    """
    pgs_df = parse_pgs_file(PGS_FILE_PATH)
    
    if pgs_df.empty:
        print("PGS DataFrame is empty after parsing. Exiting.")
        return

    # --- Add Liftover Step ---
    pgs_df_liftover = liftover_coordinates(pgs_df.copy()) # Use a copy to be safe

    if pgs_df_liftover.empty:
        print("No variants remained after liftover. Aborting.")
        return

    output_vcf_path = f"{OUTPUT_PREFIX}.vcf"
    fetch_genotypes_from_1000g(pgs_df_liftover, SAMPLE_NAME, output_vcf_path)
    
    if os.path.exists(output_vcf_path):
        # Fix VCF IDs to match our rsIDs
        fixed_vcf_path = f"{OUTPUT_PREFIX}_fixed.vcf"
        fix_vcf_ids(output_vcf_path, pgs_df_liftover, fixed_vcf_path)
        
        # IMPORTANT: Use the liftover'd dataframe for scoring and fixed VCF for matching
        run_plink_prs(fixed_vcf_path, pgs_df_liftover, OUTPUT_PREFIX)
    else:
        print(f"VCF file {output_vcf_path} not found. Aborting PRS calculation.")


if __name__ == "__main__":
    main()
