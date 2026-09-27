import argparse, sys
from pathlib import Path

import pandas as pd

def parse_args() -> argparse.Namespace:
    '''
    Parse command-line arguments for merging score files.

    Returns:
        argparse.Namespace: Parsed command-line arguments.
    '''

    parser: argparse.ArgumentParser = argparse.ArgumentParser(
        name="merge_scores.py",
        description="Merge scores from multiple runs into a single TSV file."
    )

    parser.add_argument(
        '--input-files', '-i', nargs='+', required=True,
        help='List of input TSV files containing scores to merge.'
    )
    parser.add_argument(
        '--output-file', '-o', required=True, type=str,
        help='Output TSV file to write the merged scores.'
    )

    return parser.parse_args()

def create_output_dir(output_file: str) -> None:
    '''
    Create the output directory if it does not exist.

    Args:
        output_file (str): Path to the output file.
    '''
    output_path: Path = Path(output_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)

def load_df(infile: str) -> pd.DataFrame:
    '''
    Load a TSV file into a pandas DataFrame.

    Args:
        infile (str): Path to the input TSV file.
    
    Returns:
        pd.DataFrame: Loaded DataFrame from the TSV file.
    '''
    
    try:
        df: pd.DataFrame = pd.read_csv(infile, sep='\t')
        return df
    except Exception as e:
        print(f"Error loading file {infile}: {e}")
        sys.exit(1)

def merge_dataframes(dfs: list[pd.DataFrame]) -> pd.DataFrame:
    '''
    Merge a list of pandas DataFrames into a single DataFrame.

    Args:
        dfs (list[pd.DataFrame]): List of DataFrames to merge.

    Returns:
        pd.DataFrame: Merged DataFrame.
    '''

    try:
        merged_df: pd.DataFrame = pd.concat(dfs, ignore_index=True)
        return merged_df
    except Exception as e:
        print(f"Error merging dataframes: {e}")
        sys.exit(1)

def save_df(df: pd.DataFrame, outfile: str) -> None:
    '''
    Save a pandas DataFrame to a TSV file.

    Args:
        df (pd.DataFrame): DataFrame to save.
        outfile (str): Path to the output TSV file.
    '''

    try:
        df.to_csv(outfile, sep='\t', index=False)
        print(f"Merged scores saved to {outfile}")
    except Exception as e:
        print(f"Error saving merged dataframe to {outfile}: {e}")
        sys.exit(1)

def main() -> None:
    '''
    Main function to handle merging of score files.

    This function orchestrates the parsing of command-line arguments, loading of input files, merging of DataFrames, and saving the final merged DataFrame to the specified output file.
    '''
    
    args: argparse.Namespace = parse_args()
    create_output_dir(args.output_file)

    dfs: list[pd.DataFrame] = []
    for infile in args.input_files:
        df: pd.DataFrame = load_df(infile)
        dfs.append(df)

    merged_df: pd.DataFrame = merge_dataframes(dfs)
    save_df(merged_df, args.output_file)

if __name__ == "__main__": 
    main()