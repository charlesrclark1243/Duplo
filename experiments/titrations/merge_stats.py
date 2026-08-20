#!/usr/bin/env python3

from argparse import ArgumentParser
import pandas as pd

def parse_args():
    parser = ArgumentParser()
    parser.add_argument('--host_stats', required = True)
    parser.add_argument('--viral_stats', required = True)
    parser.add_argument('--host_stats_pre_dedup', required = False)
    parser.add_argument('--viral_stats_pre_dedup', required = False)
    parser.add_argument('--outfile', required = True)
    return parser.parse_args()

def prep_host_stats(host_stats):
    df = pd.read_table(host_stats)
    df.drop(columns=['Unmapped'], inplace=True)
    df.columns = ['Sample', 'NumberOfInputReads', 'MappedToHost']
    return df

def prep_viral_stats(viral_stats):
    df = pd.read_table(viral_stats)
    df.drop(columns=['NumberOfInputReads', 'Unmapped'], inplace=True)
    df.columns=['Sample', 'MappedToViralDB']
    return df

def on_target_stats(host_df, viral_df, outfile, host_df_pre=None, viral_df_pre=None):
    final_df = pd.merge(host_df, viral_df, on=['Sample'])
    final_df['Unmapped'] = final_df['NumberOfInputReads'] - (final_df['MappedToHost'] + final_df['MappedToViralDB'])
    final_df['HostReadsPercent'] = (final_df['MappedToHost']/final_df['NumberOfInputReads'])*100
    final_df['OnTargetPercent'] = (final_df['MappedToViralDB']/final_df['NumberOfInputReads'])*100
    if host_df_pre is not None and viral_df_pre is not None:
        pre_df = pd.merge(host_df_pre, viral_df_pre, on=['Sample'])
        pre_df = pre_df.rename(columns={
            'NumberOfInputReads': 'NumberOfInputReads_PreDedup',
            'MappedToHost': 'MappedToHost_PreDedup',
            'MappedToViralDB': 'MappedToViralDB_PreDedup',
        })
        pre_df['Unmapped_PreDedup'] = pre_df['NumberOfInputReads_PreDedup'] - (pre_df['MappedToHost_PreDedup'] + pre_df['MappedToViralDB_PreDedup'])
        pre_df['HostReadsPercent_PreDedup'] = (pre_df['MappedToHost_PreDedup']/pre_df['NumberOfInputReads_PreDedup'])*100
        pre_df['OnTargetPercent_PreDedup'] = (pre_df['MappedToViralDB_PreDedup']/pre_df['NumberOfInputReads_PreDedup'])*100
        final_df = pd.merge(final_df, pre_df, on=['Sample'])
    final_df.to_csv(outfile, index=False, sep='\t')

def main():
    args = parse_args()
    host_df = prep_host_stats(args.host_stats)
    viral_df = prep_viral_stats(args.viral_stats)
    host_df_pre = prep_host_stats(args.host_stats_pre_dedup) if args.host_stats_pre_dedup else None
    viral_df_pre = prep_viral_stats(args.viral_stats_pre_dedup) if args.viral_stats_pre_dedup else None
    on_target_stats(host_df, viral_df, args.outfile, host_df_pre, viral_df_pre)

if __name__ == '__main__':
    main()