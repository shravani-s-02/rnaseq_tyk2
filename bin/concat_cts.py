#!/usr/bin/env python3

import argparse
import pandas as pd
import os

parser = argparse.ArgumentParser(description="Concat exon files")
parser.add_argument('-i', dest='inputs', nargs='+', help='Exon files from VERSE', required=True)
parser.add_argument('-o', dest='output', help='Counts Matrix', required=True)
args = parser.parse_args()

dfs = []
for file in args.inputs:
        sample_name = os.path.basename(file).replace('.exon.txt', '')
        df = pd.read_csv(file, sep=r'\s+', index_col=0)
        df = df.iloc[:, 0].rename(sample_name)
        dfs.append(df)

counts = pd.concat(dfs, axis=1).astype(int)
counts.index.name = 'gene'
counts.to_csv(args.output, sep='\t')