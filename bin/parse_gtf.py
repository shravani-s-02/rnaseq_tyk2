#!/usr/bin/env python3

import argparse

parser = argparse.ArgumentParser(description="GTF file to gene names")
parser.add_argument('-i', dest='input', help='GTF file', required=True)
parser.add_argument('-o', dest='output', help='Gene to ensembl id mapping file', required=True)
args = parser.parse_args()


f1 = open(args.input, "r")
f2 = open(args.output, "w")
for line in f1:
    if line.startswith("#"):
        continue
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 9 or fields[2] != "gene":
        continue

    attrs = {}
    for attr in fields[8].strip().split(";"):
        attr = attr.strip()
        if attr:
            key, _, value = attr.partition(" ")
            attrs[key] = value.strip('"')

    gene_id = attrs.get("gene_id")
    gene_name = attrs.get("gene_name", "NA")
    if gene_id:
        f2.write(f"{gene_id}\t{gene_name}\n")