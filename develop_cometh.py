#!/usr/bin/env python
# coding: utf-8

# In[2]:


import pandas as pd
import numpy as np


# # Load mhap data

# In[11]:


get_ipython().system(' zcat raw/DRX036830.mhap.gz | head -n 10000 > mhap_sample.txt')


# In[81]:


# data descriptions:
# data is in mhap format
# each row represents a read
# chr: chromosome
# start: read start position
# end: read end position
# mstr: methylation string of cpgs in the read, e.g.: "101" means 3 cpgs, first and third methylated, second unmethylated
# nc: number of copies of the read with the same methylation pattern
# strand: strand of the read (+ or -)

x=pd.read_csv("mhap_sample.txt", sep="\t", header=None,
            names=["chr", "start", "end", "mstr", "nc", "strand" ],
            dtype={"chr": str, "start": int, "end": int, "mstr": str, "nc": int, "strand": str})
x


# # Load cpg positions

# In[21]:


# data descriptions:

# data is a list of cpg positions in chromosome 1 of hg19 reference genome
# chr: chromosome
# pos: position of the cpg
# it is ready to use with mhap

cpgs=pd.read_csv("idx/hg19_CpG_chr1.txt", sep="\t", header=None,
            names=["chr","pos"],
            usecols=[0,1],
            dtype={"chr": str, "pos": int})
cpgs


# # Develop comethylation metric

# Function cometh(mhap_df, cpg_idx, cpg1: chr:pos, cpg2: chr:pos):
# 
# It computes a comethylation metric between two CpG sites in the given mhap data.

# In[54]:


cpg1 = "chr1:240435"
cpg2 = "chr1:240446"

# develop the function iteratively, function definition is the last step

# extract chromosome and position from cpg1 and cpg2, positions are integers
chr1, pos1 = cpg1.split(":")
chr2, pos2 = cpg2.split(":")
pos1 = int(pos1)
pos2 = int(pos2)

# if chromosomes are different, error
if chr1 != chr2:
    raise ValueError("CpGs are on different chromosomes")

# pos1 greater, swap
if pos1 > pos2:
    pos1, pos2 = pos2, pos1

# filter mhap data for reads that cover both cpgs
mhap_sub = x[(x["chr"] == chr1) & (x["start"] <= pos1) & (x["end"] >= pos2)]
mhap_sub

r=mhap_sub.iloc[0]

# for a row identify the indices of cpg1 and cpg2 in the methylation string
# filter cpgs for those in the region of the read
cpg_idx = cpgs[(cpgs["chr"] == chr1) &
               (cpgs["pos"] >= r["start"]) &
               (cpgs["pos"] <= r["end"])].reset_index(drop=True)

# get indices of cpg1 and cpg2 in the methylation string
cpg1_idx = cpg_idx[cpg_idx["pos"] == pos1].index[0]
cpg2_idx = cpg_idx[cpg_idx["pos"] == pos2].index[0]

# if both 0 or both 1, comethylated
# first get methylation status from the methylation string
# be careful, 0 and 1 are characters
cometh_in_read = (r["mstr"][cpg1_idx] == "0" and r["mstr"][cpg2_idx] == "0") or (r["mstr"][cpg1_idx] == "1" and r["mstr"][cpg2_idx] == "1")
cometh_in_read

# now iterate for all reads in the filtered mhap data
cometh_counts = 0
total_counts = 0
for idx, r in mhap_sub.iterrows():
    # get indices of cpg1 and cpg2 in the methylation string
    cpg_idx = cpgs[(cpgs["chr"] == r["chr"]) &
                   (cpgs["pos"] >= r["start"]) &
                   (cpgs["pos"] <= r["end"])].reset_index(drop=True)
    cpg1_idx = cpg_idx[cpg_idx["pos"] == pos1].index[0]
    cpg2_idx = cpg_idx[cpg_idx["pos"] == pos2].index[0]
    
    # check comethylation in the read
    cometh_in_read = (r["mstr"][cpg1_idx] == "0" and r["mstr"][cpg2_idx] == "0") or (r["mstr"][cpg1_idx] == "1" and r["mstr"][cpg2_idx] == "1")
    
    # update counts
    if cometh_in_read:
        cometh_counts += r["nc"]
    total_counts += r["nc"]
print(f"Comethylation metric between {cpg1} and {cpg2}: {cometh_counts}/{total_counts} = {cometh_counts/total_counts if total_counts > 0 else 'NA'}")

# calculate Beta posterior mean as comethylation metric from cometh_counts and total_counts
alpha = 0.5
beta = 0.5
if total_counts > 0:
    cometh_metric = (cometh_counts + alpha) / (total_counts + alpha + beta)
else:
    cometh_metric = 'NA'
print(f"Comethylation metric between {cpg1} and {cpg2}: {cometh_metric}")


# In[82]:


def cometh(mhap_df, cpgs, cpg1, cpg2):
    """
    Computes comethylation counts between two CpG sites in the given mhap data.
    
    Parameters:
    mhap_df (pd.DataFrame): MHAP data with columns ['chr', 'start', 'end', 'mstr', 'nc', 'strand']
    cpgs (pd.DataFrame): CpG positions with columns ['chr', 'pos']
    cpg1 (str): First CpG in format 'chr:pos'
    cpg2 (str): Second CpG in format 'chr:pos'
    
    Returns:
    dict: Dictionary with 'cometh_count' and 'total_count'
    """
    # Rename columns assuming positions: mhap_df: chr, start, end, mstr, nc, strand; cpgs: chr, pos
    mhap_df = mhap_df.copy()
    mhap_df.columns = ['chr', 'start', 'end', 'mstr', 'nc', 'strand']
    cpgs = cpgs.copy()
    cpgs.columns = ['chr', 'pos']
    
    # extract chromosome and position from cpg1 and cpg2, positions are integers
    chr1, pos1 = cpg1.split(":")
    chr2, pos2 = cpg2.split(":")
    pos1 = int(pos1)
    pos2 = int(pos2)

    # if chromosomes are different, error
    if chr1 != chr2:
        raise ValueError("CpGs are on different chromosomes")

    # pos1 greater, swap
    if pos1 > pos2:
        pos1, pos2 = pos2, pos1

    # filter mhap data for reads that cover both cpgs
    mhap_sub = mhap_df[(mhap_df["chr"] == chr1) & (mhap_df["start"] <= pos1) & (mhap_df["end"] >= pos2)]
    
    # initialize counts
    cometh_count = 0
    total_count = 0
    
    # loop through all reads in the filtered mhap data
    for idx, r in mhap_sub.iterrows():
        # filter cpgs for those in the region of the read
        cpg_idx = cpgs[(cpgs["chr"] == r["chr"]) &
                       (cpgs["pos"] >= r["start"]) &
                       (cpgs["pos"] <= r["end"])].reset_index(drop=True)
        
        # get indices of cpg1 and cpg2 in the methylation string
        cpg1_idx = cpg_idx[cpg_idx["pos"] == pos1].index[0]
        cpg2_idx = cpg_idx[cpg_idx["pos"] == pos2].index[0]
        
        # check comethylation in the read
        cometh_in_read = (r["mstr"][cpg1_idx] == "0" and r["mstr"][cpg2_idx] == "0") or (r["mstr"][cpg1_idx] == "1" and r["mstr"][cpg2_idx] == "1")
        
        # update counts
        if cometh_in_read:
            cometh_count += r["nc"]
        total_count += r["nc"]
    
    # return counts
    return {
        'cometh_count': cometh_count,
        'total_count': total_count
    }

cometh(x, cpgs, "chr1:240435", "chr1:240446")


# In[83]:


x=x[:1000]


# In[84]:


# Find all CpG pairs that have at least 1 common read - FAST VERSION

from itertools import combinations

# Get unique chromosomes from mhap data
chromosomes = x["chr"].unique()

cpg_pairs = set()  # Use set directly to avoid duplicates

# For each chromosome
for chrom in chromosomes:
    print(f"Processing {chrom}...")

    # Filter mhap data for this chromosome
    mhap_chr = x[x["chr"] == chrom].reset_index(drop=True)

    # Filter cpgs for this chromosome
    cpgs_chr = cpgs[cpgs["chr"] == chrom].reset_index(drop=True)

    # For each read, use vectorized operations to find overlapping CpGs
    for idx, read in mhap_chr.iterrows():
        # Vectorized filtering: find all CpGs in this read's range
        mask = (cpgs_chr["pos"] >= read["start"]) & (cpgs_chr["pos"] <= read["end"])
        positions = cpgs_chr.loc[mask, "pos"].values

        # If read covers at least 2 CpGs, generate all pairs efficiently
        if len(positions) >= 2:
            # Use itertools.combinations - much faster than nested loops
            for pos1, pos2 in combinations(positions, 2):
                # combinations already gives us pos1 < pos2 since positions are sorted
                cpg_pairs.add((f"{chrom}:{pos1}", f"{chrom}:{pos2}"))

# Convert to list
cpg_pairs = list(cpg_pairs)

print(
    f"\nTotal number of unique CpG pairs with at least 1 common read: {len(cpg_pairs)}"
)
print(f"\nFirst 10 CpG pairs:")
for pair in cpg_pairs[:10]:
    print(f"  {pair[0]} - {pair[1]}")

# Convert to DataFrame for easier manipulation
cpg_pairs_df = pd.DataFrame(cpg_pairs, columns=["cpg1", "cpg2"])
cpg_pairs_df


# In[ ]:


#cpg_pairs_df=cpg_pairs_df[:10]


# In[85]:


# Add relevant columns to cpg_pairs_df

print("Calculating comethylation counts for all CpG pairs...")

# Initialize lists to store results
cometh_counts_list = []
total_counts_list = []

# Calculate cometh counts for each pair
for idx, row in cpg_pairs_df.iterrows():
    if idx % 1000 == 0:
        print(f"Processing pair {idx}/{len(cpg_pairs_df)}...")

    cpg1 = row["cpg1"]
    cpg2 = row["cpg2"]

    try:
        # Call cometh function
        result = cometh(x, cpgs, cpg1, cpg2)
        print(result)

        # Extract relevant information
        cometh_counts_list.append(result["cometh_count"])
        total_counts_list.append(result["total_count"])

    except Exception as e:
        # Handle any errors
        print(f"Error processing {cpg1} - {cpg2}: {e}")
        cometh_counts_list.append(0)
        total_counts_list.append(0)

# Add columns to dataframe
cpg_pairs_df["cometh_counts"] = cometh_counts_list
cpg_pairs_df["total_counts"] = total_counts_list

# Add distance between CpGs
cpg_pairs_df["distance"] = cpg_pairs_df.apply(
    lambda row: int(row["cpg2"].split(":")[1]) - int(row["cpg1"].split(":")[1]), axis=1
)

# Sort by cometh_counts descending
cpg_pairs_df = cpg_pairs_df.sort_values("cometh_counts", ascending=False).reset_index(
    drop=True
)

print(f"\nCompleted! Total pairs: {len(cpg_pairs_df)}")
cpg_pairs_df.head(20)


# In[90]:


cpg_pairs_df


# In[91]:


import matplotlib.pyplot as plt

# Calculate cometh_fraction, handling division by zero
cpg_pairs_df["cometh_fraction"] = cpg_pairs_df.apply(
    lambda row: row["cometh_counts"] / row["total_counts"] if row["total_counts"] > 0 else np.nan,
    axis=1
)

# Visualize with histogram
plt.figure(figsize=(10, 6))
plt.hist(cpg_pairs_df["cometh_fraction"].dropna(), bins=50, edgecolor='black')
plt.xlabel('Comethylation Fraction')
plt.ylabel('Frequency')
plt.title('Histogram of Comethylation Fractions')
plt.show()


# In[92]:


import seaborn as sns

# Filter to pairs with fraction > 0.8 (co-methyl) or < 0.2 (not co-methyl)
filtered_df = cpg_pairs_df[(cpg_pairs_df['cometh_fraction'] > 0.8) | (cpg_pairs_df['cometh_fraction'] < 0.2)].copy()

# Create co_methyl category
filtered_df['co_methyl'] = filtered_df['cometh_fraction'].apply(lambda x: 'co-methyl' if x > 0.8 else 'not co-methyl')

# Plot boxplot of distance for co_methyl categories, without outliers, and add jittered points
plt.figure(figsize=(10, 6))
sns.boxplot(data=filtered_df, x='co_methyl', y='distance', showfliers=False, palette='Set2')
sns.stripplot(data=filtered_df, x='co_methyl', y='distance', jitter=True, alpha=0.6, color='black', size=3)
plt.title('Distance Distribution for Co-methylated vs Not Co-methylated CpG Pairs')
plt.xlabel('Category')
plt.ylabel('Distance (bp)')
plt.show()


# In[93]:


# Histogram of distances
plt.figure(figsize=(10, 6))
plt.hist(cpg_pairs_df['distance'], bins=50, edgecolor='black', alpha=0.7)
plt.xlabel('Distance (bp)')
plt.ylabel('Frequency')
plt.title('Histogram of Distances Between CpG Pairs')
plt.show()

