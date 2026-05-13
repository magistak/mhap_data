import streamlit as st
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# Load data with caching
@st.cache_data
def load_data():
    return pd.read_parquet('cometh/master_cometh_scores.parquet')

df = load_data()

# Title
st.title("Comethylation Genome Browser")
st.markdown("Interactive visualization of comethylation scores as relative position heatmap strips.")

# Sidebar for selections
st.sidebar.header("Select Region")

# Chromosome selector
chroms = sorted(df['chr'].unique())
chrom = st.sidebar.selectbox("Chromosome", chroms, index=0)

# Position range
df_chrom = df[df['chr'] == chrom]
min_pos_all = int(df_chrom['pos1'].min())
max_pos_all = int(df_chrom['pos1'].max())

min_pos_input = st.sidebar.text_input("Min Position", value=str(min_pos_all))
max_pos_input = st.sidebar.text_input("Max Position", value=str(min(min_pos_all + 10000, max_pos_all)))

# Validate inputs
try:
    min_pos = int(min_pos_input)
    max_pos = int(max_pos_input)
    if min_pos >= max_pos:
        st.sidebar.error("Min position must be less than max position.")
        min_pos = min_pos_all
        max_pos = min(min_pos_all + 10000, max_pos_all)
    elif min_pos < min_pos_all or max_pos > max_pos_all:
        st.sidebar.error(f"Positions must be between {min_pos_all} and {max_pos_all}.")
        min_pos = min_pos_all
        max_pos = min(min_pos_all + 10000, max_pos_all)
except ValueError:
    st.sidebar.error("Please enter valid integer positions.")
    min_pos = min_pos_all
    max_pos = min(min_pos_all + 10000, max_pos_all)

# Filter data
df_strip = df[
    (df["chr"] == chrom) & 
    (df["pos1"] >= min_pos) & (df["pos1"] <= max_pos) &
    (df["pos2"] >= min_pos) & (df["pos2"] <= max_pos)
]

st.write(f"Selected: {chrom}:{min_pos}-{max_pos}")
st.write(f"Pairs in range: {len(df_strip)}")

if not df_strip.empty:
    # Progress
    with st.spinner("Computing heatmap..."):
        # Get unique positions
        positions = sorted(set(df_strip['pos1'].tolist() + df_strip['pos2'].tolist()))
        pos_to_index = {pos: i for i, pos in enumerate(positions)}
        
        # Compute relative ranges
        rels = [pos_to_index[row['pos2']] - pos_to_index[row['pos1']] for _, row in df_strip.iterrows()]
        if rels:
            min_rel = min(rels)
            max_rel = max(rels)
            max_abs = max(abs(min_rel), abs(max_rel))
            relative_min, relative_max = -max_abs, max_abs
        else:
            relative_min, relative_max = -10, 10
        
        offset = -relative_min
        num_rel = relative_max - relative_min + 1
        
        # Create matrix
        matrix = np.full((num_rel, len(positions)), np.nan)
        
        # Fill matrix
        for _, row in df_strip.iterrows():
            i1 = pos_to_index[row['pos1']]
            i2 = pos_to_index[row['pos2']]
            rel = i2 - i1
            if relative_min <= rel <= relative_max:
                matrix[rel + offset, i1] = row['cometh_score']
                matrix[-rel + offset, i2] = row['cometh_score']
        
        # Set diagonal
        for i in range(len(positions)):
            matrix[offset, i] = 1
        
        # Plot
        fig, ax = plt.subplots(figsize=(20, 6), dpi=100)
        mask = np.isnan(matrix)
        matrix_reversed = matrix[::-1]
        mask_reversed = mask[::-1]
        yticklabels_reversed = [f'{r}' for r in range(relative_max, relative_min - 1, -1)]
        
        sns.heatmap(
            matrix_reversed,
            mask=mask_reversed,
            cmap='RdYlBu_r',
            center=0,
            vmin=-1,
            vmax=1,
            cbar_kws={'label': 'Comethylation Score'},
            xticklabels=False,
            yticklabels=yticklabels_reversed,
            square=False,
            ax=ax
        )
        
        ax.set_title(f'Relative Position Heatmap ({chrom}:{min_pos}-{max_pos})')
        ax.set_xlabel('CpG Position')
        ax.set_ylabel('Relative CpG Index')
        
        st.pyplot(fig, use_container_width=True)
else:
    st.warning("No comethylation pairs found in the selected range. Try expanding the position range.")