# %%
import pandas as pd

# %%
# %%
df=pd.read_csv("meta_tbl_clean.csv")
df

# %%
df["Genome"].value_counts()

# %%
! esearch -db sra -query "SRX187577" | efetch -format runinfo

