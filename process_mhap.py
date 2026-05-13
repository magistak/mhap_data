# %%
import pandas as pd

# %%
path="raw/DRX036830.mhap.gz"

# %%
!head -n 1000 {path}

# %%
df=pd.read_csv("meta_tbl_clean.csv")
df

# %%
df[pd.isna(df["ID"])]

# %%
df["Source"].value_counts()

# %%
acc ="SRX187577"

# %%
!ffq SRX187577
# %%
! source ~/.bashrc


# %%
!esearch -db sra -query "SRX187577" | efetch -format runinfo


