# %%
import pandas as pd
import re

cols = [
    "Genome", "ID", "Source", "Sample GEO", "SRA", 
    "Name", "Tissue", "Cell Type", "Disease", 
    "Sub Type", "Assay Type"
]
df=pd.read_csv("table_data.csv", usecols=cols)
df = df.applymap(lambda x: x.strip() if isinstance(x, str) else x)
df.dropna(how="all", inplace=True)
def derive_req_name(row):
    if pd.notna(row["SRA"]):
        return row["SRA"]
    match = re.search(r"\(([^)]+)\)", row["ID"])
    if match:
        return match.group(1)
    return row["ID"]


df["req_name"] = df.apply(derive_req_name, axis=1)
df

# %%
df.to_csv("meta_tbl_clean.csv", index= False)
