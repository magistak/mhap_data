# %%
# import
import requests
import pandas as pd
import re
import time
from tqdm import tqdm

# %%
url="http://bioinformatics.sibcb.ac.cn/downLoadMHap?genome=hg19&mhapName=SRX187577"
response = requests.get(url)

print(f"Status code: {response.status_code}")
print(f"Content type: {response.headers.get('content-type')}")
print(f"Content length: {len(response.content)} bytes")
with open(f"SRX187577.mhap.gz", "wb") as f:
    f.write(response.content)

# %%
df=pd.read_csv("meta_tbl_clean.csv")
df

# %%
import os, requests, time, logging
from tqdm import tqdm

logging.basicConfig(
    filename="download_log.txt",
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)

for x in tqdm(df["req_name"]):
    out_path = f"raw/{x}.mhap.gz"

    if os.path.exists(out_path):
        logging.info(f"SKIPPED: {x} (already exists)")
        continue

    try:
        url = f"http://bioinformatics.sibcb.ac.cn/downLoadMHap?genome=hg19&mhapName={x}"
        r = requests.get(url)
        r.raise_for_status()

        with open(out_path, "wb") as f:
            f.write(r.content)

        logging.info(f"SUCCESS: {x}")

    except Exception as e:
        logging.error(f"FAILED: {x} ({e})")
        continue

    time.sleep(1)
