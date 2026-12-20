"""Fetch one publicly listed NCBI tar member and its metadata using verified byte ranges."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import math
import re
from shutil import copyfileobj
import argparse
import subprocess

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("out", type=Path, help="output directory for the tar listing, member headers and the fetched files")
out = cli.parse_args().out
out.mkdir(parents=True, exist_ok=True)
base = "https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs002453/analyses/GIA/"
url = base + "phs002453.MVP_R4.1000G_AGR.GIA.PheCodes_Neoplasms_batch1.analysis-PI.MULTI.tar"
listing = out / "mvp_neoplasms_manifest.txt"
subprocess.run(["curl","-fsSL","--retry","3","--max-time","30","-o",str(listing),url+".table_of_contents.txt"],check=True)


def fetch(start,end,path):
    length=end-start+1
    if path.exists() and path.stat().st_size==length:
        return
    headers=path.with_suffix(path.suffix+".headers")
    part=path.with_suffix(path.suffix+".partial")
    subprocess.run(["curl","-fsSL","--retry","3","--retry-all-errors","--connect-timeout","10",
                    "--max-time","120","--range",f"{start}-{end}","-D",str(headers),"-o",str(part),url],check=True)
    assert re.search(fr"(?im)^content-range:\s*bytes {start}-{end}/\d+", headers.read_text()),path
    assert part.stat().st_size==length,path
    part.replace(path)


offset=0
members={}
suffixes=("metadata.txt","txt.gz")
stem="MVP_R4.1000G_AGR.Phe_189_11.EUR.GIA.dbGaP."
for line in listing.read_text().splitlines():
    fields=line.split(maxsplit=5)
    size=int(fields[2])
    name=fields[5]
    size_of_name=len(name.encode())
    if size_of_name>100:
        offset+=512+math.ceil((size_of_name+1)/512)*512
    if any(name.endswith(stem+suffix) for suffix in suffixes):
        members[Path(name).name]=offset,size,name
    offset+=512+math.ceil(size/512)*512
assert len(members)==2

for name,(offset,size,internal_name) in members.items():
    header=out/(name+".tar_header")
    fetch(offset,offset+511,header)
    b=header.read_bytes()
    assert b[257:262]==b"ustar" and b[156:157]==b"0"
    assert b[:100].split(b"\0")[0]==internal_name.encode()[:100]
    assert int(b[124:135],8)==size
    start=offset+512
    path=out/name
    if path.exists() and path.stat().st_size==size:
        continue
    if name.endswith("metadata.txt"):
        fetch(start,start+size-1,path)
        continue
    width=32*1024*1024
    chunks=[(start+i,min(start+i+width-1,start+size-1),out/f"mvp_member_chunk_{i//width:02d}")
            for i in range(0,size,width)]
    with ThreadPoolExecutor(max_workers=5) as pool:
        for _ in pool.map(lambda args: fetch(*args),chunks):
            pass
    with path.with_suffix(".join").open("wb") as stream:
        for _,_,chunk in chunks:
            with chunk.open("rb") as handle:
                copyfileobj(handle,stream)
    path.with_suffix(".join").replace(path)
    assert path.stat().st_size==size
print("Verified metadata and full public phecode 189.11 EUR tar member.")
