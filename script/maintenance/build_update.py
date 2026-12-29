"""Pack just the navigation tools, optionally including the two study releases."""
import argparse
import hashlib
from pathlib import Path
import zipfile


def build(combined=False,segdup=False):
    combined=combined or segdup
    prefix="rcc_segdup/" if segdup else "rcc_layout/"
    study="enrich_segdup" if segdup else "enrich_mix18"
    src=Path(__file__).resolve().parent
    root=src.parents[1]
    def source(name):
        raw=(src/name).read_bytes().replace(b"\r\n",b"\n")
        if segdup and name in ("studies.sh","RCC_UPDATE.md"):
            raw=(raw.replace(b"rcc_update.zip",b"rcc_update_segdup.zip")
                    .replace(b"rcc_layout/",prefix.encode())
                    .replace(b"enrich_mix18",study.encode())
                    .replace(b"comparison/mix18/",b"comparison/mix18_segdup/")
                    .replace(b"enrichment concurrency is 6",b"enrichment concurrency is 4"))
            if name=="RCC_UPDATE.md":
                raw=raw.replace(b"## Updated analyses",b"## Updated analyses\n\nFor enrichment alone, use `bash enrich_segdup/run.sh start`. This schedules the pilot, workers and report with success dependencies. See `enrich_segdup/README.md` for segmental duplication masking. Use the joint commands below only to launch both studies together, without a separate enrichment submission.")
        return raw
    files={}
    def add(name,raw):
        if (name in files or name.startswith("/") or ".." in name.split("/") or
            "\\" in name or ":" in name):
            raise ValueError("Unsafe or duplicate member "+name)
        files[name]=raw
    for name in ("layout.py","legacy.py","organize.py","archive_em.py","moves.csv",
                 "manage_rcc.py","EM_HISTORY.md","RCC_UPDATE.md"):
        dest={"manage_rcc.py":"manage.py","RCC_UPDATE.md":"README.md"}.get(name,name)
        add(prefix+dest,source(name))
    add(prefix+"SCANS.md",(root/"results/README.md").read_bytes().replace(b"\r\n",b"\n"))
    for name in ("archive_online.sh","archive_online.py","test_archive_online.py","README_online.md"):
        add("job/maintenance/"+name,(root/"job/maintenance"/name).read_bytes().replace(b"\r\n",b"\n"))
    if combined:
        add(prefix+"studies.sh",source("studies.sh"))
        for release in ("delta_mix_snp",study):
            with zipfile.ZipFile(str(root/(release+".zip"))) as z:
                for name in z.namelist():
                    if not name.startswith(release+"/"): raise ValueError(name)
                    add(name,z.read(name))
                check=release+"/SHA256SUMS"+(".txt" if release=="delta_mix_snp" else "")
                for line in files[check].decode().splitlines():
                    h,member=line.split("  ",1)
                    if release=="delta_mix_snp": member=release+"/"+member
                    if hashlib.sha256(files[member]).hexdigest()!=h:
                        raise ValueError("Stale source "+member)
    add(prefix+"SHA256SUMS","".join(
        "{}  {}\n".format(hashlib.sha256(v).hexdigest(),k) for k,v in sorted(files.items())).encode())
    dest=root/("rcc_update_segdup.zip" if segdup else "rcc_update.zip" if combined else "rcc_layout.zip")
    with zipfile.ZipFile(str(dest),"w",zipfile.ZIP_DEFLATED) as z:
        for name,raw in sorted(files.items()):
            z.writestr(name,raw)
    with zipfile.ZipFile(str(dest)) as z:
        assert z.testzip() is None and all(z.read(k)==v for k,v in files.items())
    print(dest,len(files),"files",dest.stat().st_size,"bytes",hashlib.sha256(dest.read_bytes()).hexdigest())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--combined",action="store_true")
    parser.add_argument("--segdup",action="store_true",help="Combined release with matched segmental duplication exclusions")
    args=parser.parse_args()
    build(args.combined,args.segdup)
