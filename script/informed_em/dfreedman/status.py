import argparse
from collections import Counter
from pathlib import Path
import support as s

def main():
    s.verify_self();p=argparse.ArgumentParser(description='Show informed EM progress, actual accounts and memory requests.')
    p.add_argument('--branch',type=Path,default=s.DEFAULT_BRANCH);branch=p.parse_args().branch.resolve()
    mb=s.load_runtime(branch);mb.status(branch)
    rows=s.queue(mb);cfg=mb.read(branch/'config.json');names=mb.names(cfg)
    adapter=branch/'resource_controls'/s.TAG
    if s.controller_is_adapted(mb,branch,adapter,rows):
        print('Future submissions: pi-dfreedman; first attempts 24 GiB, retries 48 GiB, controllers 16 GiB.')
    else:
        print('No queued/running controller confirmed for this pi-dfreedman adapter; inspect status before resuming.')
    counts=Counter((r['name'],r['account'],r['state'],r['memory']) for r in rows if r['name'] in names)
    print('Count | job name | account | state | requested memory')
    for key,count in sorted(counts.items()):print(str(count)+' | '+' | '.join(key))
    print('Existing jobs may still show pi-mstephens; only new submissions change account.')

if __name__=='__main__':main()
