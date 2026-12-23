"""Fetch SHA-256 pinned public data, never code. Existing files are checked."""
from hashlib import sha256
from pathlib import Path
import sys
from urllib.request import urlopen
from screen import FILES, HERE

BASE = ('https://raw.githubusercontent.com/QuantCell/body-weight-geroprotector-efficacy/'
        '97a655660de7aaf6a25e3f5e7e3802d20762fe19/data/')
BOOK = 'ITP_bodyweight_all_cohorts.xlsx'
DIGESTS = {**FILES,BOOK:'bad1d2113547c2b69296be90717145ef4fbc0edd56e0b51fc8e2046cd58a7e9e'}


def obtain(directory, get=urlopen):
    directory.mkdir(exist_ok=True,parents=True)
    for name,digest in DIGESTS.items():
        file = directory/name
        if file.exists():
            if sha256(file.read_bytes()).hexdigest()!=digest:
                raise ValueError('Unexpected file already exists: '+name)
            continue
        subdir = 'outputs/' if name=='experiment_table.csv' else 'inputs/'
        with get(BASE+subdir+name,timeout=90) as response:
            data = response.read(16_000_000)
        if sha256(data).hexdigest()!=digest:
            raise ValueError('Revision check failed for '+name)
        with file.open('xb') as stream:
            stream.write(data)
        print('Verified',name)


if __name__=='__main__':
    obtain(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'itp')
