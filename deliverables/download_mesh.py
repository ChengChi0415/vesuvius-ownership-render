import json,urllib.request,concurrent.futures
from pathlib import Path
from mesh_io import sha256
URL='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1667/segments/20240304141531-w013_20240304141531_flatboi/mesh/20240304141531-on-20231117161658-7.91um.tifxyz'
report=json.loads((Path(__file__).parent/'ownership_report.json').read_text())
def get(t):
    f,h=t;p=Path('data/mesh')/f;p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():
        q=p.with_suffix(p.suffix+'.part')
        with urllib.request.urlopen(URL+'/'+f,timeout=60) as r:q.write_bytes(r.read())
        if sha256(q)!=h:raise ValueError(str(q)+' hash mismatch')
        q.replace(p)
    if sha256(p)!=h:raise ValueError(str(p)+' hash mismatch')
    print('Verified',p)
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:list(e.map(get,report['input_sha256'].items()))
