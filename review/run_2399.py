#!/usr/bin/env python3
"""Re-fetch same-grid transformed w013 mesh and run exact native 62-depth A/B.

The renderer generates 63 symmetric offsets; the evaluator uses -31..30,
exactly 62 samples. Margin is fixed in physical units (7.91 um).
"""
import hashlib,json,sys,urllib.request
from pathlib import Path
import concurrent.futures
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'deliverables'))
import ownership_render as r
ROOT='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1667/'
MESH=ROOT+'segments/20240304141531-w013_20240304141531_flatboi/mesh/20240304141531-on-20251217075048-2.399um-t2.tifxyz/'
CT=ROOT+'volumes/20251217075048-2.399um-0.2m-78keV-masked.zarr'
def main():
    folder=Path('data/mesh2399');folder.mkdir(parents=True,exist_ok=True)
    expected=json.loads(Path('review_2399/ownership_report.json').read_text())['input_sha256'] if Path('review_2399/ownership_report.json').exists() else {}
    def get(name):
        b=r.read_url(MESH+name,folder/name);h=hashlib.sha256(b).hexdigest()
        if name in expected:assert h==expected[name],name
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:list(e.map(get,['x.tif','y.tif','z.tif','meta.json']))
    r.BASE=CT;r.RADIUS=31;r.MARGIN=7.91/2.399;r.SUBDIV=4;r.CENTERS=[(205,187),(205,421),(272,115)]
    r.run(folder,Path('data/ct2399'),Path('review_2399'))
if __name__=='__main__':main()
