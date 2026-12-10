#!/usr/bin/env python3
"""Independent A/B on exactly 62 native layers at 2.399 µm when available.

Formula from Robert Langdon's MIT readability_gate.py, commit
6d345ff88e76737a8e648d31da6581e7a7e517df. Rejected samples are explicitly
censored, not treated as physically dark CT. The illustrative original gate
on zero-filled intensities is included to show the potential bias.
"""
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from readability_ab import desc
def calc(path):
    with np.load(path) as d:
        o=d['offsets'];s=(o>=-31)&(o<=30);a=d['ct'][...,s];reject=d['rejected'][...,s]
    assert a.shape[-1]==62
    assert np.all(a.max((0,1))>0) and np.all(a.max(-1)>0)
    assert not reject[...,31].any()
    keep=~reject
    pn=gaussian_filter1d(a.astype(np.float32),1.5,axis=-1);pn/=pn.max(-1,keepdims=True)+1e-6
    b=pn>.5
    zm=gaussian_filter1d(np.where(keep,a,0).astype(np.float32),1.5,axis=-1);zm/=zm.max(-1,keepdims=True)+1e-6
    pc=[];rc=[]
    for y,x in np.ndindex(a.shape[:2]):
        peaks,_=find_peaks(pn[y,x],prominence=.15);pc.append(len(peaks));rc.append(int(keep[y,x,peaks].sum()))
    pc=np.asarray(pc);rc=np.asarray(rc)
    return dict(shape=list(a.shape),depth_um=62*2.399,all_62_layers_nonzero=True,zero_offset_rejected=int(reject[...,31].sum()),
                reject_fraction=float(reject.mean()),baseline_occupancy=desc(b.mean(-1)),
                retained_fixed_denominator=desc((b&keep).mean(-1)),
                retained_conditional_occupancy=desc((b&keep).sum(-1)/keep.sum(-1)),
                zero_filled_original_gate_illustrative=desc((zm>.5).mean(-1)),
                baseline_multi_peak=float(np.mean(pc>=2)),retained_original_multi_peak=float(np.mean(rc>=2)),
                n_peaks=int(pc.sum()),removed_baseline_peaks=int((pc-rc).sum()))
if __name__=='__main__':
    root=Path('review_2399');r={}
    for i,n in enumerate(['collision_A','collision_B','geometry_control']):
        p=root/f'patch_{i}.npz'
        if p.exists():r[n]=calc(p)
    out=Path('review/results/2399_metrics.json');out.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
