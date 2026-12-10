#!/usr/bin/env python3
"""Paired, mask-aware occupancy audit using real CT samples.

Source metric: Robert Langdon's MIT readability gate
https://github.com/robertlangdonn/vesuvius-readability-gate
Uses the same occupancy idea. Adapted physical smoothing scale and fixed UV
denominator. Zero-fill is shown separately as an illustration, not proof of
improved physical readability. Rejected CT samples are missing, NOT air.
"""
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

VOX_UM=7.91
SIGMA_UM=3.6 # 1.5 x 2.4um in original gate
def desc(a):
    return dict(median=float(np.median(a)),p90=float(np.percentile(a,90)),
                clean_fraction=float(np.mean(a<=.5)),bad_fraction=float(np.mean(a>=.6)))
def stats(ct,rej,off,r,sigma):
    s=np.abs(off)<=r; a=ct[...,s]; rej=rej[...,s]; k=~rej
    # Fail closed: stack must be complete from earlier renderer; every
    # depth slice nonzero and every UV ray contains a positive input.
    assert a.ndim==3 and a.shape[-1]==2*r+1
    assert np.all(a.max(axis=(0,1))>0) and np.all(a.max(axis=-1)>0)
    assert not rej[...,r].any()
    aa=a.astype(np.float32); norm=gaussian_filter1d(aa,sigma,axis=-1)
    norm=norm/(norm.max(-1,keepdims=True)+1e-6)
    z=gaussian_filter1d(np.where(k,aa,0),sigma,axis=-1)
    z=z/(z.max(-1,keepdims=True)+1e-6)
    bright=norm>.5
    base_occ=bright.mean(-1)
    # Rejected brightness is explicitly censored; same original intensity
    # threshold and denominator for input and retained support, no fabricated
    # CT intensities. Conditional metric describes retained samples only.
    retained_fixed=(bright&k).mean(-1)
    conditional=(bright&k).sum(-1)/k.sum(-1)
    zero_occ=(z>.5).mean(-1)
    # Peak results use same baseline smoothed profile, no artificial edges
    # created from zero-filling. Track detected baseline peaks whose sampling
    # voxel was retained/rejected by geometric mask.
    pc=np.zeros(a.shape[:2],int);ret=pc.copy();strongest=pc.astype(bool)
    for i,j in np.ndindex(pc.shape):
        p,_=find_peaks(norm[i,j],prominence=.15)
        pc[i,j]=len(p);ret[i,j]=int(k[i,j,p].sum())
        strongest[i,j]=bool(rej[i,j,np.argmax(norm[i,j])])
    out=dict(depth_samples=a.shape[-1],sample_step_um=VOX_UM,window_support_um=a.shape[-1]*VOX_UM,
             sigma_samples=sigma,sigma_um=sigma*VOX_UM,uv_rays=int(pc.size),nonzero_complete_depths=int((a.max((0,1))>0).sum()),
             reject_fraction=float(rej.mean()),rays_any_rejection_fraction=float(rej.any(-1).mean()),
             zero_offset_rejected=int(rej[...,r].sum()),baseline_occupancy=desc(base_occ),
             retained_bright_fixed_window=desc(retained_fixed),conditional_occupancy_on_retained=desc(conditional),
             zero_filled_gate_illustrative=desc(zero_occ),
             baseline_detected_peaks=int(pc.sum()),baseline_peaks_rejected=int((pc-ret).sum()),
             baseline_multipeak_fraction=float(np.mean(pc>=2)),retained_original_multipeak_fraction=float(np.mean(ret>=2)),
             original_max_rejected_ray_fraction=float(strongest.mean()),
             intensity_max_drop_mean=float(np.mean(aa.max(-1)-np.where(k,aa,0).max(-1))))
    return out,(base_occ,retained_fixed,conditional,rej.mean(-1),pc,ret)

def main():
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=Path('review/results'));p.add_argument('--control',action='store_true');p.add_argument('--dense',action='store_true');args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    paths=[('collision_A',Path('deliverables/patch_0.npz')),('collision_B',Path('deliverables/patch_1.npz'))]
    if args.control:paths.append(('geometry_clean_control',Path('review_control/patch_0.npz')))
    if args.dense:paths=[('collision_A',Path('review_dense/patch_0.npz')),('collision_B',Path('review_dense/patch_1.npz')),('geometry_clean_control',Path('review_dense/patch_2.npz'))]
    result={}; arrays={}
    for name,path in paths:
        with np.load(path) as d:
            a=d['ct'];rej=d['rejected'];off=d['offsets']
        result[name]={}
        for radius in ([9,18] if off.max()>=18 else [9]):
            for label,sigma in [('physical_sigma',SIGMA_UM/VOX_UM),('gate_native_sigma',1.5)]:
                r,m=stats(a,rej,off,radius,sigma);result[name][f'r{radius}_{label}']=r
                if label=='physical_sigma' and radius==9:arrays[name]=m
    (args.out/'review_metrics.json').write_text(json.dumps(result,indent=2)+'\n')
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(len(paths),4,figsize=(10.5,2.65*len(paths)),layout='constrained',squeeze=False)
    for i,(name,m) in enumerate(arrays.items()):
        for j,(a,t,cmap) in enumerate(zip(m[:4],['Original occupancy','Retained bright support','Conditional on retained','Excluded sample fraction'],['cividis']*3+['magma'])):
            im=ax[i,j].imshow(a,vmin=0,vmax=1,cmap=cmap);ax[i,j].set_title(f'{name}\n{t}',fontsize=9);ax[i,j].axis('off')
    fig.colorbar(im,ax=ax.ravel().tolist(),shrink=.75)
    fig.suptitle('PHerc1667 w013 | same 19-sample ~150 µm window | exclusion ≠ CT air',fontsize=12)
    fig.savefig(args.out/'occupancy_review.png',dpi=160);plt.close(fig)
    for name,r in result.items():
        for key,s in r.items():
            if 'physical_sigma' in key: print(name,key,'reject',s['reject_fraction'],'base occ',s['baseline_occupancy'],'conditional',s['conditional_occupancy_on_retained'],'peaks',s['baseline_detected_peaks'],s['baseline_peaks_rejected'],'multi',s['baseline_multipeak_fraction'],s['retained_original_multipeak_fraction'])
if __name__=='__main__':main()
