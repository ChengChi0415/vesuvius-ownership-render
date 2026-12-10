#!/usr/bin/env python3
import argparse,json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.signal import find_peaks
from ownership_render import (load_mesh, sample_geometry, mesh_triangles, triangle_d2,
    exact_nearest, ownership, RADIUS, LOCAL_UV, HALFWIDTH, CENTERS)
def run(mesh,evidence):
    p,v=load_mesh(mesh);evidence=Path(evidence)
    rng=np.random.default_rng(20261210)
    rep={'patches':[]}
    for j,center in enumerate(CENTERS):
        q,u,off=sample_geometry(p,v,center)
        qf=np.rint(q.reshape(-1,3));uf=u.reshape(-1,2)
        b=RADIUS+40
        tri,uv,idx=mesh_triangles(p,v,qf.min(0)-b,qf.max(0)+b)
        with np.load(evidence/f'patch_{j}.npz',allow_pickle=False) as a:
            reject=a['rejected'];ct=a['ct'];d=a['nearest_distance'];mar=a['ownership_margin']
        # Independently verify sampled accelerated nearest distances via exhaustive scan.
        rows=rng.choice(len(qf),256,replace=False)
        brute=np.concatenate([np.array([triangle_d2(qf[i,None,:],tri).min()]) for i in rows])
        err=np.abs(np.sqrt(brute)-d.ravel()[rows])
        assert err.max()<1e-8
        peaks={}
        for radius in (6,12,18,24,36,54):
            sl=np.abs(off)<=radius
            data=ct[...,sl].reshape(-1,sl.sum());mask=reject[...,sl].reshape(-1,sl.sum())
            total=gone=0;ray_multi=ray_reject=0
            for y,m in zip(data,mask):
                peaks_idx,_=find_peaks(y.astype(float),prominence=12,distance=4)
                n=int(len(peaks_idx));k=int(m[peaks_idx].sum())
                total+=n;gone+=k
                ray_multi+=n>=2;ray_reject+=k>0
            peaks[str(radius)]={'baseline_local_maxima_with_prominence_12':total,'rejected_geometry_peaks':gone,'rays_with_two_or_more_baseline_peaks':ray_multi,'rays_with_rejected_peak':ray_reject}
        # Strongest reducer change: locate the rejected maximum and its exact winning UV triangle.
        fixed=np.where(~reject,ct,0).max(-1)
        i,k=np.unravel_index((ct.max(-1).astype(float)-fixed).argmax(),fixed.shape)
        z=int(np.argmax(ct[i,k]))
        qq=np.rint(q[i,k,z]);uu=u[i,k,z]
        dd,w,_,_=exact_nearest(qq[None,:],tri)
        assert reject[i,k,z]
        rep['patches'].append({'center_rc':list(center),'brute_force_comparisons':256,'max_distance_disagreement':float(err.max()),
             'prominence_peaks_by_radius':peaks,
             'strongest_rejected_peak':{'ray_rc':[int(i),int(k)],'offset':float(off[z]),
                 'intensity':int(ct[i,k,z]),'retained_max':int(fixed[i,k]),
                 'owner_cell_rc':uu.tolist(),'nearest_nonlocal_cell_rc':uv[w[0]].tolist(),
                 'local_distance_minus_nonlocal':float(mar[i,k,z]),'nearest_surface_distance':float(dd[0])}})
    # Geometry-selected control, not chosen based on CT intensities. A wide
    # UV-exclusion radius is used for selecting a better-separated location.
    rs,cs=np.where(v);rgen=np.random.default_rng(2026)
    ix=rgen.choice(len(rs),2000,replace=False);ca=[]
    for r,c in zip(rs[ix],cs[ix]):
        if HALFWIDTH<=r<p.shape[0]-HALFWIDTH and HALFWIDTH<=c<p.shape[1]-HALFWIDTH and v[r-HALFWIDTH:r+HALFWIDTH+1,c-HALFWIDTH:c+HALFWIDTH+1].all():
            ca.append((int(r),int(c)))
    ca=np.array(ca);tree=cKDTree(p[rs,cs])
    ds,ids=tree.query(p[ca[:,0],ca[:,1]],k=128,workers=2)
    uv=np.stack([rs[ids],cs[ids]],-1)
    nonlocal_d=np.where((np.abs(uv-ca[:,None,:]).max(-1)>LOCAL_UV+3),ds,np.inf).min(1)
    # Select largest finite measured separation; avoid treating censored search as infinity.
    z=np.argmax(np.where(np.isfinite(nonlocal_d),nonlocal_d,-1));center=tuple(ca[z])
    q,u,off=sample_geometry(p,v,center)
    rejected,d,margin,info=ownership(p,v,q,u)
    rep['geometry_control']={'center_rc':list(map(int,center)),
        'selection':'Largest finite nearest nonlocal vertex separation among 2000 fixed-seed candidate centers, no CT values considered; UV separation >6.',
        'nearest_nonlocal_vertex_distance_at_center':float(nonlocal_d[z]),
        'sample_positions':int(rejected.size),'rejected_by_radius':{str(r):int(rejected[...,np.abs(off)<=r].sum()) for r in [6,12,18,24,36,54]},
        'geometry':info}
    (evidence/'independent_checks.json').write_text(json.dumps(rep,indent=2)+'\n')
    print(json.dumps(rep,indent=2))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--mesh',type=Path,required=True);a.add_argument('--evidence',type=Path,required=True)
    p=a.parse_args();run(p.mesh,p.evidence)
