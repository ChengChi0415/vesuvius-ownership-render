#!/usr/bin/env python3
"""Conservative nonlocal TIFXYZ surface ownership for bounded CT render crops.

Real-mesh geometry is used throughout; CT values are not generated. All
candidate triangles are drawn from the full mesh within a certified spatial
bound. A nearest-centroid KD tree accelerates exact point-to-triangle distance
calculations, with a bound ensuring no omitted triangle can win.
"""
import argparse,concurrent.futures,hashlib,json,urllib.request
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from PIL import Image
from mesh_io import load_mesh,sha256
BASE='https://data.aws.ash2txt.org/samples/PHerc1667/volumes/20231117161658-7.910um-53keV-masked.zarr'
RADIUS=54
LOCAL_UV=3
MARGIN=1.0
# Issue #1150 reports UV=(187,205),(421,205); array coordinates are row,col.
CENTERS=[(205,187),(205,421)]
HALFWIDTH=4
SUBDIV=4

def norm2(x): return np.einsum('...i,...i->...',x,x)

def triangle_d2(q,t):
    """Exact squared point-to-triangle distance, broadcast over point/face."""
    a,b,c=t[...,0,:],t[...,1,:],t[...,2,:]
    ab=b-a; ac=c-a; ap=q-a
    aa=norm2(ab); bb=norm2(ac); abac=np.einsum('...i,...i->...',ab,ac)
    u0=np.einsum('...i,...i->...',ap,ab); v0=np.einsum('...i,...i->...',ap,ac)
    det=aa*bb-abac**2
    den=np.where(det>1e-16,det,1)
    u=(bb*u0-abac*v0)/den;v=(aa*v0-abac*u0)/den
    inside=(det>1e-16)&(u>=0)&(v>=0)&(u+v<=1)
    proj=a+u[...,None]*ab+v[...,None]*ac
    ds=norm2(q-proj)
    def seg(p,a,b):
        v=b-a
        d=norm2(v); f=np.clip(np.einsum('...i,...i->...',p-a,v)/np.where(d>1e-16,d,1),0,1)
        return norm2(p-(a+f[...,None]*v))
    border=np.minimum(np.minimum(seg(q,a,b),seg(q,b,c)),seg(q,c,a))
    return np.maximum(0,np.where(inside,ds,border))

def mesh_triangles(pts,valid,lo,hi):
    p00,p01,p10,p11=pts[:-1,:-1],pts[:-1,1:],pts[1:,:-1],pts[1:,1:]
    v=valid[:-1,:-1]&valid[:-1,1:]&valid[1:,:-1]&valid[1:,1:]
    mn=np.minimum(np.minimum(p00,p01),np.minimum(p10,p11))
    mx=np.maximum(np.maximum(p00,p01),np.maximum(p10,p11))
    v&=(mx>=lo).all(-1)&(mn<=hi).all(-1)
    r,c=np.where(v)
    a,b,d,e=p00[r,c],p01[r,c],p10[r,c],p11[r,c]
    tri=np.empty((2*len(r),3,3),np.float64)
    tri[0::2]=np.stack([a,b,e],axis=1);tri[1::2]=np.stack([a,e,d],axis=1)
    uv=np.repeat(np.stack([r,c],axis=1),2,axis=0)
    index=np.full((pts.shape[0]-1,pts.shape[1]-1,2),-1,np.int32)
    index[r,c,0]=np.arange(len(r))*2;index[r,c,1]=np.arange(len(r))*2+1
    return tri,uv,index

def exact_nearest(q, tri, batch=1800):
    """Query nearest face; KD centroid distance minus max circumradius bounds unseen faces."""
    centers=tri.mean(axis=1)
    max_radius=np.sqrt(norm2(tri-centers[:,None,:])).max()
    tree=cKDTree(centers)
    best=np.empty(len(q),np.float64); winner=np.empty(len(q),np.int32)
    maxk=0
    for start in range(0,len(q),batch):
        end=min(len(q),start+batch)
        pending=np.arange(start,end); k=min(24,len(tri))
        while len(pending):
            kq=min(k+1,len(tri))
            dd,ii=tree.query(q[pending],k=kq,workers=2)
            if kq==1: dd=dd[:,None];ii=ii[:,None]
            ids=ii[:,:k]
            d2=triangle_d2(q[pending,None,:],tri[ids])
            ix=d2.argmin(axis=1)
            d=np.sqrt(d2[np.arange(len(pending)),ix])
            win=ids[np.arange(len(pending)),ix]
            if k==len(tri): done=np.ones(len(pending),bool)
            else: done=d <= np.maximum(0,dd[:,k]-max_radius)-1e-8
            best[pending[done]]=d[done];winner[pending[done]]=win[done]
            pending=pending[~done]
            maxk=max(maxk,k)
            k=min(len(tri),k*2)
    return best,winner,float(max_radius),maxk

def sample_geometry(pts,valid,center):
    r,c=center
    sr,sc=r-HALFWIDTH,c-HALFWIDTH
    h=w=2*HALFWIDTH
    y,x=np.meshgrid(np.arange(h*SUBDIV)/SUBDIV,np.arange(w*SUBDIV)/SUBDIV,indexing='ij')
    i=np.floor(y).astype(int)+sr; j=np.floor(x).astype(int)+sc
    dy=(y-np.floor(y))[...,None];dx=(x-np.floor(x))[...,None]
    assert (valid[i,j]&valid[i,j+1]&valid[i+1,j]&valid[i+1,j+1]).all()
    a,b,d,e=pts[i,j].astype(float),pts[i,j+1].astype(float),pts[i+1,j].astype(float),pts[i+1,j+1].astype(float)
    p=(1-dy)*(1-dx)*a+(1-dy)*dx*b+dy*(1-dx)*d+dy*dx*e
    dr=(1-dx)*(d-a)+dx*(e-b); dc=(1-dy)*(b-a)+dy*(e-d)
    n=np.cross(dr,dc)
    ln=np.linalg.norm(n,axis=-1)
    assert (ln>1e-8).all()
    n/=ln[...,None]
    offsets=np.arange(-RADIUS,RADIUS+1,dtype=float)
    xyz=p[...,None,:]+n[...,None,:]*offsets[:,None]
    own_uv=np.broadcast_to(np.stack([i,j],axis=-1)[...,None,:],xyz.shape[:-1]+(2,))
    return xyz,own_uv,offsets

def ownership(pts,valid,queries,own_uv):
    shape=queries.shape[:-1]
    q=np.rint(queries.reshape(-1,3))  # actual nearest-neighbor CT voxel centers
    uv=own_uv.reshape(-1,2)
    # Any candidate outside this spatial box is > bound from every query.
    # Verify actual nearest distances are below the bound on every query.
    bound=RADIUS+40
    tri,tri_uv,index=mesh_triangles(pts,valid,q.min(0)-bound,q.max(0)+bound)
    print('candidate faces',len(tri),'queries',len(q),flush=True)
    uq,inv=np.unique(q,axis=0,return_inverse=True)
    dd,ww,radius,k=exact_nearest(uq,tri)
    d,win=dd[inv],ww[inv]
    assert d.max() < bound, 'Candidate spatial bound insufficient'
    nonlocal_nearest=(np.max(np.abs(tri_uv[win]-uv),axis=1)>LOCAL_UV)
    margin=np.zeros(len(q),np.float64)
    todo=np.flatnonzero(nonlocal_nearest)
    offsets=np.arange(-LOCAL_UV,LOCAL_UV+1)
    delta=np.array([(dr,dc) for dr in offsets for dc in offsets])
    for start in range(0,len(todo),1800):
        ids=todo[start:start+1800]
        local=uv[ids,None,:]+delta[None,:,:]
        r,c=local[...,0],local[...,1]
        inside=(r>=0)&(r<index.shape[0])&(c>=0)&(c<index.shape[1])
        r=np.clip(r,0,index.shape[0]-1);c=np.clip(c,0,index.shape[1]-1)
        ti=index[r,c]
        ti=np.where(inside[...,None],ti,-1).reshape(len(ids),-1)
        ok=ti>=0
        d2=triangle_d2(q[ids,None,:],tri[ti.clip(0,len(tri)-1)])
        local=np.sqrt(np.where(ok,d2,np.inf).min(1))
        assert np.isfinite(local).all()
        margin[ids]=local-d[ids]
    rejected=nonlocal_nearest&(margin>MARGIN)
    return rejected.reshape(shape),d.reshape(shape),margin.reshape(shape),dict(candidate_triangles=len(tri),queries=len(q),unique_voxel_centres=len(uq),max_triangle_radius=radius,max_exact_candidate_count=k,max_nearest_distance=float(d.max()))

def read_url(url,p):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():
        with urllib.request.urlopen(url,timeout=60) as r: data=r.read()
        p.write_bytes(data)
    return p.read_bytes()

def sample_ct(queries,cache):
    cache=Path(cache)
    md=json.loads(read_url(BASE+'/0/.zarray',cache/'zarray.json'))
    assert md['dtype']=='|u1' and md['compressor'] is None and md['chunks']==[128]*3
    q=np.rint(queries[...,::-1]).astype(np.int64)
    assert (q>=0).all() and (q<np.asarray(md['shape'])).all()
    keys=q//128;uniq=np.unique(keys.reshape(-1,3),axis=0)
    if len(uniq)>100:raise ValueError('CT crop expanded unexpectedly')
    def get(k):
        path=md['dimension_separator'].join(str(j) for j in k)
        data=read_url(BASE+'/0/'+path,cache/'chunk'/path)
        assert len(data)==128**3
        return tuple(k),np.frombuffer(data,np.uint8).reshape(128,128,128),hashlib.sha256(data).hexdigest()
    v=np.zeros(q.shape[:-1],np.uint8);hashes={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for k,a,h in pool.map(get,uniq):
            m=(keys==k).all(-1);p=q[m]%128
            v[m]=a[p[:,0],p[:,1],p[:,2]]
            hashes['/'.join(map(str,k))]=h
    print('CT chunks',len(uniq),flush=True)
    return v, hashes

def stats(v,rej,offsets):
    keep=~rej
    out={}
    for R in sorted(set([r for r in [6,12,18,24,36,54] if r<=offsets[-1]]+[int(offsets[-1])])):
        m=np.abs(offsets)<=R
        a=v[...,m];b=keep[...,m]
        n=b.sum(-1)
        base=a.max(-1);corrected=np.where(b,a,0).max(-1)
        mean0=a.mean(-1);mean1=np.divide((a*b).sum(-1),n,out=np.zeros_like(mean0),where=n>0)
        out[str(R)]={'sample_positions':int(a.size),'rejected_samples':int((~b).sum()),
            'rays_with_rejections':int((~b).any(-1).sum()),'max_reducer_changed_rays':int((base!=corrected).sum()),
            'mean_max_reducer_drop':float(np.mean(base.astype(float)-corrected)),
            'mean_reducer_change':float(np.mean(mean1-mean0)),
            'zero_offset_rejected':int((~b[...,R]).sum())}
    return out

def run(mesh,cache,out):
    mesh,cache,out=map(Path,(mesh,cache,out));out.mkdir(parents=True,exist_ok=True)
    pts,valid=load_mesh(mesh)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(len(CENTERS),4,figsize=(11,2.9*len(CENTERS)),squeeze=False)
    fig2,prof=plt.subplots(len(CENTERS),1,figsize=(9,2.9*len(CENTERS)),squeeze=False)
    prof=prof[:,0]
    report={'source_mesh':str(mesh.name),'input_sha256':{f:sha256(mesh/f) for f in ['x.tif','y.tif','z.tif','meta.json']},
            'CT_source':BASE,'radius':RADIUS,'local_uv_cell_threshold':LOCAL_UV,'distance_margin_voxels':MARGIN,
            'render_subdivision':SUBDIV,'distance_query':'integer CT voxel centres used for nearest-neighbor sampling','patches':[]}
    for row,center in enumerate(CENTERS):
        q,u,off=sample_geometry(pts,valid,center)
        rej,nearest,margin,details=ownership(pts,valid,q,u)
        assert not rej[...,RADIUS].any(), 'A centre surface sample was rejected'
        v,hashes=sample_ct(q,cache)
        keep=~rej
        orig=v.max(-1);fixed=np.where(keep,v,0).max(-1)
        cov=rej.mean(-1)
        for ax,a,title,cmap in zip(axs[row],[orig,fixed,cov,orig.astype(float)-fixed],
                ['Baseline max','Ownership max','Rejected depth fraction','Max intensity removed'],['gray','gray','viridis','magma']):
            kw={'vmin':0,'vmax':255} if cmap in ('gray','magma') else {'vmin':0,'vmax':1}
            im=ax.imshow(a,cmap=cmap,interpolation='nearest',**kw);ax.set_title(f'UV {center[::-1]}\n{title}',fontsize=9);ax.axis('off')
            if cmap!='gray':fig.colorbar(im,ax=ax,fraction=.046,pad=.025)
        axs[row,0].set_ylabel(f'UV {center[::-1]}')
        score=(orig.astype(float)-fixed)
        j,i=np.unravel_index(score.argmax(),score.shape)
        vv=v[j,i]; rr=rej[j,i]
        prof[row].plot(off,vv,label='Original CT normal band',color='#36639f')
        prof[row].plot(off,np.where(rr,np.nan,vv),label='Owned samples',color='#dd8024',lw=2)
        prof[row].scatter(off[rr],vv[rr],s=8,color='#cf3b3b',label='Rejected as nearer a nonlocal face')
        prof[row].axvline(0,ls=':',color='black');prof[row].set_title(f'UV {center[::-1]} • strongest max-reducer change among crop rays')
        prof[row].set_ylabel('CT intensity');prof[row].set_xlabel('Normal offset (vol. voxels)');prof[row].legend(fontsize=8)
        rep={'center_rc':list(center),'shape':list(v.shape),'geometry':details,'chunk_sha256':hashes,
             'results_by_halfwidth':stats(v,rej,off),
             'max_intensity_drop':float(score.max()),'profile_pixel_rc':[int(j),int(i)],
             'rejected_margin_stats':{'min':float(margin[rej].min()) if rej.any() else None,'median':float(np.median(margin[rej])) if rej.any() else None}}
        report['patches'].append(rep)
        np.savez_compressed(out/f'patch_{row}.npz',ct=v,rejected=rej,offsets=off,nearest_distance=nearest,ownership_margin=margin,owned_max=fixed,baseline_max=orig,owned_mean=np.sum(np.where(keep,v,0),axis=-1)/keep.sum(-1))
        print('patch',row,json.dumps(rep['results_by_halfwidth'],indent=2),flush=True)
    report['limitations']='Real CT intensity reducer comparison, not a native VC3D output, ink-model validation, or proof of improved text readability. Crops deliberately selected at previously reported collision; not population prevalence.'
    fig.suptitle(f'PHerc1667 w013 • bounded nearest-face ownership experiment\nActual CT at 7.91 µm; symmetric ±{RADIUS}-voxel normal band',fontsize=12);fig.tight_layout();fig.savefig(out/'ownership_render.png',dpi=170,bbox_inches='tight')
    fig2.tight_layout();fig2.savefig(out/'normal_profiles.png',dpi=150,bbox_inches='tight')
    (out/'ownership_report.json').write_text(json.dumps(report,indent=2)+'\n')
    return report
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['mesh','cache','out']:a.add_argument('--'+k,type=Path,required=True)
    a.add_argument('--ct-url',default=BASE)
    a.add_argument('--center-rc',action='append',nargs=2,type=int,help='Row and column in mesh grid; repeat for multiple crops')
    a.add_argument('--radius',type=int,default=RADIUS)
    a.add_argument('--halfwidth',type=int,default=HALFWIDTH)
    a.add_argument('--subdiv',type=int,default=SUBDIV)
    p=a.parse_args()
    BASE=p.ct_url.rstrip('/')
    if p.center_rc: CENTERS=[tuple(rc) for rc in p.center_rc]
    RADIUS=p.radius;HALFWIDTH=p.halfwidth;SUBDIV=p.subdiv
    if RADIUS<1 or HALFWIDTH<1 or SUBDIV<1:raise ValueError('positive crop parameters required')
    run(p.mesh,p.cache,p.out)
