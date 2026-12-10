"""Read a three-coordinate TIFXYZ mesh and verify local file digests."""
import hashlib
from pathlib import Path
import numpy as np
from PIL import Image
def sha256(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load_mesh(path):
    p=Path(path);a=[]
    for axis in 'xyz':
        with Image.open(p/f'{axis}.tif') as im:a.append(np.array(im,dtype=np.float32))
    if any(x.shape!=a[0].shape for x in a):raise ValueError('Coordinate image shape mismatch')
    pts=np.stack(a,axis=-1)
    if not np.isfinite(pts).all():raise ValueError('Non-finite coordinates')
    any_bad=(pts==-1).any(-1);all_bad=(pts==-1).all(-1)
    if not np.array_equal(any_bad,all_bad):raise ValueError('Mixed invalid coordinate triplet')
    return pts,~all_bad
