import unittest, numpy as np
from ownership_render import triangle_d2, exact_nearest, ownership
class TestOwnership(unittest.TestCase):
    def test_triangle_regions(self):
        t=np.array([[0,0,0],[1,0,0],[0,1,0.]],float)
        p=np.array([[.2,.2,2],[2,0,0],[.5,-1,0]])
        np.testing.assert_allclose(triangle_d2(p,t),[4,1,1])
    def test_degenerate_segment(self):
        t=np.array([[0,0,0],[1,0,0],[1,0,0]],float)
        np.testing.assert_allclose(triangle_d2(np.array([.5,2,0]),t),4)
    def test_exact_neighbor_against_brute(self):
        r=np.random.default_rng(8)
        tri=r.normal(size=(150,3,3))*4
        q=r.normal(size=(20,3))*3
        d,i,_,_=exact_nearest(q,tri,batch=7)
        np.testing.assert_allclose(d**2,triangle_d2(q[:,None,:],tri).min(1),atol=1e-10)
    def test_parallel_sheets(self):
        # Two separate sheet surfaces sharing XY extent, gap in UV index.
        y,x=np.indices((10,10))
        a=np.stack([x*20+100,y*20+100,np.ones_like(x)*100],-1).astype(float)
        b=a.copy(); b[...,2]+=20
        p=np.concatenate([a,np.full((5,10,3),-1.),b],axis=0)
        v=(p[...,0]!=-1)
        q=np.array([[180,180,100],[180,180,105],[180,180,109],
                    [180,180,110],[180,180,111],[180,180,112],[180,180,120]],float)
        uv=np.tile([4,4],(len(q),1))
        mask,_,_,_=ownership(p,v,q,uv)
        np.testing.assert_array_equal(mask,[False,False,False,False,True,True,True])
        # With no competing sheet, every normal position stays local.
        mask,_,_,_=ownership(a,np.ones(a.shape[:2],bool),q,uv)
        self.assertFalse(mask.any())
if __name__=='__main__':unittest.main()
