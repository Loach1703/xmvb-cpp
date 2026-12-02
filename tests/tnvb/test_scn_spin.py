"""Small independent fixed-frame two-electron and singlet-center checks."""
from pathlib import Path
import sys
import unittest
import tempfile
from unittest.mock import patch
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/tnvb/worker"))
from scn_spin import SpinActions, available, center_map, prefer_for_fixed_energy


class SpinCacheTest(unittest.TestCase):
    @unittest.skipUnless(available(2), "PySCF not configured")
    def test_stationary_gradient_handoff(self):
        from scn_gradient import evaluate_point
        R = np.array([[1., .12], [0., .95]])
        request = (1, 2, 2, 2, 2, np.array([[1], [2]]),
                   R.T @ R, np.array([[-.5,.1],[.1,-.7]]), np.arange(6)*.05)
        with tempfile.TemporaryDirectory() as root, patch.dict(
                "os.environ", XMVB_BLOCK2_WARM_CACHE=root):
            deck, retained = Path(root)/"request", Path(root)/"forward"
            deck.write_bytes(b"orbital point A")
            direct = evaluate_point(request,R,deck,"gradient",None)
            trial = evaluate_point(request,R,deck,"--retain",retained)
            accepted = evaluate_point(request,R,deck,"--resume",retained)
            self.assertIsNone(trial[-1])
            self.assertEqual(trial[:4],accepted[:4])
            self.assertAlmostEqual(direct[0],accepted[0],places=13)
            for a,b in zip(direct[-1],accepted[-1]):
                np.testing.assert_allclose(a,b,atol=1e-13,rtol=0.)
            deck.write_bytes(b"orbital point B")
            with self.assertRaisesRegex(ValueError,"checkpoint key mismatch"):
                evaluate_point(request,R,deck,"--resume",retained)

    def test_domain(self):
        for K in (-2, 0, 3):
            self.assertFalse(available(K))
        with patch("scn_spin.find_spec", return_value=object()):
            self.assertTrue(prefer_for_fixed_energy(10))
            for K in (12, 14, 20):
                self.assertTrue(available(K))
                self.assertFalse(prefer_for_fixed_energy(K))
        with patch("scn_spin.find_spec", return_value=None):
            self.assertFalse(available(14))

    def test_center_order_and_sign(self):
        # The four-site family has two singlet-pair paths: ()() and (()).
        C = [{(0,1):np.ones((1,1))}, {(1,0):np.array([[2.]]),(1,1):np.array([[3.]])},
             {(0,1):np.ones((1,1)),(2,0):np.ones((1,1))},{(1,0):np.ones((1,1))}]
        spins = np.array([[0,1,0,1],[0,0,1,1],[1,0,1,0],[1,1,0,0],[0,1,1,0],[1,0,0,1]])
        a,b,c,d = spins.T
        expected = np.stack([(b-a)*(d-c),(d-a)*(c-b)],axis=1)*.5
        np.testing.assert_allclose(center_map(C,1,spins),expected,atol=1e-14)
        for k,site in enumerate(C):
            t=np.concatenate([site[key].ravel() for key in sorted(site)])
            np.testing.assert_allclose(center_map(C,k,spins)@t,expected@[2.,3.],atol=1e-14)

    @unittest.skipUnless(available(2), "PySCF not configured")
    def test_two_electron_frame(self):
        R = np.array([[1.,.32],[0.,.87]])
        h = np.array([[.21,-.13],[-.13,.64]])
        a = np.array([[.4,.2],[.2,-.3]])
        g = np.einsum("ip,jq->ipjq",a,a)
        op = SpinActions(R,h,g)
        B = np.stack([np.outer(R[:,0],R[:,1]).ravel(),-np.outer(R[:,1],R[:,0]).ravel()],axis=1)
        H = np.kron(h,np.eye(2))+np.kron(np.eye(2),h)+g.transpose(0,2,1,3).reshape(4,4)
        np.testing.assert_allclose(op.H,B.T@H@B,atol=1e-14)
        np.testing.assert_allclose(op.S,B.T@B,atol=1e-14)
        # Deliberately unnormalized fixed tensor, as in an orbital displacement.
        C = [{(0,1):np.array([[2.]])}, {(1,0):np.ones((1,1))}]
        raw = B @ (np.array([2.,-2.]) / np.sqrt(2.))
        n2,d1,d2,d3 = op.state_observables(C)
        self.assertAlmostEqual(n2, raw @ raw, places=13)
        self.assertAlmostEqual(float(np.trace(d1)), 2., places=13)
        np.testing.assert_allclose(d3, 0., atol=0)
        self.assertAlmostEqual(np.einsum("ij,ij",h,d1)+.5*np.einsum("ijkl,iklj",g,d2),
                               raw @ H @ raw / n2, places=13)

    @unittest.skipUnless(available(4), "PySCF not configured")
    def test_four_electron_full_observables(self):
        # Two adjacent singlets on distinct orthonormal sites: exactly one
        # electron per site. Test uncontracted 3-body occupation entries too.
        op = SpinActions(np.eye(4), np.eye(4), np.zeros((4,)*4))
        C = [{(0,1):np.ones((1,1))},{(1,0):np.ones((1,1))}]*2
        n2,d1,d2,d3 = op.state_observables(C)
        self.assertAlmostEqual(n2, 1., places=13)
        np.testing.assert_allclose(d1, np.eye(4), atol=1e-13)
        np.testing.assert_allclose(np.einsum('ijja->ia',d2),3*d1,atol=1e-13)
        np.testing.assert_allclose(np.einsum('ijkkba->ijba',d3),2*d2,atol=1e-13)
        self.assertAlmostEqual(d3[0,1,2,2,1,0],1.,places=13)
        self.assertAlmostEqual(d3[0,0,1,1,0,0],0.,places=13)

if __name__ == "__main__":
    unittest.main()
