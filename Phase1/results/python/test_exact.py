import unittest
from exact import Algebra, Limit
from cases import CASES, case
from math import prod
class ExactTests(unittest.TestCase):
    def test_expected_and_gaussian_count(self):
        for c in CASES:
            with self.subTest(case=c['id']):
                a=Algebra(c); r=a.run()
                self.assertEqual(r['mu'],c['expected'])
                for k,count in enumerate(r['subspaces']):
                    num=prod(c['p']**(c['n']-i)-1 for i in range(k))
                    den=prod(c['p']**(k-i)-1 for i in range(k))
                    self.assertEqual(count,num//den)
                self.assertEqual(sum(o['orbit_size'] for o in r['orbits']),r['subalgebras'])
    def test_budget(self):
        a=Algebra(CASES[2])
        with self.assertRaises(Limit): a.automorphisms(max_nodes=1)
        with self.assertRaises(Limit): a.subalgebras(max_spaces=1)
    def test_invalid_prime(self):
        with self.assertRaises(ValueError): Algebra(case('bad',4,2,[],None,''))
    def test_invalid_jacobi(self):
        with self.assertRaises(AssertionError):
            Algebra(case('bad',3,3,[(0,1,0,1),(0,2,2,1)],None,''))
    def test_basis_reordering(self):
        a=Algebra(case('reordered',2,3,[(1,2,0,1)],2,''))
        self.assertEqual(a.run()['aut_order'],24);self.assertEqual(a.run()['mu'],2)
if __name__=='__main__': unittest.main(verbosity=2)
