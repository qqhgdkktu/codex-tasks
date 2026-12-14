import unittest
from fractions import Fraction as F
from audit import check as c

class Ledger(unittest.TestCase):
    def test_exact_budget(self):
        for t in (c.T0,c.T1,c.T2):
            c.overflow(t)
        c.check_records(c.load())
        c.compare(); c.polynomial(); c.finite()
        self.assertEqual(c.radau(),F(181108512,89995625))
        self.assertEqual(1-4*c.Q/3,F(108329999,150000000))
        self.assertEqual(c.Q-F('.20835'),F(5,10**9))

    def test_insufficient_margin(self):
        with self.assertRaisesRegex(ValueError,'direct rate'):
            c.direct(F('.2084'), F(1354,1875), 193, F('6e-189'), F('6e-392'))
        with self.assertRaisesRegex(ValueError,'Bloch multiplier'):
            c.direct(F('.2084'), F(1357,1875), 193, F('6e-189'), F('5e-392'))

    def test_bad_control(self):
        data=c.load()
        data['A_800_7219ctrl.out']['Ic_lower']='-4.61e-188'
        with self.assertRaisesRegex(ValueError,'corrected sign'):
            c.check_records(data)

    def test_bad_prior(self):
        data=c.load()
        data['B_800_7222.out']['q']='0.51'
        with self.assertRaisesRegex(ValueError,'comb'):
            c.check_records(data)

    def test_no_control(self):
        data=c.load()
        del data['B_800_7219ctrl.out']
        with self.assertRaisesRegex(ValueError,'record set'):
            c.check_records(data)

    def test_simulation_and_radau_are_both_needed(self):
        with self.assertRaisesRegex(ValueError,'amplifier'):
            c.compare(q=F('.208350006'))
        with self.assertRaisesRegex(ValueError,'Radau'):
            c.radau(step=F('2e-8'))
        with self.assertRaisesRegex(ValueError,'Chebyshev'):
            c.polynomial(n=145)
        with self.assertRaisesRegex(ValueError,'leak'):
            c.overflow(c.T0,D=1618)

    def test_quarter_is_not_hashing(self):
        self.assertEqual(1-4*F(1,4)/3, F(2,3))
        self.assertEqual(F('0.064966')*3,F('0.194898'))
        self.assertEqual(1-4*F(259,1250)/3,F(1357,1875))
        self.assertEqual(1-4*F(521,2500)/3,F(1354,1875))

    def test_spin_mixture(self):
        # Trace weights and symmetric highest-weight output, exact for small M.
        from math import comb
        for t in (c.T0,c.T2,F(2,3)):
            lam=(1+t)/2
            r=(1-t)/(1+t)
            for m in range(1,14):
                total=0
                for k in range(m//2+1):
                    s=m-2*k
                    w=comb(m,k)*(1-lam)**k*lam**(m-k)*F(s+1,m-k+1)
                    for a in range(s+1):
                        val=sum(comb(s,l)*r**l*(1-r)**(s-l)*F(comb(l,a),comb(s,a))
                                for l in range(a,s+1))
                        self.assertEqual(val,r**a)
                        total+=w*val
                self.assertEqual(total,1)

if __name__=='__main__':
    unittest.main()
