"""Exact arithmetic in the cyclotomic field Q(zeta_N), embedded in C by zeta -> exp(2 pi i / N).

Elements are python-flint fmpq_poly reduced modulo the cyclotomic polynomial Phi_N, so every element
has a unique representative and can be hashed by its coefficient tuple.  Ball arithmetic (arb/acb)
is used only to read off signs and orderings of real elements (certified: an exact zero test first,
then the sign of a ball that excludes 0), never to decide an equality.
"""
from functools import cmp_to_key
from flint import fmpq_poly, fmpz_poly, fmpq, acb, arb, ctx

ctx.prec = 256


class CycloField:
    def __init__(self, N):
        self.N = N
        self.phi = fmpq_poly(fmpz_poly.cyclotomic(N).coeffs())
        self.deg = self.phi.degree()
        self._z = acb.exp_pi_i(acb(2) / N)  # numerical zeta
        # conj table: zeta^k -> zeta^{-k}
        self._conj_basis = [self.zeta(-k) for k in range(self.deg)]

    # construction -------------------------------------------------------
    def el(self, p):
        return p % self.phi

    def const(self, q):
        return fmpq_poly([q])

    def zeta(self, k):
        k %= self.N
        return fmpq_poly([0] * k + [1]) % self.phi

    # field operations ---------------------------------------------------
    def mul(self, a, b):
        return (a * b) % self.phi

    def conj(self, a):
        res = fmpq_poly([])
        for k, c in enumerate(a.coeffs()):
            if c != 0:
                res += c * self._conj_basis[k]
        return res % self.phi

    def inv(self, a):
        if a.is_zero():
            raise ZeroDivisionError
        g, s, t = a.xgcd(self.phi)
        # s*a + t*phi = g, g a nonzero constant since phi irreducible
        assert g.degree() == 0
        return (s / g[0]) % self.phi

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def norm2(self, a):
        """|a|^2 = a * conj(a), an element of the real subfield."""
        return self.mul(a, self.conj(a))

    def is_real(self, a):
        return self.conj(a) == a

    # keys and numerics --------------------------------------------------
    def key(self, a):
        return tuple(str(c) for c in a.coeffs())

    def num(self, a):
        z = self._z
        r = acb(0)
        p = acb(1)
        for c in a.coeffs():
            r += acb(arb(c)) * p if c != 0 else 0
            p *= z
        return r

    def real_num(self, a):
        v = self.num(a)
        assert v.imag.contains(0)
        return v.real

    def sign_real(self, a):
        """Certified sign of a real element (0 decided exactly)."""
        if a.is_zero():
            return 0
        v = self.real_num(a)
        if v > 0:
            return 1
        if v < 0:
            return -1
        raise RuntimeError("precision too low for sign")

    def cmp_real(self, a, b):
        return self.sign_real(a - b)

    def sorted_real(self, items, key=lambda t: t):
        """Sort by a real field element, every comparison certified (exact zero test, then ball sign)."""
        return sorted(items, key=cmp_to_key(lambda s, t: self.cmp_real(key(s), key(t))))
