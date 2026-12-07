"""Regular semisimple affine completions of the zero double-line boundary.

2026-12-08 / v0.41. Python 3 + SymPy. This verifies the universal identities
in the manuscript, not exhaustion beyond M6=M7=0 and regular semisimple M0.
All ten coefficients of B remain free in the Jacobi formulas. No generic
specialization excludes resonant weights or B=0.
"""
import sympy as s
import check_product_doubleline_regular as regular

base, engine = regular.base, regular.engine
a, b, c, d = base.coords
lam, mu, nu, xi, rho, sigma, kappa, eps = s.symbols(
    'lam mu nu xi rho sigma kappa eps')


def diagonal(u, v):
    return s.diag(-u-v, 2*u-v, 2*v-u)/3


def lie(u, v, B):
    return s.expand(u*c*s.diff(B, c)+v*d*s.diff(B, d)-(u+v)*B)


def main():
    D, C, P = diagonal(lam, mu), diagonal(nu, xi), diagonal(rho, sigma)
    pi = regular.pi_matrix(a*D, C+a*P, base.B)
    equations = base.jacobi(pi)
    expected = [0, 0, a*lie(lam, mu, base.B),
                lie(nu, xi, base.B)+a*(lie(rho, sigma, base.B)
                                      +(lam*sigma-mu*rho)*c*d)]
    base.zero([u-v for u, v in zip(equations, expected)])
    assert s.Poly(lie(rho, sigma, base.B), c, d).coeff_monomial(c*d) == 0
    base.zero([q.subs({rho: kappa*lam, sigma: kappa*mu})
               for q in (lam*sigma-mu*rho,)])
    shear = s.Matrix([a, b-kappa*a, c, d]).jacobian(base.coords)
    moved = (shear*pi.subs({rho: kappa*lam, sigma: kappa*mu})*shear.T).subs(
        b, b+kappa*a)
    normal = regular.pi_matrix(a*D, C, base.B)
    base.zero(moved-normal)
    bridge = regular.pi_matrix(a*D, (1+eps*b)*C, base.B)
    bridge[0, 1], bridge[1, 0] = a*(1+eps*b), -a*(1+eps*b)
    wanted = [0, 0, a*lie(lam, mu, base.B), (1+eps*b)*lie(nu, xi, base.B)]
    base.zero([u-v for u, v in zip(base.jacobi(bridge), wanted)])
    for coefficient in (bridge.subs(eps, 0), bridge.diff(eps)):
        engine.coordinates(regular.dictionary(coefficient.subs(
            {lam: 2, mu: 3, nu: 5, xi: 7, **dict.fromkeys(base.bs, 1)})))
    print('All ten B coefficients: full Jacobi formulas, no weight inversion: PASS')
    print('Source shear and universal global triangle smoothing: PASS')
    print('Membership uses the regular-centralizer argument and triangle-log theorem in the text.')


if __name__ == '__main__':
    main()
