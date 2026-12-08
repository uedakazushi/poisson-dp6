"""The F=f*c, T!=0 minimal-residue resonance has full component membership.

2026-12-08 / v0.46. Python 3 + SymPy. Checks a universal polynomial
Poisson deformation and an exact product-projective coordinate identity
to the enlarged constant-F family. The passage from its dense open set
to all zero coefficients uses irreducibility and closedness in the text.
No scratch inputs or sample-only membership claims are used.
"""
import sympy as s

import check_product_doubleline_log_general as previous

base, regular, engine = previous.base, previous.regular, previous.engine
a, b, c, d = base.coords
k, tau, epsilon, r0, r1, w0, w1 = s.symbols(
    'k tau epsilon r0 r1 w0 w1')
PARAMETERS = (k, tau, epsilon, r0, r1, w0, w1)


def family():
    return previous.six([
        a+epsilon*a*a, 0, a,
        k*c+tau*a-epsilon*a*c,
        r0+r1*c+a*(w0+w1*c)+epsilon*a*d, c])


def check_polynomial_family():
    pi = family()
    base.zero(base.jacobi(pi))
    previous.globality(pi, PARAMETERS)
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-a*((k+1)*c+tau*a)])
    original = previous.six([
        a, 0, a, k*c+tau*a,
        r0+r1*c+a*(w0+w1*c), c])
    base.zero(pi.subs(epsilon, 0)-original)
    print('All seven parameters: global Jacobi, epsilon=0 boundary, '
          'and constant-in-epsilon Pfaffian: PASS')


def check_projective_identity():
    # These rational expressions are used only on k*tau*epsilon*r0 != 0.
    alpha = -k/epsilon
    lam = -epsilon/tau
    beta = -alpha/r0
    rho = beta*epsilon
    mu = beta*w1/2
    nu = beta*w0+mu*tau/epsilon
    phi = s.Matrix([
        alpha/a, beta*b/a, lam*c, rho*d+mu*c+nu])
    inverse = {
        a: alpha/a,
        b: alpha*b/(beta*a),
        c: c/lam,
        d: (d-mu*c/lam-nu)/rho}
    derivative = phi.jacobian(base.coords)
    changed = ((-1/(beta*epsilon))
               * derivative*family()*derivative.T)
    changed = changed.subs(inverse, simultaneous=True).applyfunc(s.factor)
    h = (r1+w1*k/(2*epsilon))/(r0*lam)
    e = -1/k
    target = previous.six([
        a+e*a*a, 0, a, 1+c+a*c,
        b-d+a*(1+h*c), -c])
    base.zero(changed-target)
    base.zero(phi.subs(inverse, simultaneous=True)-s.Matrix(base.coords))
    source = s.Matrix([[0, 1, 0], [alpha, 0, 0], [0, 0, beta]])
    target_matrix = s.Matrix([[1, 0, 0], [0, lam, 0], [nu, mu, rho]])
    assert s.factor(source.det()+alpha*beta) == 0
    assert s.factor(target_matrix.det()-lam*rho) == 0
    assert s.factor(source.det()) != 0 and s.factor(target_matrix.det()) != 0
    print('All six coefficients: exact product-projective inversion to '
          'Lambda(h,e), e=-1/k; invertible matrices and inverse map: PASS')


def main():
    check_polynomial_family()
    check_projective_identity()
    print('Full membership, including exceptional coefficients, follows '
          'from density and the separately certified component theorem.')


if __name__ == '__main__':
    main()
