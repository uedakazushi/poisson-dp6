#!/usr/bin/env python3
"""2026-12-09 / v0.55: exact diagnostics for one global bivector on P2 x P2.

Input JSON is a list of 84 integers or rational strings, or an object with
``coordinates`` equal to that list.  The order is check_product.BASIS:
10 pure-x cubics, 64 mixed coefficients, 10 pure-y cubics.  Cubic monomials
are check_product.MONOMS; the vector-field order is documented there.
JSON floats, symbolic expressions and algebraic parameters are not accepted.

All brackets, global coordinates and orbit derivatives use check_product.
Reported ranks belong to this input, not to a presumed generic component.
The optional catalogue filter uses necessary closed conditions only.  It
neither proves membership nor assumes the certified catalogue is exhaustive.
"""

import argparse
import json
from pathlib import Path
import re
import sys

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as engine


HERE = Path(__file__).resolve().parent
VARIABLES = s.symbols('a b c d')
PAIR_NAMES = ('ab', 'ac', 'ad', 'bc', 'bd', 'cd')
FORMAT = 'poisson-dp6-global84-v1'
RATIONAL = re.compile(r'[+-]?\d+(?:/[+-]?\d+)?\Z')


def rational(value):
    """Parse exact rational input without eval or symbolic string parsing."""
    if type(value) is int:
        return s.Rational(value)
    if isinstance(value, str) and RATIONAL.fullmatch(value.strip()):
        pieces = value.strip().split('/')
        numerator, denominator = int(pieces[0]), int(pieces[1]) if len(pieces) == 2 else 1
        if denominator:
            return s.Rational(numerator, denominator)
    raise ValueError('Each coordinate must be an integer or a rational string p/q with q != 0.')


def read_coordinates(path):
    data = json.loads(Path(path).read_text(encoding='utf-8'))
    if isinstance(data, dict):
        if 'format' in data and data['format'] != FORMAT:
            raise ValueError(f'Unsupported input format: {data["format"]!r}')
        data = data.get('coordinates')
    if not isinstance(data, list) or len(data) != 84:
        raise ValueError('Input must contain exactly 84 coordinates in check_product.BASIS order.')
    return [rational(value) for value in data]


def example_coordinates(name):
    """Small fixed rational inputs; no component membership is inferred."""
    values = [s.Integer(0)] * 84
    if name == 'zeta5':
        # The six coefficients are recorded in Theorem
        # thm:product-triangle-zero-pure-five-components (v0.54).
        nonzero = {5: 1, 10: 1, 18: -1, 19: -2,
                   30: -1, 41: 1, 48: -1, 56: -1}
        for index, value in nonzero.items():
            values[index] = s.Integer(value)
    elif name == 'split':
        # ab d/da wedge d/db + cd d/dc wedge d/dd.
        index = engine.MONOMS.index((1, 1))
        values[index] = values[74 + index] = s.Integer(1)
    elif name != 'zero':
        raise ValueError(f'Unknown example: {name}')
    return values


def expression(polynomial):
    return s.Add(*(coefficient * s.Mul(*(x**e for x, e in zip(VARIABLES, monomial)))
                   for monomial, coefficient in polynomial.items()))


def exact_rank(matrix):
    return int(DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank())


def pure_diagnostic(coefficients, side):
    """Homogeneous factorization over QQ; only elementary geometric types.

    QQ factorization does not detect all splitting over C.  Unresolved types
    stay 'not_classified', rather than treating QQ-irreducibility as geometric
    irreducibility or pretending that the singular cubic cases are complete.
    """
    z = s.symbols(f'{side}0:3')
    cubic = s.Add(*(value * z[0]**(3-i-j) * z[1]**i * z[2]**j
                    for value, (i, j) in zip(coefficients, engine.MONOMS)))
    if not cubic:
        return {'zero': True, 'homogeneous_cubic': '0',
                'factorization_over_Q': '0', 'geometric_type': 'zero'}
    _, factors = s.factor_list(cubic, *z)
    data = {'zero': False, 'homogeneous_cubic': str(cubic),
            'factorization_over_Q': str(s.factor(cubic)),
            'factors_over_Q': [{'factor': str(f), 'multiplicity': int(m),
                               'degree': int(s.Poly(f, *z).total_degree())}
                              for f, m in factors],
            'geometric_type': 'not_classified'}
    degrees = [s.Poly(f, *z).total_degree() for f, _ in factors]
    multiplicities = [m for _, m in factors]
    if degrees == [1] and multiplicities == [3]:
        data['geometric_type'] = 'triple_line'
    elif len(factors) == 2 and degrees == [1, 1] and sorted(multiplicities) == [1, 2]:
        data['geometric_type'] = 'double_line_and_distinct_line'
    elif len(factors) == 3 and degrees == [1, 1, 1] and multiplicities == [1, 1, 1]:
        matrix = s.Matrix([[s.diff(f, v) for v in z] for f, _ in factors])
        data['geometric_type'] = ('triangle' if matrix.det() else 'concurrent_distinct_lines')
    elif len(factors) == 2 and sorted(degrees) == [1, 2] and multiplicities == [1, 1]:
        line = factors[degrees.index(1)][0]
        conic = factors[degrees.index(2)][0]
        if s.hessian(conic, z).det():
            # Restrict the nonsingular conic to the line: a nonzero binary
            # quadratic has two distinct roots exactly when its Hessian is
            # nonsingular.  This criterion is over C, not just over QQ.
            kernel = s.Matrix([[s.diff(line, v) for v in z]]).nullspace()
            u, v = s.symbols('u v')
            point = kernel[0]*u + kernel[1]*v
            binary = s.expand(conic.subs(dict(zip(z, point)), simultaneous=True))
            data['geometric_type'] = ('smooth_conic_and_secant' if s.hessian(binary, (u, v)).det()
                                     else 'smooth_conic_and_tangent')
    return data


def inspect(coordinates, linearization=False):
    """Return JSON-serializable exact point invariants; no module writes."""
    if len(coordinates) != 84:
        raise ValueError('Expected 84 coordinates.')
    # API callers also must supply QQ, not floating point approximations.
    # No symbolic parser is used, including for API string coordinates.
    values = [v if isinstance(v, s.Rational) else rational(v) for v in coordinates]
    point = engine.sum_objects(zip(values, engine.BASIS))
    if engine.coordinates(point) != values:
        raise ValueError('Global basis reconstruction failed.')
    jacobi = engine.jacobi(point)
    jacobi_coordinates = engine.coordinates(jacobi, engine.TARGET, engine.TKEYS)
    pure_x = pure_diagnostic(values[:10], 'x')
    pure_y = pure_diagnostic(values[74:], 'y')
    q = [point.get(pair, {}) for pair in engine.PAIRS]
    pfaffian = engine.add(engine.add(engine.mul(q[0], q[5]), engine.mul(q[1], q[4]), -1),
                          engine.mul(q[2], q[3]))
    result = {
        'schema_version': 1,
        'arithmetic': 'QQ',
        'globality': {'verified': True, 'method': 'exact reconstruction in check_product.BASIS'},
        'is_poisson': not bool(jacobi),
        'jacobi_nonzero_coordinates': [{'index': i, 'value': str(value)}
                                      for i, value in enumerate(jacobi_coordinates) if value],
        'affine_coefficients': {name: str(expression(p)) for name, p in zip(PAIR_NAMES, q)},
        'pfaffian': str(s.factor(expression(pfaffian))),
        'poisson_rank': 4 if pfaffian else (2 if point else 0),
        'mixed_rank': exact_rank(s.Matrix(8, 8, values[10:74])),
        'pure': {'x': pure_x, 'y': pure_y},
        'rank_scope': 'Ranks of this input: Poisson rank is generic on P2 x P2; mixed rank is its 8 x 8 tensor rank.',
        'linearization': None,
    }
    if linearization:
        jacobian = engine.derivative_matrix(point)
        group = engine.parameter_matrix(point, [])
        group_scale = engine.parameter_matrix(point, [point])
        rj, rg, rd = map(exact_rank, (jacobian, group, group_scale))
        tangent = 84-rj if result['is_poisson'] else None
        result['linearization'] = {
            'jacobi_rank': rj,
            'tangent_dimension': tangent,
            'group_orbit_dimension': rg,
            'group_and_scale_orbit_dimension': rd,
            'orbit_directions_in_kernel': bool(engine.annihilates(jacobian, group_scale)),
            'orbit_fills_tangent': bool(tangent is not None and tangent == rd),
            'scope': 'At this input only. Tangent dimension is defined here only for a Poisson input.',
        }
    return result


def shortlist(result, catalogue_path=None):
    """Necessary conditions for arbitrary points, allowing rank drops.

    No generic-local-type or pure-curve-type equality is used.  Specialization
    may lower ranks and change cubic type.  A documented whole-component pure
    zero identity, however, holds at every point of its closure.
    The connected group G x C* preserves every irreducible component, so its
    orbit dimension is a lower bound for the dimension of any containing
    component; the Poisson tangent dimension is an upper bound.
    """
    path = Path(catalogue_path) if catalogue_path else HERE/'component_catalogue.json'
    catalogue = json.loads(path.read_text(encoding='utf-8'))
    components = catalogue['components']
    if not result['is_poisson']:
        return {'status': 'not_poisson', 'candidates': [], 'rejected': [],
                'message': 'The input fails Jacobi; no Poisson-component membership is inferred.'}
    candidates, rejected = [], []
    linearization = result.get('linearization')
    tangent = linearization['tangent_dimension'] if linearization else None
    orbit = linearization['group_and_scale_orbit_dimension'] if linearization else None
    for component in components:
        reasons = []
        for field in ('poisson_rank', 'mixed_rank'):
            generic = component.get(field)
            if generic is not None and result[field] > generic:
                reasons.append(f'input {field} {result[field]} exceeds generic rank {generic}')
        for side in component.get('zero_pure_sides', []):
            if side not in ('x', 'y'):
                raise ValueError(f'Unexpected zero_pure_sides value: {side!r}')
            if not result['pure'][side]['zero']:
                reasons.append(f'pure-{side} is nonzero but vanishes identically on this component')
        if tangent is not None and component['dimension'] > tangent:
            reasons.append(f'component dimension {component["dimension"]} exceeds tangent dimension {tangent}')
        if orbit is not None and component['dimension'] < orbit:
            reasons.append(f'component dimension {component["dimension"]} is below the G+scale orbit dimension {orbit}')
        item = {'id': component['id'], 'symbol_tex': component['symbol_tex']}
        if reasons:
            rejected.append(dict(item, reasons=reasons))
        else:
            candidates.append(item)
    return {
        'status': 'necessary_conditions_only',
        'catalogue_size': len(components),
        'candidate_count': len(candidates),
        'candidates': candidates,
        'rejected': rejected,
        'message': ('Survivors are not proven memberships. Generic ranks may drop at special points. '
                    'The certified catalogue is a lower bound, so an empty list does not prove nonexistence.'),
    }


def print_report(result):
    print('Global in the 84-dimensional basis: yes')
    print('Jacobi:', 'zero (Poisson)' if result['is_poisson'] else 'NONZERO (not Poisson)')
    print('Rank on P2 x P2 / mixed tensor rank:', result['poisson_rank'], '/', result['mixed_rank'])
    print('Pfaffian:', result['pfaffian'])
    print('Six affine coefficients in ab, ac, ad, bc, bd, cd order:')
    for name, polynomial in result['affine_coefficients'].items():
        print(f'  {name}: {polynomial}')
    for side, data in result['pure'].items():
        print(f'Pure-{side}: {data["factorization_over_Q"]}; type: {data["geometric_type"]}')
    if result['linearization']:
        data = result['linearization']
        print('Exact QQ ranks J / G / G+scale:', data['jacobi_rank'], '/',
              data['group_orbit_dimension'], '/', data['group_and_scale_orbit_dimension'])
        print('Poisson tangent dimension:', data['tangent_dimension'])
        print('Orbit directions lie in kernel:', data['orbit_directions_in_kernel'])
        print('G+scale orbit fills tangent:', data['orbit_fills_tangent'])
    if 'shortlist' in result:
        data = result['shortlist']
        print(data['message'])
        print('Candidates:', ', '.join(item['id'] for item in data['candidates']) or '(none)')
    print('These are invariants at the input, not a claim about an unspecified generic component.')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--example', choices=('zeta5', 'split', 'zero'))
    source.add_argument('--input', type=Path, help='JSON with exactly 84 rational basis coordinates')
    parser.add_argument('--linearization', action='store_true', help='compute exact full J, G and G+scale ranks')
    parser.add_argument('--candidates', action='store_true', help='apply only necessary catalogue conditions')
    parser.add_argument('--catalogue', type=Path, help='alternate component catalogue for --candidates')
    parser.add_argument('--json', action='store_true', help='machine-readable output')
    parser.add_argument('--write-input', type=Path, help='export exact input JSON; does not overwrite an existing file')
    args = parser.parse_args(argv)
    if args.catalogue and not args.candidates:
        parser.error('--catalogue requires --candidates')
    try:
        coordinates = example_coordinates(args.example) if args.example else read_coordinates(args.input)
        result = inspect(coordinates, args.linearization)
        result['input'] = {'example': args.example} if args.example else {'path': str(args.input)}
        if args.candidates:
            result['shortlist'] = shortlist(result, args.catalogue)
        if args.write_input:
            payload = {'format': FORMAT, 'coordinates': [str(v) for v in coordinates]}
            with args.write_input.open('x', encoding='utf-8') as handle:
                json.dump(payload, handle, ensure_ascii=False, indent=2)
                handle.write('\n')
        if args.json:
            print(json.dumps(result, ensure_ascii=False, indent=2))
        else:
            print_report(result)
        return 0 if result['is_poisson'] else 1
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    sys.exit(main())
