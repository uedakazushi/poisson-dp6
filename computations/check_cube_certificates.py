"""Read-only audit of the minor certificates printed in classification_cube.tex."""
from pathlib import Path
import importlib.util
from itertools import product
import subprocess
import sys

PINNED_COMMIT = "6887c8af698515785ae5da06bbb70f0abe75879b"
# https://github.com/uedakazushi/nc-birat-3folds/tree/6887c8af698515785ae5da06bbb70f0abe75879b
repo = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).parent / "nc-birat-3folds"
head = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                      check=True, text=True, capture_output=True).stdout.strip()
assert head == PINNED_COMMIT, f"Expected {PINNED_COMMIT}; got {head}"
spec = importlib.util.spec_from_file_location("cube", repo / "computations/check_jacobi.py")
cube = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cube)

def det_mod(matrix, prime=101):
    matrix = [[int(v) % prime for v in row] for row in matrix]
    value = 1
    for k in range(len(matrix)):
        pivot = next((i for i in range(k, len(matrix)) if matrix[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            matrix[pivot], matrix[k] = matrix[k], matrix[pivot]
            value = -value
        diagonal = matrix[k][k]
        value = value * diagonal % prime
        inverse = pow(diagonal, -1, prime)
        for i in range(k + 1, len(matrix)):
            factor = matrix[i][k] * inverse % prime
            matrix[i] = [(a - factor * b) % prime for a, b in zip(matrix[i], matrix[k])]
    return value % prime

def jacobian(coeff):
    matrix = []
    for point in cube.points:
        w, curl = cube.evaluate(coeff, point)
        row = []
        for col in range(27):
            v, dv = cube.evaluate([int(j == col) for j in range(27)], point)
            row.append(cube.dot(v, curl) + cube.dot(w, dv))
        matrix.append(row)
    return matrix

def orbit(coeff):
    matrix = []
    for t, d in product(range(3), repeat=2):
        values = dict.fromkeys(cube.monomials, 0)
        for (i, a, b), c in zip(cube.monomials, coeff):
            j, k = cube.edges[i]
            if t == j and a != d:
                values[i, a+d-1, b] += c*(a-d)
            if t == k and b != d:
                values[i, a, b+d-1] += c*(b-d)
        matrix.append([values[m] for m in cube.monomials])
    return matrix

def selected_det(matrix, rows, columns):
    return det_mod([[matrix[i-1][j-1] for j in columns] for i in rows])

data = [
    ("pencil", cube.pencil(),
     [1,2,3,4,5,6,10,11,12,7,8,13,14,19], list(range(1,15)), 96,
     [4,5,7,6,8,9,2,3,1], [1,2,3,4,5,6,10,11,13], 52),
    ("single edge", cube.single_edge,
     [1,10,19,4,11,20,8,13,22,2,5,12,7,14,15,21,23,24], list(range(10,28)), 57,
     [4,5,7,8,6,9], [1,2,3,4,5,6], 82),
    ("toric", [cube.toric.get(m,0) for m in cube.monomials],
     [10,11,12,13,14,16,15,17,9,22,4,18,5,23,6,3,20,24],
     [1,2,3,4,6,7,8,9,10,12,13,15,16,18,19,21,25,27], 74,
     [4,7,9,6,1,3], [2,4,6,8,13,15], 92),
    ("axial", [cube.axial.get(m,0) for m in cube.monomials],
     [2,3,11,5,6,14,8,9,15,13,4,17,23,16,12,18,19],
     [1,2,3,4,5,6,7,8,9,10,11,15,18,19,21,25,27], 52,
     [4,7,9,6,1,2,3], [2,4,6,8,11,12,15], 75),
]

for name, coeff, ji, jj, jexpected, oi, oj, oexpected in data:
    jactual = selected_det(jacobian(coeff), ji, jj)
    oactual = selected_det(orbit(coeff), oi, oj)
    assert (jactual, oactual) == (jexpected, oexpected), (name, jactual, oactual)
    print(f"{name}: Jacobian minor={jactual}, orbit minor={oactual} modulo 101: verified")
