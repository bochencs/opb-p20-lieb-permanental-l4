"""Generate or independently verify the six rational Gram certificates."""
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path


TARGETS = {'A4': Fraction(3, 2), 'C5': 6, 'D5+': 5, 'D5-': 7, 'F20_0': 6, 'F20_2': 4}
FILE = Path(__file__).resolve().parent / 'submission' / 'proof.json'


def weight(case, perm):
    if case == 'A4':
        inversions = sum(left > right for pos, left in enumerate(perm) for right in perm[pos+1:])
        if inversions % 2:
            return 1
        return Fraction(3, 2) if sum(pos == val for pos, val in enumerate(perm)) == 1 else 0
    slope = (perm[1] - perm[0]) % 5
    if any((val - slope * pos) % 5 != perm[0] for pos, val in enumerate(perm)):
        return 1
    return {'C5': (0, 1, 1, 1), 'D5+': (0, 1, 1, 0), 'D5-': (0, 1, 1, 2),
            'F20_0': (0, 0, 0, 0), 'F20_2': (0, 2, 2, 0)}[case][slope-1]


def equations(case):
    order = 4 if case == 'A4' else 5
    basis = list(product(range(2), repeat=order-1))
    rhs = defaultdict(Fraction)
    groups = defaultdict(list)
    for row, left in enumerate(basis):
        rhs[tuple(2 * bit for bit in left)] -= TARGETS[case]
        for col, right in enumerate(basis):
            groups[tuple(map(sum, zip(left, right)))].append((row, col))
    for perm in permutations(range(order)):
        factor = weight(case, perm)
        for bits in basis:
            selected = (0,) + bits
            if selected[perm.index(0)]:
                continue
            powers = tuple(selected[pos] + selected[perm.index(pos)] for pos in range(1, order))
            rhs[powers] += factor
    return [(pairs, rhs[key]) for key, pairs in groups.items()]


def project(matrix, constraints):
    result = [row[:] for row in matrix]
    for pairs, total in constraints:
        shift = (total - sum(matrix[row][col] for row, col in pairs)) / len(pairs)
        for row, col in pairs:
            result[row][col] += shift
    return result


def spectral_floor(matrix, floor):
    indices = range(len(matrix))
    vectors = [[float(row == col) for col in indices] for row in indices]
    for sweep in range(40):
        changed = False
        for row in indices:
            for col in range(row):
                off = matrix[row][col]
                if abs(off) < 1e-13:
                    continue
                changed = True
                ratio = (matrix[col][col] - matrix[row][row]) / (2 * off)
                tangent = math.copysign(1, ratio) / (abs(ratio) + math.hypot(1, ratio))
                cosine = 1 / math.hypot(1, tangent)
                sine = tangent * cosine
                matrix[row][row] -= tangent * off
                matrix[col][col] += tangent * off
                matrix[row][col] = matrix[col][row] = 0.0
                for pos in indices:
                    if pos not in (row, col):
                        left, right = matrix[pos][row], matrix[pos][col]
                        matrix[row][pos] = matrix[pos][row] = cosine * left - sine * right
                        matrix[col][pos] = matrix[pos][col] = sine * left + cosine * right
                    left, right = vectors[pos][row], vectors[pos][col]
                    vectors[pos][row] = cosine * left - sine * right
                    vectors[pos][col] = sine * left + cosine * right
        if not changed:
            break
    return [[sum(vectors[row][pos] * vectors[col][pos] * max(floor, matrix[pos][pos])
                 for pos in indices) for col in indices] for row in indices]


def construct(case):
    constraints = equations(case)
    size = 8 if case == 'A4' else 16
    indices = range(size)
    state = [[0.0] * size for row in indices]
    steps = {'A4': 100, 'C5': 30, 'D5+': 30, 'D5-': 10, 'F20_0': 30, 'F20_2': 20}
    for step in range(steps[case]):
        gram = project(state, constraints)
        reflection = [[2 * gram[row][col] - state[row][col] for col in indices] for row in indices]
        positive = spectral_floor(reflection, 0.01)
        for row in indices:
            for col in indices:
                state[row][col] += positive[row][col] - gram[row][col]
    gram = project(state, constraints)
    grid = 2 if case == 'A4' else 10000
    rounded = [[Fraction(round(value * grid), grid) for value in row] for row in gram]
    exact = project(rounded, constraints)
    return {'case': case, 'margin': str(TARGETS[case]), 'gram': [list(map(str, row)) for row in exact]}


def require(condition):
    if not condition:
        raise ValueError('certificate check failed')


def rational(token):
    require(isinstance(token, str) and len(token) <= 82)
    value = Fraction(token)
    require(str(value) == token and max(value.numerator.bit_length(), value.denominator.bit_length()) <= 128)
    return value


def verify(proof):
    require(set(proof) == {'case', 'margin', 'gram'})
    case = proof['case']
    require(rational(proof['margin']) == TARGETS[case])
    size = 8 if case == 'A4' else 16
    matrix = [list(map(rational, row)) for row in proof['gram']]
    require(len(matrix) == size and all(len(row) == size for row in matrix))
    require(matrix == list(map(list, zip(*matrix))))
    for pairs, total in equations(case):
        require(sum(matrix[row][col] for row, col in pairs) == total)
    rank = 0
    for pos in range(size):
        pivot = matrix[pos][pos]
        require(pivot >= 0)
        if not pivot:
            require(not any(matrix[pos][pos:]))
            continue
        rank += 1
        for row in range(pos+1, size):
            for col in range(pos+1, size):
                matrix[row][col] -= matrix[row][pos] * matrix[pos][col] / pivot
    print(f'{case}: margin {TARGETS[case]}, rank {rank}/{size}, exact identity and PSD passed')


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs))
    return result


def main():
    if sys.argv[1:] == ['--generate']:
        data = {'proofs': [construct(case) for case in TARGETS]}
        raw = (json.dumps(data, separators=(',', ':')) + '\n').encode()
    elif not sys.argv[1:]:
        require(FILE.is_file() and not FILE.is_symlink())
        raw = FILE.read_bytes()
    else:
        raise SystemExit('usage: python3 verify.py [--generate]')
    require(len(raw) <= 262144)
    data = json.loads(raw.decode(), object_pairs_hook=unique)
    require(set(data) == {'proofs'} and sorted(item['case'] for item in data['proofs']) == sorted(TARGETS))
    for proof in data['proofs']:
        verify(proof)
    if sys.argv[1:]:
        FILE.parent.mkdir(exist_ok=True)
        FILE.write_bytes(raw)


if __name__ == '__main__':
    main()
