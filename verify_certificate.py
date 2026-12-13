"""Compare integer forest connectivity DP with exact rational square budgets."""
import sys
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from random import Random

if not __debug__:
    sys.exit('Refusing optimized Python; assertions are required.')


def canonical(state):
    return tuple(state.index(label) for label in state)


def edge(table, first, second, weight):
    result = table.copy()
    for state, count in table.items():
        if state[first] == state[second] or not weight:
            continue
        joined = canonical(tuple(state[first] if value == state[second] else value for value in state))
        result[joined] = result.get(joined, 0) + count * weight
    return result


def direct(stars, cross):
    table = {(0, 1, 2, 3): 1}
    for pair, weight in zip(product((0, 1), (2, 3)), cross):
        table = edge(table, *pair, weight)
    for spokes in stars:
        lifted = {state + (4,): count for state, count in table.items()}
        for index, weight in enumerate(spokes):
            lifted = edge(lifted, index, 4, weight)
        table = {}
        for state, count in lifted.items():
            table[state[:4]] = table.get(state[:4], 0) + count
    left = edge(table, 0, 1, 1)
    right = edge(table, 2, 3, 1)
    both = edge(left, 2, 3, 1)
    return sum(left.values()) * sum(right.values()) - sum(both.values()) * sum(table.values())


def budgets(stars, cross):
    for first, second, third, fourth in stars:
        left, right = first + second, third + fourth
        if left and right:
            unit = Q(1, 1 + left + right)
            yield (unit * left * right, Q(first, left), Q(third, right),
                   (left * unit, right * unit, unit))
    for (row, column), weight in zip(product((1, 0), repeat=2), cross):
        if weight:
            yield (weight, row, column, (0, 0, 1))


def matrix(term):
    mass, row, col, _ = term
    return [mass * vert * horiz for vert, horiz in product((row, 1-row), (col, 1-col))]


def pair_budget(first, second):
    mass, row, col, weights = first
    other, next_row, next_col, more = second
    rows = row + next_row - 2 * row * next_row
    cols = col + next_col - 2 * col * next_col
    total = 0
    for left, right in product(range(3), repeat=2):
        if left == right == 0:
            value = cols * (row - next_row)**2
        elif left == right == 1:
            value = rows * (col - next_col)**2
        else:
            vert = row if left == 0 else next_row if right == 0 else 0
            horiz = col if left == 1 else next_col if right == 1 else 0
            value = (rows - vert * (1-vert)) * (cols - horiz * (1-horiz))
        assert value >= 0
        total += weights[left] * more[right] * value
    return mass * other * total


def squares(stars, cross):
    terms = list(budgets(stars, cross))
    entries = [sum(matrix(term)[index] for term in terms) for index in range(4)]
    northwest, northeast, southwest, southeast = entries
    result = (northwest * southeast - northeast * southwest)**2
    result += sum(pair_budget(*pair) for pair in combinations(terms, 2))
    for term in terms:
        mass, row, col, (lam, mu, eps) = term
        block = matrix(term)
        result += eps * sum((whole - own)**2 * opposite for whole, own, opposite in
                            zip(entries, block, reversed(block)))
        result += mass * mu * ((1-row) * ((1-col)*northwest - col*northeast)**2
                               + row * ((1-col)*southwest - col*southeast)**2)
        result += mass * lam * ((1-col) * ((1-row)*northwest - row*southwest)**2
                                + col * ((1-row)*northeast - row*southeast)**2)
    return result * prod(1 + sum(spokes) for spokes in stars)**2


def check(stars, cross):
    actual = direct(stars, cross)
    predicted = squares(stars, cross)
    assert actual == predicted >= 0, (stars, cross, actual, predicted)
    if sum(all(spokes) for spokes in stars) >= 2:
        assert actual > 0


def main():
    for bits in product((0, 1), repeat=12):
        check([bits[:4], bits[4:8]], bits[8:])
    print('4096 binary supports on two stars plus four direct edges: PASS')
    generator = Random(6304)
    for size in (0, 1, 2, 3, 4, 7, 12, 24):
        for _ in range(12):
            def sample():
                return tuple(generator.choice((0, 1, 2, 3, 11, 37, 101)) for _ in range(4))
            check([sample() for _ in range(size)], sample())
    print('96 seeded integer cases through 24 stars: PASS')
    dense = [(1 + index, 2 + index**2, 3 + index**3, 5 + index**4) for index in range(40)]
    check(dense, (7, 13, 31, 47))
    print('40 full stars, 166 edges including probes: exact strict sign PASS')
    print('Integer forest DP agrees with rational square budgets. Universal proof in Proof.md.')


if __name__ == '__main__':
    main()
