"""Exact checks for the two statements about the matrix in note.tex."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import re


def require(test, message):
    if not test:
        raise ValueError(message)


def word(length, positions):
    return ''.join('b' if index in positions else 'a' for index in range(length))


def rotate_min(letters):
    return min(letters[index:] + letters[:index] for index in range(len(letters)))


def certificate(source):
    notation = re.search(r'\(f_1,\\ldots,f_\{15\}\)=\(([0-9,]+)\)', source)
    require(notation is not None, 'Missing coordinate map')
    labels = [int(value) - 1 for value in notation[1].split(',')]
    require(len(labels) == 15 and set(labels) == set(range(11)), 'Invalid coordinate map')
    block = re.search(r'\\begin\{pmatrix\}\s*(.*?)\s*\\end\{pmatrix\}', source, re.S)
    require(block is not None, 'Missing integer matrix')
    compressed = [[int(value) for value in row.split('&')] for row in block[1].split(r'\\')]
    require(len(compressed) == 11 and all(len(row) == 11 for row in compressed), 'Invalid matrix size')
    require(all(compressed[row][column] == compressed[column][row] for row, column in product(range(11), repeat=2)),
            'Matrix is not symmetric')
    gram = [[compressed[row][column] for column in labels] for row in labels]
    return compressed, gram


def psd_rank(matrix):
    residual = [[Fraction(value) for value in row] for row in matrix]
    positives = zeros = 0
    while residual:
        pivot = residual[0][0]
        require(pivot >= 0, 'Negative pivot')
        if not pivot:
            require(all(row[0] == 0 for row in residual), 'Nonzero column at zero pivot')
            zeros += 1
            residual = [row[1:] for row in residual[1:]]
        else:
            positives += 1
            residual = [[row[column] - row[0] * residual[0][column] / pivot
                         for column in range(1, len(residual))] for row in residual[1:]]
    return positives, zeros


def main():
    compressed, gram = certificate(Path(__file__).with_name('note.tex').read_text(encoding='utf-8'))
    ranks = psd_rank(compressed), psd_rank(gram)
    require(ranks == ((10, 1), (10, 5)), 'Unexpected pivot counts')
    counts = Counter(rotate_min(word(13, positions)) for positions in combinations(range(13), 4))
    require(len(counts) == 55 and set(counts.values()) == {13}, 'Unexpected cyclic classes')
    coefficients = Counter()
    half_words = [word(6, positions) for positions in combinations(range(6), 2)]
    require(half_words[5:7] == ['abbaaa', 'ababaa'], 'Word order')
    for matrix, index in [(compressed, 4), (gram, 5)]:
        v = [int(i == index) - int(i == index + 1) for i in range(len(matrix))]
        residual = [[x - 5720*v[i]*v[j] for j, x in enumerate(row)]
                    for i, row in enumerate(matrix)]
        require(psd_rank(residual) == (10, len(matrix)-10), 'Residual Gram rank')
    require(Fraction(5720, 286000) == Fraction(1, 50), 'Remainder scale')
    print('Subtracting 5720 times the outer product for W6 - W7 preserves positivity and rank 10 in both matrices.')
    for (row, left), (column, right) in product(enumerate(half_words), repeat=2):
        coefficients[rotate_min(left[::-1] + 'a' + right)] += gram[row][column]
    comparator = rotate_min('aaab' + 'aab' * 3)
    require(set(coefficients) <= set(counts), 'Unexpected Gram monomial')
    for key in sorted(counts):
        expected = 5200 * (1 - 55 * (key == comparator))
        require(coefficients[key] == expected, f'Incorrect coefficient for {key}')
    print('Cyclic coefficient identity: 715 words in 55 classes; all coefficients agree.')
    print('Gram expansion: 225 terms; comparator coefficient -280800, all others 5200.')
    print('Exact rational elimination: D and G are positive semidefinite of rank 10.')
    print('Zero pivot columns: 1 in D, 5 in G.')


if __name__ == '__main__':
    main()
