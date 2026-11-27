"""Candidate-competition fixture with independent mutations and coordinate truth.

This is a synthetic stress test, not a biological population model. Repeated
copies share ancestral-family coordinates; truth is not copy-resolved orthology.
"""
import argparse
import pathlib
import random

from external_benchmark import convert, dump, rc


def generate(output, seed=9173, count=48):
    if not 24 <= count <= 96:
        raise ValueError('count must be in 24..96 (small coordinate-truth fixture)')
    output = pathlib.Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    rng = random.Random(seed)
    dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    ancestors = {name: dna(length) for name, length in
                 [('A', 4096), ('B', 4096), ('C', 4096), ('X', 1400)]}
    paths, truth, recipes = [], [], []
    for genome in range(count):
        # Independent substitutions prevent identical-tile reuse from bypassing
        # nearly all approximate candidate searches, as in the simpler fixture.
        rate = [0.004, 0.008, 0.012, 0.016, 0.020][genome % 5]
        tokens = ['A', '-B' if genome % 5 == 0 else 'B', 'C']
        if genome >= 8 and genome % 3 != 0:
            tokens[1:1] = ['X'] * (2 if genome % 7 == 0 else 1)
        if genome % 4 == 0:
            tokens = tokens[1:] + tokens[:1]
        sequence = dna(384)
        mapping = [(f'unique_{genome}', i) for i in range(384)]
        for token in tokens:
            family = token.lstrip('-')
            sequence_part = ''.join(rng.choice([b for b in 'ACGT' if b != base])
                                    if rng.random() < rate else base
                                    for base in ancestors[family])
            coords = [(family, p) for p in range(len(sequence_part))]
            if token.startswith('-'):
                sequence_part, coords = rc(sequence_part), coords[::-1]
            sequence += sequence_part
            mapping += coords
        if genome % 11 == 0:
            sequence, mapping = sequence[:3200] + sequence[3207:], mapping[:3200] + mapping[3207:]
            sequence = sequence[:650] + 'GTC' + sequence[650:]
            mapping = mapping[:650] + [(f'insertion_{genome}', p) for p in range(3)] + mapping[650:]
        reverse = genome % 13 == 0
        if reverse:
            sequence, mapping = rc(sequence), mapping[::-1]
        assert len(sequence) == len(mapping)
        path = output / f'{genome}.fa'
        path.write_text('>stress\n' + sequence + '\n')
        paths.append(path)
        truth.append(mapping)
        recipes.append(dict(genome=genome, substitution_probability=rate, tokens=tokens,
                            indels=genome % 11 == 0, reverse_complement=reverse))
    meta = convert(paths, output / 'dataset',
                   dict(seed=seed, count=count, fixture='sketch_stress.py',
                        truth='ancestral family coordinates, not copy-resolved orthology'))
    assert meta['bases'] < 2_000_000
    dump(output / 'dataset' / 'truth.json', truth)
    dump(output / 'recipe.json', recipes)
    return output / 'dataset'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', required=True)
    p.add_argument('--seed', type=int, default=9173)
    p.add_argument('--count', type=int, default=48)
    a = p.parse_args()
    print(generate(a.output, a.seed, a.count))


if __name__ == '__main__':
    main()
