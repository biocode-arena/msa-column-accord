#!/usr/bin/env python3
"""Generate synthetic integrity/performance cases and validate FASTA output."""
from pathlib import Path
import random
import sys

AA = 'ARNDCQEGHILKMFPSTWYV'

def read(path):
    result = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:]
            result[name] = ''
        elif line.strip():
            result[name] += line.strip()
    return result

def check(source, output):
    before, after = read(source), read(output)
    assert before.keys() == after.keys(), 'sequence names changed'
    assert len(set(map(len, after.values()))) == 1, 'ragged alignment'
    gaps = str.maketrans('', '', '-~.+#')
    assert all(after[k].translate(gaps).upper() == v.translate(gaps).upper()
               for k, v in before.items()), 'residues changed'
    print(f'Valid: {len(after)} sequences, {len(next(iter(after.values())))} columns')

def generate(kind, target):
    rng = random.Random(457)
    result = {}
    if kind == '142':
        source = Path('/tmp/nbb-25728229/20260909T014456996036_msa_codex_agent/dev/mini/BB11005/in.fasta')
        rows = list(read(source).values())
        for i in range(142):
            seq = rows[i % len(rows)]
            seq = ''.join(rng.choice(AA) if rng.random() < .1 else c for c in seq)
            cut = rng.randrange(len(seq))
            seq = seq[:cut] + ''.join(rng.choices(AA, k=rng.randrange(250))) + seq[cut:]
            seq = ''.join(rng.choices(AA, k=rng.randrange(400))) + seq
            result[f'synthetic_{i}'] = seq
    elif kind == 'long':
        ancestor = ''.join(rng.choices(AA, k=12000))
        for i in range(4):
            seq = ''.join(rng.choice(AA) if rng.random() < .15 else c for c in ancestor)
            cut = rng.randrange(len(seq))
            seq = seq[:cut] + ''.join(rng.choices(AA, k=1000*i)) + seq[cut:]
            seq = ''.join(rng.choices(AA, k=1500*i)) + seq
            result[f'long_{i}'] = seq
    elif kind == 'empty_support':
        result = {'alanine': 'A'*12000, 'cysteine': 'C'*13000,
                  'mixed_case_with_description protein': 'xUBZJO*acDefG'}
    else:
        raise ValueError(kind)
    Path(target).write_text(''.join(f'>{k}\n{v}\n' for k, v in result.items()))

if sys.argv[1] == 'check':
    check(sys.argv[2], sys.argv[3])
else:
    generate(sys.argv[1], sys.argv[2])
