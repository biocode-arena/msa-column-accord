#!/usr/bin/env python3
"""Check parser boundaries, exact headers, and deterministic CPU parallelism."""
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
base = Path('/tmp/nbb-25728229/20260909T014456996036_msa_codex_agent')
spec = importlib.util.spec_from_file_location('official_score', base / 'score.py')
score = importlib.util.module_from_spec(spec)
spec.loader.exec_module(score)
tool = Path(__file__).resolve().parent / 'run.sh'
work = Path(tempfile.mkdtemp(prefix='align boundaries '))
cases = {
    'single': '>only description\nacDUBZX\n',
    'identical': '>a\nACDE\n>b\nACDE\n>c\nACDE\n',
    'empty_row': '>a\nAC\n>b\n\n>c\nG\n',
    'empty_family': '>a\n>b\n',
    'whitespace': ' \n   >first descriptive header\nACD\n\t>other,description\nACED\n',
    'input_gaps': '>a\nA-c.D~E+F#G\n>b\nACDEFG\n',
    'real_family': (base / 'dev/mini/BB11005/in.fasta').read_text(),
}
for name, text in cases.items():
    source = work / f'{name}.fasta'
    source.write_text(text)
    original = dict(score._read_afa(source))
    outputs = []
    for threads in (1, 8):
        output = work / f'{name}.{threads}.afa'
        subprocess.run([str(tool), str(source), str(output), str(threads)], check=True)
        aligned = dict(score._read_afa(output))
        assert original.keys() == aligned.keys()
        assert len(set(map(len, aligned.values()))) == 1
        assert all(score._ungapped(aligned[k]) == score._ungapped(v) for k, v in original.items())
        expected_headers = [line.lstrip()[1:] for line in text.splitlines() if line.lstrip().startswith('>')]
        actual_headers = [line[1:] for line in output.read_text().splitlines() if line.startswith('>')]
        assert expected_headers == actual_headers
        outputs.append(output.read_bytes())
    assert outputs[0] == outputs[1], f'{name}: output changed with thread count'
print('Seven parser/integrity cases passed; one and eight threads produce identical output.')
