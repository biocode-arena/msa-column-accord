#!/usr/bin/env python3
"""Fresh-build check with copied inputs, read-only tool files, and CPU/RAM limits."""
import importlib.util
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import tempfile
import time

SOURCE = Path(__file__).resolve().parent
BASE = Path('/tmp/nbb-25728229/20260909T014456996036_msa_codex_agent')
DEV = BASE / 'dev/mini'
work = Path(tempfile.mkdtemp(prefix='align preflight '))
tool = work / 'align'
shutil.copytree(SOURCE, tool, ignore=shutil.ignore_patterns('aligner', 'aligner-*', 'check', 'check-*', '*.o', '__pycache__'))
subprocess.run(['bash', str(tool / 'build.sh')], check=True)
for item in tool.rglob('*'):
    item.chmod(item.stat().st_mode & ~0o222)
tool.chmod(tool.stat().st_mode & ~0o222)
scratch = work / 'scratch'
scratch.mkdir()
env = dict(os.environ, HOME=str(scratch), TMPDIR=str(scratch),
           XDG_CACHE_HOME=str(scratch), CUDA_CACHE_PATH=str(scratch))
cpus = set(sorted(os.sched_getaffinity(0))[:8])

def limits():
    os.sched_setaffinity(0, cpus)
    resource.setrlimit(resource.RLIMIT_AS, (16*1024**3, 16*1024**3))

total = 0
for family in sorted(DEV.iterdir()):
    source = work / 'inputs' / family.name / 'in.fasta'
    source.parent.mkdir(parents=True)
    shutil.copyfile(family / 'in.fasta', source)
    target = work / 'outputs' / family.name / 'out.afa'
    start = time.monotonic()
    subprocess.run([str(tool / 'run.sh'), str(source), str(target), '8'],
                   cwd=work, env=env, preexec_fn=limits, check=True, timeout=600)
    total += time.monotonic() - start

spec = importlib.util.spec_from_file_location('official_score', BASE / 'score.py')
scorer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(scorer)
result = scorer.score_run(DEV, work / 'outputs', DEV, total)
result.update(seconds=total, directory=str(work), cpu_count=len(cpus), memory_limit_gib=16)
(work / 'results.json').write_text(json.dumps(result, indent=2)+'\n')
Path('/tmp/align-preflight-latest.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
if result['failed']:
    raise SystemExit(1)
