#!/usr/bin/env python3
"""Development-only driver; invokes the supplied official scorer."""
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import time

BASE = Path('/tmp/nbb-25728229/20260909T014456996036_msa_codex_agent')
DEV = BASE / 'dev/mini'
spec = importlib.util.spec_from_file_location('official_score', BASE / 'score.py')
scorer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(scorer)
dest = Path(sys.argv[1] if len(sys.argv) > 1 else '/tmp/align-dev')
binary = Path(os.environ.get('ALIGN_TEST_BINARY', str(Path(__file__).resolve().parent / 'run.sh')))
total = 0
records = []
for family in sorted(DEV.iterdir()):
    if not family.is_dir():
        continue
    out = dest / family.name / 'out.afa'
    out.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    subprocess.run([str(binary), str(family / 'in.fasta'), str(out), '8'], check=True)
    elapsed = time.monotonic() - start
    total += elapsed
    test = {k: v.upper() for k, v in scorer._read_afa(out)}
    cp, rp, cc, rc = scorer._family_q_tc(test, scorer._read_afa(family / 'ref.fasta'), family.name)
    record = dict(family=family.name, tc=cc/rc, sp=cp/rp, seconds=elapsed)
    records.append(record)
    print(json.dumps(record), flush=True)
result = scorer.score_run(DEV, dest, DEV, total)
result['seconds'] = total
result['families'] = records
result['parameters'] = {k: v for k, v in os.environ.items() if k.startswith('ALIGN_')}
(dest / 'scores.json').write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps({k: v for k, v in result.items() if k != 'families'}), flush=True)
