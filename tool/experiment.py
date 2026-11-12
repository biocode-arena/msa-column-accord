#!/usr/bin/env python3
"""Run explicitly specified development parameter experiments sequentially."""
import json
import os
from pathlib import Path
import subprocess
import sys

root = Path(sys.argv[1])
configs = json.loads(Path(sys.argv[2]).read_text())
driver = Path(__file__).with_name('devtest.py')
root.mkdir(parents=True, exist_ok=True)
for name, changes in configs.items():
    folder = root / name
    env = dict(os.environ, **{k: str(v) for k, v in changes.items()})
    cmd = [sys.executable, str(driver), str(folder)]
    result = subprocess.run(cmd, env=env, text=True, capture_output=True)
    if result.returncode:
        print(name, 'FAILED', result.stderr, flush=True)
        continue
    data = json.loads((folder / 'scores.json').read_text())
    print(name, f"TC={data['tc']:.4f} SP={data['sp']:.4f} seconds={data['seconds']:.2f}",
          ' '.join(f"{f['tc']:.3f}" for f in data['families']), flush=True)
