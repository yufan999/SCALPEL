#!/usr/bin/env python3
"""Every src/ script a process runs must be in the SRC_* version token its script block names, so that -resume notices edits.

The token has to be a script-level variable assigned without `def`: Nextflow does not hash the result of a function call or
of a local variable (see "缓存" in APA_AGENT_CHANGES.md).
"""
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent.parent
errors, n_calls = [], 0
for nf in sorted((ROOT / 'workflows').glob('*.nf')):
    text = nf.read_text()
    tokens = {name: set(re.findall(r"'([^']+)'", files))
              for name, files in re.findall(r'^(SRC_\w+) = src_version\(\[(.*?)\]\)$', text, re.M)}
    for name, files in tokens.items():
        for f in files:
            if not (ROOT / 'src' / f).is_file():
                errors.append(f'{nf.name}: {name} names src/{f}, which does not exist')
    for block in re.split(r'^(?=process )', text, flags=re.M)[1:]:
        process = re.match(r'process\s+(\w+)', block).group(1)
        # each task script (a string that calls src/) must name the tokens; dedup is a fragment of the bam_splitting script
        called = set(re.findall(r'\$\{(?:baseDir|projectDir)\}/src/([\w.]+)', block))
        covered = set().union(*(tokens.get(t, set()) for t in re.findall(r'\$\{(SRC_\w+)\}', block)))
        n_calls += len(called)
        for f in sorted(called - covered):
            errors.append(f'{nf.name}: process {process} runs src/{f} without its version token')
if n_calls == 0:
    errors.append('no src/ script call found in workflows/')
for e in errors:
    print('FAIL', e)
if errors:
    sys.exit(1)
print(f'PASS: {n_calls} src/ script calls carry a version token')
