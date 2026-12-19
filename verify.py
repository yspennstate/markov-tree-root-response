"""Reproduce the ten finite comparisons without writing local bytecode."""
import json
from pathlib import Path
import subprocess
import sys

PROGRAMS = (
    'pair_queries', 'topology_checks', 'random_checks', 'stability_checks',
    'symbolic_checks', 'adaptive_checks', 'triple_checks', 'minimax_checks',
    'budget_checks', 'batch_checks',
)


def main():
    if sys.version_info < (3, 11):
        raise SystemExit('Use Python 3.11 or newer.')
    root = Path(__file__).resolve().parent
    for name in PROGRAMS:
        expected = json.loads((root / (name+'.json')).read_text(encoding='utf-8'))
        proc = subprocess.run(
            [sys.executable, '-I', '-B', str(root / (name+'.py'))],
            cwd=root, capture_output=True, text=True, check=True,
        )
        actual = json.loads(proc.stdout)
        if actual != expected:
            raise SystemExit(name+' disagrees with its archived summary.')
        print(name+' matched', flush=True)


if __name__ == '__main__':
    main()
