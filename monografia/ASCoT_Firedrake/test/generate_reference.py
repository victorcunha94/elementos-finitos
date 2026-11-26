"""Explicitly regenerate Firedrake (not DOLFIN) regression baselines."""
from test import main

if __name__ == '__main__':
    raise SystemExit(main(['--generate-reference']))
