"""Run all original demos and numerical checks; return nonzero on any failure.

References are Firedrake regression baselines, NOT historical DOLFIN results.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ANSI = re.compile(r'\x1b\[[0-9;]*m')
NUMBER = re.compile(r'(?<![A-Za-z_])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')


def matches(actual, reference):
    actual, reference = (ANSI.sub('', s) for s in (actual, reference))
    # Allow roundoff in printed constants/rates, but compare labels, elements,
    # classifications and multiplicities as well as the numerical values.
    if NUMBER.sub('#', actual).split() != NUMBER.sub('#', reference).split():
        return False
    a, b = [np.array([float(x) for x in NUMBER.findall(s)]) for s in (actual, reference)]
    return a.shape == b.shape and np.allclose(a, b, rtol=5e-4, atol=1e-8)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate-reference', action='store_true')
    parser.add_argument('--timeout', type=int, default=1800, help='seconds per program')
    args = parser.parse_args(argv)
    output = ROOT/'test'/'output'
    refs = ROOT/'test'/'references'
    output.mkdir(exist_ok=True)
    refs.mkdir(exist_ok=True)
    env = dict(os.environ)
    env['PYTHONPATH'] = str(ROOT) + os.pathsep + env.get('PYTHONPATH','')
    failures = []
    # O demo gráfico tem saídas próprias e verificações numéricas internas.
    demos = sorted(p for p in (ROOT/'demo').glob('*.py')
                   if p.name not in {'analise_mixedlaplace.py', 'analise_darcy.py',
                                     'comparacao_pares_darcy.py', 'plotar_matrizes_pares.py', 'plotar_comparacao_darcy.py', 'darcy.py', 'solucao_darcy_rognes.py'})
    programs = demos + [ROOT/'test'/'test_numerics.py', ROOT/'test'/'book.py']
    for program in programs:
        name = program.stem
        try:
            result = subprocess.run([sys.executable,str(program)], cwd=ROOT,env=env,
                                    capture_output=True,text=True,timeout=args.timeout)
            (output/f'{name}.log').write_text(result.stdout)
            (output/f'{name}.stderr.log').write_text(result.stderr)
            if result.returncode:
                raise RuntimeError(f'exit {result.returncode}: {result.stderr[-2000:]}')
            if program.parent.name == 'demo':
                ref = refs/f'{name}.log'
                if args.generate_reference:
                    ref.write_text(result.stdout)
                elif not ref.exists():
                    raise RuntimeError('Missing Firedrake regression reference')
                elif not matches(result.stdout, ref.read_text()):
                    raise RuntimeError('Numerical regression or classification differs from reference')
            print(f'PASS {program.relative_to(ROOT)}',flush=True)
        except (RuntimeError, subprocess.TimeoutExpired) as error:
            failures.append(name)
            print(f'FAIL {name}: {error}',flush=True)
    print(f'{len(programs)-len(failures)}/{len(programs)} programs passed',flush=True)
    return int(bool(failures))


if __name__ == '__main__':
    sys.exit(main())
