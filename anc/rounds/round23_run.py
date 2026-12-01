"""Build both five-type proof checkers locally, run them sequentially, and remove binaries."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent


def run():
    with tempfile.TemporaryDirectory(prefix='.round23-',dir=ROOT) as build:
        env={**os.environ,'TMPDIR':build}
        for name,helper in (('enum','bounds'),('replay','replay_bounds')):
            binary=Path(build)/name
            subprocess.run(['clang++','-std=c++17','-O2','-DTYPES=5',
                            str(ROOT/f'round23_{name}.cpp'),'-o',str(binary)],
                           check=True,timeout=45,env=env)
            for mode in ('strip','point'):
                scores=subprocess.check_output([sys.executable,'-B',
                                                str(ROOT/f'round23_{helper}.py'),mode],timeout=10)
                print(name,mode,flush=True)
                subprocess.run([str(binary)],input=scores,check=True,timeout=540,env=env)
    subprocess.run([sys.executable,'-B',str(ROOT/'round23_model.py')],check=True,timeout=20)


if __name__=='__main__':
    run()
