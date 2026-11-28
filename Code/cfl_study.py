"""
CFL study (fixed mesh, fixed number of steps).

Usage (in the case directory, next to input_bump.txt and geom_bump.txt):
    python3 cfl_study.py generate_cfl
    nohup python3 cfl_study.py run_cfl > run_cfl.log 2>&1 &
    python3 cfl_study.py plot_cfl
"""

import sys, shutil, subprocess
import numpy as np
import matplotlib.pyplot as plt
from routines import read_conv

BASE = 'bump'
SOLVER = '../Code/solver.x'
# Name of the numeric convergence file the solver writes. CHECK plot_conv.py
# for the real pattern; {name} is replaced by the casename.
CONV_PATTERN = 'conv_{name}.csv'

# --- CFL study (fixed mesh) ---
CFL_NI = 53                          # mesh for the study (matches input file)
CFL_LIST = [0.2, 0.4, 0.8]           # 3 cases: edit as needed (0.4 = baseline)
CFL_NSTEPS = 10000                   # same number of steps for every case
CFL_LINE = 2                         # 0-based line holding "CFL smoothing smoothing"
CFL_TIMES_FILE = 'times_cfl.txt'


def cfl_name(cfl):
    return f'{BASE}_ni{CFL_NI}_cfl{cfl:g}'.replace('.', 'p')


def generate_cfl():
    with open(f'input_{BASE}.txt') as f:
        lines = f.read().splitlines()
    ni0, nj0 = [int(x) for x in lines[4].split()]
    # keep cell aspect ratio: scale nj with ni, rounded to 4k+1
    nj = int(round((nj0 - 1) * (CFL_NI - 1) / (ni0 - 1) / 4)) * 4 + 1
    rest = lines[CFL_LINE].split()[1:]       # keep the other two values (0.3 0.0001)
    for cfl in CFL_LIST:
        name = cfl_name(cfl)
        new = lines.copy()
        new[0] = name                                    # casename
        new[CFL_LINE] = ' '.join([f'{cfl:f}'] + rest)    # CFL, then unchanged values
        new[3] = str(CFL_NSTEPS)                         # nsteps
        new[4] = f'{CFL_NI} {nj}'                        # ni nj
        with open(f'input_{name}.txt', 'w') as f:
            f.write('\n'.join(new) + '\n')
        shutil.copy(f'geom_{BASE}.txt', f'geom_{name}.txt')
        print(f'{name}: CFL={cfl:g}, nsteps={CFL_NSTEPS}, mesh {CFL_NI} x {nj}')


def run_cfl():
    # Linux only: "resource" is not available on Windows
    import resource
    open(CFL_TIMES_FILE, 'w').close()        # start a fresh times file
    for cfl in CFL_LIST:
        name = cfl_name(cfl)
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        with open(f'input_{name}.txt') as fin, \
             open(f'screen_{name}.txt', 'w') as fout:
            subprocess.run([SOLVER], stdin=fin, stdout=fout)
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu = ((after.ru_utime - before.ru_utime)
               + (after.ru_stime - before.ru_stime))
        print(f'CFL={cfl:g}  cpu={cpu:.2f} s', flush=True)
        with open(CFL_TIMES_FILE, 'a') as f:
            f.write(f'{cfl:g} {cpu:.3f}\n')


def plot_cfl():
    # --- Convergence history for each CFL ---
    fig, ax = plt.subplots(figsize=(9.6, 7.2))
    final = []
    for cfl in CFL_LIST:
        l = read_conv(CONV_PATTERN.format(name=cfl_name(cfl)))
        d = l['dro_avg']
        ax.semilogy(l['nstep'], d, label=f'CFL = {cfl:g}')
        late = d[int(0.8 * len(d)):]         # last 20 % of the run
        drift = (late.max() - late.min()) / late.mean()
        final.append(d[-1])
        print(f'CFL={cfl:g}  steps={int(l["nstep"][-1]):6d}  '
              f'dro_avg={d[-1]:.3e}  drift(last 20%)={drift:.1e}',
              '' if drift < 0.01 else '  <-- STILL CHANGING, add steps')
    ax.set_xlabel('Step')
    ax.set_ylabel('Average residual density error')
    ax.grid(True, which='both', alpha=0.3)
    ax.legend()
    fig.savefig('cfl_convergence_history.png', dpi=300, bbox_inches='tight')

    # --- Final error vs CFL ---
    fig, ax = plt.subplots(figsize=(9.6, 7.2))
    ax.loglog(CFL_LIST, final, 'o-', ms=4)
    ax.set_xlabel('CFL number')
    ax.set_ylabel('Final average residual density error')
    ax.grid(True, which='both', alpha=0.3)
    fig.savefig('cfl_final_error.png', dpi=300, bbox_inches='tight')

    # --- Run time vs CFL (only if times file exists) ---
    try:
        data = np.loadtxt(CFL_TIMES_FILE, ndmin=2)
        fig, ax = plt.subplots(figsize=(9.6, 7.2))
        ax.plot(data[:, 0], data[:, 1], 'o-', ms=4)
        ax.set_xlabel('CFL number')
        ax.set_ylabel('Run time / seconds')
        ax.grid(True, alpha=0.3)
        fig.savefig('cfl_run_time.png', dpi=300, bbox_inches='tight')
    except OSError:
        print(f'{CFL_TIMES_FILE} not found, skipping run-time plot')

    plt.show()


if __name__ == '__main__':
    {'generate_cfl': generate_cfl,
     'run_cfl': run_cfl,
     'plot_cfl': plot_cfl}[sys.argv[1]]()