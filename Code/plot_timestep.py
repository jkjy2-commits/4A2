"""
Number-of-timesteps study (fixed mesh).

Usage (in the case directory, next to input_bump.txt and geom_bump.txt):
    python3 plot_timestep.py generate_steps
    nohup python3 mesh_study.py run_steps > run_steps.log 2>&1 &
    python3 mesh_study.py plot_steps
"""

import sys, shutil, subprocess
import matplotlib.pyplot as plt
from routines import read_conv

BASE = 'bump'
SOLVER = '../Code/solver.x'
# Name of the numeric convergence file the solver writes. CHECK plot_conv.py
# for the real pattern; {name} is replaced by the casename.
CONV_PATTERN = 'conv_{name}.csv'

# --- Number-of-timesteps study (fixed mesh) ---
STEPS_NI = 53                        # mesh for the study (matches input file)
STEPS_LIST = [2500, 5000, 10000]     # 3 cases: edit as needed
STEPS_TIMES_FILE = 'times_steps.txt'


def steps_name(n):
    return f'{BASE}_ni{STEPS_NI}_n{n}'


def generate_steps():
    with open(f'input_{BASE}.txt') as f:
        lines = f.read().splitlines()
    ni0, nj0 = [int(x) for x in lines[4].split()]
    # keep cell aspect ratio: scale nj with ni, rounded to 4k+1
    nj = int(round((nj0 - 1) * (STEPS_NI - 1) / (ni0 - 1) / 4)) * 4 + 1
    for n in STEPS_LIST:
        name = steps_name(n)
        new = lines.copy()
        new[0] = name                        # casename
        new[3] = str(n)                      # nsteps
        new[4] = f'{STEPS_NI} {nj}'          # ni nj
        with open(f'input_{name}.txt', 'w') as f:
            f.write('\n'.join(new) + '\n')
        shutil.copy(f'geom_{BASE}.txt', f'geom_{name}.txt')
        print(f'{name}: nsteps={n}, mesh {STEPS_NI} x {nj}')


def run_steps():
    # Linux only: "resource" is not available on Windows
    import resource
    open(STEPS_TIMES_FILE, 'w').close()      # start a fresh times file
    for n in STEPS_LIST:
        name = steps_name(n)
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        with open(f'input_{name}.txt') as fin, \
             open(f'screen_{name}.txt', 'w') as fout:
            subprocess.run([SOLVER], stdin=fin, stdout=fout)
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu = ((after.ru_utime - before.ru_utime)
               + (after.ru_stime - before.ru_stime))
        print(f'nsteps={n}  cpu={cpu:.2f} s', flush=True)
        with open(STEPS_TIMES_FILE, 'a') as f:
            f.write(f'{n} {cpu:.3f}\n')


def plot_steps():
    # --- Convergence history for each case ---
    fig, ax = plt.subplots(figsize=(9.6, 7.2))
    final = []
    for n in STEPS_LIST:
        l = read_conv(CONV_PATTERN.format(name=steps_name(n)))
        ax.semilogy(l['nstep'], l['dro_avg'], label=f'nsteps = {n}')
        d = l['dro_avg']
        late = d[int(0.8 * len(d)):]         # last 20 % of the run
        drift = (late.max() - late.min()) / late.mean()
        final.append(d[-1])
        print(f'nsteps={n:6d}  dro_avg={d[-1]:.3e}  drift(last 20%)={drift:.1e}')
    ax.set_xlabel('Step')
    ax.set_ylabel('Average residual density error')
    ax.grid(True, which='both', alpha=0.3)
    ax.legend()
    fig.savefig('steps_convergence_history.png', dpi=300, bbox_inches='tight')

    # --- Final error vs number of steps ---
    fig, ax = plt.subplots(figsize=(9.6, 7.2))
    ax.loglog(STEPS_LIST, final, 'o-', ms=4)
    ax.set_xlabel('Number of timesteps')
    ax.set_ylabel('Final average residual density error')
    ax.grid(True, which='both', alpha=0.3)
    fig.savefig('steps_final_error.png', dpi=300, bbox_inches='tight')

    # --- Run time vs number of steps (only if times file exists) ---
    try:
        import numpy as np
        data = np.loadtxt(STEPS_TIMES_FILE, ndmin=2)
        fig, ax = plt.subplots(figsize=(9.6, 7.2))
        ax.loglog(data[:, 0], data[:, 1], 'o-', ms=4)
        ax.set_xlabel('Number of timesteps')
        ax.set_ylabel('Run time / seconds')
        ax.grid(True, which='both', alpha=0.3)
        fig.savefig('steps_run_time.png', dpi=300, bbox_inches='tight')
    except OSError:
        print(f'{STEPS_TIMES_FILE} not found, skipping run-time plot')

    plt.show()


if __name__ == '__main__':
    {'generate_steps': generate_steps,
     'run_steps': run_steps,
     'plot_steps': plot_steps}[sys.argv[1]]()
