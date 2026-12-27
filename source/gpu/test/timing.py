# Compares the speed of the CPU and GPU versions of QPAD. Only needs python3.
#
#   python3 timing.py --cpu path/build_cpu/qpad.e --gpu path/build_gpu/qpad.e --cores 6
#
# Every case is run with two different numbers of 3D steps, and the difference gives the
# time per step. This leaves out startup and output. The CPU version is run on one core,
# and on all the cores with one pipeline stage per core, which is its best case.
# The GPU version runs with one process per GPU. For several GPUs, use for example
# --gpus 1,2,4,8. Several GPU versions can be compared by giving more than one executable:
#
#   python3 timing.py --gpu build_gpu/qpad.e build_cuda/qpad.e
#
# On a cluster, run this inside a job; --mpirun srun uses srun.
import argparse, json, os, re, shutil, subprocess, sys, time

here = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument('--cpu', help='qpad.e of the CPU version')
ap.add_argument('--gpu', nargs='+', default=[], help='qpad.e of one or more GPU versions')
ap.add_argument('--cores', type=int, default=max(1, (os.cpu_count() or 2)//2),
                help='number of CPU cores (default: half of the hardware threads)')
ap.add_argument('--gpus', default='1', help='numbers of GPUs to try, such as 1,2,4')
ap.add_argument('--cases', default='small,medium', help='small, medium, large')
ap.add_argument('--steps', type=int, default=4, help='3D steps that are timed')
ap.add_argument('--profile', action='store_true', help='also time the GPU kernels')
ap.add_argument('--mpirun', default='mpirun', help='command, with options')
ap.add_argument('--dir', default='timing_runs')
a = ap.parse_args()
if not (a.cpu or a.gpu): ap.error('give --cpu, --gpu or both')

#          nr   nz  modes ppc_r theta
CASES = {'small':  (128, 192, 1, 4, 16),
         'medium': (256, 384, 1, 4, 32),
         'large':  (512, 384, 2, 8, 32)}

def run(exe, name, algorithm, case, stages, steps, timing=False):
    nr, nz, modes, ppc, nth = CASES[case]
    d = json.load(open(os.path.join(here, 'qpinput.json')))
    s = d['simulation']
    s.update(algorithm=algorithm, nodes=[1, stages], grid=[nr, nz], max_mode=modes,
             length=(steps + 0.05)*s['dz'], if_timing=timing)
    for b in d['beam']: b['diag'] = []
    for p in d['species']:
        p.update(ppc=[ppc, p['ppc'][1]], num_theta=nth, diag=[])
    # QPAD needs at least one output; this one is only written at step 0
    d['field']['diag'] = [{'name': ['ez_cyl_m'], 'ndump': 100000}]
    path = os.path.join(a.dir, f'{case}_{name}_{steps}')
    shutil.rmtree(path, ignore_errors=True)
    os.makedirs(path)
    json.dump(d, open(os.path.join(path, 'qpinput.json'), 'w'), indent=1)
    env = dict(os.environ, OMP_NUM_THREADS='1')
    t = time.time()
    r = subprocess.run(a.mpirun.split() + ['-n', str(stages), os.path.abspath(exe)],
                       cwd=path, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    t = time.time() - t
    log = r.stdout.decode(errors='replace')
    open(os.path.join(path, 'log'), 'w').write(log)
    if r.returncode != 0 or len(re.findall(r'3D step =', log)) < steps:
        sys.exit(f'Run failed, see {path}/log')
    if algorithm == 'gpu' and 'without a GPU backend' in log:
        print('  NOTE: this executable has no GPU support, so this is a CPU time')
    return t, path

def per_step(*args):
    n = a.steps
    return (run(*args, 1 + n)[0] - run(*args, 1)[0])/n

for case in a.cases.split(','):
    nr, nz, modes, ppc, nth = CASES[case]
    q = json.load(open(os.path.join(here, 'qpinput.json')))['species'][0]['ppc'][1]
    print(f'{case}: grid {nr} x {nz}, modes 0-{modes}, '
          f'{nr*ppc*q*nth:,} plasma particles per slice', flush=True)
    t = {}
    if a.cpu:
        t['CPU, 1 core'] = per_step(a.cpu, 'cpu1', 'standard', case, 1)
        print(f"  CPU, 1 core      {t['CPU, 1 core']:9.3f} s per 3D step", flush=True)
        if a.cores > 1:
            k = f'CPU, {a.cores} cores'
            t[k] = per_step(a.cpu, f'cpu{a.cores}', 'standard', case, a.cores)
            print(f'  {k:<16} {t[k]:9.3f} s per 3D step', flush=True)
    base = {}   # time of the first GPU version, to compare the others with it
    for exe in a.gpu:
        first = None
        # versions are told apart by the name of their directory
        ver = os.path.basename(os.path.dirname(os.path.abspath(exe)))
        if len(a.gpu) > 1: print(f'  {ver}', flush=True)
        for n in [int(x) for x in a.gpus.split(',')]:
            if nz % n:
                print(f'  {n} GPUs: skipped, {nz} slices cannot be divided evenly')
                continue
            g = per_step(exe, f'{ver}_gpu{n}', 'gpu', case, n)
            label = 'GPU' if n == 1 else f'{n} GPUs'
            print(f'  {label:<16} {g:9.3f} s per 3D step', flush=True)
            for k, v in t.items():
                print(f'    speedup over {k}: {v/g:.1f}x', flush=True)
            if n in base: print(f'    speedup over {base[n][0]}: {base[n][1]/g:.2f}x', flush=True)
            else: base[n] = (ver, g)
            if first: print(f'    speedup over {first[0]} GPU(s): {first[1]/g:.2f}x', flush=True)
            else: first = (n, g)
        if a.profile:
            path = run(exe, f'{ver}_prof', 'gpu', case, 1, 1 + a.steps, True)[1]
            print(f'    kernel times are in {path}/TIMING')
