#!/usr/bin/env python3
"""Run the v1.0.2 final-audit scripts and the figure pipeline, unchanged, in the
working layout in which they were written, and compare their outputs with the
archived outputs in data/.

Several v1.0.2 scripts read their inputs from working folders that are not part
of the repository layout (inputs/, outputs/, release_code/, an extracted v1.0.0
release, or a figure input root that holds CANONICAL_INPUTS.json). For each task
this runner builds that folder under build/v1.0.2_audits/ from the files of the
repository, checks the SHA256 of every staged input, runs the script there with
the current Python interpreter, and reports how its outputs compare with the
archived ones. Archived files in data/ are never written.

Usage (from the repository root):
    python code/run_v1_0_2_audits.py --dry-run         stage all tasks and check inputs only
    python code/run_v1_0_2_audits.py figures cusp      run selected tasks
    python code/run_v1_0_2_audits.py all               run every task

Tasks: figures, ensemble, cusp, fold_zero, m0, double, high_sam. The figure task
also draws the network schematic and assembles the figure files with the numbering
of the revised article (see data/ARTICLE_FIGURE_MAP.json). When both double and
high_sam have run, data/tail_sign_audit_summary.json is rebuilt from their outputs
and compared. The high_sam task works with 80 significant digits and is by far the
slowest.

Byte identity of PDF figures requires the library versions of requirements-lock.txt
and the same fonts; numerical outputs are compared value by value.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CODE = ROOT / 'code'
DATA = ROOT / 'data'
SBML = ['BIOMD0000000674_url.xml', 'BIOMD0000000450_url.xml']
V100 = 'release/hepatic-polyamine-skm-reproducibility-v1.0.0'

# For each task: script to stage, other staged files (stage path -> repository path),
# folders the script expects to exist, and outputs (stage path -> archived path).
TASKS = {
    'ensemble': {
        'script': ('ensemble_specification_audit.py', 'code/ensemble_specification_audit.py'),
        'files': {f'{V100}/code/skm_BIOMD0000000190.py': 'code/skm_BIOMD0000000190.py',
                  f'{V100}/code/directional_skm_closure.py': 'code/directional_skm_closure.py',
                  f'{V100}/data/skm_exact_elasticities.csv': 'data/skm_exact_elasticities.csv',
                  f'{V100}/data/skm_robustness.csv': 'data/skm_robustness.csv',
                  f'{V100}/data/directional_skm_robustness.csv': 'data/directional_skm_robustness.csv'},
        'dirs': [],
        'outputs': {'ensemble_sampling_specification.csv': 'data/ensemble_sampling_specification.csv'},
    },
    'cusp': {
        'script': ('cusp_robustness_audit.py', 'code/cusp_robustness_audit.py'),
        'files': {'inputs/rho_branch.csv': 'data/rho_branch.csv',
                  'inputs/rho0_cusp_q3n3.csv': 'data/rho0_cusp_q3n3.csv'},
        'dirs': [],
        'outputs': {f'outputs/{n}': f'data/{n}' for n in [
            'cusp_derivative_step_sweep.csv', 'cusp_unfolding_step_sweep.csv',
            'released_point_residuals.csv', 'cusp_interpolant_sensitivity.csv',
            'cusp_robustness_summary.json']},
    },
    'fold_zero': {
        'script': ('code/fold_zero_simplicity_audit.py', 'code/fold_zero_simplicity_audit.py'),
        'files': {'code/step3_core.py': 'code/step3_core.py',
                  **{f'code/{s}': f'code/{s}' for s in SBML},
                  'data/rho_branch.csv': 'data/rho_branch.csv',
                  'data/palc47_folds.csv': 'data/palc47_folds.csv'},
        'dirs': [],
        'outputs': {f'data/{n}': f'data/{n}' for n in [
            'fold_zero_simplicity_audit.csv', 'fold_zero_simplicity_audit.json']},
    },
    'm0': {
        'script': ('code/m0_null_control_audit.py', 'code/m0_null_control_audit.py'),
        'files': {'code/step3_core.py': 'code/step3_core.py',
                  **{f'code/{s}': f'code/{s}' for s in SBML}},
        'dirs': ['data'],
        'outputs': {f'data/{n}': f'data/{n}' for n in [
            'm0_null_control_folds.csv', 'm0_null_control_a3p36.csv',
            'm0_null_control_summary.json']},
    },
    'double': {
        'script': ('double_coordinate_sign_sweep.py', 'code/double_coordinate_sign_sweep.py'),
        'files': {'release_code/step3_core.py': 'code/step3_core.py',
                  'release_code/substrate_input_core.py': 'code/substrate_input_core.py',
                  **{f'release_code/{s}': f'code/{s}' for s in SBML},
                  'inputs/methionine_palc_physiological_fullstate.csv':
                      'data/methionine_palc_physiological_fullstate.csv'},
        'dirs': [],
        'outputs': {'double_h_sweep.csv': 'data/double_h_sweep.csv',
                    'double_coordinate_basis_sweep.csv': 'data/double_coordinate_basis_sweep.csv'},
    },
    'high_sam': {
        'script': ('high_sam_tail_sign_audit.py', 'code/high_sam_tail_sign_audit.py'),
        'files': {**{f'inputs/{s}': f'code/{s}' for s in SBML},
                  'inputs/methionine_palc_physiological_fullstate.csv':
                      'data/methionine_palc_physiological_fullstate.csv'},
        'dirs': [],
        'outputs': {},
    },
}
ORDER = ['figures', 'ensemble', 'cusp', 'fold_zero', 'm0', 'double', 'high_sam']


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def show(path: Path) -> str:
    """Path relative to the repository root when possible, absolute otherwise."""
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def copy(src: Path, dst: Path) -> None:
    if not src.is_file():
        raise FileNotFoundError(f'missing repository file: {src.relative_to(ROOT)}')
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dst)
    if sha256(src) != sha256(dst):
        raise IOError(f'copy mismatch: {dst}')


def run(cmd: list, cwd: Path, log: Path) -> None:
    print('  running:', ' '.join(str(c) for c in cmd), flush=True)
    t0 = time.time()
    with log.open('w') as fh:
        proc = subprocess.run([str(c) for c in cmd], cwd=cwd, stdout=fh, stderr=subprocess.STDOUT)
    print(f'  finished in {time.time() - t0:.1f} s (log: {show(log)})', flush=True)
    if proc.returncode != 0:
        raise RuntimeError(f'command failed with exit code {proc.returncode}; see {log}')


def _numbers(obj, path=''):
    """Flatten a JSON object into {path: value}."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            out.update(_numbers(v, f'{path}/{k}'))
        return out
    if isinstance(obj, list):
        out = {}
        for i, v in enumerate(obj):
            out.update(_numbers(v, f'{path}[{i}]'))
        return out
    return {path: obj}


def _diff_values(a: dict, b: dict) -> str:
    keys = set(a) | set(b)
    missing = sorted(k for k in keys if k not in a or k not in b)
    abs_d = rel_d = 0.0
    other = []
    for k in keys - set(missing):
        x, y = a[k], b[k]
        if isinstance(x, bool) or isinstance(y, bool) or not isinstance(x, (int, float)) \
                or not isinstance(y, (int, float)):
            if x != y:
                other.append(k)
            continue
        if math.isnan(x) and math.isnan(y):
            continue
        d = abs(x - y)
        abs_d = max(abs_d, d)
        if d:
            rel_d = max(rel_d, d / max(abs(x), abs(y)))
    msg = f'max abs diff {abs_d:.3g}, max rel diff {rel_d:.3g}'
    if other:
        msg += f'; {len(other)} non-numeric differences (e.g. {other[0]})'
    if missing:
        msg += f'; {len(missing)} entries present in only one file (e.g. {missing[0]})'
    return msg


def compare(new: Path, old: Path) -> str:
    if not new.is_file():
        return 'NOT PRODUCED'
    if new.read_bytes() == old.read_bytes():
        return 'identical'
    if old.suffix == '.json':
        return 'differs: ' + _diff_values(_numbers(json.loads(new.read_text())),
                                          _numbers(json.loads(old.read_text())))
    if old.suffix == '.csv':
        import pandas as pd
        a = pd.read_csv(new, float_precision='round_trip')
        b = pd.read_csv(old, float_precision='round_trip')
        if list(a.columns) != list(b.columns) or a.shape != b.shape:
            return f'differs in layout: {a.shape} {list(a.columns)[:4]} vs {b.shape} {list(b.columns)[:4]}'
        av = {f'{c}[{i}]': v for c in a.columns for i, v in enumerate(a[c].tolist())}
        bv = {f'{c}[{i}]': v for c in b.columns for i, v in enumerate(b[c].tolist())}
        return 'differs: ' + _diff_values(av, bv)
    return 'differs'


def stage_task(name: str, work: Path) -> Path:
    spec = TASKS[name]
    stage = work / name
    if stage.exists():
        shutil.rmtree(stage)
    script_rel, script_src = spec['script']
    copy(ROOT / script_src, stage / script_rel)
    for dst, src in spec['files'].items():
        copy(ROOT / src, stage / dst)
    for d in spec['dirs']:
        (stage / d).mkdir(parents=True, exist_ok=True)
    n = 1 + len(spec['files'])
    print(f'  staged {n} files in {show(stage)}; every copy matches its repository source')
    return stage


def run_task(name: str, work: Path, dry: bool) -> None:
    print(f'[{name}]', flush=True)
    stage = stage_task(name, work)
    if dry:
        return
    run([sys.executable, stage / TASKS[name]['script'][0]], stage, stage / 'run.log')
    for new, old in TASKS[name]['outputs'].items():
        print(f'  {old}: {compare(stage / new, ROOT / old)}')


def stage_figures(work: Path) -> Path:
    stage = work / 'figures'
    if stage.exists():
        shutil.rmtree(stage)
    inputs = stage / 'inputs'
    canonical = json.loads((DATA / 'CANONICAL_INPUTS.json').read_text())
    derived = json.loads((DATA / 'DERIVED_INPUTS.json').read_text())
    copy(DATA / 'CANONICAL_INPUTS.json', inputs / 'CANONICAL_INPUTS.json')
    copy(DATA / 'DERIVED_INPUTS.json', inputs / 'DERIVED_INPUTS.json')
    copy(CODE / 'prepare_figure_inputs.py', inputs / 'prepare_figure_inputs.py')
    copy(CODE / 'figure_data.py', inputs / 'figure_data.py')
    for rel, entry in canonical['files'].items():
        src = ROOT / (rel.replace('source_code/', 'code/', 1) if rel.startswith('source_code/') else rel)
        copy(src, inputs / rel)
        if sha256(inputs / rel) != entry['sha256']:
            raise ValueError(f'{rel}: SHA256 differs from CANONICAL_INPUTS.json')
    if sha256(inputs / 'prepare_figure_inputs.py') != derived['producer_sha256']:
        raise ValueError('prepare_figure_inputs.py differs from the producer recorded in DERIVED_INPUTS.json')
    print(f'  staged {len(canonical["files"]) + 4} files in {show(inputs)}; '
          f'all {len(canonical["files"])} canonical inputs and the producer match their recorded SHA256')
    return stage


def run_figures(work: Path, dry: bool) -> None:
    print('[figures]', flush=True)
    stage = stage_figures(work)
    if dry:
        return
    inputs, output = stage / 'inputs', stage / 'output'
    run([sys.executable, inputs / 'prepare_figure_inputs.py', '--input-root', inputs],
        stage, stage / 'prepare.log')
    old = json.loads((DATA / 'DERIVED_INPUTS.json').read_text())['files']
    new = json.loads((inputs / 'DERIVED_INPUTS.json').read_text())['files']
    for rel, entry in old.items():
        status = 'identical' if new.get(rel, {}).get('sha256') == entry['sha256'] else 'differs'
        print(f'  {rel}: {status}')
    run([sys.executable, CODE / 'make_bmb_figures.py', '--input-root', inputs,
         '--output-dir', output / 'figures'], stage, stage / 'figures.log')
    old = {f['name']: f['sha256'] for f in json.loads((DATA / 'FIGURE_PROVENANCE.json').read_text())['figures']}
    new = {f['name']: f['sha256'] for f in json.loads((output / 'FIGURE_PROVENANCE.json').read_text())['figures']}
    same = [n for n in old if new.get(n) == old[n]]
    print(f'  generator output: {len(same)} of {len(old)} figures byte-identical to data/FIGURE_PROVENANCE.json'
          + ('' if len(same) == len(old) else ' (byte identity needs the locked library versions and fonts)'))
    article = stage / 'article_figures'
    article.mkdir()
    run([sys.executable, CODE / 'make_fig1_network.py', article / 'Fig1.pdf'], stage, stage / 'schematic.log')
    fmap = json.loads((DATA / 'ARTICLE_FIGURE_MAP.json').read_text())
    for item in fmap['figures']:
        if item['generator_output']:
            shutil.copyfile(output / 'figures' / item['generator_output'], article / item['article_file'])
    same = [i['article_file'] for i in fmap['figures'] if sha256(article / i['article_file']) == i['sha256']]
    print(f'  article figures assembled in {show(article)}: {len(same)} of '
          f'{len(fmap["figures"])} byte-identical to the files of the article (see the notes in '
          f'data/ARTICLE_FIGURE_MAP.json)')


def tail_summary(work: Path) -> None:
    """Rebuild data/tail_sign_audit_summary.json from the high_sam and double outputs."""
    hs, db = work / 'high_sam', work / 'double'
    txt, log, dbl = hs / 'multiprecision_tail_sign_result.txt', hs / 'run.log', db / 'double_sign_sweep_summary.json'
    if not (txt.is_file() and log.is_file() and dbl.is_file()):
        return
    print('[tail summary]')
    res = dict(line.split('=', 1) for line in txt.read_text().splitlines() if '=' in line)

    def num(s):
        s = s.strip().strip('()').replace(' ', '')
        return complex(s).real if 'j' in s else float(s)

    eigs = sorted(abs(complex(line.split(None, 1)[1].strip().strip('()').replace(' ', '')))
                  for line in log.read_text().splitlines() if line.startswith('eig_abs'))
    d = json.loads(dbl.read_text())
    lam = num(res['lambda'])
    rebuilt = {
        'mu': num(res['mu']),
        'SAM_archived_uM': d['SAM_uM_archived'],
        'SAM_multiprecision_equilibrium_uM': num(res['SAM']),
        'constrained_residual_inf': num(res['final_res']),
        'rightmost_physical_eigenvalue_per_h': lam,
        'eigenpair_residual_inf': num(res['eig_res_inf']),
        'next_eigenvalue_modulus_per_h': eigs[1],
        'spectral_separation_ratio': eigs[1] / abs(lam),
        'double_coordinate_choices': d['n_coordinate_choices'],
        'double_coordinate_negative': d['negative_choices'],
        'double_coordinate_min_per_h': d['min_rightmost_real_per_h'],
        'double_coordinate_max_per_h': d['max_rightmost_real_per_h'],
        'double_h_sweep_min_per_h': d['h_sweep_min'],
        'double_h_sweep_max_per_h': d['h_sweep_max'],
    }
    archived = json.loads((DATA / 'tail_sign_audit_summary.json').read_text())
    archived = {k: archived[k] for k in rebuilt}
    (work / 'tail_sign_audit_summary_rebuilt.json').write_text(json.dumps(rebuilt, indent=2) + '\n')
    print('  data/tail_sign_audit_summary.json (numerical entries): ' + _diff_values(rebuilt, archived))
    print(f'  sign of the rightmost physical eigenvalue: {"negative" if lam < 0 else "NOT negative"}')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('tasks', nargs='*', metavar='task',
                        help='tasks to run: ' + ', '.join(ORDER) + ', or all')
    parser.add_argument('--dry-run', action='store_true', help='stage the selected tasks (default: all) and check inputs only')
    parser.add_argument('--work-dir', type=Path, default=ROOT / 'build' / 'v1.0.2_audits')
    args = parser.parse_args()
    unknown = [t for t in args.tasks if t not in ORDER + ['all']]
    if unknown:
        parser.error('unknown task(s): ' + ', '.join(unknown) + '; choose from ' + ', '.join(ORDER) + ', or all')
    tasks = ORDER if (not args.tasks or 'all' in args.tasks) else [t for t in ORDER if t in args.tasks]
    if not args.tasks and not args.dry_run:
        parser.error('name the tasks to run (or "all"), or use --dry-run')
    work = args.work_dir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    print(f'Python {sys.version.split()[0]}; work directory {work}')
    for name in tasks:
        if name == 'figures':
            run_figures(work, args.dry_run)
        else:
            run_task(name, work, args.dry_run)
    if not args.dry_run:
        tail_summary(work)
    print('dry run complete: all staged inputs verified' if args.dry_run else 'done')


if __name__ == '__main__':
    main()
