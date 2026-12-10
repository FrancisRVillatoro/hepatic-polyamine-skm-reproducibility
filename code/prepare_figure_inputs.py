#!/usr/bin/env python3
"""Create explicitly DERIVED inputs; never edit the archived data/ files.

Fig1a: the release has no participation CSV for the 2006 model. Recompute this
small deterministic diagnostic from its audited SBML parser and vector field.
FigS6: derive exact step intervals from the archived schedule JSON, and merge
its independently recorded peak with the archived half-hour trajectory samples.
No dense time trace is manufactured, and no meal-cycle simulation is rerun.
"""
from __future__ import annotations
import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from figure_data import FigureInputs, sha256


def prepare(root: Path) -> dict:
    root = root.resolve()
    source = FigureInputs(root, require_derived=False)
    out = root / 'derived'
    out.mkdir(exist_ok=True)
    script = source.path('source_code/audit_BIOMD0000000190.py')
    spec = importlib.util.spec_from_file_location('archived_2006_audit', script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    model = module.SBMLModel(source.path('source_code/BIOMD0000000190_url.xml'))
    sol = solve_ivp(model.rhs, (0.0, 2.0e5), model.initial_state(),
                    method='BDF', rtol=1e-12, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    state = sol.y[:, -1]
    if not np.all(state > 0):
        raise ValueError('Nonpositive equilibrium in the 2006 diagnostic.')
    jac = module.jacobian_complex_step(model.rhs, state)
    jnorm = jac * state[None, :] / state[:, None]
    vals, vr = np.linalg.eig(jnorm)
    k = int(np.argmax(vals.real))
    val = vals[k]
    right = vr[:, k]
    leftvals, vl = np.linalg.eig(jnorm.T)
    left = vl[:, int(np.argmin(np.abs(leftvals - val)))].copy()
    left /= left @ right
    participation = np.abs(left * right)
    participation /= participation.sum()
    frame = pd.DataFrame({'state': model.state_names, 'equilibrium': state,
                          'participation': participation})
    frame.to_csv(out / 'skm_participation_2006.csv', index=False, float_format='%.17g')
    residual = float(np.max(np.abs(model.rhs(sol.t[-1], state))))
    if residual > 1e-10:
        raise ValueError(f'2006 equilibrium residual too large: {residual}')
    diagnostics = {'dominant_real_per_min': float(val.real),
                   'dominant_imag_abs_per_min': float(abs(val.imag)),
                   'max_abs_ode_residual': residual,
                   'participation_sum': float(participation.sum()),
                   'method': 'BDF from source SBML initial state; complex-step physical Jacobian; diagonal normalization; bilinear left/right participation',
                   'mc_rerun': False}
    (out / 'participation_diagnostic.json').write_text(json.dumps(diagnostics, indent=2)+'\n')

    summary = source.json('data/native_meal_cycle_summary_v10_2.json')
    schedule = summary['schedule']
    meals = [v for v in schedule.values() if isinstance(v, dict)]
    meals.sort(key=lambda x: x['hours'][0])
    intervals = []
    last = 0.0
    for item in meals:
        a, b = map(float, item['hours'])
        if not last <= a < b <= 24.0:
            raise ValueError('Invalid or overlapping meal schedule.')
        if last < a:
            intervals.append((last, a, schedule['fasting']))
        intervals.append((a, b, item['multiplier']))
        last = b
    if last < 24.0:
        intervals.append((last, 24.0, schedule['fasting']))
    schedule_df = pd.DataFrame(intervals, columns=['start_h', 'end_h', 'aa_input'])
    schedule_df.to_csv(out/'native_meal_intervals.csv', index=False, float_format='%.17g')
    key = source.csv('data/native_meal_cycle_day26_keypoints.csv', ('daytime_h', 'SAM_uM'))
    sam = key[['daytime_h', 'SAM_uM']].copy()
    sam['source'] = 'archived_keypoint'
    # Add only the separately archived peak: this is not an interpolation.
    peak_t, peak = summary['SAM_max_time_h'], summary['SAM_max_uM']
    if not np.any(np.isclose(sam.daytime_h, peak_t, atol=1e-12, rtol=0)):
        sam = pd.concat([sam, pd.DataFrame([{'daytime_h': peak_t, 'SAM_uM': peak,
                                              'source': 'archived_peak_summary'}])], ignore_index=True)
    sam = sam.sort_values('daytime_h', kind='stable').reset_index(drop=True)
    sam.to_csv(out/'native_meal_plot_samples.csv', index=False, float_format='%.17g')
    dependencies = ['source_code/audit_BIOMD0000000190.py',
                    'source_code/BIOMD0000000190_url.xml',
                    'data/native_meal_cycle_day26_keypoints.csv',
                    'data/native_meal_cycle_summary_v10_2.json']
    methods = {
        'skm_participation_2006.csv': 'deterministic recomputation from original SBML; full 11-state participation diagnostic; no Monte Carlo',
        'participation_diagnostic.json': 'diagnostics of the recomputation above',
        'native_meal_intervals.csv': 'piecewise-constant intervals copied algorithmically from archived schedule JSON; pointwise discontinuity values do not lengthen meals',
        'native_meal_plot_samples.csv': '49 archived half-hour SAM samples plus the separately archived maximum; sorted by time; no new integration or interpolation'}
    manifest = {'producer': Path(__file__).name, 'producer_sha256': sha256(Path(__file__)),
                'source_sha256': {p: source.entries[p]['sha256'] for p in dependencies},
                'files': {'derived/'+n: {'sha256': sha256(out/n), 'method': method}
                          for n, method in methods.items()}}
    (root/'DERIVED_INPUTS.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print(json.dumps(diagnostics, indent=2))
    print('Exact meal integral:', float(((schedule_df.end_h-schedule_df.start_h)*schedule_df.aa_input).sum()))
    print('SAM samples for FigS6:', len(sam))
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-root', type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    prepare(args.input_root)
