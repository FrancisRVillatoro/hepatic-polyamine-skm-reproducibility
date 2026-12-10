#!/usr/bin/env python3
"""Static integrity checks for the v1.0.2 code-and-data release object."""
from pathlib import Path
import hashlib
import sys

ROOT = Path(__file__).resolve().parent.parent
SKIP = {'.git', 'build'}
forbidden = {'.tex', '.pdf', '.bib', '.doc', '.docx'}
bad = [p.relative_to(ROOT) for p in ROOT.rglob('*')
       if p.is_file() and p.suffix.lower() in forbidden
       and not SKIP.intersection(p.relative_to(ROOT).parts)]
if bad:
    print('ERROR: manuscript/submission-like files found:')
    for p in bad: print(' ', p)
    sys.exit(1)

expected = [
    'code/BIOMD0000000190_url.xml','code/BIOMD0000000674_url.xml','code/BIOMD0000000450_url.xml',
    'requirements-lock.txt','.zenodo.json','CITATION.cff',
    'V1_0_1_ADDITIONS_MANIFEST.tsv','SHA256SUMS_v1.0.1.txt',
    'V1_0_2_ADDITIONS_MANIFEST.tsv','SHA256SUMS_v1.0.2.txt',
    'code/compatibility_spectral_projection.py','code/cusp_nondegeneracy_check.py','code/mu_inf_precision_audit.py',
    'code/native_meal_cycle_control.py','code/reproduce_v10_2_audits.py',
    'data/compatibility_spectral_projection_tail.csv','data/compatibility_spectral_projection_summary.json',
    'data/cusp_nondegeneracy_check.json','data/mu_inf_precision_estimates_v10_2.csv',
    'data/mu_inf_precision_summary_v10_2.json','data/native_meal_cycle_day26_keypoints.csv',
    'data/native_meal_cycle_summary_v10_2.json',
    'code/fold_zero_simplicity_audit.py','code/high_sam_tail_sign_audit.py','code/double_coordinate_sign_sweep.py',
    'code/cusp_robustness_audit.py','code/m0_null_control_audit.py','code/ensemble_specification_audit.py',
    'code/figure_data.py','code/prepare_figure_inputs.py','code/make_bmb_figures.py',
    'code/make_fig1_network.py','code/factorial_interactions.py','code/run_v1_0_2_audits.py',
    'data/fold_zero_simplicity_audit.json','data/tail_sign_audit_summary.json','data/cusp_robustness_summary.json',
    'data/m0_null_control_summary.json','data/ensemble_sampling_specification.csv',
    'data/CANONICAL_INPUTS.json','data/DERIVED_INPUTS.json','data/FIGURE_PROVENANCE.json',
    'data/ARTICLE_FIGURE_MAP.json']
missing = [x for x in expected if not (ROOT/x).is_file()]
if missing:
    print('ERROR: missing required release files:',*missing,sep='\n  '); sys.exit(1)
version=(ROOT/'VERSION').read_text(encoding='utf-8').strip()
if version!='1.0.2': print('ERROR: VERSION is',version,'expected 1.0.2'); sys.exit(1)
def entries(manifest):
    out={}
    for line in (ROOT/manifest).read_text(encoding='utf-8').splitlines():
        if line.strip():
            h,name=line.split(None,1); out[name.strip().removeprefix('./')]=h
    return out
# A later manifest supersedes an earlier one for files updated in the later release.
latest=entries('SHA256SUMS_v1.0.2.txt')
earlier={k:v for k,v in entries('SHA256SUMS_v1.0.1.txt').items() if k not in latest}
errors=[]
for rel,h in {**earlier,**latest}.items():
    p=ROOT/rel
    if not p.is_file(): errors.append(f'missing {rel}'); continue
    if hashlib.sha256(p.read_bytes()).hexdigest()!=h: errors.append(f'checksum mismatch {rel}')
if errors: print('ERROR:',*errors,sep='\n  '); sys.exit(1)
print('release verification OK')
print('version:',version)
print('SHA256SUMS_v1.0.2.txt:',len(latest),'checksummed files')
print('SHA256SUMS_v1.0.1.txt:',len(earlier),'checksummed files not updated in v1.0.2')
print('python files:',len(list((ROOT/'code').glob('*.py'))))
print('SBML files:',len(list((ROOT/'code').glob('*.xml'))))
print('CSV files:',len(list((ROOT/'data').glob('*.csv'))))
print('JSON data files:',len(list((ROOT/'data').glob('*.json'))))
print('manuscript/submission files: 0')
