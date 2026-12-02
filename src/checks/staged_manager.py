"""Short staged/single integration checks; all products use temporary folders."""
from pathlib import Path
import json
import math
import os
import re
import statistics
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
BASE = (ROOT / 'example/parameters.quickstart').read_text()
PROFILE = ROOT / 'profiles/ddt_cases/wdprofile_ddt_2013_n100.dat'
rows = [list(map(float, line.split())) for line in PROFILE.read_text().splitlines()[1:] if line.strip()]
AGE = statistics.median(row[2] / row[5] for row in rows if row[5] > 1e6)
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')


def assignments(path):
    return {k.strip(): v.strip() for line in path.read_text().splitlines()
            if '=' in line for k, v in [line.split('=', 1)]}


def run(tmp, name, overrides, succeeds=True, tabs=False):
    path = tmp / (name + '.parameters')
    (tmp/name).mkdir()
    values = dict(profile_name='"profiles/ddt_cases/wdprofile_ddt_2013_n100.dat"',
        comp_profile_name='"profiles/ddt_cases/wdcomp_ddt_2013_n100.dat"',
        outdir='"'+str(tmp/name)+'"', staged_workdir='"'+str(tmp/name)+'"',
        csm='"active"', mass_scheme='"constant_mass_loss"', simulation_mode='"staged_pipeline"',
        imax='64', csm_extension_zones='24', csm_blend_zones='0',
        csm_temperature_k='1000', csm_mdot_msun_per_yr='5d-4', csm_wind_velocity_kms='100',
        csm_outer_radius_cm='1d16', initial_model_age_s='0', staged_n_shells='1',
        staged_shell_inner_radii_cm='4.03d13', staged_shell_widths_cm='9.96d15',
        staged_equal_arrival_time='0', tend='200', output_mode='0',
        dtout='20', dtout_mid='20', dtout_fast='20',
        dtout_scalar='20', dtout_scalar_mid='20', dtout_scalar_fast='20')
    values.update(overrides)
    text = BASE
    for key, value in values.items():
        spacing = '\t ' if tabs and key in ('simulation_mode','staged_workdir','imax','tend') else ' '
        line = key + spacing + '= ' + str(value)
        text, count = re.subn(r'^'+re.escape(key)+r'\s*=.*$', lambda _: line, text, flags=re.M)
        if not count:
            text += '\n' + line + '\n'
    path.write_text(text)
    result = subprocess.run([str(ROOT/'snec')], cwd=ROOT,
        env=dict(ENV, SNEC_PARAMETER_FILE=str(path)), stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, text=True, timeout=120)
    assert (result.returncode == 0) == succeeds, name + ':\n' + result.stdout[-4000:]
    return tmp/name, result.stdout


with tempfile.TemporaryDirectory(prefix='strata staged checks ') as directory:
    tmp = Path(directory)
    single, _ = run(tmp, 'single', dict(simulation_mode='"single"', initial_model_age_s=str(AGE)))
    boundary = assignments(single/'generated_csm/boundary_diagnostics.txt')
    assert float(boundary['attachment_radius_cm']) == 4e13
    assert float(boundary['outer_radius_cm']) == 1e16
    data = [list(map(float, l.split())) for l in (single/'lum_observed.dat').read_text().splitlines() if l.strip()]
    assert math.isclose(data[-1][0], 200, rel_tol=1e-10)
    print('PASS: single mode retains its elapsed tend and starting-surface attachment')

    delayed, _ = run(tmp, 'delayed', dict(tend='5000'), tabs=True)
    manifest = json.loads((delayed/'final/manifest.json').read_text())
    assert len(manifest['stages']) == 2
    assert math.isclose(manifest['initial_age_s'], AGE, rel_tol=1e-12)
    assert math.isclose(manifest['duration_s'], 5000, rel_tol=1e-10)
    assert math.isclose(manifest['final_day']*86400, AGE+5000, rel_tol=1e-12)
    print('PASS: staged prelude, tabbed keys and common tend across both segments')

    multiple, _ = run(tmp, 'multiple', dict(mass_scheme='"constant_density"', staged_n_shells='2',
        staged_shell_inner_radii_cm='4.03d13,4.135d13', staged_shell_widths_cm='1d12,1d12',
        staged_shell_masses_msun='5d-5,5d-5', tend='5000'))
    manifest = json.loads((multiple/'final/manifest.json').read_text())
    assert len(manifest['stages']) == 3 and manifest['n_shells'] == 2
    assert math.isclose(manifest['duration_s'], 5000, rel_tol=1e-10)
    assert manifest['shells'][1]['encounter_time_day'] > manifest['shells'][0]['encounter_time_day']
    print('PASS: free expansion and both shell encounters retain live handoffs')

    for tag, value in [('zero','0'),('negative','-1'),('nonfinite','NaN')]:
        _, log = run(tmp, tag, dict(tend=value), succeeds=False)
        message = 'Non-finite staged real parameter' if tag == 'nonfinite' else 'tend must be finite and > 0'
        assert message in log, tag + ':\n' + log[-2000:]
    for tag, radius in [('surface','4d13'),('inside','3d13')]:
        _, log = run(tmp, tag, dict(staged_shell_inner_radii_cm=radius), succeeds=False)
        assert 'First shell radius must exceed the starting ejecta radius' in log
    print('PASS: invalid duration and staged shells at/inside the input surface rejected')
