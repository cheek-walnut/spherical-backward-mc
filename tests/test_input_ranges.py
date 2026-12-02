"""Inputs outside the modelled atmosphere or outside physical ranges are errors, not silent radiances."""
import dataclasses
import json
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import TREE

from gmc.scene import line_of_sight

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('z_obs, ok', [(0.0, True), (80.0, True), (-1.0, False), (100.0, False)])
def test_observer_must_be_inside_the_atmosphere(opt, z_obs, ok):
    assert opt.z[0] == 0.0 and opt.z[-1] == 80.0
    if ok:
        line_of_sight(opt, 93, z_obs=z_obs)
    else:
        with pytest.raises(ValueError, match='E_OBSERVER'):
            line_of_sight(opt, 93, z_obs=z_obs)


@pytest.mark.parametrize('field, value', [('albedo', -0.5), ('albedo', 1.5), ('depol', 1.2)])
def test_surface_and_depolarisation_ranges(opt, field, value):
    with pytest.raises(ValueError, match='E_OPTICS'):
        dataclasses.replace(opt, **{field: value})


def test_scattering_above_extinction_is_rejected(opt):
    with pytest.raises(ValueError, match='E_OPTICS'):
        dataclasses.replace(opt, ext=0.5 * opt.sca_total)


def test_state_without_allocation_rows_is_an_error(tmp_path):
    export = tmp_path / 'optics.json'
    export.write_text(json.dumps({'states': {'not_in_states_csv': {'weights': [[0.0, 1.0]], 'solar': [1.0]}}}))
    r = subprocess.run([sys.executable, '-B', str(ROOT / 'bin' / 'state_case.py'), '--state', 'not_in_states_csv',
                        '--tree', str(TREE), '--export', str(export), '--sza', '93', '--view', '20.25', '0.5',
                        '--out', str(tmp_path / 'out')], capture_output=True, text=True)
    assert r.returncode != 0 and 'E_STATE' in r.stderr
