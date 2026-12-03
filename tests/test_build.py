"""Guide cache keys, guide assembly and the sweep runner (bin/sweep.py)."""
import dataclasses
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from conftest import ALBEDO, TREE, WL

ROOT = Path(__file__).resolve().parents[1]


def _sweep():
    spec = importlib.util.spec_from_file_location('sweep', ROOT / 'bin' / 'sweep.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_key_tracks_optics_and_guide_kind(opt):
    """Changing optical inputs or projection count must select another cache file."""
    from gmc import build
    k = build.key(opt, 'first')
    assert k == build.key(opt, 'guided-1pass')
    assert k != build.key(opt, 'self')
    assert k != build.key(dataclasses.replace(opt, albedo=opt.albedo + 1e-9), 'first')
    assert k != build.key(dataclasses.replace(opt, ext=opt.ext * (1 + 1e-12)), 'first')
    assert k != build.key(dataclasses.replace(opt, wavelength_nm=opt.wavelength_nm + 1), 'first')
    with pytest.raises(ValueError, match='E_GUIDE_KIND'):
        build.key(opt, 'engine')


def test_rng_keys_and_names_are_per_cell():
    """Cell coordinates and stream selection must reproduce the archived keys and filenames."""
    sw = _sweep()
    keys = {tuple(sw.rng_key(1, w, s, e, a, est)) for w in (0, 12) for s in (93, 108) for e, a in ((20.25, 0.5), (10, 179.5))
            for est in ('T1', 'T2s')}
    assert len(keys) == 2 * 2 * 2 * 2
    assert all(min(k) >= 0 for k in keys)
    angles = [93, 93.001, 93.002, np.nextafter(93.002, 94)]
    assert len({tuple(sw.rng_key(7, 0, angle, 20.25, .5, 'T1')) for angle in angles}) == len(angles)
    assert len({sw.cell_filename(0, angle, 20.25, .5, 7) for angle in angles}) == len(angles)
    # without a stream word the key is the one earlier runs used; a stream or another guide arm gives another key
    assert sw.rng_key(1, 12, 108, 20.25, 0.5, 'T2s') == [1, 12, 10800, 102025, 100050, 3]
    assert sw.rng_key(1, 12, 108, 20.25, 0.5, 'T2s', 4) == [1, 12, 10800, 102025, 100050, 3, 4]
    assert sw.rng_key(1, 12, 108, 20.25, 0.5, 'T2p3') != sw.rng_key(1, 12, 108, 20.25, 0.5, 'T2s')
    assert sw.cell_filename(3, 105.0, 20.25, 0.5, 2) == 'wl03_sza105_el20.25_az0.5_s2.json'
    assert sw.parse_paths('93:1e6,108:4000000,default:5') == {93.0: 1000000, 108.0: 4000000, 'default': 5}
    assert sw.parse_paths('2000') == {'default': 2000}
    assert sw.parse_list('0-2,5', int) == [0, 1, 2, 5]


@pytest.mark.parametrize('est', ['T1', 'T2a'])
def test_sweep_cell_is_fixed_size_and_reproducible(tmp_path, monkeypatch, small_guide_grid, est):
    """Check the requested path budget, deterministic replay and resume from an archived directory."""
    sw = _sweep()

    monkeypatch.setenv('SPHERICAL_MC_CACHE', str(tmp_path / 'cache'))
    settings = SimpleNamespace(tree=TREE, albedo=ALBEDO, variant='11', z_obs=0.1, estimator=est,
                               alpha=0.3, nodes=16, batch=700, seed=7, out=tmp_path, paths={93.: 1500},
                               guide_orders=None, floor_mult=1., tag='', stream=None)
    sw.init(settings)
    r1 = sw.cell((WL, 93.0, 20.25, 0.5))
    assert r1['paths'] == 1500 and r1['estimator'] == sw.estimator_name(est) and r1['mean'][0] > 0
    assert abs(sum(r1['mean'][1:6]) - r1['mean'][0]) <= 1e-12 * r1['mean'][0]  # orders add up to the total
    p = tmp_path / sw.estimator_name(est) / sw.cell_filename(WL, 93.0, 20.25, 0.5, 7)
    assert json.loads(p.read_text()) == r1
    legacy = tmp_path / est / p.name
    legacy.parent.mkdir()
    p.rename(legacy)
    old_record = {**r1, 'estimator': est}
    legacy.write_text(json.dumps(old_record))
    assert sw.cell((WL, 93., 20.25, 0.5)) == old_record
    settings.paths = {93.: 3000}
    with pytest.raises(ValueError, match='E_RESUME_SETTINGS: paths'):
        sw.cell((WL, 93., 20.25, 0.5))
    settings.paths = {93.: 1500}
    assert r1['batch'] == 700
    settings.batch = 400
    with pytest.raises(ValueError, match='E_RESUME_SETTINGS: batch differs'):
        sw.cell((WL, 93., 20.25, 0.5))
    del old_record['batch']
    legacy.write_text(json.dumps(old_record))
    with pytest.raises(ValueError, match='batch unrecorded'):
        sw.cell((WL, 93., 20.25, 0.5))
    settings.batch = 700
    legacy.unlink()
    sw.clear_cache()
    r2 = sw.cell((WL, 93.0, 20.25, 0.5))
    assert r2['mean'] == r1['mean'] and r2['se'] == r1['se']
    settings.albedo = 0.9
    sw.init(settings)
    assert sw.get_optics(WL).albedo == 0.9
    if est == 'T2a':
        assert sw.get_guide(WL).opt is sw.get_optics(WL)


@pytest.mark.parametrize('method', ['unguided', 'guided-1pass'])
def test_resume_checks_effective_optics(tmp_path, monkeypatch, small_guide_grid, method):
    sw = _sweep()
    tree = tmp_path / 'original'
    shutil.copytree(TREE, tree)
    cache = tmp_path / 'cache'
    monkeypatch.setenv('SPHERICAL_MC_CACHE', str(cache))
    args = SimpleNamespace(tree=tree, albedo=ALBEDO, variant='custom', z_obs=.1, estimator=method,
                           alpha=.3, nodes=16, batch=8, seed=7, out=tmp_path / 'out', paths={93.: 8},
                           guide_orders=None, floor_mult=1., tag='', stream=None)
    # A missing variant falls back to the per-wavelength file.
    fallback = tree / 'wl_00/tau_abs.dat'
    shutil.copyfile(tree / 'abs_11/wl_00.dat', fallback)
    sw.init(args)
    cell = WL, 93., 20.25, .5
    record = sw.cell(cell)
    path = args.out / method / sw.cell_filename(*cell, args.seed)
    original = path.read_bytes()
    assert len(record['optics_sha256']) == 64
    if method != 'unguided':
        shutil.rmtree(cache)
    args.tree = tree.rename(tmp_path / 'relocated')
    # Even without a guide cache, parallel resume of an existing cell needs no guide.
    subprocess.run([sys.executable, str(ROOT / 'bin/sweep.py'), '--jobs', '2', '--tree', str(args.tree),
                    '--albedo', str(ALBEDO), '--variant', args.variant, '--wl', str(WL), '--sza', '93',
                    '--estimator', method, '--paths', '8', '--batch', '8', '--seed', '7',
                    '--out', str(args.out)], check=True)
    assert not cache.exists()
    monkeypatch.setattr(sw, 'get_guide', lambda *_: pytest.fail('resume built a guide'))
    monkeypatch.setattr(sw.estimator, 'run', lambda *_: pytest.fail('resume ran transport'))
    selected = args.tree / 'abs_custom/wl_00.dat'
    selected.parent.mkdir()
    fallback = args.tree / 'wl_00/tau_abs.dat'
    shutil.copyfile(fallback, selected)
    rows = np.loadtxt(fallback)
    rows[0, 1] *= 2
    np.savetxt(fallback, rows)  # now shadowed by the selected variant
    sw.init(args)
    assert sw.cell(cell) == record
    np.savetxt(selected, rows)
    sw.init(args)  # new sweep at exactly the same path
    with pytest.raises(ValueError, match='optics_sha256 differs'):
        sw.cell(cell)
    assert path.read_bytes() == original
    del record['optics_sha256']
    archived = json.dumps(record)
    path.write_text(archived)
    with pytest.raises(ValueError, match='optics_sha256 unrecorded'):
        sw.cell(cell)
    assert path.read_text() == archived


def test_cache_reloads_intermediate_projection(opt, tmp_path, monkeypatch, small_guide_grid):
    """A 'p3' build passes through pass 1, so it stores the 'first' guide too, equal to a direct 'first' build."""
    from gmc import build
    monkeypatch.setenv('SPHERICAL_MC_CACHE', str(tmp_path / 'a'))
    build.build(opt, 'p3', nodes=8)
    first = build.cache_dir() / f"{build.key(opt, 'first', 8)}.npz"
    p3 = build.cache_dir() / f"{build.key(opt, 'p3', 8)}.npz"
    assert first.is_file() and p3.is_file()
    assert not (build.cache_dir() / f"{build.key(opt, 'self', 8)}.npz").exists()
    cached = build.build(opt, 'guided-1pass', nodes=8)
    direct = build.build(opt, 'guided-1pass', nodes=8, cache=False)
    assert np.isfinite(cached.L).all() and cached.L.min() >= 0 and cached.L.max() > 0
    assert np.array_equal(cached.L, direct.L) and np.array_equal(cached.C, direct.C)
    for invalid in (-1., 1e308):
        cached.L.fill(invalid)
        np.savez(first, L=cached.L, C=cached.C)
        with pytest.raises(ValueError, match='E_GUIDE_FIELD'):
            build.build(opt, 'guided-1pass', nodes=8)
    with np.load(p3) as field:
        assert not np.array_equal(field['L'], direct.L)


def test_load_reads_the_absorption_file_of_either_layout(opt, tmp_path):
    """Both absorption layouts must give the same coefficients and identify a missing source."""
    import shutil

    from gmc import optics
    t = tmp_path / 'tree'
    shutil.copytree(TREE, t)
    (t / 'abs_11' / f'wl_{WL:02d}.dat').rename(t / f'wl_{WL:02d}' / 'tau_abs.dat')
    o = optics.load(t, WL, ALBEDO)
    assert np.array_equal(o.ext, opt.ext) and np.array_equal(o.sca, opt.sca) and np.array_equal(o.z, opt.z)
    (t / f'wl_{WL:02d}' / 'tau_abs.dat').unlink()
    with pytest.raises(ValueError, match='E_ABS_FILE'):
        optics.load(t, WL, ALBEDO)


def test_phase_table_covers_the_sampled_sphere(tmp_path, monkeypatch):
    """Reject angular gaps and positive phase intervals that disappear from the sampler CDF."""
    import shutil

    from gmc import optics
    tree = tmp_path / 'layers'
    shutil.copytree(TREE, tree)
    for table in (tree / 'speclib').glob('*.cdl'):
        table.write_text(table.read_text().replace(', 180;', ', 179;'))
    with pytest.raises(ValueError, match='E_PHASE_SUPPORT'):
        optics.load(tree, WL, ALBEDO)

    # A positive, tiny tail following a bright interval can vanish in the cumulative sum.
    mu = np.array([-1., 0., 0.5, 1.])
    phase = np.array([1., 1e-17, 1e-17, 1e-17])
    monkeypatch.setattr(optics, '_species', lambda *args: (1., 1., mu, phase))
    with pytest.raises(ValueError, match='positive phase mass lost'):
        optics.load(TREE, WL, ALBEDO)


def test_negative_depth_and_extinction_are_rejected(opt, tmp_path):
    """Reject negative optical components even when other scatterers mask them in the total."""
    import shutil

    from gmc import optics
    tree = tmp_path / 'layers'
    shutil.copytree(TREE, tree)
    profile = tree / 'wl_00/tau_sca.dat'
    rows = np.loadtxt(profile)
    rows[0, 1] = -1e-6
    np.savetxt(profile, rows)
    with pytest.raises(ValueError, match='E_OPTICS'):
        optics.load(tree, WL, ALBEDO)
    with pytest.raises(ValueError, match='E_OPTICS'):
        optics.rayleigh(profile)
    with pytest.raises(ValueError, match='E_OPTICS'):
        dataclasses.replace(opt, ext=-opt.ext)
