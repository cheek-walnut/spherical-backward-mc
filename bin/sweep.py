"""Sweep cells (wavelength x solar zenith angle x view) of one input tree with one estimator; one JSON per cell, resumable.

    sweep.py --tree DIR --albedo A --wl 0-29 --sza 93,96,99 --view 20.25:0.5 --estimator guided-5pass --paths 93:1000000,99:2000000
             --out DIR [--variant 11] [--z-obs 0.1] [--alpha 0.3] [--nodes 16] [--batch 4000] [--seed 1] [--jobs N]

Use unguided, guided-1pass, guided-3pass, guided-5pass or guided-10pass.
Guided estimators project the field the indicated number of times. Path counts are fixed per cell before the run (--paths N, or per SZA as sza:N pairs with an optional default
N); a run never stops on reaching a target error, which would favour small low samples in heavy-tailed cells.
Random streams are keyed by (seed, wavelength, SZA, view, estimator[, --stream]), so every cell is independent and a rerun of a cell
reproduces it. Guides are built once per wavelength before the cells (content-addressed cache, gmc/build.py).
Output: <out>/<estimator>/wl<k>_sza<s>_el<e>_az<a>_s<seed>.json with mean and SE per order (estimator.ORDERS plus
'high' = a3p + g3p), path count, events, CPU and wall seconds, and tail diagnostics (non-zero share, top 1 % share,
largest path share, batch-mean SE).
"""
import argparse
import json
import os
import struct
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gmc import build, estimator, optics
from gmc.methods import estimator_name, run_files
from gmc.sampling import roulette_reference
from gmc.scene import line_of_sight

# Fixed final entropy words used by the recorded sweeps.
STREAM_CODES = {'unguided': 1, 'guided-1pass': 2, 'guided-5pass': 3, 'guided-3pass': 4, 'guided-10pass': 5}
_settings = None
_optics_by_wavelength, _guides_by_wavelength = {}, {}


def parse_list(s, cast=float):
    out = []
    for part in s.split(','):
        if '-' in part and cast is int:
            lo, hi = part.split('-')
            out += list(range(int(lo), int(hi) + 1))
        elif part:
            out.append(cast(part))
    return out


def parse_paths(s):
    if ':' not in s:
        return {'default': int(float(s))}
    out = {}
    for part in s.split(','):
        k, v = part.split(':')
        out['default' if k == 'default' else float(k)] = int(float(v))
    return out


def rng_key(seed, wl, sza, el, az, method, stream=None):
    if float(sza).is_integer():
        angle_words = [round(sza * 100)]
    else:
        # No integer angle has 1 as its centidegree word. The next two words
        # encode the exact binary64 angle independently of any optional stream.
        angle_words = [1, *struct.unpack('>II', struct.pack('>d', sza))]
    key = [int(seed), int(wl), *angle_words, round(el * 100) + 100000,
           round(az * 100) + 100000, STREAM_CODES[estimator_name(method)]]
    return key if stream is None else key + [int(stream)]


def cell_filename(wl, sza, el, az, seed):
    angle = str(int(sza)) if float(sza).is_integer() else repr(float(sza))
    return f'wl{wl:02d}_sza{angle}_el{el:g}_az{az:g}_s{seed}.json'


def clear_cache():
    _optics_by_wavelength.clear()
    _guides_by_wavelength.clear()


def optics_key(wl):
    return Path(_settings.tree).resolve(), wl, _settings.albedo, _settings.variant


def optics_entry(wl):
    key = optics_key(wl)
    if key not in _optics_by_wavelength:
        opt = optics.load(_settings.tree, wl, _settings.albedo, variant=_settings.variant)
        _optics_by_wavelength[key] = opt, build.optics_hash(opt).hexdigest()
    return _optics_by_wavelength[key]


def get_optics(wl):
    return optics_entry(wl)[0]


def get_guide(wl):
    if _settings.estimator == 'unguided':
        return None
    key = optics_key(wl), _settings.estimator
    if key not in _guides_by_wavelength:
        _guides_by_wavelength[key] = build.build(get_optics(wl), _settings.estimator)
    return _guides_by_wavelength[key]


def prebake(wl):
    t = time.monotonic()
    get_guide(wl)
    return wl, time.monotonic() - t


def cell(key):
    wl, sza, el, az = key
    filename = cell_filename(wl, sza, el, az, _settings.seed)
    root = Path(_settings.out)
    path = root / (_settings.estimator + _settings.tag) / filename
    target_paths = _settings.paths.get(sza, _settings.paths.get('default'))
    if target_paths is None:
        raise SystemExit(f'E_PATHS: no path count for SZA {sza:g}')
    if target_paths < 2 or _settings.batch < 1:
        raise ValueError('E_PATHS: at least two paths and a positive batch size are required')
    opt, optics_sha256 = optics_entry(wl)
    metadata = {
        'optics_sha256': optics_sha256, 'variant': _settings.variant, 'albedo': _settings.albedo,
        'wl_index': wl, 'sza': sza, 'view_el': el, 'view_az': az, 'z_obs': _settings.z_obs,
        'estimator': _settings.estimator, 'alpha': _settings.alpha, 'nodes': _settings.nodes,
        'guide_orders': _settings.guide_orders, 'floor_mult': _settings.floor_mult, 'tag': _settings.tag,
        'stream': _settings.stream, 'seed': _settings.seed, 'paths': target_paths, 'batch': _settings.batch,
    }
    entropy = rng_key(_settings.seed, wl, sza, el, az, _settings.estimator, _settings.stream)
    if not float(sza).is_integer():
        # Older fractional runs used the rounded SZA key.
        metadata['rng_key'] = entropy
    existing = run_files(root, _settings.estimator, filename, _settings.tag)
    if existing:
        record = json.loads(existing[0].read_text())
        for field, requested in metadata.items():
            if field not in record:
                if field in ('optics_sha256', 'batch', 'rng_key'):
                    raise ValueError(f'E_RESUME_SETTINGS: {field} unrecorded in {existing[0]}; use a fresh output directory')
                continue
            saved = estimator_name(record[field]) if field == 'estimator' else record[field]
            if saved != requested:
                raise ValueError(f'E_RESUME_SETTINGS: {field} differs in {existing[0]}; use a fresh output directory')
        return record
    guide = get_guide(wl)
    sun, x0, d0 = line_of_sight(opt, sza, z_obs=_settings.z_obs, view_el=el, view_az=az)
    ref = roulette_reference(guide, x0, d0, sun)
    floor = 1e-3 * ref * _settings.floor_mult if guide is not None else 0.
    cfg = estimator.Config(opt=opt, sun=sun, x0=x0, d0=d0, mode='segment', guide=guide, nodes=_settings.nodes, alpha_s=_settings.alpha,
                           alpha_d=_settings.alpha, ref=ref, floor=floor, guide_orders=_settings.guide_orders)
    rng = np.random.default_rng(entropy)
    n_ord = len(estimator.ORDERS)
    score_sum, score_square_sum, n = np.zeros(n_ord + 1), np.zeros(n_ord + 1), 0
    totals, batch_means, batch_sizes, stats = [], [], [], {'events': 0, 'segments': 0}
    t0, c0 = time.monotonic(), time.process_time()
    while n < target_paths:
        s, st = estimator.run(cfg, min(_settings.batch, target_paths - n), rng)
        s = np.concatenate([s, (s[:, 3] + s[:, 5])[:, None]], axis=1)
        score_sum += s.sum(0)
        score_square_sum += (s * s).sum(0)
        n += len(s)
        batch_means.append(s[:, 0].mean())
        batch_sizes.append(len(s))
        totals.append(s[:, 0])
        for k in stats:
            stats[k] += st[k]
    total_scores = np.concatenate(totals)
    mean = score_sum / n
    se = np.sqrt(np.maximum(score_square_sum / n - mean ** 2, 0) / (n - 1))
    whole = max(float(total_scores.sum()), 1e-300)
    batch_mean_array, batch_size_array = np.array(batch_means), np.array(batch_sizes)
    # batch-means standard error with size weights; equal batches give std(ddof=1)/sqrt(B)
    batch_se = (float(np.sqrt((batch_size_array * (batch_mean_array - batch_size_array @ batch_mean_array / n) ** 2).sum()
                              / ((len(batch_mean_array) - 1) * n))) if len(batch_mean_array) > 1 else None)
    out = dict(**metadata, tree=Path(_settings.tree).name, wavelength_nm=opt.wavelength_nm,
               orders=list(estimator.ORDERS) + ['high'], mean=mean.tolist(), se=se.tolist(),
               rse=float(se[0] / mean[0]) if mean[0] else None, nonzero=float((total_scores != 0).mean()),
               top1_share=float(np.sort(total_scores)[-max(n // 100, 1):].sum() / whole), max_share=float(total_scores.max() / whole),
               batch_se=batch_se, ref=ref,
               guide_key=build.key(opt, _settings.estimator) if guide is not None else None,
               cpu_seconds=time.process_time() - c0, wall_seconds=time.monotonic() - t0, **stats)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f'.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(out) + '\n')
    tmp.replace(path)
    return out


def init(args):
    global _settings
    clear_cache()
    args.estimator = estimator_name(args.estimator)
    _settings = args


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--tree', required=True)
    parser.add_argument('--albedo', type=float, required=True)
    parser.add_argument('--variant', default='11')
    parser.add_argument('--wl', required=True)
    parser.add_argument('--sza', required=True)
    parser.add_argument('--view', default='20.25:0.5')
    parser.add_argument('--z-obs', type=float, default=0.1)
    parser.add_argument('--estimator', type=estimator_name, choices=sorted(STREAM_CODES), required=True)
    parser.add_argument('--alpha', type=float, default=0.3)
    parser.add_argument('--nodes', type=int, default=16)
    parser.add_argument('--paths', required=True)
    parser.add_argument('--batch', type=int, default=4000)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--out', required=True)
    parser.add_argument('--guide-orders', type=int, default=None, help='guide event and direction sampling below this scattering order; roulette still uses the guide')
    parser.add_argument('--floor-mult', type=float, default=1.0, help='roulette floor = 1e-3 x guide view radiance x this')
    parser.add_argument('--stream', type=int, default=None,
                    help='extra word of the random key, e.g. a state number: the key holds no tree, so two trees swept '
                         'with the same seed would otherwise share their random numbers')
    parser.add_argument('--tag', default='', help='suffix of the output folder <estimator><tag>')
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    args.paths = parse_paths(args.paths)
    wls = parse_list(args.wl, int)
    views = [tuple(float(x) for x in v.split(':')) for v in args.view.split(',')]
    keys = [(w, s, e, z) for w in wls for s in parse_list(args.sza) for e, z in views]
    init(args)
    t = time.monotonic()
    def report(results):
        for i, r in enumerate(results, 1):
            print(f"cell {i}/{len(keys)} wl {r['wl_index']:02d} sza {r['sza']:g} "
                  f"I {r['mean'][0]:.10e} SE {r['se'][0]:.4e} cpu {r['cpu_seconds']:.1f}s", flush=True)

    if args.jobs == 1:
        report(map(cell, keys))
    else:
        with Pool(args.jobs, initializer=init, initargs=(args,)) as pool:
            if args.estimator != 'unguided':
                pending = set()
                for wl, sza, el, az in keys:
                    if wl not in pending and not run_files(Path(args.out), args.estimator,
                                                           cell_filename(wl, sza, el, az, args.seed), args.tag):
                        pending.add(wl)
                for wl, sec in pool.imap_unordered(prebake, sorted(pending)):
                    print(f'guide wl {wl:02d} {sec:.0f}s', flush=True)
            report(pool.imap_unordered(cell, keys))
    print(f'SWEEP_DONE {args.estimator} cells {len(keys)} seconds {time.monotonic() - t:.0f}', flush=True)


if __name__ == '__main__':
    main()
