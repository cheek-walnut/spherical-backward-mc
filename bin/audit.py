"""Compare archived summaries or new sweep output with the tagged release tables."""
import argparse
import csv
import json
import sys
from collections import defaultdict
from math import hypot, sqrt
from pathlib import Path
from statistics import mean, stdev

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gmc.methods import estimator_name, run_files

RUNS = Path(__file__).resolve().parents[1] / 'runs'
MYSTIC_TABLES = ('mystic_compare', 'mystic_compare_102', 'mystic_compare_105')
TABLES = ('backward_mc_spectra', 'engine_grid_mc_556nm', 'backward_mc_93_luminance',
          'backward_mc_states', 'backward_mc_states_grid', *MYSTIC_TABLES)


def read(path):
    with path.open() as source:
        return list(csv.DictReader(line for line in source if not line.startswith('#')))


def numeric_key(value):
    """Keep fractional coordinates distinct and print whole coordinates as in the release tables."""
    number = float(value)
    return int(number) if number.is_integer() else number


def group(rows, field):
    groups = defaultdict(list)
    for row in rows:
        groups[numeric_key(row[field])].append(row)
    return sorted(groups.items())


def pool(rows, field):
    n = sum(int(r['paths']) for r in rows)
    value = sum(int(r['paths']) * float(r[field]) for r in rows) / n
    se = sqrt(sum((int(r['paths']) * float(r[field + '_se']))**2 for r in rows)) / n
    return value, se


def sweep_row(path):
    rec = json.loads(path.read_text())
    i, high = (rec['orders'].index(name) for name in ('total', 'high'))
    return {'sza': rec['sza'], 'wl': rec['wl_index'], 'wavelength_nm': rec['wavelength_nm'],
                'paths': rec['paths'], 'I': rec['mean'][i], 'I_se': rec['se'][i],
                'high_I': rec['mean'][high], 'high_I_se': rec['se'][high]}


def spectrum_key(sza, wavelength_nm):
    return sza, round(float(wavelength_nm), 3)


def pooled_spectra(records):
    for sza, rows in group(records, 'sza'):
        for _, samples in group(rows, 'wl'):
            i, se = pool(samples, 'I')
            high, high_se = pool(samples, 'high_I')
            key = spectrum_key(sza, samples[0]['wavelength_nm'])
            n = sum(int(r['paths']) for r in samples)
            yield key, i, se, len(samples), n, high, high_se


def spectra(records, tables):
    print('Figure 1: SZA wavelength_nm runs paths I SE high_I high_SE')
    cells = {}
    for key, i, se, runs, paths, high, high_se in pooled_spectra(records):
        cells[key] = i, se, runs, paths
        print(*key, runs, paths, i, se, high, high_se)
    for sza, rows in group(tables.get('backward_mc_spectra', []), 'sza_deg'):
        diffs, ratios = [], []
        same_counts = 0
        for row in rows:
            key = spectrum_key(sza, row['wavelength_nm'])
            if key in cells:
                i, _, runs, paths = cells[key]
                diffs.append(abs(i / float(row['mc_I']) - 1))
                ratios.append(100 * (i / float(row['engine_I']) - 1))
                same_counts += (runs, paths) == (int(row['mc_runs']), int(row['mc_paths']))
        if ratios:
            print(f'Figure 1 {sza} ({len(ratios)}/{len(rows)} wavelengths, {same_counts} with published counts): '
                  f'mean MC/engine-1 {mean(ratios):+.3f}%, max relative MC column difference {max(diffs):.2g}')
    for sza, rows in group(tables.get('engine_grid_mc_556nm', []), 'sza_deg'):
        if (sza, 555.833) in cells:
            for row in rows:
                if row['grid'] in ('default', 'heights_chi_0.25'):
                    print(f"Table 21 {sza} {row['grid']} {100*(cells[sza, 555.833][0]/float(row['engine_I'])-1):+.3f}%")
    for sza, count, points, difference, se in mystic_comparisons(cells, tables):
        print(f'Table 19 {sza} ({len(points)}/{count} wavelengths) MYSTIC/MC-1 '
              f'{difference:+.3f} ± {se:.3f}%')


def mystic_comparisons(cells, tables):
    """Match spectra and return wavelength residuals, combined SEs and weighted summaries."""
    for name in MYSTIC_TABLES:
        for sza, rows in group(tables.get(name, []), 'sza_deg'):
            weighted = weight_sum = 0.
            points = []
            for row in rows:
                key = spectrum_key(sza, row['wavelength_nm'])
                cell = cells.get(key)
                if cell is None or cell[0] == 0:
                    continue
                mc, se = cell[:2]
                mystic = float(row['mystic_I'])
                error = hypot(float(row['mystic_I_se'])/mc, mystic*se/mc**2)
                difference = mystic/mc-1
                weight_sum += 1/error**2
                weighted += difference/error**2
                points.append((key[1], 100*difference, 100*error))
            if points:
                yield sza, len(rows), points, 100*weighted/weight_sum, 100/sqrt(weight_sum)


def deep_differences(records):
    for sza, rows in group(records, 'sza'):
        unguided = [r for r in rows if estimator_name(r['estimator']) == 'unguided']
        guided = [r for r in rows if estimator_name(r['estimator']) != 'unguided']
        for field in ('I', 'high_I', 'a3p'):
            a, sa = pool(unguided, field)
            b, sb = pool(guided, field)
            yield sza, field, 100*(a/b-1), 100*hypot(sa/b, a*sb/b**2)


def deep_check(records):
    print('Deep check: SZA order unguided/guided-1 (%) SE (%)')
    for sza, field, difference, se in deep_differences(records):
        print(sza, field, f'{difference:+.3f}', f'{se:.3f}')


def luminances(paths, optics):
    # Sum in wavelength order for each seed before pooling the independent seeds.
    seeds = defaultdict(dict)
    for path in paths:
        rec = json.loads(path.read_text())
        key = (path.parents[1].name, numeric_key(rec['sza']), rec['view_el'], rec['view_az'])
        seeds[key, rec['seed']][rec['wl_index']] = rec['mean'][rec['orders'].index('total')]
    values = defaultdict(list)
    incomplete = 0
    for (key, seed), bands in sorted(seeds.items()):
        state = optics[key[0]]
        solar = state['solar']
        if bands.keys() == set(range(len(solar))):
            y = sum(state['weights'][k][1] * e * bands[k] for k, e in enumerate(solar))
            values[key].append(y)
        else:
            incomplete += 1
    print(f'Luminance: {sum(map(len, values.values()))} complete seed spectra, {incomplete} incomplete')
    print('state SZA elevation azimuth seeds Y SE')
    result = {}
    for key, ys in sorted(values.items()):
        result[key] = mean(ys)
        print(*key, len(ys), result[key], stdev(ys)/sqrt(len(ys)) if len(ys) > 1 else 'unavailable')
    return result


def engine_anchors(path, optics):
    anchors = {}
    for r in json.loads(path.read_text())['cases'].values():
        state = r['state_id']
        key = (state, numeric_key(r['sza_deg']), round(r['elevation_deg'], 3), round(r['azimuth_deg'], 3))
        anchors[key] = sum(w[1] * i for w, i in zip(optics[state]['weights'], r['radiance'], strict=True))
    return anchors


def state_tables(tables, fresh=None, engines=None):
    anchors = defaultdict(list)
    for row in tables.get('backward_mc_93_luminance', []):
        el, az = float(row['view_elevation_deg']), float(row['relative_azimuth_deg'])
        key = (row['state'], 93, el, az)
        if fresh is None:
            mc_ratio = float(row['mc_ratio'])
        elif key in fresh and engines and key in engines:
            mc_ratio = fresh[key] / engines[key]
        else:
            continue
        anchors[el, az].append(100 * (mc_ratio / float(row['mystic_ratio']) - 1))
    for (el, az), values in anchors.items():
        print(f'Table 19 93 {el}/{az} ({len(values)}/8 states) MC/MYSTIC-1 {mean(values):+.3f}%')
    for name, table, denom in [('backward_mc_states', 20, 'engine_Y'), ('backward_mc_states_grid', 22, 'engine_grid_Y')]:
        for sza, rows in group(tables.get(name, []), 'sza_deg'):
            ratios, diffs = [], []
            for row in rows:
                key = row['state'], sza, float(row['view_elevation_deg']), float(row['relative_azimuth_deg'])
                published = float(row['mc_Y'])
                if fresh is not None and key not in fresh:
                    continue
                y = published if fresh is None else fresh[key]
                ratios.append(100 * (y / float(row[denom]) - 1))
                diffs.append(abs(y / published - 1))
            if ratios:
                print(f'Table {table} {sza} ({len(ratios)}/{len(rows)} cases) {mean(ratios):+.3f}%')
                if fresh is not None:
                    print(f'  max relative MC luminance column difference {max(diffs):.2g}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--validation', type=Path, help='docs/validation from sosfuse2 v1.10.4 or v1.10.5')
    p.add_argument('--figure1', type=Path, help='sweep output root containing guided-5pass/')
    p.add_argument('--states', type=Path, help='state_case output root containing <state>/guided-10pass/')
    p.add_argument('--optics', type=Path, help='optics.json with the state irradiances and colour weights')
    p.add_argument('--engine-pixels', type=Path, help='engine pixel radiances for fresh SZA 93 luminances')
    args = p.parse_args()
    archive = args.figure1 is None and args.states is None
    figure = run_files(args.figure1, 'guided-5pass', 'wl*_sza*_el20.25_az0.5_s*.json') if args.figure1 else []
    states = [path for state in sorted(args.states.glob('*'))
              for path in run_files(state, 'guided-10pass', 'wl*.json')] if args.states else []
    release = {name: args.validation / (name + '.csv') for name in TABLES} if args.validation else {}
    print('record | input file')
    if archive:
        print('spectra runs | runs/figure1.csv\ndeep runs | runs/deep_check.csv')
    for name, path in release.items():
        if path.is_file():
            print(name, '|', path)
    for label, files in [('Figure 1', figure), ('state spectrum', states)]:
        for path in files:
            print(label, '|', path)
    if args.states:
        for label, path in [('optics', args.optics), ('engine pixels', args.engine_pixels)]:
            if path and path.is_file():
                print(label, '|', path)
    tables = {name: read(path) for name, path in release.items() if path.is_file()}
    if args.validation:
        missing = [path.name for name, path in release.items() if name not in tables]
        print(f'Validation tables read: {len(tables)}/{len(TABLES)} from {args.validation}')
        print('Missing validation tables:', ', '.join(missing) if missing else 'none')
    if archive:
        print('Archived run summaries and release columns')
        spectra(read(RUNS / 'figure1.csv'), tables)
        deep_check(read(RUNS / 'deep_check.csv'))
        state_tables(tables)
    if args.figure1:
        print(f'Figure 1 transport JSON files: {len(figure)} from {args.figure1}')
        spectra(map(sweep_row, figure), tables)
    if args.states:
        print(f'State transport JSON files: {len(states)} from {args.states}')
        if args.optics and args.optics.is_file():
            optics = json.loads(args.optics.read_text())['states']
            values = luminances(states, optics)
            engines = None
            if args.engine_pixels and args.engine_pixels.is_file():
                engines = engine_anchors(args.engine_pixels, optics)
            elif any(key[1] == 93 for key in values):
                print('The SZA 93 comparison needs --engine-pixels with default-grid radiances.')
            state_tables(tables, values, engines)
        else:
            print('State luminances need --optics with solar irradiances and colour weights.')


if __name__ == '__main__':
    main()
