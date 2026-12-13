#!/usr/bin/env python3
"""Independent inventory, phase and refinement audit for supplied benchmark 2–4 inputs.

The UTA MAT file is supplied in the original repository. Its source provenance
has not been authenticated against the official Boileau supplemental archive.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import yaml

CASES = {'cca': 'input/cca/cca.yaml', 'uta': 'input/uta_xiao2014/uta.yaml',
         'ibif': 'input/ibif/ibif.yaml'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(config):
    sigma = float(config['blood'].get('sigma', .5))
    result = 0.
    for v in config['network']:
        beta = float(v['E']) * float(v['h0']) / ((1 - sigma**2) * float(v['R0']))
        ratio = 1 - (float(v.get('Pd', 0)) + float(v.get('Pext', 0))) / beta
        if ratio <= 0:
            raise ValueError('invalid zero pressure area')
        result += math.pi * float(v['R0'])**2 * ratio**2 * float(v['L'])
        if v.get('outletType') == 'wk3':
            result += float(v['Cc']) * float(v.get('Pout', 0))
    return result


def audit(path, config, period):
    data = np.genfromtxt(path, delimiter=',', names=True)
    if len(data) < 400 or len(data) % 200:
        raise ValueError('incomplete phase records')
    for name in data.dtype.names:
        if not np.isfinite(data[name]).all():
            raise ValueError('nonfinite evidence')
    cycles = len(data) // 200
    expected_cycles = np.repeat(np.arange(1, cycles + 1), 200)
    phase = np.tile(np.arange(1, 201) / 200., cycles)
    if not np.array_equal(data['cycle'], expected_cycles) or not np.allclose(data['phase'], phase, atol=1e-15, rtol=0):
        raise ValueError('phase/cycle mismatch')
    if not np.allclose(data['t'], (expected_cycles - 1 + phase) * period, rtol=0, atol=1e-12):
        raise ValueError('clock mismatch')
    if np.any(data['volume_1d'] <= 0):
        raise ValueError('negative vascular inventory')
    balance = data['volume_1d'] + data['storage_load'] - inventory(config) - data['net_in'] + data['net_distal']
    if np.max(np.abs(balance)) > 1e-12 or np.max(np.abs(balance - data['mass_error'])) > 1e-14:
        raise ValueError('independent volume balance failed')
    final, previous = data[-200:], data[-400:-200]
    names = [n for n in data.dtype.names if '_mid_' in n or n.startswith('load')]
    errors = {n: float(np.max(np.abs(final[n] - previous[n])) / max(np.max(np.abs(final[n])), 1e-30)) for n in names}
    if max(errors.values()) >= 1e-3:
        raise ValueError(f'periodic phase gate failed: {errors}')
    return final, {'cycles': cycles, 'samples_per_cycle': 200, 'sha256': sha(path),
                   'final_time_s': float(data['t'][-1]), 'initial_inventory_m3': inventory(config),
                   'max_sampled_mass_error_m3': float(np.max(np.abs(balance))),
                   'periodic_channel_linf_relative': errors}


def mat_compare(root, data):
    import h5py
    path = root / 'input/uta_xiao2014/history_files_data.mat'
    with h5py.File(path) as f:
        a = f['data/Ao']; fs = float(a['fs'][0, 0]); n = a['P'].shape[1]
        distances = a['distances'][:].ravel(); index = int(np.argmin(abs(distances - .24137 / 2)))
        t = np.arange(n) / fs; period = n / fs
        shift = float(a['start_sample'][index, 0] - a['start_sample'][0, 0]) / fs
        qin = np.loadtxt(root / 'input/uta_xiao2014/uta_inlet.dat')
        incoming = np.interp(t, qin[:, 0], qin[:, 1]); ref_in = a['Q'][0]
        result = {'source_sha256': sha(path), 'reference_kind': 'supplied MAT history, not authenticated author archive',
                  'sample_hz': fs, 'distance_m': float(distances[index]), 'phase_offset_s': shift,
                  'inlet_relative_l2': float(np.linalg.norm(incoming - ref_in) / np.linalg.norm(ref_in)),
                  'inlet_peak_normalized_rms': float(np.sqrt(np.mean((incoming-ref_in)**2))/max(abs(ref_in))),
                  'channels': {}}
        for kind, name in [('P', 'p'), ('Q', 'q'), ('A', 'area')]:
            source = a[kind][index]; pred = data['upper_thoracic_aorta_mid_' + name]
            aligned = np.interp(data['phase'] * period - shift, t, source, period=period)
            unshifted = np.interp(data['phase'] * period, t, source, period=period)
            error = pred - aligned
            result['channels'][kind] = {'relative_l2': float(np.linalg.norm(error)/np.linalg.norm(aligned)),
               'unshifted_relative_l2': float(np.linalg.norm(pred-unshifted)/np.linalg.norm(unshifted)),
               'peak_normalized_rms': float(np.sqrt(np.mean(error**2))/max(abs(aligned))),
               'max_absolute_error': float(max(abs(error)))}
            if kind == 'P':
                result['channels'][kind]['pointwise_relative_rms'] = float(np.sqrt(np.mean((error/aligned)**2)))
        # The offset comes from the stored start_sample metadata; no fitted phase.
        return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1])
    args = p.parse_args(); report = {}
    for case, rel in CASES.items():
        config_path = args.source / rel; cfg = yaml.safe_load(config_path.read_text())
        source = next(v for v in cfg['network'] if v.get('inlet') == 'Q')
        inlet_path = config_path.parent / source['inlet file']; period = float(np.loadtxt(inlet_path)[-1,0])
        a, ar = audit(args.directory / f'{case}-004.csv', cfg, period)
        b, br = audit(args.directory / f'{case}-002.csv', cfg, period)
        grid = {n: float(np.linalg.norm(a[n] - b[n])/max(np.linalg.norm(b[n]), 1e-30))
                for n in a.dtype.names if '_mid_' in n or n.startswith('load')}
        if max(grid.values()) > .01:
            raise ValueError(f'{case}: grid agreement failed: {grid}')
        item = {'config_sha256': sha(config_path), 'inflow_sha256': sha(inlet_path), 'coarse': ar, 'fine': br,
                'grid_relative_l2': grid}
        if case == 'ibif':
            symmetry = {n: float(np.max(np.abs(b['d1_mid_' + n]-b['d2_mid_' + n]))) for n in ('p','q','area')}
            if symmetry['p'] > 1e-6 or symmetry['q'] > 1e-12 or symmetry['area'] > 1e-14:
                raise ValueError('symmetric branch mismatch')
            item['symmetry_max_absolute'] = symmetry
        if case == 'uta':
            item['supplied_mat_comparison'] = mat_compare(args.source, b)
        report[case] = item
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
