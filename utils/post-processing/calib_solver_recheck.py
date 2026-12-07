#!/usr/bin/env python3
"""Rerun the best trials of a finished calibration with another solver and compare the objectives.

A search run with the fast backward-Euler solver (num_method homegrown) can be checked with IDA: if the
best trials keep their objectives and their ranking, the search did not depend on the solver's error.

  setup    writes one directory per selected trial, each with a config that pins every searched
           parameter to the trial's value (one sample), the settings copied with num_method replaced,
           and run_all.sh, which runs them one after another
  compare  reads each rerun's objectives and prints them beside the originals, with the rank
           correlation of each target and the run time ratio

Usage:
  calib_solver_recheck.py setup   --config CONFIG --calib CALIB_NC --out DIR [--top N] [--method ida]
                                  [--exe EXE] [--ranks 2]
  calib_solver_recheck.py compare --out DIR

Trials are chosen by their first target for one target, otherwise from the non-dominated set, up to N.
Trials that failed or have a missing objective are skipped. Needs Python 3.11+ (tomllib) and netCDF4.
"""
import argparse
import json
import os
import re
import shutil
import sys
import tomllib

import netCDF4
import numpy as np

PARAM_TABLES = ('calibration.parameters', 'calibration.spatial_multipliers', 'calibration.parameter_ratios')


def objectives(nc):
    """Objectives (sample, target) oriented so larger is better, the raw values, and the usable trials."""
    raw = np.ma.filled(nc['objective'][:].astype(float), np.nan)
    if raw.ndim == 1:
        raw = raw[:, None]
    senses = str(getattr(nc['objective'], 'sense', 'maximize')).split(',')
    senses = [s.strip() for s in senses] + ['maximize'] * (raw.shape[1] - len(senses))
    sign = np.array([1.0 if s.startswith('max') else -1.0 for s in senses[:raw.shape[1]]])
    ok = np.all(np.isfinite(raw), axis=1)
    if 'trial_failed' in nc.variables:
        ok &= np.ma.filled(nc['trial_failed'][:], 1) == 0
    return raw * sign, raw, ok


def select(score, ok, top):
    """Indices of the selected trials: best by the first target, or the non-dominated set, best first."""
    idx = np.where(ok)[0]
    if score.shape[1] == 1:
        return list(idx[np.argsort(-score[idx, 0])][:top])
    front = [i for i in idx
             if not any(np.all(score[j] >= score[i]) and np.any(score[j] > score[i]) for j in idx)]
    return sorted(front, key=lambda i: -score[i].sum())[:top]


def pin_config(text, values, paths):
    """Config text with every searched parameter pinned, one DDS sample, and the trial's own paths."""
    out, table, block, in_nsga2 = [], '', {}, False
    for line in text.splitlines():
        head = re.match(r'^\s*\[\[?\s*([^\]]+?)\s*\]\]?\s*$', line)
        if head:
            table = head.group(1)
            in_nsga2 = table == 'calibration.nsga2'
            if table == 'calibration.modflow_parameter':
                block = {}
            if in_nsga2:
                continue
        if in_nsga2:
            continue
        key = re.match(r'^\s*([A-Za-z_][A-Za-z0-9_]*)\s*=', line)
        name = key.group(1) if key else None
        if table in PARAM_TABLES and name in values:
            line = f'{name} = {{ lower = {values[name]!r}, upper = {values[name]!r} }}'
        elif table == 'calibration.modflow_parameter' and name:
            if name == 'name':
                block['name'] = re.search(r'"([^"]+)"', line).group(1)
            elif name in ('lower', 'upper') and block.get('name') in values:
                line = f'{name} = {values[block["name"]]!r}'
        elif table == 'calibration' and name == 'algorithm':
            line = 'algorithm = "dds"'
        elif table == 'calibration' and name == 'n_samples':
            line = 'n_samples = 1'
        elif table == 'calibration' and name == 'resume':
            continue
        elif name in paths and table in ('simulation', 'summa_files'):
            line = f'{name} = "{paths[name]}"'
        out.append(line)
    return '\n'.join(out) + '\n'


def setup(args):
    with open(args.config, 'rb') as f:
        cfg = tomllib.load(f)
    text = open(args.config).read()
    files = cfg['summa_files']
    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)

    # settings once for all trials, with num_method replaced
    settings = os.path.join(out, 'settings') + '/'
    shutil.copytree(files['settings_path'], settings, dirs_exist_ok=True)
    decisions = os.path.join(settings, files['decisions'])
    lines = open(decisions).read().splitlines()
    hits = [i for i, l in enumerate(lines) if re.match(r'^\s*num_method\s', l)]
    if len(hits) != 1:
        sys.exit(f'expect one num_method line in {decisions}, found {len(hits)}')
    lines[hits[0]] = re.sub(r'^(\s*num_method\s+)\S+', rf'\g<1>{args.method}', lines[hits[0]])
    open(decisions, 'w').write('\n'.join(lines) + '\n')

    nc = netCDF4.Dataset(args.calib)
    score, raw, ok = objectives(nc)
    names = [v for v in nc.variables if 'param_type' in nc[v].ncattrs()]
    chosen = select(score, ok, args.top)
    record = {'calib': os.path.abspath(args.calib), 'method': args.method, 'trials': []}
    run = ['#!/bin/bash', 'set -u', f'cd "{out}"']
    for k, i in enumerate(chosen):
        values = {v: float(nc[v][i]) for v in names}
        tdir = os.path.join(out, f'trial_{k + 1:02d}')
        for sub in ('output', 'state'):
            os.makedirs(os.path.join(tdir, sub), exist_ok=True)
        shutil.copy(os.path.join(files['state_path'], files['init_condition']), os.path.join(tdir, 'state'))
        paths = {'settings_path': settings, 'output_path': os.path.join(tdir, 'output') + '/',
                 'work_path': os.path.join(tdir, 'output'), 'state_path': os.path.join(tdir, 'state') + '/'}
        open(os.path.join(tdir, 'config.toml'), 'w').write(pin_config(text, values, paths))
        record['trials'].append({'dir': tdir, 'sample': int(nc['sample'][i]), 'objective': raw[i].tolist(),
                                 'seconds': trial_seconds(nc, i)})
        run.append(f'mpirun -np {args.ranks} "{args.exe}" -c "{tdir}/config.toml" > "{tdir}/run.log" 2>&1 '
                   f'|| echo "trial_{k + 1:02d} failed, see {tdir}/run.log"')
    record['targets'] = str(getattr(nc['objective'], 'target', '')).split(',')
    json.dump(record, open(os.path.join(out, 'recheck.json'), 'w'), indent=1)
    open(os.path.join(out, 'run_all.sh'), 'w').write('\n'.join(run) + '\n')
    os.chmod(os.path.join(out, 'run_all.sh'), 0o755)
    print(f'{len(chosen)} trials (samples {[t["sample"] for t in record["trials"]]}) set up in {out}; '
          f'run {out}/run_all.sh, then compare')


def trial_seconds(nc, i):
    """Wall time of trial i from its dispatch and completion times (s)."""
    def sec(t):
        return float(t[2]) * 86400 + float(t[4]) * 3600 + float(t[5]) * 60 + float(t[6]) + float(t[7]) / 1000
    return sec(nc['completion_time'][i]) - sec(nc['dispatch_time'][i])


def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a)), np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1]) if len(a) > 2 else float('nan')


def compare(args):
    record = json.load(open(os.path.join(args.out, 'recheck.json')))
    old, new, t_old, t_new = [], [], [], []
    print(f'{"trial":>6} {"sample":>6}  original -> {record["method"]}')
    for t in record['trials']:
        found = [f for f in os.listdir(os.path.join(t['dir'], 'output')) if f.endswith('_calibration.nc')]
        if not found:
            print(f'{os.path.basename(t["dir"]):>6} {t["sample"]:>6}  no rerun output')
            continue
        nc = netCDF4.Dataset(os.path.join(t['dir'], 'output', found[0]))
        _, raw, ok = objectives(nc)
        if not ok[0]:
            print(f'{os.path.basename(t["dir"]):>6} {t["sample"]:>6}  rerun failed')
            continue
        old.append(t['objective']); new.append(raw[0].tolist())
        t_old.append(t['seconds']); t_new.append(trial_seconds(nc, 0))
        pairs = '  '.join(f'{a:.4f} -> {b:.4f}' for a, b in zip(t['objective'], raw[0]))
        print(f'{os.path.basename(t["dir"]):>6} {t["sample"]:>6}  {pairs}   {t_old[-1]:.0f} s -> {t_new[-1]:.0f} s')
    if not old:
        return
    old, new = np.array(old), np.array(new)
    for j, name in enumerate(record['targets'][:old.shape[1]]):
        print(f'{name or "target " + str(j + 1)}: max change {np.max(np.abs(new[:, j] - old[:, j])):.4g}, '
              f'rank correlation {spearman(old[:, j], new[:, j]):.3f}')
    print(f'run time {record["method"]} / original: {sum(t_new) / sum(t_old):.2f}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('setup')
    s.add_argument('--config', required=True, help='the calibration run config.toml')
    s.add_argument('--calib', required=True, help='its *_calibration.nc')
    s.add_argument('--out', required=True, help='directory for the reruns')
    s.add_argument('--top', type=int, default=5, help='number of trials to rerun (default 5)')
    s.add_argument('--method', default='ida', help='num_method for the reruns (default ida)')
    s.add_argument('--exe', default='summa_sundials_mizuroute_opt.exe', help='calibration executable')
    s.add_argument('--ranks', type=int, default=2, help='MPI ranks per rerun (default 2)')
    c = sub.add_parser('compare')
    c.add_argument('--out', required=True, help='the setup directory')
    args = p.parse_args()
    setup(args) if args.cmd == 'setup' else compare(args)


if __name__ == '__main__':
    main()
