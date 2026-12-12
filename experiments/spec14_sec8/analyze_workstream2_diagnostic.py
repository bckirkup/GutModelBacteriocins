#!/usr/bin/env python3
"""Summarize sparse Spec 14 Workstream 2 diagnostic runs without retaining raw HDF5."""
from __future__ import annotations

import csv
import io
import json
import pathlib
from typing import Any

import h5py
import numpy as np
from gut_ibm_tools.path_utils import write_text_file

REQUIRED_SUMMARY_DATASETS = {'n_by_type', 'time', 'events', 'mean_mu_by_type', 'mean_receptor_expr'}


def scalar(group, key, default=np.nan):
    if key not in group:
        return default
    value = group[key][()]
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return default
        return float(value.flat[0])
    try:
        return float(value)
    except (TypeError, ValueError):
        return value


def text_scalar(group, key):
    if key not in group:
        return ''
    value = group[key][()]
    if isinstance(value, bytes):
        return value.decode()
    if isinstance(value, np.ndarray) and value.size:
        value = value.flat[0]
        return value.decode() if isinstance(value, bytes) else str(value)
    return str(value)


def series_scalar(grp, key):
    if key not in grp:
        return np.nan
    arr = grp[key][()]
    return float(np.asarray(arr).flat[0])


def arr_events(events, key):
    return float(np.asarray(events[key][()]).flat[0])


def integrate(values, times):
    values = np.asarray(values, dtype=float)
    times = np.asarray(times, dtype=float)
    if values.size < 2:
        return 0.0
    return float(np.sum((values[:-1] + values[1:]) * np.diff(times) * 0.5))


def safe_ratio(numerator, denominator):
    return numerator / denominator if denominator > 0 else np.nan


def bounded_kill_growth_score(killrate: float, birthrate: float, dilution_per_h: float) -> float:
    """Saturating kill/net-growth score in [0, 1], finite at zero net growth.

    This is the odds transform of the legacy kill/net ratio: when net sensitive
    growth is positive, kill/(kill+net) is x/(1+x) for x=kill/net and therefore
    preserves the old ordering with break-even at 0.5.  Nonpositive net growth
    already cannot replace biomass, so any positive kill hazard saturates at 1;
    zero measured killing remains 0 rather than becoming an ambiguous 0/0.
    """
    if not (np.isfinite(killrate) and np.isfinite(birthrate) and np.isfinite(dilution_per_h)):
        return np.nan
    if killrate <= 0.0:
        return 0.0
    net = birthrate - dilution_per_h
    if net <= 0.0:
        return 1.0
    return float(killrate / (killrate + net))


def kill_minus_net_rate(killrate: float, birthrate: float, dilution_per_h: float) -> float:
    if not (np.isfinite(killrate) and np.isfinite(birthrate) and np.isfinite(dilution_per_h)):
        return np.nan
    return float(killrate - (birthrate - dilution_per_h))


def base_row(run_dir: pathlib.Path, cfg: dict, meta: dict) -> dict[str, Any]:
    return {
        'arm': run_dir.name,
        'cell': meta.get('cell', ''),
        'seed': meta.get('seed', ''),
        'treatment': meta.get('treatment', ''),
        'assay': meta.get('assay', 'vitro_chemostat'),
        'sos_mode': meta.get('sos', meta.get('sos_mode', '')),
        'carriage_cost': meta.get('carriage_cost', ''),
        'effective_b12_mol_m3': meta.get('effective_b12', meta.get('effective_b12_mol_m3', '')),
        'iron_mode': meta.get('iron_mode', ''),
        'iron_conc_mol_m3': meta.get('iron', meta.get('iron_conc_mol_m3', '')),
        'corrinoid_analog_kd_ratio': meta.get('corrinoid_analog_kd_ratio', ''),
        'carbon_boundary_conc_mol_m3': cfg.get('carbon.boundary_conc', ''),
        'requested_total_time_s': meta.get('requested_total_time_s', cfg.get('total_time', '')),
        'founder_count_type1': meta.get('founder_count_type1', ''),
        'founder_count_type2': meta.get('founder_count_type2', ''),
        'b12_initial_conc_mol_m3': cfg.get('b12.initial_conc', ''),
    }


def summary_steps(h5) -> list[str]:
    return sorted(
        (k for k in h5['summary']
         if k.startswith('step_') and REQUIRED_SUMMARY_DATASETS.issubset(set(h5['summary'][k].keys()))),
        key=lambda k: int(k.split('_')[-1]),
    )


def read_summary_series(h5, steps: list[str]) -> dict[str, Any]:
    times=[]; producer=[]; sensitive=[]; total=[]
    cum_kill=[]; cum_lysis=[]; cum_div=[]; cum_div1=[]; cum_div2=[]; cum_dil=[]
    mean_carbon=[]; mean_iron=[]; mu1=[]; mu2=[]
    last_events=None
    for key in steps:
        grp=h5['summary'][key]
        ntype=np.asarray(grp['n_by_type'][()], dtype=float)
        times.append(series_scalar(grp,'time'))
        producer.append(float(ntype[1]))
        sensitive.append(float(ntype[2]))
        total.append(float(np.sum(ntype)))
        ev=grp['events']
        cum_kill.append(arr_events(ev,'cumulative_mortality_colicin'))
        cum_lysis.append(arr_events(ev,'cumulative_mortality_lysis'))
        cum_div.append(arr_events(ev,'cumulative_divisions'))
        divt=np.asarray(ev['cumulative_divisions_by_type'][()], dtype=float)
        cum_div1.append(float(divt[1]))
        cum_div2.append(float(divt[2]))
        cum_dil.append(arr_events(ev,'cumulative_outflow_dilution'))
        chem = grp.get('chem', None)
        mean_carbon.append(scalar(chem,'mean_carbon') if chem is not None else np.nan)
        mean_iron.append(scalar(chem,'mean_iron') if chem is not None else np.nan)
        mut=np.asarray(grp['mean_mu_by_type'][()], dtype=float)
        mu1.append(float(mut[1])); mu2.append(float(mut[2]))
        last_events=ev
    return {
        'times':np.array(times),
        'producer':np.array(producer),
        'sensitive':np.array(sensitive),
        'total':np.array(total),
        'cum_kill':np.array(cum_kill),
        'cum_lysis':np.array(cum_lysis),
        'cum_div':np.array(cum_div),
        'cum_div1':np.array(cum_div1),
        'cum_div2':np.array(cum_div2),
        'cum_dil':np.array(cum_dil),
        'mean_carbon':mean_carbon,
        'mean_iron':mean_iron,
        'mu1':mu1,
        'mu2':mu2,
        'last_events':last_events,
        'last_step':h5['summary'][steps[-1]],
    }


def ratio_statistics(times, producer, sensitive) -> dict[str, float]:
    valid=(producer>=20)&(sensitive>=20)
    ratio=np.full_like(producer,np.nan,dtype=float)
    ratio[valid]=np.log10(producer[valid]/sensitive[valid])
    raw_ratio=np.full_like(producer,np.nan,dtype=float)
    positive=(producer>0)&(sensitive>0)
    raw_ratio[positive]=np.log10(producer[positive]/sensitive[positive])
    finite_raw=raw_ratio[np.isfinite(raw_ratio)]
    below20=np.flatnonzero(sensitive<20)
    zero_sensitive=np.flatnonzero(sensitive<=0)
    good=ratio[np.isfinite(ratio)]
    tailn=min(8,good.size)
    end=float(times[-1])
    span=min(7200.0,max(0.25*end,1800.0))
    idx=np.flatnonzero(np.isfinite(ratio)&(times>=end-span))
    return {
        'final_ratio':float(good[-1]) if good.size else np.nan,
        'final_raw_ratio':float(finite_raw[-1]) if finite_raw.size else np.nan,
        'sensitive_below20_time':float(times[below20[0]]) if below20.size else np.nan,
        'sensitive_zero_time':float(times[zero_sensitive[0]]) if zero_sensitive.size else np.nan,
        'tail_med':float(np.median(good[-tailn:])) if tailn else np.nan,
        'slope':float(np.polyfit(times[idx]/3600.0,ratio[idx],1)[0]) if idx.size>=2 else np.nan,
    }


def exposure_statistics(series: dict[str, Any], cfg: dict) -> dict[str, float]:
    times=series['times']
    th=(times-times[0])/3600.0
    prod_hours=integrate(series['producer'],th)
    sens_hours=integrate(series['sensitive'],th)
    dilution_per_h=float(cfg.get('culture.dilution_rate',0.0))*3600.0
    kills=float(series['cum_kill'][-1])
    lyses=float(series['cum_lysis'][-1])
    div1=float(series['cum_div1'][-1])
    div2=float(series['cum_div2'][-1])
    birth2=safe_ratio(div2,sens_hours)
    killrate=safe_ratio(kills,sens_hours)
    net=birth2-dilution_per_h if np.isfinite(birth2) else np.nan
    return {
        'prod_hours':prod_hours,
        'sens_hours':sens_hours,
        'dilution_per_h':dilution_per_h,
        'kills':kills,
        'lyses':lyses,
        'div1':div1,
        'div2':div2,
        'birth2':birth2,
        'killrate':killrate,
        'killnet':killrate/net if np.isfinite(net) and net>0 else np.nan,
        'bounded_kill_growth_score':bounded_kill_growth_score(killrate, birth2, dilution_per_h),
        'kill_minus_net_rate':kill_minus_net_rate(killrate, birth2, dilution_per_h),
    }


def late_statistics(series: dict[str, Any], dilution_per_h: float) -> dict[str, float]:
    times=series['times']
    end=float(times[-1])
    late_start=max(float(times[0]),end-7200.0)
    li=int(np.searchsorted(times,late_start,side='left'))
    if li>=len(times)-1:
        li=len(times)-2
    lt=(times[li:]-times[li])/3600.0
    lph=integrate(series['producer'][li:],lt) if len(lt)>1 else np.nan
    lsh=integrate(series['sensitive'][li:],lt) if len(lt)>1 else np.nan
    late_kills=float(series['cum_kill'][-1]-series['cum_kill'][li])
    late_lyses=float(series['cum_lysis'][-1]-series['cum_lysis'][li])
    late_div2=float(series['cum_div2'][-1]-series['cum_div2'][li])
    late_killrate=safe_ratio(late_kills,lsh)
    late_birth2=safe_ratio(late_div2,lsh)
    late_lysisrate=safe_ratio(late_lyses,lph)
    late_net=late_birth2-dilution_per_h
    return {
        'late_kills':late_kills,
        'late_lyses':late_lyses,
        'late_killrate':late_killrate,
        'late_birth2':late_birth2,
        'late_lysisrate':late_lysisrate,
        'late_killnet':late_killrate/late_net if lsh>0 and late_net>0 else np.nan,
        'late_bounded_kill_growth_score':bounded_kill_growth_score(late_killrate, late_birth2, dilution_per_h),
        'late_kill_minus_net_rate':kill_minus_net_rate(late_killrate, late_birth2, dilution_per_h),
    }


def final_fields(series, ratios, exposure, late, prov) -> dict[str, Any]:
    producer=series['producer']
    sensitive=series['sensitive']
    total=series['total']
    lastgrp=series['last_step']
    last_events=series['last_events']
    receptor=np.asarray(lastgrp['mean_receptor_expr'][()], dtype=float)
    mu1=series['mu1']
    mu2=series['mu2']
    mean_carbon=series['mean_carbon']
    mean_iron=series['mean_iron']
    phage=arr_events(last_events,'cumulative_phage_inductions')
    return {
        'status':'complete',
        'final_producers':float(producer[-1]),
        'final_sensitives':float(sensitive[-1]),
        'final_total_agents':float(total[-1]),
        'max_total_agents':float(np.max(total)),
        'final_log10_producer_sensitive':ratios['final_ratio'],
        'final_log10_producer_sensitive_raw':ratios['final_raw_ratio'],
        'min_sensitive_count':float(np.min(sensitive)),
        'sensitive_below20_time_s':ratios['sensitive_below20_time'],
        'sensitive_zero_time_s':ratios['sensitive_zero_time'],
        'sensitive_excluded_final':bool(sensitive[-1]<20),
        'tail_median_log10_ratio':ratios['tail_med'],
        'late_slope_dec_per_h':ratios['slope'],
        'termination_cause':text_scalar(prov,'termination_cause'),
        'termination_time_s':scalar(prov,'termination_time'),
        'termination_reason_code':scalar(prov,'termination_reason_code'),
        'completed_total_time':scalar(prov,'completed_total_time'),
        'termination_wall_seconds':scalar(prov,'termination_wall_seconds'),
        'termination_step':scalar(prov,'termination_step'),
        'halt_density_cells_per_mL':scalar(prov,'halt_density_cells_per_mL'),
        'git_sha':text_scalar(prov,'git_sha'),
        'mortality_colicin':exposure['kills'],
        'mortality_lysis':exposure['lyses'],
        'sos_inductions':arr_events(last_events,'cumulative_sos_inductions'),
        'phage_inductions':phage,
        'divisions':float(series['cum_div'][-1]),
        'divisions_type1':exposure['div1'],
        'divisions_type2':exposure['div2'],
        'outflow_dilution':float(series['cum_dil'][-1]),
        'kills_per_lysis':safe_ratio(exposure['kills'],exposure['lyses']),
        'lysis_per_type1_division':safe_ratio(exposure['lyses'],exposure['div1']),
        'phage_per_type1_division':safe_ratio(phage,exposure['div1']),
        'producer_hours':exposure['prod_hours'],
        'sensitive_hours':exposure['sens_hours'],
        'lysis_per_producer_hour':safe_ratio(exposure['lyses'],exposure['prod_hours']),
        'kills_per_sensitive_hour':exposure['killrate'],
        'type2_birth_per_sensitive_hour':exposure['birth2'],
        'culture_dilution_per_h':exposure['dilution_per_h'],
        'colicin_kill_over_sensitive_net_growth':exposure['killnet'],
        'bounded_kill_growth_score':exposure['bounded_kill_growth_score'],
        'kill_minus_sensitive_net_growth_per_h':exposure['kill_minus_net_rate'],
        'late_window_kills':late['late_kills'],
        'late_window_lyses':late['late_lyses'],
        'late_kills_per_sensitive_hour':late['late_killrate'],
        'late_type2_birth_per_sensitive_hour':late['late_birth2'],
        'late_lysis_per_producer_hour':late['late_lysisrate'],
        'late_kill_over_sensitive_net_growth':late['late_killnet'],
        'late_bounded_kill_growth_score':late['late_bounded_kill_growth_score'],
        'late_kill_minus_sensitive_net_growth_per_h':late['late_kill_minus_net_rate'],
        'final_mean_receptor_btub':float(receptor[0]) if receptor.size>0 else np.nan,
        'final_mean_receptor_fepa':float(receptor[1]) if receptor.size>1 else np.nan,
        'final_mean_receptor_cira':float(receptor[6]) if receptor.size>6 else np.nan,
        'final_mu_type1':float(mu1[-1]),
        'final_mu_type2':float(mu2[-1]),
        'mean_mu_type1_timeavg':float(np.mean(mu1)),
        'mean_mu_type2_timeavg':float(np.mean(mu2)),
        'final_mean_carbon':float(mean_carbon[-1]),
        'final_mean_iron':float(mean_iron[-1]),
        'min_mean_iron':float(np.nanmin(mean_iron)),
        'max_mean_carbon':float(np.nanmax(mean_carbon)),
    }


def summarize_run(run_dir: pathlib.Path) -> dict[str, Any] | None:
    input_file = run_dir / 'input.json'
    output_file = run_dir / 'output.h5'
    if not input_file.exists() or not output_file.exists():
        return None
    cfg = json.loads(input_file.read_text())
    meta = dict(cfg.get('_workstream2', {}))
    row = base_row(run_dir,cfg,meta)
    with h5py.File(output_file, 'r') as h5:
        if 'summary' not in h5 or 'run_provenance' not in h5:
            row['status'] = 'missing_hdf5_groups'
            return row
        steps = summary_steps(h5)
        if len(steps) < 2:
            row['status'] = 'no_summary_steps'
            return row
        series=read_summary_series(h5,steps)
        ratios=ratio_statistics(series['times'],series['producer'],series['sensitive'])
        exposure=exposure_statistics(series,cfg)
        late=late_statistics(series,exposure['dilution_per_h'])
        row.update(final_fields(series,ratios,exposure,late,h5['run_provenance']))
    write_text_file(
        run_dir/'diagnostic_summary.json',
        json.dumps(row,indent=2,sort_keys=True,allow_nan=True),
        allow_external=True,
    )
    return row


def collect_rows(root: pathlib.Path) -> list[dict[str,Any]]:
    rows=[]
    for output_file in sorted(root.glob('*/output.h5')):
        row=summarize_run(output_file.parent)
        if row is not None:
            rows.append(row)
    return rows


def write_rows(rows: list[dict[str,Any]], output: pathlib.Path) -> None:
    if not rows:
        return
    keys=[]
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    handle=io.StringIO()
    writer=csv.DictWriter(handle,keys,lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    write_text_file(output,handle.getvalue(),allow_external=True)


def collect(root: pathlib.Path, output: pathlib.Path) -> list[dict[str,Any]]:
    rows=collect_rows(root)
    write_rows(rows,output)
    return rows


def main(argv: list[str] | None = None) -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots', type=pathlib.Path, nargs='+')
    parser.add_argument('--output', type=pathlib.Path, required=True)
    args = parser.parse_args(argv)
    rows=[]
    for root in args.roots:
        rows.extend(collect_rows(root))
    write_rows(rows,args.output)
    print(json.dumps({'rows': len(rows), 'output': str(args.output)}, indent=2))


if __name__ == '__main__':
    main()
