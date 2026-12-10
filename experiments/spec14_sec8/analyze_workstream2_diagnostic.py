#!/usr/bin/env python3
"""Summarize sparse Spec 14 Workstream 2 diagnostic runs without retaining raw HDF5."""
from __future__ import annotations

import csv
import json
import pathlib
from typing import Any

import h5py
import numpy as np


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


def summarize_run(run_dir: pathlib.Path) -> dict[str, Any] | None:
    input_file = run_dir / 'input.json'
    output_file = run_dir / 'output.h5'
    if not input_file.exists() or not output_file.exists():
        return None
    cfg = json.loads(input_file.read_text())
    meta = dict(cfg.get('_workstream2', {}))
    row: dict[str, Any] = {
        'arm': run_dir.name,
        'cell': meta.get('cell', ''),
        'seed': meta.get('seed', ''),
        'treatment': meta.get('treatment', ''),
        'assay': 'vitro_chemostat',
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
    with h5py.File(output_file, 'r') as h5:
        if 'summary' not in h5 or 'run_provenance' not in h5:
            row['status'] = 'missing_hdf5_groups'
            return row
        required = {'n_by_type', 'time', 'events', 'mean_mu_by_type', 'mean_receptor_expr'}
        steps = sorted(
            (k for k in h5['summary']
             if k.startswith('step_') and required.issubset(set(h5['summary'][k].keys()))),
            key=lambda k: int(k.split('_')[-1]),
        )
        if len(steps) < 2:
            row['status'] = 'no_summary_steps'
            return row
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
            mean_carbon.append(scalar(chem,'mean_carbon') if chem else np.nan)
            mean_iron.append(scalar(chem,'mean_iron') if chem else np.nan)
            mut=np.asarray(grp['mean_mu_by_type'][()], dtype=float)
            mu1.append(float(mut[1])); mu2.append(float(mut[2]))
            last_events=ev
        times=np.array(times); producer=np.array(producer); sensitive=np.array(sensitive); total=np.array(total)
        cum_kill=np.array(cum_kill); cum_lysis=np.array(cum_lysis); cum_div=np.array(cum_div)
        cum_div1=np.array(cum_div1); cum_div2=np.array(cum_div2); cum_dil=np.array(cum_dil)
        valid=(producer>=20)&(sensitive>=20)
        ratio=np.full_like(producer,np.nan,dtype=float)
        ratio[valid]=np.log10(producer[valid]/sensitive[valid])
        raw_ratio = np.full_like(producer, np.nan, dtype=float)
        positive = (producer > 0) & (sensitive > 0)
        raw_ratio[positive] = np.log10(producer[positive] / sensitive[positive])
        final_raw_ratio = float(raw_ratio[np.isfinite(raw_ratio)][-1]) if np.any(np.isfinite(raw_ratio)) else np.nan
        below20 = np.flatnonzero(sensitive < 20)
        zero_sensitive = np.flatnonzero(sensitive <= 0)
        sensitive_below20_time = float(times[below20[0]]) if below20.size else np.nan
        sensitive_zero_time = float(times[zero_sensitive[0]]) if zero_sensitive.size else np.nan
        good=ratio[np.isfinite(ratio)]
        tailn=min(8,good.size)
        tail_med=float(np.median(good[-tailn:])) if tailn else np.nan
        final_ratio=float(good[-1]) if good.size else np.nan
        # slope over final quarter, at least final 2h when available
        end=float(times[-1])
        span=min(7200.0,max(0.25*end,1800.0))
        idx=np.flatnonzero(np.isfinite(ratio)&(times>=end-span))
        slope=float(np.polyfit(times[idx]/3600.0,ratio[idx],1)[0]) if idx.size>=2 else np.nan
        # agent-hour exposure integrals, in agent-hours
        th=(times-times[0])/3600.0
        prod_hours=float(np.trapezoid(producer,th))
        sens_hours=float(np.trapezoid(sensitive,th))
        dilution_per_h=float(cfg.get('culture.dilution_rate',0.0))*3600.0
        kills=float(cum_kill[-1]); lyses=float(cum_lysis[-1])
        div1=float(cum_div1[-1]); div2=float(cum_div2[-1])
        birth2=div2/sens_hours if sens_hours>0 else np.nan
        killrate=kills/sens_hours if sens_hours>0 else np.nan
        net=birth2-dilution_per_h if np.isfinite(birth2) else np.nan
        killnet=killrate/net if np.isfinite(net) and net>0 else np.nan
        # final 2h window rates
        late_start=max(float(times[0]),end-7200.0)
        li=int(np.searchsorted(times,late_start,side='left'))
        if li>=len(times)-1: li=len(times)-2
        lt=(times[li:]-times[li])/3600.0
        lph=float(np.trapezoid(producer[li:],lt)) if len(lt)>1 else np.nan
        lsh=float(np.trapezoid(sensitive[li:],lt)) if len(lt)>1 else np.nan
        late_kills=float(cum_kill[-1]-cum_kill[li])
        late_lyses=float(cum_lysis[-1]-cum_lysis[li])
        late_div2=float(cum_div2[-1]-cum_div2[li])
        late_killrate=late_kills/lsh if lsh and lsh>0 else np.nan
        late_birth2=late_div2/lsh if lsh and lsh>0 else np.nan
        late_lysisrate=late_lyses/lph if lph and lph>0 else np.nan
        prov=h5['run_provenance']
        lastgrp=h5['summary'][steps[-1]]
        receptor=np.asarray(lastgrp['mean_receptor_expr'][()], dtype=float)
        row.update({
            'status':'complete',
            'final_producers':float(producer[-1]),
            'final_sensitives':float(sensitive[-1]),
            'final_total_agents':float(total[-1]),
            'max_total_agents':float(np.max(total)),
            'final_log10_producer_sensitive':final_ratio,
            'final_log10_producer_sensitive_raw':final_raw_ratio,
            'min_sensitive_count':float(np.min(sensitive)),
            'sensitive_below20_time_s':sensitive_below20_time,
            'sensitive_zero_time_s':sensitive_zero_time,
            'sensitive_excluded_final':bool(sensitive[-1] < 20),
            'tail_median_log10_ratio':tail_med,
            'late_slope_dec_per_h':slope,
            'termination_cause':text_scalar(prov,'termination_cause'),
            'termination_time_s':scalar(prov,'termination_time'),
            'termination_reason_code':scalar(prov,'termination_reason_code'),
            'completed_total_time':scalar(prov,'completed_total_time'),
            'termination_wall_seconds':scalar(prov,'termination_wall_seconds'),
            'termination_step':scalar(prov,'termination_step'),
            'halt_density_cells_per_mL':scalar(prov,'halt_density_cells_per_mL'),
            'git_sha':text_scalar(prov,'git_sha'),
            'mortality_colicin':kills,
            'mortality_lysis':lyses,
            'sos_inductions':arr_events(last_events,'cumulative_sos_inductions'),
            'phage_inductions':arr_events(last_events,'cumulative_phage_inductions'),
            'divisions':float(cum_div[-1]),
            'divisions_type1':div1,
            'divisions_type2':div2,
            'outflow_dilution':float(cum_dil[-1]),
            'kills_per_lysis':kills/lyses if lyses>0 else np.nan,
            'lysis_per_type1_division':lyses/div1 if div1>0 else np.nan,
            'phage_per_type1_division':(arr_events(last_events,'cumulative_phage_inductions')/div1) if div1>0 else np.nan,
            'producer_hours':prod_hours,
            'sensitive_hours':sens_hours,
            'lysis_per_producer_hour':lyses/prod_hours if prod_hours>0 else np.nan,
            'kills_per_sensitive_hour':killrate,
            'type2_birth_per_sensitive_hour':birth2,
            'culture_dilution_per_h':dilution_per_h,
            'colicin_kill_over_sensitive_net_growth':killnet,
            'late_window_kills':late_kills,
            'late_window_lyses':late_lyses,
            'late_kills_per_sensitive_hour':late_killrate,
            'late_type2_birth_per_sensitive_hour':late_birth2,
            'late_lysis_per_producer_hour':late_lysisrate,
            'late_kill_over_sensitive_net_growth':(late_killrate/(late_birth2-dilution_per_h)) if lsh and lsh>0 and (late_birth2-dilution_per_h)>0 else np.nan,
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
        })
    (run_dir/'summary.json').write_text(json.dumps(row,indent=2,sort_keys=True,allow_nan=True))
    return row


def collect(root: pathlib.Path, output: pathlib.Path) -> list[dict[str,Any]]:
    rows=[]
    for output_file in sorted(root.glob('*/output.h5')):
        row=summarize_run(output_file.parent)
        if row is not None:
            rows.append(row)
    if rows:
        keys=[]
        for row in rows:
            for key in row:
                if key not in keys: keys.append(key)
        with output.open('w',newline='') as fh:
            writer=csv.DictWriter(fh,keys)
            writer.writeheader(); writer.writerows(rows)
    return rows


def main(argv: list[str] | None = None) -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roots", type=pathlib.Path, nargs="+")
    parser.add_argument("--output", type=pathlib.Path, required=True)
    args = parser.parse_args(argv)
    rows = []
    for root in args.roots:
        for output_file in sorted(root.glob("*/output.h5")):
            row = summarize_run(output_file.parent)
            if row is not None:
                rows.append(row)
    if rows:
        keys = []
        for row in rows:
            for key in row:
                if key not in keys:
                    keys.append(key)
        with args.output.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, keys)
            writer.writeheader()
            writer.writerows(rows)
    print(json.dumps({"rows": len(rows), "output": str(args.output)}, indent=2))


if __name__ == "__main__":
    main()
