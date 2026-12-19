#!/usr/bin/env python3
"""Summarize campaign HDF5 outputs into run, paired, and gate-ready CSV/JSON.
Missing or incomplete output is an explicit BLOCKED result, never an inferred zero.

Paired slopes/tails are recomputed on a shared calendar window ending at
min(t_end_treatment, t_end_control). Own-end windows remain on run rows for
diagnostics only.

realized_lysis_per_division uses integer cumulative_divisions_by_type[1]
(producer identity type). Files without that dataset leave the ratio missing;
do not infer a composition-weighted exposure proxy. The all-type ratio is
retained only as realized_lysis_per_total_division and must not be used as the
Stage D lysis response.
"""
from __future__ import annotations
import argparse,csv,gzip,json,math,re,shutil,tempfile
from pathlib import Path
try:
 import numpy as np
 NUMPY_IMPORT_ERROR=None
except Exception as exc:
 np=None
 NUMPY_IMPORT_ERROR=f'{type(exc).__name__}: {exc}'
try:
 import h5py
 H5PY_IMPORT_ERROR=None
except Exception as exc:
 h5py=None
 H5PY_IMPORT_ERROR=f'{type(exc).__name__}: {exc}'
ROOT=Path(__file__).resolve().parent; G=ROOT/'generated'
TAIL_S=7200; SENS_S=3600
SHA256_DIGEST=re.compile(r'sha256:[0-9a-f]{64}')
def canonical_image_digest(raw):
 if not isinstance(raw,str): return None
 m=SHA256_DIGEST.search(raw.strip())
 return m.group(0) if m else None
def val(x):
 a=np.asarray(x[()]); v=a.reshape(-1)[0] if a.size else None
 if isinstance(v,(bytes,np.bytes_)): return v.decode(errors='replace')
 if isinstance(v,np.generic): return v.item()
 return v
def steps(g): return sorted(g,key=lambda x:int(x.rsplit('_',1)[1]))
def open_h5(path):
 if np is None: raise RuntimeError(f'numpy unavailable: {NUMPY_IMPORT_ERROR}')
 if h5py is None: raise RuntimeError(f'h5py unavailable: {H5PY_IMPORT_ERROR}')
 if path.suffix!='.gz': return h5py.File(path,'r'),None
 tmp=tempfile.NamedTemporaryFile(suffix='.h5',delete=False); tmp.close()
 with gzip.open(path,'rb') as a,open(tmp.name,'wb') as b: shutil.copyfileobj(a,b)
 return h5py.File(tmp.name,'r'),Path(tmp.name)
def slope(ts,ys):
 if len(ts)<2 or max(ts)==min(ts): return None
 return float(np.polyfit(np.asarray(ts,dtype=float),np.asarray(ys,dtype=float),1)[0])
def window_metrics(series,t_end,width_s):
 """Slope/tail on series points with t in [t_end-width_s, t_end], clipped to available times."""
 if not series or t_end is None: return {'slope_log10_ratio_per_h':None,'tail_median_log10_ratio':None,'samples':0}
 z=[x for x in series if x[0]<=t_end+1e-12 and x[0]>=t_end-width_s-1e-12]
 s=slope([x[0] for x in z],[x[3] for x in z])
 return {'slope_log10_ratio_per_h':None if s is None else s*3600,'tail_median_log10_ratio':float(np.median([x[3] for x in z])) if z else None,'samples':len(z)}
def get_event(last,names):
 ev=last.get('events')
 if ev is None:return None
 for n in names:
  if n in ev:return val(ev[n])
 return None
PRODUCER_TYPE=1
def producer_divisions_from_events(last):
 """Integer cumulative producer divisions from events/cumulative_divisions_by_type.

 Returns None when the dataset is absent (legacy outputs) or too short.
 """
 ev=last.get('events')
 if ev is None or 'cumulative_divisions_by_type' not in ev: return None
 raw=ev['cumulative_divisions_by_type']
 data=raw[()] if hasattr(raw,'__getitem__') else raw
 try:
  values=list(data)
 except TypeError:
  values=[data]
 if len(values)<=PRODUCER_TYPE: return None
 return int(values[PRODUCER_TYPE])
def output_for(stage,index,entry):
 candidates=[G/f'stage_{stage}'/'results'/str(index)/'output.h5.gz',G/f'stage_{stage}'/'results'/str(index)/'output.h5',(ROOT/entry['input_relpath']).parent/'output.h5',(ROOT/entry['input_relpath']).parent/'output.h5.gz']
 return next((p for p in candidates if p.exists()),None)
def composition_series(h,cfg,aa):
 series=[]
 # Agent dumps drive the composition time series used for slopes.
 for sk in aa:
  ag=h['agents'][sk]; typ=np.asarray(ag['type'][()]); step=int(sk.rsplit('_',1)[1]); t=step*float(cfg['bio_dt'])
  sumkey=sk if sk in h['summary'] else None
  if sumkey and 'time' in h['summary'][sumkey]: t=float(val(h['summary'][sumkey]['time']))
  n1=int((typ==1).sum());n2=int((typ==2).sum()); series.append((t,n1,n2,math.log10((n1+0.5)/(n2+0.5))))
 if not series: raise ValueError('no agent snapshots')
 return series
def _agent_mu_array(ag):
 if 'mu_realized' in ag:
  return np.asarray(ag['mu_realized'][()])
 if 'mu' in ag:
  return np.asarray(ag['mu'][()])
 return np.array([])
def final_agent_metrics(h,aa,base):
 ag=h['agents'][aa[-1]]; typ=np.asarray(ag['type'][()]); mu=_agent_mu_array(ag)
 for t in (1,2): base[f'n_type{t}']=int((typ==t).sum()); base[f'mean_mu_type{t}']=float(np.mean(mu[typ==t])) if mu.size and np.any(typ==t) else None
 btu=[]
 if 'lineage' in h and aa[-1] in h['lineage'] and 'btuB_expression' in h['lineage'][aa[-1]]: btu=np.asarray(h['lineage'][aa[-1]]['btuB_expression'][()])
 return float(np.mean(btu)) if len(btu) else None
def ratio(num,den): return num/den if num is not None and den else None
def event_metrics(last):
 kills=get_event(last,['cumulative_mortality_colicin','mortality_colicin']); lys=get_event(last,['cumulative_mortality_lysis','mortality_lysis']); div=get_event(last,['cumulative_divisions','divisions']); outflow=get_event(last,['cumulative_outflow_boundary','outflow_boundary','cumulative_boundary_exports'])
 prod_div=producer_divisions_from_events(last)
 return {'divisions':div,'producer_divisions':prod_div,'mortality_colicin':kills,'mortality_lysis':lys,'outflow_boundary':outflow,'kills_per_lysis':ratio(kills,lys),'kills_per_division':ratio(kills,div),'realized_lysis_per_total_division':ratio(lys,div),'realized_lysis_per_division':ratio(lys,prod_div),'realized_lysis_per_producer_division':ratio(lys,prod_div)}
def stage_c_metrics(h,base):
 names=[]
 if 'grid'in h:
  for sk in steps(h['grid']): names.extend(list(h['grid'][sk].keys()))
 base['btuB_grid_present']=bool(names) and set(names)=={'bacteriocin_BtuB'}; base['grid_species_observed']=';'.join(sorted(set(names)))
 # Runtime HDF5 writes kill-event coordinates under /provenance (not /kill_provenance).
 has_source_coords=('provenance' in h) or ('kill_provenance' in h)
 if base['btuB_grid_present'] and has_source_coords: base['source_centered_profile_status']='AVAILABLE_FOR_POSTPROCESSING'
 else: base['source_centered_profile_status']='BLOCKED_MISSING_SOURCE_EVENT_COORDINATES'
def run_metrics(h,cfg,m,base,expected_image_digest=None):
 for req in ('run_provenance','summary','agents'):
  if req not in h: raise ValueError(f'missing /{req}')
 rp=h['run_provenance']; source=str(val(rp['git_sha'])) if 'git_sha' in rp else None; placement=str(val(rp['chemistry_placement'])) if 'chemistry_placement' in rp else None
 obs_img_raw=str(val(rp['container_image_digest'])) if 'container_image_digest' in rp else None
 obs_img=canonical_image_digest(obs_img_raw); exp_img=canonical_image_digest(expected_image_digest)
 img_match=(obs_img is not None and obs_img==exp_img) if exp_img is not None else None
 term=str(val(rp['termination_cause'])) if 'termination_cause' in rp else 'missing'
 ss=steps(h['summary']); aa=steps(h['agents']); series=composition_series(h,cfg,aa)
 tend=series[-1][0]; last=h['summary'][ss[-1]]
 w2=window_metrics(series,tend,TAIL_S); w1=window_metrics(series,tend,SENS_S)
 events=event_metrics(last)
 mean_btu=final_agent_metrics(h,aa,base)
 # Own-end windows are diagnostics; paired contrasts recompute on t_common below.
 base.update({'output_status':'complete' if term=='horizon_reached' else 'terminated','execution_source_sha_observed':source,'execution_source_sha_match':source==m['execution_source_sha'],'container_image_digest_observed':obs_img_raw,'container_image_digest_canonical':obs_img,'container_image_digest_match':img_match,'chemistry_placement':placement,'termination_cause':term,'t_end_s':tend,**w2,'sensitivity_1h_slope_log10_ratio_per_h':w1['slope_log10_ratio_per_h'],'sensitivity_1h_tail_median_log10_ratio':w1['tail_median_log10_ratio'],**events,'mean_btuB_expression_final':mean_btu,'_series':series})
 if m['stage']=='C': stage_c_metrics(h,base)
def one(entry,expected_image_digest=None):
 cfg=json.loads((ROOT/entry['input_relpath']).read_text()); m=cfg['_campaign']; p=output_for(m['stage'],entry['array_index'],entry)
 base={'run_id':entry['run_id'],'stage':m['stage'],'arm':m['arm'],'seed':cfg['seed'],'output_status':'missing','output_path':str(p) if p else None,'analysis_error':None,'model_baseline_sha':m['model_baseline_sha'],'execution_source_sha_expected':m['execution_source_sha'],'container_image_digest_expected':expected_image_digest,'container_image_digest_observed':None,'container_image_digest_canonical':None,'container_image_digest_match':None}
 for k,v in m['axes'].items(): base['axis_'+k]=v
 if not p:return base
 temp=None
 try:
  h,temp=open_h5(p)
  with h: run_metrics(h,cfg,m,base,expected_image_digest=expected_image_digest)
 except Exception as e: base['output_status']='invalid';base['analysis_error']=f'{type(e).__name__}: {e}'
 finally:
  if temp: temp.unlink(missing_ok=True)
 return base
def public_row(r): return {k:v for k,v in r.items() if not k.startswith('_')}
def write_csv(path,rows):
 keys=sorted({k for r in rows for k in r});
 with path.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def paired_contrast(r,ctrl,label):
 t_common=min(r['t_end_s'],ctrl['t_end_s'])
 rw=window_metrics(r.get('_series') or [],t_common,TAIL_S); cw=window_metrics(ctrl.get('_series') or [],t_common,TAIL_S)
 return {'stage':r['stage'],'run_id':r['run_id'],'control_run_id':ctrl['run_id'],'seed':r['seed'],'contrast':label,'t_common_s':t_common,'window_s':TAIL_S,'slope_log10_ratio_per_h_treatment':rw['slope_log10_ratio_per_h'],'slope_log10_ratio_per_h_control':cw['slope_log10_ratio_per_h'],'tail_median_log10_ratio_treatment':rw['tail_median_log10_ratio'],'tail_median_log10_ratio_control':cw['tail_median_log10_ratio'],'delta_slope_log10_ratio_per_h':None if rw['slope_log10_ratio_per_h'] is None or cw['slope_log10_ratio_per_h'] is None else rw['slope_log10_ratio_per_h']-cw['slope_log10_ratio_per_h'],'delta_tail_median_log10_ratio':None if rw['tail_median_log10_ratio'] is None or cw['tail_median_log10_ratio'] is None else rw['tail_median_log10_ratio']-cw['tail_median_log10_ratio'],'samples_treatment':rw['samples'],'samples_control':cw['samples']}
READABLE=('complete','terminated')
def control_for(r,complete,idx):
 if r['arm']!='producer': return None,None
 ctrl=None; label=None
 if r['stage']=='A': ctrl=idx.get(('A','null',r['seed'],r.get('axis_kd_corrinoid_btuB_mol_m3'),None)); label='producer_minus_null'
 elif r['stage']=='C': ctrl=next((x for x in complete if x['stage']=='C' and x['arm']=='shared_null' and x['seed']==r['seed']),None); label='producer_minus_shared_null'
 elif r['stage']=='D': ctrl=next((x for x in complete if x['stage']=='D' and x['arm']=='plasmid_free_null' and x['seed']==r['seed']),None); label='producer_minus_same_image_plasmid_free_null'
 return ctrl,label
def paired_rows(complete,cm):
 idx={(r['stage'],r['arm'],r['seed'],r.get('axis_kd_corrinoid_btuB_mol_m3'),r.get('axis_amplitude')):r for r in complete}; pairs=[]
 exp_img=canonical_image_digest(cm.get('container_image_digest'))
 for r in complete:
  ctrl,label=control_for(r,complete,idx)
  if ctrl:
   pair=paired_contrast(r,ctrl,label)
   r_can=r.get('container_image_digest_canonical'); c_can=ctrl.get('container_image_digest_canonical')
   if exp_img is not None:
    img_both=bool(r.get('container_image_digest_match') and ctrl.get('container_image_digest_match') and r_can==c_can)
   elif r_can is not None or c_can is not None:
    img_both=bool(r_can is not None and r_can==c_can)
   else:
    img_both=None
   pair.update({'execution_source_sha_expected':r.get('execution_source_sha_expected'),'container_image_digest':cm.get('container_image_digest'),'container_image_digest_expected':cm.get('container_image_digest'),'container_image_digest_treatment':r.get('container_image_digest_observed'),'container_image_digest_control':ctrl.get('container_image_digest_observed'),'container_image_digest_match_both':img_both,'same_stage_control':ctrl['stage']==r['stage'],'execution_source_sha_match_both':bool(r.get('execution_source_sha_match') and ctrl.get('execution_source_sha_match'))})
   pairs.append(pair)
 return pairs
def _q_provenance_failed(q, exp_img):
 if not all(r['output_status'] in READABLE for r in q):
  return False
 return any(not r.get('execution_source_sha_match') or r.get('chemistry_placement')!='device_delivery' or (exp_img is not None and not r.get('container_image_digest_match')) for r in q)
def _c_transport_blocked(cgood):
 return len(cgood)==12 and any(not r.get('btuB_grid_present') or r.get('source_centered_profile_status','').startswith('BLOCKED') for r in cgood)
def _apply_image_digest_gates(stages, gates):
 for s in 'ABCD':
  sgood=[r for r in stages[s] if r['output_status'] in READABLE]
  if sgood and len(sgood)==len(stages[s]) and any(not r.get('container_image_digest_match') for r in sgood) and not gates[s]['status'].startswith('FAIL_'):
   gates[s]['status']='FAIL_CONTAINER_IMAGE_PROVENANCE'
def provenance_gate_overrides(stages,gates,expected_image_digest=None):
 exp_img=canonical_image_digest(expected_image_digest)
 q=stages['Q']
 if _q_provenance_failed(q, exp_img): gates['Q']['status']='FAIL_PROVENANCE_OR_PLACEMENT'
 cgood=[r for r in stages['C'] if r['output_status'] in READABLE]
 if _c_transport_blocked(cgood): gates['C']['status']='BLOCKED_TRANSPORT_PROVENANCE'
 dgood=[r for r in stages['D'] if r['output_status'] in READABLE]
 if len(dgood)==15 and any(not r.get('execution_source_sha_match') for r in dgood): gates['D']['status']='FAIL_EXECUTION_SOURCE_PROVENANCE'
 if len(dgood)==15 and sum(r['arm']=='plasmid_free_null' for r in dgood)!=3: gates['D']['status']='BLOCKED_MISSING_SAME_IMAGE_NULLS'
 if exp_img is not None:
  _apply_image_digest_gates(stages, gates)
def gate_statuses(rows,expected_image_digest=None):
 stages={s:[r for r in rows if r['stage']==s] for s in 'QABCD'}; gates={}
 for s in 'QABCD':
  miss=sum(r['output_status'] not in READABLE for r in stages[s]); gates[s]={'status':'BLOCKED_MISSING_OUTPUTS' if miss else 'READY_FOR_SCIENTIFIC_REVIEW','expected':len(stages[s]),'missing_or_invalid':miss}
 provenance_gate_overrides(stages,gates,expected_image_digest=expected_image_digest)
 return gates
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--results-dir',type=Path,default=ROOT/'analysis');a=ap.parse_args();a.results_dir.mkdir(parents=True,exist_ok=True)
 cm=json.loads((G/'campaign_manifest.json').read_text()); exp_img=cm.get('container_image_digest'); rows=[one(e,expected_image_digest=exp_img) for e in cm['runs']]; pub=[public_row(r) for r in rows]
 write_csv(a.results_dir/'run_metrics.csv',pub);(a.results_dir/'run_metrics.json').write_text(json.dumps(pub,indent=2,allow_nan=False)+'\n')
 complete=[r for r in rows if r['output_status'] in READABLE]; missing=[public_row(r) for r in rows if r['output_status'] not in READABLE]
 pairs=paired_rows(complete,cm)
 write_csv(a.results_dir/'paired_metrics.csv',pairs);(a.results_dir/'paired_metrics.json').write_text(json.dumps(pairs,indent=2)+'\n')
 gates=gate_statuses(rows,expected_image_digest=exp_img)
 report={'campaign_id':cm['campaign_id'],'runs_total':len(rows),'outputs_readable':len(complete),'missing_or_invalid':len(missing),'gates':gates,'interpretation':'Sequential scientific gates require review of all seed-level rows; this analyzer never auto-promotes downstream stages. Paired deltas use a shared calendar window ending at t_common_s. realized_lysis_per_division uses integer cumulative_divisions_by_type[1] when present.'}
 (a.results_dir/'missing_outputs.json').write_text(json.dumps(missing,indent=2)+'\n');(a.results_dir/'gate_status.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));return 0
if __name__=='__main__': raise SystemExit(main())
