"""Check the reported component identities, bounds, file hashes, and storage limit."""
from pathlib import Path
from fractions import Fraction
import csv
import hashlib
import json
from likelihood import HERE, DATA, dump


def digest(p):
    with p.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


if __name__=='__main__':
    read=lambda n:json.loads((HERE/n).read_text())
    m=read('manifest.json');s=read('summary.json')
    for name,sha in m['input_sha256'].items():
        if digest(DATA/name)!=sha:raise ValueError(name)
    for name,sha in m['output_sha256'].items():
        if digest(HERE/name)!=sha:raise ValueError(name)
    rows=list(csv.DictReader((HERE/'components.csv').open()))
    combos=set();maxdiff=0
    for row in rows:
        cat=row['fit_catalog'];chi=float(row['chi2'])
        total=sum(float(row[key]) for key in ('Plik_high','low_TT','lensing','DESI','cal_prior','tau_prior',cat))
        maxdiff=max(maxdiff,abs(chi-total))
        if abs(chi-total)>1.e-8 or abs((chi-s['sky']['reference_LCDM'][cat])-float(row['delta_LCDM']))>1.e-8:
            raise ValueError('Component mismatch.')
        combos.add((row['family'],cat,row['fixed_H0']))
    if len(rows)!=len(combos) or len(rows)!=14*4*3:raise ValueError('Incomplete model grid.')
    for key,values in s['unrestricted'].items():
        lo,hi=map(Fraction,s['unrestricted_rational'][key])
        if lo>hi or list(map(Fraction,map(str,values)))!=[lo,hi]:raise ValueError('Inconsistent bracket.')
    for key,item in s['smooth_lower'].items():
        if item['lower_chi2']>s['smooth_upper'][key]['upper_chi2']:raise ValueError('Inconsistent slope bracket.')
    for key,res in s['proofs'].items():
        js=res['javascript']
        if (not res['python']['ok'] or not js['ok'] or '7/7' not in res['tamper']
            or js['negative_tests_total']!=8 or js['negative_tests_rejected']!=8
            or js['claim']!=res['python']['claim'] or res['raw_data_admitter']!='passed'):
            raise ValueError(key)
    endpoint=s['compensated_step']
    lo,hi=map(Fraction,endpoint['minimum_K_times_width'])
    for width,bracket in endpoint['minimum_K_by_width'].items():
        l,h=map(Fraction,bracket)
        if not l*Fraction(width)<=lo<=hi<=h*Fraction(width):raise ValueError('Inconsistent width bracket.')
    nbytes=sum(p.stat().st_size for p in HERE.rglob('*') if p.is_file())
    if nbytes>=25_000_000:raise ValueError('Experiment storage limit exceeded.')
    if '100'+'%' in (HERE/'REPORT.md').read_text():raise ValueError('Unpermitted report wording.')
    dump('audit.json',dict(verified_component_rows=len(rows),largest_sum_roundoff=maxdiff,
        input_files_verified=len(m['input_sha256']),artifacts_verified=len(m['output_sha256']),
        verified_certificate_pairs=len(s['proofs']),python_mutations_rejected=7*len(s['proofs']),
        javascript_negative_cases_rejected=sum(r['javascript']['negative_tests_rejected'] for r in s['proofs'].values()),
        directory_bytes_before_audit=nbytes))
    print('Audit passed.',len(rows),'component rows;',nbytes,'bytes.')
