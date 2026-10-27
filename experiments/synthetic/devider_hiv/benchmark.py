#!/usr/bin/env python3
"""Seven-strain HIV truth of the devider benchmark, through the PCR chain of the minor-haplotype libraries.

See README.md for the predeclared design and scoring definitions.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
import re
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]           # the Duplo checkout
WS = Path(os.environ.get('WORKSPACE', REPO.parent))   # folder holding Duplo, data/ and RAmpSim/
DATA_DIR = Path(os.environ.get('DATA_DIR', WS / 'data'))
DATA = DATA_DIR / 'devider_hiv7'
RAMPSIM = Path(os.environ.get('RAMPSIM', WS / 'RAmpSim/target/release/read_sim'))
ROOT = REPO / 'results/devider_hiv7'
SYN = REPO / 'experiments/synthetic'
GENOMES = ['OR483999.1','OR483988.1','OR483990.1','OR483987.1','OR484006.1','OR484012.1','OR483993.1']
RATIOS = [20,10,9,7,5,3,1]
REFERENCE = 'OR483991.1'
SEEDS = (2026, 2027, 2028)
ARMS = ('pre_dedup', 'duplo', 'picard')

def fasta(path):
    seqs = {}; name = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]; seqs[name] = ''
        elif name:
            seqs[name] += line.strip().upper()
    return seqs

def sha(path):
    h = hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()

def command(args, log=None):
    print('RUN', ' '.join(map(str,args)), flush=True)
    if log:
        with open(log,'w') as f: subprocess.run(list(map(str,args)),stdout=f,stderr=subprocess.STDOUT,check=True)
    else: subprocess.run(list(map(str,args)),check=True)

def conditions(seed):
    return [(f'pcr_acc{a:03d}_s{seed}',700,a) for a in (90,95,99)]

def rvhaplo_tasks():
    """The 27 RVHaplo runs, (condition, arm): every PCR library and arm, in the order the jobs ran them."""
    return [(c, arm) for seed in SEEDS for c,_,_ in conditions(seed) for arm in ARMS]

def initialize():
    DATA.mkdir(exist_ok=True); ROOT.mkdir(parents=True,exist_ok=True)
    seqs = fasta(DATA/'genomes.download.fasta')
    assert set(seqs)==set(GENOMES+[REFERENCE])
    assert all(len(s)>8000 and set(s)<=set('ACGT') for s in seqs.values())
    original = fasta(DATA_DIR/'devider-test/hiv_snaketest/ref.fa')
    assert seqs[REFERENCE]==original[REFERENCE], 'NCBI reference differs from authors reference'
    for g,s in seqs.items(): (DATA/f'{g}.fasta').write_text(f'>{g}\n{s}\n')
    (DATA/'truth.fasta').write_text(''.join(f'>{g}\n{seqs[g]}\n' for g in GENOMES))
    (DATA/'reference.fasta').write_text(f'>{REFERENCE}\n{seqs[REFERENCE]}\n')
    manifest = dict(repository='https://github.com/bluenote-1577/devider-test',
        commit=subprocess.check_output(['git','-C',str(DATA_DIR/'devider-test'),'rev-parse','HEAD'],text=True).strip(),
        source_config='hiv_snaketest/config.yaml:setup1', genomes=GENOMES, ratios=RATIOS,
        alignment_reference=REFERENCE, scipy_version='1.16.2',
        seeds=[2026,2027,2028], pcr_founders=20000,pcr_reads=200000,
        files={p.name:sha(p) for p in DATA.glob('*.fasta')})
    (DATA/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
    # The task lists the slurm/synthetic/devider_hiv_*.sh jobs read (they can also regenerate them).
    (ROOT/'prepare_tasks.tsv').write_text(''.join(f'pcr\t{seed}\n' for seed in SEEDS))
    (ROOT/'rvhaplo_tasks.tsv').write_text(''.join(f'{c}\t{arm}\n' for c,arm in rvhaplo_tasks()))
    print('Initialized 9 libraries, 27 RVHaplo tasks')

def fragments(seed):
    """Same RAmpSim sampler as minor benchmark; length-correct weights for molecule ratio."""
    d=ROOT/f'pcr_s{seed}'; d.mkdir(parents=True,exist_ok=True)
    if (d/'fragments.complete').exists(): return
    seqs=fasta(DATA/'truth.fasta')
    (d/'no_probes.sam').write_text('@HD\tVN:1.6\n'+''.join(f'@SQ\tSN:{g}\tLN:{len(seqs[g])}\n' for g in GENOMES))
    (d/'probe_mult.tsv').write_text('')
    (d/'seqids.txt').write_text(''.join(f'{g}\t{g}\n' for g in GENOMES))
    (d/'abundances.txt').write_text(''.join(f'{g}\t{r/len(seqs[g]):.15g}\n' for g,r in zip(GENOMES,RATIOS)))
    command([RAMPSIM,'--ref-path',DATA/'truth.fasta','--sam-path',d/'no_probes.sam',
        '--out-path',d/'fragments.fa','--abundances',d/'abundances.txt','--seqids',d/'seqids.txt',
        '--mult-file',d/'probe_mult.tsv','--temperature','60','--nfrag','20000','--split','0',
        '--flen','700','--lognorm-sd','0.4'],d/'rampsim.log')
    command(['python',SYN/'datagen/assign_founders.py','--fragments',d/'fragments.fa',
             '--out-fasta',d/'founders.fa','--out-tsv',d/'founders.tsv'])
    rows=list(csv.DictReader(open(d/'founders.tsv'),delimiter='\t'))
    assert len(rows)==20000
    counts=collections.Counter(r['seq_id'] for r in rows)
    (d/'molecule_truth.json').write_text(json.dumps({g:counts[g]/20000 for g in GENOMES},indent=2)+'\n')
    (d/'fragments.sha256').write_text(sha(d/'fragments.fa')+'  fragments.fa\n')
    (d/'fragments.complete').touch()

def pcr_truth(seed):
    for c,_,accuracy in conditions(seed):
        d=ROOT/c
        rows=list(csv.DictReader(open(d/'truth.tsv'),delimiter='\t'))
        founders={r['founder_id']:r['seq_id'] for r in rows}
        counts=collections.Counter(founders.values())
        abund={g:counts[g]/len(founders) for g in GENOMES}
        (d/'truth.json').write_text(json.dumps(dict(kind='PCR',abundance_basis='distinct observed founder molecules',
            abundances=abund,all_founder_abundances=json.loads((ROOT/f'pcr_s{seed}'/'molecule_truth.json').read_text()),
            observed_founders=len(founders),reads=len(rows),seed=seed,accuracy=accuracy),indent=2)+'\n')

def projected(seq,ref):
    import edlib
    rc=seq.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
    candidates=[(edlib.align(s,ref,mode='HW',task='path'),s) for s in (seq,rc)]
    a,s=min(candidates,key=lambda x:x[0]['editDistance'])
    t=a['locations'][0][0]; q=0; calls={}
    for n,op in re.findall(r'(\d+)([=XID])',a['cigar']):
        n=int(n)
        if op in '=X':
            for k in range(n): calls[t+k]=s[q+k]
            t+=n; q+=n
        elif op=='I': q+=n
        else: t+=n
    return calls, a['editDistance'], s

def score(tasks=None, prefix='rvhaplo'):
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    ref=fasta(DATA/'reference.fasta')[REFERENCE]
    true=fasta(DATA/'truth.fasta'); vectors={g:projected(s,ref)[0] for g,s in true.items()}
    sites=[p for p in range(len(ref)) if all(v.get(p) in 'ACGT' if v.get(p) else False for v in vectors.values())
           and len({v[p] for v in vectors.values()})>1]
    assert sites
    summaries=[]; details=[]
    lines = Path(tasks).read_text().splitlines() if tasks else [f'{c} {arm}' for c, arm in rvhaplo_tasks()]
    for task in lines:
        c,arm=task.split(); d=ROOT/c; run=d/'rvhaplo'/arm/'runs'/REFERENCE
        row=dict(condition=c,arm=arm,true_haplotypes=7,informative_snps=len(sites))
        if not Path(str(run)+'.done').exists():
            row['status']='unfinished'; summaries.append(row); continue
        truth=json.loads((d/'truth.json').read_text())
        file=run/'rvhaplo_haplotypes.fasta'; haps=fasta(file) if file.exists() else {}
        row.update(status='ok' if haps else 'no_haplotypes',predicted_haplotypes=len(haps),haplotype_count_error=len(haps)-7)
        costs=[]; info=[]
        for name,s in haps.items():
            calls,_,oriented=projected(s,ref); covered=[p for p in sites if calls.get(p) in ('A','C','G','T')]
            errors=[sum(calls[p]!=vectors[g][p] for p in covered)/len(covered) if covered else 1 for g in GENOMES]
            breadth=len(calls)/len(ref); snp_fraction=len(covered)/len(sites)
            valid=[breadth>=.8 and snp_fraction>=.8 and e<=.1 for e in errors]
            costs.append([e+(0 if good else 100) for e,good in zip(errors,valid)])
            abundance=float(re.search(r'abundance_([0-9.eE+-]+)',name).group(1))
            info.append((name,errors,valid,breadth,snp_fraction,abundance))
        matched={}; recovered=0
        if costs:
            ii,jj=linear_sum_assignment(np.array(costs))
            matched={int(i):int(j) for i,j in zip(ii,jj) if info[int(i)][2][int(j)]}
            recovered=len(matched)
        estimated={g:0.0 for g in GENOMES}
        for i,(name,errors,valid,breadth,snp_fraction,ab) in enumerate(info):
            j=matched.get(i)
            if j is not None: estimated[GENOMES[j]]=ab
            details.append(dict(condition=c,arm=arm,prediction=name,matched_truth=GENOMES[j] if j is not None else '',
                closest_truth=GENOMES[min(range(7),key=lambda k:errors[k])],
                snp_error=min(errors),reference_breadth=breadth,snp_breadth=snp_fraction,abundance=ab))
        row.update(recovered_haplotypes=recovered,unmatched_predictions=len(haps)-recovered,
            rarest_recovered=int(6 in matched.values()),all_seven_recovered=int(recovered==7),
            abundance_l1=sum(abs(estimated[g]-truth['abundances'][g]) for g in GENOMES),
            abundance_truth_basis=truth['abundance_basis'])
        summaries.append(row)
    for name,rows in [(f'{prefix}_summary.tsv',summaries),(f'{prefix}_matches.tsv',details)]:
        cols=list(dict.fromkeys(k for r in rows for k in r))
        with open(ROOT/name,'w') as f:
            w=csv.DictWriter(f,fieldnames=cols,delimiter='\t'); w.writeheader(); w.writerows(rows)
    print('Scored',len(summaries),'tasks;',collections.Counter(r['status'] for r in summaries))

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('action',choices=['init','fragments','pcr_truth','score']); ap.add_argument('--seed',type=int)
    # score only: another task list (the depth-control arms, depth_control_tasks.txt rewritten as
    # '<condition> <arm>') and output prefix, so the 27-run tables are left as they are.
    ap.add_argument('--tasks'); ap.add_argument('--prefix',default='rvhaplo')
    a=ap.parse_args()
    if a.action=='init': initialize()
    elif a.action=='score': score(a.tasks, a.prefix)
    else: globals()[a.action](a.seed)
