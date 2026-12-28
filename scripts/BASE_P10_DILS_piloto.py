#!/usr/bin/env python3
"""Private, bounded pilot of local DILS on the synthetic AM dataset only.
Runs documented DILS components in a new workspace; never invokes the legacy
launcher, never submits cluster jobs, never modifies the installation.
"""
import argparse, concurrent.futures, csv, hashlib, json, os, re, shutil, signal, subprocess, sys, tarfile, tempfile, time
from pathlib import Path

MODELS = ['SC_1M_1N','SC_1M_2N','SC_2M_1N','SC_2M_2N','AM_1M_1N','AM_1M_2N','AM_2M_1N','AM_2M_2N','IM_1M_1N','IM_1M_2N','IM_2M_1N','IM_2M_2N','SI_1N','SI_2N']
MSARGS={
'SI':'-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -ej tbs 2 1 -eN tbs tbs',
'AM':'-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -ema tbs 2 0 tbs tbs 0 -ej tbs 2 1 -eN tbs tbs',
'IM':'-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -m 1 2 tbs -m 2 1 tbs -ej tbs 2 1 -eN tbs tbs',
'SC':'-t tbs -r tbs tbs -I 2 tbs tbs 0 -m 1 2 tbs -m 2 1 tbs -n 1 tbs -n 2 tbs -eM tbs 0 -ej tbs 2 1 -eN tbs tbs'}

def validate_fasta(path):
    seen=set(); counts={}; h=None; seq=[]
    def flush():
        if h is None:return
        if h in seen:raise ValueError('Duplicate sequence ID')
        seen.add(h); m=re.fullmatch(r'(locus\d{4})\|(POP_[AB])\|(POP_[AB]_Sample_\d{3})\|allele([12])',h)
        if not m or not m[3].startswith(m[2]+'_'):raise ValueError('Unexpected non-synthetic identifier')
        if len(''.join(seq))!=1000 or set(''.join(seq))-set('ACGT'):raise ValueError('Unexpected sequence length/alphabet')
        counts.setdefault((m[1],m[2]),set()).add((m[3],m[4]))
    with path.open() as f:
        for line in f:
            line=line.strip()
            if line.startswith('>'):flush();h=line[1:];seq=[]
            elif h is not None:seq.append(line)
            else:raise ValueError('Invalid FASTA')
    flush()
    expected={(f'locus{i:04d}',pop):{(f'{pop}_Sample_{j:03d}',str(k)) for j in range(1,7) for k in (1,2)} for i in range(1,201) for pop in ('POP_A','POP_B')}
    if counts!=expected or len(seen)!=4800:raise ValueError('Synthetic sample/locus design does not match expected 200 x 24')
    return len(seen)

def command(args, cwd, log, env, seconds, stdin=None, stdout=None):
    args=[str(x) for x in args]
    with log.open('ab') as err:
        err.write(('$ '+repr(args)+'\n').encode());err.flush()
        fi=stdin.open('rb') if stdin else None; fo=stdout.open('wb') if stdout else None
        try:
            p=subprocess.Popen(args,cwd=cwd,env=env,stdin=fi,stdout=fo or err,stderr=err,start_new_session=True)
            try:rc=p.wait(timeout=seconds)
            except subprocess.TimeoutExpired:
                os.killpg(p.pid,signal.SIGKILL);p.wait();rc=124
                err.write(b'TIMEOUT\n')
            err.write(('exit='+str(rc)+'\n').encode());return rc==0
        except OSError as e:
            err.write((str(e)+'\n').encode());return False
        finally:
            if fi:fi.close()
            if fo:fo.close()

def nonempty(p):return p.is_file() and p.stat().st_size>0

def rows(p):
    with p.open() as f:return sum(bool(x.strip()) for x in f)

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--root',type=Path,required=True);a.add_argument('--previous',type=Path,required=True);a.add_argument('--env-root',type=Path,required=True);a.add_argument('--dils-bin',type=Path,required=True);a.add_argument('--threads',type=int,default=4);a.add_argument('--simulations',type=int,default=250);a.add_argument('--batches',type=int,default=2);x=a.parse_args()
    if not 1<=x.threads<=8 or not 50<=x.simulations<=1000 or not 1<=x.batches<=5:a.error('bounds: threads 1-8, simulations 50-1000, batches 1-5')
    root=x.root.resolve();base=root/'resultados/BASE';prev=x.previous.resolve();base.mkdir(parents=True,exist_ok=True)
    if prev.parent!=base.resolve() or not prev.name.startswith('P10_extended_'):a.error('Expected synthetic P10_extended directory in resultados/BASE')
    w=Path(tempfile.mkdtemp(prefix='P10_DILS_pilot_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=base));ev=w/'evidence';ev.mkdir();logs=ev/'logs_PRIVATE';logs.mkdir();status=[];jobs=[]
    D=x.dils_bin.resolve();E=x.env_root.resolve();py=E/'dils_env/bin/python';env=os.environ.copy();env.update({'PATH':str(E/'dils_env/bin')+':'+env.get('PATH',''),'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','NUMEXPR_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1'})
    def note(stage,ok,detail):
        status.append((stage,ok,detail));print(stage,ok,detail,flush=True)
    def run(stage,args,cwd=w,seconds=600,stdin=None,stdout=None,custom_env=None):return command(args,cwd,logs/(stage+'.log'),custom_env or env,seconds,stdin,stdout)
    def candidates(names):
        out=[]
        for n in names:
            v=shutil.which(n,path=env['PATH'])
            if v:out.append(Path(v))
            out.extend(sorted(E.glob('*/bin/'+n)))
        return list(dict.fromkeys(p.resolve() for p in out if p.is_file() and os.access(p,os.X_OK)))
    def select_python(scripts,need_numpy=False):
        # Prefer the installed Python 3 for this locally adapted workflow. Test actual syntax without writing .pyc.
        choices=[py]+candidates(['pypy','pypy3','python2','python3'])
        for p in dict.fromkeys(choices):
            if not os.access(p,os.X_OK):continue
            code='import sys; '+('import numpy; ' if need_numpy else '')+'[compile(open(p,"rb").read(),p,"exec") for p in sys.argv[1:]]'
            if run('interpreter_probe', [p,'-c',code,*scripts],seconds=30):return p
        return None
    try:
        f=prev/'DILS_inputs/AM.fas';n=validate_fasta(f);note('synthetic_input','PASS',f'{n} records; 200 loci; 12 sequences per population per locus')
        local_f=w/'AM.fas';shutil.copyfile(f,local_f);cfg=w/'AM.yaml';stamp='synthetic_AM';project=w/stamp
        # No legacy YAML or biological input is read. Priors are independent synthetic examples.
        cfg.write_text('\n'.join(['mail_address: user@example.org','infile: AM.fas','region: noncoding','nspecies: 2','nameA: POP_A','nameB: POP_B','nameOutgroup: NA','lightMode: TRUE','useSFS: 0','config_yaml: AM.yaml','timeStamp: synthetic_AM','population_growth: constant','modeBarrier: bimodal','max_N_tolerated: 0.0','Lmin: 100','nMin: 12','mu: 0.00000001','rho_over_theta: 1.0','N_min: 1000','N_max: 50000','Tsplit_min: 5000','Tsplit_max: 100000','M_min: 0.1','M_max: 20'])+'\n')
        shutil.copyfile(cfg,ev/'AM.yaml')
        (ev/'design.json').write_text(json.dumps({'scenario':'AM','synthetic':True,'loci':200,'haplotypes_per_population':12,'model_variants':MODELS,'multilocus_per_batch':x.simulations,'batches_per_variant':x.batches,'max_workers':x.threads,'random_forest_trees':250,'pilot_only':True,'simulated_AM_migration_ceases_generations_ago':12000,'simulated_split_generations_ago':25000,'note':'Reduced training budget. DILS version-specific prior boundaries must be checked before parameter-recovery interpretation. Not a calibrated demographic inference.'},indent=2)+'\n')
        prep=D/'fasta2ABC_2pops.py';obs=D/'mscalc_2pop_observedDataset_SFS.py';prior=D/'priorgen_2pop.py';calc=D/'mscalc_2pop_SFS.py';rf=D/'model_comp_2pop_allModels.R'
        if not all(p.is_file() for p in (prep,obs,prior,calc,rf)):raise RuntimeError('Required DILS components not found in specified installation')
        pprep=select_python([prep,obs]);pprior=select_python([prior],True);pcalc=select_python([calc]);note('interpreters','PASS' if all((pprep,pprior,pcalc)) else 'PARTIAL','Compatible syntax/import checks; runtime compatibility not guaranteed')
        if not pprep:raise RuntimeError('No compatible interpreter for preprocessing')
        if not run('fasta2ABC',[pprep,prep,'AM.fas',stamp,'POP_A','POP_B','NA','noncoding','100','0.0','12','25000','0.00000001','1.0',D],seconds=600):raise RuntimeError('fasta2ABC failed')
        ms=project/'POP_A_POP_B.ms';bp=project/'bpfile';nl=project/'nLoci.txt'
        if not all(nonempty(p) for p in (ms,bp,nl)):raise RuntimeError('Missing preprocessing output')
        nloc=int(nl.read_text().strip());bpl=bp.read_text().splitlines()
        if nloc!=200 or len(bpl)<6 or len(bpl[1].split())!=nloc or any(int(k)!=12 for ln in bpl[2:4] for k in ln.split()) or any(len(ln.split())!=nloc for ln in bpl[2:6]):raise RuntimeError('Unexpected retained loci or sample counts in bpfile')
        note('fasta2ABC','PASS',f'{nloc} retained loci; verified 12 sequences per population')
        if not run('observed_stats',[pprep,obs,stamp,'0'],seconds=600,stdin=ms):raise RuntimeError('Observed summary statistics failed')
        for name in ('ABCstat_global.txt','ABCstat_loci.txt','ABCjsfs.txt','bpfile','nLoci.txt','POP_A_POP_B_infos.txt'):
            p=project/name
            if nonempty(p):shutil.copyfile(p,ev/name)
        if not all(nonempty(project/n) for n in ('ABCstat_global.txt','ABCstat_loci.txt','ABCjsfs.txt')):raise RuntimeError('Missing observed summary statistics')
        note('observed_stats','PASS','Observed DILS summary statistics written')
        if not pprior or not pcalc:raise RuntimeError('No compatible interpreter for reference simulations')
        ms_candidates=[D/'msnsam',*candidates(['msnsam'])]
        msbin=next((p for p in ms_candidates if p.is_file() and os.access(p,os.X_OK)),None)
        if not msbin:raise RuntimeError('msnsam not found in DILS bin or inspected environments')
        note('msnsam','PASS','Executable located; simulation test follows')
        rscript=None
        for rp in [*candidates(['Rscript']),Path('/usr/bin/Rscript')]:
            if os.access(rp,os.X_OK) and run('R_probe',[rp,'-e','stopifnot(requireNamespace("abcrf",quietly=TRUE),requireNamespace("viridis",quietly=TRUE)); print(packageVersion("abcrf"))'],seconds=60):rscript=rp;break
        if not rscript:raise RuntimeError('Rscript with abcrf and viridis unavailable; stop before costly simulations')
        note('R_dependencies','PASS','abcrf and viridis load')
        def simulate_one(task):
            model,i=task;label=f'{model}_{i}';cwd=project/'modelComp'/label;cwd.mkdir(parents=True,exist_ok=True);shutil.copyfile(bp,cwd/'bpfile');l=logs/(label+'.log');tmp_prior=cwd/'prior_stream.tmp';tmp_ms=cwd/'ms_stream.tmp'
            start=time.monotonic();ok=False;detail='';nrows=0
            try:
                if not command([pprior,prior,model,x.simulations,cfg],cwd,l,env,600,stdout=tmp_prior):raise RuntimeError('prior generator failed')
                if not nonempty(cwd/'priorfile.txt') or rows(cwd/'priorfile.txt')!=x.simulations+1:raise RuntimeError('priorfile incomplete')
                if not command([msbin,'tbs',x.simulations*nloc,*MSARGS[model.split('_')[0]].split()],cwd,l,env,900,stdin=tmp_prior,stdout=tmp_ms):raise RuntimeError('msnsam failed')
                if not command([pcalc,calc,'0'],cwd,l,env,900,stdin=tmp_ms):raise RuntimeError('summary statistics failed')
                if not nonempty(cwd/'ABCstat.txt'):raise RuntimeError('ABCstat.txt missing')
                nrows=rows(cwd/'ABCstat.txt')-1
                if nrows!=x.simulations:raise RuntimeError(f'Unexpected number of simulation rows: {nrows}')
                ok=True;detail='complete reference batch'
            except Exception as exc:detail=str(exc)
            finally:
                if ok:
                    tmp_prior.unlink(missing_ok=True);tmp_ms.unlink(missing_ok=True)
            return model,i,'PASS' if ok else 'FAIL',nrows,round(time.monotonic()-start,2),detail
        tasks=[(m,i) for m in MODELS for i in range(x.batches)]
        # Gate the large run on one actual reference batch, so a common failure never fans out.
        first=simulate_one(tasks[0]);jobs.append(first);print('First batch:',first,flush=True)
        if first[2]!='PASS':raise RuntimeError('First reference batch failed; remaining batches not launched')
        with concurrent.futures.ThreadPoolExecutor(max_workers=x.threads) as pool:
            for result in pool.map(simulate_one,tasks[1:]):jobs.append(result);print('Reference batch:',result,flush=True)
        if any(j[2]!='PASS' for j in jobs):raise RuntimeError('One or more reference batches failed; model comparison not run')
        note('reference_table','PASS',f'{len(jobs)} batches, {sum(j[3] for j in jobs)} multilocus simulations')
        # Match the installed Snakefile modelComparison arguments; no full targets rule (which deletes its work directory).
        if not run('modelComparison',[rscript,rf,'nameA=POP_A','nameB=POP_B',f'timeStamp={stamp}','nMin=12','sub_dir_sim=modelComp',f'nSubdir={x.batches}','ntree=250','ncores=2','useSFS=0','population_growth=constant','modeBarrier=bimodal',f'binpath={D}'],seconds=1800):raise RuntimeError('DILS model comparison failed')
        for name in ('report_POP_A_POP_B.txt','best_model.txt','hierarchical_models.txt'):
            p=project/'modelComp'/name
            if nonempty(p):shutil.copyfile(p,ev/name)
        for name in ('sfs_plot.pdf','sfs_table.txt'):
            p=project/name
            if nonempty(p):shutil.copyfile(p,ev/name)
        if not all(nonempty(ev/n) for n in ('best_model.txt','hierarchical_models.txt','report_POP_A_POP_B.txt')):raise RuntimeError('Incomplete model comparison outputs')
        note('modelComparison','PASS','Pilot model comparison completed; not parameter inference or statistical calibration')
    except Exception as exc:note('pilot','BLOCKED',str(exc))
    finally:
        for name,header,data in [('stage_status.tsv',['stage','status','note'],status),('reference_batches.tsv',['model','batch','status','simulations','seconds','note'],jobs)]:
            with (ev/name).open('w',newline='') as f:wr=csv.writer(f,delimiter='\t',lineterminator='\n');wr.writerow(header);wr.writerows(data)
        archive=Path(str(w)+'.tar.gz')
        with tarfile.open(archive,'w:gz') as t:t.add(ev,arcname='evidence')
        h=hashlib.sha256(archive.read_bytes()).hexdigest();Path(str(archive)+'.sha256').write_text(f'{h}  {archive.name}\n');print('PRIVATE REVIEW PACKAGE:',archive,flush=True)
    return 0 if any(s[0]=='modelComparison' and s[1]=='PASS' for s in status) else 1

if __name__=='__main__':sys.exit(main())
