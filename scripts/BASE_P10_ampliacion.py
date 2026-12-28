#!/usr/bin/env python3
"""Independent synthetic benchmarks: D/D+, PSMC replicates and DILS input preparation.
No private research input. Does not install or download software. DILS inference not run.
"""
import argparse, csv, hashlib, json, math, os, random, shutil, subprocess, sys, tarfile, tempfile, time
from pathlib import Path

POPS=('POP_A','POP_B','POP_C','Outgroup')
SEED=914027

def table(path, header, rows):
    with path.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)

def weights(a,b,c):
    return ((1-a)*b*c,a*(1-b)*c,a*(1-b)*(1-c),(1-a)*b*(1-c))

def statistics(v):
    a,b,c,d=v
    return ((a-b)/(a+b) if a+b else None,(a-b+c-d)/(a+b+c+d) if a+b+c+d else None)

def total(rows):return tuple(sum(row[i] for row in rows) for i in range(4))

def jackknife(rows,idx):
    if len(rows)<2:return None
    t=total(rows);loo=[statistics(tuple(t[i]-r[i] for i in range(4)))[idx] for r in rows]
    if any(x is None for x in loo):return None
    m=sum(loo)/len(loo);return math.sqrt((len(loo)-1)/len(loo)*sum((x-m)**2 for x in loo))

def selftest():
    assert weights(0,1,1)==(1,0,0,0)
    assert weights(1,0,1)==(0,1,0,0)
    assert weights(1,0,0)==(0,0,1,0)
    assert weights(0,1,0)==(0,0,0,1)
    assert statistics((10,10,15,15))==(0,0)
    assert statistics((20,10,20,10))==(1/3,1/3)
    assert statistics((0,0,0,0))==(None,None)
    assert jackknife([(1,1,1,1),(2,2,2,2)],1)==0
    print('PASS: site-pattern weights, D/D+, undefined denominators, block jackknife')

def simulate(w):
    import msprime as m
    ev=w/'evidence'; r=1e-8; mu=1e-8
    def four(pulse):
        d=m.Demography()
        for p in (*POPS,'AB','ABC','ROOT'):d.add_population(name=p,initial_size=10000)
        if pulse:d.add_mass_migration(time=1500,source='POP_B',dest='POP_C',proportion=.35)
        d.add_population_split(time=10000,derived=['POP_A','POP_B'],ancestral='AB')
        d.add_population_split(time=13000,derived=['AB','POP_C'],ancestral='ABC')
        d.add_population_split(time=100000,derived=['ABC','Outgroup'],ancestral='ROOT');d.sort_events();return d
    rows=[]; summ=[]
    for si,scenario in enumerate(('ILS_only','pulse_introgression')):
        folder=w/scenario;folder.mkdir(); L=100000; nblocks=80; sample_ids=[f'Sample_{i+1:03d}' for i in range(8)]
        (folder/'sets.tsv').write_text(''.join(f'{s}\t{POPS[i//2]}\n' for i,s in enumerate(sample_ids)))
        (folder/'tree.nwk').write_text('(((POP_A,POP_B),POP_C),Outgroup);\n')
        counts=[];accepted=0;excluded=0
        with (folder/'simulated.vcf').open('w') as f:
            f.write('##fileformat=VCFv4.2\n'+''.join(f'##contig=<ID={i+1},length={L}>\n' for i in range(nblocks))+'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(sample_ids)+'\n')
            for b in range(nblocks):
                seed=SEED+si*10000+b*2
                ts=m.sim_ancestry(samples={p:2 for p in POPS},ploidy=2,demography=four(si==1),sequence_length=L,recombination_rate=r,random_seed=seed)
                mts=m.sim_mutations(ts,rate=mu,model=m.BinaryMutationModel(),random_seed=seed+1)
                nodes=list(mts.samples()); idx={int(n):i for i,n in enumerate(nodes)}
                groups=[[idx[int(n)] for n in mts.samples(population=mts.population(i).id)] for i in range(4)]
                assert all(len(g)==4 for g in groups)
                c=[0.]*4; num=0; skip=0
                for v in mts.variants():
                    g=[int(x) for x in v.genotypes];o=[g[i] for i in groups[3]]
                    if len(set(o))!=1:skip+=1;continue
                    if o[0]:g=[1-x for x in g]
                    p=[sum(g[j] for j in group)/4 for group in groups[:3]]
                    c=[x+y for x,y in zip(c,weights(*p))]
                    # Actual diploids, preserve within-individual pairing by tskit individual.
                    gt=[]
                    for group in groups:
                        pair={}
                        for j in group:pair.setdefault(mts.node(nodes[j]).individual,[]).append(g[j])
                        assert len(pair)==2 and all(len(x)==2 for x in pair.values())
                        gt.extend('|'.join(map(str,x)) for _,x in sorted(pair.items()))
                    if len(set(g))<2:continue
                    f.write('\t'.join(map(str,[b+1,int(v.site.position)+1,'.','A','G','.','PASS','.','GT',*gt]))+'\n');num+=1
                accepted+=num;excluded+=skip;counts.append(c);rows.append((scenario,b+1,*c,*statistics(c),num,skip))
        t=total(counts); d,dp=statistics(t);summ.append((scenario,*t,d,dp,jackknife(counts,0),jackknife(counts,1),accepted,excluded))
    table(ev/'D_Dplus_blocks.tsv',['scenario','block','ABBA','BABA','BAAA','ABAA','D','Dplus','polarized_variable_sites','outgroup_polymorphic_excluded'],rows)
    table(ev/'D_Dplus_summary.tsv',['scenario','ABBA','BABA','BAAA','ABAA','D','Dplus','D_SE','Dplus_SE','polarized_variable_sites','outgroup_polymorphic_excluded'],summ)
    # PSMC: three independent 60 Mb diploid realizations, each split over three chromosomes.
    d=m.Demography();d.add_population(name='POP_A',initial_size=10000);d.add_population_parameters_change(time=2000,initial_size=2000,population='POP_A');d.add_population_parameters_change(time=8000,initial_size=12000,population='POP_A')
    meta=[]
    for rep in range(3):
        f=w/f'psmc_rep{rep+1}.psmcfa'
        with f.open('w') as out:
            for ch in range(3):
                L=20000000;seed=SEED+30000+rep*100+2*ch
                ts=m.sim_ancestry(samples={'POP_A':1},ploidy=2,demography=d,sequence_length=L,recombination_rate=r,random_seed=seed)
                mts=m.sim_mutations(ts,rate=mu,model=m.BinaryMutationModel(),random_seed=seed+1)
                bins=bytearray(b'T')*(L//100);het=0
                for v in mts.variants():
                    if v.genotypes[0]!=v.genotypes[1]:bins[int(v.site.position)//100]=ord('K');het+=1
                out.write(f'>chr{ch+1:02d}\n');out.writelines(bins[i:i+60].decode()+'\n' for i in range(0,len(bins),60));meta.append((rep+1,ch+1,L,het,bins.count(ord('K'))))
    table(ev/'psmc_simulation.tsv',['replicate','chromosome','length_bp','heterozygous_sites','heterozygous_bins'],meta)
    # DILS two-population input: four independent model-specific multilocus datasets.
    di=w/'DILS_inputs';di.mkdir();manifest=[]
    for j,model in enumerate(('SI','IM','AM','SC')):
        d=m.Demography()
        for p in ('POP_A','POP_B','ANCESTRAL'):d.add_population(name=p,initial_size=10000)
        rate=0.0001
        if model in ('IM','SC'):d.set_symmetric_migration_rate(['POP_A','POP_B'],rate)
        if model=='SC':d.add_symmetric_migration_rate_change(time=6000,populations=['POP_A','POP_B'],rate=0)
        if model=='AM':d.add_symmetric_migration_rate_change(time=12000,populations=['POP_A','POP_B'],rate=rate)
        d.add_population_split(time=25000,derived=['POP_A','POP_B'],ancestral='ANCESTRAL');d.sort_events()
        f=di/(model+'.fas');n=0;polymorphic=0
        with f.open('w') as out:
            for locus in range(200):
                seed=SEED+40000+j*1000+locus*2
                ts=m.sim_ancestry(samples={'POP_A':6,'POP_B':6},ploidy=2,demography=d,sequence_length=1000,recombination_rate=r,random_seed=seed)
                mts=m.sim_mutations(ts,rate=mu,model=m.JC69(),random_seed=seed+1)
                nodes=list(mts.samples());idx={int(x):k for k,x in enumerate(nodes)}
                # Independent artificial reference at invariant sites; ancestral base at variant sites.
                rng=random.Random(seed+2);ref=bytearray(''.join(rng.choices('ACGT',k=1000)).encode()); seq=[bytearray(ref) for _ in nodes]
                for v in mts.variants():
                    for k,g in enumerate(v.genotypes):seq[k][int(v.site.position)]=ord(v.alleles[g])
                polymorphic+=mts.num_sites
                for popid,pop in enumerate(('POP_A','POP_B')):
                    pairs={}
                    for node in mts.samples(population=popid):pairs.setdefault(mts.node(int(node)).individual,[]).append(idx[int(node)])
                    assert len(pairs)==6 and all(len(x)==2 for x in pairs.values())
                    for ind,(_,pair) in enumerate(sorted(pairs.items()),1):
                        for allele,k in enumerate(pair,1):out.write(f'>locus{locus+1:04d}|{pop}|{pop}_Sample_{ind:03d}|allele{allele}\n{seq[k].decode()}\n');n+=1
        assert n==4800
        manifest.append((model,200,1000,6,6,n,polymorphic,25000,rate if model!='SI' else 0,12000 if model=='AM' else 6000 if model=='SC' else 'NA'))
        # Configuration based on documented CLI; local installation/version needs verification.
        cfg=di/(model+'.yaml')
        cfg.write_text(f'''mail_address: user@example.org
infile: {json.dumps(str(f))}
region: noncoding
nspecies: 2
nameA: POP_A
nameB: POP_B
nameOutgroup: NA
lightMode: TRUE
useSFS: 0
config_yaml: {json.dumps(str(cfg))}
timeStamp: synthetic_{model}
population_growth: constant
modeBarrier: bimodal
max_N_tolerated: 0.0
Lmin: 100
nMin: 6
mu: 0.00000001
rho_over_theta: 1.0
N_min: 1000
N_max: 50000
Tsplit_min: 5000
Tsplit_max: 100000
M_min: 0.1
M_max: 20
''')
    table(ev/'DILS_input_manifest.tsv',['model','loci','bp_per_locus','diploids_A','diploids_B','fasta_records','variant_sites_sum','split_generations','migration_rate_when_active','migration_change_generations'],manifest)
    (ev/'simulation_design.json').write_text(json.dumps({'msprime':m.__version__,'seed_base':SEED,'mutation_rate':mu,'recombination_rate':r,'four_population':{'blocks':80,'block_bp':100000,'diploids_per_population':2,'split_AB':10000,'split_ABC':13000,'split_outgroup':100000,'pulse_backward_source':'POP_B','pulse_backward_destination':'POP_C','pulse_time':1500,'pulse_proportion':.35,'outgroup_filter':'fixed allele; orient A to outgroup; exclude polymorphic outgroup'},'psmc':{'replicates':3,'chromosomes_each':3,'bp_each':20000000,'truth':[[0,2000,10000],[2000,8000,2000],[8000,None,12000]],'bin_bp':100},'DILS':{'models':['SI','IM','AM','SC'],'loci':200,'length_bp':1000,'diploids_per_population':6,'Ne':10000,'split':25000,'migration_rate':rate,'AM_backward_start':12000,'SC_backward_end':6000,'inference':'not executed'}},indent=2)+'\n')

def parse_psmc(raw):
    rounds=raw.read_text(errors='replace').split('RD\t');last=next((x for x in reversed(rounds) if '\nRS\t' in x),'');tr=next((x.split() for x in last.splitlines() if x.startswith('TR\t')),[])
    if len(tr)<3:raise ValueError('Missing final TR')
    n0=float(tr[1])/(4*100*1e-8);curve=[]
    for line in last.splitlines():
        z=line.split()
        if z and z[0]=='RS' and len(z)>=4:curve.append((float(z[2])*2*n0,float(z[3])*n0))
    if not curve or any(not math.isfinite(x) or not math.isfinite(y) or y<=0 for x,y in curve):raise ValueError('Invalid curve')
    return curve

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--env-root',type=Path);p.add_argument('--out',type=Path);p.add_argument('--threads',type=int,default=4);p.add_argument('--self-test',action='store_true');p.add_argument('--worker',type=Path);a=p.parse_args()
    if a.worker:simulate(a.worker);return
    selftest()
    if a.self_test:return
    if not a.env_root or not a.out or not 1<=a.threads<=8:p.error('Provide --env-root, --out, threads 1–8')
    env=a.env_root.resolve();a.out.mkdir(parents=True,exist_ok=True);w=Path(tempfile.mkdtemp(prefix='P10_extended_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=a.out.resolve()));ev=w/'evidence';ev.mkdir();status=[];conda=shutil.which('conda')
    def note(stage,state,detail):status.append((stage,state,detail));print(stage,state,detail,flush=True)
    def prefix(e):return [conda,'run','--no-capture-output','-p',str(e)] if e and conda else []
    def run(stage,cmd,cwd,timeout=1800):
        try:
            with (ev/(stage+'.log')).open('w') as f:rc=subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT,timeout=timeout,env={**os.environ,'OMP_NUM_THREADS':str(a.threads),'OPENBLAS_NUM_THREADS':str(a.threads),'MKL_NUM_THREADS':str(a.threads)}).returncode
            note(stage,'PASS' if rc==0 else 'FAIL',f'Exit {rc}');return rc==0
        except (OSError,subprocess.TimeoutExpired) as e:note(stage,'FAIL',type(e).__name__);return False
    try:
        # Only installation paths, never scan thesis or copy its files. Limit directory depth and elapsed time.
        discovered=[]; roots=[env/'Dsuite',env/'Dsuit',env/'dils_env',Path.home()/'Escritorio'/'Programas',Path.home()/'Programas',env.parent/'Programas',Path('/opt'),Path('/usr/local/bin'),Path.home()/'.local'/'bin']
        for name in ('Dsuite','dsuite','DILS_2pop.sh','Snakefile_2pop','Run_DILS.sh'):
            x=shutil.which(name)
            if x:discovered.append((name,x))
        deadline=time.monotonic()+45
        for root in roots:
            if not root.is_dir():continue
            for current,dirs,files in os.walk(root,followlinks=False):
                if time.monotonic()>deadline:break
                depth=len(Path(current).relative_to(root).parts);dirs[:]=[d for d in dirs if depth<6 and d not in {'.git','pkgs','share','lib','lib64','include','resultados','data','database','databases','__pycache__'}]
                for name in files:
                    if name in {'Dsuite','dsuite','DILS_2pop.sh','Snakefile_2pop','Run_DILS.sh'}:discovered.append((name,str(Path(current)/name)))
        discovered=sorted(set(discovered));table(ev/'installation_candidates_PRIVATE.tsv',['name','path'],discovered)
        mp=None;py=None
        try:import msprime;py=sys.executable
        except ImportError:pass
        if not py and conda:
            for e in [env/n for n in ('slimtrees','slim_env','dils_env','numpy','psmc','reseq_env')]:
                if not (e/'bin'/'python').is_file():continue
                try:
                    if subprocess.run(prefix(e)+['python','-c','import msprime'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=45).returncode==0:mp=e;py='python';break
                except (OSError,subprocess.TimeoutExpired):pass
        if not py:note('simulation','SKIP','msprime not located');return
        if not run('simulation',prefix(mp)+[py,Path(__file__).resolve(),'--worker',w],w,3600):return
        note('DILS_inputs','PASS','Four synthetic model-specific alignments and YAML templates; no DILS inference')
        note('D_Dplus','PASS','Calculated allele-frequency patterns; assess signal and uncertainty separately')
        ds=None;dsenv=None
        for n in ('Dsuite','Dsuit','reseq_env'):
            for exe in ('Dsuite','dsuite'):
                candidate=env/n/'bin'/exe
                if os.access(candidate,os.X_OK):ds=str(candidate);dsenv=env/n;break
            if ds:break
        if not ds:
            for name,path in discovered:
                if name.lower()=='dsuite' and os.access(path,os.X_OK):ds=path;break
        if ds:
            for scenario in ('ILS_only','pulse_introgression'):
                d=w/scenario
                if run('Dsuite_'+scenario,prefix(dsenv)+[ds,'Dtrios','-t','tree.nwk','-o','demo','simulated.vcf','sets.tsv'],d,900):
                    files=list(d.glob('demo*.txt'))+list(d.glob('sets*tree.txt'))
                    for f in files:shutil.copyfile(f,ev/(scenario+'_'+f.name))
                    if not files:note('Dsuite_'+scenario+'_output','FAIL','No expected output files')
        else:note('Dsuite','SKIP','No executable found in bounded search')
        ps=env/'psmc'; pc=prefix(ps)+['psmc'] if conda and (ps/'bin'/'psmc').is_file() else ([shutil.which('psmc')] if shutil.which('psmc') else [])
        curves=[]
        if pc:
            for i in range(1,4):
                output=w/f'psmc_rep{i}.psmc';stage=f'PSMC_rep{i}'
                if run(stage,pc+['-N25','-t15','-r5','-p','4+10*2+4+6','-o',output,w/f'psmc_rep{i}.psmcfa'],w,1800):
                    try:
                        curve=parse_psmc(output);curves.extend((i,t,n) for t,n in curve);shutil.copyfile(output,ev/output.name);note(stage+'_curve','PASS',f'{len(curve)} finite points; max Ne {max(n for t,n in curve):.3g}')
                    except (ValueError,OSError) as e:note(stage+'_curve','FAIL',str(e))
            table(ev/'psmc_replicate_curves.tsv',['replicate','generations_backward','estimated_Ne'],curves)
        else:note('PSMC','SKIP','Executable absent')
        note('DILS_inference','PENDING','Verify installed entrypoint and version before running ABC; no analysis claimed')
    finally:
        table(ev/'stage_status.tsv',['stage','status','note'],status)
        arc=Path(str(w)+'.tar.gz')
        with tarfile.open(arc,'w:gz') as t:t.add(ev,arcname='evidence')
        Path(str(arc)+'.sha256').write_text(hashlib.sha256(arc.read_bytes()).hexdigest()+'  '+arc.name+'\n');print(arc,flush=True)
if __name__=='__main__':main()
