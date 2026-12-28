#!/usr/bin/env python3
"""Independent synthetic evolutionary-genomics benchmark. No research inputs."""
import argparse,csv,hashlib,itertools,json,math,random,re,shutil,subprocess,sys,tarfile,tempfile,time
from pathlib import Path
SEED=803127
POPS=('POP_A','POP_B','POP_C','Outgroup')
BASES='TCAG'
CODE=dict(zip(map(''.join,itertools.product(BASES,repeat=3)), 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
SENSE=[x for x,y in CODE.items() if y!='*']

def table(path,head,rows):
    with path.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head);w.writerows(rows)

def patterns(scenario):
    """Controlled site patterns, not a genealogy or migration simulation."""
    r=random.Random(SEED+(scenario=='excess')); blocks=[]
    for i in range(40):
        abba=r.randint(15,35)+(25 if scenario=='excess' else 0)
        baba=r.randint(15,35)
        bbaa=100
        seq=['ABBA']*abba+['BABA']*baba+['BBAA']*bbaa;r.shuffle(seq);blocks.append(seq)
    return blocks

def dstat(blocks):
    counts=[(b.count('ABBA'),b.count('BABA')) for b in blocks];a=sum(x for x,y in counts);b=sum(y for x,y in counts)
    d=(a-b)/(a+b);loo=[((a-x)-(b-y))/((a-x)+(b-y)) for x,y in counts];mean=sum(loo)/len(loo);se=math.sqrt((len(loo)-1)/len(loo)*sum((x-mean)**2 for x in loo))
    z=d/se if se else float('nan');return a,b,d,se,z,math.erfc(abs(z)/math.sqrt(2))

def write_vcf(folder,blocks):
    samples=[(f'Sample_{i*4+j+1:03d}',p) for i,p in enumerate(POPS) for j in range(4)]
    (folder/'sets.tsv').write_text(''.join(f'{s}\t{p}\n' for s,p in samples));(folder/'tree.nwk').write_text('(((POP_A,POP_B),POP_C),Outgroup);\n')
    with (folder/'patterns.vcf').open('w') as f:
        f.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=4000000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(s for s,p in samples)+'\n')
        for i,block in enumerate(blocks):
            for j,pat in enumerate(block):
                gt=[g for x in pat for g in [('0/0' if x=='A' else '1/1')]*4];pos=i*100000+j*100+1
                f.write('\t'.join(map(str,[1,pos,'.','A','G','.','PASS','.','GT',*gt]))+'\n')

def mutate(codons,r,p_syn,p_non):
    result=[]
    for c in codons:
        u=r.random();kind='syn' if u<p_syn else 'non' if u<p_syn+p_non else None
        if kind:
            opts=[x for x in SENSE if sum(a!=b for a,b in zip(c,x))==1 and (CODE[x]==CODE[c])==(kind=='syn')]
            if opts:c=r.choice(opts)
        result.append(c)
    return result

def codon_alignment():
    r=random.Random(SEED+8);anc=[r.choice(SENSE) for _ in range(900)]
    ab=mutate(anc,r,.05,.04);out={ 'TAXON_A':mutate(ab,r,.10,.035), 'TAXON_B':mutate(ab,r,.10,.035), 'TAXON_C':mutate(anc,r,.10,.25), 'TAXON_D':mutate(anc,r,.10,.035)}
    return {k:''.join(v) for k,v in out.items()}

def codeml_input(folder,fix):
    seq=codon_alignment();(folder/'alignment.phy').write_text(f'{len(seq)} {len(next(iter(seq.values())))}\n'+''.join(f'{k}\n{v}\n' for k,v in seq.items()));(folder/'tree.nwk').write_text('((TAXON_A,TAXON_B),TAXON_C #1,TAXON_D);\n')
    (folder/'codeml.ctl').write_text(f'''seqfile = alignment.phy\ntreefile = tree.nwk\noutfile = result.txt\nnoisy = 3\nverbose = 1\nrunmode = 0\nseqtype = 1\nCodonFreq = 2\nclock = 0\nmodel = 2\nNSsites = 0\nice = 0\nfix_kappa = 0\nkappa = 2\nfix_omega = {fix}\nomega = {1 if fix else .8}\nfix_alpha = 1\nalpha = 0\ncleandata = 1\nmethod = 0\n'''.replace('ice =','icode ='))

MSPRIME_CODE='''import msprime,sys,json
from pathlib import Path
out=Path(sys.argv[1]);L=20_000_000;mu=1e-8;r=1e-8
D=msprime.Demography();D.add_population(name="POP_A",initial_size=10000);D.add_population_parameters_change(time=2000,initial_size=2000,population="POP_A");D.add_population_parameters_change(time=8000,initial_size=12000,population="POP_A")
ts=msprime.sim_ancestry(samples={"POP_A":1},ploidy=2,demography=D,sequence_length=L,recombination_rate=r,random_seed=803128)
mts=msprime.sim_mutations(ts,rate=mu,model=msprime.BinaryMutationModel(),random_seed=803129)
bins=bytearray(b"T")*(L//100);het=0
for v in mts.variants():
 if v.genotypes[0]!=v.genotypes[1]: bins[int(v.site.position)//100]=ord("K");het+=1
with (out/"simulated.psmcfa").open("w") as f:
 f.write(">chr01\\n");f.writelines(bins[i:i+60].decode()+"\\n" for i in range(0,len(bins),60))
(out/"demography_truth.json").write_text(json.dumps({"simulator":"msprime "+msprime.__version__,"sequence_length":L,"mutation_rate":mu,"recombination_rate":r,"bin_bp":100,"heterozygous_sites":het,"heterozygous_bins":bins.count(ord("K")),"Ne_epochs_backward_generations":[[0,2000,10000],[2000,8000,2000],[8000,None,12000]]},indent=2)+"\\n")
'''

def selftest():
    null=dstat(patterns('null')); alt=dstat(patterns('excess'))
    assert abs(null[2])<.1 and alt[2]>.2 and alt[4]>3
    seq=codon_alignment();assert len(seq)==4 and all(len(v)==2700 and all(CODE[v[i:i+3]]!='*' for i in range(0,len(v),3)) for v in seq.values())
    assert seq==codon_alignment();compile(MSPRIME_CODE,'msprime','exec')
    with tempfile.TemporaryDirectory() as d:
        f=Path(d);write_vcf(f,patterns('excess'));lines=(f/'patterns.vcf').read_text().splitlines();assert len(lines[-1].split('\t'))==25;codeml_input(f,1);assert 'icode = 0' in (f/'codeml.ctl').read_text()
    print('PASS: pattern counts, null/excess controls, VCF shape, deterministic stop-free codon alignment')

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--env-root',type=Path);ap.add_argument('--out',type=Path);ap.add_argument('--threads',type=int,default=4);ap.add_argument('--self-test',action='store_true');a=ap.parse_args();selftest()
    if a.self_test:return
    if not a.env_root or not a.out or not 1<=a.threads<=8:ap.error('Specify --env-root, --out and threads 1–8')
    env=a.env_root.resolve();a.out.mkdir(parents=True,exist_ok=True);w=Path(tempfile.mkdtemp(prefix='P10_synthetic_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=a.out.resolve()));ev=w/'evidence';ev.mkdir();status=[];conda=shutil.which('conda')
    def add(s,state,note):status.append((s,state,note));print(s,state,note,flush=True)
    def locate(exe,names):
        for n in names:
            if (env/n/'bin'/exe).is_file():return n
        return None
    def run(stage,prefix,cmd,cwd,timeout=1800):
        if prefix is not None and not conda:add(stage,'SKIP','Conda executable not on PATH');return False
        call=([conda,'run','--no-capture-output','-p',str(env/prefix)] if prefix else [])+list(map(str,cmd))
        try:
            with (ev/(stage+'.log')).open('w') as f:rc=subprocess.run(call,cwd=cwd,stdout=f,stderr=subprocess.STDOUT,timeout=timeout).returncode
            add(stage,'PASS' if rc==0 else 'FAIL',f'Exit {rc}');return rc==0
        except (OSError,subprocess.TimeoutExpired) as e:add(stage,'FAIL',str(e));return False
    try:
        rows=[];ds=locate('Dsuite',['Dsuite','Dsuit','reseq_env'])
        for scenario in ('null','excess'):
            folder=w/scenario;folder.mkdir();b=patterns(scenario);write_vcf(folder,b);rows.append((scenario,*dstat(b)));table(ev/(scenario+'_blocks.tsv'),['block','ABBA','BABA','BBAA'],[(i+1,x.count('ABBA'),x.count('BABA'),x.count('BBAA')) for i,x in enumerate(b)])
            if ds or shutil.which('Dsuite'):
                if run('Dsuite_'+scenario,ds,['Dsuite','Dtrios','-t','tree.nwk','-o','test','patterns.vcf','sets.tsv'],folder,600):
                    for f in folder.glob('test*.txt'):
                        shutil.copyfile(f,ev/(scenario+'_'+f.name))
                    if not list(folder.glob('test*_tree.txt')):add('Dsuite_'+scenario+'_tree','FAIL','Expected tree output absent')
            else:add('Dsuite_'+scenario,'SKIP','Dsuite executable not located')
        table(ev/'D_expected.tsv',['scenario','ABBA','BABA','D','block_jackknife_SE','Z','two_sided_normal_p'],rows);add('site_pattern_controls','PASS','Analytical pattern-count controls; not a gene-flow simulation')
        # Coalescent simulation; do not substitute an arbitrary heterozygosity profile for demographics.
        simulator=w/'simulate_demography.py';simulator.write_text(MSPRIME_CODE);mp=None;python_here=False
        try:import msprime;python_here=True
        except ImportError:pass
        if not python_here:
            for name in ['slimtrees','slim_env','dils_env','numpy','psmc','reseq_env']:
                if conda and (env/name/'bin'/'python').is_file():
                    try:
                        if subprocess.run([conda,'run','-p',str(env/name),'python','-c','import msprime'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=45).returncode==0:mp=name;break
                    except (OSError,subprocess.TimeoutExpired):pass
        if python_here or mp:
            if run('coalescent_simulation',mp,[sys.executable if python_here else 'python',simulator,w],w,900):
                shutil.copyfile(w/'demography_truth.json',ev/'demography_truth.json');ps=locate('psmc',['psmc','reseq_env'])
                if ps or shutil.which('psmc'):
                    if run('PSMC',ps,['psmc','-N25','-t15','-r5','-p','4+10*2+4+6','-o','estimated.psmc','simulated.psmcfa'],w):
                        raw=w/'estimated.psmc'
                        if raw.is_file():
                            shutil.copyfile(raw,ev/raw.name);rounds=raw.read_text(errors='replace').split('RD\t');last=next((x for x in reversed(rounds) if '\nRS\t' in x),'');tr=next((x.split() for x in last.splitlines() if x.startswith('TR\t')),[])
                            if len(tr)>=3:
                                n0=float(tr[1])/(4*100*1e-8);curve=[]
                                for line in last.splitlines():
                                    fields=line.split()
                                    if fields and fields[0]=='RS' and len(fields)>=4:curve.append((float(fields[2])*2*n0,float(fields[3])*n0))
                                if curve and all(math.isfinite(x) and math.isfinite(y) and y>0 for x,y in curve):table(ev/'psmc_curve.tsv',['generations_backward','estimated_Ne'],curve);add('PSMC_curve','PASS','Single realization; no calibration/bootstraps')
                                else:add('PSMC_curve','FAIL','No finite positive curve recovered')
                            else:add('PSMC_curve','FAIL','Final TR record missing')
                        else:add('PSMC_curve','FAIL','Output missing')
                else:add('PSMC','SKIP','Executable not located')
        else:add('coalescent_simulation','SKIP','msprime not found; no installation attempted');add('PSMC','SKIP','Coalescent input not generated')
        ce=locate('codeml',['dnds_env','reseq_env']);fits={}
        for label,fix in [('null',1),('alternative',0)]:
            folder=w/('codon_'+label);folder.mkdir();codeml_input(folder,fix)
            if ce or shutil.which('codeml'):
                if run('codeml_'+label,ce,['codeml','codeml.ctl'],folder,900):
                    result=folder/'result.txt'
                    if result.exists():
                        text=result.read_text(errors='replace');matches=re.findall(r'lnL\([^\n]*?\):\s*([-+\d.eE]+)',text);omega=re.findall(r'w \(dN/dS\) for branches:\s*([^\n]+)',text)
                        if matches and omega:
                            fits[label]=(float(matches[-1]),omega[-1].strip());(ev/('codeml_'+label+'_summary.txt')).write_text(f'lnL\t{fits[label][0]}\nomegas\t{fits[label][1]}\n')
                        else:add('codeml_'+label+'_parse','FAIL','Could not parse likelihood or branch omegas')
                    else:add('codeml_'+label+'_parse','FAIL','Output missing')
            else:add('codeml_'+label,'SKIP','Executable not located')
        if len(fits)==2:
            lr=2*(fits['alternative'][0]-fits['null'][0]);table(ev/'codeml_comparison.tsv',['lnL_null','lnL_alt','twice_delta_lnL','chi_square_1df_p_unvalidated'],[(fits['null'][0],fits['alternative'][0],lr,math.erfc(math.sqrt(lr/2)) if lr>=0 else 'NA')]);add('codon_comparison','PASS' if lr>=0 else 'FAIL','Exploratory two-ratio fit; no biological selection claim or convergence certification')
    finally:
        table(ev/'stage_status.tsv',['stage','status','note'],status);(ev/'simulation.json').write_text(json.dumps({'seed':SEED,'D':'fixed synthetic site patterns, not simulated introgression','codon':'synthetic single-base codon changes with asymmetric mutation probabilities; not a calibrated substitution model','PSMC':'msprime bottleneck model if available; one realization'},indent=2)+'\n');arc=w.with_suffix('.tar.gz')
        with tarfile.open(arc,'w:gz') as t:t.add(ev,arcname='evidence')
        Path(str(arc)+'.sha256').write_text(hashlib.sha256(arc.read_bytes()).hexdigest()+'  '+arc.name+'\n');print(arc,flush=True)
if __name__=='__main__':main()
