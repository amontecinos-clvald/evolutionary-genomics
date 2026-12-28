#!/usr/bin/env python3
"""Exploratory conditional ABC-RF parameter estimates using existing DILS tables.
No upstream workflows, new simulations, thesis inputs, installation changes or SLURM.
This is an independent regression wrapper, not the full native DILS estimator.
"""
import argparse,csv,hashlib,json,os,shutil,signal,subprocess,sys,tarfile,tempfile,time
from pathlib import Path
MODELS=('AM_1M_1N','AM_2M_2N')
R_CODE=r'''
args <- commandArgs(trailingOnly=TRUE)
model <- args[1]; src <- args[2]; out <- args[3]; workers <- as.integer(args[4])
suppressPackageStartupMessages(library(abcrf))
set.seed(12093)
readtab <- function(p) read.table(p,header=TRUE,check.names=FALSE,stringsAsFactors=FALSE)
obs <- readtab(file.path(src,'ABCstat_global.txt'))
stopifnot(nrow(obs)==1)
S <- list(); P <- list()
for (i in 0:1) {
  b <- file.path(src,'modelComp',paste0(model,'_',i))
  S[[i+1]] <- readtab(file.path(b,'ABCstat.txt'))
  P[[i+1]] <- readtab(file.path(b,'priorfile.txt'))
  stopifnot(nrow(S[[i+1]])==250,nrow(P[[i+1]])==250)
}
s <- do.call(rbind,S); p <- do.call(rbind,P)
stopifnot(nrow(s)==nrow(p),!anyDuplicated(names(s)),!anyDuplicated(names(p)))
# Same broad exclusions as DILS get_parameters_2pop.R; explicit named intersection
# and finite/variance checks avoid positional matching and zero-column errors.
cols <- intersect(names(obs),names(s)); cols <- cols[!grepl('(^dataset$|min|max|successive|pearson|ss_sf|ss_noSf|noSs_sf|noSs_noSf)',cols)]
cols <- cols[vapply(cols,function(n) is.numeric(obs[[n]]) && is.numeric(s[[n]]) && is.finite(obs[[n]][1]),logical(1))]
stopifnot(length(cols)>=3)
valid <- Reduce(`&`,lapply(s[cols],is.finite)) & Reduce(`&`,lapply(p,is.finite))
s <- s[valid,,drop=FALSE]; p <- p[valid,,drop=FALSE]
stopifnot(nrow(s)>=400)
cols <- cols[vapply(cols,function(n) sd(c(s[[n]],obs[[n]]))>=1e-5 && sd(s[[n]])>0,logical(1))]
stopifnot(length(cols)>=3)
x <- s[,cols,drop=FALSE]; target <- obs[,cols,drop=FALSE]
names(x) <- make.names(cols,unique=TRUE); names(target) <- names(x)
write.table(data.frame(statistic=cols),file.path(out,'predictors.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(c(paste('abcrf',packageVersion('abcrf')),paste('training_rows',nrow(x)),paste('predictors',ncol(x))),file.path(out,'run_info.txt'))
truth <- c(N1=10000,N2=10000,Na=10000,Tsplit=25000,Tam=12000)
Nref <- 25000
res <- list()
for (param in names(p)) {
  y <- p[[param]]
  if (!is.numeric(y) || any(!is.finite(y)) || sd(y)==0) next
  data <- data.frame(parameter=y,x,check.names=FALSE)
  fit <- regAbcrf(parameter~.,data,ntree=250,paral=workers>1,ncores=workers)
  est <- predict(fit,target,data,paral=workers>1,ncores=workers)
  q <- as.numeric(est$quantiles)
  stopifnot(length(q)==2,length(est$expectation)==1,all(is.finite(c(q,est$expectation))))
  scale <- if(param %in% c('N1','N2','Na')) Nref else if(param %in% c('Tsplit','Tam','Tsc')) 4*Nref else 1
  t <- if(param %in% names(truth)) unname(truth[param]) else NA_real_
  res[[param]] <- data.frame(model=model,parameter=param,training_rows=nrow(x),posterior_mean=as.numeric(est$expectation)*scale,q025=q[1]*scale,q975=q[2]*scale,prior_min=min(y)*scale,prior_max=max(y)*scale,truth=t,units=if(param %in% c('N1','N2','Na')) 'diploid_individuals' else if(param %in% c('Tsplit','Tam','Tsc')) 'generations' else 'native_DILS_parameter')
  write.table(do.call(rbind,res),file.path(out,'parameter_estimates.tsv'),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
}
stopifnot(all(c('N1','N2','Na','Tsplit','Tam') %in% names(res)))
writeLines('PASS',file.path(out,'COMPLETE'))
'''

def count_data(p):
    with p.open() as f: return sum(bool(l.strip()) for l in f)-1

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--pilot',type=Path,required=True);a.add_argument('--rscript',type=Path,required=True);a.add_argument('--threads',type=int,default=2);x=a.parse_args()
    if not 1<=x.threads<=4:a.error('threads must be 1-4')
    pilot=x.pilot.resolve(); base=pilot.parent
    if not pilot.name.startswith('P10_DILS_pilot_') or base.name!='BASE':a.error('Expected synthetic pilot directory under resultados/BASE')
    w=Path(tempfile.mkdtemp(prefix='P10_DILS_parameters_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=base));ev=w/'evidence';ev.mkdir();status=[]
    def record(model,state,note):status.append((model,state,note));print(model,state,note,flush=True)
    try:
        design=json.loads((pilot/'evidence/design.json').read_text());src=pilot/'synthetic_AM';best=(pilot/'evidence/best_model.txt').read_text().strip()
        if not (design['synthetic'] is True and design['scenario']=='AM' and design['loci']==200 and design['haplotypes_per_population']==12 and design['multilocus_per_batch']==250 and design['batches_per_variant']==2 and best=='AM_2M_2N'):raise ValueError('Unexpected pilot design')
        if not x.rscript.is_file() or not os.access(x.rscript,os.X_OK):raise ValueError('Rscript not executable')
        obs=src/'ABCstat_global.txt'; archived=pilot/'evidence/ABCstat_global.txt'
        if not obs.is_file() or obs.read_bytes()!=archived.read_bytes() or count_data(obs)!=1:raise ValueError('Observed table missing or differs from validated evidence')
        # Existing reference tables are read only. Do not run old launchers.
        for m in MODELS:
            for b in range(2):
                for fn in ('ABCstat.txt','priorfile.txt'):
                    p=src/'modelComp'/f'{m}_{b}'/fn
                    if not p.is_file() or count_data(p)!=250:raise ValueError(f'Invalid reference table {m}/{b}/{fn}')
        (ev/'method.txt').write_text('Independent conditional ABC-RF regression using DILS reference simulations. 250 trees, 500 rows per variant before finite filtering. No neural network, second-round posterior simulation or GOF. Estimates are exploratory, not validated parameter recovery. The generating scenario has homogeneous Ne and migration; the selected variant assumes heterogeneity.\n')
        (ev/'design.json').write_text(json.dumps({'synthetic':True,'models':MODELS,'simulations_per_model':500,'trees':250,'threads':x.threads,'Nref':25000,'truth':{'N1':10000,'N2':10000,'Na':10000,'Tsplit':25000,'Tam':12000}},indent=2)+'\n')
        script=w/'conditional.R';script.write_text(R_CODE)
        env=os.environ.copy();env.update({'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','R_DEFAULT_PACKAGES':'datasets,utils,grDevices,graphics,stats,methods'})
        for m in MODELS:
            out=ev/m;out.mkdir();log=w/(m+'_PRIVATE.log')
            with log.open('wb') as f:
                proc=subprocess.Popen([str(x.rscript.resolve()),'--vanilla',str(script),m,str(src),str(out),str(x.threads)],cwd=w,env=env,stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
                try:rc=proc.wait(timeout=1800)
                except subprocess.TimeoutExpired:os.killpg(proc.pid,signal.SIGKILL);proc.wait();rc=124
            if rc==0 and (out/'COMPLETE').is_file():record(m,'PASS','Conditional ABC-RF parameter estimation completed')
            else:record(m,'FAIL',f'R exit {rc}; see private log');shutil.copyfile(log,ev/log.name)
    except Exception as e:record('preflight','BLOCKED',str(e))
    finally:
        with (ev/'stage_status.tsv').open('w',newline='') as f:
            wr=csv.writer(f,delimiter='\t',lineterminator='\n');wr.writerow(['model','status','note']);wr.writerows(status)
        ar=Path(str(w)+'.tar.gz')
        with tarfile.open(ar,'w:gz') as t:t.add(ev,arcname='evidence')
        Path(str(ar)+'.sha256').write_text(hashlib.sha256(ar.read_bytes()).hexdigest()+'  '+ar.name+'\n');print('PRIVATE REVIEW PACKAGE:',ar,flush=True)
    return 0 if len(status)==2 and all(s[1]=='PASS' for s in status) else 1

if __name__=='__main__':sys.exit(main())
