#!/usr/bin/env python3
import argparse,json
from pathlib import Path
import pandas as pd
from statsmodels.stats.multitest import multipletests
p=argparse.ArgumentParser(); p.add_argument('--config',required=True); a=p.parse_args()
c=json.load(open(a.config)); out=Path(c['outdir'])
def chroms(v): return list(range(1,23)) if v=='1-22' else [int(x) for x in v.split(',') if x.strip()]
requested=chroms(c['chromosomes']); available=[]; missing=[]; incomplete=[]
for ch in requested:
 d=out/f'work/07_chr_scans/chr{ch}'; r=d/f'chr{ch}_gwas.tsv.gz'; f=d/'variant_flow.tsv'; done=d/'.done'
 if r.exists() and r.stat().st_size>0 and f.exists() and f.stat().st_size>0 and done.exists(): available.append(ch)
 elif r.exists() or f.exists() or done.exists(): incomplete.append(ch)
 else: missing.append(ch)
if not available: raise SystemExit('ERROR: No completed chromosome outputs found.')
pd.DataFrame([{'CHR':ch,'status':'included' if ch in available else 'incomplete_output' if ch in incomplete else 'missing'} for ch in requested]).to_csv(out/'tables/chromosome_inclusion_status.tsv',sep='	',index=False)
df=pd.concat([pd.read_csv(out/f'work/07_chr_scans/chr{ch}/chr{ch}_gwas.tsv.gz',sep='	') for ch in available],ignore_index=True)
for pc in ['p_g_linear','p_g2_poly','p_model_compare']:
 q='q_'+pc; df[q]=float('nan'); m=df[pc].notna()
 if m.any(): df.loc[m,q]=multipletests(df.loc[m,pc],method='fdr_bh')[1]
df=df.sort_values(['CHR','BP'])
df.to_csv(out/'sumstats/combined_gwas.tsv.gz',sep='	',index=False,compression='gzip')
add=['CHR','BP','SNP_ID','A1','A2','N','N_eligible','call_rate','MAF','geno0','geno1','geno2','beta_g_linear','se_g_linear','p_g_linear','q_p_g_linear','r2_linear','adjr2_linear']
non=['CHR','BP','SNP_ID','A1','A2','N','N_eligible','call_rate','MAF','geno0','geno1','geno2','beta_g_poly','se_g_poly','p_g_poly','beta_g2_poly','se_g2_poly','p_g2_poly','q_p_g2_poly','p_model_compare','q_p_model_compare','r2_linear','r2_poly','adjr2_linear','adjr2_poly','delta_r2']
df[add].to_csv(out/'sumstats/additive_gwas.tsv.gz',sep='	',index=False,compression='gzip')
df[non].to_csv(out/'sumstats/nonlinear_gwas.tsv.gz',sep='	',index=False,compression='gzip')
df.nsmallest(100,'p_g_linear').to_csv(out/'tables/top_additive_hits.tsv',sep='	',index=False)
df.nsmallest(100,'p_g2_poly').to_csv(out/'tables/top_nonlinear_hits.tsv',sep='	',index=False)
df[df.p_g_linear<c['genomewide_threshold']].to_csv(out/'tables/genomewide_significant_additive.tsv',sep='	',index=False)
df[df.p_g2_poly<c['genomewide_threshold']].to_csv(out/'tables/genomewide_significant_nonlinear.tsv',sep='	',index=False)
flows=pd.concat([pd.read_csv(out/f'work/07_chr_scans/chr{ch}/variant_flow.tsv',sep='	') for ch in available],ignore_index=True)
flows.to_csv(out/'tables/variant_flow_by_chromosome.tsv',sep='	',index=False)
s=flows.drop(columns=['CHR']).sum(numeric_only=True).to_frame().T
s['n_chromosomes_included']=len(available); s['chromosomes_included']=','.join(map(str,available)); s['chromosomes_missing']=','.join(map(str,missing)); s['chromosomes_incomplete']=','.join(map(str,incomplete))
s.to_csv(out/'tables/variant_flow_summary.tsv',sep='	',index=False)
print('Included:',','.join(map(str,available))); print('Missing:',','.join(map(str,missing)) or 'none'); print('Incomplete:',','.join(map(str,incomplete)) or 'none'); print('Variants merged:',len(df))
