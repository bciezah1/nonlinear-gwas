#!/usr/bin/env python3
import argparse
import json
from pathlib import Path
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument('--config', required=True)
a = p.parse_args()

c = json.load(open(a.config))
out = Path(c['outdir'])
df = pd.read_csv(out / 'sumstats/combined_gwas.tsv.gz', sep='\t')
st = pd.read_csv(out / 'tables/chromosome_inclusion_status.tsv', sep='\t')

inc = st.loc[st.status == 'included', 'CHR'].astype(str).tolist()
mis = st.loc[st.status == 'missing', 'CHR'].astype(str).tolist()
bad = st.loc[st.status == 'incomplete_output', 'CHR'].astype(str).tolist()

pd.DataFrame([{
    'outcome': c['outcome'],
    'n_chromosomes_requested': len(st),
    'n_chromosomes_included': len(inc),
    'chromosomes_included': ','.join(inc),
    'chromosomes_missing': ','.join(mis),
    'chromosomes_incomplete': ','.join(bad),
    'n_variants_tested': len(df),
    'n_additive_genomewide': int((df.p_g_linear < c['genomewide_threshold']).sum()),
    'n_nonlinear_genomewide': int((df.p_g2_poly < c['genomewide_threshold']).sum()),
    'min_p_additive': df.p_g_linear.min(),
    'min_p_nonlinear': df.p_g2_poly.min(),
    'partial_genome_result': len(inc) < len(st),
    'relatedness_modeled': False,
    'genotype_imputation': False
}]).to_csv(out / 'tables/run_summary.tsv', sep='\t', index=False)

lines = [
    'Relatedness is not modeled.',
    'No phenotype, covariate, PC, or genotype imputation was performed.'
]
if len(inc) < len(st):
    lines += [
        'Step 3 used only available completed chromosomes.',
        'Included chromosomes: ' + ','.join(inc),
        'Missing chromosomes: ' + (','.join(mis) or 'none'),
        'Incomplete chromosomes: ' + (','.join(bad) or 'none'),
        'FDR and genome-wide summaries apply only to included chromosomes.'
    ]

(out / 'reproduce/analysis_warning.txt').write_text('\n'.join(lines) + '\n')
