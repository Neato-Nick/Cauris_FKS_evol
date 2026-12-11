#!/usr/bin/env python3
"""
Merge per-clade RECUR runs with geneo variant data to produce a combined
TSV of mutation counts and clade distributions.

Necessary to produce a key TSV output used in the lollipop plotting scripts for Pn and Ps.

Strategy
--------
For each clade:
  1. Parse RECUR TSV → one row per substitution type at each site, with
     parent/child composition frequencies and num_muts from AllSiteSubs.
  2. Count number of genotyped isolates per variant for that clade (uses outputs of identify_gene_variants.R, named "geneo").
  3. Full-outer-join: variants in genotyped isolates only get num_muts_min = 1 (RECUR only outputs recurrent mutations,
     so assume single origin); variants in RECUR only keep their event counts.

After joining per clade, bind all clades and summarize by variant:
  - sum numeric fields (n_clades, n_total, num_muts, composition freqs,
    num_muts_min) across clades
  - concatenate clade labels

Cross-clade recurrence is thus captured: a variant seen once in clade I
and once in clade III gets num_muts_min = 2 after merging even if neither
per-clade RECUR run reported recurrence.

Only tested when using amino acid variants in each isolate as the "genotype",
which is probably the desired behavior since RECUR does not estimate recurrent synonymous or intergenic mutations.

Usage
-----
python3 scripts/merge_recur_clades.py \\
    --clade I   data/recur/.../clade1.FKS1.upper.fasta.recur.tsv \\
    --clade III data/recur/.../clade3.FKS1.upper.fasta.recur.tsv \\
    --clade IV  data/recur/.../clade4.FKS1.upper.fasta.recur.tsv \\
    --geneo     data/geneo/...geneo_auto_FKS1.tsv \\
    --exclude   acuzr WC81 B16401 \\
    --output    data/recur/merged_FKS1_nummuts_geneo.tsv
"""

import argparse
import re
import sys

import pandas as pd


# ── Column-name helpers ────────────────────────────────────────────────────────

def clean_colname(s: str) -> str:
    """
    janitor::clean_names equivalent: insert underscore at camelCase boundaries,
    then lowercase and collapse non-alphanumeric runs to '_'.
    e.g. AllSiteSubs → all_site_subs, SiteComposition → site_composition
    """
    # Insert underscore before uppercase letters that follow lowercase or digits
    s = re.sub(r'(?<=[a-z0-9])([A-Z])', r'_\1', s)
    # Insert underscore before uppercase letters that are followed by lowercase (e.g. "ABCdef" → "AB_Cdef")
    s = re.sub(r'([A-Z]+)([A-Z][a-z])', r'\1_\2', s)
    s = s.lower()
    s = re.sub(r'[^a-z0-9]+', '_', s)
    return s.strip('_')


# ── RECUR parsing ──────────────────────────────────────────────────────────────

def read_recur(filepath: str) -> pd.DataFrame:
    """
    Parse a RECUR .recur.tsv file.

    Columns in → Site, Parent, Child, Recurrence, Reversion, P-Value,
                  Adjusted P-Value, AllSiteSubs, SiteComposition

    Returns a DataFrame with one row per focal (site, parent→child) pair:
      site, parent, child, recurrence, reversion, p_value, adjusted_p_value,
      all_site_subs, AA_var, parent_composition_freq, child_composition_freq
    """
    df = pd.read_csv(filepath, sep='\t', dtype=str)
    df.columns = [clean_colname(c) for c in df.columns]

    # Expand comma-separated SiteComposition into one row per allele entry
    df['site_composition'] = df['site_composition'].str.split(',')
    df = df.explode('site_composition')

    # Split "allele:freq" pairs
    sc = df['site_composition'].str.split(':', n=1, expand=True)
    df['sc_allele'] = sc[0].str.strip()
    df['sc_freq']   = pd.to_numeric(sc[1], errors='coerce')

    join_keys = ['site', 'parent', 'child', 'recurrence', 'reversion',
                 'p_value', 'adjusted_p_value', 'all_site_subs']

    # Rows where the site_composition allele matches the focal parent
    parents = df[df['parent'] == df['sc_allele']].copy()
    parents = parents.rename(columns={'sc_freq': 'parent_composition_freq'})

    # Rows where the site_composition allele matches the focal child
    children = df[df['child'] == df['sc_allele']].copy()
    children = children.rename(columns={'sc_freq': 'child_composition_freq'})

    result = parents.merge(
        children[join_keys + ['child_composition_freq']],
        on=join_keys,
        how='left'
    )

    result['AA_var'] = result['parent'] + result['site'] + result['child']

    for col in ['site', 'recurrence', 'reversion', 'p_value', 'adjusted_p_value',
                'parent_composition_freq', 'child_composition_freq']:
        if col in result.columns:
            result[col] = pd.to_numeric(result[col], errors='coerce')

    keep = join_keys + ['AA_var', 'parent_composition_freq', 'child_composition_freq']
    return result[[c for c in keep if c in result.columns]].copy()


def summarize_all_site_subs(df: pd.DataFrame) -> pd.DataFrame:
    """
    Expand AllSiteSubs to produce one row per substitution type at each site,
    then join composition frequencies for each substitution.

    AllSiteSubs format: "S>Y:38,S>F:35,S>P:18,..."
      parent_allele = char immediately before '>'
      child_allele  = char immediately after '>'
      num_muts      = integer after ':'

    Returns: site, AA_var, parent_allele, child_allele, num_muts,
             parent_composition_freq, child_composition_freq
    """
    # Composition frequencies keyed by AA_var (unique per substitution direction)
    site_comps = (
        df[['AA_var', 'parent_composition_freq', 'child_composition_freq']]
        .drop_duplicates('AA_var')
        .copy()
    )

    # Expand AllSiteSubs
    subs = df[['site', 'all_site_subs']].copy()
    subs['all_site_subs'] = subs['all_site_subs'].str.split(',')
    subs = subs.explode('all_site_subs').drop_duplicates()

    def parse_sub(s: str):
        m_p = re.search(r'.(?=>)', s)
        m_c = re.search(r'(?<=>).', s)
        m_n = re.search(r'\d+', s)
        return (
            m_p.group() if m_p else None,
            m_c.group() if m_c else None,
            int(m_n.group()) if m_n else None,
        )

    parsed = subs['all_site_subs'].apply(parse_sub)
    subs[['parent_allele', 'child_allele', 'num_muts']] = pd.DataFrame(
        parsed.tolist(), index=subs.index
    )
    subs['AA_var'] = subs['parent_allele'].astype(str) + subs['site'].astype(str) + subs['child_allele'].astype(str)

    site_subs = subs[['site', 'AA_var', 'parent_allele', 'child_allele', 'num_muts']].drop_duplicates()

    return site_subs.merge(site_comps, on='AA_var', how='left')


# ── Geneo processing ───────────────────────────────────────────────────────────

def read_geneo(filepath: str, variant_col_in: str, variant_col_out: str,
               exclude: list[str]) -> pd.DataFrame:
    """
    Read geneo TSV, filter WT and excluded isolates, explode multi-variant rows.

    Returns one row per (isolate, variant) with columns:
      Analysis_ID, Clade, {variant_col_out}, site
    """
    df = pd.read_csv(filepath, sep='\t', dtype=str)

    if variant_col_in not in df.columns:
        sys.exit(
            f"Error: column '{variant_col_in}' not in {filepath}.\n"
            f"Available: {list(df.columns)}"
        )

    df = df.rename(columns={variant_col_in: variant_col_out})

    if exclude:
        df = df[~df['Analysis_ID'].isin(exclude)]

    df = df[df[variant_col_out] != 'WT'].copy()
    df[variant_col_out] = df[variant_col_out].str.split(',')
    df = df.explode(variant_col_out)
    df[variant_col_out] = df[variant_col_out].str.strip()
    df['site'] = df[variant_col_out].str.extract(r'(\d+)')[0].astype(float)

    return df


def geneo_clade_counts(geneo: pd.DataFrame, clade: str, vcol: str) -> pd.DataFrame:
    """
    Count geneo isolates per variant for one clade.

    Returns: {vcol}, site, n_clades, n_total, clades, clade_counts
    """
    sub = geneo[geneo['Clade'] == clade].copy()
    if sub.empty:
        return pd.DataFrame(columns=[vcol, 'site', 'n_clades', 'n_total', 'clades', 'clade_counts'])

    counts = sub.groupby([vcol, 'Clade']).size().reset_index(name='count')

    def agg(g):
        return pd.Series({
            'n_clades':     len(g),
            'n_total':      int(g['count'].sum()),
            'clades':       ','.join(g['Clade'].astype(str)),
            'clade_counts': ','.join(g['count'].astype(str)),
        })

    result = counts.groupby(vcol, group_keys=False).apply(agg, include_groups=False).reset_index()
    result['site'] = result[vcol].str.extract(r'(\d+)')[0].astype(float)
    return result


# ── Per-clade join ─────────────────────────────────────────────────────────────

def join_clade(geneo_counts: pd.DataFrame, recur_nummuts: pd.DataFrame,
               vcol: str) -> pd.DataFrame:
    """
    Full outer join geneo clade counts with RECUR nummuts for one clade.

    Join keys: variant (vcol == AA_var), site, clades
    """
    geneo_counts = geneo_counts.copy()
    recur_nummuts = recur_nummuts.copy()

    geneo_counts['site']   = pd.to_numeric(geneo_counts['site'],   errors='coerce')
    recur_nummuts['site']  = pd.to_numeric(recur_nummuts['site'],  errors='coerce')

    merged = geneo_counts.merge(
        recur_nummuts,
        left_on=[vcol, 'site', 'clades'],
        right_on=['AA_var', 'site', 'clades'],
        how='outer'
    )

    # For RECUR-only rows the left vcol is NaN; fill from AA_var
    merged[vcol] = merged[vcol].fillna(merged['AA_var'])
    merged = merged.drop(columns=['AA_var'], errors='ignore')

    # If variant is in geneo but not RECUR, assume a single origin
    merged['num_muts_min'] = merged['num_muts'].where(merged['num_muts'].notna(), 1.0)

    # Derived allele frequency from RECUR composition: child_freq / (parent_freq + child_freq)
    # NA for geneo-only rows (no RECUR composition data for that clade)
    parent_freq = pd.to_numeric(merged['parent_composition_freq'], errors='coerce')
    child_freq  = pd.to_numeric(merged['child_composition_freq'],  errors='coerce')
    total_freq  = parent_freq + child_freq
    daf         = child_freq / total_freq.where(total_freq > 0)
    merged['daf_str'] = [
        f'{lbl}:{d:.4f}' if pd.notna(d) else None
        for lbl, d in zip(merged['clades'], daf)
    ]

    return merged


# ── Final merge across clades ──────────────────────────────────────────────────

def _alpha_before_digits(s: str):
    m = re.search(r'([A-Za-z]+)(?=\d)', str(s))
    return m.group(1) if m else None


def _alpha_after_digits(s: str):
    m = re.search(r'(?<=\d)([A-Za-z]+)', str(s))
    return m.group(1) if m else None


def merge_all_clades(clade_frames: list[pd.DataFrame], vcol: str) -> pd.DataFrame:
    """
    Bind per-clade full-join results and summarize by variant.

    Numeric columns are summed (na → 0); clades labels are concatenated.
    """
    all_clades = pd.concat(clade_frames, ignore_index=True)

    for col in ['n_clades', 'n_total', 'clade_counts', 'num_muts',
                'parent_composition_freq', 'child_composition_freq', 'num_muts_min']:
        if col in all_clades.columns:
            all_clades[col] = pd.to_numeric(all_clades[col], errors='coerce')

    all_clades['site'] = pd.to_numeric(all_clades['site'], errors='coerce')

    # Derive ancestral / derived allele: prefer RECUR parent/child, else parse variant string
    def anc(row):
        pa = row.get('parent_allele')
        if pd.notna(pa) and str(pa) not in ('', 'nan', 'None'):
            return pa
        return _alpha_before_digits(row.get(vcol, ''))

    def der(row):
        ca = row.get('child_allele')
        if pd.notna(ca) and str(ca) not in ('', 'nan', 'None'):
            return ca
        return _alpha_after_digits(row.get(vcol, ''))

    all_clades['anc_allele'] = all_clades.apply(anc, axis=1)
    all_clades['der_allele'] = all_clades.apply(der, axis=1)

    sum_cols  = ['n_clades', 'n_total', 'clade_counts', 'num_muts', 'num_muts_min']
    group_keys = [vcol, 'site', 'anc_allele', 'der_allele']

    def agg_final(g):
        clades_vals = [c for c in g['clades'] if pd.notna(c) and c != '']
        daf_vals    = [d for d in g['daf_str'] if pd.notna(d)]
        row = {col: g[col].sum() for col in sum_cols if col in g.columns}
        row['clades']       = ','.join(clades_vals)
        row['daf_by_clade'] = ','.join(daf_vals)
        return pd.Series(row)

    result = (
        all_clades
        .groupby(group_keys, dropna=False, group_keys=False)
        .apply(agg_final, include_groups=False)
        .reset_index()
        .sort_values(['site', 'num_muts_min'], ascending=[True, False])
    )

    # Integer columns for clean output
    for col in ['site', 'n_clades', 'n_total', 'clade_counts', 'num_muts', 'num_muts_min']:
        if col in result.columns:
            result[col] = result[col].fillna(0).astype(int)

    col_order = [vcol, 'site', 'anc_allele', 'der_allele',
                 'n_clades', 'n_total', 'clade_counts', 'num_muts',
                 'num_muts_min', 'daf_by_clade', 'clades']
    return result[[c for c in col_order if c in result.columns]]


# ── CLI ────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        '--clade', nargs=2, action='append', metavar=('LABEL', 'RECUR_TSV'),
        required=True,
        help='Clade label and path to RECUR TSV. Repeat for each clade.'
    )
    parser.add_argument(
        '--geneo', required=True, metavar='TSV',
        help='Geneo TSV with per-isolate variant calls '
             '(columns: Analysis_ID, Clade, Variants, ...)'
    )
    parser.add_argument(
        '--gene', default=None,
        help='Gene name used for output column label ({gene}_Variants). '
             'Auto-detected from geneo filename if omitted.'
    )
    parser.add_argument(
        '--variant-col', default='Variants', dest='variant_col',
        help='Column name for variants in the geneo TSV (default: Variants)'
    )
    parser.add_argument(
        '--exclude', nargs='*', default=[], metavar='ISOLATE_ID',
        help='Analysis_IDs to exclude from geneo data'
    )
    parser.add_argument(
        '--output', default='-',
        help='Output TSV path (default: stdout)'
    )

    args = parser.parse_args()

    # Determine gene name and variant column label for output
    gene = args.gene
    if gene is None:
        m = re.search(r'geneo_(?:auto_)?([A-Za-z0-9_]+)\.tsv', args.geneo)
        gene = m.group(1) if m else 'Gene'
    vcol = f'{gene}_Variants'

    # ── Geneo ────────────────────────────────────────────────────────────────
    print(f"Reading geneo: {args.geneo}", file=sys.stderr)
    geneo = read_geneo(args.geneo, args.variant_col, vcol, args.exclude)
    print(f"  {len(geneo)} variant-isolate rows after filtering", file=sys.stderr)

    # ── Per-clade processing ─────────────────────────────────────────────────
    clade_frames = []

    for clade_label, recur_path in args.clade:
        print(f"Processing clade {clade_label}: {recur_path}", file=sys.stderr)

        try:
            recur_df = read_recur(recur_path)
        except FileNotFoundError:
            print(f"  Warning: file not found, skipping RECUR for clade {clade_label}",
                  file=sys.stderr)
            recur_df = pd.DataFrame()

        if recur_df.empty:
            recur_nummuts = pd.DataFrame(columns=[
                'site', 'AA_var', 'parent_allele', 'child_allele',
                'num_muts', 'parent_composition_freq', 'child_composition_freq', 'clades'
            ])
        else:
            recur_nummuts = summarize_all_site_subs(recur_df)
            recur_nummuts['clades'] = clade_label
            print(f"  {len(recur_nummuts)} substitution types from RECUR", file=sys.stderr)

        geo_counts = geneo_clade_counts(geneo, clade_label, vcol)
        print(f"  {len(geo_counts)} distinct variants in geneo for clade {clade_label}",
              file=sys.stderr)

        merged = join_clade(geo_counts, recur_nummuts, vcol)
        clade_frames.append(merged)

    # ── Merge across clades ──────────────────────────────────────────────────
    result = merge_all_clades(clade_frames, vcol)
    print(f"Final table: {len(result)} rows", file=sys.stderr)

    if args.output == '-':
        result.to_csv(sys.stdout, sep='\t', index=False)
    else:
        result.to_csv(args.output, sep='\t', index=False)
        print(f"Written to {args.output}", file=sys.stderr)


if __name__ == '__main__':
    main()
