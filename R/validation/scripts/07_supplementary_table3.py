"""Assemble Supplementary Table 3 (sheets A-D) from the statistics written by
02_primary_stats.R and 04_maas_figures_stats.R. Run from R/validation."""
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment

MEAS = {'angio_avg': 'Average angiogenesis module expression',
        'immune_avg': 'Average immune module expression',
        'hotspot_scale_mm': 'Average angiogenic hotspot scale (mm)'}
HEAD = ['Measure', 'Group 1', 'Group 2', 'n (group 1)', 'n (group 2)', 'W', 'p (exact, two-sided)',
        'p (BH-adjusted)', 'Hodges–Lehmann difference (group 2 − group 1)', '95% CI lower', '95% CI upper',
        'Rank-biserial r']
MAAS_NOTE = ('Two-sided exact Wilcoxon rank-sum tests on per-sample averages; BH adjustment within each measure. '
             'Maas et al. samples processed with the same normalization, module scoring and hotspot calling as the '
             'primary cohort (normalized within the Maas et al. cohort). Source: 04_maas_figures_stats.R.')

def maas(f):
    d = pd.read_csv(f)
    return [[MEAS[r.measure], r.group1, r.group2, int(r.n1), int(r.n2), r.W, r.p, r.p_BH, r.HL, r.CI_low, r.CI_high, r.r]
            for r in d.itertuples(index=False)]

def primary(f, loo=False):
    d = pd.read_csv(f)
    rows = []
    for r in d.itertuples(index=False):
        row = [MEAS[r.measure], r.group1, r.group2, int(r.n1), int(r.n2), r.W, r.p, r.p_BH,
               r.HL_diff_group2_minus_group1, r.CI95_low, r.CI95_high, r.rank_biserial_r]
        if loo:
            row.insert(1, str(r.dropped_sample))
        rows.append(row)
    return rows

sheets = [
    ('Heidelberg subclass',
     'Supplementary Table 3 (A). Pairwise comparisons between Heidelberg methylation subclasses in the Maas et al. '
     'validation cohort (n = 22; Supplementary Figures 10, 13A and 13B).', MAAS_NOTE, HEAD,
     maas('output/maas/maas_pairwise_heidelberg.csv')),
    ('Approx. Choudhury class',
     'Supplementary Table 3 (B). Pairwise comparisons between approximate Choudhury et al. classes in the Maas et al. '
     'validation cohort (ben-2 grouped as Merlin-intact, n = 5; ben-1 as immune-enriched, n = 8; int-A and int-B as '
     'hypermitotic, n = 7; ben-3 excluded; Supplementary Figure 14).', MAAS_NOTE, HEAD,
     maas('output/maas/maas_pairwise_choudhury.csv')),
    ('Primary cohort',
     'Supplementary Table 3 (C). Pairwise comparisons between Choudhury et al. methylation classes in the primary cohort '
     '(module expression: Merlin-intact n = 6, immune-enriched n = 9, hypermitotic n = 4; hotspot scale: n = 4, 8 and 3 '
     'after excluding samples with 15 or fewer hotspots; Figures 2C and 3C).',
     'Two-sided exact Wilcoxon rank-sum tests on per-sample averages; BH adjustment within each measure. '
     'Source: 02_primary_stats.R.', HEAD, primary('output/primary/primary_pairwise_stats.csv')),
    ('Primary leave-one-out',
     'Supplementary Table 3 (D). Leave-one-out analysis of comparisons involving hypermitotic tumors in the primary '
     'cohort: each hypermitotic tumor removed in turn and the comparison recomputed.',
     'Two-sided exact Wilcoxon rank-sum tests; with two hypermitotic tumors the smallest attainable p is 0.044 against '
     'eight immune-enriched tumors. Source: 02_primary_stats.R.',
     HEAD[:1] + ['Hypermitotic tumor removed'] + HEAD[1:], primary('output/primary/primary_leave_one_out.csv', loo=True)),
]

wb = Workbook(); wb.remove(wb.active)
for name, title, note, head, rows in sheets:
    ws = wb.create_sheet(name)
    ws.append([title]); ws.append([note]); ws.append(head)
    for r in rows:
        ws.append(r)
    ws['A1'].font = Font(name='Arial', bold=True)
    for c in ws[3]:
        c.font = Font(name='Arial', bold=True); c.alignment = Alignment(wrap_text=True, vertical='top')
    for row in ws.iter_rows(min_row=2):
        for c in row:
            if c.row > 3: c.font = Font(name='Arial')
            if isinstance(c.value, float): c.number_format = '0.000'
    ws.column_dimensions['A'].width = 38
    for col in 'BCDEFGHIJKLM':
        ws.column_dimensions[col].width = 16
wb.save('output/Supplementary_Table_3.xlsx')
