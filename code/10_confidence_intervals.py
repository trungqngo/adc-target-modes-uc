"""Bước 10 — khoảng tin cậy 95% cho mọi hệ số chính của bài.
Bản thảo cần CI chứ không chỉ p; p một mình không cho biết độ lớn hiệu ứng."""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, ADC_TARGETS, CAF, NEURONAL, rank_score, gene_z, first_present,
                 proliferation, basal_luminal, progression_score, z, banner)

banner('Bước 10 — khoảng tin cậy 95%')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb')); r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
res = {}
for name, X, cls, Sc, tp, rb in [
        ('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores'], d['tp53'], d['rb1']),
        ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'], r['IMvigor210']['scores'], d['i_tp53'], d['i_rb1'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    tp = tp.copy(); tp.index = tp.index.astype(str); rb = rb.copy(); rb.index = rb.index.astype(str)
    non = [s for s in X.columns if cls.get(s) != 'NE-like']
    nonG = [s for s in non if s in tp.index and s in Sc.columns]
    prog = progression_score(X)
    prolif, bl, caf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    o = {}
    # (1) thước đo ~ kiểu gen
    co = (tp[nonG] & rb[nonG]).astype(int)
    df = pd.DataFrame({'y': prog[nonG], 'co': co, 'prolif': prolif[nonG], 'bl': bl[nonG]}).dropna()
    m = sm.OLS(df.y, sm.add_constant(df[['co', 'prolif', 'bl']])).fit()
    ci = m.conf_int().loc['co']
    o['score_genotype'] = dict(beta=round(float(m.params['co']), 2), lo=round(float(ci[0]), 2),
                               hi=round(float(ci[1]), 2), p=float(m.pvalues['co']), n=int(len(df)))
    print(f"\n{name}  thước đo ~ TP53+RB1: β {o['score_genotype']['beta']:+.2f} "
          f"({o['score_genotype']['lo']:+.2f} đến {o['score_genotype']['hi']:+.2f}), n={len(df)}")
    # (2) từng đích ~ thước đo
    print('  đích ~ thước đo (đã hiệu chỉnh tăng sinh, đáy-luminal, CAF):')
    for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3', 'MSLN', 'DCLK1', 'CDON']:
        g = first_present(X, ADC_TARGETS[lab])
        if g is None: continue
        v = gene_z(X, g)
        df = pd.DataFrame({'y': v[non], 'prog': prog[non], 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['prog', 'prolif', 'bl', 'caf']])).fit()
        ci = m.conf_int().loc['prog']
        o.setdefault('targets', {})[lab] = dict(beta=round(float(m.params['prog']), 2),
            lo=round(float(ci[0]), 2), hi=round(float(ci[1]), 2), p=float(m.pvalues['prog']))
        print(f'    {lab:9s} β {m.params["prog"]:+.2f} ({ci[0]:+.2f} đến {ci[1]:+.2f})  p {m.pvalues["prog"]:.1g}')
    # (3) đích muộn ~ SRRM4
    s4 = gene_z(X, 'SRRM4')
    print('  đích ~ SRRM4:')
    for lab in ['SEZ6', 'DLL3', 'NECTIN4', 'TROP2']:
        g = first_present(X, ADC_TARGETS[lab])
        if g is None: continue
        y = gene_z(X, g)
        df = pd.DataFrame({'y': y[non], 's': s4[non], 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['s', 'prolif', 'bl', 'caf']])).fit()
        ci = m.conf_int().loc['s']
        o.setdefault('srrm4_targets', {})[lab] = dict(beta=round(float(m.params['s']), 2),
            lo=round(float(ci[0]), 2), hi=round(float(ci[1]), 2), p=float(m.pvalues['s']))
        print(f'    {lab:9s} β {m.params["s"]:+.2f} ({ci[0]:+.2f} đến {ci[1]:+.2f})  p {m.pvalues["s"]:.1g}')
    res[name] = o
json.dump(res, open(f'{OUT}/confidence_intervals.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/confidence_intervals.json')
