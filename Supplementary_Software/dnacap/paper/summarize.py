"""Collect per-dataset results into results_all.json and print a table."""
import json, os, numpy as np
DS = [  # name, label, synthesis, sequencing, group
    ('song_0d', 'Song 0 d', 'Twist', 'Illumina', 'array'),
    ('organick', 'Organick id20', 'Twist', 'Illumina', 'array'),
    ('meiser_unaged', 'Meiser unaged', 'Twist', 'Illumina', 'array'),
    ('meiser_repaired', 'Meiser repaired', 'Twist (aged, repaired)', 'Illumina', 'aged'),
    ('meiser_aged', 'Meiser aged', 'Twist (aged)', 'Illumina', 'aged'),
    ('song_28d', 'Song 28 d at 70 C', 'Twist (aged)', 'Illumina', 'aged'),
    ('song_56d', 'Song 56 d at 70 C', 'Twist (aged)', 'Illumina', 'aged'),
    ('song_70d', 'Song 70 d at 70 C', 'Twist (aged)', 'Illumina', 'aged'),
    ('dnaf_illu', 'DNAformer Illumina', 'Twist', 'Illumina', 'array'),
    ('lietard_capped', 'Lietard capped', 'Photolithographic', 'Illumina', 'photo'),
    ('lietard_normal', 'Lietard normal', 'Photolithographic', 'Illumina', 'photo'),
    ('lietard_spaced', 'Lietard spaced', 'Photolithographic', 'Illumina', 'photo'),
    ('antk_f1', 'Antkowiak File 1', 'Photolithographic', 'Illumina', 'photo'),
    ('antk_f2', 'Antkowiak File 2', 'Photolithographic', 'Illumina', 'photo'),
    ('cnr', 'Microsoft CNR', 'Twist', 'Nanopore', 'nanopore'),
    ('chandak0', 'Chandak exp. 0', 'CustomArray', 'Nanopore', 'nanopore'),
    ('dnaf_nano', 'DNAformer nanopore', 'Twist', 'Nanopore', 'nanopore'),
]
P = './data/proc/'
out = []
for n, lab, syn, seq, grp in DS:
    f = f'air_{n}.json'
    if not os.path.exists(f): continue
    o = json.load(open(f))
    st = json.load(open(P + n + '.pp.stats.json')) if os.path.exists(P + n + '.pp.stats.json') else {}
    g = o['models']['geom_pos_full']; c = o['models']['paper_const']
    row = dict(name=n, label=lab, synthesis=syn, sequencing=seq, group=grp, N=o['N'], reads=o['reads'], full_frac=o['frac_full'],
               mapped_frac=(st.get('kept', 0) / max(1, st.get('reads', 1) - st.get('notsub', 0))) if st else None,
               pi=g['pi'], pd=g['pd'], ps=g['ps'], pi_c=c['pi'], pd_c=c['pd'], ps_c=c['ps'],
               ll_gain=g['ll_val'] - c['ll_val'], thmG=g['thmG'], thmG_c=c['thmG'], air1=g['air1'], air1_se=g['air1_se'],
               ub1=g['sandwich'][0]['ub'], Delta=g['Delta'], rho=g['rho'],
               ub={r['k']: r['ub'] for r in g['sandwich']},
               air_hard={a['k']: a['air'] for a in o['air_k']}, air_hard_se={a['k']: a['air_se'] for a in o['air_k']},
               air_soft={int(k): v['air'] for k, v in o.get('air_soft', {}).items() if v['n'] >= 10},
               air_soft_se={int(k): v['se'] for k, v in o.get('air_soft', {}).items() if v['n'] >= 10},
               pos=dict(g=g['g'], d=g['d'], s=g['s']), cov_eval=o['coverage_eval'])
    out.append(row)
json.dump(out, open('results_all.json', 'w'), indent=1)
print(f"{'dataset':18s} {'N':>4s} {'full':>5s} {'pi':>8s} {'pd':>8s} {'ps':>8s} {'LB':>6s} {'AIR1':>6s} {'UB1':>6s} {'Delta':>6s} soft2  hard2 soft3")
for r in out:
    print(f"{r['label']:18s} {r['N']:4d} {r['full_frac']:5.2f} {r['pi']:8.5f} {r['pd']:8.5f} {r['ps']:8.5f} {r['thmG']:6.3f} {r['air1']:6.3f} {r['ub1']:6.3f} {r['Delta']:6.3f}",
          r['air_soft'].get(2, float('nan')).__round__(3), round(max(r['air_hard'].get(1, 0), r['air_hard'].get(2, 0)), 3), r['air_soft'].get(3, float('nan')).__round__(4))
