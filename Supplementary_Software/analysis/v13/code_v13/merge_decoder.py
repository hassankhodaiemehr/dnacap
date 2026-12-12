"""Merge the v13 (deduplication on) and v13b (off) benchmark runs: every receiver at its better setting.
Methods not re-run in v13b fall back to v12 (no deduplication, 95% intervals, half-read grid) for the 'off' setting."""
import json, sys
R = sys.argv[1] if len(sys.argv) > 1 else 'results'
on = json.load(open(f'{R}/v13/summary.json')); off = json.load(open(f'{R}/v13b/summary.json')); v12 = json.load(open(f'{R}/v12_summary.json'))
DS = ['song_0d', 'dnaf_illu', 'organick', 'meiser_unaged', 'dnaf_nano', 'cnr', 'chandak0', 'antk_f1', 'lietard_capped']
FAM = {'turbo': ['turbo'], 'tbma': ['tbma', 'tbma_pil'], 'abpoa': ['abpoa', 'abpoa_pil'], 'iterative': ['iterative'], 'dnaformer': ['dnaformer']}
out = {}
for n in DS:
    out[n] = {}
    for fam, ms in FAM.items():
        cand = []
        for m in ms:
            k = f'{n}|{m}'
            if k in on: cand.append(dict(setting='dedup', run='v13', method=m, thr=on[k]['cov_fer10'], reached=on[k]['cov_fer10'] is not None,
                                         maxcov=max(p['cov'] for p in on[k]['points'])))
            if k in off: cand.append(dict(setting='no dedup', run='v13b', method=m, thr=off[k]['cov_fer10'], reached=off[k]['cov_fer10'] is not None,
                                          maxcov=max(p['cov'] for p in off[k]['points'])))
            elif k in v12 and fam != 'turbo': cand.append(dict(setting='no dedup', run='v12', method=m, thr=v12[k]['cov_fer10'], reached=v12[k]['cov_fer10'] is not None,
                                          maxcov=max(p['cov'] for p in v12[k]['points'])))
        if fam == 'turbo': cand = [c for c in cand if c['setting'] == 'dedup']     # deduplication is part of our receiver
        if not cand: continue
        reached = [c for c in cand if c['reached']]
        best = min(reached, key=lambda c: (c['thr'], c['run'] != 'v13b' and c['run'] != 'v13')) if reached else max(cand, key=lambda c: c['maxcov'])
        out[n][fam] = dict(best=best, all=cand)
    others = [v['best']['thr'] for f, v in out[n].items() if f != 'turbo' and v['best']['reached']]
    ours = out[n]['turbo']['best']['thr']; bo = min(others)
    out[n]['_summary'] = dict(ours=ours, best_other=bo, saving=(bo - ours) / bo)
    print(n, 'ours', ours, 'best other', bo, 'saving %.0f%%' % (100 * (bo - ours) / bo),
          {f: (v['best']['thr'], v['best']['setting'], v['best']['run']) for f, v in out[n].items() if f != '_summary'})
json.dump(out, open(f'{R}/decoder_merged.json', 'w'), indent=1)
