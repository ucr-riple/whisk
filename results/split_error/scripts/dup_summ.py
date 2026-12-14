"""Summarize duplication_sweep CSV: per (dir, variant) averages, plus paired change vs original."""
import csv, sys, collections, statistics as st
rows = list(csv.DictReader(open(sys.argv[1])))
key = lambda r: (r['dir'].replace(chr(92),'/').split('/')[-1], r['variant'])
g = collections.defaultdict(list)
for r in rows: g[key(r)].append(r)
orig = {(key(r)[0], r['file'], r['concentration']): r for r in rows if r['variant'] == 'original'}
order = ['original'] + [f'{o}_{f}_{b}' for o in ('priority','greedy') for f in ('spare','fresh') for b in ('1','2','all')]
print(f"{'dir':16} {'variant':20} {'n':>4} {'dups':>5} {'mix':>5} {'rea':>5} {'buf':>5} {'worst5%':>8} {'rob%':>5} {'MCmean':>7} {'MCwithin%':>9} {'better':>6} {'worse':>6} {'inexact':>7}")
for d in sorted({k[0] for k in g}):
    for v in order:
        rs = g.get((d, v))
        if not rs: continue
        f = lambda c: st.mean(float(r[c]) for r in rs)
        better = worse = 0
        for r in rs:
            o = orig[(d, r['file'], r['concentration'])]
            dw = float(r['worst_steps']) - float(o['worst_steps'])
            better += dw < -1e-9; worse += dw > 1e-9
        print(f"{d:16} {v:20} {len(rs):4} {f('duplications'):5.2f} {f('mixes'):5.2f} {f('reactants'):5.2f} {f('buffers'):5.2f} {f('worst_steps'):8.3f} {100*sum(r['robust']=='true' for r in rs)/len(rs):5.1f} {f('mean_steps'):7.3f} {100*f('within_half'):9.1f} {better:6} {worse:6} {sum(r['exact']=='false' for r in rs):7}")
    print()
