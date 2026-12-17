"""Join validated, calibrated rows. Never impute a missing engine or count a partial path as a win."""
import argparse
from collections import Counter, defaultdict
import csv
import itertools
import json
import math
from pathlib import Path
from statistics import median

from plots import figures

KEY = 'panel kind bin length rate_bp seed events model task'.split()


def read(path, delimiter=','):
    with path.open(newline='') as f:
        yield from csv.DictReader(f, delimiter=delimiter)


def write(path, rows):
    rows = iter(rows)
    first = next(rows, None)
    if first is None:
        return
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(first), lineterminator='\n')
        w.writeheader()
        w.writerows(itertools.chain([first], rows))


def group(r):
    return tuple(r[k] for k in KEY)


def key(r):
    return group(r), r['engine'], int(r['band'])


def div(x, y):
    return round(x/y, 5) if y else None


def percentile(values, p):
    return sorted(values)[math.ceil(len(values)*p)-1]


def collect(out):
    times, heap, checks, limits = {}, {}, defaultdict(list), []
    for status in sorted((out/'raw').glob('*.json')):
        run = json.loads(status.read_text())
        if run['exit']:
            raise ValueError(f'Incomplete run: {run}')
        name = run['key']
        for r in read(out/f'raw/{name}-time.csv'):
            assert key(r) not in times
            assert int(r['median_ns']) == median(int(r[f'r{i}']) for i in range(1,10))
            times[key(r)] = r
        for r in read(out/f'raw/{name}-heap.csv'):
            heap[key(r),r['allocation']] = r
        for r in read(out/f'raw/{name}-checks.csv'):
            checks[key(r)].append(r)
        limits.extend(read(out/f'raw/{name}-limits.csv'))
    if not times:
        raise ValueError('No completed cases')
    for k,r in times.items():
        assert int(r['calls']) == int(heap[k,'default']['calls'])
        if r['engine'] != 'encode':
            assert len(checks[k]) == int(r['calls']), k
        if r['engine'] in ('ksw','bf','bridge','wfa','uncut'):
            assert all(c['status']=='optimal' for c in checks[k]), k
    assert not (checks.keys() - times.keys())
    print('timing rows',len(times),'heap rows',len(heap),'validation rows',sum(map(len,checks.values())))
    print('not admitted',Counter(r['reason'] for r in limits))
    return times, heap, checks


def extension_controls(out):
    # Separate untimed, score-only controls for otherwise unaffordable traces.
    path = out/'controls.txt'
    result = {}
    if path.exists():
        for line in path.read_text().splitlines():
            _, marker, values = line.partition('extension-audit,')
            if marker:
                n,rate,seed,i,j,score,best = values.split(',')
                assert score == best
                result[n,rate,seed] = (i,j,score)
    return result


def accuracy(out, checks):
    controls = extension_controls(out)
    by = defaultdict(list)
    for (g,engine,band), rows in checks.items():
        panel,kind,_,_,_,_,_,model,task = g
        by[panel,kind,model,task,engine,band].extend(rows)
    results = []
    for (panel,kind,model,task,engine,band), rows in sorted(by.items()):
        n = len(rows)
        counts = Counter(c['status'] for c in rows)
        supplemental = 0
        if (panel,kind,engine,band) == ('synth','mixed','extension',751):
            for c in rows:
                ref = controls.get((c['length'], c['rate_bp'], c['seed']))
                if ref is not None and c['status'] == 'unknown':
                    assert ref == (c['consumed_q'],c['consumed_t'],c['score'])
                    assert c['trace_valid'] == '1' and c['reach'] == '0'
                    supplemental += 1
            counts['optimal'] += supplemental
            counts['unknown'] -= supplemental
        losses = [int(c['loss']) for c in rows if c['status']=='suboptimal']
        valid = sum(c['trace_valid']=='1' for c in rows)
        results.append(dict(panel=panel,kind=kind,model=model,task=task,engine=engine,band=band,calls=n,
            **{s:counts[s] for s in ['optimal','suboptimal','incomplete','invalid','excess','unknown']},
            dropped=sum(int(c['dropped']) for c in rows),valid=valid if task=='path' else None,
            valid_rate=div(valid,n) if task=='path' else None,
            agreement=div(counts['optimal'],n-counts['unknown']),
            median_loss=median(losses) if losses else None,max_loss=max(losses,default=None),
            scalar=sum(c['source']=='scalar' for c in rows),cross=sum(c['source']=='cross' for c in rows),
            single=sum(c['source']=='single' for c in rows),supplemental=supplemental))
    write(out/'accuracy.csv',results)


def paired(out, times, heap, checks):
    rows = []
    for k,r in times.items():
        g,engine,band = k
        bf = (g,'bf',-1)
        if g[0]!='synth' or engine not in ('ksw','mapper','zdrop') or bf not in times:
            continue
        c, = checks[k]
        def ns(e):
            return int(times[e]['median_ns']) if e in times else None
        def mem(e, allocation='default'):
            h = heap.get((e,allocation))
            return [int(h[i]) if h else None for i in ('peak_bytes','retained_bytes')]
        peak, retained = mem(bf)
        kp, kr = mem(k)
        wp, wr = mem((g,'wfa',-1))
        work, _ = mem(k,'no-arena')
        rows.append(dict(zip(KEY,g),engine=engine,band=band,qlen=c['qlen'],tlen=c['tlen'],
            status=c['status'],loss=c['loss'],bf_ns=ns(bf),ksw_ns=ns(k),wfa_ns=ns((g,'wfa',-1)),
            speedup=div(ns(k),ns(bf)) if c['status']=='optimal' else None,
            bf_peak=peak,bf_retained=retained,ksw_peak=kp,ksw_retained=kr,ksw_noarena_peak=work,
            wfa_peak=wp,wfa_retained=wr))
    write(out/'paired.csv',rows)
    if rows:
        figures(out,rows)


def real(out,times,checks):
    distribution, weights, projections = [], [], []
    for label in sorted({g[0] for g,e,b in times if e=='captured'}):
        runs = list(read(out/f'{label}-times.csv'))
        calls = list(read(out/f'{label}.tsv','\t'))
        def med(key):
            return median(int(r[key]) for r in runs)
        def fraction(num,den):
            return median(int(r[num])/int(r[den]) for r in runs)
        assert len(runs)==6 and len(calls)==sum(med(k+'_calls') for k in
            ['extd2','extz2','ll_zdrop','ll_seed','ll_inversion'])
        assert [int(c['id']) for c in calls]==list(range(1,len(calls)+1))
        by = defaultdict(list)
        for c in calls:
            by[c['kind'],c['flag'],c['w'],c['zdrop'],c['bonus']].append(c)
        for (kind,flag,w,z,bonus), group_calls in sorted(by.items()):
            q = [int(c['qlen']) for c in group_calls]
            t = [int(c['tlen']) for c in group_calls]
            delta = [abs(a-b) for a,b in zip(q,t)]
            distribution.append(dict(panel=label,kind=kind,flags=flag,w=w,zdrop=z,bonus=bonus,calls=len(q),
                fraction=div(len(q),len(calls)),q50=median(q),q95=percentile(q,.95),qmax=max(q),
                t50=median(t),t95=percentile(t,.95),tmax=max(t),delta50=median(delta),delta95=percentile(delta,.95),
                dropped=sum(int(c['dropped']) for c in group_calls),reach=sum(int(c['reach']) for c in group_calls),
                ambiguous=sum('N' in c['query'] or 'N' in c['target'] for c in group_calls)))
        groups = [g for g,e,b in times if g[0]==label and e=='captured']
        def count(g):
            return int(times[g,'captured',-1]['calls'])
        def total(gs,engine):
            return sum(count(g)*int(times[g,engine,-1]['median_ns']) for g in gs)
        def eligible(g):
            return (g,'bf',-1) in times and g[1]=='fill' and all(c['flags']=='8' and c['status']=='optimal'
                    for c in checks[g,'captured',-1])
        assert sum(map(count,groups))==len(calls)
        for kind in sorted({g[1] for g in groups}):
            gs = [g for g in groups if g[1]==kind]
            n = sum(map(count,gs))
            assert n==med(kind+'_calls')
            matched = [g for g in gs if eligible(g)]
            nm = sum(map(count,matched))
            k,bf,bridge = [total(matched,e) for e in ('captured','bf','bridge')]
            def avg(engine):
                return div(total(matched,engine),nm) if all((g,engine,-1) in times for g in matched) else None
            weights.append(dict(panel=label,kind=kind,calls=n,captured_ns=div(total(gs,'captured'),n),
                ksw_total_ns=total(gs,'captured'),eligible=nm,matched_ns=div(k,nm),bf_ns=div(bf,nm),
                bridge_ns=div(bridge,nm),wfa_ns=avg('wfa'),encode_ns=avg('encode'),exact_ksw_ns=avg('ksw'),
                speedup=div(k,bf),bridged_speedup=div(k,bridge),in_mapper_ns=med(kind+'_ns'),
                local_bf_ns=div(total(gs,'bf'),n) if kind.startswith('ll_') and all((g,'bf',-1) in times for g in gs) else None))
        # Scale in-situ canonical clocks by replay time shares only if a policy
        # targets less than the entire measured canonical subset. Count retries
        # fully in the unchanged part. Never apply the ratio to all of KSW2.
        canonical = [g for g in groups if g[1]=='fill' and not g[2].endswith(':N')]
        assert sum(map(count,canonical))==med('canonical_fill_calls')
        all_ksw = total(groups,'captured')
        for policy in ['all-compatible','through-256']:
            matched = [g for g in groups if eligible(g) and (policy=='all-compatible' or g[2].split(':')[0] in ('1-128','129-256'))]
            k = total(matched,'captured')
            b = total(matched,'bridge')
            share = k / total(canonical,'captured') if k else 0
            def estimate(den):
                f = fraction('canonical_fill_ns',den)*share
                return (round(f,6), round(1/(1-f),5),round(1/(1-f+f*(b/k if k else 1)),5))
            fm,cm,pm = estimate('map_ns')
            fp,cp,pp = estimate('process_ns')
            projections.append(dict(panel=label,policy=policy,calls=len(calls),eligible=sum(map(count,matched)),
                ungapped=med('ungapped'),skipped=med('skipped'),dropped=med('dropped'),retries=med('retry_calls'),
                baseline_ns=med('baseline_ns'),clocked_process_ns=med('process_ns'),region_control_ns=med('map_only_ns'),
                clocked_map_ns=med('map_ns'),ksw_ns=med('ksw_ns'),canonical_fill_ns=med('canonical_fill_ns'),
                ksw_process_fraction=round(fraction('ksw_ns','process_ns'),6),ksw_map_fraction=round(fraction('ksw_ns','map_ns'),6),
                replay_ns=all_ksw,replay_replaced_ns=k,replay_bridge_ns=b,bridge_speedup=div(k,b),
                mixed_replay_projection=div(all_ksw,all_ksw-k+b),
                eligible_map_fraction=fm,map_ceiling=cm,map_projection=pm,
                eligible_process_fraction=fp,process_ceiling=cp,process_projection=pp))
    write(out/'distribution.csv',distribution)
    write(out/'weighted.csv',weights)
    write(out/'amdahl.csv',projections)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    out = parser.parse_args().directory
    times,heap,checks = collect(out)
    accuracy(out,checks)
    paired(out,times,heap,checks)
    real(out,times,checks)


if __name__ == '__main__':
    main()
