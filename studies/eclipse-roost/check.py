from pathlib import Path
import csv

def read(name):
    with Path(__file__).with_name(name+'.csv').open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

from statistics import median

for code in ("KOHX", "KUEX"):
    peaks = {}
    for r in read(f"area-{code}-scans"):
        if -60 <= float(r["delta"]) < 40:
            key = r["tag"], r["d"]
            peaks[key] = max(peaks.get(key, -1), float(r["area"]))
    ordinary = [x for (tag, d), x in peaks.items() if tag == "ordinary"]
    evenings = [x for (tag, d), x in peaks.items() if tag == "evening"]
    event = peaks["event", "21"]
    same = peaks["evening", "21"]
    assert event > max(ordinary)
    if code == "KOHX":
        assert (len(ordinary), len(evenings)) == (30, 25)
        assert event > max(same, median(evenings))
    else:
        assert (len(ordinary), len(evenings)) == (29, 24)
        assert event < min(same, median(evenings))
    print(code, len(ordinary), len(evenings), event, max(ordinary), same, median(evenings))


def grid():
    from collections import defaultdict
    candidates = {r['site']: r for r in read('centers')}
    days = defaultdict(list)
    cross = 0
    for r in read('radar-ranges'):
        days[r['site'], r['kind']].append(r)
        for field in ('target_', 'control_'):
            for s in ('grid', 'near', 'far'):
                assert float(r[field+'min']) <= float(r[field+s]) <= float(r[field+'max'])
        cross += ((float(r['target_near']) > float(r['control_near'])) !=
                  (float(r['target_far']) > float(r['control_far'])))
    assert len(days) == 3*len(candidates)
    def decide(mode, control):
        values = {}
        for site, position in candidates.items():
            am, pm, event = [days[site, k] for k in ('am', 'pm', 'mid')]
            assert [len(x) for x in (am, pm, event)] == [3, 6, 1]
            def score(r): return float(r['target_'+mode])
            def win(r): return score(r) > float(r['control_'+control])
            rank = min(median(map(score, group)) for group in (am, pm))
            strong = (rank > 0.0306 and float(position['growth']) > 0 and
                      all(2*sum(map(win, group)) > len(group) for group in (am, pm)))
            hit = win(event[0]) and score(event[0]) > 0.0306
            values[site] = (rank, strong, hit, score(event[0]), float(event[0]['control_'+control]))
        return values
    stations = {q.split('-')[0] for q in candidates}
    def choose(values):
        return {max((s for s in candidates if s.startswith(c + '-')),
                    key=lambda s: (values[s][0], float(candidates[s]['growth'])))
                for c in stations}
    def subset(values, i): return {s for s in values if values[s][i]}
    ref = decide('grid', 'grid')
    selected = choose(ref)
    lower, upper = decide('min', 'max'), decide('max', 'min')
    for variant in [ref, decide('near', 'near'), decide('far', 'far')]:
        assert selected == choose(variant)
        assert subset(variant, 2) == {'KLSX-1', 'KUEX-4'}
    for bounds in [lower, upper]:
        assert subset(bounds, 1) == {'KUEX-3', 'KUEX-4'}
    possible = {s for s in candidates if all(upper[s][0] >= lower[t][0]
                for t in candidates if t[:4] == s[:4])}
    assert possible & subset(upper, 2) == {'KUEX-4'}
    assert possible & subset(upper, 1) == {'KUEX-4'}
    assert subset(lower, 2) == {'KUEX-4', 'KLSX-1'}
    assert subset(upper, 2) == {'KUEX-4', 'KLSX-1', 'KGSP-2'}
    assert len(candidates) == 65 and len(stations) == 12 and cross == 9
    print('candidates, stations, comparisons, changed wins', len(candidates), len(stations),
          sum(map(len, days.values())), cross)
    print('selected', sorted(selected), 'also possible by the bounds', sorted(possible-selected))
    for site in ('KUEX-4', 'KUEX-3', 'KLSX-1', 'KGSP-2'):
        print(site, 'rank, forecast, hit, peak, control')
        for rule in (ref, lower, upper):
            print(rule[site])


grid()
