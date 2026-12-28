"""Offline regression using authentic archived GAP output; never a live GAP run."""
import copy
import hashlib
import json
import pathlib
import sys
import tempfile
from unittest.mock import patch
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'python'))
import phase2
from run import parse_gap_raw, write_json, csvfile
from exact import Algebra

def main():
    fixtures = ROOT/'tests/fixtures'
    manifest = json.loads((fixtures/'manifest.json').read_text())
    assert len(manifest) == 10
    assert sum(x['original_phase'] == 2 for x in manifest) == 8
    lookup = {(x['case'], x['role']): x for x in manifest}
    assert len(lookup) == 10
    results, checks, summaries = [], [], []
    for base, cover in phase2.CASES:
        case_id = base['id']
        def replay_reader(cmd, spec, d, timeout):
            entry = lookup[case_id, d.name]
            assert entry['spec'] == json.loads(json.dumps(spec))
            raw = (fixtures/entry['fixture']).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == entry['sha256']
            g = parse_gap_raw(raw.decode())
            r = Algebra(spec).run()
            phase2.compare_gap_python(g, r)
            original_order_equal = list(map(phase2.orbit_signature,g['orbits'])) == list(map(phase2.orbit_signature,r['orbits']))
            reversed_rows = copy.deepcopy(g)
            reversed_rows['orbits'].reverse()
            phase2.compare_gap_python(reversed_rows, r)
            assert g['orbits']
            for label, mutate in [
                ('dimension', lambda x: x[0].__setitem__('dimension', x[0]['dimension']+1)),
                ('representative', lambda x: x[0]['representative'].append(-1)),
                ('orbit_size', lambda x: x[0].__setitem__('orbit_size', x[0]['orbit_size']+1)),
                ('union_size', lambda x: x[0].__setitem__('union_size', x[0]['union_size']+1)),
                ('cover', lambda x: x[0].__setitem__('cover', not x[0]['cover'])),
                ('missing', lambda x: x.pop()),
                ('duplicate', lambda x: x.append(copy.deepcopy(x[0]))),
            ]:
                bad = copy.deepcopy(g)
                mutate(bad['orbits'])
                try:
                    phase2.compare_gap_python(bad, r)
                except AssertionError:
                    checks.append({'case':case_id,'role':d.name,'mutation':label,'rejected':True})
                else:
                    raise AssertionError(f'Undetected mutation: {label}')
            results.append({'case':case_id,'role':d.name,'original_phase':entry['original_phase'],
                            'original_order_equal':original_order_equal,'complete_signatures_equal':True,
                            'orbit_count':len(g['orbits']),'status':'REPLAY_PASS'})
            print(case_id, d.name, 'REPLAY_PASS', 'original order equal:', original_order_equal, flush=True)
            return g
        with tempfile.TemporaryDirectory() as t, patch.object(phase2,'run_gap',replay_reader):
            row=phase2.verify(base,cover,pathlib.Path(t),['REPLAY_ONLY'],0)
        # The sentinel triggers all live-comparison code paths; never expose its PASS as live status.
        row['status']='REPLAY_PASS'
        summaries.append(row)
    assert len(results)==10 and len(checks)==70 and len(summaries)==5
    out=ROOT/'replay_results'
    write_json(out/'summary.json', {'status':'REPLAY_PASS','live_gap_run':False,'cases':summaries,'comparisons':results,'mutation_checks':checks})
    csvfile(out/'comparisons.csv',results,list(results[0]))
    csvfile(out/'mathematical_assertions.csv',summaries,list(summaries[0]))
    print('REPLAY_PASS: 10 archived comparisons, 70 negative controls, all five mathematical case checks.',flush=True)

if __name__=='__main__':
    main()
