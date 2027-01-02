import copy
import csv
import io
import unittest

from inventory import verify, as_csv
from scope import HERE, LANGUAGES, COLUMNS, read, verify_index, validate_isac


class Registry(unittest.TestCase):
    def test_sensing_design_and_coverage(self):
        from gallery import SENSE, title
        records = read(HERE/'ledger.json')
        for number, count in ((8,24),(10,20),(11,18),(12,18),(14,24)):
            optimized = number in (11,12)
            expected = 'optimized' if optimized else 'geometric'
            topic = title(SENSE,'figure',number)
            self.assertIn('optimized' if optimized else 'closed form',topic)
            rows = [r for r in records if r['paper']==SENSE and r['kind']=='figure' and r['number']==number]
            self.assertEqual(len(rows),len(LANGUAGES))
            self.assertEqual({r['title'] for r in rows},{topic})
            path = HERE.parent/'origins'/'mis'/'figures'/f'echo-{number:02d}.csv'
            with path.open(encoding='utf8',newline='') as stream:
                actual = [(v['scale'],int(v['point']),v['design']) for v in csv.DictReader(stream)]
            self.assertCountEqual(actual,[(s,i,expected) for s in ('single_PRI','archive') for i in range(count)])
            if number==12:
                self.assertEqual({r['observed'] for r in rows},{17})
                self.assertEqual({r['evidence_type'] for r in rows},{'earlier closed-form control'})

    def test_public_files(self):
        r = verify()
        self.assertEqual(154, len(r))
        self.assertEqual(150, sum(item['kind'] == 'figure' for item in r))
        self.assertEqual(4, sum(item['kind'] == 'table' for item in r))
        for lane in LANGUAGES:
            self.assertEqual(77, sum(t['language'] == lane for t in r))
        csv_rows = list(csv.DictReader(io.StringIO(as_csv(r))))
        self.assertEqual([item['id'] for item in r], [row['id'] for row in csv_rows])
        for original, row in zip(r, csv_rows, strict=True):
            self.assertEqual([original[k] for k in COLUMNS], [row[k] for k in COLUMNS])
            self.assertEqual('' if original['observed'] is None else str(original['observed']), row['observed'])

    def test_local_view(self):
        import base64,hashlib,json
        from inventory import DISPLAY
        from explorer import CODE,render_view
        data=read(HERE/'ledger.json')
        raw=render_view(data,DISPLAY)
        need="<script type=\"application/json\" id=\"source\">"
        self.assertEqual(json.loads(raw.split(need)[1].split('</script>')[0])['rows'],data)
        self.assertIn("sha256-"+base64.b64encode(hashlib.sha256(CODE.encode()).digest()).decode(),raw)
        self.assertNotIn('http://',raw)
        self.assertNotIn('https://',raw)
        self.assertNotIn('innerHTML',raw)
        self.assertEqual(2,raw.count('<script'))
        trial=copy.deepcopy(data)
        trial[0]['evidence'].append('../other')
        with self.assertRaises(ValueError):
            render_view(trial,DISPLAY)
        trial=copy.deepcopy(data)
        trial[0]['finding']='</script><script>throw 1</script>'
        self.assertEqual(2,render_view(trial,DISPLAY).count('<script'))

    def test_no_missing_or_duplicate_entries(self):
        src = read(HERE/'sources.json')
        for mutate in ('edition','remove','identity','lane','counts','illustration'):
            a = copy.deepcopy(src)
            if mutate == 'edition':
                row = next(r for r in a['entries'] if r['edition']=='journal-addition')
                row['edition'] = 'source-catalogue'
            elif mutate == 'remove':
                a['entries'].pop()
            elif mutate == 'identity':
                a['entries'][1] = a['entries'][0]
            elif mutate == 'lane':
                ids = a['entries'][0]['ids']
                ids[1] = ids[0]
            elif mutate == 'counts':
                a['entries'][2]['configurations'] = 599
            else:
                a['illustrations'].pop()
            with self.assertRaises(ValueError):
                verify_index(a)

    def test_full_design(self):
        plan = read(HERE/'isac-plan.json')
        self.assertEqual(112, validate_isac(plan))
        plan[0]['original_channels_per_point'] = 99
        with self.assertRaises(ValueError):
            validate_isac(plan)


if __name__ == '__main__':
    unittest.main()
