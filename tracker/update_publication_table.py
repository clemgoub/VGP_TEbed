#!/usr/bin/env python3
"""Write tracker/publication_table.tsv from a CSV export of the publication freeze table.

    python tracker/update_publication_table.py export.csv [YYYY-MM-DD]

export.csv is the "Supplementary Table 2" tab of the VGP Phase I freeze spreadsheet, saved as CSV. The date is
the day of the export (today when left out); it is written in the file and shown on the page. The reference
accession is the column "Accession # for main haplotype (v2)". Each row is paired with an assembly of the freeze
table on GenomeArk: by accession number (v2 column, then the earlier column), then by scientific name. The
assembly IDs are not used for pairing, because the two tables spell some of them differently. A row that pairs
with no freeze assembly keeps its own assembly ID and gets the species set "publication_only": the tracker adds
it as a row below the freeze assemblies.
"""
import csv, datetime as dt, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_tracker as bt

NEW, OLD = 'Accession # for main haplotype (v2)', 'Accession # for main haplotype'
COLS = {'publication_assembly_id': 'Assembly ID', 'lineage': 'Lineage', 'scientific_name': 'Scientific Name',
        'english_name': 'English Name', 'taxid': 'NCBI taxon ID'}
FIELDS = ['assembly_id', 'species_set', 'freeze_table_accession', 'publication_assembly_id', 'accession', 'lineage',
          'scientific_name', 'english_name', 'taxid']


def main(path, day=None):
    rows = list(csv.reader(open(path, encoding='utf-8-sig')))
    h = next(n for n, r in enumerate(rows) if NEW in r)
    col = {c.strip(): n for n, c in enumerate(rows[h])}
    pub = [{k: r[col[v]].strip() for k, v in COLS.items()} | {'accession': r[col[NEW]].strip(), 'old': r[col[OLD]].strip()}
           for r in rows[h + 1:] if len(r) > col[NEW] and r[col[NEW]].strip().startswith('GC')]
    stem = lambda a: a.split('.')[0]                                                         # noqa
    by = [{stem(p['accession']): p for p in pub}, {stem(p['old']): p for p in pub if p['old']}]
    sci = {p['scientific_name'].lower(): p for p in pub}
    for s in bt.read_freeze():
        p = by[0].get(stem(s['acc'])) or by[1].get(stem(s['acc'])) or sci.get(s['sci'].lower())
        if p is None:
            sys.exit('no row of the publication table pairs with freeze assembly %s (%s)' % (s['id'], s['acc']))
        if p.get('assembly_id'):
            sys.exit('two freeze assemblies pair with %s' % p['accession'])
        p['assembly_id'], p['species_set'], p['freeze_table_accession'] = s['id'], 'freeze_579', s['acc']
    for p in pub:
        if not p.get('assembly_id'):
            p['assembly_id'], p['species_set'] = p['publication_assembly_id'], 'publication_only'
    pub.sort(key=lambda p: p['species_set'] != 'freeze_579')          # the species that only this table has come last
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'publication_table.tsv')
    with open(out, 'w') as f:
        f.write('# source: Supplementary Table 2 of the VGP Phase I freeze spreadsheet, column "%s"\n' % NEW)
        f.write('# exported: %s\n' % (day or dt.date.today().isoformat()))
        w = csv.DictWriter(f, FIELDS, delimiter='\t', lineterminator='\n', extrasaction='ignore', restval='')
        w.writeheader()
        w.writerows(pub)
    n = sum(1 for p in pub if p['species_set'] == 'freeze_579')
    print('%d rows, %d paired with a freeze assembly, %d with another accession than the freeze table' % (
        len(pub), n, sum(1 for p in pub if p['species_set'] == 'freeze_579' and p['accession'] != p['freeze_table_accession'])))


if __name__ == '__main__':
    main(*sys.argv[1:3])
