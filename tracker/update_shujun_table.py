#!/usr/bin/env python3
"""Write tracker/shujun_table.tsv from a CSV export of the spreadsheet "VGP TE benchmarking species".

    python tracker/update_shujun_table.py export.csv [YYYY-MM-DD] [--cache .tracker-cache]

The date is the day of the export (today when left out); it is written in the file and shown on the page. The
reference accession is the column GenBank_ID. RefSeq_ID and CACTUS_577_Acc are kept beside it. Each row with a
GenBank_ID is paired with an assembly of the freeze table on GenomeArk, in this order:
  accession      one of its three accessions is the freeze-table accession, its GenBank/RefSeq twin, a version in
                 its NCBI revision history, or the accession of tracker/publication_table.tsv for that assembly
  taxid          NCBI gives one of its accessions the taxon ID of exactly one freeze assembly
  species name   the organism name that NCBI gives its GenBank_ID (three words, then two) starts the scientific
                 name of exactly one freeze assembly, and no other row has taken that assembly
Rows that pair with no freeze assembly are left out and printed. The script reads the NCBI records through the
cache of the tracker build. After a build it makes few requests of its own.
"""
import argparse, csv, datetime as dt, os, re, sys
from collections import Counter, defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_tracker as bt

FIELDS = ['assembly_id', 'genbank_id', 'refseq_id', 'cactus_577_acc', 'paired_by', 'note']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('export')
    ap.add_argument('day', nargs='?', default=dt.date.today().isoformat())
    ap.add_argument('--cache', default='.tracker-cache')
    a = ap.parse_args()
    acc = lambda c: c.strip() if bt.ACC_RE.match(c.strip()) else ''                           # noqa
    sheet = [r for r in csv.DictReader(open(a.export, encoding='utf-8-sig')) if acc(r['GenBank_ID'])]
    ncbi, freeze = bt.Ncbi(a.cache), bt.read_freeze()
    pub, _ = bt.read_table(os.path.join(HERE, 'publication_table.tsv'))
    pub = {r['assembly_id']: r['accession'] for r in pub}
    chain, tax, sci = {}, defaultdict(list), defaultdict(list)
    for i, s in enumerate(freeze):
        accs = [s['acc'], ncbi.report(s['acc']).get('paired')] + [x for r in ncbi.revisions(s['acc']) for x in (r['gca'], r['gcf'])]
        p = pub.get(s['id'])
        for x in accs + ([p, ncbi.report(p).get('paired')] if p else []):
            if x:
                chain.setdefault(x, i)
        tax[s['taxid']].append(i)
        sci[s['sci'].lower()].append(i)
    out, later, unpaired = {}, [], []

    def keep(i, how, r):
        if freeze[i]['id'] in out:
            sys.exit('two rows pair with freeze assembly %s' % freeze[i]['id'])
        out[freeze[i]['id']] = {'assembly_id': freeze[i]['id'], 'genbank_id': acc(r['GenBank_ID']), 'refseq_id': acc(r['RefSeq_ID']),
                                'cactus_577_acc': acc(r['CACTUS_577_Acc']), 'paired_by': how, 'note': r['Notes'].strip()}
    for r in sheet:
        accs = [x for x in (acc(r['GenBank_ID']), acc(r['RefSeq_ID']), acc(r['CACTUS_577_Acc'])) if x]
        i, how = next((chain[x] for x in accs if x in chain), None), 'accession'
        if i is None:
            for x in accs:
                t = tax.get(str(ncbi.report(x).get('taxid') or ''), [])
                if len(t) == 1:
                    i, how = t[0], 'taxid'
                    break
        if i is None:
            later.append((r, accs))
        else:
            keep(i, how, r)
    for r, accs in later:                    # by species name, among the freeze assemblies that no row has taken
        words = (ncbi.report(accs[0]).get('organism') or '').lower().split()
        for depth in (3, 2):
            t = [j for j, s in enumerate(freeze) if len(words) >= depth and s['sci'].lower().split()[:depth] == words[:depth]]
            if len(t) == 1:
                break
        if len(t) == 1 and freeze[t[0]]['id'] not in out:
            keep(t[0], 'species name', r)
        else:
            unpaired.append(r)
    ncbi.save()
    with open(os.path.join(HERE, 'shujun_table.tsv'), 'w') as f:
        f.write('# source: spreadsheet "VGP TE benchmarking species", columns GenBank_ID, RefSeq_ID, CACTUS_577_Acc, Notes\n')
        f.write('# exported: %s\n' % a.day)
        w = csv.DictWriter(f, FIELDS, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(out[s['id']] for s in freeze if s['id'] in out)
    print('%d rows with a GenBank_ID, %d paired with a freeze assembly (%s)' % (
        len(sheet), len(out), ', '.join('%d by %s' % (n, k) for k, n in Counter(o['paired_by'] for o in out.values()).most_common())))
    for r in unpaired:
        print('  not paired: %s  %s' % (r['GenBank_ID'], r['Notes']))
    missing = [s['id'] for s in freeze if s['id'] not in out]
    if missing:
        print('  freeze assemblies without a row: ' + ', '.join(missing))


if __name__ == '__main__':
    main()
