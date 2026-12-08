#!/usr/bin/env python3
"""Build the VGP repeat-annotation deposition tracker (snapshot tables + single-file page).

Standard library only. Sources, all public and anonymous:
  - GenomeArk S3 listing   https://genomeark.s3.amazonaws.com/?list-type=2&prefix=downstream_analyses/repeats/
  - VGP freeze list        CSV stored next to the RepeatModeler-v2.0.8 products on GenomeArk
  - NCBI Datasets v2       dataset_report, revision_history, sequence_reports, sequence_assemblies
  - NCBI genomes FTP       *_assembly_report.txt, when Datasets returns no sequence records
  - UCSC                   UCSC_GI.assemblyHubList.txt (GenArk hubs) and the list of native databases
  - Ported runs            ported_runs.tsv next to the RepeatModeler-v2.0.8 products on GenomeArk, when it exists

The references are defined in tracker_references.tsv. Two of them come from spreadsheets and are read from the
copies in this directory (publication_table.tsv, shujun_table.tsv).

Usage:  python build_tracker.py --out out --cache cache [--previous out/snapshot_listing.tsv] [--ported-runs FILE_OR_URL]
"""
import argparse, csv, datetime as dt, io, json, os, re, sys, threading, time, zlib
import urllib.error, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

BUCKET = 'https://genomeark.s3.amazonaws.com/'
ROOT = 'downstream_analyses/repeats/'
FREEZE_KEY = ROOT + 'systematic_annotations/RepeatModeler-v2.0.8/VGP_freeze1.3_04-20-26.csv'
PORTED_URL = BUCKET + ROOT + 'systematic_annotations/RepeatModeler-v2.0.8/ported_runs.tsv'
PORTED_TOOL = 'rm2'                    # the manifest covers the products of this tool (library and RepeatMasker output)
PORTED_BASES = ('identical_nuclear_records', 'organelle_only')
SUPERSEDED_DIR = 'superseded_assembly_versions'      # holds runs made on a replaced version; classify_keys() skips it
NCBI = 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/'
NCBI_FTP = 'https://ftp.ncbi.nlm.nih.gov/genomes/all/'
UCSC_GENARK = 'https://hgdownload.soe.ucsc.edu/hubs/UCSC_GI.assemblyHubList.txt'
UCSC_NATIVE = 'https://api.genome.ucsc.edu/list/ucscGenomes'
S3NS = '{http://s3.amazonaws.com/doc/2006-03-01/}'
ACC_RE = re.compile(r'^(GC[AF])_(\d{9})\.(\d+)$')
REFSEQ_RE = re.compile(r'^N[A-Z]_\d+\.\d+$')
INSDC_RE = re.compile(r'^[A-Z]{1,6}_?\d+\.\d+$')
ORGANELLE = ('Mitochondrion', 'Chloroplast', 'Apicoplast', 'Plastid', 'Kinetoplast')
NEAR_EQUIVALENT_PCT = 99.0      # >= this % of freeze nuclear bp in unchanged sequences -> 'near_equivalent'
HEAD_BYTES = 65536
RANK = {'direct': 0, 'equivalent': 1, 'near_equivalent': 2, 'partial': 3, 'incomplete': 4, 'unverified': 5, 'unknown': 6, 'not_comparable': 7}
FREEZE_SET = 'freeze_579'             # species_set of the freeze assemblies; a species that only a table has gets '<table id>_only'
USABLE = ('direct', 'equivalent')      # can be compiled into the summary track across the whole freeze assembly


# ----------------------------------------------------------------- http
def http_get(url, headers=None, tries=4, timeout=120):
    err = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=headers or {})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            err = e
            if e.code in (400, 404, 416):
                raise
        except Exception as e:           # noqa
            err = e
        time.sleep(1.5 * (i + 1))
    raise err


class RateLimiter:
    def __init__(self, per_sec):
        self.gap, self.lock, self.next = 1.0 / per_sec, threading.Lock(), 0.0

    def wait(self):
        with self.lock:
            now = time.time()
            t = max(now, self.next)
            self.next = t + self.gap
        if t > now:
            time.sleep(t - now)


NCBI_RATE = RateLimiter(4)


def pmap(fn, items, workers=4, label=''):
    items = list(items)
    res, done, t0 = {}, 0, time.time()
    with ThreadPoolExecutor(workers) as ex:
        for k, v in zip(items, ex.map(fn, items)):
            res[k] = v
            done += 1
            if label and done % 200 == 0:
                print('  %s %d/%d (%.0fs)' % (label, done, len(items), time.time() - t0), file=sys.stderr, flush=True)
    return res


# ----------------------------------------------------------------- GenomeArk
def s3_list(prefix):
    out, token = [], None
    while True:
        q = {'list-type': '2', 'prefix': prefix, 'max-keys': '1000'}
        if token:
            q['continuation-token'] = token
        root = ET.fromstring(http_get(BUCKET + '?' + urllib.parse.urlencode(q)))
        for c in root.findall(S3NS + 'Contents'):
            out.append({'key': c.find(S3NS + 'Key').text, 'size': int(c.find(S3NS + 'Size').text),
                        'mtime': c.find(S3NS + 'LastModified').text, 'etag': c.find(S3NS + 'ETag').text.strip('"')})
        if root.find(S3NS + 'IsTruncated').text != 'true':
            return out
        token = root.find(S3NS + 'NextContinuationToken').text


def read_freeze():
    txt = http_get(BUCKET + FREEZE_KEY).decode('utf-8-sig')
    rows = []
    for r in csv.DictReader(io.StringIO(txt)):
        r = {k.strip(): (v or '').strip() for k, v in r.items()}
        rows.append({'id': r['Assembly_ID'], 'lineage': r['Lineage'], 'superorder': r['Superorder'],
                     'sci': r['Scientific_Name'], 'name': r['English_Name'], 'taxid': r['NCBI_taxon_ID'],
                     'acc': r['Accession']})
    return rows


def read_table(path):
    """A table copied from a spreadsheet: (rows, header). The lines '# key: value' above the column names give
    the source of the copy and the day of the export."""
    meta, lines = {}, []
    with open(path) as f:
        for ln in f:
            m = re.match(r'#\s*(\w+):\s*(.*)', ln)
            if m:
                meta[m.group(1)] = m.group(2).strip()
            elif not ln.startswith('#'):
                lines.append(ln)
    return list(csv.DictReader(lines, delimiter='\t')), meta


def read_references(path):
    """The reference definitions (tracker_references.tsv), in the order of the switch on the page.

    kind 'table': the accession of an assembly is the cell of `column` in `file`, on the row with its assembly_id.
    kind 'freeze', 'most_used', 'ucsc': computed by build(). role 'reference' makes a position of the switch;
    role 'shown' only lists the accession beside the references.
    """
    with open(path) as f:
        defs = list(csv.DictReader(f, delimiter='\t'))
    for d in defs:
        if d['kind'] == 'table':
            d['rows'], meta = read_table(os.path.join(os.path.dirname(os.path.abspath(path)), d['file']))
            d['exported'] = meta.get('exported', '')
    return defs


def ucsc_lists(cache, log=print):
    """Assemblies that the UCSC Genome Browser serves: GenArk hubs {accession: is_legacy}, native databases
    [(database, source name)], and the dates. A list that cannot be fetched is read from the cache."""
    d = os.path.join(cache, 'ucsc')
    os.makedirs(d, exist_ok=True)
    raw = {}
    for name, url in (('genark.txt', UCSC_GENARK), ('native.json', UCSC_NATIVE)):
        path = os.path.join(d, name)
        try:
            raw[name] = http_get(url)
            if len(raw[name]) < 1000:
                raise ValueError('short answer')
            with open(path, 'wb') as f:
                f.write(raw[name])
        except Exception as e:           # noqa
            if not os.path.exists(path):
                raise SystemExit('The UCSC list %s could not be fetched (%s) and the cache holds no copy.' % (url, e))
            log('  %s not fetched (%s): using the copy in the cache' % (name, e))
            with open(path, 'rb') as f:
                raw[name] = f.read()
    txt = raw['genark.txt'].decode('latin-1')
    m = re.search(r'^# last update: (\d{4}-\d{2}-\d{2})', txt, re.M)
    genark = {}
    for ln in txt.split('\n'):
        f = ln.split('\t')
        if not ln.startswith('#') and len(f) >= 6 and ACC_RE.match(f[0]):
            genark[f[0]] = f[5].strip().endswith('(L)')
    nat = json.loads(raw['native.json'])
    native = [(db, g.get('sourceName') or '') for db, g in nat.get('ucscGenomes', {}).items()]
    return genark, native, {'list_date': m.group(1) if m else '', 'native_date': (nat.get('dataTime') or '')[:10],
                            'fetched': dt.datetime.fromtimestamp(os.path.getmtime(os.path.join(d, 'genark.txt')), dt.timezone.utc).strftime('%Y-%m-%d'),
                            'n_genark': len(genark)}


def load_products(path):
    with open(path) as f:
        prods = list(csv.DictReader(f, delimiter='\t'))
    for p in prods:
        p['re'] = re.compile(p['regex'])
    return prods


def is_superseded(key):
    return SUPERSEDED_DIR in key.split('/')[:-1]


def classify_keys(listing, products):
    """-> deposits[(product_id, run_id)] = [objects]; run_id is the accession or ToLID in the file name.
    A file under a superseded_assembly_versions/ directory is skipped even when its name matches a product."""
    dep = defaultdict(list)
    for o in listing:
        if is_superseded(o['key']):
            continue
        rel = o['key'][len(ROOT):]
        for p in products:
            m = p['re'].match(rel)
            if m:
                dep[(p['product_id'], m.group(p['id_type']))].append(o)
                break
    return dep


def load_ported(source, log=print):
    """The manifest of ported runs -> {accession in the file names: row}. `source` is a URL or a local path.

    For a ported run the tools ran on `run_accession`. The depositor then copied the files to names that
    carry `accession`, a later version with the same nuclear sequence records, and did not run the tools
    again. The accession of the run is therefore in this table and no longer in the file names. When the
    manifest does not exist (HTTP 403 or 404, or no file at the path), no run is ported. Lines that start
    with '#' are comments, and build() ignores the columns it does not know.
    scripts/fetch_production_inputs.py reads the same file with its own copy of this function.
    """
    try:
        if re.match(r'https?://', source):
            txt = http_get(source).decode('utf-8-sig')
        else:
            with open(source, encoding='utf-8-sig') as f:
                txt = f.read()
    except (urllib.error.HTTPError, FileNotFoundError) as e:
        if isinstance(e, urllib.error.HTTPError) and e.code not in (403, 404):
            raise
        log('no manifest of ported runs at %s (%s): no run is treated as ported' % (
            source, 'HTTP %d' % e.code if isinstance(e, urllib.error.HTTPError) else 'no such file'))
        return {}
    ported = {}
    for r in csv.DictReader((ln for ln in txt.splitlines() if ln.strip() and not ln.startswith('#')), delimiter='\t'):
        r = {k.strip(): (v or '').strip() for k, v in r.items() if k}
        acc, run = r.get('accession', ''), r.get('run_accession', '')
        if not ACC_RE.match(acc) or not ACC_RE.match(run) or acc == run or acc in ported:
            log('  ported runs: row skipped (accession %r, run_accession %r): two different accessions are needed, once per accession' % (acc, run))
            continue
        if r.get('basis') not in PORTED_BASES:
            log('  ported runs: %s has the basis %r, which is not one of %s' % (acc, r.get('basis'), ', '.join(PORTED_BASES)))
        ported[acc] = {k: r.get(k, '') for k in ('assembly_id', 'accession', 'run_accession', 'basis', 'evidence_date', 'ported_on')}
    log('ported runs: %d accession(s) in %s' % (len(ported), source))
    return ported


# ----------------------------------------------------------------- NCBI (cached)
class Ncbi:
    def __init__(self, cache):
        self.cache = cache
        for d in ('report', 'revisions', 'seqs'):
            os.makedirs(os.path.join(cache, d), exist_ok=True)
        self.s2a_path = os.path.join(cache, 'seq2asm.json')
        self.s2a = json.load(open(self.s2a_path)) if os.path.exists(self.s2a_path) else {}
        self.lock = threading.Lock()

    def _path(self, kind, acc):
        return os.path.join(self.cache, kind, acc + '.json')

    def _cached(self, kind, acc, max_age_days=None):
        p = self._path(kind, acc)
        if os.path.exists(p) and (max_age_days is None or time.time() - os.path.getmtime(p) < max_age_days * 86400):
            with open(p) as f:
                return json.load(f)
        return None

    def _store(self, kind, acc, obj):
        tmp = self._path(kind, acc) + '.tmp%d' % threading.get_ident()
        with open(tmp, 'w') as f:
            json.dump(obj, f)
        os.replace(tmp, self._path(kind, acc))
        return obj

    def _json(self, url):
        NCBI_RATE.wait()
        try:
            return json.loads(http_get(url))
        except urllib.error.HTTPError as e:
            return {'_error': e.code}

    def report(self, acc):
        """Assembly record (status, GenBank/RefSeq pairing, size). Refreshed weekly because status and pairing change."""
        c = self._cached('report', acc, 7)
        if c is not None:
            return c
        j = self._json(NCBI + 'accession/' + acc + '/dataset_report?filters.assembly_version=all_assemblies')
        rep = next((r for r in j.get('reports', []) if r.get('accession') == acc), None)
        if rep is None:
            return self._store('report', acc, {'accession': acc, 'found': False})
        ai, st, org = rep.get('assembly_info', {}), rep.get('assembly_stats', {}), rep.get('organism', {})
        pa = ai.get('paired_assembly', {}) or {}
        return self._store('report', acc, {
            'accession': acc, 'found': True, 'current_accession': rep.get('current_accession'),
            'paired': rep.get('paired_accession') or pa.get('accession'), 'pair_status': pa.get('status'),
            'pair_differences': pa.get('differences'),
            'asm_name': ai.get('assembly_name'), 'status': ai.get('assembly_status'), 'level': ai.get('assembly_level'),
            'release': ai.get('release_date'), 'taxid': str(org.get('tax_id', '')), 'organism': org.get('organism_name'),
            'length': int(st.get('total_sequence_length', 0) or 0)})

    def revisions(self, acc):
        c = self._cached('revisions', acc, 7)
        if c is not None:
            return c
        j = self._json(NCBI + 'accession/' + acc + '/revision_history')
        revs = [{'gca': r.get('genbank_accession'), 'gcf': r.get('refseq_accession'), 'name': r.get('assembly_name'),
                 'release': r.get('release_date')} for r in j.get('assembly_revisions', [])]
        return self._store('revisions', acc, revs)

    def seqs(self, acc):
        """Sequence records of an assembly: [genbank_acc, refseq_acc, length, role, molecule_type, chr_name].

        Immutable for an accession.version, so cached without expiry. Datasets returns no records for some
        suppressed or replaced assemblies; the assembly_report.txt of the NCBI genomes FTP is read then.
        """
        c = self._cached('seqs', acc)
        if not c:
            c = self._seqs_api(acc) or self._seqs_ftp(acc)
            if not c:
                return []
            self._store('seqs', acc, c)
        return [[r[0], r[1] if r[1] and REFSEQ_RE.match(r[1]) else None] + r[2:] for r in c]

    def _seqs_api(self, acc):
        out, token = [], None
        while True:
            url = NCBI + 'accession/' + acc + '/sequence_reports?page_size=1000' + ('&page_token=' + urllib.parse.quote(token) if token else '')
            j = self._json(url)
            if '_error' in j:
                return []
            for r in j.get('reports', []):
                out.append([r.get('genbank_accession'), r.get('refseq_accession'), int(r.get('length', 0) or 0),
                            r.get('role'), r.get('assigned_molecule_location_type'), r.get('chr_name')])
            token = j.get('next_page_token')
            if not token:
                return out

    def _seqs_ftp(self, acc):
        m = ACC_RE.match(acc)
        d = m.group(2)
        base = NCBI_FTP + '%s/%s/%s/%s/' % (m.group(1), d[:3], d[3:6], d[6:9])
        try:
            NCBI_RATE.wait()
            dirs = re.findall(r'href="(%s_[^"/]+)/"' % re.escape(acc), http_get(base).decode())
            if not dirs:
                return []
            NCBI_RATE.wait()
            txt = http_get(base + dirs[0] + '/' + dirs[0] + '_assembly_report.txt').decode('utf-8', 'replace')
        except Exception:                # noqa
            return []
        out = []
        for ln in txt.split('\n'):
            f = ln.rstrip('\r').split('\t')
            if ln.startswith('#') or len(f) < 9:
                continue
            na = lambda x: None if x in ('na', '') else x       # noqa
            out.append([na(f[4]), na(f[6]), int(f[8]) if f[8].isdigit() else 0, f[1], f[3], f[2]])
        return out

    def seq_assemblies(self, seq_acc):
        """Assembly accessions that contain a sequence accession.version."""
        with self.lock:
            if seq_acc in self.s2a:
                return self.s2a[seq_acc]
        j = self._json(NCBI + 'sequence_accession/' + urllib.parse.quote(seq_acc) + '/sequence_assemblies')
        accs = j.get('accessions', []) if '_error' not in j else []
        with self.lock:
            self.s2a[seq_acc] = accs
        return accs

    def save(self):
        with self.lock, open(self.s2a_path, 'w') as f:
            json.dump(self.s2a, f)


# ----------------------------------------------------------------- assembly comparison
def seq_index(seqs):
    """key -> (length, is_organelle). The key is the GenBank accession.version, or the RefSeq one for RefSeq-only records."""
    return {(gb or rs): (ln, (mol in ORGANELLE) or chrom == 'MT') for gb, rs, ln, role, mol, chrom in seqs}


def compare_assemblies(fseqs, rseqs):
    """Compare the freeze assembly (fseqs) with the assembly a tool ran on (rseqs), record by record.

    INSDC assigns a new accession.version whenever a sequence changes, so two records with the same
    accession.version and length are the same sequence and share coordinates. Only those count as unchanged.
    Sequences that differ are also matched by exact length to a sequence under another accession in the run
    assembly (same_length_*): such pairs may be the same sequence re-accessioned, which is reported, not assumed.
    """
    F, R = seq_index(fseqs), seq_index(rseqs)
    f_bp = sum(v[0] for v in F.values())
    f_nuc_bp = sum(v[0] for v in F.values() if not v[1])
    same = {k for k in F if k in R and R[k][0] == F[k][0]}
    same_bp = sum(F[k][0] for k in same)
    same_nuc_bp = sum(F[k][0] for k in same if not F[k][1])
    rroots = {k.split('.')[0] for k in R}
    froots = {k.split('.')[0] for k in F}
    f_only = [k for k in F if k not in same]
    r_only = [k for k in R if k not in F]
    revised = [k for k in f_only if k.split('.')[0] in rroots]          # same accession, other version
    added = [k for k in f_only if k.split('.')[0] not in rroots]        # in freeze, not in run assembly
    dropped = [k for k in r_only if k.split('.')[0] not in froots]      # in run assembly, not in freeze
    pool = Counter(R[k][0] for k in dropped if not R[k][1])
    same_len = []
    for k in added:
        if not F[k][1] and pool[F[k][0]] > 0:
            pool[F[k][0]] -= 1
            same_len.append(k)
    same_len_bp = sum(F[k][0] for k in same_len)
    if not f_only and not r_only:
        cls = 'identical'
    elif not same_nuc_bp:
        cls = 'no_shared_sequences'
    elif all(F[k][1] for k in f_only) and all(R[k][1] for k in r_only):
        cls = 'organelle_only'
    elif all(F[k][1] for k in f_only):
        cls = 'freeze_subset'                    # every nuclear freeze sequence unchanged; the run assembly has more
    elif revised:
        cls = 'sequences_revised'
    else:
        cls = 'sequence_set_changed'
    pct = lambda x, tot: round(100.0 * x / tot, 4) if tot else None      # noqa
    return {'class': cls, 'freeze_bp': f_bp, 'freeze_nseq': len(F), 'run_nseq': len(R),
            'same_nseq': len(same), 'same_bp': same_bp,
            'pct_bp_same': pct(same_bp, f_bp), 'pct_nuclear_bp_same': pct(same_nuc_bp, f_nuc_bp),
            'same_length_nseq': len(same_len), 'same_length_bp': same_len_bp, 'pct_nuclear_bp_same_length': pct(same_len_bp, f_nuc_bp),
            'revised_nseq': len(revised), 'revised_bp': sum(F[k][0] for k in revised),
            'added_nseq': len(added), 'added_bp': sum(F[k][0] for k in added),
            'dropped_nseq': len(dropped), 'dropped_bp': sum(R[k][0] for k in dropped),
            'revised_examples': revised[:5], 'added_examples': added[:5], 'dropped_examples': dropped[:5]}


def verdict(relation, cmp_, kind):
    """Comparability of a deposit with the freeze assembly -> (code, sentence)."""
    if relation == 'exact':
        return 'direct', 'Run on the reference accession.'
    if cmp_ is None:
        return 'unknown', 'The two assemblies could not be compared (no NCBI sequence records).'
    c, pct = cmp_['class'], cmp_['pct_nuclear_bp_same']
    if c in ('identical', 'organelle_only', 'freeze_subset'):
        code = 'equivalent'
        txt = {'identical': 'Same sequences as the reference assembly',
               'organelle_only': 'Same nuclear sequences as the reference assembly; only organelle records differ',
               'freeze_subset': 'Every nuclear sequence of the reference assembly is unchanged; the run assembly holds %d further sequence(s) that must be dropped' % cmp_['dropped_nseq']}[c] + \
              '. Coordinates are valid; sequence IDs may need GenBank/RefSeq renaming.'
    elif c == 'no_shared_sequences':
        code, txt = 'not_comparable', 'No nuclear sequence is shared with the reference assembly: coordinates do not transfer.'
    else:
        code = 'near_equivalent' if pct is not None and pct >= NEAR_EQUIVALENT_PCT else 'partial'
        txt = '%.2f%% of reference nuclear bp lies in unchanged sequences; %d revised, %d only in the reference assembly, %d only in the run assembly.' % (
            pct, cmp_['revised_nseq'], cmp_['added_nseq'], cmp_['dropped_nseq'])
    if cmp_.get('same_length_nseq'):
        txt += ' %d of the sequences found only in the reference assembly (%.2f%% of nuclear bp) have a same-length counterpart under another accession in the run assembly: possibly the same sequences re-accessioned, which accessions alone cannot confirm.' % (
            cmp_['same_length_nseq'], cmp_['pct_nuclear_bp_same_length'])
    if kind == 'library' and code in ('near_equivalent', 'partial'):
        txt += ' A library carries no coordinates and remains usable on the reference assembly.'
    if kind == 'library' and code == 'not_comparable':
        txt = 'Library built from sequences that are not in the reference assembly; usable for masking, not a product of the reference assembly.'
    return code, txt


# ----------------------------------------------------------------- file content
def _row_id(ln, is_out):
    if is_out:                                   # RepeatMasker .out: 15 whitespace-separated fields, score first
        f = ln.split()
        return f[4] if len(f) >= 11 and f[0].isdigit() else None
    f = ln.split('\t', 3)
    return f[0] if len(f) >= 3 else None


def sniff(key, size, mode='sample'):
    """Sequence IDs of an annotation file.

    mode 'sample': first 64 kb, plus the last 64 kb of an uncompressed file (a spot check).
    mode 'full'  : the whole file is streamed and every distinct ID is returned.
    """
    name = key.rsplit('/', 1)[-1]
    is_out, gz, url = '.out' in name, key.endswith('.gz'), BUCKET + urllib.parse.quote(key)
    ids, notes = {}, {}

    def feed(lines):
        for ln in lines:
            if not ln.strip():
                continue
            if ln.startswith('#'):
                m = re.search(r'annotated by EDTA v(\S+)', ln)
                if m:
                    notes['header_version'] = 'EDTA ' + m.group(1)
                continue
            sid = _row_id(ln, is_out)
            if sid:
                ids.setdefault(sid, 1)
    try:
        if mode == 'full':
            dec = zlib.decompressobj(31) if gz else None
            with urllib.request.urlopen(urllib.request.Request(url), timeout=600) as r:
                tail = ''
                while True:
                    buf = r.read(1 << 20)
                    if not buf:
                        break
                    lines = (tail + (dec.decompress(buf) if dec else buf).decode('utf-8', 'replace')).split('\n')
                    tail = lines.pop()
                    feed(lines)
                feed([tail])
            return {'ids': list(ids), 'full': True, **notes}
        raw = http_get(url, headers={'Range': 'bytes=0-%d' % (HEAD_BYTES - 1)})
        if gz:
            raw = zlib.decompressobj(31).decompress(raw)
        feed(raw.decode('utf-8', 'replace').split('\n')[:-1])
        if not gz and size > 2 * HEAD_BYTES:
            raw = http_get(url, headers={'Range': 'bytes=%d-%d' % (size - HEAD_BYTES, size - 1)})
            feed(raw.decode('utf-8', 'replace').split('\n')[1:])
    except Exception as e:                # noqa
        return {'error': str(e)[:80]}
    return {'ids': list(ids)[:40], 'full': False, **notes}


def id_map(fseqs, tseqs):
    """Sequence ID -> GenBank accession of the freeze record it names (the accession itself or a linked RefSeq
    accession), or '' for a RefSeq-only record of the twin."""
    m, fgb = {}, {r[0] for r in fseqs if r[0]}
    for r in fseqs:
        for a in r[:2]:
            if a:
                m[a] = r[0] or r[1]
    for r in tseqs or []:
        if r[1]:
            m.setdefault(r[1], r[0] if r[0] in fgb else '')
    return m


def check_ids(ids, m):
    if not ids:
        return 'no_ids'
    if not any(INSDC_RE.match(i) for i in ids):
        return 'renamed_ids'
    st = [m.get(i) for i in ids]
    if all(st):
        return 'ids_in_freeze'
    if all(x is not None for x in st):
        return 'ids_in_twin'
    return 'ids_partly_in_freeze' if any(st) else 'ids_not_in_freeze'


def id_style(ids):
    if not ids:
        return ''
    n_rs = sum(1 for i in ids if REFSEQ_RE.match(i))
    n_in = sum(1 for i in ids if INSDC_RE.match(i))
    return 'RefSeq' if n_rs > len(ids) / 2 else 'GenBank' if n_in > len(ids) / 2 else 'other'


# ----------------------------------------------------------------- build
def build(out, cache, products_path, previous=None, content_check=True, log=print, references_path=None, ported_source=PORTED_URL):
    today = dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
    products = load_products(products_path)
    P = {p['product_id']: p for p in products}
    refdefs = read_references(references_path)
    REFS = [d for d in refdefs if d['role'] == 'reference']             # the positions of the switch, in order
    SHOWN = [d for d in refdefs if d['role'] == 'shown']                # accessions listed beside the references
    log('listing GenomeArk ...')
    listing = s3_list(ROOT)
    freeze = read_freeze()
    n_freeze = len(freeze)
    deposits = classify_keys(listing, products)
    n_superseded = sum(1 for o in listing if is_superseded(o['key']))
    log('  %d objects, %d deposits, %d freeze assemblies; %d object(s) under %s/ are not counted' % (
        len(listing), len(deposits), n_freeze, n_superseded, SUPERSEDED_DIR))
    ported = load_ported(ported_source, log)

    def run_acc_of(pid, rid):
        """The accession a tool ran on: the one in the file name, or for a ported run the one in the manifest."""
        return ported[rid]['run_accession'] if P[pid]['tool'] == PORTED_TOOL and rid in ported else rid
    ncbi = Ncbi(cache)

    # --- rows of the page: the freeze assemblies, then the species that only a table has (acc is None for them)
    set_labels = {}
    for s in freeze:
        s['set'] = FREEZE_SET
    known = {s['id'] for s in freeze}
    for d in refdefs:
        if d['kind'] == 'table' and d['adds_rows'] == 'yes':
            for r in d['rows']:
                if r['assembly_id'] not in known:
                    known.add(r['assembly_id'])
                    set_labels[d['id'] + '_only'] = 'In the %s only (not in the %d-species freeze)' % (d['short'], n_freeze)
                    freeze.append({'id': r['assembly_id'], 'lineage': r.get('lineage', ''), 'superorder': r.get('superorder', ''),
                                   'sci': r.get('scientific_name', ''), 'name': r.get('english_name', ''), 'taxid': r.get('taxid', ''),
                                   'acc': None, 'set': d['id'] + '_only'})
    tacc = {d['id']: {r['assembly_id']: r[d['column']] for r in d['rows'] if ACC_RE.match(r.get(d['column']) or '')}
            for d in refdefs if d['kind'] == 'table'}                   # table id -> assembly ID -> accession
    twin_in_table = {d['id']: {r['assembly_id']: r[d['twin_column']] for r in d['rows'] if ACC_RE.match(r.get(d['twin_column']) or '')}
                     for d in refdefs if d['kind'] == 'table' and d['twin_column']}

    # --- NCBI records of the accessions in the freeze table and in the other tables
    facc = [s['acc'] for s in freeze if s['acc']]
    tabs = sorted({a for m in list(tacc.values()) + list(twin_in_table.values()) for a in m.values()} - set(facc))
    log('NCBI assembly records and revision histories of %d freeze-table accessions and %d other table accessions ...' % (len(facc), len(tabs)))
    reports = pmap(ncbi.report, facc + tabs, label='report')
    revs = pmap(ncbi.revisions, facc + tabs, label='revisions')
    report = lambda acc: reports[acc] if acc in reports else reports.setdefault(acc, ncbi.report(acc))          # noqa
    revisions = lambda acc: revs[acc] if acc in revs else revs.setdefault(acc, ncbi.revisions(acc))              # noqa
    refobj = {}

    def ref_of(acc):
        """A reference accession with its GenBank/RefSeq twin, the accessions of its NCBI revision history (chain)
        and the latest GenBank version in that history."""
        if acc not in refobj:
            rv = revisions(acc)
            gca = [r['gca'] for r in rv if r['gca']]
            latest = max(gca, key=lambda a: int(a.split('.')[1])) if gca else None
            refobj[acc] = {'acc': acc, 'paired': report(acc).get('paired'), 'latest': latest,
                           'chain': ({a for r in rv for a in (r['gca'], r['gcf']) if a} | {acc, report(acc).get('paired')}) - {None},
                           'is_latest': (acc == latest or any(r['gca'] == latest and r['gcf'] == acc for r in rv)) if latest else None}
        return refobj[acc]

    def relation_of(acc, ref):
        if acc == ref['acc'] or acc == ref['paired']:
            return 'exact' if acc == ref['acc'] else 'twin'
        return 'other_version' if acc in ref['chain'] else 'other_assembly'

    fam, tax2sp, id2sp = {}, defaultdict(list), {}       # fam: accession -> freeze assembly whose revision history holds it
    for i, s in enumerate(freeze):
        base = s['acc'] or next((m[s['id']] for m in tacc.values() if s['id'] in m), None)
        s['ncbi'], s['revisions'] = (report(base), revisions(base)) if base else ({}, [])
        if s['acc']:
            fam[s['acc']] = i
            if s['ncbi'].get('paired'):
                fam.setdefault(s['ncbi']['paired'], i)
            for r in s['revisions']:
                for a in (r['gca'], r['gcf']):
                    if a:
                        fam.setdefault(a, i)
        tax2sp[s['taxid']].append(i)
        gca = [r for r in s['revisions'] if r['gca']]
        s['latest_gca'] = max(gca, key=lambda r: int(r['gca'].split('.')[1]))['gca'] if gca else None
    acc2sp = dict(fam)                            # every accession that names an assembly of the page: freeze table first
    for d in REFS:
        for i, s in enumerate(freeze):
            a = tacc.get(d['id'], {}).get(s['id'])
            if a:
                for x in ref_of(a)['chain']:
                    acc2sp.setdefault(x, i)
    for i, s in enumerate(freeze):                # ToLID keys: exact, case-insensitive, without '.N', NCBI assembly name
        id2sp[s['id']] = i
    for i, s in enumerate(freeze):
        for k in (s['id'].lower(), re.sub(r'\.\d+$', '', s['id']).lower(),
                  re.split(r'[._ ]', s['ncbi'].get('asm_name') or s['id'])[0].lower()):
            id2sp.setdefault(k, i)

    def species_of_report(rep):
        cand = tax2sp.get(rep.get('taxid') or '-', [])
        if len(cand) == 1:
            return cand[0]
        org = (rep.get('organism') or '').lower()
        for depth in (3, 2):                      # full name, then binomial
            key = ' '.join(org.split()[:depth])
            cand = [j for j, s in enumerate(freeze) if key and ' '.join(s['sci'].lower().split()[:depth]) == key]
            if len(cand) == 1:
                return cand[0]
        return None

    refacc = {d['id']: {} for d in REFS}          # reference id -> assembly index -> accession
    for d in REFS:
        for i, s in enumerate(freeze):
            a = s['acc'] if d['kind'] == 'freeze' else tacc[d['id']].get(s['id']) if d['kind'] == 'table' else None
            if a:
                refacc[d['id']][i] = a

    # --- resolve every deposit to an assembly of the page
    run_accs = sorted({rid for (pid, rid) in deposits if P[pid]['id_type'] == 'acc'})
    unknown = [a for a in run_accs if a not in acc2sp]
    log('NCBI assembly records of %d run accessions outside the revision histories ...' % len(unknown))
    urep = pmap(ncbi.report, unknown)
    resolved = {}                               # (pid, rid) -> (assembly index or None, relation, run accession or None)
    for (pid, rid) in deposits:
        if P[pid]['id_type'] == 'acc':
            i = acc2sp.get(rid)
            if i is None:
                i = species_of_report(urep[rid])
            ra = run_acc_of(pid, rid)
            resolved[(pid, rid)] = (i, 'by_accession', ra) if i is not None else (None, 'not_in_freeze', ra)
        else:                                   # named by ToLID: the assembly version is not in the file name
            i = id2sp.get(rid, id2sp.get(rid.lower(), id2sp.get(re.sub(r'\.\d+$', '', rid).lower())))
            if i is not None:
                resolved[(pid, rid)] = (i, 'same_id', None)
            else:
                base = re.sub(r'\d+(\.\d+)?$', '', rid).lower()
                cand = [j for j, s in enumerate(freeze) if re.sub(r'\d+(\.\d+)?$', '', s['id']).lower() == base]
                resolved[(pid, rid)] = (cand[0], 'other_id', None) if len(cand) == 1 else (None, 'not_in_freeze', None)

    # --- sequence records: the table accessions, their twins, every other accession a tool ran on
    need = set(facc) | set(tabs) | {ref_of(a)['paired'] for a in facc + tabs if ref_of(a)['paired']} | \
        {ra for (i, rel, ra) in resolved.values() if i is not None and ra}
    log('NCBI sequence records of %d accessions ...' % len(need))
    seqs = pmap(ncbi.seqs, sorted(need), label='seqs')
    cmp_cache, idmaps = {}, {}

    def get_seqs(acc):
        return (seqs[acc] if acc in seqs else seqs.setdefault(acc, ncbi.seqs(acc))) if acc else []

    def cmp_pair(f, r):
        if (f, r) not in cmp_cache:
            a, b = get_seqs(f), get_seqs(r)
            cmp_cache[(f, r)] = compare_assemblies(a, b) if a and b else None
        return cmp_cache[(f, r)]

    def idmap(ref):
        k = (ref['acc'], ref['paired'])
        if k not in idmaps:
            idmaps[k] = id_map(get_seqs(ref['acc']), get_seqs(ref['paired']))
        return idmaps[k]

    def one_version(a, b):
        """Two accessions are one version when their nuclear sequence records are the same."""
        c = cmp_pair(a, b) if a != b else None
        return a == b or bool(c and c['class'] in ('identical', 'organelle_only'))

    def group_versions(accs):
        """Accessions grouped into versions, in the order given."""
        groups = []
        for a in accs:
            g = next((g for g in groups if any(one_version(x, a) for x in g)), None)
            if g is None:
                groups.append([a])
            elif a not in g:
                g.append(a)
        return groups

    # --- ported runs: the note of each deposit, with a warning when the NCBI sequence records contradict the manifest
    port_note = {}                                # accession in the file names -> sentence
    for acc in sorted({rid for (pid, rid), (i, rel, ra) in resolved.items() if ra != rid and P[pid]['id_type'] == 'acc'}):
        m = ported[acc]
        port_note[acc] = 'Ported run: the tool ran on %s, and the depositor copied the files to the name %s without a new run (ported_runs.tsv, basis %s).' % (
            m['run_accession'], acc, m['basis'] or 'not given')
        if not one_version(acc, m['run_accession']):
            c = cmp_pair(acc, m['run_accession'])
            port_note[acc] += ' The NCBI sequence records %s.' % (
                'show different nuclear sequences in the two accessions (%s)' % c['class'] if c else 'of the two accessions could not be compared')
            log('  ported runs: WARNING %s and %s: NCBI %s' % (acc, m['run_accession'], 'gives different nuclear sequence records (%s)' % c['class'] if c else 'sequence records could not be compared'))
    log('  ported runs: %d of %d manifest accession(s) name a current %s deposit' % (len(port_note), len(ported), PORTED_TOOL))

    # --- content of the annotation files
    sniffed = {}
    if content_check:
        todo = [(files[0]['key'], files[0]['size'], P[pid]['content']) for (pid, rid), files in deposits.items()
                if P[pid]['content'] in ('sample', 'full') and resolved[(pid, rid)][0] is not None]
        sc_path = os.path.join(cache, 'sniff.json')
        sc = json.load(open(sc_path)) if os.path.exists(sc_path) else {}
        etag = {o['key']: o['etag'] for o in listing}
        miss = [t for t in todo if sc.get(t[0], {}).get('etag') != etag[t[0]] or 'error' in sc[t[0]]
                or sc[t[0]].get('full') != (t[2] == 'full')]
        log('file content: %d annotation files, %d to read ...' % (len(todo), len(miss)))
        for (k, _, _), v in pmap(lambda t: sniff(*t), miss, workers=12, label='content').items():
            sc[k] = dict(v, etag=etag[k])
        with open(sc_path, 'w') as f:
            json.dump(sc, f)
        sniffed = sc

    dep_by_sp, orphans = defaultdict(list), []
    for (pid, rid), files in sorted(deposits.items()):
        i, rel, ra = resolved[(pid, rid)]
        if i is None:
            f0 = files[0]
            orphans.append({'run_id': rid, 'run_acc': ra, 'relation': rel, 'key': f0['key'], 'size': f0['size'], 'mtime': f0['mtime'],
                            'nfiles': len(files), 'product': pid, 'organism': (urep.get(rid) or {}).get('organism')})
        else:
            dep_by_sp[i].append((pid, rid, files))

    def tolid_infos(pairs):
        """ToLID-named runs, for each (assembly index, reference accession) of pairs: the assembly is identified from
        the sequence IDs in the file. -> {(assembly index, reference accession): {(tool, run ID): info}}"""
        out = {}
        for i, acc in pairs:
            ref = ref_of(acc)
            for pid, rid, files in dep_by_sp[i]:
                p, sn = P[pid], sniffed.get(files[0]['key'])
                if p['id_type'] != 'tolid' or not sn or not sn.get('ids'):
                    continue
                m, ids = idmap(ref), sn['ids']
                other = [x for x in ids if not m.get(x)]
                present = {m[x] for x in ids if m.get(x)}
                chrom = [r for r in get_seqs(ref['acc']) if r[3] == 'assembled-molecule' and not (r[4] in ORGANELLE or r[5] == 'MT')]
                other_roots = {x.split('.')[0] for x in other}
                missing = [r for r in chrom if (r[0] or r[1]) not in present]
                chr_bp = sum(r[2] for r in chrom)
                info = {'i': i, 'n_ids': len(ids), 'n_ref': len(ids) - len(other), 'n_other': len(other),
                        'chr_total': len(chrom), 'chr_present': len(chrom) - len(missing),
                        'chr_bp_pct': round(100.0 * (chr_bp - sum(r[2] for r in missing)) / chr_bp, 2) if chr_bp else None,
                        # missing chromosomes that are in the file under the same accession with another version
                        'missing_other_version': sum(1 for r in missing if {a.split('.')[0] for a in r[:2] if a} & other_roots),
                        'other_acc': [], 'probes': []}
                if other:
                    info['probes'] = sorted({other[0], other[len(other) // 2], other[-1]})
                    pfx = Counter(re.match(r'[A-Za-z_]*', x).group(0)[:6] for x in other)
                    info['other_prefix'] = [k for k, _ in pfx.most_common(2)]
                out[(i, acc, p['tool'], rid)] = info
        pmap(ncbi.seq_assemblies, sorted({x for v in out.values() for x in v['probes']}), label='lookup')
        ncbi.save()
        for info in out.values():
            votes = Counter(a for x in info['probes'] for a in ncbi.seq_assemblies(x))
            # an assembly that holds the probes; prefer one of this assembly's own revisions, then GenBank, then the newest
            info['other_acc'] = sorted(votes, key=lambda a: (-votes[a], fam.get(a) != info['i'], not a.startswith('GCA'), -int(a.split('.')[1]), a))[:4]
            info['other_desc'] = ', '.join('%s (%s)' % (a, ncbi.report(a).get('asm_name') or 'no name') for a in info['other_acc'][:2]) or \
                'accession prefix %s; NCBI names no assembly for them' % '/'.join(info.get('other_prefix', []))
        res = defaultdict(dict)
        for (i, acc, tool, rid), info in out.items():
            res[(i, acc)][(tool, rid)] = info
        return res

    def cells_for(i, ref, tol):
        """Status of every deposit of assembly i against the reference accession ref."""
        cells = {}
        for pid, rid, files in dep_by_sp[i]:
            p, f0, rel0 = P[pid], files[0], resolved[(pid, rid)][1]
            rec = {'run_id': rid, 'run_acc': None, 'relation': rel0, 'key': f0['key'], 'size': f0['size'], 'mtime': f0['mtime'], 'nfiles': len(files)}
            sn = sniffed.get(f0['key'])
            if sn and sn.get('ids') is not None:
                rec['ids'] = sn['ids'][:3]
                rec['id_style'] = id_style(sn['ids'])
                rec['content'] = check_ids(sn['ids'], idmap(ref)) if get_seqs(ref['acc']) else 'no_reference_report'
                if sn.get('header_version'):
                    rec['header_version'] = sn['header_version']
            if p['id_type'] == 'acc':
                ra = resolved[(pid, rid)][2]         # the manifest accession for a ported run, which never gets 'exact'
                rec['run_acc'], rec['relation'] = ra, relation_of(rid, ref) if ra == rid else 'ported'
                if rec['relation'] != 'exact':
                    rec['cmp'] = cmp_pair(ref['acc'], ra)
                    if rec['cmp'] and rec['cmp']['class'] == 'freeze_subset':
                        rec['extra'] = rec['cmp']['dropped_nseq']
                rec['verdict'], rec['why'] = verdict(rec['relation'], rec.get('cmp'), p['kind'])
                if ra != rid:
                    rec['ported'], rec['why'] = ported[rid], port_note[rid] + ' ' + rec['why']
            else:
                info = tol.get((p['tool'], rid))
                pre = 'File named by ToLID. ' + ('' if p['content'] != 'none' else 'Assembly taken from the annotation file of the same run. ')
                if not info:
                    rec['verdict'], rec['why'] = ('not_comparable', pre + 'The ToLID differs from the freeze assembly ID.') if rel0 == 'other_id' else \
                        ('unverified', pre + 'The assembly version cannot be confirmed from the name.')
                else:
                    rec['idcount'] = [info['n_ids'], info['n_ref'], info['chr_present'], info['chr_total'], info['chr_bp_pct'], info['missing_other_version']]
                    if info['n_ref'] > 0:
                        if info['n_other']:
                            rec['other_acc'], rec['extra'] = info['other_acc'], info['n_other']
                        ids_txt = 'All %d sequence IDs in the annotation file are sequences of the reference accession' % info['n_ids'] if not info['n_other'] else \
                            '%d of %d sequence IDs in the annotation file are sequences of the reference accession; the other %d are not (%s) and must be dropped' % (
                                info['n_ref'], info['n_ids'], info['n_other'], info['other_desc'])
                        if info['chr_present'] == info['chr_total']:
                            rec['verdict'] = 'direct'
                            rec['why'] = pre + ids_txt + '. All %d chromosomes of the reference accession carry an annotation.' % info['chr_total']
                        else:
                            rec['verdict'] = 'incomplete'
                            rec['why'] = pre + ids_txt + '. Only %d of the %d chromosomes of the reference accession (%.2f%% of chromosome bp) carry an annotation. ' % (
                                info['chr_present'], info['chr_total'], info['chr_bp_pct']) + (
                                '%d of the missing chromosomes are in the file under another accession version, so the run used another version of them.' % info['missing_other_version']
                                if info['missing_other_version'] else 'A chromosome without any call cannot be told from a chromosome that was not run.')
                    elif info['other_acc']:
                        ra = info['other_acc'][0]
                        rec['run_acc'], rec['relation'] = ra, relation_of(ra, ref)
                        rec['cmp'] = cmp_pair(ref['acc'], ra)
                        v, why = verdict(rec['relation'], rec['cmp'], p['kind'])
                        rec['verdict'], rec['why'] = v, pre + 'None of the %d sequence IDs in the annotation file is in the reference accession; they belong to %s. ' % (info['n_ids'], info['other_desc']) + why
                    else:
                        rec['verdict'], rec['why'] = 'not_comparable', pre + 'None of the %d sequence IDs in the annotation file is in the reference accession (%s): coordinates do not transfer.' % (info['n_ids'], info['other_desc'])
            cells.setdefault(pid, []).append(rec)
        for pid in cells:
            cells[pid].sort(key=lambda r: RANK[r['verdict']])
        return cells

    def version_groups(i, cells):
        """Accessions that the tools of freeze assembly i ran on, grouped into versions.

        Accessions with the same nuclear sequences are one version. Returns (groups, tools, runs, date, find):
        groups maps a group key to its accessions, tools maps it to the tools that ran on it, runs maps a tool
        to the accessions it ran on, date gives the release date of an accession and find the group key of one.
        """
        s = freeze[i]
        runs, tol_ids = defaultdict(set), {}             # tool -> accessions it ran on ; ToLID tool -> sequence IDs of its file
        for pid, recs in cells.items():
            p = P[pid]
            if p['tier'] == 'legacy':
                continue
            for r in recs:
                if r.get('run_acc'):
                    runs[p['tool']].add(r['run_acc'])
                elif p['content'] != 'none' and (sniffed.get(r['key']) or {}).get('ids'):
                    tol_ids[p['tool']] = sniffed[r['key']]['ids']
        cand = sorted(({s['acc']} if s['acc'] else set()) | {a for v in runs.values() for a in v})
        for tool, ids in tol_ids.items():                # a ToLID-named file votes for the candidate(s) that hold most of its sequence IDs
            cov = {c: sum(1 for x in ids if idmap({'acc': c, 'paired': None}).get(x)) for c in cand}
            if cov and max(cov.values()):
                runs[tool] |= {c for c in cand if cov[c] == max(cov.values())}
        parent = {c: c for c in cand}

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x
        for n_, a in enumerate(cand):                    # accessions with the same nuclear sequences are one version
            for b in cand[n_ + 1:]:
                c = cmp_pair(a, b)
                if c and c['class'] in ('identical', 'organelle_only'):
                    parent[find(b)] = find(a)
        groups = defaultdict(list)
        for c in cand:
            groups[find(c)].append(c)
        rel = {a: r['release'] or '' for r in s['revisions'] for a in (r['gca'], r['gcf']) if a}
        date = lambda a: rel[a] if a in rel else (ncbi.report(a).get('release') or '')          # noqa
        tools = {g: sorted(t for t, accs in runs.items() if accs & set(m)) for g, m in groups.items()}
        return groups, tools, runs, date, find

    def most_used(i, cells):
        """Reference 'most_used': the assembly version that the largest number of tools ran on (ties: the latest release)."""
        s = freeze[i]
        groups, tools, runs, date, find = version_groups(i, cells)
        if not groups:                           # an assembly that is in no freeze table and has no deposit
            return None, [], []
        win = max(groups, key=lambda g: (len(tools[g]), max(date(a) for a in groups[g]), s['acc'] in groups[g]))
        members = groups[win]
        acc = s['acc'] if s['acc'] in members else sorted(members, key=lambda a: (a.startswith('GCA'), date(a), a))[-1]
        return acc, tools[win], tools[find(s['acc'])] if s['acc'] else []

    def versions_of(i, cells, used_acc):
        """No reference: every version of freeze assembly i with a current deposit, and how the versions differ."""
        s = freeze[i]
        groups, tools, runs, date, find = version_groups(i, cells)
        chain = {a for r in s['revisions'] for a in (r['gca'], r['gcf']) if a} | ({s['acc']} if s['acc'] else set())
        rname = {a: r['name'] for r in s['revisions'] for a in (r['gca'], r['gcf']) if a}
        vers, unassigned = [], {}
        for g, members in groups.items():
            prods = {}
            for pid, recs in cells.items():
                p = P[pid]
                if p['tier'] == 'legacy':
                    continue
                for r in recs:
                    by_name = p['id_type'] == 'acc'
                    if (r.get('run_acc') in members) if by_name else bool(runs.get(p['tool'], set()) & set(members)):
                        # a ToLID-named file is placed from its sequence IDs; they can fit more than one version
                        shared = not by_name and len({find(a) for a in runs[p['tool']]}) > 1
                        prods.setdefault(pid, []).append({'run_id': r['run_id'], 'key': r['key'], 'size': r['size'], 'mtime': r['mtime'],
                                                          'by': 'name' if by_name else 'ids_shared' if shared else 'ids'})
            if not prods:
                continue
            acc = sorted(members, key=lambda a: (a.startswith('GCA'), date(a), a))[-1]
            vers.append({'acc': acc, 'accs': sorted(members), 'release': max(date(a) for a in members),
                         'asm_name': rname.get(acc) or ncbi.report(acc).get('asm_name'),
                         'in_chain': any(a in chain for a in members), 'in_table': s['acc'] in members, 'most_used': used_acc in members,
                         'latest': (s['latest_gca'] in members) if s['latest_gca'] and any(a in chain for a in members) else None,
                         'tools': tools[g], 'products': prods})
        # a version that holds only ToLID-named files which fit another version equally well is not a version of its own
        named = [v for v in vers if any(rs[0]['by'] != 'ids_shared' for rs in v['products'].values())]
        if named:
            vers = named
        vers.sort(key=lambda v: (v['release'], v['acc']))
        for pid, recs in cells.items():                  # ToLID-named files whose sequence IDs are in none of the versions
            p = P[pid]
            if p['tier'] != 'legacy' and p['id_type'] != 'acc' and not runs.get(p['tool']):
                unassigned[pid] = [{'run_id': r['run_id'], 'key': r['key'], 'size': r['size'], 'mtime': r['mtime'], 'by': 'none'} for r in recs]
        pairs = []
        for x, a in enumerate(vers):
            for y in range(x + 1, len(vers)):
                pairs.append(version_pair(a, vers[y], x, y))
        return vers, unassigned, pairs

    def version_pair(a, b, x, y):
        """Two versions of one assembly, a released before b: what they share, and whether annotations transfer."""
        cab, cba = cmp_pair(a['acc'], b['acc']), cmp_pair(b['acc'], a['acc'])
        num = lambda acc: ACC_RE.match(acc).group(2)                                               # noqa
        related = (a['in_chain'] and b['in_chain']) or num(a['acc']) == num(b['acc'])
        d = {'a': x, 'b': y, 'related': related, 'cmp': cab}
        A, B = a['acc'], b['acc']
        txt = ('%s (released %s) and %s (released %s) are versions of one assembly. ' if related else
               '%s (released %s) and %s (released %s) have different accession numbers and are not both in the NCBI revision history of the '
               'freeze-table accession, so the tracker treats them as separate assemblies of the species. ') % (
                   A, a['release'] or 'date unknown', B, b['release'] or 'date unknown')
        if not cab or not cba:
            d['transfer'] = 'not_compared'
            d['why'] = txt + 'They could not be compared (no NCBI sequence records).'
            return d
        d.update({'pct_a': cab['pct_nuclear_bp_same'], 'pct_b': cba['pct_nuclear_bp_same'], 'same_nseq': cab['same_nseq'],
                  'revised_nseq': cab['revised_nseq'], 'only_a_nseq': cab['added_nseq'], 'only_a_bp': cab['added_bp'],
                  'only_b_nseq': cab['dropped_nseq'], 'only_b_bp': cab['dropped_bp']})
        b_covers_a = verdict('other_version', cab, 'annotation')[0] in USABLE      # an annotation made on b, used on a
        a_covers_b = verdict('other_version', cba, 'annotation')[0] in USABLE
        if cab['class'] == 'no_shared_sequences':
            d['transfer'] = 'none_shared'
            d['why'] = txt + 'They share no nuclear sequence record, so coordinates do not transfer between them.'
            return d
        txt += '%d sequence records are the same in both: %.2f%% of the nuclear bp of %s and %.2f%% of %s. ' % (
            cab['same_nseq'], cab['pct_nuclear_bp_same'], A, cba['pct_nuclear_bp_same'], B)
        parts = []
        if cab['revised_nseq']:
            parts.append('%d sequence(s) of %s have another accession version in %s' % (cab['revised_nseq'], A, B))
        if cab['added_nseq']:
            parts.append('%d sequence(s) (%s bp) are only in %s' % (cab['added_nseq'], format(cab['added_bp'], ','), A))
        if cab['dropped_nseq']:
            parts.append('%d sequence(s) (%s bp) are only in %s' % (cab['dropped_nseq'], format(cab['dropped_bp'], ','), B))
        if parts:
            txt += '; '.join(parts) + '. '
        if cab.get('same_length_nseq'):
            txt += '%d of the sequences only in %s have a same-length counterpart under another accession in %s: possibly the same sequences re-accessioned, which accessions alone cannot confirm. ' % (
                cab['same_length_nseq'], A, B)
        if b_covers_a and a_covers_b:
            d['transfer'] = 'both'
            txt += 'Each version holds every nuclear sequence of the other.'
        elif b_covers_a or a_covers_b:
            big, small = (B, A) if b_covers_a else (A, B)
            d['transfer'] = 'b_covers_a' if b_covers_a else 'a_covers_b'
            txt += ('Every nuclear sequence of %s is unchanged in %s. An annotation made on %s therefore covers %s once the further sequences are dropped; '
                    'an annotation made on %s lacks the sequences that are only in %s.') % (small, big, big, small, small, big)
        else:
            d['transfer'] = 'neither'
            txt += 'Neither version holds every nuclear sequence of the other, so an annotation made on one does not cover the whole of the other.'
        d['why'] = txt
        return d

    cells_at = {}                                 # (assembly index, reference accession) -> status of every deposit

    def add_cells(pairs):
        new = sorted({x for x in pairs if x not in cells_at})
        tol = tolid_infos(new)
        for i, acc in new:
            cells_at[(i, acc)] = cells_for(i, ref_of(acc), tol.get((i, acc), {}))

    log('status of every deposit against the accessions of the tables ...')
    add_cells((i, a) for d in REFS for i, a in refacc[d['id']].items())

    # --- the most used version, from the accessions that the tools ran on
    log('most used assembly version per assembly ...')
    used, vers = {}, {}
    for i, s in enumerate(freeze):
        base = s['acc'] or next((refacc[d['id']][i] for d in REFS if i in refacc[d['id']]), None)
        cells = cells_at[(i, base)] if base else {}
        acc, tools_used, tools_table = most_used(i, cells)
        used[i] = {'acc': acc, 'tools': tools_used, 'table_tools': tools_table}
        vers[i] = versions_of(i, cells, acc)
        for d in REFS:
            if d['kind'] == 'most_used' and acc:
                refacc[d['id']][i] = acc
    add_cells((i, a) for d in REFS if d['kind'] == 'most_used' for i, a in refacc[d['id']].items())

    # --- the version that UCSC serves, among the versions of the accessions of the other references
    ucsc, ucsc_meta = {}, None
    for d in REFS:
        if d['kind'] != 'ucsc':
            continue
        log('assemblies served by UCSC ...')
        genark, native, ucsc_meta = ucsc_lists(cache, log)
        others = [x for x in REFS if x['kind'] != 'ucsc']
        accs = {i: list(dict.fromkeys(refacc[x['id']][i] for x in others if i in refacc[x['id']])) for i in range(len(freeze))}
        cands = {i: sorted({a for acc in accs[i] for a in ref_of(acc)['chain'] if a in genark}) for i in accs}
        seqs.update(pmap(ncbi.seqs, sorted({a for v in cands.values() for a in v} - set(seqs)), label='seqs'))
        for i in accs:
            row = {a: r for acc in accs[i] for r in revisions(acc) for a in (r['gca'], r['gcf']) if a}
            first = ref_of(accs[i][0])['chain'] if accs[i] else set()        # history of the accession of the first reference
            groups = group_versions(cands[i])
            live = [g for g in groups if any(not genark[a] for a in g)]
            if groups:                            # live before legacy, latest GenBank release, RefSeq member, first reference
                g = max(groups, key=lambda g: (g in live, max((row.get(a) or {}).get('release') or '' for a in g),
                                               any(a.startswith('GCF') for a in g), bool(set(g) & first), sorted(g)))
                num = lambda a: int(a.split('.')[1])                                                  # noqa
                gcf = sorted((a for a in g if a.startswith('GCF') and not genark[a]), key=num)
                gca = sorted((a for a in g if a.startswith('GCA')), key=lambda a: (not genark[a], num(a)))
                acc = gcf[-1] if gcf else gca[-1] if gca else sorted(g, key=num)[-1]
                ucsc[i] = {'acc': acc, 'state': 'legacy' if genark[acc] else 'live', 'members': sorted(g), 'n_live_versions': len(live)}
            else:                                 # no GenArk hub: a native database whose source name holds an accession
                chain = accs[i] + sorted({a for acc in accs[i] for a in ref_of(acc)['chain']} - set(accs[i]))
                hit = next(((a, db) for a in chain for db, src in native if a in src), None)
                ucsc[i] = {'acc': hit[0], 'state': 'native', 'database': hit[1], 'members': [hit[0]], 'n_live_versions': 0} if hit else \
                    {'acc': None, 'state': 'none', 'members': [], 'n_live_versions': 0}
            if ucsc[i]['acc']:
                refacc[d['id']][i] = ucsc[i]['acc']
        add_cells(refacc[d['id']].items())
        log('  %s' % ', '.join('%d %s' % (n, k) for k, n in Counter(u['state'] for u in ucsc.values()).most_common()))

    # --- one record per assembly: the accession of each reference, and the deposits judged against each accession
    species = []
    for i, s in enumerate(freeze):
        ref = {d['id']: refacc[d['id']].get(i) for d in REFS}
        racc = list(dict.fromkeys(a for a in ref.values() if a))
        recs = {}
        for acc in racc:
            rep, r = report(acc), ref_of(acc)
            recs[acc] = {'acc': acc, 'asm_name': rep.get('asm_name'), 'ncbi_status': rep.get('status') if rep.get('found') else 'not_found',
                         'paired': r['paired'], 'pair_differences': rep.get('pair_differences'), 'length': rep.get('length'),
                         'level': rep.get('level'), 'release': rep.get('release'), 'latest_gca': r['latest'],
                         'freeze_is_latest': r['is_latest'], 'revisions': revisions(acc), 'cells': cells_at[(i, acc)]}
        shown = {d['id']: tacc[d['id']].get(s['id']) for d in SHOWN}
        twins = {k: m[s['id']] for k, m in twin_in_table.items() if s['id'] in m}
        groups = group_versions(racc)
        other = [a for a in dict.fromkeys([x for x in shown.values() if x] + list(twins.values()) + [recs[a]['paired'] for a in racc if recs[a]['paired']])]
        xv = {}                                   # 'a|b' -> how accession b compares with reference accession a
        for a in racc:
            for b in racc + other:
                if a != b and a + '|' + b not in xv:
                    c = cmp_pair(a, b)
                    xv[a + '|' + b] = [verdict('other_version', c, 'annotation')[0], c['pct_nuclear_bp_same'] if c else None, c['class'] if c else None]
        species.append({'id': s['id'], 'set': s['set'], 'lineage': s['lineage'], 'superorder': s['superorder'], 'sci': s['sci'], 'name': s['name'],
                        'taxid': s['taxid'], 'ref': ref, 'recs': recs, 'shown': shown, 'twin_in_table': twins,
                        'ver': {k: next(n + 1 for n, g in enumerate(groups) if a in g) for k, a in ref.items() if a},
                        'nver': len(groups), 'xv': xv, 'ucsc': ucsc.get(i), 'used': used[i],
                        'versions': vers[i][0], 'unassigned': vers[i][1], 'version_pairs': vers[i][2]})
    ncbi.save()
    for d in REFS:
        log('  %-13s %d assemblies with an accession' % (d['id'], len(refacc[d['id']])))

    # --- changes against the previous snapshot listing
    changes, prev_label = [], os.path.basename(previous) if previous else None
    if previous and os.path.exists(previous):
        with open(previous) as f:
            lines = f.read().split('\n')
        if lines and lines[0].startswith('# snapshot '):          # written by an earlier build: its date labels the change log
            prev_label = lines.pop(0)[len('# snapshot '):].strip()
        prev = {r['key']: r for r in csv.DictReader(lines, delimiter='\t')}
        cur = {o['key']: o for o in listing}
        key2 = {o['key']: k for k, files in classify_keys([{'key': x} for x in prev], products).items() for o in files}
        key2.update({o['key']: k for k, files in deposits.items() for o in files})
        for k in sorted(set(cur) | set(prev)):
            if k not in key2:
                continue
            if k not in prev:
                ev = 'added'
            elif k not in cur:
                ev = 'removed'
            elif (prev[k].get('etag') and prev[k]['etag'] != cur[k]['etag']) or (not prev[k].get('etag') and prev[k].get('mtime') != cur[k]['mtime']):
                ev = 'modified'
            else:
                continue
            changes.append({'event': ev, 'product': key2[k][0], 'run_id': key2[k][1], 'key': k, 'mtime': (cur.get(k) or prev[k]).get('mtime', '')})

    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'snapshot_listing.tsv'), 'w') as f:
        f.write('# snapshot %s\n' % today)
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['key', 'size', 'mtime', 'etag'])
        for o in listing:
            w.writerow([o['key'], o['size'], o['mtime'], o['etag']])
    return {'generated': today, 'freeze_file': FREEZE_KEY, 'bucket': BUCKET, 'root': ROOT, 'n_keys': len(listing),
            'near_equivalent_pct': NEAR_EQUIVALENT_PCT, 'references': [d['id'] for d in REFS], 'default_reference': REFS[0]['id'],
            'views': [d['id'] for d in REFS] + ['by_version'],
            'refs': [{k: d.get(k, '') for k in ('id', 'label', 'short', 'kind', 'source', 'exported')} for d in REFS],
            'shown': [{k: d.get(k, '') for k in ('id', 'label', 'short', 'kind', 'source', 'exported')} for d in SHOWN],
            'freeze_set': FREEZE_SET, 'n_freeze': n_freeze, 'set_labels': set_labels, 'ucsc': ucsc_meta,
            'products': [{k: p[k] for k in ('product_id', 'short', 'tool', 'tool_label', 'version', 'kind', 'tier', 'id_type', 'content')} for p in products],
            'species': species, 'orphans': orphans, 'changes': changes,
            'ported': {'source': ported_source, 'n_manifest': len(ported), 'n_applied': len(port_note)},
            'superseded_dir': SUPERSEDED_DIR, 'n_superseded': n_superseded,
            'previous': prev_label}


NO_REF = {'acc': None, 'asm_name': None, 'ncbi_status': None, 'paired': None, 'pair_differences': None, 'length': None,
          'level': None, 'release': None, 'latest_gca': None, 'freeze_is_latest': None, 'revisions': [], 'cells': {}}


def view(s, reference):
    """Assembly record as seen with one reference: the record of its accession in that reference is laid over it.
    noref is set when the reference has no accession for the assembly."""
    acc = s['ref'].get(reference)
    return dict(s, noref=not acc, **(s['recs'][acc] if acc else NO_REF))


def compare_refs(s, a, b):
    """How accession b compares with reference accession a of assembly s -> (status, % of nuclear bp of a unchanged, class)."""
    if not a or not b:
        return ('', None, None)
    return ('same', 100.0, 'identical') if a == b else tuple(s['xv'].get(a + '|' + b) or ('unknown', None, None))


def mismatch_rows(data, reference):
    """One row per assembly and accession, other than the reference, that a current product was run on."""
    P = {p['product_id']: p for p in data['products']}
    pairs = {}
    for s0 in data['species']:
        s = view(s0, reference)
        for pid, recs in s['cells'].items():
            for r in recs:
                if P[pid]['tier'] == 'legacy' or r['relation'] == 'exact':
                    continue
                if r['relation'] == 'ported' and r['run_acc'] == s['acc']:
                    continue                     # ported run that the tool made on the reference accession
                if r['relation'] in ('same_id', 'other_id') and (r['verdict'] == 'direct' or (r['verdict'] == 'incomplete' and not r['idcount'][5])):
                    continue                     # ToLID-named file on the reference accession, no sign of another version
                d = pairs.setdefault((s['id'], r['run_acc'] or r['run_id']), {'s': s, 'r': r, 'products': []})
                d['products'].append(pid)
    return pairs


def write_tables(data, out):
    P = {p['product_id']: p for p in data['products']}
    refs, last = data['references'], lambda s: s['set'] != data['freeze_set']          # noqa
    cols = ['reference', 'assembly_id', 'lineage', 'scientific_name', 'english_name', 'freeze_table_accession', 'reference_accession',
            'product', 'tool', 'kind', 'tier', 'status', 'usable_in_summary_track', 'run_on', 'relation', 'assembly_difference',
            'pct_reference_nuclear_bp_unchanged', 'revised_seqs', 'only_in_reference_seqs', 'only_in_run_seqs', 'content_check',
            'sequence_id_style', 'header_version', 'last_modified', 'size_bytes', 'url', 'note', 'species_set']
    with open(os.path.join(out, 'deposition_status.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for reference in refs:
            for s0 in data['species']:
                s = view(s0, reference)
                for pid, p in P.items():
                    base = [reference, s['id'], s['lineage'], s['sci'], s['name'], s0['ref'].get('freeze_table') or '', s['acc'] or '',
                            pid, p['tool'], p['kind'], p['tier']]
                    recs = s['cells'].get(pid)
                    if s['noref']:
                        w.writerow(base + ['no_reference', 'no'] + [''] * 13 + ['This reference has no accession for the assembly.', s['set']])
                    elif not recs:
                        w.writerow(base + ['absent', 'no'] + [''] * 14 + [s['set']])
                    for r in recs or []:
                        c = r.get('cmp') or {}
                        w.writerow(base + [r['verdict'], 'yes' if r['verdict'] in USABLE else 'no', r['run_acc'] or r['run_id'], r['relation'],
                                           c.get('class', ''), c.get('pct_nuclear_bp_same', ''), c.get('revised_nseq', ''), c.get('added_nseq', ''),
                                           c.get('dropped_nseq', ''), r.get('content', ''), r.get('id_style', ''), r.get('header_version', ''),
                                           r['mtime'], r['size'], data['bucket'] + r['key'], r['why'], s['set']])
    with open(os.path.join(out, 'version_mismatches.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['reference', 'assembly_id', 'lineage', 'english_name', 'reference_accession', 'reference_assembly_name', 'run_on', 'relation',
                    'assembly_difference', 'annotation_status', 'usable_in_summary_track', 'pct_reference_nuclear_bp_unchanged',
                    'pct_reference_bp_unchanged', 'reference_seqs', 'unchanged_seqs', 'same_length_other_accession_seqs',
                    'pct_reference_nuclear_bp_same_length_other_accession', 'revised_seqs', 'revised_bp', 'only_in_reference_seqs',
                    'only_in_reference_bp', 'only_in_run_seqs', 'only_in_run_bp', 'products', 'note', 'species_set'])
        for reference in refs:
            for (sid, run), d in sorted(mismatch_rows(data, reference).items(), key=lambda kv: (last(kv[1]['s']), kv[1]['s']['lineage'], kv[0])):
                s, r, c = d['s'], d['r'], d['r'].get('cmp') or {}
                v = verdict(r['relation'], r.get('cmp'), 'annotation') if r['relation'] not in ('same_id', 'other_id') else (r['verdict'], r['why'])
                w.writerow([reference, sid, s['lineage'], s['name'], s['acc'], s['asm_name'], run, r['relation'], c.get('class', ''), r['verdict'],
                            'yes' if r['verdict'] in USABLE else 'no', c.get('pct_nuclear_bp_same', ''), c.get('pct_bp_same', ''),
                            c.get('freeze_nseq', ''), c.get('same_nseq', ''), c.get('same_length_nseq', ''), c.get('pct_nuclear_bp_same_length', ''),
                            c.get('revised_nseq', ''), c.get('revised_bp', ''), c.get('added_nseq', ''), c.get('added_bp', ''),
                            c.get('dropped_nseq', ''), c.get('dropped_bp', ''), ','.join(sorted(d['products'])), v[1], s['set']])
    with open(os.path.join(out, 'accession_versions.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['assembly_id', 'lineage', 'english_name', 'version', 'accessions', 'assembly_name', 'release', 'versions_with_deposits',
                    'listed_in_freeze_table', 'most_used_version', 'holds_latest_genbank_version', 'tools', 'products',
                    'products_assigned_from_sequence_ids', 'species_set'])
        for s in data['species']:
            for v in s['versions']:
                yn = lambda x: '' if x is None else 'yes' if x else 'no'                              # noqa
                w.writerow([s['id'], s['lineage'], s['name'], v['acc'], ','.join(v['accs']), v['asm_name'] or '', v['release'], len(s['versions']),
                            yn(v['in_table']), yn(v['most_used']), yn(v['latest']), ','.join(v['tools']), ','.join(sorted(v['products'])),
                            ','.join(sorted(pid for pid, rs in v['products'].items() if rs[0]['by'] != 'name')), s['set']])
            if s['unassigned']:
                w.writerow([s['id'], s['lineage'], s['name'], 'not identified', '', '', '', len(s['versions']), '', '', '', '',
                            ','.join(sorted(s['unassigned'])), '', s['set']])
    with open(os.path.join(out, 'version_conflicts.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['assembly_id', 'lineage', 'english_name', 'version_a', 'release_a', 'tools_a', 'version_b', 'release_b', 'tools_b',
                    'versions_of_one_assembly', 'annotation_transfer', 'same_seqs', 'pct_a_nuclear_bp_same', 'pct_b_nuclear_bp_same',
                    'revised_seqs', 'only_in_a_seqs', 'only_in_a_bp', 'only_in_b_seqs', 'only_in_b_bp', 'explanation', 'species_set'])
        for s in data['species']:
            for d in s['version_pairs']:
                a, b = s['versions'][d['a']], s['versions'][d['b']]
                w.writerow([s['id'], s['lineage'], s['name'], a['acc'], a['release'], ','.join(a['tools']), b['acc'], b['release'], ','.join(b['tools']),
                            'yes' if d['related'] else 'no', d['transfer']] +
                           [d.get(k, '') for k in ('same_nseq', 'pct_a', 'pct_b', 'revised_nseq', 'only_a_nseq', 'only_a_bp', 'only_b_nseq', 'only_b_bp')] +
                           [d['why'], s['set']])
    track = [pid for pid, p in P.items() if p['tier'] == 'track']
    n_ok = lambda s, ref: sum(1 for pid in track if (view(s, ref)['cells'].get(pid) or [{}])[0].get('verdict') in USABLE) if s['ref'].get(ref) else ''      # noqa
    extra = [r for r in refs if r not in ('freeze_table', 'most_used')]
    with open(os.path.join(out, 'reference_versions.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['assembly_id', 'lineage', 'english_name', 'freeze_table_accession', 'most_used_accession', 'same_version',
                    'tools_on_freeze_table_version', 'tools_on_most_used_version', 'difference_between_versions',
                    'pct_freeze_table_nuclear_bp_unchanged', 'usable_annotations_with_freeze_table', 'usable_annotations_with_most_used',
                    'species_set'] + [c % r for r in extra for c in ('%s_accession', '%s_compared_with_freeze_table', 'usable_annotations_with_%s')] +
                   ['distinct_versions_across_references'])
        for s in data['species']:
            fz, mu = s['ref'].get('freeze_table'), s['ref'].get('most_used')
            st, pct, cls = compare_refs(s, fz, mu)
            w.writerow([s['id'], s['lineage'], s['name'], fz or '', mu or '', ('yes' if fz == mu else 'no') if fz and mu else '',
                        ','.join(s['used']['table_tools']), ','.join(s['used']['tools']), cls if cls and fz != mu else '',
                        pct if pct is not None and fz != mu else '', n_ok(s, 'freeze_table'), n_ok(s, 'most_used'), s['set']] +
                       [x for r in extra for x in (s['ref'].get(r) or '', compare_refs(s, fz, s['ref'].get(r))[0], n_ok(s, r))] + [s['nver']])
    shown = [d['id'] for d in data['shown']]
    with open(os.path.join(out, 'reference_accessions.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['assembly_id', 'species_set', 'lineage', 'scientific_name', 'english_name'] +
                   [c % r for r in refs for c in ('%s_accession', '%s_twin', '%s_twin_is_same_version', '%s_version')] +
                   ['distinct_versions_across_references'] + ['%s_compared_with_%s' % (a, b) for b in refs for a in refs if a != b] +
                   ['%s_twin_in_table' % k for k in sorted({k for s in data['species'] for k in s['twin_in_table']})] +
                   ['ucsc_state', 'ucsc_database', 'ucsc_accessions_of_the_version', 'ucsc_live_versions'] +
                   [c for d in shown for c in ['%s_accession' % d] + ['%s_compared_with_%s' % (d, r) for r in refs]])
        tw = sorted({k for s in data['species'] for k in s['twin_in_table']})
        for s in data['species']:
            row = [s['id'], s['set'], s['lineage'], s['sci'], s['name']]
            for r in refs:
                a = s['ref'].get(r)
                pa = s['recs'][a]['paired'] if a else None
                row += [a or '', pa or '', ('yes' if compare_refs(s, a, pa)[2] in ('identical', 'organelle_only') else 'no') if pa else '',
                        'v%d' % s['ver'][r] if a else '']
            u = s['ucsc'] or {}
            row += [s['nver']] + [compare_refs(s, s['ref'].get(b), s['ref'].get(a))[0] for b in refs for a in refs if a != b] + \
                [s['twin_in_table'].get(k, '') for k in tw] + \
                [u.get('state', ''), u.get('database', ''), ','.join(u.get('members', [])), u.get('n_live_versions', '')]
            for d in shown:
                row += [s['shown'].get(d) or ''] + [compare_refs(s, s['ref'].get(r), s['shown'].get(d))[0] for r in refs]
            w.writerow(row)


def tool_state(s, tool, P):
    """The deposits of one tool for one assembly, judged against the reference of s.

    The tool is judged on its genome annotation where one is deposited, otherwise on its library.
    action: 'none' (usable), 'rerun' (deposit on another version or assembly), 'check' (ToLID-named file that
    lacks chromosomes of the reference, or an assembly that could not be identified), 'run' (no deposit).
    """
    ps = [p for p in P.values() if p['tool'] == tool and p['tier'] != 'legacy']
    ann = [p for p in ps if p['kind'] == 'annotation' and s['cells'].get(p['product_id'])]
    lib = [p for p in ps if p['kind'] != 'annotation' and s['cells'].get(p['product_id'])]
    use = ann or lib
    if not use:
        return {'verdict': 'absent', 'action': 'run', 'rec': None, 'product': None, 'products': []}
    p = min(use, key=lambda x: RANK[s['cells'][x['product_id']][0]['verdict']])
    r = s['cells'][p['product_id']][0]
    action = 'none' if r['verdict'] in USABLE else 'check' if r['verdict'] in ('incomplete', 'unverified', 'unknown') else 'rerun'
    return {'verdict': r['verdict'], 'action': action, 'rec': r, 'product': p, 'products': ann + lib}


def write_rerun_lists(data, out):
    """rerun_lists.tsv: per reference and tool, the assemblies whose deposit is not usable on the reference accession."""
    P = {p['product_id']: p for p in data['products']}
    tools = list(dict.fromkeys(p['tool'] for p in data['products'] if p['tier'] != 'legacy'))
    label = {p['tool']: p['tool_label'] for p in data['products']}
    with open(os.path.join(out, 'rerun_lists.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['reference', 'tool', 'tool_label', 'assembly_id', 'lineage', 'scientific_name', 'english_name', 'genome_size_bp',
                    'target_accession', 'ran_on', 'status', 'action', 'judged_product', 'deposited_products', 'note', 'url', 'species_set'])
        for reference in data['references']:
            for tool in tools:
                for s0 in data['species']:
                    s = view(s0, reference)
                    if s['noref']:               # no target accession in this reference
                        continue
                    t = tool_state(s, tool, P)
                    if t['action'] == 'none':
                        continue
                    r = t['rec'] or {}
                    w.writerow([reference, tool, label[tool], s['id'], s['lineage'], s['sci'], s['name'], s.get('length') or '', s['acc'],
                                r.get('run_acc') or r.get('run_id') or '', t['verdict'], t['action'],
                                t['product']['product_id'] if t['product'] else '', ','.join(p['product_id'] for p in t['products']),
                                r.get('why', 'No current deposit of this tool for the assembly.'), data['bucket'] + r['key'] if r else '',
                                s['set']])


def write_page(data, template, out_html):
    with open(template) as f:
        html = f.read()
    assert html.count('/*__DATA__*/null') == 1
    with open(out_html, 'w') as f:
        f.write(html.replace('/*__DATA__*/null', json.dumps(data, separators=(',', ':')).replace('</', '<\\/')))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default='out', help='output directory')
    ap.add_argument('--cache', default='cache', help='cache directory (NCBI records, file content checks)')
    ap.add_argument('--products', default=os.path.join(here, 'tracker_products.tsv'))
    ap.add_argument('--template', default=os.path.join(here, 'tracker_template.html'))
    ap.add_argument('--references', default=os.path.join(here, 'tracker_references.tsv'),
                    help='reference definitions; the tables they name are read from the same directory')
    ap.add_argument('--previous', help='snapshot_listing.tsv of the previous build, for the change log')
    ap.add_argument('--ported-runs', default=PORTED_URL,
                    help='manifest of ported RepeatModeler2 runs, URL or local file (default: ported_runs.tsv on GenomeArk)')
    ap.add_argument('--no-content-check', action='store_true', help='do not read the annotation files')
    a = ap.parse_args()
    data = build(a.out, a.cache, a.products, a.previous, not a.no_content_check, log=lambda m: print(m, file=sys.stderr, flush=True),
                 references_path=a.references, ported_source=a.ported_runs)
    with open(os.path.join(a.out, 'tracker_data.json'), 'w') as f:
        json.dump(data, f, separators=(',', ':'))
    write_tables(data, a.out)
    write_rerun_lists(data, a.out)
    write_page(data, a.template, os.path.join(a.out, 'index.html'))


if __name__ == '__main__':
    main()
